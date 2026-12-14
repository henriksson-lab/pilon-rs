// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GenomeRegion.scala (2026-12-13).

use std::{
    collections::BTreeMap,
    io::{self, Write},
    sync::{Arc, OnceLock},
};

use crate::{
    bam_file::{BamFile, BamType, PileupCounts, ReadType},
    bases,
    gap_filler::GapFiller,
    normal_distribution::NormalDistribution,
    pile_up_region::PileUpRegion,
    pilon::{Config, MIN_MIN_DEPTH},
    region::Region,
    utils::pct,
    vcf::Vcf,
};

pub type Fix = (i32, Vec<u8>, Vec<u8>);

pub fn base_string(bases: &[u8]) -> Vec<u8> {
    bases.to_ascii_uppercase()
}

#[derive(Clone, Copy, Debug)]
pub enum ChangeKind {
    Snp,
    Ins,
    Del,
    Amb,
}

pub struct GenomeRegion {
    pub region: Region,
    pub contig_bases: Arc<[u8]>,
    pub bases: Vec<u8>,
    pub pileup_region: Option<PileUpRegion>,
    pub min_depth: i64,
    pub confirmed: Vec<bool>,
    pub ambiguous: Vec<bool>,
    pub changed: Vec<bool>,
    pub deleted: Vec<bool>,
    pub excluded: Vec<bool>,
    pub bad_coverage: Vec<i32>,
    pub clips: Vec<i32>,
    pub copy_number: Vec<i16>,
    pub coverage: Vec<i32>,
    pub insert_size: Vec<i32>,
    pub phys_coverage: Vec<i32>,
    pub frag_coverage: Vec<i32>,
    pub weighted_qual: Vec<i8>,
    pub weighted_mq: Vec<i8>,
    pub gc: Vec<i8>,
    pub changes: BTreeMap<usize, ChangeKind>,
    pub snp_fixes: Vec<Fix>,
    pub small_fixes: Vec<Fix>,
    pub big_fixes: Vec<Fix>,
    pub reassembly_fixes: Vec<(Region, String)>,
    pub bams: Vec<usize>,
    mean_frag_coverage: f64,
    pct_bad_overall: OnceLock<i64>,
    verbose: bool,
}

impl GenomeRegion {
    pub fn new(region: Region, contig_bases: Arc<[u8]>) -> Self {
        let n = region.size();
        let bases = contig_bases[(region.start - 1) as usize..region.stop as usize].to_vec();
        let mut result = Self {
            region,
            contig_bases,
            bases,
            pileup_region: None,
            min_depth: MIN_MIN_DEPTH,
            confirmed: vec![false; n],
            ambiguous: vec![false; n],
            changed: vec![false; n],
            deleted: vec![false; n],
            excluded: vec![false; n],
            bad_coverage: vec![0; n],
            clips: vec![0; n],
            copy_number: vec![0; n],
            coverage: vec![0; n],
            insert_size: vec![0; n],
            phys_coverage: vec![0; n],
            frag_coverage: vec![0; n],
            weighted_qual: vec![0; n],
            weighted_mq: vec![0; n],
            gc: vec![0; n],
            changes: BTreeMap::new(),
            snp_fixes: Vec::new(),
            small_fixes: Vec::new(),
            big_fixes: Vec::new(),
            reassembly_fixes: Vec::new(),
            bams: Vec::new(),
            mean_frag_coverage: 0.0,
            pct_bad_overall: OnceLock::new(),
            verbose: false,
        };
        result.compute_gc(100);
        result
    }

    pub fn size(&self) -> usize {
        self.region.size()
    }
    pub fn name(&self) -> &str {
        &self.region.name
    }
    pub fn ref_base(&self, locus: i32) -> u8 {
        self.contig_bases[(locus - 1) as usize].to_ascii_uppercase()
    }
    pub fn base_at(&self, locus: i32) -> u8 {
        self.bases[self.region.index(locus)].to_ascii_uppercase()
    }
    pub fn original_base_at(&self, locus: i32) -> u8 {
        self.ref_base(locus)
    }

    pub fn sub_string(&self, locus: i32, len: usize) -> Vec<u8> {
        let index = self.region.index(locus);
        base_string(&self.bases[index..index + len])
    }

    pub fn ref_sub_string(&self, locus: i32, len: usize) -> Vec<u8> {
        let index = (locus - 1) as usize;
        base_string(&self.contig_bases[index..index + len])
    }

    pub fn ref_bases(&self) -> &[u8] {
        &self.contig_bases[(self.region.start - 1) as usize..self.region.stop as usize]
    }

    pub fn ref_slice(&self, start: i32, stop: i32) -> &[u8] {
        &self.contig_bases[self.region.index(start)..self.region.index(stop)]
    }

    pub fn bams_of_type<'a>(
        &'a self,
        all: &'a [BamFile],
        kind: BamType,
    ) -> impl Iterator<Item = &'a BamFile> {
        self.bams
            .iter()
            .rev()
            .map(|&i| &all[i])
            .filter(move |bam| bam.bam_type == kind)
    }

    pub fn nanopore_bams<'a>(&'a self, all: &'a [BamFile]) -> impl Iterator<Item = &'a BamFile> {
        self.bams_of_type(all, BamType::Unpaired)
            .filter(|bam| bam.read_type == ReadType::Nanopore)
    }

    pub fn pacbio_bams<'a>(&'a self, all: &'a [BamFile]) -> impl Iterator<Item = &'a BamFile> {
        self.bams_of_type(all, BamType::Unpaired)
            .filter(|bam| bam.read_type == ReadType::Pacbio)
    }

    pub fn frag_bams<'a>(&'a self, all: &'a [BamFile]) -> impl Iterator<Item = &'a BamFile> {
        self.bams_of_type(all, BamType::Frags)
    }

    pub fn long_read_only(&self, all: &[BamFile], config: &Config) -> bool {
        config.long_read() && self.frag_bams(all).next().is_none()
    }

    pub fn is_gc(base: u8) -> bool {
        matches!(base, b'G' | b'C')
    }

    pub fn initialize_pileups(&mut self, config: &Config) {
        self.pileup_region = Some(PileUpRegion::new(self.region.clone(), config.options.flank));
    }

    pub fn finalize_pileups(&mut self) {
        self.pileup_region = None;
    }

    pub fn compute_gc(&mut self, window: usize) {
        let mut buffer: Vec<i8> = (0..window).map(|i| (i % 2 == 0) as i8).collect();
        let mut count = window.div_ceil(2) as i8;
        let half = window.div_ceil(2);
        for (i, &base) in self.contig_bases.iter().enumerate() {
            let center = if i >= half { i - half } else { i };
            let old = &mut buffer[i % window];
            let gc = match base {
                base if Self::is_gc(base) => 1,
                b'A' | b'T' => 0,
                _ => *old,
            };
            count += gc - *old;
            *old = gc;
            if self.region.in_region(center as i32) {
                self.gc[self.region.index(center as i32)] = count;
            }
            if self.region.in_region(i as i32) && i >= self.contig_bases.len().saturating_sub(half)
            {
                self.gc[self.region.index(i as i32)] = count;
            }
        }
    }

    pub fn smooth(input: &[i32], window: usize) -> Vec<i32> {
        let mut result = vec![0; input.len()];
        let half = window / 2;
        let mut sum = 0i64;
        for (i, &v) in input.iter().enumerate() {
            sum += i64::from(v);
            if i > window {
                sum -= i64::from(input[i - window]);
                result[i - half] = ((sum + half as i64) / window as i64) as i32;
            }
        }
        let length = result.len();
        if length > window {
            let first = result[window - half];
            let last = result[length - half - 1];
            result[..window - half].fill(first);
            result[length - half..].fill(last);
        } else if length > 0 {
            result.fill((sum / length as i64) as i32);
        }
        result
    }

    pub fn process_bam(
        &mut self,
        index: usize,
        bam: &mut BamFile,
        config: &Config,
    ) -> io::Result<()> {
        let counts = self.collect_bam(index, bam, config)?;
        bam.merge_pileup_counts(counts);
        Ok(())
    }

    pub(crate) fn collect_bam(
        &mut self,
        index: usize,
        bam: &BamFile,
        config: &Config,
    ) -> io::Result<PileupCounts> {
        print!("{} {}: ", bam.bam_type.name(), bam.path.display());
        let pileup = self.pileup_region.as_mut().unwrap();
        let before = if bam.bam_type == BamType::Jumps {
            Vec::new()
        } else {
            pileup.pileups.iter().map(|pu| pu.depth() as i32).collect()
        };
        let (coverage, counts) = bam.collect_pileup(pileup, &self.contig_bases, config)?;
        println!("coverage {coverage}");
        for ((frag, prior), pu) in self
            .frag_coverage
            .iter_mut()
            .zip(before)
            .zip(&pileup.pileups)
        {
            *frag += pu.depth() as i32 - prior;
        }
        self.bams.push(index);
        Ok(counts)
    }

    pub fn homo_run(&self, locus: i32) -> usize {
        let base = self.base_at(locus);
        (locus..=self.region.stop)
            .take_while(|&current| self.base_at(current) == base)
            .count()
    }

    pub fn nanopore_exclude(&self, locus: i32) -> bool {
        self.region.in_region(locus - 2)
            && self.region.in_region(locus + 2)
            && self.base_at(locus - 2) == b'C'
            && self.base_at(locus - 1) == b'C'
            && self.base_at(locus + 1) == b'G'
            && self.base_at(locus + 2) == b'G'
    }

    pub fn long_read_change_filter(&self, locus: i32, config: &Config) -> bool {
        // The upstream helper passes the region-relative index to these two
        // locus-based queries. The active calling path uses exclude_motifs.
        let index = self.region.index(locus) as i32;
        self.homo_run(index) < 4
            && (config.options.nanopore.is_empty() || !self.nanopore_exclude(index))
    }

    pub fn exclude_motifs(&mut self, nanopore: bool) {
        for i in 0..self.size() {
            let locus = self.region.locus(i);
            self.excluded[i] =
                self.homo_run(locus) >= 4 || (nanopore && self.nanopore_exclude(locus));
        }
    }

    pub fn add_change(&mut self, index: usize, kind: ChangeKind) {
        if matches!(kind, ChangeKind::Amb) {
            self.ambiguous[index] = true;
        } else {
            self.changed[index] = true;
        }
        self.changes.insert(index, kind);
    }

    pub fn change_list(&self) -> Vec<usize> {
        self.changes.keys().copied().collect()
    }

    pub fn post_process(&mut self, bams: &[BamFile], config: &Config) {
        self.verbose = config.options.verbose;
        if self.long_read_only(bams, config) {
            let nanopore = self.nanopore_bams(bams).next().is_some();
            self.exclude_motifs(nanopore);
        }
        let size = self.size();
        let pileup = self.pileup_region.as_mut().unwrap();
        pileup.post_process();
        let coverage = pileup.coverage();
        self.min_depth = if config.options.mindepth >= 1.0 {
            config.options.mindepth as i64
        } else {
            ((config.options.mindepth * coverage as f64).round() as i64).max(MIN_MIN_DEPTH)
        };
        println!(
            "Total Reads: {}, Coverage: {coverage}, minDepth: {}",
            pileup.read_count, self.min_depth
        );
        if pileup.read_count == 0 {
            return;
        }
        let fix_amb = config.options.iupac || config.fixes("amb");
        for i in 0..size {
            let pu = &self.pileup_region.as_ref().unwrap().pileups[i];
            let n = pu.depth();
            let call = pu.base_call(config.options.oldindel);
            let reference =
                self.contig_bases[(self.region.locus(i) - 1) as usize].to_ascii_uppercase();
            self.coverage[i] = n as i32;
            self.bad_coverage[i] = pu.bad_pair;
            self.phys_coverage[i] = pu.phys_cov;
            self.insert_size[i] = pu.insert_size;
            self.weighted_qual[i] = pu.weighted_qual() as i8;
            self.weighted_mq[i] = pu.weighted_mq() as i8;
            self.clips[i] = i32::from(pu.clips as i16);
            if n < self.min_depth || reference == b'N' || self.deleted[i] || !call.called() {
                continue;
            }
            let change =
                if call.homo && call.base == reference && call.high_confidence() && !call.indel() {
                    self.confirmed[i] = true;
                    None
                } else if call.is_insertion() && call.homo_indel {
                    Some(ChangeKind::Ins)
                } else if call.is_deletion() && call.homo_indel {
                    let deletions = pu.deletions;
                    let end = (i + call.deletion.len()).min(size);
                    let pileup = self.pileup_region.as_mut().unwrap();
                    for j in i + 1..end {
                        self.deleted[j] = true;
                        pileup.pileups[j].deletions += deletions;
                    }
                    Some(ChangeKind::Del)
                } else if call.base != reference
                    && call.score > 0
                    && (call.homo || fix_amb || call.alt_base != reference)
                {
                    Some(if call.homo {
                        ChangeKind::Snp
                    } else {
                        ChangeKind::Amb
                    })
                } else {
                    None
                };
            if let Some(kind) = change {
                self.add_change(i, kind);
            }
        }
        let dist = NormalDistribution::new(&self.frag_coverage, 2);
        self.mean_frag_coverage = dist.mean;
        if config.options.verbose {
            println!(
                "Frag coverage mean={:?}, median={:?}",
                dist.mean, dist.median
            );
        }
        if dist.mean > 0.0 {
            for (cn, smooth) in self
                .copy_number
                .iter_mut()
                .zip(Self::smooth(&self.frag_coverage, 200))
            {
                *cn = (f64::from(smooth) / dist.mean).round() as i16;
            }
        }
    }

    pub fn identify_and_fix_issues(
        &mut self,
        bams: &[BamFile],
        novel: &[Vec<u8>],
        config: &Config,
    ) -> io::Result<()> {
        if config.options.verbose {
            println!("# IdentifyIssues: {}", self.region);
            self.identify_issue_regions(config);
        }
        let mut snps = 0;
        let mut amb = 0;
        let (mut ins, mut ins_bases, mut dels, mut del_bases) = (0, 0, 0, 0);
        let pileups = &self.pileup_region.as_ref().unwrap().pileups;
        for index in self.change_list() {
            let kind = self.changes[&index];
            let locus = self.region.locus(index);
            let reference = self.ref_base(locus);
            let call = pileups[index].base_call(config.options.oldindel);
            if !self.excluded[index] {
                match kind {
                    ChangeKind::Snp => {
                        if config.fixes("snps") {
                            self.snp_fixes
                                .push((locus, vec![reference], vec![call.base]));
                        }
                        snps += 1;
                    }
                    ChangeKind::Amb => {
                        if config.fixes("snps") && !config.long_read() {
                            if config.options.iupac {
                                self.small_fixes.push((
                                    locus,
                                    vec![reference],
                                    vec![bases::to_iupac(call.base, call.alt_base)],
                                ));
                            } else {
                                self.snp_fixes
                                    .push((locus, vec![reference], vec![call.base]));
                            }
                            amb += 1;
                        }
                    }
                    ChangeKind::Ins => {
                        if config.fixes("indels") {
                            self.small_fixes
                                .push((locus, Vec::new(), call.insertion.to_vec()));
                        }
                        ins += 1;
                        ins_bases += call.insertion.len();
                    }
                    ChangeKind::Del => {
                        if config.fixes("indels") {
                            self.small_fixes
                                .push((locus, call.deletion.to_vec(), Vec::new()));
                        }
                        dels += 1;
                        del_bases += call.deletion.len();
                    }
                }
            }
            if config.options.verbose {
                self.log_change(index, kind, config);
            }
        }
        self.snp_fixes.reverse();
        self.small_fixes.reverse();
        let confirmed = self.confirmed.iter().filter(|&&c| c).count();
        let non_n = self.ref_bases().iter().filter(|&&n| n != b'N').count();
        println!(
            "Confirmed {confirmed} of {non_n} bases ({:.2}%)",
            confirmed as f64 * 100.0 / non_n as f64
        );
        print!(
            "{} ",
            if config.fixes("snps") {
                "Corrected"
            } else {
                "Found"
            }
        );
        if config.options.diploid {
            print!("{} snps", snps + amb);
        } else {
            print!("{snps} snps; {amb} ambiguous bases");
        }
        println!("; {} {ins} small insertions totaling {ins_bases} bases, {dels} small deletions totaling {del_bases} bases",
            if config.fixes("indels") { "corrected" } else { "found" });
        for region in self.duplication_events() {
            println!("Large collapsed region: {region} size {}", region.size());
        }
        self.fix_issues(&self.snp_fixes.clone(), config);
        if config.fixes("gaps") {
            let gaps = self.gaps();
            if !gaps.is_empty() {
                println!("# Attempting to fill gaps");
            }
            for gap in gaps {
                self.reassemble(&gap, true, bams, novel, config)?;
            }
        }
        if config.fixes("local") {
            let breaks = self.possible_breaks();
            if !breaks.is_empty() {
                println!("# Attempting to fix local continuity breaks");
            }
            for region in breaks {
                self.reassemble(&region, false, bams, novel, config)?;
            }
        }
        let fixes = [&self.small_fixes[..], &self.big_fixes[..]].concat();
        self.fix_issues(&fixes, config);
        Ok(())
    }

    fn reassemble(
        &mut self,
        issue: &Region,
        is_gap: bool,
        bams: &[BamFile],
        novel: &[Vec<u8>],
        config: &Config,
    ) -> io::Result<()> {
        let mut filler = GapFiller::new(self, bams, novel, config);
        let fix = if is_gap {
            filler.fill_gap(issue)?
        } else {
            filler.fix_break(issue)?
        };
        let repeat = filler.tandem_repeat;
        if fix.0 > 0 && (is_gap || fix.1.len().max(fix.2.len()) > 10) {
            self.log_fix(
                issue,
                &fix,
                if is_gap { issue.size() } else { 0 },
                &repeat,
                config,
            );
            self.big_fixes.insert(0, fix);
        } else if !is_gap && (config.options.verbose || fix.0 == 0) {
            print!("# ");
            self.log_fix(issue, &fix, 0, &repeat, config);
        }
        Ok(())
    }

    pub fn close_circle(
        &mut self,
        length: i32,
        bams: &[BamFile],
        novel: &[Vec<u8>],
        config: &Config,
    ) -> io::Result<()> {
        println!("# Attempting to close circle");
        print!("fix circle: {} {length}", self.name());
        let mut filler = GapFiller::new(self, bams, novel, config);
        let solutions = filler.close_circle(length)?;
        if solutions.is_empty() {
            print!(" NoSolution");
            if !filler.tandem_repeat.is_empty() {
                print!(" TandemRepeat {}", filler.tandem_repeat.len());
            }
        } else {
            print!(" ClosedCircle");
            let mut size = self.size() as i32;
            for (loc, was, patch) in &solutions {
                print!(" {loc} -{} +{}", was.len(), patch.len());
                size += patch.len() as i32 - was.len() as i32;
            }
            print!(" {size}");
            self.big_fixes.extend(solutions);
        }
        println!();
        Ok(())
    }

    pub fn log_fix(
        &mut self,
        region: &Region,
        (loc, reference, patch): &Fix,
        gap_size: usize,
        repeat: &[u8],
        config: &Config,
    ) {
        let n_ref = reference.iter().filter(|&&b| b == b'N').count();
        let n_patch = patch.iter().filter(|&&b| b == b'N').count();
        let kind = if gap_size > 0 { "gap" } else { "break" };
        print!(
            "fix {kind}: {region} {loc} -{} +{}",
            reference.len() - n_ref,
            patch.len() - n_patch
        );
        if config.options.verbose {
            print!(" {} {}", display_patch(reference), display_patch(patch));
        }
        let status = if *loc == 0 {
            "NoSolution"
        } else if gap_size == 0 && reference.is_empty() && patch.is_empty() {
            "NoChange"
        } else if gap_size == 0 && n_patch == 0 {
            "BreakFix"
        } else if n_patch > 0 && n_ref == 0 {
            "OpenedGap"
        } else if gap_size > 0 && n_ref == gap_size && n_patch == 0 {
            "ClosedGap"
        } else if gap_size > 0 {
            "PartialFill"
        } else {
            "Unknown!"
        };
        let record = if repeat.is_empty() {
            println!(" {status}");
            status
        } else {
            println!(" {status} TandemRepeat {}", repeat.len());
            "TandemRepeat"
        };
        if let Some((_, entry)) = self.reassembly_fixes.iter_mut().find(|(r, _)| r == region) {
            *entry = record.into();
        } else {
            self.reassembly_fixes.push((region.clone(), record.into()));
        }
    }

    pub fn log_change(&self, index: usize, kind: ChangeKind, config: &Config) {
        let locus = self.region.locus(index);
        let reference = self.ref_base(locus);
        let pileup = &self.pileup_region.as_ref().unwrap().pileups[index];
        let call = pileup.base_call(config.options.oldindel);
        let (label, from, to) = match kind {
            ChangeKind::Snp => ("snp", vec![reference], vec![call.base]),
            ChangeKind::Ins => ("ins", Vec::new(), call.insertion.to_vec()),
            ChangeKind::Del => ("del", call.deletion.to_vec(), Vec::new()),
            ChangeKind::Amb if reference != call.base => ("amb", vec![reference], vec![call.base]),
            ChangeKind::Amb => return,
        };
        print!(
            "{} {locus} {label} {} {}",
            self.name(),
            display_patch(&from),
            display_patch(&to)
        );
        if config.options.debug {
            print!(" {}", pileup.describe(config.options.oldindel));
        }
        println!();
    }

    pub fn identify_issue_regions(&self, config: &Config) {
        let dist = NormalDistribution::new(&self.coverage, 2);
        println!(
            "# size={} medianCoverage={:?} meanCoverage={:?}",
            self.size(),
            dist.median,
            dist.mean
        );
        let debug = config.options.debug;
        Self::pretty_log_regions("Gaps", &self.gaps(), debug);
        Self::pretty_log_regions("LowCoverage", &self.low_coverage_regions(), debug);
        Self::pretty_log_regions("HighCN", &self.high_copy_number_regions(), debug);
        Self::pretty_log_regions("Break?", &self.possible_breaks(), debug);
        Self::pretty_log_regions("Clip?", &self.clipping_regions(), debug);
        Self::pretty_log_regions(
            "CollapsedRepeat?",
            &self.possible_collapsed_repeats(),
            debug,
        );
        Self::pretty_log_regions("Ambiguous", &self.ambiguous_regions(), debug);
    }

    pub fn pretty_log_regions(label: &str, regions: &[Region], debug: bool) {
        if regions.is_empty() {
            return;
        }
        print!(
            "# {label} n={} bases={}",
            regions.len(),
            regions.iter().map(Region::size).sum::<usize>()
        );
        if debug {
            for region in regions {
                print!("  {}-{}", region.start, region.stop);
            }
        }
        println!();
    }

    pub fn fix_fix_list(mut fixes: Vec<Fix>) -> Vec<Fix> {
        fixes.sort_by_key(|fix| fix.0);
        let mut fixes = fixes.into_iter();
        let Some(mut pending) = fixes.next() else {
            return Vec::new();
        };
        let mut resolved = Vec::new();
        for next in fixes {
            let end = pending.0 + pending.1.len().saturating_sub(1) as i32;
            if end < next.0 {
                resolved.push(pending);
                pending = next;
            } else if next.1.len() + next.2.len() > pending.1.len() + pending.2.len() {
                pending = next;
            }
        }
        resolved.push(pending);
        resolved
    }

    pub fn fix_issues(&mut self, list: &[Fix], config: &Config) {
        for (locus, from, to) in Self::fix_fix_list(list.to_vec()).into_iter().rev() {
            if config.options.debug {
                println!(
                    "Fix ({locus},{},{})",
                    String::from_utf8_lossy(&from),
                    String::from_utf8_lossy(&to)
                );
            }
            let index = self.region.index(locus);
            let ref_bases = self.ref_sub_string(locus, from.len());
            if from.len() == to.len() {
                for (offset, (&reference, &old)) in ref_bases.iter().zip(&from).enumerate() {
                    if reference != old {
                        println!(
                            "Fix mismatch: loc={} ref={} was={}",
                            locus + offset as i32,
                            char::from(reference),
                            char::from(old)
                        );
                    }
                }
                self.bases[index..index + from.len()].copy_from_slice(&to);
            } else {
                if from != ref_bases {
                    println!(
                        "Fix mismatch: loc={locus} ref={} was={}",
                        String::from_utf8_lossy(&ref_bases),
                        String::from_utf8_lossy(&from),
                    );
                }
                let to_len = to.len();
                self.bases.splice(index..index + from.len(), to);
                if config.options.debug {
                    println!("Fixing={} {to_len} {}", from.len(), self.bases.len());
                }
            }
        }
    }

    pub fn fixes(&self) -> Vec<Fix> {
        Self::fix_fix_list(
            [
                &self.snp_fixes[..],
                &self.small_fixes[..],
                &self.big_fixes[..],
            ]
            .concat(),
        )
    }

    pub fn write_changes(
        &self,
        out: &mut (impl Write + ?Sized),
        name: &str,
        offset: i32,
    ) -> io::Result<()> {
        let mut delta = 0;
        for (loc, from, to) in self.fixes() {
            let old = Region::new(self.name(), loc, loc + from.len() as i32 - 1);
            let new_loc = loc + delta + offset;
            let new = Region::new(name, new_loc, new_loc + to.len() as i32 - 1);
            writeln!(
                out,
                "{old} {new} {} {}",
                display_patch(&from),
                display_patch(&to)
            )?;
            delta += to.len() as i32 - from.len() as i32;
        }
        Ok(())
    }

    pub fn write_vcf(&mut self, vcf: &mut Vcf, config: &Config) -> io::Result<()> {
        let all_fixes = self.fixes();
        let all_duplications = self.duplication_events();
        let mut fixes = all_fixes.iter().peekable();
        let mut duplications = all_duplications.iter().peekable();
        for i in 0..self.size() {
            let locus = self.region.locus(i);
            if duplications.peek().is_some_and(|dup| dup.start == locus) {
                vcf.write_dup(self, duplications.next().unwrap())?;
            }
            if fixes.peek().is_some_and(|fix| fix.0 == locus) {
                let fix = fixes.next().unwrap();
                if self.big_fixes.contains(fix) && !self.small_fixes.contains(fix) {
                    vcf.write_fix_record(self, fix)?;
                    self.deleted[i..i + fix.1.len()].fill(true);
                }
            }
            vcf.write_record(self, i, self.deleted[i], true, config)?;
        }
        Ok(())
    }

    pub fn delta(i: usize, values: &[i32], radius: usize) -> i32 {
        (values[i.saturating_sub(radius)] - values[(i + radius).min(values.len() - 1)]).abs()
    }

    pub fn max_break(&self, region: &Region) -> i32 {
        // Pilon's standalone maxBreak uses the locus as the coverage index.
        // The break detection path uses summary_regions with relative indices.
        let mut max_loc = region.start;
        let mut max_delta = self.delta_fraction(max_loc as usize);
        for locus in region.start + 1..=region.stop {
            let delta = self.delta_fraction(locus as usize);
            if delta > max_delta {
                max_loc = locus;
                max_delta = delta;
            }
        }
        max_loc
    }

    pub fn delta_coverage(&self, i: usize, radius: usize) -> i32 {
        Self::delta(i, &self.frag_coverage, radius)
    }

    pub fn delta_physical_coverage(&self, i: usize, radius: usize) -> i32 {
        Self::delta(i, &self.phys_coverage, radius)
    }

    pub fn dip(i: usize, values: &[i32], radius: usize) -> i32 {
        values[i.saturating_sub(radius)] + values[(i + radius).min(values.len() - 1)]
            - 2 * values[i]
    }

    pub fn delta_fraction(&self, i: usize) -> f64 {
        f64::from(self.delta_coverage(i, 100)) / self.mean_frag_coverage
    }

    pub fn dip_coverage(&self, i: usize, radius: usize) -> i32 {
        Self::dip(i, &self.frag_coverage, radius)
    }

    pub fn dip_fraction(&self, i: usize) -> f64 {
        f64::from(self.dip_coverage(i, 100)) / self.mean_frag_coverage
    }

    pub fn near_edge(&self, r: &Region, radius: i32) -> bool {
        r.start - self.region.start < radius || self.region.stop - r.stop < radius
    }

    pub fn summary_regions(&self, test: impl Fn(usize) -> bool, slop: usize) -> Vec<Region> {
        let mut regions = Vec::new();
        let mut current = None;
        for i in 0..=self.size() {
            if i < self.size() && test(i) {
                let (_, last) = current.get_or_insert((i, i));
                *last = i;
            } else if let Some((first, last)) = current {
                if i == self.size() || i > last + slop {
                    let r = Region::new(
                        self.name(),
                        self.region.locus(first),
                        self.region.locus(last),
                    );
                    if !self.near_edge(&r, 100) {
                        regions.push(r);
                    }
                    current = None;
                }
            }
        }
        regions
    }

    pub fn ambiguous_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| self.ambiguous[i], 100)
            .into_iter()
            .filter(|r| r.size() > 1)
            .collect()
    }
    pub fn change_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| self.changed[i] || self.deleted[i], 1)
    }
    pub fn unconfirmed_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| !self.confirmed[i], 100)
    }
    pub fn gaps(&self) -> Vec<Region> {
        self.summary_regions(|i| self.ref_base(self.region.locus(i)) == b'N', 100)
            .into_iter()
            .filter(|r| r.size() >= 10)
            .collect()
    }
    pub fn low_coverage(&self, i: usize) -> bool {
        i64::from(self.coverage[i]) < MIN_MIN_DEPTH && self.ref_base(self.region.locus(i)) != b'N'
    }
    pub fn low_coverage_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| self.low_coverage(i), 100)
    }
    pub fn high_copy_number_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| self.copy_number[i] > 1, 100)
    }
    pub fn high_clipping(&self, i: usize) -> bool {
        i64::from(self.coverage[i]) >= MIN_MIN_DEPTH
            && pct(self.clips[i].into(), self.coverage[i].into()) >= 33
    }
    pub fn clipping_regions(&self) -> Vec<Region> {
        self.summary_regions(|i| self.high_clipping(i), 100)
    }

    pub fn too_bad(&self, i: usize) -> bool {
        let good = i64::from(self.coverage[i]);
        let bad = i64::from(self.bad_coverage[i]);
        pct(bad, good + bad) > self.pct_bad_overall() + 20
    }

    pub fn pct_bad_overall(&self) -> i64 {
        *self.pct_bad_overall.get_or_init(|| {
            let good: i64 = self.coverage.iter().map(|&n| i64::from(n)).sum();
            let bad: i64 = self.bad_coverage.iter().map(|&n| i64::from(n)).sum();
            let percent = pct(bad, good + bad);
            if self.verbose {
                println!("pctBadOverall: {bad} {good} {percent}");
            }
            percent
        })
    }

    pub fn breakp(&self, i: usize) -> bool {
        self.low_coverage(i)
            || self.high_clipping(i)
            || self.too_bad(i)
            || self.dip_fraction(i) >= 1.5
    }

    pub fn possible_breaks(&self) -> Vec<Region> {
        let gaps = self.gaps();
        self.summary_regions(|i| self.breakp(i), 200)
            .into_iter()
            .filter(|region| !region.near_any(&gaps, 300))
            .collect()
    }

    pub fn possible_collapsed_repeats(&self) -> Vec<Region> {
        self.high_copy_number_regions()
            .into_iter()
            .filter(|r| {
                self.delta_fraction(self.region.index(r.start)) >= 0.5
                    && self.delta_fraction(self.region.index(r.stop)) >= 0.5
            })
            .collect()
    }

    pub fn duplication_events(&self) -> Vec<Region> {
        self.summary_regions(|i| self.copy_number[i] > 1, 2000)
            .into_iter()
            .filter(|r| r.size() > 10_000)
            .collect()
    }

    pub fn kmer_copy_number(&self, k: usize) -> Vec<i32> {
        let sequence = self.bases.to_ascii_uppercase();
        let mut counts = BTreeMap::new();
        for kmer in sequence.windows(k) {
            *counts.entry(kmer).or_default() += 1;
        }
        let mut copy_number = vec![0; self.size()];
        for (i, kmer) in sequence.windows(k).enumerate() {
            if let Some(out) = copy_number.get_mut(i + k / 2) {
                *out = counts[kmer];
            }
        }
        copy_number
    }
}

pub fn display_patch(bases: &[u8]) -> std::borrow::Cow<'_, str> {
    if bases.is_empty() {
        ".".into()
    } else {
        String::from_utf8_lossy(bases)
    }
}
