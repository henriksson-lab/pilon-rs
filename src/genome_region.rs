// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GenomeRegion.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet},
    io::{self, Write},
    sync::{Arc, OnceLock},
};

use crate::{
    bam_file::{has_long_reads, BamFile, BamType, PileupCounts, ReadType},
    bases,
    gap_filler::GapFiller,
    normal_distribution::NormalDistribution,
    pile_up_region::{nanopore_exclude, PileUpRegion},
    pilon::{Config, MIN_MIN_DEPTH},
    region::Region,
    utils::{java_fixed, pct},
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

/// Part of a contig, with the evidence for each base in vectors of its size. These
/// vectors are emptied after polishing unless `Options::tracks` is set, which only the
/// file-based API accepts. Methods that need them then return an error, or panic if
/// they have no way to return one.
pub struct GenomeRegion {
    pub region: Region,
    /// The whole contig in upper case.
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
    pub weighted_mq: Vec<i16>,
    pub gc: Vec<i8>,
    pub changes: BTreeMap<usize, ChangeKind>,
    pub snp_fixes: Vec<Fix>,
    pub small_fixes: Vec<Fix>,
    pub big_fixes: Vec<Fix>,
    /// The fixes that close a circle, the deletion at the start first.
    circle_fixes: Vec<Fix>,
    /// Indexes of called indels that a larger fix already contains.
    superseded: BTreeSet<usize>,
    /// Called indels when they are not being fixed.
    unfixed_indels: Vec<Fix>,
    /// Set when motifs are excluded: whether that includes the Nanopore motif.
    excluded_motifs: Option<bool>,
    pub reassembly_fixes: Vec<(Region, String)>,
    pub bams: Vec<usize>,
    mean_frag_coverage: f64,
    pct_bad_overall: OnceLock<i64>,
    verbose: bool,
}

impl GenomeRegion {
    /// Prepare a region of a contig. Coordinates are one-based and inclusive.
    pub fn new(region: Region, contig: &[u8]) -> io::Result<Self> {
        Self::with_reference(region, contig, contig.to_ascii_uppercase().into())
    }

    /// Like `new`, sharing an upper-case copy of the contig between regions.
    pub(crate) fn with_reference(
        region: Region,
        contig: &[u8],
        contig_bases: Arc<[u8]>,
    ) -> io::Result<Self> {
        let n = region.size();
        let bases = usize::try_from(region.start)
            .ok()
            .and_then(|start| contig.get(start.checked_sub(1)?..usize::try_from(region.stop).ok()?))
            .filter(|bases| !bases.is_empty() && contig.len() == contig_bases.len())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("region {region} is outside its contig"),
                )
            })?
            .to_vec();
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
            circle_fixes: Vec::new(),
            superseded: BTreeSet::new(),
            unfixed_indels: Vec::new(),
            excluded_motifs: None,
            reassembly_fixes: Vec::new(),
            bams: Vec::new(),
            mean_frag_coverage: 0.0,
            pct_bad_overall: OnceLock::new(),
            verbose: false,
        };
        result.compute_gc();
        Ok(result)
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

    /// Contig bases from one locus up to, but not including, another.
    pub fn ref_slice(&self, start: i32, stop: i32) -> &[u8] {
        &self.contig_bases[(start - 1) as usize..(stop - 1) as usize]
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

    pub fn long_read_only(&self, all: &[BamFile]) -> bool {
        has_long_reads(all) && self.frag_bams(all).next().is_none()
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

    /// Free the evidence for each base, which only tracks need after polishing.
    pub(crate) fn release_evidence(&mut self) {
        self.confirmed = Vec::new();
        self.ambiguous = Vec::new();
        self.changed = Vec::new();
        self.deleted = Vec::new();
        self.excluded = Vec::new();
        self.bad_coverage = Vec::new();
        self.clips = Vec::new();
        self.copy_number = Vec::new();
        self.coverage = Vec::new();
        self.insert_size = Vec::new();
        self.phys_coverage = Vec::new();
        self.frag_coverage = Vec::new();
        self.weighted_qual = Vec::new();
        self.weighted_mq = Vec::new();
        self.gc = Vec::new();
    }

    /// Whether the evidence for each base is still there.
    pub(crate) fn check_evidence(&self) -> io::Result<()> {
        if self.confirmed.len() == self.size() {
            return Ok(());
        }
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "polishing keeps the evidence for each base only if the tracks option is set",
        ))
    }

    /// Percentage of G and C around each base. Other than A, C, G and T, bases are
    /// neutral: they leave the count for their slot in the window as it was.
    fn compute_gc(&mut self) {
        const WINDOW: usize = 100;
        const HALF: usize = WINDOW / 2;
        let contig = &self.contig_bases;
        let first = self.region.start as usize - 1;
        let stop = self.region.stop as usize;

        // Start where every slot in the window has been set before the first count.
        let mut begin = first;
        let mut slots = [false; WINDOW];
        let mut missing = WINDOW;
        while begin > 0 && missing > 0 {
            begin -= 1;
            let slot = &mut slots[begin % WINDOW];
            if !*slot && matches!(contig[begin], b'A' | b'C' | b'G' | b'T') {
                *slot = true;
                missing -= 1;
            }
        }

        let mut window: [i8; WINDOW] = std::array::from_fn(|i| i8::from(i % 2 == 0));
        let mut count = HALF as i8;
        for i in begin..(stop + HALF).min(contig.len()) {
            let old = &mut window[i % WINDOW];
            let gc = match contig[i] {
                base if Self::is_gc(base) => 1,
                b'A' | b'T' => 0,
                _ => *old,
            };
            count += gc - *old;
            *old = gc;
            // The first and last bases have no centered window of their own.
            let center = if i >= HALF { i - HALF } else { i };
            for at in [center, i] {
                if (first..stop).contains(&at) && (at == center || i + HALF >= contig.len()) {
                    self.gc[at - first] = count;
                }
            }
        }
    }

    /// Running mean over a window. The ends repeat the nearest full window.
    pub fn smooth(input: &[i32], window: usize) -> Vec<i32> {
        let window = window.max(1);
        let mut result = vec![0; input.len()];
        let half = window / 2;
        let mut sum = 0i64;
        for (i, &v) in input.iter().enumerate() {
            sum += i64::from(v);
            if i >= window {
                sum -= i64::from(input[i - window]);
            }
            if i + 1 >= window {
                result[i - half] = ((sum + half as i64) / window as i64) as i32;
            }
        }
        let length = result.len();
        if length >= window {
            let first = result[window - 1 - half];
            let last = result[length - half - 1];
            result[..window - 1 - half].fill(first);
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
        log!("{} {}: ", bam.bam_type.name(), bam.path.display());
        let pileup = self.pileup_region.as_mut().ok_or_else(missing_pileups)?;
        let before = if bam.bam_type == BamType::Jumps {
            Vec::new()
        } else {
            pileup.pileups.iter().map(|pu| pu.depth() as i32).collect()
        };
        let (coverage, counts) = bam.collect_pileup(pileup, &self.contig_bases, config)?;
        logln!("coverage {coverage}");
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

    /// Length of the run of equal contig bases that starts here, counted up to 4.
    pub fn homo_run(&self, locus: i32) -> usize {
        let tail = &self.contig_bases[locus as usize - 1..];
        tail.iter()
            .take(4)
            .take_while(|&&base| base == tail[0])
            .count()
    }

    pub fn nanopore_exclude(&self, locus: i32) -> bool {
        nanopore_exclude(&self.contig_bases, locus as usize - 1)
    }

    pub fn long_read_change_filter(&self, locus: i32, nanopore: bool) -> bool {
        self.homo_run(locus) < 4 && (!nanopore || !self.nanopore_exclude(locus))
    }

    pub fn exclude_motifs(&mut self, nanopore: bool) {
        for i in 0..self.size() {
            self.excluded[i] = self.has_motif(self.region.locus(i), nanopore);
        }
        self.excluded_motifs = Some(nanopore);
    }

    /// Whether long reads are unreliable here.
    fn has_motif(&self, locus: i32, nanopore: bool) -> bool {
        self.homo_run(locus) >= 4 || (nanopore && self.nanopore_exclude(locus))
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

    pub fn post_process(&mut self, bams: &[BamFile], config: &Config) -> io::Result<()> {
        self.check_evidence()?;
        self.verbose = config.options.verbose;
        if self.long_read_only(bams) {
            let nanopore = self.nanopore_bams(bams).next().is_some();
            self.exclude_motifs(nanopore);
        }
        let size = self.size();
        let Some(pileup) = &mut self.pileup_region else {
            return Err(missing_pileups());
        };
        pileup.post_process();
        let coverage = pileup.coverage();
        self.min_depth = if config.options.mindepth >= 1.0 {
            config.options.mindepth as i64
        } else {
            ((config.options.mindepth * coverage as f64).round() as i64).max(MIN_MIN_DEPTH)
        };
        logln!(
            "Total Reads: {}, Coverage: {coverage}, minDepth: {}",
            pileup.read_count,
            self.min_depth
        );
        if pileup.read_count == 0 {
            return Ok(());
        }
        let fix_amb = config.options.iupac || config.fixes("amb");
        let mut changes = Vec::new();
        for i in 0..size {
            let pu = &pileup.pileups[i];
            let n = pu.depth();
            let call = pu.base_call(config.options.oldindel);
            let reference = self.contig_bases[(self.region.locus(i) - 1) as usize];
            self.coverage[i] = n as i32;
            self.bad_coverage[i] = pu.bad_pair;
            self.phys_coverage[i] = pu.phys_cov;
            self.insert_size[i] = pu.insert_size;
            self.weighted_qual[i] = pu.weighted_qual() as i8;
            self.weighted_mq[i] = pu.weighted_mq() as i16;
            self.clips[i] = pu.clips;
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
                changes.push((i, kind));
            }
        }
        for (index, kind) in changes {
            self.add_change(index, kind);
        }
        let dist = NormalDistribution::new(&self.frag_coverage, 2);
        self.mean_frag_coverage = dist.mean;
        if config.options.verbose {
            logln!(
                "Frag coverage mean={:?}, median={:?}",
                dist.mean,
                NormalDistribution::median(&self.frag_coverage)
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
        Ok(())
    }

    pub fn identify_and_fix_issues(
        &mut self,
        bams: &[BamFile],
        novel: &[Vec<u8>],
        config: &Config,
    ) -> io::Result<()> {
        self.check_evidence()?;
        if config.options.verbose {
            logln!("# IdentifyIssues: {}", self.region);
            self.identify_issue_regions(config);
        }
        let mut snps = 0;
        let mut amb = 0;
        let (mut ins, mut ins_bases, mut dels, mut del_bases) = (0, 0, 0, 0);
        let pileups = &self
            .pileup_region
            .as_ref()
            .ok_or_else(missing_pileups)?
            .pileups;
        for index in self.change_list() {
            let kind = self.changes[&index];
            let locus = self.region.locus(index);
            let reference = self.ref_base(locus);
            let call = pileups[index].base_call(config.options.oldindel);
            // A deletion that began before this region is judged by its first base.
            let excluded = match self.excluded_motifs {
                Some(nanopore) if call.deletion_before > 0 => {
                    self.has_motif(locus - call.deletion_before as i32, nanopore)
                }
                _ => self.excluded[index],
            };
            if !excluded {
                match kind {
                    ChangeKind::Snp => {
                        if config.fixes("snps") {
                            self.snp_fixes
                                .push((locus, vec![reference], vec![call.base]));
                        }
                        snps += 1;
                    }
                    ChangeKind::Amb => {
                        if config.fixes("snps") && !has_long_reads(bams) {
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
                        // The base after it can be wrong as well.
                        let substitution = config.fixes("snps")
                            && call.homo
                            && call.base != reference
                            && call.score > 0;
                        let (mut from, mut to) = (Vec::new(), call.insertion.to_vec());
                        if substitution {
                            from.push(reference);
                            to.push(call.base);
                        }
                        if config.fixes("indels") {
                            self.small_fixes.push((locus, from, to));
                        } else {
                            if substitution {
                                self.snp_fixes.push((locus, from, vec![call.base]));
                            }
                            let inserted = call.insertion.to_vec();
                            self.unfixed_indels.push((locus, Vec::new(), inserted));
                        }
                        ins += 1;
                        ins_bases += call.insertion.len();
                    }
                    ChangeKind::Del => {
                        let fix = (locus, call.deletion.to_vec(), Vec::new());
                        if config.fixes("indels") {
                            self.small_fixes.push(fix);
                        } else {
                            self.unfixed_indels.push(fix);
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
        logln!(
            "Confirmed {confirmed} of {non_n} bases ({}%)",
            java_fixed(confirmed as f64 * 100.0 / non_n as f64, 2)
        );
        log!(
            "{} ",
            if config.fixes("snps") {
                "Corrected"
            } else {
                "Found"
            }
        );
        if config.options.diploid {
            log!("{} snps", snps + amb);
        } else {
            log!("{snps} snps; {amb} ambiguous bases");
        }
        logln!("; {} {ins} small insertions totaling {ins_bases} bases, {dels} small deletions totaling {del_bases} bases",
            if config.fixes("indels") { "corrected" } else { "found" });
        for region in self.duplication_events() {
            logln!("Large collapsed region: {region} size {}", region.size());
        }
        self.fix_issues(&self.snp_fixes.clone(), config);
        if config.fixes("gaps") {
            let gaps = self.gaps();
            if !gaps.is_empty() {
                logln!("# Attempting to fill gaps");
            }
            for gap in gaps {
                self.reassemble(&gap, true, bams, novel, config)?;
            }
        }
        if config.fixes("local") {
            let breaks = self.possible_breaks();
            if !breaks.is_empty() {
                logln!("# Attempting to fix local continuity breaks");
            }
            for region in breaks {
                self.reassemble(&region, false, bams, novel, config)?;
            }
        }
        self.resolve_fixes();
        let fixes = [&self.small_fixes[..], &self.big_fixes[..]].concat();
        self.fix_issues(&fixes, config);
        Ok(())
    }

    /// Drop fixes that would undo or repeat part of a larger one.
    fn resolve_fixes(&mut self) {
        let last = |fix: &Fix| fix.0 + fix.1.len().max(1) as i32 - 1;
        // Closing a circle takes both of its fixes, so nothing may displace one.
        let circle = &self.circle_fixes;
        self.big_fixes.retain(|fix| {
            circle.contains(fix)
                || !circle
                    .iter()
                    .any(|part| part.0 <= last(fix) && fix.0 <= last(part))
        });
        self.big_fixes = Self::fix_fix_list(std::mem::take(&mut self.big_fixes));
        self.join_neighbors();
        let circle = &self.circle_fixes;

        let big = &self.big_fixes;
        let replaced = |fix: &Fix| {
            big.iter()
                .any(|(at, from, _)| (*at..at + from.len() as i32).contains(&fix.0))
        };
        self.snp_fixes.retain(|fix| !replaced(fix));
        let (bases, region) = (&self.bases, &self.region);
        // The range of loci, from the first to one past the last, where an indel
        // can equally be placed, given the bases after substitutions.
        let placements = |(at, from, to): &Fix| {
            let index = region.index(*at);
            let (mut left, mut right) = (0, 0);
            if from.is_empty() != to.is_empty() {
                let event = if from.is_empty() { to } else { from };
                let equal = |(a, b): &(&u8, &u8)| a.eq_ignore_ascii_case(b);
                let before = bases[..index].iter().rev();
                let after = bases[index + from.len()..].iter();
                left = (before.zip(event.iter().rev().cycle()))
                    .take_while(equal)
                    .count();
                right = after.zip(event.iter().cycle()).take_while(equal).count();
            }
            (at - left as i32, at + (from.len() + right) as i32)
        };
        // Reassembly already corrected an indel if its own change starts or ends
        // where the indel can equally be placed.
        let is_corrected = |fix: &Fix| {
            let (start, end) = placements(fix);
            big.iter()
                .filter(|&part| circle.first() != Some(part))
                .map(placements)
                .any(|(first, last)| start <= last && end >= first)
        };
        let superseded = &mut self.superseded;
        for fix in &self.unfixed_indels {
            if is_corrected(fix) {
                superseded.insert(region.index(fix.0));
            }
        }
        let mut moved = Vec::new();
        self.small_fixes.retain(|fix| {
            let (at, from, to) = fix;
            if from.len() == to.len() {
                return !replaced(fix);
            }
            let (start, end) = placements(fix);
            let corrected = is_corrected(fix);
            // The start of a circle is cut at a fixed place instead.
            let cut = circle.first().map_or(0, |part| part.1.len() as i32);
            if !corrected && start > cut {
                return true;
            }
            superseded.insert(region.index(*at));
            let place = end - from.len() as i32;
            if !corrected && place > cut {
                // It is not in the part that is cut off if placed further right.
                let shift = |event: &[u8]| {
                    let mut event = event.to_vec();
                    if !event.is_empty() {
                        let steps = (place - at) as usize % event.len();
                        event.rotate_left(steps);
                    }
                    event
                };
                moved.push((place, shift(from), shift(to)));
            }
            false
        });
        self.big_fixes.extend(moved);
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
            log!("# ");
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
        logln!("# Attempting to close circle");
        log!("fix circle: {} {length}", self.name());
        let mut filler = GapFiller::new(self, bams, novel, config);
        let solutions = filler.close_circle(length)?;
        if solutions.is_empty() {
            log!(" NoSolution");
            if !filler.tandem_repeat.is_empty() {
                log!(" TandemRepeat {}", filler.tandem_repeat.len());
            }
        } else {
            log!(" ClosedCircle");
            let mut size = self.size() as i32;
            for (loc, was, patch) in &solutions {
                log!(" {loc} -{} +{}", was.len(), patch.len());
                size += patch.len() as i32 - was.len() as i32;
            }
            log!(" {size}");
            self.circle_fixes.clone_from(&solutions);
            self.big_fixes.extend(solutions);
        }
        logln!();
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
        log!(
            "fix {kind}: {region} {loc} -{} +{}",
            reference.len() - n_ref,
            patch.len() - n_patch
        );
        if config.options.verbose {
            log!(" {} {}", display_patch(reference), display_patch(patch));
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
            logln!(" {status}");
            status
        } else {
            logln!(" {status} TandemRepeat {}", repeat.len());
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
        let Some(pileup) = self.pileup_region.as_ref().map(|region| &region[index]) else {
            return;
        };
        let call = pileup.base_call(config.options.oldindel);
        let (label, from, to) = match kind {
            ChangeKind::Snp => ("snp", vec![reference], vec![call.base]),
            ChangeKind::Ins => ("ins", Vec::new(), call.insertion.to_vec()),
            ChangeKind::Del => ("del", call.deletion.to_vec(), Vec::new()),
            ChangeKind::Amb if reference != call.base => ("amb", vec![reference], vec![call.base]),
            ChangeKind::Amb => return,
        };
        log!(
            "{} {locus} {label} {} {}",
            self.name(),
            display_patch(&from),
            display_patch(&to)
        );
        if config.options.debug {
            log!(" {}", pileup.describe(config.options.oldindel));
        }
        logln!();
    }

    pub fn identify_issue_regions(&self, config: &Config) {
        let dist = NormalDistribution::new(&self.coverage, 2);
        logln!(
            "# size={} medianCoverage={:?} meanCoverage={:?}",
            self.size(),
            NormalDistribution::median(&self.coverage),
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
        log!(
            "# {label} n={} bases={}",
            regions.len(),
            regions.iter().map(Region::size).sum::<usize>()
        );
        if debug {
            for region in regions {
                log!("  {}-{}", region.start, region.stop);
            }
        }
        logln!();
    }

    /// The number of bases that two reassemblies both add (true) or both remove
    /// (false), the first at its end and the second at its start.
    fn shared_change(prior: &Fix, next: &Fix, middle: &[u8]) -> Option<(usize, bool)> {
        let mut best: Option<(usize, usize, bool)> = None;
        let changes = [
            (&prior.2, &next.2, &prior.1, &next.1, true),
            (&prior.1, &next.1, &prior.2, &next.2, false),
        ];
        for (before, after, other_before, other_after, added) in changes {
            for n in 1..=before.len().min(after.len()) {
                // Having the bases before or after the middle is the same.
                let shared = before[before.len() - n..].iter().chain(middle);
                if !shared.eq(middle.iter().chain(&after[..n]))
                    || !added && after[..n].contains(&b'N')
                {
                    continue;
                }
                // Several lengths can fit. Past the right one, both fixes go on like
                // the bases that they replace. If those are Ns, the longest is right.
                let left = before.iter().rev().skip(n).zip(other_before.iter().rev());
                let right = after.iter().skip(n).zip(other_after);
                let score = left.take_while(|(a, b)| a == b).count()
                    + right.take_while(|(a, b)| a == b).count();
                if best
                    .is_none_or(|(other, _, kind)| score > other || score == other && kind == added)
                {
                    best = Some((score, n, added));
                }
            }
        }
        best.map(|(_, n, added)| (n, added))
    }

    /// Join neighboring reassemblies that both correct the same place, one at its
    /// end and the other at its start.
    fn join_neighbors(&mut self) {
        let mut joined: Vec<Fix> = Vec::new();
        for next in std::mem::take(&mut self.big_fixes) {
            let circle = &self.circle_fixes;
            let prior = joined.last_mut().filter(|prior| {
                !circle.contains(prior) && !circle.contains(&next) && next.0 - prior.0 < 10_000
            });
            if let Some(prior) = prior {
                let end = prior.0 + prior.1.len() as i32;
                let middle = self.sub_string(end, (next.0 - end).max(0) as usize);
                if let Some((n, added)) = Self::shared_change(prior, &next, &middle) {
                    prior.1.extend(self.ref_sub_string(end, middle.len()));
                    prior.2.extend(middle);
                    if added {
                        prior.2.extend(&next.2[n..]);
                    } else {
                        prior.2.extend(&next.1[..n]);
                        prior.2.extend(next.2);
                    }
                    prior.1.extend(next.1);
                    continue;
                }
            }
            joined.push(next);
        }
        self.big_fixes = joined;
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
            let inserts_before =
                |a: &Fix, b: &Fix| a.0 == b.0 && a.1.is_empty() && b.1.len() == 1 && b.2.len() == 1;
            if inserts_before(&next, &pending) {
                resolved.push(next);
            } else if end < next.0 || inserts_before(&pending, &next) {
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
        let fixes = Self::fix_fix_list(list.to_vec());
        let mut length = self.bases.len();
        for (locus, from, to) in fixes.iter().rev() {
            if config.options.debug {
                logln!(
                    "Fix ({locus},{},{})",
                    String::from_utf8_lossy(from),
                    String::from_utf8_lossy(to)
                );
            }
            let ref_bases = self.ref_sub_string(*locus, from.len());
            if from.len() == to.len() {
                for (offset, (&reference, &old)) in ref_bases.iter().zip(from).enumerate() {
                    if reference != old {
                        logln!(
                            "Fix mismatch: loc={} ref={} was={}",
                            locus + offset as i32,
                            char::from(reference),
                            char::from(old)
                        );
                    }
                }
            } else {
                if *from != ref_bases {
                    logln!(
                        "Fix mismatch: loc={locus} ref={} was={}",
                        String::from_utf8_lossy(&ref_bases),
                        String::from_utf8_lossy(from),
                    );
                }
                length = length + to.len() - from.len();
                if config.options.debug {
                    logln!("Fixing={} {} {length}", from.len(), to.len());
                }
            }
        }
        if fixes.is_empty() {
            return;
        }
        let mut bases = Vec::with_capacity(length);
        let mut copied = 0;
        for (locus, from, to) in &fixes {
            let index = self.region.index(*locus);
            bases.extend_from_slice(&self.bases[copied..index]);
            bases.extend_from_slice(to);
            copied = index + from.len();
        }
        bases.extend_from_slice(&self.bases[copied..]);
        self.bases = bases;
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
        self.check_evidence()?;
        let all_fixes = self.fixes();
        let all_duplications = self.duplication_events();
        let mut fixes = all_fixes.iter().peekable();
        let mut duplications = all_duplications.iter().peekable();
        for i in 0..self.size() {
            let locus = self.region.locus(i);
            if let Some(dup) = duplications.next_if(|dup| dup.start == locus) {
                vcf.write_dup(self, dup)?;
            }
            while let Some(fix) = fixes.next_if(|fix| fix.0 == locus) {
                if self.big_fixes.contains(fix) && !self.small_fixes.contains(fix) {
                    vcf.write_fix_record(self, fix)?;
                    let end = (i + fix.1.len()).min(self.deleted.len());
                    self.deleted[i..end].fill(true);
                }
            }
            let embedded = self.deleted[i] || self.superseded.contains(&i);
            // Indels at an N are not applied.
            let indel_ok = self.ref_bases()[i] != b'N';
            vcf.write_record(self, i, embedded, indel_ok, config)?;
        }
        // Closing a circle can add bases after the last one.
        for fix in fixes {
            vcf.write_fix_record(self, fix)?;
        }
        Ok(())
    }

    pub fn delta(i: usize, values: &[i32], radius: usize) -> i32 {
        (values[i.saturating_sub(radius)] - values[i.saturating_add(radius).min(values.len() - 1)])
            .abs()
    }

    pub fn max_break(&self, region: &Region) -> i32 {
        let fraction = |locus| self.delta_fraction(self.region.index(locus));
        let mut max_loc = region.start;
        let mut max_delta = fraction(max_loc);
        for locus in region.start + 1..=region.stop {
            let delta = fraction(locus);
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
        values[i.saturating_sub(radius)] + values[i.saturating_add(radius).min(values.len() - 1)]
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
                logln!("pctBadOverall: {bad} {good} {percent}");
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
        if k == 0 {
            return vec![0; self.size()];
        }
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

fn missing_pileups() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "initialize the region's pileups first",
    )
}

pub fn display_patch(bases: &[u8]) -> std::borrow::Cow<'_, str> {
    if bases.is_empty() {
        ".".into()
    } else {
        String::from_utf8_lossy(bases)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fix(at: i32, from: &str, to: &str) -> Fix {
        (at, from.into(), to.into())
    }

    fn resolved(small: &[Fix], big: &[Fix], circle: &[Fix]) -> Vec<Fix> {
        let contig = b"ACGTTTTGCACCATGCAAGT";
        let mut region = GenomeRegion::new(Region::new("c", 1, 20), contig).unwrap();
        region.small_fixes = small.to_vec();
        region.big_fixes = [circle, big].concat();
        region.circle_fixes = circle.to_vec();
        region.resolve_fixes();
        region.fixes()
    }

    #[test]
    fn indels_inside_a_reassembled_change_are_applied_once() {
        // The T run is 4-7, so an indel at 4 can equally be placed at 8.
        let big = [fix(8, "GCA", "TGGGGCA")];
        assert_eq!(resolved(&[fix(4, "", "T")], &big, &[]), big);
        assert_eq!(resolved(&[fix(4, "T", "")], &big, &[]), big);
        assert_eq!(resolved(&[fix(3, "", "A")], &big, &[]).len(), 2);
        // The large insertion can also be placed at 7, but no further.
        let big = [fix(8, "", "CCCCT")];
        assert_eq!(resolved(&[fix(7, "", "A")], &big, &[]), big);
        assert_eq!(resolved(&[fix(6, "", "A")], &big, &[]).len(), 2);
    }

    #[test]
    fn unfixed_indels_inside_a_reassembled_change_are_marked() {
        let mut region =
            GenomeRegion::new(Region::new("c", 1, 20), b"ACGTTTTGCACCATGCAAGT").unwrap();
        region.unfixed_indels = vec![fix(4, "T", ""), fix(15, "G", "")];
        region.big_fixes = vec![fix(8, "GCA", "TGGGGCA")];
        region.resolve_fixes();
        assert_eq!(region.superseded, BTreeSet::from([3]));
    }

    #[test]
    fn bases_missing_between_two_reassemblies_are_added_once() {
        // Both add a T to the run at 4-7, one before it and one after it.
        let big = [fix(2, "CG", "CCGT"), fix(8, "GC", "TGAC")];
        assert_eq!(
            resolved(&[], &big, &[]),
            [fix(2, "CGTTTTGC", "CCGTTTTTGAC")]
        );
        let big = [fix(2, "CG", "CCGA"), fix(8, "GC", "TGAC")];
        assert_eq!(resolved(&[], &big, &[]), big);
    }

    #[test]
    fn bases_left_out_by_two_reassemblies_are_removed_once() {
        // Both remove a T from the run at 4-7.
        let big = [fix(2, "CGT", "CCG"), fix(7, "TGC", "GAC")];
        assert_eq!(resolved(&[], &big, &[]), [fix(2, "CGTTTTGC", "CCGTTTGAC")]);
    }

    #[test]
    fn circle_fixes_are_kept_together() {
        let circle = [fix(1, "ACGT", ""), fix(21, "", "GG")];
        let other = fix(4, "TTT", "AAAAAAAAAAAA");
        assert_eq!(resolved(&[], &[other], &circle), circle);
        assert_eq!(resolved(&[fix(5, "", "C")], &[], &circle).len(), 3);
        // The T run is 4-7, so an indel in it can be placed after the cut.
        assert_eq!(
            resolved(&[fix(4, "TT", "")], &[], &circle),
            [circle[0].clone(), fix(6, "TT", ""), circle[1].clone()]
        );
    }

    #[test]
    fn a_partial_fill_replaces_an_insertion_at_its_start() {
        let insertion = fix(5, "", "GATTACACCAG");
        let fill = fix(5, "NNNNNNNNNNCCNNNNNNNNNN", "GATTACACCAGCATNNNNNNNN");
        assert_eq!(resolved(&[], &[insertion, fill.clone()], &[]), [fill]);
    }

    #[test]
    fn neighboring_fills_share_as_many_bases_as_they_can() {
        let prior = fix(5, "NN", "CCGATTAG");
        let next = fix(7, "NNN", "GATTAGTC");
        assert_eq!(
            GenomeRegion::shared_change(&prior, &next, b""),
            Some((6, true))
        );
    }

    #[test]
    fn an_insertion_and_a_substitution_can_share_a_place() {
        let fixes = vec![fix(9, "C", "A"), fix(9, "", "GGG")];
        let expected = [fix(9, "", "GGG"), fix(9, "C", "A")];
        assert_eq!(GenomeRegion::fix_fix_list(fixes), expected);
    }
}
