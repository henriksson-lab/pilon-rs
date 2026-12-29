// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GapFiller.scala (2026-12-13).

use std::{collections::HashSet, io, num::NonZeroUsize};

use noodles::sam::{
    self,
    alignment::{
        io::Write as _,
        record::data::field::{Tag, Value},
        RecordBuf,
    },
    header::record::value::{
        map::{
            self,
            header::{sort_order::UNSORTED, tag::SORT_ORDER, Version},
        },
        Map,
    },
};

use crate::{
    assembler::{Assembler, MIN_DEPTH, MIN_EXTEND},
    bam_file::{has_long_reads, Alignment, BamFile, BamType, ReadType},
    genome_region::{Fix, GenomeRegion},
    pilon::Config,
    region::Region,
    utils::create_file,
};

pub struct GapFiller<'a> {
    pub region: &'a GenomeRegion,
    pub bams: &'a [BamFile],
    pub novel: &'a [Vec<u8>],
    pub config: &'a Config,
    pub tandem_repeat: Vec<u8>,
}

type BreakAssembly = (i32, Vec<Vec<u8>>, Vec<Vec<u8>>, i32, Vec<u8>);

impl<'a> GapFiller<'a> {
    pub fn new(
        region: &'a GenomeRegion,
        bams: &'a [BamFile],
        novel: &'a [Vec<u8>],
        config: &'a Config,
    ) -> Self {
        Self {
            region,
            bams,
            novel,
            config,
            tandem_repeat: Vec::new(),
        }
    }

    pub fn fill_gap(&mut self, gap: &Region) -> io::Result<Fix> {
        if self.config.options.verbose {
            logln!("# Filling gap {gap}");
        }
        self.assemble_across_break(gap, true)
    }

    pub fn fix_break(&mut self, region: &Region) -> io::Result<Fix> {
        if self.config.options.verbose {
            logln!("#fixBreak: {region}");
        }
        self.assemble_across_break(region, false)
    }

    pub fn assemble_across_break(&mut self, region: &Region, is_gap: bool) -> io::Result<Fix> {
        let reads = self.recruit_reads(region)?;
        let (start, forward, reverse, stop, repeat) = self.assemble_into_break(region, &reads)?;
        let mut solutions = self.break_joins(start, &forward, &reverse, stop);
        if self.config.options.verbose {
            logln!("L={} R={}", forward.len(), reverse.len());
            logln!("S={}", solutions.len());
        }
        let loop_length = repeat.len();
        self.tandem_repeat = repeat;
        if (loop_length == 0 || !self.config.tr_safe)
            && (solutions.len() == 1 || (self.config.options.multiclosure && !solutions.is_empty()))
        {
            let solution = solutions.remove(0);
            let within_margin =
                solution.2.len().abs_diff(solution.1.len()) as i32 <= self.config.options.gapmargin;
            if !is_gap || within_margin {
                return Ok(solution);
            }
        }
        if is_gap || (self.config.fixes("breaks") && loop_length == 0) {
            let left_anchor = self
                .region
                .sub_string(start, (region.start - start).max(0) as usize);
            let right_anchor = self
                .region
                .sub_string(region.stop + 1, (stop - region.stop - 1).max(0) as usize);
            // Paths can diverge inside an anchor. Keep the anchor then, rather
            // than replacing its remaining bases with Ns.
            let k = self.config.options.k;
            let flip = |bases: &[u8]| -> Vec<u8> { bases.iter().rev().copied().collect() };
            let mut left = match Self::consensus_from_left(&forward) {
                consensus if consensus.len() < left_anchor.len() => &left_anchor[..],
                consensus => consensus,
            };
            let mut right = match Self::consensus_from_right(&reverse) {
                consensus if consensus.len() < right_anchor.len() => &right_anchor[..],
                consensus => consensus,
            };
            // Do not write a flank twice if a path runs on into the other anchor.
            let into_right = Self::crossing(left, &right_anchor, right, left_anchor.len(), k);
            let into_left = Self::crossing(
                &flip(right),
                &flip(&left_anchor),
                &flip(left),
                right_anchor.len(),
                k,
            )
            .map(|(end, own)| (right.len() - end, left.len() - own));
            let right_part;
            match (into_right, into_left) {
                (Some((end, right_edge)), Some((first, left_edge))) => {
                    if loop_length == 0
                        && left_edge <= end
                        && first <= right_edge
                        && left[left_edge..end] == right[first..right_edge]
                    {
                        // Both cross and agree on what lies in between.
                        let patch = [&left[..end], &right[right_edge..]].concat();
                        let solution = self.trim_patch(start, &patch, stop);
                        let change = solution.2.len().abs_diff(solution.1.len()) as i32;
                        if !is_gap || change <= self.config.options.gapmargin {
                            return Ok(solution);
                        }
                    }
                    return Ok(Fix::default());
                }
                (Some((end, own)), None) => (left, right) = (&left[..end], &right[own..]),
                (None, Some((first, own))) => (left, right) = (&left[..own], &right[first..]),
                (None, None) => {
                    let (whole_left, whole_right) = (left, right);
                    // Compare with more than the anchors, which an overlap can fill.
                    // It can also reach past the end of this part of the contig.
                    let wider = i32::try_from(2 * k + 1).unwrap_or(i32::MAX);
                    let wider = wider.saturating_add(self.break_radius());
                    let base = |locus| match self.region.region.in_region(locus) {
                        true => self.region.base_at(locus),
                        false => self.region.ref_base(locus),
                    };
                    let low = region.start.saturating_sub(wider).max(1);
                    let before: Vec<_> = (low..region.start).map(base).collect();
                    let last = self.region.contig_bases.len() as i32;
                    let high = region.stop.saturating_add(wider).min(last);
                    let after: Vec<_> = (region.stop + 1..=high).map(base).collect();
                    left = Self::cut_repeated(left, &left_anchor, &after, k);
                    let flipped = flip(right);
                    let anchor = flip(&right_anchor);
                    let kept = Self::cut_repeated(&flipped, &anchor, &flip(&before), k);
                    right_part = flip(kept);
                    right = &right_part;
                    // A path can also stop within the first k-mer of the other anchor.
                    if left == whole_left && right.ends_with(&right_anchor) {
                        let n = Self::end_overlap(
                            left,
                            &right_anchor,
                            same_start(left, &left_anchor),
                            k,
                        );
                        left = &left[..left.len() - n.unwrap_or(0)];
                    }
                    if right == whole_right && whole_left.starts_with(&left_anchor) {
                        let own = same_start(&flipped, &anchor);
                        let anchor = flip(&left_anchor);
                        let n = Self::end_overlap(&flipped, &anchor, own, k);
                        right = &right[n.unwrap_or(0)..];
                    }
                }
            }
            // The paths can also meet, but overlap too little to close the gap.
            // Indels called in a kept anchor are corrected later. An anchor that was cut
            // short above is not whole, so it must be compared as it is.
            let new_left = left.len() - same_start(left, &left_anchor);
            let new_right = right.len() - same_start(&flip(right), &flip(&right_anchor));
            let fixed_left = self.corrected(start, &left_anchor);
            let fixed_right = self.corrected(region.stop + 1, &right_anchor);
            let end = if left == left_anchor {
                &fixed_left
            } else {
                left
            };
            let begin = if right == right_anchor {
                &fixed_right
            } else {
                right
            };
            let shared = Self::meeting(end, begin);
            if shared <= new_left {
                left = &left[..left.len() - shared];
            } else if shared <= new_right {
                right = &right[shared..];
            } else {
                (left, right) = (&left_anchor, &right_anchor);
            }
            let new_start = start + left.len() as i32;
            let new_stop = stop - right.len() as i32;
            let extension = new_start >= region.start + MIN_EXTEND as i32
                || new_stop <= region.stop - MIN_EXTEND as i32;
            if extension && !self.partial_matches_reference(start, left, right, stop) {
                let mut patch = left.to_vec();
                let min_gap = self.config.options.mingap;
                let gap = if is_gap {
                    min_gap.max((new_stop - new_start).max(0) as usize)
                } else {
                    min_gap
                };
                patch.resize(patch.len() + gap, b'N');
                patch.extend(right);
                let solution = self.trim_patch(start, &patch, stop);
                if !solution.2.is_empty() {
                    return Ok(solution);
                }
            }
        }
        Ok(Fix::default())
    }

    /// Where a path runs into the opposite anchor, and the same place in the path
    /// from that side.
    fn crossing(
        path: &[u8],
        anchor: &[u8],
        opposite: &[u8],
        own_anchor: usize,
        k: usize,
    ) -> Option<(usize, usize)> {
        let beyond = path.get(own_anchor..)?;
        // The draft can have errors at the gap, so any k-mer near it will do. Further
        // out, a path that skipped the gap between two copies of a repeat would match.
        let mut kmers = anchor.windows(k).enumerate().take(2 * k + 1);
        kmers.find_map(|(at, kmer)| {
            let end = own_anchor + beyond.windows(k).position(|other| other == kmer)?;
            // In a repeat, the right copy is about as far from the end as in the anchor.
            let rest = anchor.len() - at;
            let places = opposite.windows(k).enumerate();
            let (own, _) = places
                .filter(|&(_, other)| other == kmer)
                .min_by_key(|(place, _)| (opposite.len() - place).abs_diff(rest))?;
            Some((end, own))
        })
    }

    /// Cut a path where it first repeats the opposite flank. That happens past the
    /// gap if the ends of the contigs overlap or have many errors.
    fn cut_repeated<'b>(path: &'b [u8], own_anchor: &'b [u8], flank: &[u8], k: usize) -> &'b [u8] {
        // Bases past its own anchor that tell a longer overlap from a chance match.
        // Corrections can also shift the end of that anchor a little.
        const MARGIN: usize = 10;
        let own = own_anchor.len();
        let from = (own + MARGIN).saturating_sub(k);
        let beyond = path.get(from..).unwrap_or_default();
        if beyond.len() < k {
            return path;
        }
        let known: HashSet<_> = flank.windows(k).collect();
        match beyond.windows(k).position(|kmer| known.contains(kmer)) {
            Some(place) if from + place < own + MARGIN => own_anchor,
            Some(place) => &path[..from + place],
            None => path,
        }
    }

    /// Bases of the draft with the indels that were called in them corrected.
    fn corrected(&self, start: i32, draft: &[u8]) -> Vec<u8> {
        let mut bases = draft.to_vec();
        let mut limit = start + draft.len() as i32;
        // They are listed from the last to the first.
        for (at, from, to) in &self.region.small_fixes {
            let end = at + from.len() as i32;
            if from.len() != to.len() && *at >= start && end <= limit {
                let place = (at - start) as usize;
                bases.splice(place..place + from.len(), to.iter().copied());
                limit = *at;
            }
        }
        bases
    }

    /// How many bases both end the left path and begin the right one.
    fn meeting(left: &[u8], right: &[u8]) -> usize {
        // Fewer bases often match by chance.
        const LEAST: usize = 12;
        let most = left.len().min(right.len());
        (LEAST..=most)
            .rev()
            .find(|&n| left.ends_with(&right[..n]))
            .unwrap_or(0)
    }

    /// How many bases, fewer than K, at the end of a path begin the opposite anchor.
    fn end_overlap(path: &[u8], anchor: &[u8], own_anchor: usize, k: usize) -> Option<usize> {
        let most = path.len().saturating_sub(own_anchor).min(anchor.len());
        (1..k.min(most + 1))
            .rev()
            .find(|&n| path.ends_with(&anchor[..n]))
    }

    pub fn consensus_from_left(seqs: &[Vec<u8>]) -> &[u8] {
        let Some(first) = seqs.first() else {
            return b"";
        };
        let min = seqs.iter().map(Vec::len).min().unwrap_or(0);
        let same = (0..min)
            .take_while(|&i| seqs[1..].iter().all(|other| other[i] == first[i]))
            .count();
        &first[..same]
    }

    pub fn consensus_from_right(seqs: &[Vec<u8>]) -> &[u8] {
        let Some(first) = seqs.first() else {
            return b"";
        };
        let min = seqs.iter().map(Vec::len).min().unwrap_or(0);
        let same = (1..=min)
            .take_while(|&i| {
                seqs[1..]
                    .iter()
                    .all(|other| other[other.len() - i] == first[first.len() - i])
            })
            .count();
        &first[first.len() - same..]
    }

    pub fn assemble_into_break(
        &self,
        issue: &Region,
        reads: &[Alignment],
    ) -> io::Result<BreakAssembly> {
        let mut assembler = Assembler::new(MIN_DEPTH, self.config);
        assembler.add_reads(reads);
        if self.config.options.dumpreads {
            self.write_bam(&issue.to_string(), reads)?;
        }
        assembler.build_graph();
        if self.config.fixes("novel") {
            assembler.add_graph_seqs(self.novel);
        }
        let radius = self.break_radius();
        let start = (issue.start - radius).max(self.region.region.start);
        let stop = (issue.stop + 1 + radius).min(self.region.region.stop);
        let left = self
            .region
            .sub_string(start, (issue.start - start) as usize);
        let right = self
            .region
            .sub_string(issue.stop + 1, (stop - issue.stop - 1).max(0) as usize);
        let (forward, reverse, repeat) = assembler.multi_bridge(&left, &right);
        Ok((start, forward, reverse, stop, repeat))
    }

    pub fn break_joins(
        &self,
        start: i32,
        forward: &[Vec<u8>],
        reverse: &[Vec<u8>],
        stop: i32,
    ) -> Vec<Fix> {
        let mut solutions = Vec::new();
        let mut seen = HashSet::new();
        for left in forward {
            for right in reverse {
                let solution = self.join_break(start, left, right, stop);
                if solution.0 != 0 && seen.insert(solution.clone()) {
                    solutions.push(solution);
                }
            }
        }
        // Scala's small immutable sets iterate in insertion order. Use the
        // same stable tie order for larger sets as well.
        solutions.sort_by_key(|(_, from, to)| from.len() + to.len());
        if let Some((_, from, to)) = solutions.first() {
            let length = to.len() as i64 - from.len() as i64;
            if solutions
                .iter()
                .all(|(_, from, to)| to.len() as i64 - from.len() as i64 == length)
            {
                solutions.truncate(1);
            }
        }
        solutions
    }

    pub fn join_break(&self, start: i32, left: &[u8], right: &[u8], stop: i32) -> Fix {
        let patch = Self::proper_overlap(left, right, 2 * self.config.options.k + 1);
        if patch.is_empty() {
            Fix::default()
        } else {
            self.trim_patch(start, &patch, stop)
        }
    }

    pub fn proper_overlap(left: &[u8], right: &[u8], min_overlap: usize) -> Vec<u8> {
        let left_len = left.len();
        let right_len = right.len();
        for overlap in
            min_overlap..=(left_len + right_len).saturating_sub(min_overlap.saturating_mul(2))
        {
            let left_offset = left_len.saturating_sub(overlap);
            let right_offset = overlap.saturating_sub(left_len);
            let len = (left_len - left_offset).min(right_len - right_offset);
            let shared = &left[left_offset..left_offset + len];
            // Ns do not show that the sequences belong together.
            if shared == &right[right_offset..right_offset + len]
                && shared.iter().filter(|&&base| base != b'N').count() >= min_overlap.min(len)
            {
                return [&left[..left_offset], &right[right_offset..]].concat();
            }
        }
        Vec::new()
    }

    pub fn trim_patch(&self, mut start: i32, mut patch: &[u8], mut stop: i32) -> Fix {
        while start < stop
            && patch
                .first()
                .is_some_and(|&base| self.region.base_at(start) == base)
        {
            start += 1;
            patch = &patch[1..];
        }
        while start < stop
            && patch
                .last()
                .is_some_and(|&base| self.region.base_at(stop - 1) == base)
        {
            stop -= 1;
            patch = &patch[..patch.len() - 1];
        }
        (
            start,
            self.region.ref_sub_string(start, (stop - start) as usize),
            patch.to_vec(),
        )
    }

    pub fn partial_matches_reference(
        &self,
        start: i32,
        left: &[u8],
        right: &[u8],
        stop: i32,
    ) -> bool {
        start + left.len() as i32 <= self.region.region.stop
            && stop - right.len() as i32 >= self.region.region.start
            && self.region.sub_string(start, left.len()) == left
            && self
                .region
                .sub_string(stop - right.len() as i32, right.len())
                == right
    }

    pub fn close_circle(&mut self, estimated_length: i32) -> io::Result<Vec<Fix>> {
        let size = self.region.size() as i32;
        let trim_to = if estimated_length > 0 {
            estimated_length
        } else {
            size / 2
        };
        let trim = ((size - trim_to) / 2).max(0);
        let radius = self.break_radius();
        let right_end = trim;
        let left_end = size - trim;
        let left_flank = Region::new(self.region.name(), left_end - radius, left_end);
        // Without a trimmed overlap, the flank starts at the first base.
        let right_flank = Region::new(self.region.name(), right_end.max(1), right_end + radius);
        let whole_contig = self.region.region.start == 1
            && self.region.region.stop as usize == self.region.contig_bases.len();
        if !whole_contig
            || !self.region.region.contains(&left_flank)
            || !self.region.region.contains(&right_flank)
        {
            return Ok(Vec::new());
        }
        let mut reads = Vec::new();
        if estimated_length == 0 {
            reads = self.recruit_reads(&self.region.region)?;
        } else {
            for bam in self.region.bams_of_type(self.bams, BamType::Unpaired) {
                reads.extend(bam.reads_in_region(&left_flank, self.config)?);
                reads.extend(bam.reads_in_region(&right_flank, self.config)?);
            }
        }
        let left = self.region.sub_string(left_flank.start, left_flank.size());
        let right = self
            .region
            .sub_string(right_flank.start, right_flank.size());
        let mut assembler = Assembler::new(MIN_DEPTH, self.config);
        assembler.add_reads(&reads);
        assembler.build_graph();
        let (forward, reverse, repeat) = assembler.multi_bridge(&left, &right);
        let mut patches = Vec::new();
        let mut seen = HashSet::new();
        for f in &forward {
            for r in &reverse {
                let patch = Self::proper_overlap(f, r, 2 * self.config.options.k + 1);
                if !patch.is_empty()
                    && (estimated_length == 0 || (patch.len() as i32 - 2 * radius).abs() < 50)
                    && seen.insert(patch.clone())
                {
                    patches.push(patch);
                }
            }
        }
        if let Some(patch) = patches.first() {
            if patches.iter().all(|other| other.len() == patch.len())
                && (estimated_length == 0
                    || repeat.is_empty()
                    || (repeat.len() as i32 - estimated_length).abs() < 50)
            {
                let right = (
                    1,
                    self.region.sub_string(1, (right_end + radius) as usize),
                    Vec::new(),
                );
                let left = self.trim_patch(left_end - radius, patch, self.region.region.stop + 1);
                if left.0 <= right_end + radius {
                    // One fix would be dropped as overlapping, leaving a wrong sequence.
                    return Ok(Vec::new());
                }
                let mut solution = vec![right];
                // Nothing remains on the left when the patch ends match the contig.
                if !left.1.is_empty() || !left.2.is_empty() {
                    solution.push(left);
                }
                return Ok(solution);
            }
        }
        self.tandem_repeat = repeat;
        Ok(Vec::new())
    }

    pub fn break_radius(&self) -> i32 {
        let means: Vec<_> = self
            .region
            .frag_bams(self.bams)
            .map(BamFile::insert_size_mean)
            .collect();
        let insert = (means.iter().sum::<f64>() / means.len().max(1) as f64).round() as i32;
        (3 * self.config.options.k as i32).max(insert)
    }

    pub fn recruit_reads_from_bams<'b>(
        &self,
        region: &Region,
        bams: impl Iterator<Item = &'b BamFile>,
    ) -> io::Result<Vec<Alignment>> {
        let mut reads = Vec::new();
        for bam in bams {
            reads.extend(bam.recruit_flank_reads(region, self.config)?);
        }
        Ok(reads)
    }

    pub fn recruit_reads_of_type(
        &self,
        region: &Region,
        kind: BamType,
    ) -> io::Result<Vec<Alignment>> {
        self.recruit_reads_from_bams(region, self.region.bams_of_type(self.bams, kind))
    }

    pub fn recruit_frags(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        self.recruit_reads_of_type(region, BamType::Frags)
    }

    pub fn recruit_jumps(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        let mut reads = Vec::new();
        for bam in self.region.bams_of_type(self.bams, BamType::Jumps) {
            reads.extend(bam.recruit_bad_mates(region, self.config)?);
        }
        Ok(reads)
    }

    pub fn recruit_unpaired(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        if has_long_reads(self.bams) {
            Ok(Vec::new())
        } else {
            self.recruit_reads_of_type(region, BamType::Unpaired)
        }
    }

    pub fn recruit_local_reads(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        let mut reads = self.recruit_frags(region)?;
        reads.extend(self.recruit_unpaired(region)?);
        Ok(reads)
    }

    pub fn recruit_long_reads(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        self.recruit_reads_from_bams(
            region,
            self.region
                .bams_of_type(self.bams, BamType::Unpaired)
                .filter(|bam| bam.read_type != ReadType::Short),
        )
    }

    pub fn recruit_reads(&self, region: &Region) -> io::Result<Vec<Alignment>> {
        let mut reads = self.recruit_local_reads(region)?;
        reads.extend(self.recruit_jumps(region)?);
        Ok(reads)
    }

    pub fn write_bam(&self, name: &str, reads: &[Alignment]) -> io::Result<()> {
        let name = name.replace(['/', '\\'], "_");
        let name = if cfg!(windows) {
            name.replace([':', '*', '?', '"', '<', '>', '|'], "_")
        } else {
            name
        };
        let mut writer = sam::io::Writer::new(create_file(format!("{name}.sam"))?);
        let mut metadata = Map::<map::Header>::new(Version::new(1, 6));
        metadata
            .other_fields_mut()
            .insert(SORT_ORDER, UNSORTED.into());
        let length = NonZeroUsize::new(self.region.contig_bases.len())
            .ok_or_else(|| io::Error::other("empty contig"))?;
        let mut header = sam::Header::builder()
            .set_header(metadata)
            .add_reference_sequence(
                self.region.name(),
                Map::<map::ReferenceSequence>::new(length),
            )
            .build();
        let default_header = self.bams.first().map(|bam| bam.header.as_ref());
        for read in reads {
            let source = read
                .dump_header
                .as_deref()
                .or(default_header)
                .ok_or_else(|| io::Error::other("missing read header"))?;
            let Some(raw) = &read.raw else {
                return Err(io::Error::other(
                    "reads were loaded without their BAM records",
                ));
            };
            // Mates can be on other contigs.
            for id in [read.reference, read.mate_reference].into_iter().flatten() {
                if let Some((name, metadata)) = source.reference_sequences().get_index(id) {
                    let references = header.reference_sequences_mut();
                    if !references.contains_key(name) {
                        let entry = Map::<map::ReferenceSequence>::new(metadata.length());
                        references.insert(name.clone(), entry);
                    }
                }
            }
            if let Some(Value::String(group)) = raw.data().get(&Tag::READ_GROUP).transpose()? {
                if let Some(metadata) = source.read_groups().get(group) {
                    if !header.read_groups().contains_key(group) {
                        header
                            .read_groups_mut()
                            .insert(group.into(), metadata.clone());
                    }
                }
            }
        }
        writer.write_header(&header)?;
        for read in reads {
            if let (Some(source), Some(raw)) =
                (read.dump_header.as_deref().or(default_header), &read.raw)
            {
                if read.cigar.len() > usize::from(u16::MAX) {
                    // BAM keeps such a long CIGAR in a tag, which SAM does not need.
                    let mut record = RecordBuf::try_from_alignment_record(source, raw)?;
                    record.data_mut().remove(&Tag::CIGAR);
                    writer.write_alignment_record(source, &record)?;
                } else {
                    writer.write_alignment_record(source, raw)?;
                }
            }
        }
        writer.finish(&header)
    }
}

/// How many bases at the start of two sequences are the same.
fn same_start(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(a, b)| a == b).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ns_do_not_make_an_overlap() {
        let left = [&b"GATTACA"[..], &[b'N'; 20]].concat();
        let right = [&[b'N'; 20][..], b"CCGTA"].concat();
        assert!(GapFiller::proper_overlap(&left, &right, 8).is_empty());
    }

    #[test]
    fn a_crossing_is_found_at_the_right_copy_of_a_repeat() {
        let anchor = b"GATTACAGATCCGTGATTACAGTTCA";
        let path = [&b"CCCC"[..], anchor].concat();
        assert_eq!(
            GapFiller::crossing(&path, anchor, anchor, 4, 7),
            Some((4, 0))
        );
    }

    #[test]
    fn paths_that_meet_share_their_ends() {
        let meeting = |right: &[u8]| GapFiller::meeting(b"TTGACCATGCAAGTC", right);
        assert_eq!(meeting(b"ACCATGCAAGTCGGG"), 12);
        assert_eq!(meeting(b"CCATGCAAGTCGGGG"), 0);
    }
}
