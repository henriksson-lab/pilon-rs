// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GapFiller.scala (2026-12-13).

use std::{
    collections::HashSet,
    fs::File,
    io::{self, BufWriter},
    num::NonZeroUsize,
};

use noodles::sam::{
    self,
    alignment::{
        io::Write as _,
        record::data::field::{Tag, Value},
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
    bam_file::{Alignment, BamFile, BamType, ReadType},
    genome_region::{Fix, GenomeRegion},
    pilon::Config,
    region::Region,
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
            println!("# Filling gap {gap}");
        }
        self.assemble_across_break(gap, true)
    }

    pub fn fix_break(&mut self, region: &Region) -> io::Result<Fix> {
        if self.config.options.verbose {
            println!("#fixBreak: {region}");
        }
        self.assemble_across_break(region, false)
    }

    pub fn assemble_across_break(&mut self, region: &Region, is_gap: bool) -> io::Result<Fix> {
        let reads = self.recruit_reads(region)?;
        let (start, left, right, stop, repeat) = self.assemble_into_break(region, &reads)?;
        let mut solutions = self.break_joins(start, &left, &right, stop);
        if self.config.options.verbose {
            println!("L={} R={}", left.len(), right.len());
            println!("S={}", solutions.len());
        }
        let loop_length = repeat.len();
        self.tandem_repeat = repeat;
        if (loop_length == 0 || !self.config.tr_safe)
            && (solutions.len() == 1 || (self.config.options.multiclosure && !solutions.is_empty()))
        {
            let solution = solutions.remove(0);
            let within_margin = (solution.2.len() as i32 - region.size() as i32).abs()
                <= self.config.options.gapmargin;
            if !is_gap || within_margin {
                return Ok(solution);
            }
        }
        if is_gap || (self.config.fixes("breaks") && loop_length == 0) {
            let left = Self::consensus_from_left(&left);
            let right = Self::consensus_from_right(&right);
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

    pub fn consensus_from_left(seqs: &[Vec<u8>]) -> &[u8] {
        let Some(first) = seqs.first() else {
            return b"";
        };
        let min = seqs.iter().map(Vec::len).min().unwrap();
        let same = (0..min)
            .take_while(|&i| seqs[1..].iter().all(|other| other[i] == first[i]))
            .count();
        &first[..same]
    }

    pub fn consensus_from_right(seqs: &[Vec<u8>]) -> &[u8] {
        let Some(first) = seqs.first() else {
            return b"";
        };
        let min = seqs.iter().map(Vec::len).min().unwrap();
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
        for overlap in min_overlap..=(left_len + right_len).saturating_sub(2 * min_overlap) {
            let left_offset = left_len.saturating_sub(overlap);
            let right_offset = overlap.saturating_sub(left_len);
            let len = (left_len - left_offset).min(right_len - right_offset);
            if left[left_offset..left_offset + len] == right[right_offset..right_offset + len] {
                return [&left[..left_offset], &right[right_offset..]].concat();
            }
        }
        Vec::new()
    }

    pub fn trim_patch(&self, mut start: i32, mut patch: &[u8], mut stop: i32) -> Fix {
        while start < stop
            && patch.first().is_some_and(|&base| {
                self.region.base_at(start) == base || self.region.original_base_at(start) == base
            })
        {
            start += 1;
            patch = &patch[1..];
        }
        while start < stop
            && patch.last().is_some_and(|&base| {
                self.region.base_at(stop - 1) == base
                    || self.region.original_base_at(stop - 1) == base
            })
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
        let right_flank = Region::new(self.region.name(), right_end, right_end + radius);
        if !self.region.region.contains(&left_flank) || !self.region.region.contains(&right_flank) {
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
                let left = self.trim_patch(left_end - radius, patch, self.region.region.stop);
                return Ok(vec![right, left]);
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
        if self.config.long_read() {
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
        let path = format!("{name}.sam");
        let mut writer = sam::io::Writer::new(BufWriter::new(File::create(path)?));
        let mut metadata = Map::<map::Header>::new(Version::new(1, 6));
        metadata
            .other_fields_mut()
            .insert(SORT_ORDER, UNSORTED.into());
        let length = NonZeroUsize::new(self.region.contig_bases.len()).unwrap();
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
            if let Some(Value::String(group)) = read.raw.data().get(&Tag::READ_GROUP).transpose()? {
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
            let source = read.dump_header.as_deref().or(default_header).unwrap();
            writer.write_alignment_record(source, &read.raw)?;
        }
        writer.finish(&header)
    }
}
