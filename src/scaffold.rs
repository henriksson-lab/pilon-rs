// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Scaffold.scala (2026-12-13).

use std::{collections::BTreeMap, fmt, io};

use noodles::sam::alignment::record::cigar::op::Kind;

use crate::{
    bam_file::{Alignment, BamFile, BamType},
    pilon::Config,
};

pub const END_MIN_OVERLAP: i32 = 500;
pub const END_MAX_LENGTH: i32 = 5000;
pub const END_MIN_LINKS: usize = 5;

#[derive(Clone, Debug)]
pub struct MatePair {
    pub scaffold1: i32,
    pub coord1: i32,
    pub scaffold2: i32,
    pub coord2: i32,
    pub mq: i64,
}

impl MatePair {
    pub fn new(a: &Alignment, b: &Alignment) -> Self {
        let first = (Self::scaffold(a), Self::coord(a));
        let second = (Self::scaffold(b), Self::coord(b));
        let ((scaffold1, coord1), (scaffold2, coord2)) = if first < second {
            (first, second)
        } else {
            (second, first)
        };
        Self {
            scaffold1,
            coord1,
            scaffold2,
            coord2,
            mq: a.mapq.min(b.mapq),
        }
    }

    pub fn scaffold(read: &Alignment) -> i32 {
        read.reference.map_or(-1, |id| id as i32)
    }
    pub fn coord(read: &Alignment) -> i32 {
        if read.reverse() {
            read.end
        } else {
            -read.start
        }
    }
    pub fn same_scaffold(&self) -> bool {
        self.scaffold1 == self.scaffold2
    }
    pub fn long_coord(s: i32, c: i32) -> i64 {
        (i64::from(s) << 32) | i64::from(c as u32)
    }
    pub fn long_coord1(&self) -> i64 {
        Self::long_coord(self.scaffold1, self.coord1)
    }
    pub fn long_coord2(&self) -> i64 {
        Self::long_coord(self.scaffold2, self.coord2)
    }

    pub fn distance(&self) -> i64 {
        let sum = self.coord1.wrapping_add(self.coord2);
        if self.same_scaffold() {
            i64::from(sum)
        } else {
            (i64::from(self.scaffold1 & 0xffff) << 48)
                | (i64::from(self.scaffold2 & 0xffff) << 32)
                | i64::from(sum as u32)
        }
    }

    pub fn is_runt(&self, max_insert: i64) -> bool {
        self.same_scaffold() && self.distance() < max_insert && self.distance() > -max_insert
    }
    pub fn ambiguous_placement(&self) -> bool {
        self.mq < 4
    }
}

impl fmt::Display for MatePair {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "<MatePair {}:{} {}:{} {} {}>",
            self.scaffold1,
            self.coord1,
            self.scaffold2,
            self.coord2,
            self.mq,
            self.distance()
        )
    }
}

pub struct LinkCluster {
    pub n_links: usize,
    pub scaffold1: usize,
    pub scaffold2: usize,
    pub min_coord1: i32,
    pub max_coord1: i32,
    pub min_coord2: i32,
    pub max_coord2: i32,
    pub mq: i64,
    pub sigma: i32,
    pub seq1: (String, usize),
    pub seq2: (String, usize),
}

impl LinkCluster {
    pub fn new(mates: &[MatePair], scaffolds: &[(String, usize)], sigma: i32) -> Option<Self> {
        let first = mates.first()?;
        if mates
            .iter()
            .any(|mate| mate.scaffold1 != first.scaffold1 || mate.scaffold2 != first.scaffold2)
        {
            return None;
        }
        let scaffold1 = first.scaffold1 as usize;
        let scaffold2 = first.scaffold2 as usize;
        Some(Self {
            n_links: mates.len(),
            scaffold1,
            scaffold2,
            sigma,
            min_coord1: mates.iter().map(|m| m.coord1).min()?,
            max_coord1: mates.iter().map(|m| m.coord1).max()?,
            min_coord2: mates.iter().map(|m| m.coord2).min()?,
            max_coord2: mates.iter().map(|m| m.coord2).max()?,
            mq: mates.iter().map(|m| m.mq).sum::<i64>() / mates.len() as i64,
            seq1: scaffolds.get(scaffold1)?.clone(),
            seq2: scaffolds.get(scaffold2)?.clone(),
        })
    }

    pub fn same_scaffold(&self) -> bool {
        self.scaffold1 == self.scaffold2
    }
    pub fn same_orientation(&self) -> bool {
        self.min_coord1.signum() == self.min_coord2.signum() && self.min_coord1 != 0
    }
    pub fn spread1(&self) -> i32 {
        self.max_coord1 - self.min_coord1
    }
    pub fn spread2(&self) -> i32 {
        self.max_coord2 - self.min_coord2
    }
    pub fn valid(&self) -> bool {
        self.spread1() > self.sigma && self.spread2() > self.sigma
    }
    pub fn circular(&self) -> bool {
        self.valid() && self.same_scaffold() && self.near_ends()
    }

    pub fn report_coord(name: &str, coord: i32) -> String {
        format!(
            "{name}:{}{}",
            coord.abs(),
            if coord < 0 { '+' } else { '-' }
        )
    }

    pub fn report_coords(&self) -> (String, String) {
        (
            Self::report_coord(&self.seq1.0, self.min_coord1),
            Self::report_coord(&self.seq2.0, self.min_coord2),
        )
    }

    pub fn near_end(&self, coord: i32, size: usize) -> bool {
        if coord < 0 {
            -coord > size as i32 - self.sigma
        } else {
            coord < self.sigma
        }
    }
    pub fn near_ends(&self) -> bool {
        self.near_end(self.min_coord1, self.seq1.1) && self.near_end(self.min_coord2, self.seq2.1)
    }
    pub fn scaffold_link(&self) -> bool {
        self.valid() && self.near_ends() && !self.same_scaffold()
    }
    pub fn rearrangement(&self) -> bool {
        self.valid() && !self.circular() && !self.scaffold_link()
    }
}

impl fmt::Display for LinkCluster {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "<LinkCluster {} {}:{}{:+} {}:{}{:+} {}",
            self.n_links,
            self.scaffold1,
            self.min_coord1,
            self.max_coord1,
            self.scaffold2,
            self.min_coord2,
            self.max_coord2,
            self.mq
        )?;
        if self.valid() {
            write!(out, " valid")?;
        }
        if self.circular() {
            write!(out, " circular")?;
        }
        write!(out, ">")
    }
}

pub fn find_clusters(
    coords: Vec<MatePair>,
    scaffolds: &[(String, usize)],
    sigma: i32,
    min_cluster: usize,
) -> Vec<LinkCluster> {
    let window = 4 * sigma;
    let mut clusters: Vec<_> =
        find_clusters_internal(coords, window, min_cluster, MatePair::distance)
            .into_iter()
            .flat_map(|cluster| {
                find_clusters_internal(cluster, window, min_cluster, MatePair::long_coord1)
            })
            .filter_map(|cluster| LinkCluster::new(&cluster, scaffolds, sigma))
            .collect();
    clusters.sort_by_key(|cluster| std::cmp::Reverse(cluster.n_links));
    clusters
}

pub fn find_clusters_internal(
    mut coords: Vec<MatePair>,
    window: i32,
    min_cluster: usize,
    coordinate: impl Fn(&MatePair) -> i64,
) -> Vec<Vec<MatePair>> {
    coords.sort_by_key(&coordinate);
    let mut clusters = Vec::new();
    let mut best = 0..0;
    for tail in 0..coords.len() {
        let limit = coordinate(&coords[tail]).wrapping_add(i64::from(window));
        let mut head = tail + 1;
        while head < coords.len() && coordinate(&coords[head]) < limit {
            head += 1;
        }
        if head - tail > min_cluster {
            if head - tail > best.len() {
                best = tail..head;
            }
        } else if !best.is_empty() {
            clusters.push(coords[best.clone()].to_vec());
            best = 0..0;
        }
    }
    if !best.is_empty() {
        clusters.push(coords[best].to_vec());
    }
    clusters.reverse();
    clusters
}

pub fn analyze_strays(bam: &BamFile, config: &Config) {
    logln!(
        "Analyzing large-scale structure using {}",
        bam.path.display()
    );
    let scaffolds = bam.get_seqs();
    let mut links: Vec<_> = bam
        .stray_mates
        .pairs()
        .filter(|(_, second)| second.flags.is_last_segment())
        .map(|(first, second)| MatePair::new(first, second))
        .filter(|pair| !pair.is_runt(10_000) && !pair.ambiguous_placement())
        .collect();
    links.reverse();
    for cluster in find_clusters(links, &scaffolds, bam.insert_size_sigma() as i32, 25) {
        if config.options.debug {
            logln!("{cluster}");
        }
        if !cluster.valid() {
            continue;
        }
        let (first, second) = cluster.report_coords();
        if cluster.circular() {
            log!("Circular element {}", cluster.seq1.0);
        } else if cluster.scaffold_link() {
            log!("Candidate scaffold link {first} to {second}");
        } else if cluster.rearrangement() {
            log!("Candidate rearrangement {first} connects to {second}");
        } else {
            log!("What is this? {cluster}");
        }
        if cluster.same_orientation() {
            log!(" reversed");
        }
        logln!(" ({} supporting links)", cluster.n_links);
    }
}

pub fn analyze(bams: &[BamFile], config: &Config) {
    logln!("Analyze scaffolds");
    for bam in bams.iter().filter(|bam| bam.bam_type == BamType::Jumps) {
        analyze_strays(bam, config);
    }
}

#[derive(Clone, Debug)]
pub struct EndAlignment {
    pub name: Vec<u8>,
    pub rc: bool,
    pub contig: String,
    pub contig_length: i32,
    pub align_start: i32,
    pub align_end: i32,
    pub unclipped_start: i32,
    pub unclipped_end: i32,
    pub read_length: usize,
    pub left: bool,
    pub right: bool,
}

impl EndAlignment {
    pub fn new(align: &Alignment, (contig, length): &(String, usize)) -> Self {
        let length = *length as i32;
        let is_clip = |kind| matches!(kind, Kind::SoftClip | Kind::HardClip);
        let clipped_left: usize = align
            .cigar
            .iter()
            .take_while(|op| is_clip(op.kind()))
            .map(|op| op.len())
            .sum();
        let clipped_right: usize = align
            .cigar
            .iter()
            .rev()
            .take_while(|op| is_clip(op.kind()))
            .map(|op| op.len())
            .sum();
        let start = align.start;
        let end = align.end;
        let [clipped_left, clipped_right] =
            [clipped_left, clipped_right].map(|n| i32::try_from(n).unwrap_or(i32::MAX));
        let unclipped_start = start.saturating_sub(clipped_left);
        let unclipped_end = end.saturating_add(clipped_right);
        let end_length = END_MAX_LENGTH.min(length / 2);
        let left = unclipped_start < end_length
            && unclipped_end == end
            && end > END_MIN_OVERLAP
            && (unclipped_start < 1 || unclipped_start == start);
        let right = unclipped_end > length - end_length
            && unclipped_start == start
            && start < length - END_MIN_OVERLAP
            && (unclipped_end > length || unclipped_end == end);
        Self {
            name: align.name.clone(),
            rc: align.reverse(),
            contig: contig.clone(),
            contig_length: length,
            align_start: start,
            align_end: end,
            unclipped_start,
            unclipped_end,
            read_length: align.bases.len(),
            left,
            right,
        }
    }

    pub fn contig_end_name(&self) -> String {
        format!(
            "{}{}{}",
            self.contig,
            if self.left { "L" } else { "" },
            if self.right { "R" } else { "" }
        )
    }
}

impl fmt::Display for EndAlignment {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "{}({}) {} {}/{} {}/{} ",
            self.contig_end_name(),
            self.contig_length,
            self.read_length,
            self.align_start,
            self.unclipped_start,
            self.align_end,
            self.unclipped_end
        )
    }
}

pub struct EndAlignmentPair<'a> {
    pub first: &'a EndAlignment,
    pub second: &'a EndAlignment,
}

impl<'a> EndAlignmentPair<'a> {
    pub fn new(a: &'a EndAlignment, b: &'a EndAlignment) -> Self {
        if a.contig_end_name() < b.contig_end_name() {
            Self {
                first: a,
                second: b,
            }
        } else {
            Self {
                first: b,
                second: a,
            }
        }
    }

    pub fn ends(&self) -> (String, String, bool) {
        (
            self.first.contig_end_name(),
            self.second.contig_end_name(),
            self.first.rc ^ self.second.rc,
        )
    }

    pub fn implied_length(&self) -> i32 {
        let distance = |a: i32, b: i32| i64::from(a.abs_diff(b));
        let starts = distance(self.second.unclipped_start, self.first.unclipped_start);
        let ends = distance(self.second.unclipped_end, self.first.unclipped_end);
        i32::try_from((starts + ends + 1) / 2).unwrap_or(i32::MAX)
    }
}

pub fn find_hgap_circles(bams: &[BamFile], config: &Config) -> io::Result<BTreeMap<String, i32>> {
    if !config.fixes("circles") {
        return Ok(BTreeMap::new());
    }
    let mut ends = Vec::new();
    for bam in bams.iter().filter(|b| b.bam_type == BamType::Unpaired) {
        ends.extend(find_end_alignments(bam)?);
    }
    Ok(find_circles(&ends, config))
}

pub fn find_end_alignments(bam: &BamFile) -> io::Result<Vec<EndAlignment>> {
    logln!("analyzing unpaired in {}", bam.path.display());
    let dict = bam.get_seqs();
    let mut ends = Vec::new();
    bam.visit_all(|raw| {
        if raw.flags().is_unmapped() {
            return Ok(());
        }
        let alignment = Alignment::new(raw)?;
        if let Some(seq) = alignment.reference.and_then(|id| dict.get(id)) {
            let end = EndAlignment::new(&alignment, seq);
            if end.left || end.right {
                ends.push(end);
            }
        }
        Ok(())
    })?;
    ends.reverse();
    Ok(ends)
}

pub fn find_circles(ends: &[EndAlignment], config: &Config) -> BTreeMap<String, i32> {
    let mut by_read: BTreeMap<&[u8], Vec<&EndAlignment>> = BTreeMap::new();
    // Reads without a name cannot be linked to each other.
    for end in ends.iter().filter(|end| !end.name.is_empty()) {
        by_read.entry(&end.name).or_default().push(end);
    }
    let mut by_pair = BTreeMap::<_, Vec<EndAlignmentPair<'_>>>::new();
    for alignments in by_read.values() {
        for i in (0..alignments.len()).rev() {
            for second in alignments[..i].iter().rev() {
                let pair = EndAlignmentPair::new(alignments[i], second);
                by_pair.entry(pair.ends()).or_default().push(pair);
            }
        }
    }
    let mut pairs: Vec<_> = by_pair
        .into_values()
        .filter(|pairs| pairs.len() >= END_MIN_LINKS)
        .collect();
    pairs.sort_by_key(|pairs| pairs.len());
    let mut circles = BTreeMap::new();
    for mut pairs in pairs {
        pairs.reverse();
        let top = &pairs[0];
        let contig = &top.first.contig;
        let (first, second, _) = top.ends();
        if contig != &top.second.contig || first == second {
            continue;
        }
        let contig = contig.clone();
        pairs.sort_by_key(EndAlignmentPair::implied_length);
        let estimates: Vec<_> = pairs.iter().map(EndAlignmentPair::implied_length).collect();
        let estimated = estimate_length(&estimates);
        circles.insert(contig, estimated);
        if config.options.verbose {
            logln!("{first} {second} {} {estimated}", pairs.len());
            for pair in pairs {
                logln!("  {} {} {}", pair.first, pair.second, pair.implied_length());
            }
        }
    }
    if !circles.is_empty() {
        logln!("Candidate circles: {circles:?}");
    }
    circles
}

pub fn estimate_length(estimates: &[i32]) -> i32 {
    let mut start = 0;
    while start + 1 < estimates.len() {
        let estimate = estimates[start];
        for i in start + 1..estimates.len() {
            if estimates[i] > estimate.saturating_add(estimate / 5) || i == estimates.len() - 1 {
                if i + 1 - start >= END_MIN_LINKS {
                    return estimates[(start + i) / 2];
                }
                start = i;
            }
        }
    }
    estimates.get(estimates.len() / 2).copied().unwrap_or(0)
}
