// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Assembler.scala (2026-12-13).

use std::{
    collections::{HashMap, HashSet},
    fmt,
};

use crate::{
    bam_file::Alignment, base_sum::BaseSum, bases, pile_up::PileUp, pilon::Config, utils::pct,
};

pub const MIN_DEPTH: i64 = 5;
pub const MIN_EXTEND: usize = 20;
pub const MAX_BRANCHES: usize = 5;
pub const MIN_NOVEL: usize = 200;
pub const MIN_NOVEL_PCT: i64 = 50;

type Kmer = Box<[u8]>;
/// Maps a k-mer to the base that follows it.
type KmerGraph = HashMap<Kmer, u8>;

/// The part of a pileup that assembly needs. Indels never occur here, so this
/// is a fraction of the size of a `PileUp`.
#[derive(Default)]
struct Evidence {
    qual_sum: [i64; 4],
    mq_sum: i64,
    q_sum: i64,
    count: [u32; 4],
}

impl Evidence {
    fn add(&mut self, base: u8, qual: i64, mq: i64, min_qual: i64) {
        if let Some(index) = bases::to_index(base).filter(|_| qual >= min_qual) {
            self.count[index] += 1;
            self.qual_sum[index] += qual * (mq + 1);
            self.mq_sum += mq + 1;
            self.q_sum += qual;
        }
    }

    fn count(&self) -> i64 {
        self.count.iter().map(|&n| i64::from(n)).sum()
    }

    fn pileup(&self) -> PileUp {
        PileUp {
            base_count: BaseSum {
                sums: self.count.map(i64::from),
            },
            qual_sum: BaseSum {
                sums: self.qual_sum,
            },
            mq_sum: self.mq_sum,
            q_sum: self.q_sum,
            ..PileUp::default()
        }
    }
}

/// Where a path last visited a k-mer, and how often.
#[derive(Clone, Copy)]
struct Visit {
    last: usize,
    count: usize,
}

/// A second way forward, taken after the first has been explored.
struct Branch {
    path_len: usize,
    undo_len: usize,
    next: u8,
    branches: usize,
}

pub struct Assembler<'a> {
    pub min_depth: i64,
    pub config: &'a Config,
    pileups: HashMap<Kmer, (u32, Evidence)>,
    pileup_table_size: usize,
    next_pileup: u32,
    pub k_graph: KmerGraph,
    pub alt_graph: KmerGraph,
    pub n_reads: usize,
    pub n_bases: usize,
    pub loop_length: usize,
    pub loop_sequence: Vec<u8>,
}

impl<'a> Assembler<'a> {
    pub fn new(min_depth: i64, config: &'a Config) -> Self {
        Self {
            min_depth,
            config,
            pileups: HashMap::new(),
            pileup_table_size: 16,
            next_pileup: 0,
            k_graph: HashMap::new(),
            alt_graph: HashMap::new(),
            n_reads: 0,
            n_bases: 0,
            loop_length: 0,
            loop_sequence: Vec::new(),
        }
    }

    pub fn add_reads(&mut self, reads: &[Alignment]) {
        for read in reads {
            self.add_read(read);
        }
    }

    pub fn add_pair(&mut self, first: &Alignment, second: &Alignment) {
        self.add_read(first);
        self.add_read(second);
    }

    pub fn add_read(&mut self, read: &Alignment) {
        if read.bases.len() <= self.config.options.k {
            return;
        }
        let mut quals = if read.qualities.is_empty() {
            vec![self.config.options.defaultqual as u8; read.bases.len()]
        } else {
            read.qualities.clone()
        };
        self.add_to_pileups(&read.bases, &quals, read.mapq);
        quals.reverse();
        self.add_to_pileups(&bases::reverse_complement(&read.bases), &quals, read.mapq);
        self.n_reads += 1;
        self.n_bases += read.bases.len();
        if self.config.options.verbose && self.n_reads.is_multiple_of(10_000) {
            log!("...{}", self.n_reads);
        }
        if self.n_reads.is_multiple_of(100_000) {
            self.prune_pileups(2);
        }
    }

    pub fn add_to_pileups(&mut self, bases: &[u8], quals: &[u8], mq: i64) {
        let k = self.config.options.k;
        for (window, &qual) in bases.windows(k + 1).zip(quals.iter().skip(k)) {
            let qual = i64::from(qual as i8);
            let min_qual = self.config.options.minqual;
            if let Some((_, evidence)) = self.pileups.get_mut(&window[..k]) {
                evidence.add(window[k], qual, mq, min_qual);
                continue;
            }
            // Preserve the Scala hash table's traversal order for novel contig seeds.
            if self.pileups.len() + 1 >= self.pileup_table_size * 3 / 4 {
                self.pileup_table_size *= 2;
            }
            let mut evidence = Evidence::default();
            evidence.add(window[k], qual, mq, min_qual);
            self.pileups
                .insert(window[..k].into(), (self.next_pileup, evidence));
            self.next_pileup += 1;
        }
    }

    pub fn add_seq(&mut self, bases: &[u8]) {
        let quals = vec![10; bases.len()];
        self.add_to_pileups(bases, &quals, 10);
        self.add_to_pileups(&crate::bases::reverse_complement(bases), &quals, 10);
    }

    pub fn add_graph_seq(&mut self, bases: &[u8]) {
        self.graph_seq(bases);
        self.graph_seq(&crate::bases::reverse_complement(bases));
    }

    pub fn add_graph_seqs(&mut self, sequences: &[Vec<u8>]) {
        for bases in sequences {
            self.add_graph_seq(bases);
        }
    }

    pub fn graph_seq(&mut self, bases: &[u8]) {
        let k = self.config.options.k;
        for window in bases.windows(k + 1) {
            self.add_link(window[..k].into(), window[k]);
        }
    }

    fn add_link(&mut self, kmer: Kmer, next: u8) {
        if self.k_graph.get(&kmer).is_some_and(|&base| base != next) {
            self.alt_graph.insert(kmer, next);
        } else {
            self.k_graph.insert(kmer, next);
        }
    }

    pub fn build_graph(&mut self) {
        if self.config.options.debug {
            logln!("building kmer Graph");
        }
        let pileups = std::mem::take(&mut self.pileups);
        self.pileup_table_size = 16;
        self.next_pileup = 0;
        for (kmer, (_, evidence)) in pileups {
            if evidence.count() < self.min_depth {
                continue;
            }
            let pileup = evidence.pileup();
            let call = pileup.base_call(self.config.options.oldindel);
            if call.homo {
                self.add_link(kmer, call.base);
            } else {
                self.add_link(kmer.clone(), call.base);
                self.alt_graph.insert(kmer, call.alt_base);
            }
        }
        if self.config.options.debug {
            logln!(
                "kmer graph: t={} mt={}",
                self.k_graph.len(),
                self.alt_graph.len()
            );
        }
    }

    pub fn prune_pileups(&mut self, min_count: i64) {
        if self.config.options.debug {
            log!("[prune {}", self.pileups.len());
        }
        self.pileups
            .retain(|_, (_, evidence)| evidence.count() >= min_count);
        if self.config.options.debug {
            log!("->{}]", self.pileups.len());
        }
    }

    fn note_loop(&mut self, sequence: &[u8]) {
        let length = sequence.len();
        if self.loop_length == 0 || length < self.loop_length {
            self.loop_length = length;
            self.loop_sequence = sequence.to_vec();
            if self.config.options.verbose {
                logln!(
                    "# loop {length}: {}",
                    String::from_utf8_lossy(&self.loop_sequence)
                );
            }
        }
    }

    /// Walk the graph from a k-mer, following up to `MAX_BRANCHES` nested branches.
    ///
    /// Branches share one path buffer and one table of visited k-mers, which is
    /// rolled back when a branch ends.
    fn walk_forward(&mut self, start: &[u8]) -> Vec<Vec<u8>> {
        let k = start.len();
        let k_graph = std::mem::take(&mut self.k_graph);
        let alt_graph = std::mem::take(&mut self.alt_graph);
        let mut paths = Vec::new();
        let mut path = start.to_vec();
        let mut visits: HashMap<&[u8], Visit> = HashMap::new();
        let mut undo: Vec<(&[u8], Option<Visit>)> = Vec::new();
        let mut pending: Vec<Branch> = Vec::new();
        let mut branches = 0;
        loop {
            let at = path.len() - k;
            let next = k_graph
                .get_key_value(&path[at..])
                .and_then(|(kmer, &first)| {
                    let kmer = &kmer[..];
                    let previous = visits.get(kmer).copied();
                    let count = previous.map_or(1, |visit| visit.count + 1);
                    visits.insert(kmer, Visit { last: at, count });
                    undo.push((kmer, previous));

                    let mut visited = |base| {
                        path.push(base);
                        let visit = visits.get(&path[at + 1..]).copied();
                        path.pop();
                        visit
                    };
                    let one = visited(first);
                    let Some(&second) = alt_graph.get(kmer) else {
                        if let Some(visit) = one {
                            self.note_loop(&path[visit.last..=at]);
                            if self.config.tr_safe || visit.count > 1 {
                                return None;
                            }
                        }
                        return Some(first);
                    };
                    let two = visited(second);
                    // The current k-mer itself only counts as seen from an earlier visit.
                    let seen = |visit: Option<Visit>| {
                        visit.is_some_and(|visit| visit.last < at || visit.count > 1)
                    };
                    if seen(one) || seen(two) {
                        let last = one.into_iter().chain(two).map(|visit| visit.last).min();
                        self.note_loop(&path[last.unwrap_or(at)..=at]);
                        if self.config.tr_safe {
                            return None;
                        }
                    }
                    match (seen(one), seen(two)) {
                        (true, true) => None,
                        (true, false) => Some(second),
                        (false, true) => Some(first),
                        (false, false) if branches >= MAX_BRANCHES => None,
                        (false, false) => {
                            branches += 1;
                            pending.push(Branch {
                                path_len: path.len(),
                                undo_len: undo.len(),
                                next: second,
                                branches,
                            });
                            Some(first)
                        }
                    }
                });
            if let Some(base) = next {
                path.push(base);
                continue;
            }
            paths.push(path.clone());
            let Some(branch) = pending.pop() else {
                break;
            };
            for (kmer, previous) in undo.drain(branch.undo_len..).rev() {
                match previous {
                    Some(visit) => visits.insert(kmer, visit),
                    None => visits.remove(kmer),
                };
            }
            path.truncate(branch.path_len);
            path.push(branch.next);
            branches = branch.branches;
        }
        drop(visits);
        drop(undo);
        self.k_graph = k_graph;
        self.alt_graph = alt_graph;
        paths
    }

    /// Paths from a starting sequence of exactly K bases, longest first.
    pub fn paths_forward(&mut self, starting_kmer: &[u8]) -> Vec<Vec<u8>> {
        if starting_kmer.is_empty() || starting_kmer.len() != self.config.options.k {
            return Vec::new();
        }
        if self.k_graph.is_empty() {
            self.build_graph();
        }
        if self.config.options.debug {
            log!("pathsForward: {}", String::from_utf8_lossy(starting_kmer));
        }
        let mut paths = self.walk_forward(starting_kmer);
        paths.sort_by_key(|path| std::cmp::Reverse(path.len()));
        if self.config.options.debug {
            logln!(": {} paths", paths.len());
            for path in &paths {
                logln!("  [{}]{}", path.len(), String::from_utf8_lossy(path));
            }
        }
        paths
    }

    pub fn paths_reverse(&mut self, starting_kmer: &[u8]) -> Vec<Vec<u8>> {
        self.paths_forward(&bases::reverse_complement(starting_kmer))
            .iter()
            .map(|p| bases::reverse_complement(p))
            .collect()
    }

    pub fn try_forward(&mut self, anchor: &[u8]) -> Vec<Vec<u8>> {
        let k = self.config.options.k;
        for (i, start) in anchor.chunks_exact(k).enumerate() {
            let prefix = i * k;
            let paths = self.paths_forward(start);
            if paths
                .first()
                .is_some_and(|p| p.len() > anchor.len() - prefix + MIN_EXTEND)
            {
                return paths
                    .into_iter()
                    .map(|p| [&anchor[..prefix], &p].concat())
                    .collect();
            }
        }
        vec![anchor.to_vec()]
    }

    pub fn try_reverse(&mut self, anchor: &[u8]) -> Vec<Vec<u8>> {
        self.try_forward(&bases::reverse_complement(anchor))
            .iter()
            .map(|p| bases::reverse_complement(p))
            .collect()
    }

    /// Walk from both anchors. Also returns the sequence of a loop if there is one.
    pub fn multi_bridge(
        &mut self,
        left: &[u8],
        right: &[u8],
    ) -> (Vec<Vec<u8>>, Vec<Vec<u8>>, Vec<u8>) {
        let forward = self.try_forward(left);
        let reverse = self.try_reverse(right);
        (forward, reverse, self.loop_sequence.clone())
    }

    pub fn novel(&mut self, reference: &mut Assembler<'_>) -> Vec<Vec<u8>> {
        let k = self.config.options.k;
        if self.config.options.verbose {
            logln!("Assembling novel sequence: {self}, ref {reference}");
        }
        self.prune_pileups(MIN_DEPTH);
        let mut seeds: Vec<_> = self
            .pileups
            .iter()
            .map(|(key, (order, _))| (key.clone(), *order))
            .collect();
        seeds.sort_by_cached_key(|(key, order)| {
            let hash = key.iter().fold(0u32, |hash, &byte| {
                hash.wrapping_mul(31).wrapping_add(byte.into())
            });
            let improved = hash ^ (hash >> 16);
            (
                improved as usize & (self.pileup_table_size - 1),
                improved as i32,
                *order,
            )
        });
        let mut used = HashSet::new();
        let mut paths = Vec::new();
        for (seed, _) in seeds {
            if used.contains(&seed) {
                continue;
            }
            let forward = self.paths_forward(&seed);
            let reverse = self.paths_reverse(&seed);
            let path = [&reverse[0][..], &forward[0][k..]].concat();
            for kmer in path.windows(k) {
                used.insert(Kmer::from(kmer));
                used.insert(bases::reverse_complement(kmer).into());
            }
            if path.len() >= MIN_NOVEL {
                paths.push(path);
            }
        }
        paths.reverse();
        paths.sort_by_key(|p| std::cmp::Reverse(p.len()));
        paths.retain(|path| {
            let novel = path
                .windows(k)
                .filter(|&kmer| !reference.k_graph.contains_key(kmer))
                .count();
            if novel >= MIN_NOVEL && pct(novel as i64, (path.len() - k + 1) as i64) >= MIN_NOVEL_PCT
            {
                reference.add_graph_seq(path);
                if self.config.options.verbose {
                    let percent = pct(novel as i64, (path.len() - k + 1) as i64);
                    logln!(
                        "novel {} {percent}% {}",
                        path.len(),
                        String::from_utf8_lossy(path)
                    );
                }
                true
            } else {
                false
            }
        });
        paths
    }
}

impl fmt::Display for Assembler<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "<assembler K={} nReads={} nBases={} nKmers={}>",
            self.config.options.k,
            self.n_reads,
            self.n_bases,
            self.pileups.len()
        )
    }
}
