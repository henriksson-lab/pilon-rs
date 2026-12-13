// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Assembler.scala (2026-12-13).

use std::{
    collections::{hash_map::Entry, HashMap, HashSet},
    fmt,
};

use crate::{bam_file::Alignment, bases, pile_up::PileUp, pilon::Config, utils::pct};

pub const MIN_DEPTH: i64 = 5;
pub const MIN_EXTEND: usize = 20;
pub const MAX_BRANCHES: usize = 5;
pub const MIN_NOVEL: usize = 200;
pub const MIN_NOVEL_PCT: i64 = 50;

type Kmer = Vec<u8>;
type KmerGraph = HashMap<Kmer, Kmer>;

pub struct Assembler<'a> {
    pub min_depth: i64,
    pub config: &'a Config,
    pileups: HashMap<Kmer, (usize, PileUp)>,
    pileup_table_size: usize,
    next_pileup: usize,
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
            print!("...{}", self.n_reads);
        }
        if self.n_reads.is_multiple_of(100_000) {
            self.prune_pileups(2);
        }
    }

    pub fn add_to_pileups(&mut self, bases: &[u8], quals: &[u8], mq: i64) {
        let k = self.config.options.k;
        for (window, &qual) in bases.windows(k + 1).zip(quals.iter().skip(k)) {
            let count = self.pileups.len();
            let pileup = match self.pileups.entry(window[..k].to_vec()) {
                Entry::Occupied(entry) => &mut entry.into_mut().1,
                Entry::Vacant(entry) => {
                    // Preserve the Scala hash table's traversal order for novel contig seeds.
                    if count + 1 >= self.pileup_table_size * 3 / 4 {
                        self.pileup_table_size *= 2;
                    }
                    let order = self.next_pileup;
                    self.next_pileup += 1;
                    &mut entry.insert((order, PileUp::default())).1
                }
            };
            pileup.add(
                window[k],
                i64::from(qual as i8),
                mq,
                self.config.options.minqual,
            );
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
            let from = window[..k].to_vec();
            let to = window[1..].to_vec();
            let graph = if self.k_graph.get(&from).is_some_and(|next| *next != to) {
                &mut self.alt_graph
            } else {
                &mut self.k_graph
            };
            Self::add_link(graph, from, to);
        }
    }

    pub fn add_link(graph: &mut KmerGraph, from: Kmer, to: Kmer) {
        graph.insert(from, to);
    }

    pub fn build_graph(&mut self) {
        if self.config.options.debug {
            println!("building kmer Graph");
        }
        let pileups = std::mem::take(&mut self.pileups);
        self.pileup_table_size = 16;
        self.next_pileup = 0;
        for (kmer, (_, pileup)) in pileups {
            if pileup.depth() < self.min_depth {
                continue;
            }
            let call = pileup.base_call(self.config.options.oldindel);
            let mut next = kmer[1..].to_vec();
            next.push(call.base);
            let graph = if self.k_graph.get(&kmer).is_some_and(|n| *n != next) {
                &mut self.alt_graph
            } else {
                &mut self.k_graph
            };
            Self::add_link(graph, kmer.clone(), next);
            if !call.homo {
                let mut next = kmer[1..].to_vec();
                next.push(call.alt_base);
                Self::add_link(&mut self.alt_graph, kmer, next);
            }
        }
        if self.config.options.debug {
            println!(
                "kmer graph: t={} mt={}",
                self.k_graph.len(),
                self.alt_graph.len()
            );
        }
    }

    pub fn prune_pileups(&mut self, min_count: i64) {
        if self.config.options.debug {
            print!("[prune {}", self.pileups.len());
        }
        self.pileups
            .retain(|_, (_, pileup)| pileup.count() >= min_count);
        if self.config.options.debug {
            print!("->{}]", self.pileups.len());
        }
    }

    pub fn kmer_path_string(kmers: &[Kmer]) -> Vec<u8> {
        let Some((head, tail)) = kmers.split_first() else {
            return Vec::new();
        };
        let mut sequence = head.clone();
        sequence.extend(tail.iter().map(|kmer| *kmer.last().unwrap()));
        sequence
    }

    pub fn note_kmer_loop(&mut self, reverse_index: usize, kmers: &[Kmer]) {
        let length = reverse_index + 1;
        if self.loop_length == 0 || length < self.loop_length {
            self.loop_length = length;
            self.loop_sequence = Self::kmer_path_string(&kmers[kmers.len() - length..]);
            self.loop_sequence.truncate(length);
            if self.config.options.verbose {
                println!(
                    "# loop {length}: {}",
                    String::from_utf8_lossy(&self.loop_sequence)
                );
            }
        }
    }

    pub fn kmer_paths_forward(&mut self, mut kmers: Vec<Kmer>, branches: usize) -> Vec<Vec<Kmer>> {
        loop {
            let kmer = kmers.last().unwrap();
            let Some(first) = self.k_graph.get(kmer).cloned() else {
                return vec![kmers];
            };
            if let Some(second) = self.alt_graph.get(kmer).cloned() {
                let prior = &kmers[..kmers.len() - 1];
                let seen_first = prior.contains(&first);
                let seen_second = prior.contains(&second);
                if seen_first || seen_second {
                    let one = kmers.iter().rev().position(|k| *k == first);
                    let two = kmers.iter().rev().position(|k| *k == second);
                    let index = one.into_iter().chain(two).max().unwrap();
                    self.note_kmer_loop(index, &kmers);
                    if self.config.tr_safe {
                        return vec![kmers];
                    }
                }
                match (seen_first, seen_second) {
                    (true, true) => return vec![kmers],
                    (true, false) => {
                        kmers.push(second);
                        continue;
                    }
                    (false, true) => {
                        kmers.push(first);
                        continue;
                    }
                    (false, false) => {}
                }
                if branches >= MAX_BRANCHES {
                    return vec![kmers];
                }
                let mut other = kmers.clone();
                kmers.push(first);
                other.push(second);
                let mut paths = self.kmer_paths_forward(kmers, branches + 1);
                paths.extend(self.kmer_paths_forward(other, branches + 1));
                return paths;
            }
            if let Some(index) = kmers.iter().rev().position(|k| *k == first) {
                self.note_kmer_loop(index, &kmers);
                if self.config.tr_safe || kmers.iter().filter(|kmer| **kmer == first).count() > 1 {
                    return vec![kmers];
                }
            }
            kmers.push(first);
        }
    }

    pub fn paths_forward(&mut self, starting_kmer: &[u8]) -> Vec<Vec<u8>> {
        assert_eq!(starting_kmer.len(), self.config.options.k);
        if self.k_graph.is_empty() {
            self.build_graph();
        }
        if self.config.options.debug {
            print!("pathsForward: {}", String::from_utf8_lossy(starting_kmer));
        }
        let mut paths: Vec<_> = self
            .kmer_paths_forward(vec![starting_kmer.to_vec()], 0)
            .iter()
            .map(|kmers| Self::kmer_path_string(kmers))
            .collect();
        paths.sort_by_key(|path| std::cmp::Reverse(path.len()));
        if self.config.options.debug {
            println!(": {} paths", paths.len());
            for path in &paths {
                println!("  [{}]{}", path.len(), String::from_utf8_lossy(path));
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

    pub fn multi_bridge(
        &mut self,
        left: &[u8],
        right: &[u8],
    ) -> (Vec<Vec<u8>>, Vec<Vec<u8>>, Vec<u8>) {
        (
            self.try_forward(left),
            self.try_reverse(right),
            self.loop_sequence.clone(),
        )
    }

    pub fn novel(&mut self, reference: &mut Assembler<'_>) -> Vec<Vec<u8>> {
        let k = self.config.options.k;
        if self.config.options.verbose {
            println!("Assembling novel sequence: {self}, ref {reference}");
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
                used.insert(kmer.to_vec());
                used.insert(bases::reverse_complement(kmer));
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
                    println!(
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
