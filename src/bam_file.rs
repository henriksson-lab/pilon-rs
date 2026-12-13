// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 BamFile.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{self, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

use noodles::{
    bam, bgzf,
    core::{Position, Region as QueryRegion},
    sam,
};
use sam::alignment::record::{cigar::Op, Flags};

use crate::{pile_up_region::PileUpRegion, pilon::Config, region::Region, utils::pct};

type IndexedReader = bam::io::IndexedReader<bgzf::io::Reader<File>>;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum BamType {
    Auto,
    Frags,
    Jumps,
    Unpaired,
}

impl BamType {
    pub fn name(self) -> &'static str {
        match self {
            Self::Auto => "bam",
            Self::Frags => "frags",
            Self::Jumps => "jumps",
            Self::Unpaired => "unpaired",
        }
    }
    pub fn default_max_insert(self) -> i32 {
        if self == Self::Frags {
            500
        } else {
            10_000
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReadType {
    Short,
    Nanopore,
    Pacbio,
}

#[derive(Clone, Debug)]
pub struct Alignment {
    pub name: Vec<u8>,
    pub flags: Flags,
    pub reference: Option<usize>,
    pub mate_reference: Option<usize>,
    pub start: i32,
    pub end: i32,
    pub insert: i32,
    pub mapq: i64,
    pub cigar: Vec<Op>,
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
    pub raw: bam::Record,
    pub(crate) dump_header: Option<Arc<sam::Header>>,
}

impl Alignment {
    pub(crate) fn new(raw: bam::Record) -> io::Result<Self> {
        let start = raw
            .alignment_start()
            .transpose()?
            .map_or(0, |p| usize::from(p) as i32);
        let cigar: Vec<_> = raw.cigar().iter().collect::<io::Result<_>>()?;
        let reference_len: usize = cigar
            .iter()
            .filter(|op| op.kind().consumes_reference())
            .map(|op| op.len())
            .sum();
        let bam_qualities = raw.quality_scores();
        let qualities = if bam_qualities.as_ref().iter().all(|&score| score == 255) {
            Vec::new()
        } else {
            bam_qualities.iter().collect()
        };
        Ok(Self {
            name: raw.name().map_or_else(Vec::new, |s| s.to_vec()),
            flags: raw.flags(),
            reference: raw.reference_sequence_id().transpose()?,
            mate_reference: raw.mate_reference_sequence_id().transpose()?,
            start,
            end: if start == 0 {
                0
            } else {
                start + reference_len as i32 - 1
            },
            insert: raw.template_length(),
            mapq: raw
                .mapping_quality()
                .map_or(255, |q| i64::from(u8::from(q))),
            bases: raw.sequence().iter().collect(),
            qualities,
            cigar,
            raw,
            dump_header: None,
        })
    }

    pub fn reverse(&self) -> bool {
        self.flags.is_reverse_complemented()
    }
}

#[derive(Clone, Debug, Default)]
pub struct InsertSizeStats {
    pub count: i64,
    pub sum: i64,
    pub sum_sq: i64,
}

impl InsertSizeStats {
    pub fn add(&mut self, size: i32) {
        self.sum += i64::from(size);
        self.sum_sq += i64::from(size.wrapping_mul(size));
        self.count += 1;
    }

    pub fn mean(&self) -> f64 {
        if self.count > 0 {
            self.sum as f64 / self.count as f64
        } else {
            0.0
        }
    }

    pub fn sigma(&self) -> f64 {
        if self.sum > 0 {
            (self.sum_sq as f64 / self.count as f64 - self.mean().powi(2))
                .abs()
                .sqrt()
        } else {
            0.0
        }
    }

    pub fn reset(&mut self) {
        *self = Self::default();
    }

    pub fn max_insert_size(&self) -> i32 {
        if self.count > 1000 {
            (self.mean() + 3.0 * self.sigma()).round() as i32
        } else {
            0
        }
    }
}

#[derive(Default)]
pub struct MateMap {
    first: BTreeMap<Vec<u8>, Alignment>,
    second: BTreeMap<Vec<u8>, Alignment>,
}

impl MateMap {
    pub fn new(reads: impl IntoIterator<Item = Alignment>) -> Self {
        let mut map = Self::default();
        map.add_reads(reads);
        map
    }

    pub fn add_reads(&mut self, reads: impl IntoIterator<Item = Alignment>) {
        for read in reads {
            self.add_read(read);
        }
    }

    pub fn add_read(&mut self, read: Alignment) {
        let map = if read.flags.is_first_segment() {
            &mut self.first
        } else {
            &mut self.second
        };
        map.insert(read.name.clone(), read);
    }

    pub fn lookup_mate(&self, read: &Alignment) -> Option<&Alignment> {
        let map = if read.flags.is_first_segment() {
            &self.second
        } else {
            &self.first
        };
        map.get(&read.name)
    }

    pub fn find_strays(&self, strays: &Self) -> Vec<Alignment> {
        self.first
            .values()
            .chain(self.second.values())
            .rev()
            .filter(|read| self.lookup_mate(read).is_none())
            .filter_map(|read| strays.lookup_mate(read).cloned())
            .collect()
    }

    pub fn add_strays(&mut self, strays: &Self) {
        for mate in self.find_strays(strays) {
            self.add_read(mate);
        }
    }

    pub fn pairs(&self) -> impl Iterator<Item = (&Alignment, &Alignment)> {
        self.first
            .iter()
            .rev()
            .filter_map(|(name, first)| self.second.get(name).map(|second| (first, second)))
            .flat_map(|(first, second)| [(second, first), (first, second)])
    }

    pub fn n_strays(&self) -> usize {
        self.pairs().count()
    }

    pub fn print_debug(&self) {
        println!(
            "mm: {}+{}={}",
            self.first.len(),
            self.second.len(),
            self.n_strays() / 2
        );
    }
}

pub struct BamFile {
    pub path: PathBuf,
    pub bam_type: BamType,
    pub read_type: ReadType,
    pub header: Arc<sam::Header>,
    pub base_count: i64,
    pub mapped: usize,
    pub unmapped: usize,
    pub filtered: usize,
    pub proper: usize,
    pub insert_fr: InsertSizeStats,
    pub insert_rf: InsertSizeStats,
    pub insert_unpaired: InsertSizeStats,
    pub stray_mates: MateMap,
    huge: i32,
}

impl BamFile {
    pub fn new(path: PathBuf, bam_type: BamType, read_type: ReadType) -> io::Result<Self> {
        let mut reader = Self::open_indexed(&path).map_err(|error| {
            io::Error::other(format!("{} must be indexed BAM: {error}", path.display()))
        })?;
        let header = Arc::new(reader.read_header()?);
        Ok(Self {
            path,
            bam_type,
            read_type,
            header,
            base_count: 0,
            mapped: 0,
            unmapped: 0,
            filtered: 0,
            proper: 0,
            insert_fr: InsertSizeStats::default(),
            insert_rf: InsertSizeStats::default(),
            insert_unpaired: InsertSizeStats::default(),
            stray_mates: MateMap::default(),
            huge: 5 * bam_type.default_max_insert(),
        })
    }

    fn open_indexed(path: &Path) -> io::Result<IndexedReader> {
        let builder = bam::io::indexed_reader::Builder::default;
        match builder().build_from_path(path) {
            Err(error)
                if error.kind() == io::ErrorKind::NotFound
                    && path.with_extension("bai").is_file() =>
            {
                let index = bam::bai::fs::read(path.with_extension("bai"))?;
                builder().set_index(index).build_from_path(path)
            }
            other => other,
        }
    }

    pub fn reader(&self) -> io::Result<IndexedReader> {
        let mut reader = Self::open_indexed(&self.path)?;
        reader.read_header()?;
        Ok(reader)
    }

    pub fn get_seqs(&self) -> Vec<(String, usize)> {
        self.header
            .reference_sequences()
            .iter()
            .map(|(name, seq)| (name.to_string(), usize::from(seq.length())))
            .collect()
    }

    pub fn get_seq_names(&self) -> BTreeSet<String> {
        self.get_seqs().into_iter().map(|(n, _)| n).collect()
    }

    pub fn print_index_stats(&self, out: &mut impl Write) -> io::Result<()> {
        let reader = self.reader()?;
        for ((name, len), sequence) in self
            .get_seqs()
            .into_iter()
            .zip(reader.index().reference_sequences())
        {
            write!(out, "{name} length=\t{len}")?;
            if let Some(meta) = sequence.metadata() {
                write!(
                    out,
                    "\tAligned={}\tUnaligned={}",
                    meta.mapped_record_count(),
                    meta.unmapped_record_count()
                )?;
            }
            writeln!(out)?;
        }
        writeln!(
            out,
            "NoCoordinateCount={}",
            reader.index().unplaced_unmapped_record_count().unwrap_or(0)
        )
    }

    pub fn validate_seqs(&self, names: &BTreeSet<String>) -> io::Result<()> {
        if self.get_seq_names().is_disjoint(names) {
            return Err(io::Error::other(format!(
                "{} has no alignment reference among {:?}",
                self.path.display(),
                names
            )));
        }
        Ok(())
    }

    pub fn validate_read(flags: Flags, config: &Config) -> bool {
        (config.options.nonpf || !flags.is_qc_fail())
            && (config.options.duplicates || !flags.is_duplicate())
            && !flags.is_secondary()
    }

    pub fn get_unaligned(&self, config: &Config) -> io::Result<Vec<Alignment>> {
        let mut reader = self.reader()?;
        let records = reader.query_unmapped()?;
        records
            .filter_map(|r| match r {
                Ok(raw) if Self::validate_read(raw.flags(), config) => Some(Alignment::new(raw)),
                Ok(_) => None,
                Err(error) => Some(Err(error)),
            })
            .collect()
    }

    fn query(
        reader: &mut IndexedReader,
        header: &sam::Header,
        region: &Region,
        mut process: impl FnMut(bam::Record) -> io::Result<()>,
    ) -> io::Result<()> {
        if !header
            .reference_sequences()
            .contains_key(region.name.as_bytes())
        {
            return Ok(());
        }
        let start = Position::try_from(region.start.max(1) as usize).map_err(io::Error::other)?;
        let end = Position::try_from(region.stop.max(1) as usize).map_err(io::Error::other)?;
        let query = QueryRegion::new(region.name.as_str(), start..=end);
        for record in reader.query(header, &query)?.records() {
            process(record?)?;
        }
        Ok(())
    }

    fn read_alignment(&self, raw: bam::Record, config: &Config) -> io::Result<Alignment> {
        let mut read = Alignment::new(raw)?;
        if config.options.dumpreads {
            read.dump_header = Some(Arc::clone(&self.header));
        }
        Ok(read)
    }

    pub fn process(
        &mut self,
        pileup: &mut PileUpRegion,
        reference: &[u8],
        config: &Config,
    ) -> io::Result<i64> {
        let range = Region::new(
            &pileup.region.name,
            (pileup.region.start - 10_000).max(1),
            (pileup.region.stop + 10_000).min(reference.len() as i32),
        );
        let before = pileup.base_count;
        let coverage = pileup.coverage();
        let kind = self.read_type;
        let header = Arc::clone(&self.header);
        let mut reader = self.reader()?;
        let mut last_position = 0;
        const PRINT_INTERVAL: i32 = 100_000;
        Self::query(&mut reader, &header, &range, |raw| {
            if config.options.verbose {
                let position = raw
                    .alignment_start()
                    .transpose()?
                    .map_or(0, |p| usize::from(p) as i32);
                if position > last_position + PRINT_INTERVAL {
                    last_position = PRINT_INTERVAL * (position / PRINT_INTERVAL);
                    print!("...{last_position}");
                }
            }
            if Self::validate_read(raw.flags(), config) {
                let read = self.read_alignment(raw, config)?;
                let insert = pileup.add_read(&read, reference, kind, config);
                self.add_insert(insert, read.reverse(), false);
            }
            Ok(())
        })?;
        self.base_count += pileup.base_count - before;
        Ok(pileup.coverage() - coverage)
    }

    pub fn add_insert(&mut self, insert: i32, reverse: bool, unpaired: bool) {
        if insert <= 0 || insert >= self.huge {
            return;
        }
        if unpaired {
            self.insert_unpaired.add(insert);
        } else if !reverse {
            self.insert_fr.add(insert);
        } else {
            self.insert_rf.add(insert);
        }
    }

    fn insert_count(&self) -> i64 {
        self.insert_fr.count + self.insert_rf.count + self.insert_unpaired.count
    }
    pub fn pct_fr(&self) -> i64 {
        pct(self.insert_fr.count, self.insert_count())
    }
    pub fn pct_rf(&self) -> i64 {
        pct(self.insert_rf.count, self.insert_count())
    }
    pub fn pct_unpaired(&self) -> i64 {
        pct(self.insert_unpaired.count, self.insert_count())
    }
    pub fn insert_size_mean(&self) -> f64 {
        self.insert_stats().mean()
    }
    pub fn insert_size_sigma(&self) -> f64 {
        self.insert_stats().sigma()
    }

    fn insert_stats(&self) -> &InsertSizeStats {
        if self.pct_fr() >= 50 {
            &self.insert_fr
        } else {
            &self.insert_rf
        }
    }

    pub fn max_insert_size(&self) -> i32 {
        let max = self
            .insert_fr
            .max_insert_size()
            .max(self.insert_rf.max_insert_size())
            .max(self.insert_unpaired.max_insert_size());
        if max > 0 {
            max
        } else {
            self.bam_type.default_max_insert()
        }
    }

    pub fn auto_bam(&self) -> BamType {
        let fr = self.pct_fr();
        let rf = self.pct_rf();
        let unpaired = self.pct_unpaired();
        if unpaired >= fr && unpaired >= rf {
            BamType::Unpaired
        } else if (if rf > fr {
            self.insert_rf.mean()
        } else {
            self.insert_fr.mean()
        }) >= 700.0
        {
            BamType::Jumps
        } else {
            BamType::Frags
        }
    }

    pub fn scan(&mut self, names: &BTreeSet<String>, config: &Config) -> io::Result<()> {
        let mut reader = self.reader()?;
        let dictionary = self.get_seqs();
        for raw in reader.records() {
            let raw = raw?;
            let flags = raw.flags();
            if !Self::validate_read(flags, config) {
                self.filtered += 1;
            } else if flags.is_unmapped() {
                self.unmapped += 1;
            } else {
                self.mapped += 1;
                if !flags.is_segmented() {
                    self.add_insert(
                        raw.sequence().len() as i32,
                        flags.is_reverse_complemented(),
                        true,
                    );
                } else if flags.is_properly_segmented() {
                    self.proper += 1;
                    self.add_insert(
                        raw.template_length(),
                        flags.is_reverse_complemented(),
                        false,
                    );
                } else if config.strays() && !flags.is_mate_unmapped() {
                    let references = [
                        raw.reference_sequence_id().transpose()?,
                        raw.mate_reference_sequence_id().transpose()?,
                    ];
                    if references
                        .into_iter()
                        .flatten()
                        .any(|id| names.contains(&dictionary[id].0))
                    {
                        self.stray_mates.add_read(self.read_alignment(raw, config)?);
                    }
                }
            }
        }
        let total = self.mapped + self.unmapped + self.filtered;
        print!(
            "{}: {total} reads, {} filtered, {} mapped, {} proper",
            self.path.display(),
            self.filtered,
            self.mapped,
            self.proper
        );
        if config.strays() {
            print!(", {} stray", self.stray_mates.n_strays());
        }
        for (label, percent, stats) in [
            ("FR", self.pct_fr(), &self.insert_fr),
            ("RF", self.pct_rf(), &self.insert_rf),
            ("Unpaired", self.pct_unpaired(), &self.insert_unpaired),
        ] {
            if percent >= 10 {
                print!(
                    ", {label} {percent}% {:.0}+/-{:.0}",
                    stats.mean(),
                    stats.sigma()
                );
            }
        }
        print!(", max {}", self.max_insert_size());
        if self.bam_type == BamType::Auto {
            self.bam_type = self.auto_bam();
            print!(" {}", self.bam_type.name());
        }
        println!();
        Ok(())
    }

    pub fn reads_in_region(&self, region: &Region, config: &Config) -> io::Result<Vec<Alignment>> {
        let mut reads = Vec::new();
        let mut reader = self.reader()?;
        Self::query(&mut reader, &self.header, region, |raw| {
            if Self::validate_read(raw.flags(), config) {
                reads.push(self.read_alignment(raw, config)?);
            }
            Ok(())
        })?;
        Ok(reads)
    }

    pub fn flank_region(&self, region: &Region) -> Region {
        let flank = self.max_insert_size();
        Region::new(
            &region.name,
            (region.start - flank).max(1),
            region.stop + flank,
        )
    }

    pub fn recruit_flank_reads(
        &self,
        region: &Region,
        config: &Config,
    ) -> io::Result<Vec<Alignment>> {
        let flanks = self.flank_region(region);
        let mut reads = self.reads_in_region(&flanks, config)?;
        if config.options.debug {
            println!("readsInRegion flanks: {flanks} {} reads", reads.len());
        }
        if config.strays() && self.bam_type != BamType::Unpaired {
            let map = MateMap::new(reads.iter().cloned());
            if config.options.debug {
                map.print_debug();
            }
            let strays = map.find_strays(&self.stray_mates);
            if config.options.debug {
                println!("findStrays: {}", strays.len());
                map.print_debug();
            }
            reads.extend(strays);
        }
        Ok(reads)
    }

    pub fn recruit_bad_mates(
        &self,
        region: &Region,
        config: &Config,
    ) -> io::Result<Vec<Alignment>> {
        let midpoint = region.midpoint();
        let flanks = self.flank_region(region);
        let mut map = MateMap::new(self.reads_in_region(&flanks, config)?);
        if config.strays() {
            if config.options.debug {
                map.print_debug();
            }
            map.add_strays(&self.stray_mates);
            if config.options.debug {
                map.print_debug();
            }
        }
        let fr_pct = self.pct_fr();
        let mut mates: Vec<_> = map
            .pairs()
            .filter_map(|(r1, r2)| {
                if r1.flags.is_unmapped() || r1.flags.is_properly_segmented() {
                    return None;
                }
                let fr =
                    (r1.start < midpoint && !r1.reverse()) || (r1.end > midpoint && r1.reverse());
                let orientation = if fr_pct > 90 {
                    fr
                } else if fr_pct < 10 {
                    !fr
                } else {
                    true
                };
                (orientation && (flanks.in_region(r1.start) || flanks.in_region(r1.end)))
                    .then(|| r2.clone())
            })
            .collect();
        // Upstream prepends accepted mates to the output list.
        mates.reverse();
        if config.options.debug {
            println!("# Filtered jumps {}/{}", mates.len(), map.n_strays());
        }
        Ok(mates)
    }
}
