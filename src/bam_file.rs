// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 BamFile.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{self, Cursor, Read, Seek, Write},
    ops::ControlFlow,
    path::PathBuf,
    sync::Arc,
};

use noodles::{
    bam, bgzf,
    core::{region::Interval, Position},
    csi::{
        self,
        binning_index::{
            index::{reference_sequence::bin::Chunk, Header},
            ReferenceSequence,
        },
        BinningIndex,
    },
    sam,
};
use sam::alignment::record::{cigar::Op, Flags};

use crate::{
    alignment_batch::AlignmentBatch,
    bam_input::{self, invalid},
    pile_up_region::PileUpRegion,
    pilon::Config,
    region::Region,
    utils::{in_file, java_fixed, pct},
};

pub trait ReadSeek: Read + Seek {}
impl<T: Read + Seek> ReadSeek for T {}

type BamSource = Box<dyn ReadSeek>;
type SourceReader = bam_input::BlockReader<BamSource>;
type OpenBam = dyn Fn() -> io::Result<BamSource> + Send + Sync;

#[derive(Clone)]
struct SharedIndex(Arc<dyn BinningIndex + Send + Sync>);

impl BinningIndex for SharedIndex {
    fn min_shift(&self) -> u8 {
        self.0.min_shift()
    }
    fn depth(&self) -> u8 {
        self.0.depth()
    }
    fn header(&self) -> Option<&Header> {
        self.0.header()
    }
    fn reference_sequences(&self) -> Box<dyn Iterator<Item = &dyn ReferenceSequence> + '_> {
        self.0.reference_sequences()
    }
    fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.0.unplaced_unmapped_record_count()
    }
    fn query(&self, id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        self.0.query(id, interval)
    }
    fn last_first_record_start_position(&self) -> Option<bgzf::VirtualPosition> {
        self.0.last_first_record_start_position()
    }
}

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
    /// The record as stored in the BAM, kept only when reads are dumped.
    pub raw: Option<bam::Record>,
    pub(crate) dump_header: Option<Arc<sam::Header>>,
}

/// Bases of the reference and of the read that a CIGAR covers.
pub(crate) fn cigar_lengths(cigar: &[Op]) -> (u64, u64) {
    cigar.iter().fold((0, 0), |(reference, read), op| {
        let covered = |consumes| if consumes { op.len() as u64 } else { 0 };
        (
            reference.saturating_add(covered(op.kind().consumes_reference())),
            read.saturating_add(covered(op.kind().consumes_read())),
        )
    })
}

impl Alignment {
    pub(crate) fn new(raw: &bam::Record) -> io::Result<Self> {
        let beyond = |_| invalid("BAM record extends beyond the largest position");
        let start = raw.alignment_start().transpose()?;
        let start = i32::try_from(start.map_or(0, usize::from)).map_err(beyond)?;
        let cigar: Vec<_> = raw.cigar().iter().collect::<io::Result<_>>()?;
        let (reference_len, read_len) = cigar_lengths(&cigar);
        let bases: Vec<u8> = raw.sequence().iter().collect();
        if !cigar.is_empty() && !bases.is_empty() && read_len != bases.len() as u64 {
            return Err(invalid(
                "BAM record has different CIGAR and sequence lengths",
            ));
        }
        let end = if start == 0 {
            0
        } else {
            i32::try_from(i64::from(start) + reference_len as i64 - 1).map_err(beyond)?
        };
        let bam_qualities = raw.quality_scores();
        let qualities = if matches!(bam_qualities.as_ref().first(), None | Some(255)) {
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
            end,
            insert: raw.template_length(),
            mapq: raw
                .mapping_quality()
                .map_or(255, |q| i64::from(u8::from(q))),
            bases,
            qualities,
            cigar,
            raw: None,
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
        self.sum_sq += i64::from(size) * i64::from(size);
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

    fn accumulate(&mut self, other: Self) {
        self.count += other.count;
        self.sum += other.sum;
        self.sum_sq += other.sum_sq;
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

    /// Mates held here for reads whose mate is absent from the list.
    fn missing_mates(&self, reads: &[Alignment]) -> Vec<Alignment> {
        let (first, second): (Vec<_>, Vec<_>) =
            reads.iter().partition(|read| read.flags.is_first_segment());
        let [first, second] = [first, second].map(|reads| {
            let names = reads.into_iter().map(|read| &read.name[..]);
            names.collect::<BTreeSet<_>>()
        });
        let missing_first = second
            .iter()
            .rev()
            .filter(|&name| !first.contains(name))
            .filter_map(|&name| self.first.get(name));
        let missing_second = first
            .iter()
            .rev()
            .filter(|&name| !second.contains(name))
            .filter_map(|&name| self.second.get(name));
        missing_first.chain(missing_second).cloned().collect()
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
        logln!(
            "mm: {}+{}={}",
            self.first.len(),
            self.second.len(),
            self.n_strays() / 2
        );
    }
}

#[derive(Default)]
pub(crate) struct PileupCounts {
    bases: i64,
    fr: InsertSizeStats,
    rf: InsertSizeStats,
}

enum AlignmentSource {
    Bam {
        open: Box<OpenBam>,
        index: SharedIndex,
    },
    Pileup(Box<AlignmentBatch>),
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
    source: AlignmentSource,
}

/// Whether any input holds PacBio or Nanopore reads.
pub(crate) fn has_long_reads(bams: &[BamFile]) -> bool {
    bams.iter().any(|bam| bam.read_type != ReadType::Short)
}

impl BamFile {
    pub fn new(path: PathBuf, bam_type: BamType, read_type: ReadType) -> io::Result<Self> {
        File::open(&path).map_err(in_file(&path))?;
        let index = bam_input::read_index(&path).map_err(|error| {
            let message = format!("{} must be indexed BAM: {error}", path.display());
            io::Error::new(error.kind(), message)
        })?;
        let source_path = path.clone();
        Self::from_source(path, index, bam_type, read_type, move || {
            File::open(&source_path)
        })
    }

    /// Use a BAM in memory with its parsed BAI or CSI index.
    pub fn from_bytes<I>(
        label: impl Into<PathBuf>,
        data: Arc<[u8]>,
        index: I,
        bam_type: BamType,
        read_type: ReadType,
    ) -> io::Result<Self>
    where
        I: BinningIndex + Send + Sync + 'static,
    {
        Self::from_source(label, index, bam_type, read_type, move || {
            Ok(Cursor::new(Arc::clone(&data)))
        })
    }

    /// Open an independent reader, positioned at the start of the BAM, for each scan or query.
    /// The index is reused across readers. The label is used for diagnostics.
    pub fn from_source<R, I>(
        label: impl Into<PathBuf>,
        index: I,
        bam_type: BamType,
        read_type: ReadType,
        open: impl Fn() -> io::Result<R> + Send + Sync + 'static,
    ) -> io::Result<Self>
    where
        R: Read + Seek + 'static,
        I: BinningIndex + Send + Sync + 'static,
    {
        let path = label.into();
        let open = Box::new(move || open().map(|source| Box::new(source) as BamSource));
        let index = SharedIndex(Arc::new(index));
        let header = bam_input::check_geometry(index.min_shift(), index.depth())
            .and_then(|()| open())
            .and_then(|source| bam_input::read_header(&mut bam_input::BlockReader::new(source)))
            .map_err(in_file(&path))?;
        let header = Arc::new(header);
        Ok(Self::with_source(
            path,
            bam_type,
            read_type,
            header,
            AlignmentSource::Bam { open, index },
        ))
    }

    /// Use positioned alignments directly for base and small-indel polishing.
    /// Features that recruit reads or emit raw alignments require a BAM source.
    pub fn from_alignments(
        label: impl Into<PathBuf>,
        mut batch: AlignmentBatch,
        bam_type: BamType,
        read_type: ReadType,
    ) -> Self {
        batch.sort();
        let header = Arc::new(batch.header.clone());
        Self::with_source(
            label.into(),
            bam_type,
            read_type,
            header,
            AlignmentSource::Pileup(Box::new(batch)),
        )
    }

    pub(crate) fn validate_source(&self, config: &Config) -> io::Result<()> {
        if matches!(self.source, AlignmentSource::Pileup(_))
            && (config.options.dumpreads
                || config
                    .fix_list
                    .iter()
                    .any(|mode| !matches!(mode.as_str(), "snps" | "indels" | "amb")))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "typed alignments support substitutions, ambiguity, and small-indel polishing",
            ));
        }
        Ok(())
    }

    fn with_source(
        path: PathBuf,
        bam_type: BamType,
        read_type: ReadType,
        header: Arc<sam::Header>,
        source: AlignmentSource,
    ) -> Self {
        Self {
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
            source,
        }
    }

    fn source(&self) -> io::Result<(SourceReader, &SharedIndex)> {
        let AlignmentSource::Bam { open, index } = &self.source else {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "expected a BAM alignment source",
            ));
        };
        Ok((bam_input::BlockReader::new(open()?), index))
    }

    /// Visit every record in file order.
    pub(crate) fn visit_all(
        &self,
        visit: impl FnMut(&bam::Record) -> io::Result<()>,
    ) -> io::Result<()> {
        self.visit_records(visit).map_err(in_file(&self.path))
    }

    fn visit_records(
        &self,
        mut visit: impl FnMut(&bam::Record) -> io::Result<()>,
    ) -> io::Result<()> {
        let (mut reader, _) = self.source()?;
        bam_input::read_header(&mut reader)?;
        bam_input::visit_records(reader, |raw| visit(raw).map(ControlFlow::Continue))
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
        let (_, index) = self.source()?;
        for ((name, len), sequence) in self.get_seqs().into_iter().zip(index.reference_sequences())
        {
            write!(out, "{name} length=\t{len}")?;
            if let Some(meta) = sequence.metadata() {
                write!(
                    out,
                    "\tAligned= {}\tUnaligned= {}",
                    meta.mapped_record_count(),
                    meta.unmapped_record_count()
                )?;
            }
            writeln!(out)?;
        }
        writeln!(
            out,
            "NoCoordinateCount= {}",
            index.unplaced_unmapped_record_count().unwrap_or(0)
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
        self.read_unaligned(config).map_err(in_file(&self.path))
    }

    fn read_unaligned(&self, config: &Config) -> io::Result<Vec<Alignment>> {
        let (mut reader, index) = self.source()?;
        if let Some(position) = index.last_first_record_start_position() {
            use bgzf::io::Seek as _;
            reader.seek_to_virtual_position(position)?;
        } else {
            bam_input::read_header(&mut reader)?;
        }
        let mut reads = Vec::new();
        bam_input::visit_records(reader, |raw| {
            // Unmapped reads placed at their mate's position belong to local assembly.
            if raw.reference_sequence_id().is_none() && Self::validate_read(raw.flags(), config) {
                reads.push(Alignment::new(raw)?);
            }
            Ok(ControlFlow::Continue(()))
        })?;
        Ok(reads)
    }

    /// Visit the records that overlap a region. Reads start at or before its end.
    fn query(
        &self,
        region: &Region,
        visit: impl FnMut(&bam::Record) -> io::Result<()>,
    ) -> io::Result<()> {
        self.visit_region(region, visit)
            .map_err(in_file(&self.path))
    }

    fn visit_region(
        &self,
        region: &Region,
        mut visit: impl FnMut(&bam::Record) -> io::Result<()>,
    ) -> io::Result<()> {
        let (mut reader, index) = self.source()?;
        let Some((id, _, sequence)) = self
            .header
            .reference_sequences()
            .get_full(region.name.as_bytes())
        else {
            return Ok(());
        };
        let start = region.start.max(1) as usize;
        if start > usize::from(sequence.length()) {
            return Ok(());
        }
        // An index can address fewer positions than a flanking region spans.
        let addressable = (1usize << (index.min_shift() + 3 * index.depth())) - 1;
        if start > addressable {
            return Ok(());
        }
        let stop = (region.stop.max(1) as usize)
            .min(sequence.length().into())
            .min(addressable)
            .max(start);
        let [first, last] = [start, stop].map(Position::try_from);
        let interval = first.map_err(io::Error::other)?..=last.map_err(io::Error::other)?;
        let chunks = index.query(id, interval.into())?;
        bam_input::visit_records(csi::io::Query::new(&mut reader, chunks), |raw| {
            if raw.reference_sequence_id().transpose()? != Some(id) {
                return Ok(ControlFlow::Continue(()));
            }
            let Some(position) = raw.alignment_start().transpose()?.map(usize::from) else {
                return Ok(ControlFlow::Continue(()));
            };
            if position > stop {
                return Ok(ControlFlow::Continue(()));
            }
            let mut span = 0u64;
            for op in raw.cigar().iter() {
                let op = op?;
                if op.kind().consumes_reference() {
                    span += op.len() as u64;
                }
            }
            if position as u64 + span.max(1) > start as u64 {
                visit(raw)?;
            }
            Ok(ControlFlow::Continue(()))
        })
    }

    fn read_alignment(&self, raw: &bam::Record, config: &Config) -> io::Result<Alignment> {
        let mut read = Alignment::new(raw)?;
        if config.options.dumpreads {
            read.dump_header = Some(Arc::clone(&self.header));
            read.raw = Some(raw.clone());
        }
        Ok(read)
    }

    pub fn process(
        &mut self,
        pileup: &mut PileUpRegion,
        reference: &[u8],
        config: &Config,
    ) -> io::Result<i64> {
        let (coverage, counts) = self.collect_pileup(pileup, reference, config)?;
        self.merge_pileup_counts(counts);
        Ok(coverage)
    }

    pub(crate) fn collect_pileup(
        &self,
        pileup: &mut PileUpRegion,
        reference: &[u8],
        config: &Config,
    ) -> io::Result<(i64, PileupCounts)> {
        let range = Region::new(
            &pileup.region.name,
            pileup.region.start.saturating_sub(10_000).max(1),
            (pileup.region.stop.saturating_add(10_000)).min(reference.len() as i32),
        );
        let before = pileup.base_count;
        let coverage = pileup.coverage();
        let kind = self.read_type;
        let mut counts = PileupCounts::default();
        let mut last_position = 0;
        const PRINT_INTERVAL: i32 = 100_000;
        let mut progress = |position| {
            if config.options.verbose && position > last_position + PRINT_INTERVAL {
                last_position = PRINT_INTERVAL * (position / PRINT_INTERVAL);
                log!("...{last_position}");
            }
        };
        let mut record_insert = |insert, reverse| {
            if insert > 0 && insert < self.huge {
                let stats = if reverse {
                    &mut counts.rf
                } else {
                    &mut counts.fr
                };
                stats.add(insert);
            }
        };
        if let AlignmentSource::Pileup(batch) = &self.source {
            if let Some(id) = self
                .header
                .reference_sequences()
                .get_index_of(range.name.as_bytes())
            {
                for read in batch.query(id, range.start, range.stop) {
                    progress(read.start);
                    if Self::validate_read(read.flags, config) {
                        let reverse = read.flags.is_reverse_complemented();
                        let insert = pileup.add_pileup_read(read, reference, kind, config);
                        record_insert(insert, reverse);
                    }
                }
            }
        } else {
            self.query(&range, |raw| {
                if config.options.verbose {
                    progress(
                        raw.alignment_start()
                            .transpose()?
                            .map_or(0, |p| usize::from(p) as i32),
                    );
                }
                if Self::validate_read(raw.flags(), config) {
                    let read = self.read_alignment(raw, config)?;
                    let insert = pileup.add_read(&read, reference, kind, config);
                    record_insert(insert, read.reverse());
                }
                Ok(())
            })?;
        }
        counts.bases = pileup.base_count - before;
        Ok((pileup.coverage() - coverage, counts))
    }

    pub(crate) fn merge_pileup_counts(&mut self, counts: PileupCounts) {
        self.base_count += counts.bases;
        self.insert_fr.accumulate(counts.fr);
        self.insert_rf.accumulate(counts.rf);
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
        let scanned = self.scan_records(names, config);
        scanned.map_err(in_file(&self.path))
    }

    fn scan_records(&mut self, names: &BTreeSet<String>, config: &Config) -> io::Result<()> {
        let selected: Vec<_> = self
            .get_seqs()
            .iter()
            .map(|(name, _)| names.contains(name))
            .collect();
        let (mut reader, _) = self.source()?;
        bam_input::read_header(&mut reader)?;
        bam_input::visit_records(reader, |raw| {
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
                    let mut wanted = false;
                    for id in references.into_iter().flatten() {
                        wanted |= selected
                            .get(id)
                            .ok_or_else(|| invalid(format!("invalid BAM reference ID {id}")))?;
                    }
                    if wanted {
                        self.stray_mates.add_read(self.read_alignment(raw, config)?);
                    }
                }
            }
            Ok(ControlFlow::Continue(()))
        })?;
        let total = self.mapped + self.unmapped + self.filtered;
        log!(
            "{}: {total} reads, {} filtered, {} mapped, {} proper",
            self.path.display(),
            self.filtered,
            self.mapped,
            self.proper
        );
        if config.strays() {
            log!(", {} stray", self.stray_mates.n_strays());
        }
        for (label, percent, stats) in [
            ("FR", self.pct_fr(), &self.insert_fr),
            ("RF", self.pct_rf(), &self.insert_rf),
            ("Unpaired", self.pct_unpaired(), &self.insert_unpaired),
        ] {
            if percent >= 10 {
                log!(
                    ", {label} {percent}% {}+/-{}",
                    java_fixed(stats.mean(), 0),
                    java_fixed(stats.sigma(), 0)
                );
            }
        }
        log!(", max {}", self.max_insert_size());
        if self.bam_type == BamType::Auto {
            self.bam_type = self.auto_bam();
            log!(" {}", self.bam_type.name());
        }
        logln!();
        Ok(())
    }

    pub fn reads_in_region(&self, region: &Region, config: &Config) -> io::Result<Vec<Alignment>> {
        let mut reads = Vec::new();
        self.query(region, |raw| {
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
            region.start.saturating_sub(flank).max(1),
            region.stop.saturating_add(flank),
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
            logln!("readsInRegion flanks: {flanks} {} reads", reads.len());
        }
        if config.strays() && self.bam_type != BamType::Unpaired {
            let strays = self.stray_mates.missing_mates(&reads);
            if config.options.debug {
                let map = MateMap::new(reads.iter().cloned());
                map.print_debug();
                logln!("findStrays: {}", strays.len());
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
            logln!("# Filtered jumps {}/{}", mates.len(), map.n_strays());
        }
        Ok(mates)
    }
}
