// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GenomeFile.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::{self, File},
    io::{self, BufRead, BufReader, Read, Write},
    num::NonZeroUsize,
    path::{Path, PathBuf},
    sync::Arc,
    thread,
};

use flate2::bufread::MultiGzDecoder;

use crate::{
    assembler::{Assembler, MIN_DEPTH},
    bam_file::{BamFile, BamType, PileupCounts},
    genome_region::GenomeRegion,
    pilon::Config,
    region::Region,
    scaffold,
    tracks::Tracks,
    utils::{create_file, in_file, round_div},
    vcf::Vcf,
};

pub struct GenomeFile {
    pub contigs: Vec<(String, Arc<[u8]>)>,
    pub regions: Vec<(String, Vec<GenomeRegion>)>,
    pub genome_size: i64,
    /// Upper-case contigs, in the same order as `contigs`.
    upper: Vec<Arc<[u8]>>,
    /// The last contig with each name.
    names: HashMap<String, usize>,
    polished: bool,
}

impl GenomeFile {
    pub fn new(path: &Path, config: &Config) -> io::Result<Self> {
        let contigs = File::open(path)
            .and_then(|file| read_reference(BufReader::new(file)))
            .map_err(in_file(path))?;
        Self::from_contigs(contigs, config)
    }

    /// Read a FASTA stream, such as a buffered reader or a byte slice.
    /// Gzip and BGZF input are recognized by their first bytes.
    pub fn from_fasta(reader: impl BufRead, config: &Config) -> io::Result<Self> {
        Self::from_contigs(read_reference(reader)?, config)
    }

    /// Prepare a reference from named contigs, sharing their sequence buffers with the regions.
    pub fn from_contigs(contigs: Vec<(String, Arc<[u8]>)>, config: &Config) -> io::Result<Self> {
        config.validate()?;
        // Leave room for the flanking windows that are added to coordinates.
        const MAX_CONTIG: usize = i32::MAX as usize - 100_000_000;
        if let Some((name, _)) = contigs.iter().find(|(_, seq)| seq.len() > MAX_CONTIG) {
            return Err(io::Error::other(format!("contig {name} is too long")));
        }
        let genome_size = contigs.iter().map(|(_, seq)| seq.len() as i64).sum();
        let upper = contigs
            .iter()
            .map(|(_, bases)| {
                if bases.iter().any(u8::is_ascii_lowercase) {
                    bases.to_ascii_uppercase().into()
                } else {
                    Arc::clone(bases)
                }
            })
            .collect();
        let names = (contigs.iter().zip(0..))
            .map(|((name, _), index)| (name.clone(), index))
            .collect();
        let mut genome = Self {
            contigs,
            names,
            regions: Vec::new(),
            genome_size,
            upper,
            polished: false,
        };
        genome.regions = if let Some(targets) = &config.options.targets {
            genome.parse_targets(targets)?
        } else {
            let chunksize = config.options.chunksize;
            (genome.contigs.iter().zip(&genome.upper))
                .map(|((name, contig), upper)| {
                    let regions = Self::contig_regions(name, contig, upper, chunksize)?;
                    Ok((name.clone(), regions))
                })
                .collect::<io::Result<_>>()?
        };
        Ok(genome)
    }

    pub fn get_sequence(&self, contig: &str) -> Option<&Arc<[u8]>> {
        self.contig_index(contig)
            .map(|index| &self.contigs[index].1)
    }

    fn contig_index(&self, contig: &str) -> Option<usize> {
        self.names.get(contig).copied()
    }

    pub fn get_subsequence_at(&self, contig: &str, start: usize, stop: usize) -> Option<&[u8]> {
        self.get_sequence(contig)?.get(start.checked_sub(1)?..stop)
    }

    /// Split a contig into processing regions of at most `max_size` bases.
    fn contig_regions(
        name: &str,
        contig: &[u8],
        upper: &Arc<[u8]>,
        max_size: usize,
    ) -> io::Result<Vec<GenomeRegion>> {
        if contig.is_empty() {
            return Ok(Vec::new());
        }
        let chunks = contig.len().div_ceil(max_size);
        let chunk_size = contig.len().div_ceil(chunks);
        (1..=contig.len())
            .step_by(chunk_size)
            .map(|start| {
                let stop = (start + chunk_size - 1).min(contig.len());
                let region = Region::new(name, start as i32, stop as i32);
                GenomeRegion::with_reference(region, contig, Arc::clone(upper))
            })
            .collect()
    }

    pub fn process_bam(
        &mut self,
        index: usize,
        bam: &mut BamFile,
        config: &Config,
    ) -> io::Result<()> {
        for (_, regions) in &mut self.regions {
            for region in regions {
                region.process_bam(index, bam, config)?;
            }
        }
        Ok(())
    }

    pub fn write_fasta_element(
        writer: &mut (impl Write + ?Sized),
        header: &str,
        sequence: &[u8],
    ) -> io::Result<()> {
        writeln!(writer, ">{header}")?;
        for line in sequence.chunks(80) {
            writer.write_all(line)?;
            writeln!(writer)?;
        }
        Ok(())
    }

    fn polish_regions(
        &mut self,
        bams: &mut [BamFile],
        config: &Config,
        workers: NonZeroUsize,
        vcf_path: Option<&Path>,
    ) -> io::Result<Vec<Vec<u8>>> {
        config.validate()?;
        if self.polished {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "this reference has already been polished; load it again",
            ));
        }
        logln!("Input genome size: {}", self.genome_size);
        let names: BTreeSet<_> = self.regions.iter().map(|(name, _)| name.clone()).collect();
        for bam in &*bams {
            bam.validate_source(config)?;
            bam.validate_seqs(&names)?;
            let mut mismatches = 0;
            for (name, length) in bam.get_seqs() {
                let index = self.names.get(&name).filter(|_| names.contains(&name));
                let expected = index.map_or(length, |&index| self.contigs[index].1.len());
                if expected == length {
                    continue;
                }
                mismatches += 1;
                if mismatches <= 5 {
                    logln!(
                        "Warning: {name} has {expected} bases in the genome but {length} in {}",
                        bam.path.display()
                    );
                }
            }
            if mismatches > 5 {
                logln!(
                    "Warning: {mismatches} contigs have another length in {}",
                    bam.path.display()
                );
            }
        }
        let mut vcf = match vcf_path {
            Some(path) => {
                let mut listed = BTreeSet::new();
                let lengths = self
                    .regions
                    .iter()
                    .filter(|(name, _)| listed.insert(name))
                    .filter_map(|(name, _)| Some((name.clone(), self.get_sequence(name)?.len())));
                Some((Vcf::new(path, lengths, config)?, path))
            }
            None => None,
        };
        self.polished = true;
        if config.strays() || config.fixes("circles") {
            logln!("Scanning BAMs");
            for bam in &mut *bams {
                bam.scan(&names, config)?;
            }
        }
        let circles = scaffold::find_hgap_circles(bams, config)?;
        let novel = if config.fixes("novel") {
            self.assemble_novel(bams, config)?
        } else {
            Vec::new()
        };
        let fix_region = config.options.vcf
            || ["snps", "indels", "gaps", "local", "circles"]
                .iter()
                .any(|mode| config.fixes(mode));
        let mut regions = self.regions.iter_mut().flat_map(|(_, regions)| regions);
        while let Some(region) = regions.next() {
            if workers.get() == 1 || cfg!(target_family = "wasm") {
                logln!("Processing {}", region.region);
                region.initialize_pileups(config);
                for (i, bam) in bams.iter_mut().enumerate() {
                    region.process_bam(i, bam, config)?;
                }
                finish_region(region, bams, &circles, &novel, fix_region, config)?;
                write_out(region, vcf.as_mut(), config)?;
                continue;
            }

            // Only pileups run ahead. Gap filling must see the insert statistics
            // accumulated through the current region in reference order.
            let batch: Vec<_> = std::iter::once(region)
                .chain(regions.by_ref().take(workers.get() - 1))
                .collect();
            let counts = thread::scope(|scope| {
                let bams: &[BamFile] = bams;
                let jobs = batch
                    .into_iter()
                    .map(|region| {
                        thread::Builder::new().spawn_scoped(scope, move || {
                            logln!("Processing {}", region.region);
                            region.initialize_pileups(config);
                            let counts = bams
                                .iter()
                                .enumerate()
                                .map(|(i, bam)| region.collect_bam(i, bam, config))
                                .collect::<io::Result<Vec<PileupCounts>>>()?;
                            Ok((region, counts))
                        })
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                // Join every worker first: the scope panics if a panicked one is left.
                let joined: Vec<_> = jobs.into_iter().map(|job| job.join()).collect();
                joined
                    .into_iter()
                    .map(|result| {
                        result.map_err(|_| io::Error::other("Pilon pileup worker panicked"))?
                    })
                    .collect::<io::Result<Vec<_>>>()
            })?;
            for (region, counts) in counts {
                for (bam, counts) in bams.iter_mut().zip(counts) {
                    bam.merge_pileup_counts(counts);
                }
                finish_region(region, bams, &circles, &novel, fix_region, config)?;
                write_out(region, vcf.as_mut(), config)?;
            }
        }
        if let Some((vcf, path)) = vcf {
            vcf.close().map_err(in_file(path))?;
        }

        Ok(novel)
    }

    fn writes_fasta(config: &Config) -> bool {
        ["snps", "indels", "gaps", "local", "circles", "novel"]
            .iter()
            .any(|mode| config.fixes(mode))
    }

    /// Polish the reference and send FASTA and changes to caller-owned writers.
    /// The corresponding options control which writers receive output.
    /// VCF and tracks are available through the file-based API.
    /// Each run requires a fresh reference and fresh alignment inputs.
    pub fn polish_into(
        &mut self,
        bams: &mut [BamFile],
        config: &Config,
        fasta: &mut dyn Write,
        changes: &mut dyn Write,
    ) -> io::Result<()> {
        self.polish_into_with_workers(bams, config, fasta, changes, NonZeroUsize::MIN)
    }

    /// Polish using at most one region of simultaneous pileup work per worker.
    /// Additional workers increase peak memory. Corrections and output remain ordered.
    pub fn polish_into_with_workers(
        &mut self,
        bams: &mut [BamFile],
        config: &Config,
        fasta: &mut dyn Write,
        changes: &mut dyn Write,
        workers: NonZeroUsize,
    ) -> io::Result<()> {
        if config.options.vcf || config.options.tracks || config.options.dumpreads {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "VCF, tracks, and SAM debug dumps require the file-based output API",
            ));
        }
        if bams.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "no alignment inputs supplied",
            ));
        }
        let novel = self.polish_regions(bams, config, workers, None)?;
        self.write_results(
            &novel,
            Self::writes_fasta(config).then_some(fasta),
            config.options.changes.then_some(changes),
            None,
        )?;
        self.coverage_summary(bams);
        Ok(())
    }

    pub fn process_regions(&mut self, bams: &mut [BamFile], config: &Config) -> io::Result<()> {
        let vcf_path = config.output_file(".vcf");
        let vcf = config.options.vcf.then_some(&*vcf_path);
        let novel = self.polish_regions(bams, config, NonZeroUsize::MIN, vcf)?;
        let changes_path = config.output_file(".changes");
        let fasta_path = config.output_file(".fasta");
        let mut changes = config
            .options
            .changes
            .then(|| create_file(&changes_path))
            .transpose()?;
        let mut fasta = Self::writes_fasta(config)
            .then(|| create_file(&fasta_path))
            .transpose()?;

        self.write_results(
            &novel,
            fasta.as_mut().map(|writer| writer as &mut dyn Write),
            changes.as_mut().map(|writer| writer as &mut dyn Write),
            Some((&fasta_path, &changes_path)),
        )?;
        self.coverage_summary(bams);
        if config.options.tracks {
            Tracks::new(self, config).standard_tracks()?;
        }
        Ok(())
    }

    fn write_results(
        &self,
        novel: &[Vec<u8>],
        mut fasta: Option<&mut dyn Write>,
        mut changes: Option<&mut dyn Write>,
        paths: Option<(&Path, &Path)>,
    ) -> io::Result<()> {
        let named = |path: Option<PathBuf>| {
            move |error| match &path {
                Some(path) => in_file(path)(error),
                None => error,
            }
        };
        let fasta_error = named(paths.map(|paths| paths.0.to_owned()));
        let changes_error = named(paths.map(|paths| paths.1.to_owned()));
        for (name, regions) in &self.regions {
            let separator = if !name.contains('|') {
                "_"
            } else if name.ends_with('|') {
                ""
            } else {
                "|"
            };
            let new_name = format!("{name}{separator}pilon");
            let mut offset = 0;
            for region in regions {
                if let Some(changes) = changes.as_deref_mut() {
                    if let Some((_, path)) = paths {
                        logln!("Writing {} changes to {}", region.region, path.display());
                    }
                    region
                        .write_changes(changes, &new_name, offset)
                        .map_err(&changes_error)?;
                    offset += region.bases.len() as i32 - region.size() as i32;
                }
            }
            if let Some(fasta) = fasta.as_deref_mut() {
                if let Some((path, _)) = paths {
                    logln!("Writing updated {new_name} to {}", path.display());
                }
                writeln!(fasta, ">{new_name}").map_err(&fasta_error)?;
                let mut column = 0;
                for region in regions {
                    let mut bases = region.bases.as_slice();
                    while !bases.is_empty() {
                        let amount = (80 - column).min(bases.len());
                        fasta.write_all(&bases[..amount]).map_err(&fasta_error)?;
                        bases = &bases[amount..];
                        column += amount;
                        if column == 80 {
                            writeln!(fasta).map_err(&fasta_error)?;
                            column = 0;
                        }
                    }
                }
                if column != 0 {
                    writeln!(fasta).map_err(&fasta_error)?;
                }
            }
        }
        if let Some(fasta) = fasta {
            for (i, contig) in novel.iter().enumerate() {
                let header = format!("pilon_novel_{:03}", i + 1);
                logln!("Appending {header} length {}", contig.len());
                Self::write_fasta_element(fasta, &header, contig).map_err(&fasta_error)?;
            }
            fasta.flush().map_err(&fasta_error)?;
        }
        if let Some(changes) = changes {
            changes.flush().map_err(&changes_error)?;
        }
        Ok(())
    }

    pub fn coverage_summary(&self, bams: &[BamFile]) {
        let mut counts = BTreeMap::new();
        for bam in bams {
            *counts.entry(bam.bam_type).or_insert(0) += bam.base_count;
        }
        for (&kind, &bases) in &counts {
            logln!(
                "Mean {} coverage: {}",
                kind.name(),
                round_div(bases, self.genome_size)
            );
        }
        logln!(
            "Mean total coverage: {}",
            round_div(counts.values().sum(), self.genome_size)
        );
    }

    pub fn assemble_novel(&self, bams: &[BamFile], config: &Config) -> io::Result<Vec<Vec<u8>>> {
        log!("Assembling novel sequence: graphing genome");
        let mut reference = Assembler::new(1, config);
        for ((name, _), sequence) in self.contigs.iter().zip(&self.upper) {
            reference.add_graph_seq(sequence);
            if config.options.verbose {
                log!("...{name}");
            }
        }
        if config.options.verbose {
            logln!();
        }
        let mut assembler = Assembler::new(MIN_DEPTH, config);
        for bam in bams.iter().filter(|bam| bam.bam_type != BamType::Jumps) {
            let reads = bam.get_unaligned(config)?;
            log!("...{} unmapped reads", reads.len());
            assembler.add_reads(&reads);
        }
        log!("...assembling contigs");
        let contigs = assembler.novel(&mut reference);
        logln!();
        logln!(
            "Assembled {} novel contigs containing {} bases",
            contigs.len(),
            contigs.iter().map(Vec::len).sum::<usize>()
        );
        Ok(contigs)
    }

    pub fn parse_target_string(
        &self,
        targets: &str,
    ) -> io::Result<Vec<(String, Vec<GenomeRegion>)>> {
        targets
            .trim_end_matches(',')
            .split(',')
            .map(|target| {
                let coordinates = target.rsplit_once(':').and_then(|(name, locus)| {
                    let (start, end) = locus.trim_end().split_once('-')?;
                    Some((name.trim_start(), coordinate(start)?, coordinate(end)?))
                });
                let name = coordinates.map_or(target, |(name, _, _)| name);
                let index = self
                    .contig_index(name)
                    .ok_or_else(|| io::Error::other(format!("unknown target {name}")))?;
                let contig = &self.contigs[index].1;
                let (_, start, stop) = coordinates.unwrap_or((name, 1, contig.len() as i32));
                if start < 1 || start > stop || stop as usize > contig.len() {
                    return Err(io::Error::other(format!("invalid target range: {target}")));
                }
                let region = Region::new(name, start, stop);
                logln!("Target: {region}");
                let upper = Arc::clone(&self.upper[index]);
                let region = GenomeRegion::with_reference(region, contig, upper)?;
                Ok((name.into(), vec![region]))
            })
            .collect()
    }

    pub fn parse_target_file(&self, name: &str) -> io::Result<Vec<(String, Vec<GenomeRegion>)>> {
        let mut regions = Vec::new();
        let text = fs::read_to_string(name).map_err(in_file(name))?;
        for line in text.lines().filter(|line| !line.trim().is_empty()) {
            regions.extend(self.parse_target_string(line).map_err(in_file(name))?);
        }
        Ok(regions)
    }

    pub fn parse_targets(&self, value: &str) -> io::Result<Vec<(String, Vec<GenomeRegion>)>> {
        let path = Path::new(value);
        // Also accept pipes, such as those of process substitution.
        if path.exists() && !path.is_dir() {
            let regions = self.parse_target_file(value)?;
            if !regions.is_empty() {
                return Ok(regions);
            }
        }
        self.parse_target_string(value)
    }
}

fn read_reference(mut reader: impl BufRead) -> io::Result<Vec<(String, Arc<[u8]>)>> {
    // The first buffer may hold a single byte.
    let mut start = Vec::new();
    reader.by_ref().take(2).read_to_end(&mut start)?;
    let gzip = start == [0x1f, 0x8b];
    let reader = io::Cursor::new(start).chain(reader);
    if gzip {
        read_fasta(BufReader::new(MultiGzDecoder::new(reader)))
    } else {
        read_fasta(reader)
    }
}

/// Read FASTA the way htsjdk does: names end at the first whitespace, and
/// trailing whitespace on sequence lines is not part of the sequence.
fn read_fasta(mut reader: impl BufRead) -> io::Result<Vec<(String, Arc<[u8]>)>> {
    let mut contigs = Vec::new();
    let mut current: Option<(String, Vec<u8>)> = None;
    let mut line = Vec::new();
    while reader.read_until(b'\n', &mut line)? > 0 {
        // A lone carriage return also ends a line.
        for text in line.split(|&byte| byte == b'\r') {
            let text = text.trim_ascii_end();
            if let Some(header) = text.strip_prefix(b">") {
                let name = header
                    .trim_ascii_start()
                    .split(u8::is_ascii_whitespace)
                    .next()
                    .and_then(|name| std::str::from_utf8(name).ok())
                    .filter(|name| !name.is_empty())
                    .ok_or_else(|| bad_fasta("a sequence has no valid name"))?;
                if let Some((name, bases)) = current.replace((name.to_owned(), Vec::new())) {
                    contigs.push((name, bases.into()));
                }
            } else if let Some((_, bases)) = &mut current {
                bases.extend_from_slice(text);
            } else if !text.is_empty() {
                return Err(bad_fasta("expected a line that starts with >"));
            }
        }
        line.clear();
    }
    let (name, bases) = current.ok_or_else(|| bad_fasta("no sequences found"))?;
    contigs.push((name, bases.into()));
    Ok(contigs)
}

/// Parse a coordinate made of digits only.
fn coordinate(text: &str) -> Option<i32> {
    let digits = text.bytes().all(|byte| byte.is_ascii_digit());
    digits.then(|| text.parse().ok()).flatten()
}

fn bad_fasta(message: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid FASTA: {message}"),
    )
}

fn finish_region(
    region: &mut GenomeRegion,
    bams: &[BamFile],
    circles: &BTreeMap<String, i32>,
    novel: &[Vec<u8>],
    fix_region: bool,
    config: &Config,
) -> io::Result<()> {
    region.post_process(bams, config)?;
    if let Some(&size) = circles.get(region.name()) {
        if config.options.verbose {
            logln!("{} might be a circle!", region.region);
        }
        region.close_circle(size, bams, novel, config)?;
    }
    if fix_region {
        region.identify_and_fix_issues(bams, novel, config)?;
    }
    if !config.options.vcf {
        region.finalize_pileups();
    }
    logln!("{} log:", region.region);
    logln!("Finished processing {}", region.region);
    Ok(())
}

/// Write the VCF records of a finished region, and free what is not needed later.
fn write_out(
    region: &mut GenomeRegion,
    vcf: Option<&mut (Vcf, &Path)>,
    config: &Config,
) -> io::Result<()> {
    if let Some((vcf, path)) = vcf {
        logln!("Writing {} VCF to {}", region.region, path.display());
        region.write_vcf(vcf, config).map_err(in_file(*path))?;
        region.finalize_pileups();
    }
    if !config.options.tracks {
        region.release_evidence();
    }
    Ok(())
}
