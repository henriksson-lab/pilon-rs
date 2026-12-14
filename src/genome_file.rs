// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GenomeFile.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    num::NonZeroUsize,
    path::Path,
    sync::Arc,
    thread,
};

use noodles::fasta;

use crate::{
    assembler::{Assembler, MIN_DEPTH},
    bam_file::{BamFile, BamType, PileupCounts},
    genome_region::GenomeRegion,
    pilon::Config,
    region::Region,
    scaffold,
    tracks::Tracks,
    utils::round_div,
    vcf::Vcf,
};

pub struct GenomeFile {
    pub contigs: Vec<(String, Arc<[u8]>)>,
    pub regions: Vec<(String, Vec<GenomeRegion>)>,
    pub genome_size: i64,
}

impl GenomeFile {
    pub fn new(path: &Path, config: &Config) -> io::Result<Self> {
        let reader = fasta::io::reader::Builder.build_from_path(path)?;
        Self::read_contigs(reader, config)
    }

    /// Read a FASTA stream, such as a buffered reader or a byte slice.
    pub fn from_fasta(reader: impl BufRead, config: &Config) -> io::Result<Self> {
        Self::read_contigs(fasta::io::Reader::new(reader), config)
    }

    fn read_contigs<R: BufRead>(
        mut reader: fasta::io::Reader<R>,
        config: &Config,
    ) -> io::Result<Self> {
        let mut contigs: Vec<(String, Arc<[u8]>)> = Vec::new();
        for record in reader.records() {
            let record = record?;
            let name = std::str::from_utf8(record.name())
                .map_err(io::Error::other)?
                .to_string();
            contigs.push((name, Arc::from(record.sequence().as_ref())));
        }
        Self::from_contigs(contigs, config)
    }

    /// Prepare a reference from named contigs, sharing their sequence buffers with the regions.
    pub fn from_contigs(contigs: Vec<(String, Arc<[u8]>)>, config: &Config) -> io::Result<Self> {
        if config.options.chunksize == 0 {
            return Err(io::Error::other("chunksize must be positive"));
        }
        let genome_size = contigs.iter().map(|(_, seq)| seq.len() as i64).sum();
        let mut genome = Self {
            contigs,
            regions: Vec::new(),
            genome_size,
        };
        genome.regions = if let Some(targets) = &config.options.targets {
            genome.parse_targets(targets)?
        } else {
            genome
                .contigs
                .iter()
                .filter(|(_, s)| !s.is_empty())
                .map(|(name, contig)| {
                    (
                        name.clone(),
                        Self::contig_regions(name, contig, config.options.chunksize),
                    )
                })
                .collect()
        };
        Ok(genome)
    }

    pub fn get_sequence(&self, contig: &str) -> Option<&Arc<[u8]>> {
        self.contigs
            .iter()
            .rev()
            .find(|(name, _)| name == contig)
            .map(|(_, seq)| seq)
    }

    pub fn get_subsequence_at(&self, contig: &str, start: usize, stop: usize) -> Option<&[u8]> {
        self.get_sequence(contig)?.get(start.checked_sub(1)?..stop)
    }

    pub fn contig_regions(name: &str, contig: &Arc<[u8]>, max_size: usize) -> Vec<GenomeRegion> {
        if contig.is_empty() {
            return Vec::new();
        }
        let chunks = contig.len().div_ceil(max_size);
        let chunk_size = contig.len().div_ceil(chunks);
        (1..=contig.len())
            .step_by(chunk_size)
            .map(|start| {
                let stop = (start + chunk_size - 1).min(contig.len());
                GenomeRegion::new(
                    Region::new(name, start as i32, stop as i32),
                    Arc::clone(contig),
                )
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
    ) -> io::Result<Vec<Vec<u8>>> {
        println!("Input genome size: {}", self.genome_size);
        let names: BTreeSet<_> = self.regions.iter().map(|(name, _)| name.clone()).collect();
        for bam in &*bams {
            bam.validate_source(config)?;
            bam.validate_seqs(&names)?;
        }
        if config.strays() || config.fixes("circles") {
            println!("Scanning BAMs");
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
            || ["snps", "indels", "gaps", "local"]
                .iter()
                .any(|mode| config.fixes(mode));
        let regions = self.regions.iter_mut().flat_map(|(_, regions)| regions);
        let mut regions = regions.peekable();
        while regions.peek().is_some() {
            if workers.get() == 1 || cfg!(target_family = "wasm") {
                let region = regions.next().unwrap();
                println!("Processing {}", region.region);
                region.initialize_pileups(config);
                for (i, bam) in bams.iter_mut().enumerate() {
                    region.process_bam(i, bam, config)?;
                }
                finish_region(region, bams, &circles, &novel, fix_region, config)?;
                continue;
            }

            // Only pileups run ahead. Gap filling must see the insert statistics
            // accumulated through the current region in reference order.
            let batch: Vec<_> = regions.by_ref().take(workers.get()).collect();
            let counts = thread::scope(|scope| {
                let bams: &[BamFile] = bams;
                let jobs = batch
                    .into_iter()
                    .map(|region| {
                        thread::Builder::new().spawn_scoped(scope, move || {
                            println!("Processing {}", region.region);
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
                jobs.into_iter()
                    .map(|job| {
                        job.join()
                            .map_err(|_| io::Error::other("Pilon pileup worker panicked"))?
                    })
                    .collect::<io::Result<Vec<_>>>()
            })?;
            for (region, counts) in counts {
                for (bam, counts) in bams.iter_mut().zip(counts) {
                    bam.merge_pileup_counts(counts);
                }
                finish_region(region, bams, &circles, &novel, fix_region, config)?;
            }
        }

        Ok(novel)
    }

    fn writes_fasta(config: &Config) -> bool {
        ["snps", "indels", "gaps", "local", "novel"]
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
        let novel = self.polish_regions(bams, config, workers)?;
        self.write_results(
            &novel,
            config,
            Self::writes_fasta(config).then_some(fasta),
            config.options.changes.then_some(changes),
            None,
            None,
        )?;
        self.coverage_summary(bams);
        Ok(())
    }

    pub fn process_regions(&mut self, bams: &mut [BamFile], config: &Config) -> io::Result<()> {
        let novel = self.polish_regions(bams, config, NonZeroUsize::MIN)?;
        let changes_path = config.output_file(".changes");
        let fasta_path = config.output_file(".fasta");
        let vcf_path = config.output_file(".vcf");
        let mut changes = config
            .options
            .changes
            .then(|| File::create(&changes_path).map(BufWriter::new))
            .transpose()?;
        let mut fasta = Self::writes_fasta(config)
            .then(|| File::create(&fasta_path).map(BufWriter::new))
            .transpose()?;
        let vcf = config
            .options
            .vcf
            .then(|| {
                Vcf::new(
                    &vcf_path,
                    self.regions
                        .iter()
                        .map(|(n, r)| (n.clone(), r.iter().map(GenomeRegion::size).sum())),
                    config,
                )
            })
            .transpose()?;

        self.write_results(
            &novel,
            config,
            fasta.as_mut().map(|writer| writer as &mut dyn Write),
            changes.as_mut().map(|writer| writer as &mut dyn Write),
            vcf,
            Some((&fasta_path, &changes_path, &vcf_path)),
        )?;
        self.coverage_summary(bams);
        if config.options.tracks {
            Tracks::new(self, config).standard_tracks()?;
        }
        Ok(())
    }

    fn write_results(
        &mut self,
        novel: &[Vec<u8>],
        config: &Config,
        mut fasta: Option<&mut dyn Write>,
        mut changes: Option<&mut dyn Write>,
        mut vcf: Option<Vcf>,
        paths: Option<(&Path, &Path, &Path)>,
    ) -> io::Result<()> {
        for (name, regions) in &mut self.regions {
            let separator = if !name.contains('|') {
                "_"
            } else if name.ends_with('|') {
                ""
            } else {
                "|"
            };
            let new_name = format!("{name}{separator}pilon");
            let mut offset = 0;
            for region in &mut *regions {
                if let Some(vcf) = vcf.as_mut() {
                    if let Some((_, _, path)) = paths {
                        println!("Writing {} VCF to {}", region.region, path.display());
                    }
                    region.write_vcf(vcf, config)?;
                    region.finalize_pileups();
                }
                if let Some(changes) = changes.as_deref_mut() {
                    if let Some((_, path, _)) = paths {
                        println!("Writing {} changes to {}", region.region, path.display());
                    }
                    region.write_changes(changes, &new_name, offset)?;
                    offset += region.bases.len() as i32 - region.size() as i32;
                }
            }
            if let Some(fasta) = fasta.as_deref_mut() {
                if let Some((path, _, _)) = paths {
                    println!("Writing updated {new_name} to {}", path.display());
                }
                writeln!(fasta, ">{new_name}")?;
                let mut column = 0;
                for region in regions {
                    let mut bases = region.bases.as_slice();
                    while !bases.is_empty() {
                        let amount = (80 - column).min(bases.len());
                        fasta.write_all(&bases[..amount])?;
                        bases = &bases[amount..];
                        column += amount;
                        if column == 80 {
                            writeln!(fasta)?;
                            column = 0;
                        }
                    }
                }
                if column != 0 {
                    writeln!(fasta)?;
                }
            }
        }
        if let Some(fasta) = fasta {
            for (i, contig) in novel.iter().enumerate() {
                let header = format!("pilon_novel_{:03}", i + 1);
                println!("Appending {header} length {}", contig.len());
                Self::write_fasta_element(fasta, &header, contig)?;
            }
            fasta.flush()?;
        }
        if let Some(vcf) = vcf {
            vcf.close()?;
        }
        if let Some(changes) = changes {
            changes.flush()?;
        }
        Ok(())
    }

    pub fn coverage_summary(&self, bams: &[BamFile]) {
        let mut counts = BTreeMap::new();
        for bam in bams {
            *counts.entry(bam.bam_type).or_insert(0) += bam.base_count;
        }
        for (&kind, &bases) in &counts {
            println!(
                "Mean {} coverage: {}",
                kind.name(),
                round_div(bases, self.genome_size)
            );
        }
        println!(
            "Mean total coverage: {}",
            round_div(counts.values().sum(), self.genome_size)
        );
    }

    pub fn assemble_novel(&self, bams: &[BamFile], config: &Config) -> io::Result<Vec<Vec<u8>>> {
        print!("Assembling novel sequence: graphing genome");
        let mut reference = Assembler::new(1, config);
        for (name, sequence) in &self.contigs {
            reference.add_graph_seq(&sequence.to_ascii_uppercase());
            if config.options.verbose {
                print!("...{name}");
            }
        }
        if config.options.verbose {
            println!();
        }
        let mut assembler = Assembler::new(MIN_DEPTH, config);
        for bam in bams.iter().filter(|bam| bam.bam_type != BamType::Jumps) {
            let reads = bam.get_unaligned(config)?;
            print!("...{} unmapped reads", reads.len());
            assembler.add_reads(&reads);
        }
        print!("...assembling contigs");
        let contigs = assembler.novel(&mut reference);
        println!();
        println!(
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
            .split(',')
            .map(|target| {
                let coordinates = target.rsplit_once(':').and_then(|(name, locus)| {
                    let (start, end) = locus.trim_end().split_once('-')?;
                    Some((
                        name.trim_start(),
                        start.parse::<i32>().ok()?,
                        end.parse::<i32>().ok()?,
                    ))
                });
                let name = coordinates.map_or(target, |(name, _, _)| name);
                let contig = self
                    .get_sequence(name)
                    .ok_or_else(|| io::Error::other(format!("unknown target {name}")))?;
                let (_, start, stop) = coordinates.unwrap_or((name, 1, contig.len() as i32));
                if start < 1 || start > stop || stop as usize > contig.len() {
                    return Err(io::Error::other(format!("invalid target range: {target}")));
                }
                let region = Region::new(name, start, stop);
                println!("Target: {region}");
                Ok((
                    name.into(),
                    vec![GenomeRegion::new(region, Arc::clone(contig))],
                ))
            })
            .collect()
    }

    pub fn parse_target_file(&self, name: &str) -> io::Result<Vec<(String, Vec<GenomeRegion>)>> {
        let mut regions = Vec::new();
        for line in fs::read_to_string(name)?.lines() {
            regions.extend(self.parse_target_string(line)?);
        }
        Ok(regions)
    }

    pub fn parse_targets(&self, value: &str) -> io::Result<Vec<(String, Vec<GenomeRegion>)>> {
        match self.parse_target_file(value) {
            Ok(regions) if !regions.is_empty() => Ok(regions),
            _ => self.parse_target_string(value),
        }
    }
}

fn finish_region(
    region: &mut GenomeRegion,
    bams: &[BamFile],
    circles: &BTreeMap<String, i32>,
    novel: &[Vec<u8>],
    fix_region: bool,
    config: &Config,
) -> io::Result<()> {
    region.post_process(bams, config);
    if let Some(&size) = circles.get(region.name()) {
        if config.options.verbose {
            println!("{} might be a circle!", region.region);
        }
        region.close_circle(size, bams, novel, config)?;
    }
    if fix_region {
        region.identify_and_fix_issues(bams, novel, config)?;
    }
    if !config.options.vcf {
        region.finalize_pileups();
    }
    println!("{} log:", region.region);
    println!("Finished processing {}", region.region);
    Ok(())
}
