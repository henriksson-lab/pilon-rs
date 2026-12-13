// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 GenomeFile.scala (2026-12-13).

use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
    sync::Arc,
};

use noodles::fasta;

use crate::{
    assembler::{Assembler, MIN_DEPTH},
    bam_file::{BamFile, BamType},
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
        let mut reader = fasta::io::reader::Builder.build_from_path(path)?;
        let mut contigs: Vec<(String, Arc<[u8]>)> = Vec::new();
        for record in reader.records() {
            let record = record?;
            let name = std::str::from_utf8(record.name())
                .map_err(io::Error::other)?
                .to_string();
            contigs.push((name, Arc::from(record.sequence().as_ref())));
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
        writer: &mut impl Write,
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

    pub fn process_regions(&mut self, bams: &mut [BamFile], config: &Config) -> io::Result<()> {
        println!("Input genome size: {}", self.genome_size);
        let names: BTreeSet<_> = self.regions.iter().map(|(name, _)| name.clone()).collect();
        for bam in &*bams {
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
        for (_, regions) in &mut self.regions {
            for region in regions {
                println!("Processing {}", region.region);
                region.initialize_pileups(config);
                for (i, bam) in bams.iter_mut().enumerate() {
                    region.process_bam(i, bam, config)?;
                }
                region.post_process(bams, config);
                if let Some(&size) = circles.get(region.name()) {
                    if config.options.verbose {
                        println!("{} might be a circle!", region.region);
                    }
                    region.close_circle(size, bams, &novel, config)?;
                }
                if fix_region {
                    region.identify_and_fix_issues(bams, &novel, config)?;
                }
                if !config.options.vcf {
                    region.finalize_pileups();
                }
                println!("{} log:", region.region);
                println!("Finished processing {}", region.region);
            }
        }

        let changes_path = config.output_file(".changes");
        let fasta_path = config.output_file(".fasta");
        let vcf_path = config.output_file(".vcf");
        let mut changes = config
            .options
            .changes
            .then(|| File::create(&changes_path).map(BufWriter::new))
            .transpose()?;
        let mut fasta = ["snps", "indels", "gaps", "local", "novel"]
            .iter()
            .any(|mode| config.fixes(mode))
            .then(|| File::create(&fasta_path).map(BufWriter::new))
            .transpose()?;
        let mut vcf = config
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
                    println!("Writing {} VCF to {}", region.region, vcf_path.display());
                    region.write_vcf(vcf, config)?;
                    region.finalize_pileups();
                }
                if let Some(changes) = changes.as_mut() {
                    println!(
                        "Writing {} changes to {}",
                        region.region,
                        changes_path.display()
                    );
                    region.write_changes(changes, &new_name, offset)?;
                    offset += region.bases.len() as i32 - region.size() as i32;
                }
            }
            if let Some(fasta) = fasta.as_mut() {
                println!("Writing updated {new_name} to {}", fasta_path.display());
                let sequence: Vec<_> = regions
                    .iter()
                    .flat_map(|region| region.bases.iter().copied())
                    .collect();
                Self::write_fasta_element(fasta, &new_name, &sequence)?;
            }
        }
        if let Some(mut fasta) = fasta {
            for (i, contig) in novel.iter().enumerate() {
                let header = format!("pilon_novel_{:03}", i + 1);
                println!("Appending {header} length {}", contig.len());
                Self::write_fasta_element(&mut fasta, &header, contig)?;
            }
            fasta.flush()?;
        }
        if let Some(vcf) = vcf {
            vcf.close()?;
        }
        if let Some(mut changes) = changes {
            changes.flush()?;
        }
        self.coverage_summary(bams);
        if config.options.tracks {
            Tracks::new(self, config).standard_tracks()?;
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
