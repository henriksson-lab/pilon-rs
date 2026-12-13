// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Pilon.scala (2026-12-13).

use std::{io, path::PathBuf, process::ExitCode};

use clap::{CommandFactory, FromArgMatches, Parser};

use crate::{
    bam_file::{BamFile, BamType, ReadType},
    genome_file::GenomeFile,
    version::VERSION,
};

pub const FIX_CHOICES: &[&str] = &["snps", "indels", "gaps", "local"];
pub const EXPERIMENTAL_FIX_CHOICES: &[&str] = &["amb", "breaks", "circles", "novel", "scaffolds"];
pub const MIN_MIN_DEPTH: i64 = 5;

#[derive(Clone, Debug, Parser)]
#[command(
    name = "pilon",
    disable_version_flag = true,
    about = "Improve a genome assembly and detect variants using aligned reads"
)]
pub struct Options {
    /// Print the Pilon release version.
    #[arg(long, short = 'V')]
    pub version: bool,
    /// Draft genome assembly in FASTA format.
    #[arg(long)]
    pub genome: Option<PathBuf>,
    /// Indexed BAM of paired-end fragment reads aligned to the draft.
    #[arg(long)]
    pub frags: Vec<PathBuf>,
    /// Indexed BAM of aligned mate-pair reads.
    #[arg(long)]
    pub jumps: Vec<PathBuf>,
    /// Indexed BAM of aligned unpaired reads.
    #[arg(long)]
    pub unpaired: Vec<PathBuf>,
    /// Indexed BAM to classify by library type during the scan.
    #[arg(long)]
    pub bam: Vec<PathBuf>,
    /// Indexed BAM of aligned PacBio reads.
    #[arg(long)]
    pub pacbio: Vec<PathBuf>,
    /// Indexed BAM of aligned Oxford Nanopore reads.
    #[arg(long)]
    pub nanopore: Vec<PathBuf>,
    /// Prefix for output files.
    #[arg(long, default_value = "pilon")]
    pub output: String,
    /// Directory for assembly, reports, and tracks.
    #[arg(long)]
    pub outdir: Option<PathBuf>,
    /// Write a report of the changes applied to the assembly.
    #[arg(long)]
    pub changes: bool,
    /// Contigs or contig:start-stop ranges, supplied inline or in a file.
    #[arg(long)]
    pub targets: Option<String>,
    /// Maximum size of each processing region.
    #[arg(long, default_value_t = 10_000_000)]
    pub chunksize: usize,
    /// Quality assigned to reads with missing base qualities.
    #[arg(long, default_value_t = 10)]
    pub defaultqual: i8,
    /// Number of bases to ignore at each end of an aligned read.
    #[arg(long, default_value_t = 10)]
    pub flank: usize,
    #[arg(long, default_value_t = 100_000, hide = true)]
    pub gapmargin: i32,
    /// K-mer length used for local assembly.
    #[arg(long = "K", default_value_t = 47)]
    pub k: usize,
    /// Minimum support to call a change, as an absolute depth or a fraction of mean coverage.
    #[arg(long, default_value_t = 0.1)]
    pub mindepth: f64,
    /// Minimum length of a gap left open by local reassembly.
    #[arg(long, default_value_t = 10)]
    pub mingap: usize,
    /// Minimum mapping quality for pileup evidence.
    #[arg(long, default_value_t = 0)]
    pub minmq: i64,
    /// Minimum base quality for pileup evidence.
    #[arg(long, default_value_t = 0)]
    pub minqual: i64,
    /// Select correction modes from snps, indels, gaps, local, all, none, or bases.
    #[arg(long, allow_hyphen_values = true)]
    pub fix: Vec<String>,
    /// Report heterozygous calls as diploid genotypes.
    #[arg(long)]
    pub diploid: bool,
    /// Use IUPAC codes for supported ambiguous bases.
    #[arg(long)]
    pub iupac: bool,
    /// Include reads marked as duplicates.
    #[arg(long)]
    pub duplicates: bool,
    /// Include reads marked as failing vendor quality control.
    #[arg(long)]
    pub nonpf: bool,
    /// Skip scanning for discordant mate pairs.
    #[arg(long)]
    pub nostrays: bool,
    #[arg(long, hide = true)]
    pub oldindel: bool,
    #[arg(long, hide = true)]
    pub multiclosure: bool,
    /// Write reads selected for local reassembly as SAM.
    #[arg(long)]
    pub dumpreads: bool,
    /// Write BED and WIG assembly evidence tracks.
    #[arg(long)]
    pub tracks: bool,
    /// Write a VCF file with calls and per-position evidence.
    #[arg(long)]
    pub vcf: bool,
    /// Store quality-weighted evidence in VCF instead of percentages.
    #[arg(long)]
    pub vcfqe: bool,
    /// Enable VCF output and allow local reassembly to open gaps.
    #[arg(long)]
    pub variant: bool,
    /// Print detailed processing messages.
    #[arg(long)]
    pub verbose: bool,
    /// Print diagnostic information in addition to verbose messages.
    #[arg(long)]
    pub debug: bool,
    /// Deprecated thread setting accepted for compatibility.
    #[arg(long)]
    pub threads: Option<String>,
}

#[derive(Clone, Debug)]
pub struct Config {
    pub options: Options,
    pub fix_list: Vec<String>,
    pub command_args: Vec<String>,
    /// Stop local assembly when a tandem repeat is detected. Pilon 1.24
    /// defaults to this mode and exposes no command-line switch for it.
    pub tr_safe: bool,
}

enum FixDirective {
    List(String),
    Variant,
}

impl Config {
    pub fn new(options: Options, command_args: Vec<String>) -> io::Result<Self> {
        let directives = options
            .fix
            .clone()
            .into_iter()
            .map(FixDirective::List)
            .chain(options.variant.then_some(FixDirective::Variant));
        Self::with_fix_directives(options, command_args, directives)
    }

    fn with_fix_directives(
        mut options: Options,
        command_args: Vec<String>,
        directives: impl IntoIterator<Item = FixDirective>,
    ) -> io::Result<Self> {
        let mut fix_list: Vec<_> = FIX_CHOICES.iter().map(|&s| s.to_owned()).collect();
        for directive in directives {
            match directive {
                FixDirective::List(list) => parse_fix_list(&mut fix_list, &list)?,
                FixDirective::Variant => add_fix(&mut fix_list, "breaks"),
            }
        }
        options.vcf |= options.variant;
        options.verbose |= options.debug;
        if options.chunksize == 0 || options.k == 0 {
            return Err(io::Error::other("--chunksize and --K must be positive"));
        }
        Ok(Self {
            options,
            fix_list,
            command_args,
            tr_safe: true,
        })
    }

    pub fn fixes(&self, what: &str) -> bool {
        self.fix_list.iter().any(|mode| mode == what)
    }
    pub fn long_read(&self) -> bool {
        !self.options.pacbio.is_empty() || !self.options.nanopore.is_empty()
    }

    pub fn strays(&self) -> bool {
        !self.options.nostrays
            && ["gaps", "local", "scaffolds"]
                .iter()
                .any(|mode| self.fixes(mode))
    }

    pub fn output_file(&self, suffix: &str) -> PathBuf {
        let name = format!("{}{suffix}", self.options.output);
        self.options
            .outdir
            .as_ref()
            .map_or_else(|| PathBuf::from(&name), |dir| dir.join(&name))
    }
}

pub fn parse_fix_list(fixes: &mut Vec<String>, list: &str) -> io::Result<()> {
    if !list.starts_with(['+', '-']) {
        fixes.clear();
    }
    for item in list.split(',') {
        match item {
            "all" | "default" => {
                for &mode in FIX_CHOICES {
                    add_fix(fixes, mode);
                }
            }
            "none" => fixes.clear(),
            _ => {
                let key = item.trim_start_matches(['+', '-']);
                let modes = if key == "bases" {
                    &["snps", "indels"][..]
                } else {
                    std::slice::from_ref(&key)
                };
                if !modes
                    .iter()
                    .all(|m| FIX_CHOICES.contains(m) || EXPERIMENTAL_FIX_CHOICES.contains(m))
                {
                    return Err(io::Error::other(format!("unknown fix option {item}")));
                }
                if EXPERIMENTAL_FIX_CHOICES.contains(&key) {
                    println!("Warning: experimental fix option {item}");
                }
                for &mode in modes {
                    if item.starts_with('-') {
                        fixes.retain(|fix| fix != mode);
                    } else {
                        add_fix(fixes, mode);
                    }
                }
            }
        }
    }
    Ok(())
}

fn add_fix(fixes: &mut Vec<String>, mode: &str) {
    if !fixes.iter().any(|fix| fix == mode) {
        fixes.push(mode.to_owned());
    }
}

pub fn main() -> ExitCode {
    let args: Vec<_> = std::env::args_os().collect();
    let matches = Options::command().get_matches_from(&args);
    let options = Options::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    println!("{VERSION}");
    if options.version {
        return ExitCode::SUCCESS;
    }
    let mut directives = Vec::new();
    if let Some(indices) = matches.indices_of("fix") {
        directives.extend(indices.zip(options.fix.iter().cloned().map(FixDirective::List)));
    }
    if options.variant {
        directives.push((matches.index_of("variant").unwrap(), FixDirective::Variant));
    }
    directives.sort_by_key(|(index, _)| *index);
    let mut inputs = Vec::new();
    for (name, kind, subtype) in [
        ("bam", BamType::Auto, ReadType::Short),
        ("frags", BamType::Frags, ReadType::Short),
        ("jumps", BamType::Jumps, ReadType::Short),
        ("unpaired", BamType::Unpaired, ReadType::Short),
        ("pacbio", BamType::Unpaired, ReadType::Pacbio),
        ("nanopore", BamType::Unpaired, ReadType::Nanopore),
    ] {
        if let (Some(indices), Some(paths)) =
            (matches.indices_of(name), matches.get_many::<PathBuf>(name))
        {
            inputs.extend(
                indices
                    .zip(paths)
                    .map(|(i, path)| (i, path.clone(), kind, subtype)),
            );
        }
    }
    inputs.sort_by_key(|input| std::cmp::Reverse(input.0));
    let args = args
        .iter()
        .skip(1)
        .map(|s| s.to_string_lossy().into_owned())
        .collect();
    match Config::with_fix_directives(options, args, directives.into_iter().map(|(_, mode)| mode))
        .and_then(|config| run(&config, inputs.into_iter().map(|(_, p, k, s)| (p, k, s))))
    {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run(
    config: &Config,
    inputs: impl IntoIterator<Item = (PathBuf, BamType, ReadType)>,
) -> io::Result<()> {
    if config.options.threads.is_some() {
        println!("--threads argument no longer supported; ignoring!");
    }
    if let Some(dir) = &config.options.outdir {
        std::fs::create_dir_all(dir)?;
    }
    let mut inputs: Vec<_> = inputs
        .into_iter()
        .map(|(path, kind, subtype)| BamFile::new(path, kind, subtype))
        .collect::<io::Result<_>>()?;
    if inputs.is_empty() {
        Options::command().print_help()?;
        return Ok(());
    }
    let reference = config
        .options
        .genome
        .as_ref()
        .ok_or_else(|| io::Error::other("Must specify --genome"))?;
    println!("Genome: {}", reference.display());
    let mut genome = GenomeFile::new(reference, config)?;
    println!("Fixing {}", config.fix_list.join(", "));
    genome.process_regions(&mut inputs, config)
}
