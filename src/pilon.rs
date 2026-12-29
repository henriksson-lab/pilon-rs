// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Pilon.scala (2026-12-13).

use std::{io, path::PathBuf};
#[cfg(feature = "cli")]
use std::{io::Write as _, process::ExitCode};

#[cfg(feature = "cli")]
use crate::version::VERSION;
#[cfg(feature = "cli")]
use clap::{CommandFactory, FromArgMatches, Parser};

use crate::{
    bam_file::{BamFile, BamType, ReadType},
    genome_file::GenomeFile,
    utils::in_file,
};

pub const FIX_CHOICES: &[&str] = &["snps", "indels", "gaps", "local"];
pub const EXPERIMENTAL_FIX_CHOICES: &[&str] = &["amb", "breaks", "circles", "novel", "scaffolds"];
pub const MIN_MIN_DEPTH: i64 = 5;
/// Keeps coordinates derived from K within range; no read has k-mers this long.
const MAX_K: usize = 1_000_000;
const MAX_MIN_GAP: usize = 100_000_000;

#[derive(Clone, Debug)]
#[cfg_attr(feature = "cli", derive(Parser))]
#[cfg_attr(
    feature = "cli",
    command(
        name = "pilon",
        disable_version_flag = true,
        args_override_self = true,
        about = "Improve a genome assembly and detect variants using aligned reads"
    )
)]
pub struct Options {
    /// Print the Pilon release version.
    #[cfg_attr(feature = "cli", arg(long, short = 'V'))]
    pub version: bool,
    /// Draft genome assembly in FASTA format.
    #[cfg_attr(feature = "cli", arg(long))]
    pub genome: Option<PathBuf>,
    /// Indexed BAM of paired-end fragment reads aligned to the draft.
    #[cfg_attr(feature = "cli", arg(long))]
    pub frags: Vec<PathBuf>,
    /// Indexed BAM of aligned mate-pair reads.
    #[cfg_attr(feature = "cli", arg(long))]
    pub jumps: Vec<PathBuf>,
    /// Indexed BAM of aligned unpaired reads.
    #[cfg_attr(feature = "cli", arg(long))]
    pub unpaired: Vec<PathBuf>,
    /// Indexed BAM to classify by library type during the scan.
    #[cfg_attr(feature = "cli", arg(long))]
    pub bam: Vec<PathBuf>,
    /// Indexed BAM of aligned PacBio reads.
    #[cfg_attr(feature = "cli", arg(long))]
    pub pacbio: Vec<PathBuf>,
    /// Indexed BAM of aligned Oxford Nanopore reads.
    #[cfg_attr(feature = "cli", arg(long))]
    pub nanopore: Vec<PathBuf>,
    /// Prefix for output files.
    #[cfg_attr(
        feature = "cli",
        arg(long, default_value = "pilon", allow_hyphen_values = true)
    )]
    pub output: String,
    /// Directory for assembly, reports, and tracks.
    #[cfg_attr(feature = "cli", arg(long, value_parser = parse_directory()))]
    pub outdir: Option<PathBuf>,
    /// Write a report of the changes applied to the assembly.
    #[cfg_attr(feature = "cli", arg(long))]
    pub changes: bool,
    /// Contigs or contig:start-stop ranges, supplied inline or in a file.
    #[cfg_attr(feature = "cli", arg(long, allow_hyphen_values = true))]
    pub targets: Option<String>,
    /// Maximum size of each processing region.
    #[cfg_attr(feature = "cli", arg(long, default_value_t = 10_000_000))]
    pub chunksize: usize,
    /// Quality assigned to reads with missing base qualities.
    #[cfg_attr(
        feature = "cli",
        arg(long, default_value_t = 10, allow_negative_numbers = true)
    )]
    pub defaultqual: i8,
    /// Number of bases to ignore at each end of an aligned read.
    #[cfg_attr(feature = "cli", arg(long, default_value_t = 10, value_parser = parse_length, allow_negative_numbers = true))]
    pub flank: usize,
    #[cfg_attr(
        feature = "cli",
        arg(
            long,
            default_value_t = 100_000,
            hide = true,
            allow_negative_numbers = true
        )
    )]
    pub gapmargin: i32,
    /// K-mer length used for local assembly.
    #[cfg_attr(feature = "cli", arg(long = "K", default_value_t = 47))]
    pub k: usize,
    /// Minimum support to call a change, as an absolute depth or a fraction of mean coverage.
    #[cfg_attr(
        feature = "cli",
        arg(long, default_value_t = 0.1, allow_negative_numbers = true)
    )]
    pub mindepth: f64,
    /// Minimum length of a gap left open by local reassembly.
    #[cfg_attr(feature = "cli", arg(long, default_value_t = 10, value_parser = parse_length, allow_negative_numbers = true))]
    pub mingap: usize,
    /// Minimum mapping quality for pileup evidence.
    #[cfg_attr(
        feature = "cli",
        arg(long, default_value_t = 0, allow_negative_numbers = true)
    )]
    pub minmq: i64,
    /// Minimum base quality for pileup evidence.
    #[cfg_attr(
        feature = "cli",
        arg(long, default_value_t = 0, allow_negative_numbers = true)
    )]
    pub minqual: i64,
    /// Select correction modes from snps, indels, gaps, local, all, none, or bases.
    #[cfg_attr(feature = "cli", arg(long, allow_hyphen_values = true))]
    pub fix: Vec<String>,
    /// Report heterozygous calls as diploid genotypes.
    #[cfg_attr(feature = "cli", arg(long))]
    pub diploid: bool,
    /// Use IUPAC codes for supported ambiguous bases.
    #[cfg_attr(feature = "cli", arg(long))]
    pub iupac: bool,
    /// Include reads marked as duplicates.
    #[cfg_attr(feature = "cli", arg(long))]
    pub duplicates: bool,
    /// Include reads marked as failing vendor quality control.
    #[cfg_attr(feature = "cli", arg(long))]
    pub nonpf: bool,
    /// Skip scanning for discordant mate pairs.
    #[cfg_attr(feature = "cli", arg(long))]
    pub nostrays: bool,
    #[cfg_attr(feature = "cli", arg(long, hide = true))]
    pub oldindel: bool,
    #[cfg_attr(feature = "cli", arg(long, hide = true))]
    pub multiclosure: bool,
    /// Write reads selected for local reassembly as SAM.
    #[cfg_attr(feature = "cli", arg(long))]
    pub dumpreads: bool,
    /// Write BED and WIG assembly evidence tracks.
    #[cfg_attr(feature = "cli", arg(long))]
    pub tracks: bool,
    /// Write a VCF file with calls and per-position evidence.
    #[cfg_attr(feature = "cli", arg(long))]
    pub vcf: bool,
    /// Store quality-weighted evidence in VCF instead of percentages.
    #[cfg_attr(feature = "cli", arg(long))]
    pub vcfqe: bool,
    /// Enable VCF output and allow local reassembly to open gaps.
    #[cfg_attr(feature = "cli", arg(long))]
    pub variant: bool,
    /// Print detailed processing messages.
    #[cfg_attr(feature = "cli", arg(long))]
    pub verbose: bool,
    /// Print diagnostic information in addition to verbose messages.
    #[cfg_attr(feature = "cli", arg(long))]
    pub debug: bool,
    /// Deprecated thread setting accepted for compatibility.
    #[cfg_attr(feature = "cli", arg(long, allow_hyphen_values = true))]
    pub threads: Option<String>,
}

/// Algorithm defaults used by the command-line interface.
impl Default for Options {
    fn default() -> Self {
        Self {
            version: false,
            genome: None,
            frags: Vec::new(),
            jumps: Vec::new(),
            unpaired: Vec::new(),
            bam: Vec::new(),
            pacbio: Vec::new(),
            nanopore: Vec::new(),
            output: "pilon".into(),
            outdir: None,
            changes: false,
            targets: None,
            chunksize: 10_000_000,
            defaultqual: 10,
            flank: 10,
            gapmargin: 100_000,
            k: 47,
            mindepth: 0.1,
            mingap: 10,
            minmq: 0,
            minqual: 0,
            fix: Vec::new(),
            diploid: false,
            iupac: false,
            duplicates: false,
            nonpf: false,
            nostrays: false,
            oldindel: false,
            multiclosure: false,
            dumpreads: false,
            tracks: false,
            vcf: false,
            vcfqe: false,
            variant: false,
            verbose: false,
            debug: false,
            threads: None,
        }
    }
}

/// Accept an empty directory name, which means the current directory.
#[cfg(feature = "cli")]
fn parse_directory() -> impl clap::builder::TypedValueParser<Value = PathBuf> {
    use clap::builder::{OsStringValueParser, TypedValueParser};
    OsStringValueParser::new().map(PathBuf::from)
}

/// Pilon accepts negative lengths, which act like zero.
#[cfg(feature = "cli")]
fn parse_length(text: &str) -> Result<usize, String> {
    let length: i64 = text.parse().map_err(|error| format!("{error}"))?;
    usize::try_from(length.max(0)).map_err(|error| error.to_string())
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
        options.targets = options.targets.filter(|targets| !targets.is_empty());
        let config = Self {
            options,
            fix_list,
            command_args,
            tr_safe: true,
        };
        config.validate()?;
        Ok(config)
    }

    /// Check settings that the algorithms rely on.
    pub(crate) fn validate(&self) -> io::Result<()> {
        if self.options.chunksize == 0 || self.options.k == 0 {
            return Err(io::Error::other("--chunksize and --K must be positive"));
        }
        if self.options.k > MAX_K {
            return Err(io::Error::other(format!("--K must be at most {MAX_K}")));
        }
        if self.options.mingap > MAX_MIN_GAP {
            return Err(io::Error::other(format!(
                "--mingap must be at most {MAX_MIN_GAP}"
            )));
        }
        Ok(())
    }

    pub fn fixes(&self, what: &str) -> bool {
        self.fix_list.iter().any(|mode| mode == what)
    }

    pub fn strays(&self) -> bool {
        !self.options.nostrays
            && ["gaps", "local", "scaffolds"]
                .iter()
                .any(|mode| self.fixes(mode))
    }

    pub fn output_file(&self, suffix: &str) -> PathBuf {
        let name = format!("{}{suffix}", self.options.output);
        match &self.options.outdir {
            // Like Pilon, append the name even if it is an absolute path.
            Some(dir) if !dir.as_os_str().is_empty() => {
                let mut path = dir.clone().into_os_string();
                path.push("/");
                path.push(name);
                path.into()
            }
            _ => name.into(),
        }
    }
}

pub fn parse_fix_list(fixes: &mut Vec<String>, list: &str) -> io::Result<()> {
    if !list.starts_with(['+', '-']) {
        fixes.clear();
    }
    for item in list.trim_end_matches(',').split(',') {
        match item {
            "all" | "default" => {
                for &mode in FIX_CHOICES {
                    add_fix(fixes, mode);
                }
            }
            "none" => fixes.clear(),
            _ => {
                let key = item.strip_prefix(['+', '-']).unwrap_or(item);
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
                    logln!("Warning: experimental fix option {item}");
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

#[cfg(feature = "cli")]
pub fn main() -> ExitCode {
    let args: Vec<_> = std::env::args_os().collect();
    let matches = Options::command().get_matches_from(&args);
    let options = Options::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    logln!("{VERSION}");
    if options.version {
        return ExitCode::SUCCESS;
    }
    let mut directives = Vec::new();
    if let Some(indices) = matches.indices_of("fix") {
        directives.extend(indices.zip(options.fix.iter().cloned().map(FixDirective::List)));
    }
    if options.variant {
        let index = matches.index_of("variant").unwrap_or(usize::MAX);
        directives.push((index, FixDirective::Variant));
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
    if inputs.is_empty() {
        return match Options::command().print_help() {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                let _ = writeln!(io::stderr(), "{error}");
                ExitCode::FAILURE
            }
        };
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
            // Unlike `eprintln`, this does not panic if standard error is closed.
            let _ = writeln!(io::stderr(), "{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run(
    config: &Config,
    inputs: impl IntoIterator<Item = (PathBuf, BamType, ReadType)>,
) -> io::Result<()> {
    if config.options.threads.is_some() {
        logln!("--threads argument no longer supported; ignoring!");
    }
    if let Some(dir) = config
        .options
        .outdir
        .as_ref()
        .filter(|dir| !dir.as_os_str().is_empty())
    {
        std::fs::create_dir_all(dir).map_err(in_file(dir))?;
    }
    let mut inputs: Vec<_> = inputs
        .into_iter()
        .map(|(path, kind, subtype)| BamFile::new(path, kind, subtype))
        .collect::<io::Result<_>>()?;
    if inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no alignment inputs supplied",
        ));
    }
    let reference = config
        .options
        .genome
        .as_ref()
        .ok_or_else(|| io::Error::other("Must specify --genome"))?;
    logln!("Genome: {}", reference.display());
    let mut genome = GenomeFile::new(reference, config)?;
    logln!("Fixing {}", config.fix_list.join(", "));
    genome.process_regions(&mut inputs, config)
}

/// FASTA and changes produced by a library polishing run.
#[derive(Debug)]
pub struct PolishedGenome {
    pub fasta: Vec<u8>,
    pub changes: Vec<u8>,
}

/// Polish a FASTA stream with indexed alignments and collect the enabled outputs.
pub fn polish_in_memory(
    reference: impl io::BufRead,
    mut inputs: Vec<BamFile>,
    config: &Config,
) -> io::Result<PolishedGenome> {
    let mut genome = GenomeFile::from_fasta(reference, config)?;
    let mut result = PolishedGenome {
        fasta: Vec::new(),
        changes: Vec::new(),
    };
    genome.polish_into(&mut inputs, config, &mut result.fasta, &mut result.changes)?;
    Ok(result)
}
