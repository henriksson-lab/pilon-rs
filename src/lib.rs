//! Rust translation of Pilon 1.24.

/// Print progress. A closed or full standard output must not stop a run.
macro_rules! log {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = write!(std::io::stdout(), $($arg)*);
    }};
}

macro_rules! logln {
    () => { log!("\n") };
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = writeln!(std::io::stdout(), $($arg)*);
    }};
}

pub mod alignment_batch;
pub mod assembler;
pub mod bam_file;
mod bam_input;
pub mod base_sum;
pub mod bases;
pub mod gap_filler;
pub mod genome_file;
pub mod genome_region;
pub mod normal_distribution;
pub mod pile_up;
pub mod pile_up_region;
pub mod pilon;
pub mod region;
pub mod scaffold;
pub mod tracks;
pub mod utils;
pub mod vcf;
pub mod version;

/// Compiles the example in the README.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;
