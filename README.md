# pilon-rs

A Rust translation of [Broad Institute Pilon v1.24](https://github.com/broadinstitute/pilon/tree/3d36fdca76d200a2dacf1114c8ce1a0ae5a30911)
(`3d36fdc`) for polishing genome assemblies with aligned reads. It provides
a Clap CLI and a Rust library, and uses noodles to read indexed BAM.

* 2026-12-29 — 0.2.0. Hardened: fixed [bugs inherited from Pilon](UPSTREAM_BUGS.md), malformed input gives errors instead of panics, and the VCF needs less memory. Some library functions changed.
* 2026-12-13 — Moved out of the Shovill workspace into a standalone Cargo package.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Build and run

```bash
cargo build --features cli --release --locked
target/release/pilon --genome contigs.fa --frags reads.sorted.bam \
    --fix bases --minmq 60 --minqual 3 --mindepth 0.25 --changes
```

This is Shovill's polishing mode. It writes the updated `pilon.fasta` and `pilon.changes`.

## Use as a library

```bash
cargo add pilon-rs --git https://github.com/henriksson-lab/pilon-rs
```

The crate is called `pilon` in code. This polishes a draft with paired reads that are
aligned to it, in a sorted and indexed BAM:

```rust,no_run
use std::{fs, io, path::PathBuf};

use pilon::{
    bam_file::{BamFile, BamType, ReadType},
    pilon::{polish_in_memory, Config, Options},
};

fn main() -> io::Result<()> {
    let options = Options {
        fix: vec!["bases".into()], // or "all", as on the command line
        changes: true,
        ..Options::default()
    };
    let config = Config::new(options, Vec::new())?;

    let draft = fs::read("contigs.fa")?;
    let reads = PathBuf::from("reads.sorted.bam");
    let reads = BamFile::new(reads, BamType::Frags, ReadType::Short)?;

    let polished = polish_in_memory(draft.as_slice(), vec![reads], &config)?;
    fs::write("polished.fa", polished.fasta)?;
    fs::write("polished.changes", polished.changes)
}
```

The library builds without the `cli` feature. Use `BamFile::new` for a file with
a BAI or CSI sidecar, `BamFile::from_bytes` for shared BAM bytes and a parsed
index, or `BamFile::from_source` for a factory that opens independent seekable
readers. The index is held once per input and reused across queries.

For `--fix bases` or ambiguity polishing, append positioned `PileupRead`
views to an `AlignmentBatch` and pass it to `BamFile::from_alignments`.
Pilon keeps the bases, qualities, and typed CIGARs in per-reference buffers
and queries coordinate-sorted offsets directly.

`pilon::pilon::polish_in_memory` accepts a FASTA stream and returns the
configured FASTA and changes as bytes. To reuse caller-owned output buffers or
write directly to streams, build a `GenomeFile` with `from_fasta` or
`from_contigs` and call `polish_into`. Use `pilon::pilon::run` for file-based
output including VCF, tracks, and SAM debug dumps.

On native targets, `GenomeFile::polish_into_with_workers` can prepare pileups
for several regions at a time. Corrections consume the same running insert
statistics in reference order, and FASTA and changes keep that order.
Each worker can hold a full-region pileup in memory, and worker log lines
can interleave. A single processing region offers no region-level concurrency.

## Benchmark

Real *E. coli* K-12 MG1655 reads (ERR13670568, NovaSeq, about 135× coverage), against the
unmodified Pilon 1.24 release. Medians of three runs on an Apple M5 Pro, 2026-12-29.

| Draft | `--fix` | Wall time: Pilon | pilon-rs | CPU time: Pilon | pilon-rs | Peak memory: Pilon | pilon-rs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SKESA assembly, 64 contigs | `bases` | 6.1 s | 3.2 s | 9.2 s | 3.2 s | 1.3 GB | 0.4 GB |
| SKESA assembly, 64 contigs | `all` | 12.2 s | 5.5 s | 16.4 s | 5.5 s | 1.4 GB | 0.5 GB |
| Finished genome with added errors | `bases` | 8.0 s | 3.8 s | 12.9 s | 3.8 s | 4.6 GB | 1.0 GB |
| Finished genome with added errors | `all` | 18.5 s | 8.4 s | 23.8 s | 8.4 s | 5.0 GB | 1.1 GB |

With `--fix bases`, both programs write identical sequences and changes. With `--fix all`, one
base of the 4.55 Mb assembly differs. In the genome with 903 added errors, Pilon corrects 892
and pilon-rs 897, because Pilon [applies five insertions twice](UPSTREAM_BUGS.md) (PILON-B001).

Java ran with `-Xmx16G`. With less, Pilon needs somewhat less memory: 1.1 GB instead of 1.4 GB
for the assembly with `-Xmx1G`. [How to repeat this](VERIFICATION.md#benchmark-on-real-reads)

## Compatibility

The port tracks Pilon 1.24, the latest upstream version. On valid input it aims
for identical files, except where Pilon has a bug or its order varies between runs:

* [Upstream bugs that are not reproduced](UPSTREAM_BUGS.md)
* [Other intended differences](DEVIATIONS.md)
* [Decisions to revisit](DECISIONS.md)

The CLI keeps Pilon's tandem-repeat safety enabled. Library callers can set `Config::tr_safe` to false to use the alternate graph traversal already present in the Scala source.

## Verification

[Tests and upstream comparisons](VERIFICATION.md)

## Citing

> Walker BJ et al. Pilon: An integrated tool for comprehensive microbial
> variant detection and genome assembly improvement. *PLOS ONE* 9(11), e112963
> (2014).
> [doi.org/10.1371/journal.pone.0112963](https://doi.org/10.1371/journal.pone.0112963)

When using the Rust port, also cite its repository and the release or Git
commit you ran. [pilon-rs repository](https://github.com/henriksson-lab/pilon-rs)

## License

See the upstream [LICENSE](LICENSE) and [COPYRIGHT](COPYRIGHT).
