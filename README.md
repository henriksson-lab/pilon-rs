# pilon-rs

A Rust translation of [Broad Institute Pilon v1.24](https://github.com/broadinstitute/pilon/tree/3d36fdca76d200a2dacf1114c8ce1a0ae5a30911)
(`3d36fdc`) for polishing genome assemblies with aligned reads. It provides
a Clap CLI and a Rust library, and uses noodles to read indexed BAM and FASTA.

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

## About this translation

This experimental, LLM-assisted port follows Pilon’s pileup, assembly repair,
and reporting code. Shovill can use it for polishing without a JVM at runtime.
Please report discrepancies with the upstream version, options, and a small
reference and alignment.
[Henriksson Lab’s Rust translation notes](https://github.com/henriksson-lab/rustification)

## Build and run

```bash
cargo build --features cli --release --locked
target/release/pilon --genome contigs.fa --frags reads.sorted.bam \
    --fix bases --minmq 60 --minqual 3 --mindepth 0.25 --changes
```

This is Shovill's polishing mode. It writes the updated `pilon.fasta` and `pilon.changes`.

## Use as a library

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

## Source mapping

| Upstream source | Rust module |
| --- | --- |
| `Assembler.scala` | `assembler.rs` |
| `BamFile.scala` | `bam_file.rs` |
| `BaseSum.scala` | `base_sum.rs` |
| `Bases.scala` | `bases.rs` |
| `GapFiller.scala` | `gap_filler.rs` |
| `GenomeFile.scala` | `genome_file.rs` |
| `GenomeRegion.scala` | `genome_region.rs` |
| `NormalDistribution.scala` | `normal_distribution.rs` |
| `PileUp.scala` | `pile_up.rs` |
| `PileUpRegion.scala` | `pile_up_region.rs` |
| `Pilon.scala` | `pilon.rs` |
| `Region.scala` | `region.rs` |
| `Scaffold.scala` | `scaffold.rs` |
| `Tracks.scala` | `tracks.rs` |
| `Utils.scala` | `utils.rs` |
| `Vcf.scala` | `vcf.rs` |
| `Version.scala` | `version.rs` |

`src/lib.rs` and `src/bin/pilon.rs` are Cargo entry points. The `--threads` option prints the v1.24 deprecation notice. The standard Rust tests require no JVM or external BAM tools.

## Compatibility

Gap and circular patch candidates are deduplicated in discovery order. The stable score sort then preserves the upstream tie order for Scala's small sets, up to four distinct candidates. With larger sets, Scala's hash iteration can choose a different patch when the scores tie. The Rust port keeps discovery order in those cases. BAM mate and scaffold maps also use deterministic Rust traversal, so hash-order ties in those paths can differ. The active pileup indel caller requires a strict majority of matching events.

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
