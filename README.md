# Pilon in Rust

This crate translates [Broad Institute Pilon v1.24](https://github.com/broadinstitute/pilon/tree/3d36fdca76d200a2dacf1114c8ce1a0ae5a30911). It builds a `pilon` executable with a Clap CLI and a Rust library. The runtime reads indexed BAM and FASTA through noodles. The upstream license and copyright notice are included.

```bash
cargo build --release --locked
target/release/pilon --genome contigs.fa --frags reads.sorted.bam \
    --fix bases --minmq 60 --minqual 3 --mindepth 0.25 --changes
```

This is Shovill's polishing mode. It writes the updated `pilon.fasta` and `pilon.changes`. The library entry point is `pilon::pilon::run`.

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

```bash
cargo test --locked
python3 tests/upstream_conformance.py /path/to/pilon-1.24.jar target/debug/pilon
```

The conformance script uses Java and SAMtools to build and run the reference cases. It compares FASTA, change reports, VCF, BED and WIG tracks, and SAM reassembly read dumps as applicable. Circular closure is tested without VCF because Pilon 1.24 cannot anchor a structural-variant record for the fix at the first base.

Gap and circular patch candidates are deduplicated in discovery order. The stable score sort then preserves the upstream tie order for Scala's small sets, up to four distinct candidates. With larger sets, Scala's hash iteration can choose a different patch when the scores tie. The Rust port keeps discovery order in those cases. BAM mate and scaffold maps also use deterministic Rust traversal, so hash-order ties in those paths can differ. The active pileup indel caller requires a strict majority of matching events.

The CLI keeps Pilon's tandem-repeat safety enabled. Library callers can set `Config::tr_safe` to false to use the alternate graph traversal already present in the Scala source.
