# Verification

## Verification snapshot

Java Pilon and the Rust port produced byte-identical polished FASTA and
change reports on Shovill’s 25× SKESA fixture. The three reported repairs
matched. See the [compatibility notes](README.md#compatibility) for differences
in candidate tie handling. [Shovill fixture results](https://github.com/henriksson-lab/shovill-rs/blob/main/VERIFICATION.md#verification-snapshot)

## Verify against upstream

```bash
cargo test --features cli --locked
cargo build --features cli --locked
python3 tests/upstream_conformance.py /path/to/pilon-1.24.jar target/debug/pilon
```

The conformance script uses Java and SAMtools to build and run the reference cases. It compares FASTA, change reports, VCF, BED and WIG tracks, and SAM reassembly read dumps as applicable. Circular closure is tested without VCF because Pilon 1.24 cannot anchor a structural-variant record for the fix at the first base.
