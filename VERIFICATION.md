# Verification

The comparison scripts run the port next to Pilon 1.24 built with the corrections in
[`tests/upstream_fixes.patch`](tests/upstream_fixes.patch), which are described in
[UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). Both programs must then write identical files.
Against the unmodified release, the output differs where those bugs apply.

```bash
cargo test --features cli --locked
cargo build --features cli --release --locked
tests/build_oracle.sh /path/to/work   # needs git, curl and a JDK
python3 tests/upstream_conformance.py /path/to/work/pilon-1.24-fixed.jar target/release/pilon
python3 tests/upstream_fuzz.py /path/to/work/pilon-1.24-fixed.jar target/release/pilon --logs
python3 tests/truth.py target/release/pilon
```

All three scripts need SAMtools, and the first two need Java.

- The first compares fixed cases for each correction mode: FASTA, change reports, VCF, tracks
  and SAM read dumps.
- The second compares random genomes, reads and options for a set time: FASTA, change reports,
  VCF and tracks, and with `--logs` the console logs.
- The third needs no other program, so it also finds errors that the port shares with Pilon. It
  polishes drafts of simulated genomes with gaps, indels and substitutions close together, and
  expects the exact genome back.

In the third, some gaps may stay open: wide ones, several close together, and those beside
repeats, overlapping contig ends, sites with two alleles or low coverage. So may breaks that are
reported as `NoSolution`. No sequence may then be written twice, apart from fewer than 12 bases at
some of these gaps, and at most 11 correct bases of the draft may be lost. Losses between gaps
that are close together are not checked, see [DECISIONS.md](DECISIONS.md). Rarely, a repeat is
truly ambiguous and a case fails for Pilon and the port alike.

Java Pilon and the port also gave byte-identical polished FASTA and change reports on
Shovill's 25× SKESA fixture before these corrections.
[Shovill fixture results](https://github.com/henriksson-lab/shovill-rs/blob/main/VERIFICATION.md#verification-snapshot)
