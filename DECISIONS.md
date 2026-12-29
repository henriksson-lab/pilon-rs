# Decisions to revisit

Choices made while hardening the port, where another answer would also be reasonable.
Upstream bugs that were fixed are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md).

Only clear errors in the output are fixed. Weaknesses of Pilon's method are kept and listed
here, because a better heuristic would make this another program.

## Behavior kept from Pilon

- With `--targets`, the FASTA holds only the target sequences, each named after its contig. Two targets on one contig give two records with the same name. New coordinates in `.changes` count from the contig, as in Pilon.
- Gap fills that do not change the length are written to the VCF as `SVTYPE=INS;SVLEN=0`.
- FASTA and changes are written after polishing, so a path that cannot be written is reported late.
- A deletion across a chunk boundary is reported as two adjacent changes. Each region weighs the evidence at its own first base, so a call close to the threshold can still differ between them.
- A gap that reaches into the overlapping ends of a circle can prevent its closure.
- A gap at or between copies of a repeat can be closed by joining two of the copies if no read reaches past them, as in Pilon. Long inserts prevent this.
- At a site where exactly three quarters of the evidence is for another base, the VCF says `1/1` and `PASS` with quality 0, but the base is not changed.
- When the reassemblies of two nearby gaps or breaks overlap, only the larger one is applied. The other place stays as it is although the log says `ClosedGap` or `BreakFix`.
- When a draft has an inverted piece beside a gap, filling can duplicate sequence there, as in Pilon.
- Ns are only replaced by filling gaps. Reads aligned across them can still give `PASS` records in the VCF.
- With long reads but no `--frags`, nothing is corrected at runs of four or more equal bases (nor, for Nanopore, at the center of CCNGG), even if `--unpaired` holds short reads. The VCF still lists such calls.
- Beside a gap that stays open, bases can be repeated if a flank has an error that could not be corrected, as in Pilon: usually 12 to 60, rarely more if there are several errors.
- Gaps at most 100 bases apart are filled as one, as in Pilon. If that fails in part, the bases between them become Ns. Bases beside a gap can also become Ns if another gap nearby is much too short in the draft.
- If a gap holds a copy of a repeat that also lies less than 2K bases beyond the gap, up to about 90 correct bases between the gap and the repeat can become Ns. Pilon keeps some of them, but often writes a flank twice there. This is rare.
- A mapped read outweighs its unmapped mates in assembly, so one wrong base in it can keep a gap open.
- Progress goes to standard output, also from the library. Write errors there, such as a closed pipe, are ignored.

## Memory

- Unlike Pilon, the VCF is written while polishing, each region as soon as it is finished, so pileups of finished regions need not stay in memory. A failed run can leave an incomplete VCF. The log lines about it come earlier.
- The evidence for each base is freed as well when a region is finished, unless `--tracks` needs it. Library callers that read the vectors of `GenomeRegion` after polishing must use `process_regions` with `Options::tracks`; the in-memory functions do not keep them.

## Input handling

- `validateinput` is not needed so far: no check costs measurable time.
- BAM text headers are read leniently, as htsjdk does. Lines that break the SAM specification are skipped, and the binary dictionary is authoritative. Duplicate names in it are an error.
- A record whose CIGAR and sequence lengths differ is an error. So are records over 256 MiB.
- BGZF blocks and index positions are checked before noodles uses them, because it panics on bad ones. A BAM cut exactly between blocks and records looks complete, as it does to Pilon.
- Indexes are checked before use. A custom `BinningIndex` passed to the library must hold valid bin numbers itself; only its geometry is checked.
- `--K` is limited to 1,000,000 and `--mingap` to 100,000,000. Contigs can be up to about 2 billion bases.
- A warning is logged when a contig has another length in the BAM header than in the genome. Pilon crashes if reads pass the end.
- Gzipped FASTA must not be followed by padding.
- SAM read dumps hold the same reads as Pilon's, but the order of tags and read groups and the text of floating-point tags can differ.
- Blank lines in a `--targets` file are skipped. Pilon fails on them.
- Unlike Pilon, an error in an existing `--targets` file is reported instead of treating the file name as a contig.

## Library

- Rules for long reads follow the `ReadType` of each `BamFile`, not the paths in `Options`.
- A reference can be polished once. An input rejected before polishing starts does not count.

## Implementation

- There is no SIMD and no `unsafe` code. Most time goes to decompression and pileup updates.
- All dependencies are pure Rust. `flate2` reads gzipped FASTA through `zlib-rs`, which noodles already uses. On Windows and macOS `chrono` binds to system time APIs for the VCF date.
- The assembler stores the next base instead of the next k-mer, and only the evidence that assembly uses.
- `VERSION` reports Pilon 1.24, the version that is tracked. The crate has its own 0.x version.
