# Deviations from upstream Pilon

- Format: 1
- Upstream: Pilon 1.24, commit 3d36fdca76d2
- Audited: 2026-12-29, unknown rounds
- Not covered: unknown

Intended differences that are not due to upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md).
Choices that do not differ from Pilon are in [DECISIONS.md](DECISIONS.md).

### PILON-D001: The VCF is written while polishing
- Reason: performance
- Output: none
- Upstream: writes it after polishing
- Here: writes each region as soon as it is finished

Pileups of finished regions need not stay in memory. A failed run can leave an incomplete VCF. The log lines
about it come earlier.

### PILON-D002: The evidence for each base is freed early
- Reason: performance
- Output: none
- Upstream: keeps it until the end
- Here: freed when a region is finished, unless `--tracks` needs it

Library callers that read the vectors of `GenomeRegion` after polishing must use `process_regions` with
`Options::tracks`; the in-memory functions do not keep them.

### PILON-D003: Inconsistent and huge BAM records are errors
- Reason: safety
- Output: none
- Upstream: reads with the validation of htsjdk turned down to `SILENT`
- Here: a record whose CIGAR and sequence lengths differ is an error, and so are records over 256 MiB

### PILON-D004: Limits for `--K` and `--mingap`
- Reason: safety
- Output: none
- Upstream: has no upper limit
- Here: `--K` is limited to 1,000,000 and `--mingap` to 100,000,000

### PILON-D005: Warning when contig lengths differ
- Reason: safety
- Output: none
- Upstream: crashes if reads pass the end of the contig
- Here: logs a warning when a contig has another length in the BAM header than in the genome

### PILON-D006: Order of tags and read groups in SAM read dumps
- Reason: portability
- Output: formatting
- Upstream: the order of htsjdk
- Here: can differ, as can the text of floating-point tags

The dumps hold the same reads.

### PILON-D007: Blank lines in a `--targets` file
- Reason: feature
- Output: none
- Upstream: fails on them
- Here: skips them

### PILON-D008: Errors in a `--targets` file are reported
- Reason: safety
- Output: none
- Upstream: treats the file name as a contig
- Here: reports the error if the file exists
