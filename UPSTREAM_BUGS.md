# Bugs in upstream Pilon

- Format: 1
- Upstream: Pilon 1.24, commit 3d36fdca76d2
- Audited: 2026-12-29, unknown rounds
- Not covered: unknown

None of these bugs is reproduced here, so output differs from Pilon 1.24 (`3d36fdc`) where they apply. "Rust" says
what this port does. [`tests/upstream_fixes.patch`](tests/upstream_fixes.patch) makes the same corrections in
the Scala source, except where noted. With it, both programs write identical files. For which bugs Pilon was run
without the patch was mostly not recorded, so their evidence is `read`.

Differences that are not upstream bugs are in [DEVIATIONS.md](DEVIATIONS.md). Files are in
`src/main/scala/org/broadinstitute/pilon/`.

## Changes to the polished sequence

### PILON-B001: An indel is corrected twice beside a reassembly
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: GenomeRegion.scala:413, identifyAndFixIssues
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

An indel beside a gap fill or local reassembly is corrected twice when the reassembled sequence already
contains it.

In a finished genome with 903 added errors, Pilon corrects 892 and this port 897, because Pilon applies five
insertions twice (`--fix all`, see [README.md](README.md)).

**Rust:** it is applied once. In the VCF its record has the `Del` filter.

### PILON-B002: A path that runs into the opposite anchor duplicates it
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GapFiller.scala:78-84, assembleAcrossBreak
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A path that runs on into the opposite anchor is written along with that anchor, which duplicates sequence
beside the Ns.

**Rust:** the path ends where it first repeats that anchor. If both sides cross, the gap is closed when they
agree on its content, and otherwise left as it is.

### PILON-B003: Two nearby reassemblies both make the same change
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:413, identifyAndFixIssues
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Bases missing between two nearby gaps or breaks are added by both reassemblies. Doubled bases there are
removed by both.

**Rust:** the two fixes are joined and make the change once.

### PILON-B004: `--gapmargin` counts replaced bases as growth
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:71, assembleAcrossBreak
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`--gapmargin` counts replaced bases beside a gap as growth.

**Rust:** only the change in length counts.

### PILON-B005: A wrong base after an insertion is not corrected
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:344, identifyAndFixIssues
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A wrong base directly after an insertion is reported in the VCF but not corrected.

**Rust:** both are corrected.

### PILON-B006: Reassembly cannot restore a base changed as a SNP
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GapFiller.scala:252-257, trimPatch
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Reassembly cannot restore a base that was changed as a SNP.

**Rust:** the reassembled base wins.

### PILON-B007: A gap fix displaces one of the two fixes that close a circle
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:569, fixFixList
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A gap fix can displace one of the two fixes that close a circle (`--fix circles`).

**Rust:** closing the circle takes precedence.

### PILON-B008: Deletions that are not left-aligned look heterozygous
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:54, remove; :166-180, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A deletion that is not left-aligned in a repeat keeps the bases it slides over as evidence against it, so it
looks heterozygous and is not fixed.

**Rust:** the bases move to the far side of the deletion.

### PILON-B009: An indel that slides over the start of a region crashes Pilon
- Type: logic
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:155-187, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

An indel that slides over the start of a chunk or target crashes Pilon.

**Rust:** indels are left-aligned first.

### PILON-B010: A deletion across a chunk boundary is ignored
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:166, addRead (both ends must be in the region)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A deletion across a chunk boundary is ignored.

**Rust:** each region deletes the part inside it, judged by the length of the whole deletion.

### PILON-B011: Long reads count as evidence against indels that they are not used for
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUp.scala:122, insPct, delPct
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

When long reads are used together with short ones, their indels in runs of four or more equal bases are
ignored, but the same reads still count as evidence against an indel. The same goes for deletions from
Nanopore reads at the center of CCNGG. A missing or extra base in the draft is then often left.

**Rust:** long reads count neither for nor against an indel there.

### PILON-B012: The VCF reports a confident `A` at the center of CCNGG
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUp.scala:135, BaseCall
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

With `--nanopore`, a read with an indel at the center of CCNGG, where bases get quality 0, makes the VCF
report a confident `A` whatever the reads say.

**Rust:** the call follows the number of reads for each base.

### PILON-B013: Shared bases of two paths in a gap are written twice
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GapFiller.scala:84, assembleAcrossBreak
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Two paths that meet inside a gap, but overlap by 2K bases or fewer, are both written in full, which repeats
the shared bases on both sides of the Ns. This also happens when one of them is the draft itself.

**Rust:** shared bases are written once if there are at least 12, also if the draft has an indel there that is
corrected later.

### PILON-B014: The VCF passes an indel that a reassembly already includes
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:350-413, identifyAndFixIssues
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

If indels are not being fixed, the VCF reports an indel as passing although a reassembly already includes it.

**Rust:** it gets the `Del` filter, as when indels are fixed.

### PILON-B015: Long-read filters look at the wrong bases in later regions
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:442, longReadChangeFilter; PileUpRegion.scala:180-202, addRead (`index(loc)` instead of a contig position)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

With `--nanopore` or `--pacbio`, the homopolymer and CCNGG filters look at the wrong bases in regions that do
not start at base 1.

**Rust:** the filters use contig positions.

### PILON-B016: The homopolymer filter for insertions is one base off
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:160, addRead (`homoRun(iloc)`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

With `--nanopore` or `--pacbio`, the homopolymer filter for insertions is one base off everywhere.

**Rust:** the filters use contig positions.

### PILON-B017: Part of an anchor is replaced with Ns when paths diverge in it
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: GapFiller.scala:78, assembleAcrossBreak
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

When paths diverge inside an anchor next to a gap or break, a partial fill replaces the rest of the anchor
with Ns.

**Rust:** the anchor is kept.

### PILON-B018: Closing a circle drops an indel that spans the cut
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:413, identifyAndFixIssues
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Closing a circle can drop an indel in a repeat that spans the cut. (Pilon crashes in most such cases.)

**Rust:** the indel is placed after the cut.

### PILON-B019: Closing a circle leaves one base of the overlap
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:347, closeCircle
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Closing a circle leaves one base of the overlap.

**Rust:** the circle is exact. Closure gives up when the replaced ends would overlap.

### PILON-B020: Contigs whose ends meet exactly crash Pilon
- Type: logic
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:291, closeCircle (a flank that starts at 0)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Contigs whose ends meet exactly crash Pilon when a circle is closed.

**Rust:** they are closed.

### PILON-B021: Closing part of a contig as a circle crashes Pilon
- Type: logic
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:284, closeCircle
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Closing part of a contig, such as a target or a chunk, as a circle crashes Pilon.

**Rust:** closure is tried on whole contigs only.

### PILON-B022: Indels in lower-case reference sequence are not left-aligned
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:35, contigBases
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Lower-case reference bases never equal read bases, so indels in them are not left-aligned.

**Rust:** calling ignores case. Unchanged bases keep their case.

### PILON-B023: `reverseComplement` leaves ambiguity codes as they are
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Bases.scala:52, complement
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`reverseComplement` leaves ambiguity codes as they are.

**Rust:** they are complemented.

### PILON-B024: Squared insert sizes overflow
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: BamFile.scala:163, InsertSizeStats.add
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Squared insert sizes above 46340 overflow, which inflates the deviation and the flanks searched for reads.

**Rust:** 64-bit arithmetic.

### PILON-B025: `--fix circles` alone does not apply a closure
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeFile.scala:112, 127, processRegions
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`--fix circles` without another correction mode logs a closure but does not apply it.

**Rust:** it is applied and written.

### PILON-B026: Motifs at the edge of a region are not seen
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:417-438, homoRun, nanoporeExclude, excludeMotifs
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Long-read motif exclusion does not see bases past the edge of a chunk or target.

**Rust:** it uses the whole contig.

### PILON-B027: A piece between two long gaps is deleted
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:237, properOverlap
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A piece between two long gaps near the end of a contig, chunk or target is deleted, because the Ns on both
sides count as an overlap.

**Rust:** an overlap needs enough bases.

## Reports and tracks only

### PILON-B028: A SNP at a reassembled insertion is missing from `.changes`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:569, fixFixList
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A SNP at the place of a reassembled insertion is fixed but missing from `.changes`.

**Rust:** both are listed, the insertion first.

### PILON-B029: Indels at the first base of a region are left out or stop the run
- Type: logic
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Vcf.scala:76, writeRecord; :179, writeFixRecord
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

The VCF omits indels at the first base of a chunk or target. A fix there stops the run after polishing.

**Rust:** the preceding base is the anchor. At base 1 it is the following base, as the VCF specification asks.

### PILON-B030: `##contig` has the length of the target
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeFile.scala:132, processRegions
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

With `--targets`, `##contig` gives the target's length, once per target.

**Rust:** the contig's length, once.

### PILON-B031: `.` as the alternate allele when the base after an N is deleted
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Vcf.scala:126, writeRecord
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

When the base after an N is deleted, the VCF gives `.` as the alternate allele.

**Rust:** it gives `N`, the base that is left.

### PILON-B032: The allele fraction of an insertion can exceed 1
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Vcf.scala:98, writeRecord
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

The allele fraction of an insertion in the VCF can exceed 1.

**Rust:** it is at most 1.

### PILON-B033: Evidence sums in the VCF are cut to 32 bits
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Vcf.scala:81, writeRecord (`toInt`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Evidence sums in the VCF are cut to 32 bits.

**Rust:** 64 bits.

### PILON-B034: `GC.wig` is one base off
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:172-185, computeGc
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`GC.wig` is one base off, and its last base is always 0.

**Rust:** correct positions.

### PILON-B035: `CopyNumber.wig` starts with -1 and keeps the first base
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:197-203, smooth (`i > window`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`CopyNumber.wig` starts with about 100 values of -1. The first base counts in every window.

**Rust:** the nearest full window is used.

### PILON-B036: An indel at an N is reported but not applied
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:641, writeVcf; Vcf.scala, writeRecord
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

An insertion or deletion at an N is reported but not applied.

**Rust:** it is not reported.

### PILON-B037: Bases added at the end of a circle are missing from the VCF
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:643, writeVcf
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Bases that closing a circle adds after the last base are missing from the VCF.

**Rust:** they are written after the last position.

### PILON-B038: Clipping counts wrap at 32768
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:252, postProcess (`toShort`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Clipping counts wrap at 32768.

**Rust:** a wider type.

### PILON-B039: Mapping qualities wrap at 128
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:252, postProcess (`toByte`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Mapping qualities in the tracks wrap at 128.

**Rust:** a wider type.

### PILON-B040: Positions derived from template lengths overflow
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:62, physCovIncr (`aStart + iSize`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Positions derived from template lengths wrap near 2^31.

**Rust:** a wider type.

### PILON-B041: A clip of one base counts twice
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:198, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

A clip of one base counts twice.

**Rust:** it counts once.

### PILON-B042: Unmapped reads with a position add coverage
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:102, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Unmapped, unpaired reads that have a position add coverage.

**Rust:** they are only counted as reads.

### PILON-B043: The logged median is not the median
- Type: logic
- Effect: cosmetic
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: NormalDistribution.scala:34-36, median
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

The logged median is the middle value of unsorted data.

**Rust:** the median.

### PILON-B044: `LinkCluster.nearEnd` accepts every negative coordinate
- Type: logic
- Effect: none
- Trigger: api
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: Scaffold.scala:151, LinkCluster.nearEnd
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`LinkCluster.nearEnd` counts every negative coordinate as near an end. Only the unused scaffold analysis calls
it.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** the distance to the end is checked.

### PILON-B045: Numbers follow the locale of the JVM
- Type: portability
- Effect: wrong-result
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: Vcf.scala and logs (`format` with the default locale)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Numbers follow the locale of the JVM, such as `AF=0,50`.

**Rust:** always a decimal point.

## Crashes, hangs and slow paths

### PILON-B046: Soft-clipped reads without a sequence crash Pilon
- Type: validation
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: PileUpRegion.scala:202, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Reads with a soft clip and no stored sequence crash it.

**Rust:** they are accepted.

### PILON-B047: Reads without a name count as one read
- Type: validation
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: Scaffold.scala:365, findCircles
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Reads without a name count as one read when circles are searched for, which gives false candidates.

**Rust:** they are ignored there.

### PILON-B048: Empty contigs crash Pilon
- Type: validation
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GenomeFile.scala:68, contigRegions (division by 0 chunks)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Empty contigs crash it.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** they pass through unchanged.

### PILON-B049: Contigs missing from the BAM header crash Pilon
- Type: validation
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: BamFile.scala:108, process
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Contigs missing from the BAM header crash it.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** they pass through unchanged.

### PILON-B050: CSI indexes crash Pilon or make it miss reads
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: BamFile.scala, reader and its queries
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

CSI indexes crash it, or make it miss reads when their bins are not of the default size.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** they work with any bin size.

### PILON-B051: Unpaired reads in a `--frags` BAM can crash gap filling
- Type: logic
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: BamFile.scala:236, 261, MateMap (`getFirstOfPairFlag`)
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Unpaired reads in a `--frags` BAM can crash gap filling.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** they are accepted.

### PILON-B052: `--dumpreads` crashes on reads without a read group
- Type: validation
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:410, writeBam
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`--dumpreads` crashes it if a read has no read group.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** it works.

### PILON-B053: `--dumpreads` crashes if a contig name contains `/`
- Type: validation
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:128, assembleIntoBreak; :404, writeBam
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

`--dumpreads` crashes it if a contig name contains `/`.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** a `/` becomes `_` in the file name.

### PILON-B054: Endless loop when circle lengths do not cluster
- Type: logic
- Effect: hang
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: Scaffold.scala:423, estimateLength
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Circle length estimates that never cluster loop forever (`--fix circles`).

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** the median estimate is used.

### PILON-B055: Huge CIGAR operations are followed outside the region
- Type: resource
- Effect: resource-exhaustion
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: PileUpRegion.scala:190-202, addRead
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Reads with huge CIGAR operations take time for every position, even outside the region.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** only positions inside the region count.

### PILON-B056: Long-read filtering is quadratic in the length of a run of Ns
- Type: resource
- Effect: resource-exhaustion
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: PileUpRegion.scala:120, homoRun; GenomeRegion.scala:417, homoRun
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Long-read filtering is quadratic in the length of a run of Ns.

**Rust:** constant time per base.

### PILON-B057: Loop detection in assembly is quadratic in path length
- Type: resource
- Effect: resource-exhaustion
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: Assembler.scala:191-251, kmerPathsForward
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

Loop detection in assembly is quadratic in path length.

Not in [tests/upstream_fixes.patch](tests/upstream_fixes.patch).

**Rust:** constant time per step.

## Order that varies in Pilon 1.24

### PILON-B058: The order of reassembly rows in `Pilon.bed` varies
- Type: nondeterminism
- Effect: cosmetic
- Trigger: option
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: GenomeRegion.scala:447, reassemblyFixes
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

The order of reassembly rows in `Pilon.bed` varies. Pilon iterates over a hash table keyed by string or object
identity.

**Rust:** they keep discovery order.

### PILON-B059: With more than four equally good gap closures, the choice varies
- Type: nondeterminism
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: GapFiller.scala:162, breakJoins; :328, closeCircle
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

With more than four equally good gap closures, which one is used varies. Pilon iterates over a hash table
keyed by string or object identity.

**Rust:** the first one found wins.

### PILON-B060: The order of some log lines varies
- Type: nondeterminism
- Effect: cosmetic
- Trigger: default
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: Pilon.scala:57, 269-272, fixList; GenomeFile.scala:181, coverageSummary
- Upstream: found in 3d36fdca76d2; latest checked: 3d36fdca76d2 (2026-12-29); reported: unknown
- Port: fixed

The order of modes in the `Fixing` line and of the coverage lines varies. Pilon iterates over a hash table
keyed by string or object identity.

**Rust:** the `Fixing` line keeps the order in which modes were enabled. Coverage lines are sorted by read
type.
