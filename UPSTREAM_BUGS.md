# Bugs in Pilon 1.24 that this port does not reproduce

Output differs from Pilon 1.24 (`3d36fdc`) where these apply.
[`tests/upstream_fixes.patch`](tests/upstream_fixes.patch) makes the same corrections in
the Scala source, except where noted. With it, both programs write identical files.

## Changes to the polished sequence

| Pilon 1.24 | Here | Scala source |
| --- | --- | --- |
| An indel beside a gap fill or local reassembly is corrected twice when the reassembled sequence already contains it. | It is applied once. In the VCF its record has the `Del` filter. | `GenomeRegion.identifyAndFixIssues` |
| A path that runs on into the opposite anchor is written along with that anchor, which duplicates sequence beside the Ns. | The path ends where it first repeats that anchor. If both sides cross, the gap is closed when they agree on its content, and otherwise left as it is. | `GapFiller.assembleAcrossBreak` |
| Bases missing between two nearby gaps or breaks are added by both reassemblies. Doubled bases there are removed by both. | The two fixes are joined and make the change once. | `GenomeRegion.identifyAndFixIssues` |
| `--gapmargin` counts replaced bases beside a gap as growth. | Only the change in length counts. | `GapFiller.assembleAcrossBreak` |
| A wrong base directly after an insertion is reported in the VCF but not corrected. | Both are corrected. | `GenomeRegion.identifyAndFixIssues` |
| Reassembly cannot restore a base that was changed as a SNP. | The reassembled base wins. | `GapFiller.trimPatch` |
| A gap fix can displace one of the two fixes that close a circle. | Closing the circle takes precedence. | `GenomeRegion.fixFixList` |
| A deletion that is not left-aligned in a repeat keeps the bases it slides over as evidence against it, so it looks heterozygous and is not fixed. | The bases move to the far side of the deletion. | `PileUpRegion.remove`, `addRead` |
| An indel that slides over the start of a chunk or target crashes Pilon. A deletion across a chunk boundary is ignored. | Indels are left-aligned first. Each region deletes the part inside it, judged by the length of the whole deletion. | `PileUpRegion.addRead` |
| When long reads are used together with short ones, their indels in runs of four or more equal bases are ignored, but the same reads still count as evidence against an indel. The same goes for deletions from Nanopore reads at the center of CCNGG. A missing or extra base in the draft is then often left. | Long reads count neither for nor against an indel there. | `PileUp.insPct`, `PileUp.delPct` |
| With `--nanopore`, a read with an indel at the center of CCNGG, where bases get quality 0, makes the VCF report a confident `A` whatever the reads say. | The call follows the number of reads for each base. | `PileUp.BaseCall` |
| Two paths that meet inside a gap, but overlap by 2K bases or fewer, are both written in full, which repeats the shared bases on both sides of the Ns. This also happens when one of them is the draft itself. | Shared bases are written once if there are at least 12, also if the draft has an indel there that is corrected later. | `GapFiller.assembleAcrossBreak` |
| If indels are not being fixed, the VCF reports an indel as passing although a reassembly already includes it. | It gets the `Del` filter, as when indels are fixed. | `GenomeRegion.resolveFixes` |
| With `--nanopore` or `--pacbio`, the homopolymer and CCNGG filters look at the wrong bases in regions that do not start at base 1. For insertions, the homopolymer filter is one base off everywhere. | The filters use contig positions. | `PileUpRegion.addRead` |
| When paths diverge inside an anchor next to a gap or break, a partial fill replaces the rest of the anchor with Ns. | The anchor is kept. | `GapFiller.assembleAcrossBreak` |
| Closing a circle can drop an indel in a repeat that spans the cut. (Pilon crashes in most such cases.) | The indel is placed after the cut. | `GenomeRegion.identifyAndFixIssues` |
| Closing a circle leaves one base of the overlap. Contigs whose ends meet exactly crash Pilon, as does closing part of a contig. | The circle is exact. Closure is tried on whole contigs only, and gives up when the replaced ends would overlap. | `GapFiller.closeCircle` |
| Lower-case reference bases never equal read bases, so indels in them are not left-aligned. | Calling ignores case. Unchanged bases keep their case. | `GenomeRegion.contigBases` |
| `reverseComplement` leaves ambiguity codes as they are. | They are complemented. | `Bases.complement` |
| Squared insert sizes above 46340 overflow, which inflates the deviation and the flanks searched for reads. | 64-bit arithmetic. | `InsertSizeStats.add` |
| `--fix circles` without another correction mode logs a closure but does not apply it. | It is applied and written. | `GenomeFile.processRegions` |
| Long-read motif exclusion does not see bases past the edge of a chunk or target. | It uses the whole contig. | `GenomeRegion.excludeMotifs` |
| A piece between two long gaps near the end of a contig, chunk or target is deleted, because the Ns on both sides count as an overlap. | An overlap needs enough bases. | `GapFiller.properOverlap` |

## Reports and tracks only

| Pilon 1.24 | Here | Scala source |
| --- | --- | --- |
| A SNP at the place of a reassembled insertion is fixed but missing from `.changes`. | Both are listed, the insertion first. | `GenomeRegion.fixFixList` |
| The VCF omits indels at the first base of a chunk or target. A fix there stops the run after polishing. | The preceding base is the anchor. At base 1 it is the following base, as the VCF specification asks. | `Vcf.writeRecord`, `writeFixRecord` |
| With `--targets`, `##contig` gives the target's length, once per target. | The contig's length, once. | `GenomeFile.processRegions` |
| When the base after an N is deleted, the VCF gives `.` as the alternate allele. | It gives `N`, the base that is left. | `Vcf.writeRecord` |
| The allele fraction of an insertion in the VCF can exceed 1. | It is at most 1. | `Vcf.writeRecord` |
| Evidence sums in the VCF are cut to 32 bits. | 64 bits. | `Vcf.writeRecord` |
| `GC.wig` is one base off, and its last base is always 0. | Correct positions. | `GenomeRegion.computeGc` |
| `CopyNumber.wig` starts with about 100 values of -1. The first base counts in every window. | The nearest full window is used. | `GenomeRegion.smooth` |
| An insertion or deletion at an N is reported but not applied. | It is not reported. | `Vcf.writeRecord` |
| Bases that closing a circle adds after the last base are missing from the VCF. | They are written after the last position. | `GenomeRegion.writeVcf` |
| Clipping counts wrap at 32768, mapping qualities at 128, and positions derived from template lengths near 2^31. | Wider types. | `GenomeRegion.postProcess` |
| A clip of one base counts twice. | It counts once. | `PileUpRegion.addRead` |
| Unmapped, unpaired reads that have a position add coverage. | They are only counted as reads. | `PileUpRegion.addRead` |
| The logged median is the middle value of unsorted data. | The median. | `NormalDistribution.median` |
| `LinkCluster.nearEnd` counts every negative coordinate as near an end. Only the unused scaffold analysis calls it, and it is not in the patch. | The distance to the end is checked. | `Scaffold.scala` |
| Numbers follow the locale of the JVM, such as `AF=0,50`. | Always a decimal point. | `Vcf`, logs |

## Crashes, hangs and slow paths

| Pilon 1.24 | Here |
| --- | --- |
| Reads with a soft clip and no stored sequence crash it. | They are accepted. |
| Reads without a name count as one read when circles are searched for, which gives false candidates. | They are ignored there. |
| Empty contigs, and contigs missing from the BAM header, crash it (not in the patch). | They pass through unchanged. |
| CSI indexes crash it, or make it miss reads when their bins are not of the default size (not in the patch). | They work with any bin size. |
| Unpaired reads in a `--frags` BAM can crash gap filling (not in the patch). | They are accepted. |
| `--dumpreads` crashes it if a read has no read group, or if a contig name contains `/` (not in the patch). | Both work. A `/` becomes `_` in the file name. |
| Circle length estimates that never cluster loop forever (not in the patch). | The median estimate is used. |
| Reads with huge CIGAR operations take time for every position, even outside the region (not in the patch). | Only positions inside the region count. |
| Long-read filtering is quadratic in the length of a run of Ns. | Constant time per base. |
| Loop detection in assembly is quadratic in path length (not in the patch). | Constant time per step. |

## Order that varies in Pilon 1.24

Pilon iterates over hash tables keyed by string or object identity. The port uses a fixed order:

- Reassembly rows in `Pilon.bed` keep discovery order.
- With more than four equally good gap closures, the first one found wins.
- The `Fixing` line keeps the order in which modes were enabled. Coverage lines are sorted by read type.
