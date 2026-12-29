// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 PileUpRegion.scala (2026-12-13).

use std::{
    io::{self, Write},
    ops::Index,
};

use noodles::sam::alignment::record::cigar::op::Kind;

use crate::{
    alignment_batch::PileupRead,
    bam_file::{Alignment, ReadType},
    pile_up::{Deletion, PileUp},
    pilon::Config,
    region::Region,
    utils::round_div,
};

pub struct PileUpRegion {
    pub region: Region,
    pub pileups: Vec<PileUp>,
    pub base_count: i64,
    pub read_count: i64,
    pub trusted_flank: usize,
    phys_cov_start: i32,
    insert_size_start: i32,
    /// Start, length and presence of an N in the deletion seen last.
    last_deletion: Option<(usize, usize, bool)>,
}

impl PileUpRegion {
    pub fn new(region: Region, trusted_flank: usize) -> Self {
        let pileups = vec![PileUp::default(); region.size()];
        Self {
            region,
            pileups,
            base_count: 0,
            read_count: 0,
            trusted_flank,
            phys_cov_start: 0,
            insert_size_start: 0,
            last_deletion: None,
        }
    }

    pub fn coverage(&self) -> i64 {
        round_div(self.base_count, self.region.size() as i64)
    }

    pub fn add(&mut self, locus: i32, base: u8, qual: i64, mq: i64, pair: bool, min_qual: i64) {
        if self.region.in_region(locus) {
            let pileup = &mut self.pileups[self.region.index(locus)];
            if pair {
                pileup.add(base, qual, mq, min_qual);
                self.base_count += 1;
            } else {
                pileup.bad_pair += 1;
            }
        }
    }

    pub fn remove(&mut self, locus: i32, base: u8, qual: i64, mq: i64, pair: bool, min_qual: i64) {
        if self.region.in_region(locus) {
            let pileup = &mut self.pileups[self.region.index(locus)];
            if pair {
                // Bases below the threshold were counted but never added.
                if qual >= min_qual {
                    pileup.remove(base, qual, mq);
                }
                self.base_count -= 1;
            } else {
                pileup.bad_pair -= 1;
            }
        }
    }

    fn add_silent(&mut self, locus: i32, base: u8, mq: i64, sign: i32, (ins, del): (bool, bool)) {
        if (ins || del) && self.region.in_region(locus) {
            let pileup = &mut self.pileups[self.region.index(locus)];
            if ins {
                pileup.silent_ins.add(base, mq, sign);
            }
            if del {
                pileup.silent_del.add(base, mq, sign);
            }
        }
    }

    pub fn phys_cov_incr(
        &mut self,
        a_start: i32,
        a_end: i32,
        insert: i32,
        paired: bool,
        valid: bool,
    ) -> i32 {
        if !valid || (paired && insert <= 0) {
            return 0;
        }
        let (start, end) = if paired {
            (a_start, a_start.saturating_add(insert))
        } else {
            (a_start.min(a_end), a_start.max(a_end))
        };
        let size = end.wrapping_sub(start);
        if self.region.in_region(start) {
            let pileup = &mut self.pileups[self.region.index(start)];
            pileup.phys_cov += 1;
            pileup.insert_size = pileup.insert_size.wrapping_add(size);
        } else if self.region.before_region(start) && !self.region.before_region(end) {
            self.phys_cov_start += 1;
            self.insert_size_start = self.insert_size_start.wrapping_add(size);
        }
        if self.region.in_region(end) {
            let pileup = &mut self.pileups[self.region.index(end)];
            pileup.phys_cov -= 1;
            pileup.insert_size = pileup.insert_size.wrapping_sub(size);
        }
        size
    }

    pub fn compute_phys_cov(&mut self) {
        let mut physical = self.phys_cov_start;
        let mut insert = self.insert_size_start;
        for pileup in &mut self.pileups {
            physical += pileup.phys_cov;
            insert = insert.wrapping_add(pileup.insert_size);
            pileup.phys_cov = physical;
            pileup.insert_size = if physical > 0 {
                insert / physical
            } else {
                insert
            };
        }
    }

    pub fn add_read(
        &mut self,
        read: &Alignment,
        reference: &[u8],
        long_read: ReadType,
        config: &Config,
    ) -> i32 {
        self.add_pileup_read(
            PileupRead {
                flags: read.flags,
                start: read.start,
                end: read.end,
                insert: read.insert,
                mapq: read.mapq,
                same_reference: read.reference == read.mate_reference,
                cigar: &read.cigar,
                bases: &read.bases,
                qualities: &read.qualities,
            },
            reference,
            long_read,
            config,
        )
    }

    /// Add a read's evidence. The reference is the whole contig in upper case.
    pub(crate) fn add_pileup_read(
        &mut self,
        read: PileupRead<'_>,
        reference: &[u8],
        long_read: ReadType,
        config: &Config,
    ) -> i32 {
        if read.flags.is_unmapped() {
            self.read_count += 1;
            return 0;
        }
        let length = read.bases.len();
        let paired = read.flags.is_segmented();
        let valid = read.mapq >= config.options.minmq
            && (!paired || (read.flags.is_properly_segmented() && read.same_reference));
        let flank = self.trusted_flank;
        let trusted = |offset: usize| offset >= flank && offset < length.saturating_sub(flank);
        let quality = |offset: usize| {
            read.qualities
                .get(offset)
                .map_or(i64::from(config.options.defaultqual), |&q| {
                    i64::from(q as i8)
                })
        };
        // Nanopore reads are unreliable at the center of CCNGG.
        let base_quality = |place: i32, offset: usize| {
            if long_read == ReadType::Nanopore && nanopore_exclude(reference, place as usize - 1) {
                0
            } else {
                quality(offset)
            }
        };
        let min_qual = config.options.minqual;
        let clipped: usize = read
            .cigar
            .iter()
            .filter(|op| op.kind() == Kind::SoftClip)
            .fold(0, |sum, op| op.len().saturating_add(sum));
        let adj_mq = round_div(read.mapq * (length as i64 - clipped as i64), length as i64);
        let indel_mq = if long_read == ReadType::Short {
            adj_mq
        } else {
            adj_mq.min(8)
        };
        // Whether insertions and deletions are ignored at a place: long reads are
        // unreliable at homopolymers, and Nanopore reads also at the motif.
        let ignored = |index: usize| match long_read {
            ReadType::Short => (false, false),
            _ if long_homo_run(reference, index) => (true, true),
            ReadType::Nanopore => (false, nanopore_exclude(reference, index)),
            ReadType::Pacbio => (false, false),
        };
        let mut read_offset = 0;
        let mut ref_offset = 0;
        // Bases aligned directly before the current operation.
        let mut match_run = 0;
        for op in read.cigar {
            let len = op.len();
            let locus = read.start.wrapping_add(ref_offset);
            match op.kind() {
                // Indels move to their leftmost position before they are assigned to a
                // region, so neighboring regions agree on which of them owns an event.
                Kind::Insertion if valid && trusted(read_offset) && len > 0 => {
                    if let Some(inserted) = read.bases.get(read_offset..read_offset + len) {
                        let mut place = locus;
                        let mut shift = 0;
                        while place > 1
                            && reference.get(place as usize - 2) == Some(&inserted[len - 1 - shift])
                        {
                            place -= 1;
                            shift = (shift + 1) % len;
                        }
                        if self.region.in_region(place) && !ignored(place as usize - 1).0 {
                            let mut insertion = inserted.to_vec();
                            insertion.rotate_right(shift);
                            self.pileups[self.region.index(place)].add_insertion(
                                insertion,
                                quality(read_offset),
                                indel_mq,
                            );
                        }
                    }
                }
                Kind::Deletion
                    if valid
                        && trusted(read_offset)
                        && len > 0
                        && locus > 0
                        && locus as usize - 1 + len <= reference.len() =>
                {
                    let floor = read_offset - match_run;
                    let mut place = locus;
                    let mut pos = read_offset;
                    while place > 1
                        && pos > 0
                        && reference[place as usize - 2] == reference[place as usize - 2 + len]
                    {
                        place -= 1;
                        pos -= 1;
                        // The base before the deletion moves to its far side.
                        if pos >= floor && trusted(pos) {
                            let target = place + len as i32;
                            let base = read.bases[pos];
                            let old = base_quality(place, pos);
                            self.remove(place, base, old, adj_mq, valid, min_qual);
                            if old >= min_qual {
                                let silent = ignored(place as usize - 1);
                                self.add_silent(place, base, adj_mq, -1, silent);
                            }
                            let new = base_quality(target, pos);
                            self.add(target, base, new, adj_mq, valid, min_qual);
                            if new >= min_qual {
                                let silent = ignored(target as usize - 1);
                                self.add_silent(target, base, adj_mq, 1, silent);
                            }
                        }
                    }
                    let start = place as usize - 1;
                    if !ignored(start).1 {
                        // Each region deletes the part that lies inside it.
                        let first = place.max(self.region.start);
                        let last = (place + len as i32 - 1).min(self.region.stop);
                        if first <= last {
                            // Reads tend to repeat the same deletion.
                            let has_n = match self.last_deletion {
                                Some((at, length, has_n)) if (at, length) == (start, len) => has_n,
                                _ => reference[start..start + len].contains(&b'N'),
                            };
                            self.last_deletion = Some((start, len, has_n));
                            let event = Deletion {
                                before: (first - place) as usize,
                                bases: reference[first as usize - 1..last as usize].to_vec(),
                                after: (place + len as i32 - 1 - last) as usize,
                                has_n,
                            };
                            self.pileups[self.region.index(first)].add_deletion(
                                event,
                                quality(read_offset),
                                indel_mq,
                            );
                        }
                    }
                }
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    // Only the trusted part of the read that lies inside the region.
                    let before = i64::from(self.region.start) - i64::from(locus);
                    let inside = i64::from(self.region.stop) - i64::from(locus) + 1;
                    let first = flank
                        .saturating_sub(read_offset)
                        .max(before.max(0) as usize);
                    let last = len
                        .min(length.saturating_sub(flank).saturating_sub(read_offset))
                        .min(inside.max(0) as usize);
                    for i in first..last {
                        let offset = read_offset + i;
                        let place = locus + i as i32;
                        let base = read.bases[offset];
                        let qual = base_quality(place, offset);
                        self.add(place, base, qual, adj_mq, valid, min_qual);
                        if long_read != ReadType::Short && valid && qual >= min_qual {
                            let silent = ignored(place as usize - 1);
                            self.add_silent(place, base, adj_mq, 1, silent);
                        }
                    }
                }
                Kind::SoftClip if len > 0 => {
                    let start = if read_offset == 0 {
                        locus.saturating_sub(len as i32)
                    } else {
                        locus
                    };
                    let end = start.saturating_add(len as i32 - 1);
                    for place in start.max(self.region.start)..=end.min(self.region.stop) {
                        let pileup = &mut self.pileups[self.region.index(place)];
                        pileup.bad_pair += 1;
                        pileup.clips += i32::from(place == start || place == end);
                    }
                }
                _ => {}
            }
            if op.kind().consumes_read() {
                read_offset = read_offset.saturating_add(len);
            }
            if op.kind().consumes_reference() {
                ref_offset = ref_offset.wrapping_add(len as i32);
            }
            match_run = match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    match_run.saturating_add(len)
                }
                _ => 0,
            };
        }
        self.read_count += 1;
        self.phys_cov_incr(read.start, read.end, read.insert, paired, valid)
    }

    pub fn post_process(&mut self) {
        self.compute_phys_cov();
    }

    pub fn dump(&self, out: &mut impl Write, old_indel: bool) -> io::Result<()> {
        for (i, pileup) in self.pileups.iter().enumerate() {
            writeln!(
                out,
                "{}: {}",
                self.region.locus(i),
                pileup.describe(old_indel)
            )?;
        }
        Ok(())
    }
    pub fn mean_read_length(&self) -> i64 {
        self.base_count.checked_div(self.read_count).unwrap_or(0)
    }
}

impl Index<usize> for PileUpRegion {
    type Output = PileUp;

    fn index(&self, index: usize) -> &Self::Output {
        &self.pileups[index]
    }
}

/// Whether at least four equal bases start here. Longer runs need no exact length.
pub fn long_homo_run(bases: &[u8], start: usize) -> bool {
    bases
        .get(start..)
        .and_then(|tail| tail.first_chunk::<4>())
        .is_some_and(|run| run.iter().all(|&base| base == run[0]))
}

/// Whether this is the center of CCNGG in an upper-case contig.
pub fn nanopore_exclude(bases: &[u8], index: usize) -> bool {
    index >= 2
        && bases
            .get(index - 2..index + 3)
            .is_some_and(|motif| motif[..2] == *b"CC" && motif[3..] == *b"GG")
}
