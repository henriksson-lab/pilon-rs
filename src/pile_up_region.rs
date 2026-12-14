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
    pile_up::PileUp,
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

    pub fn remove(&mut self, locus: i32, pair: bool) {
        if self.region.in_region(locus) && !pair {
            self.pileups[self.region.index(locus)].bad_pair -= 1;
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
            (a_start, a_start + insert)
        } else {
            (a_start.min(a_end), a_start.max(a_end))
        };
        let size = end - start;
        if self.region.in_region(start) {
            let pileup = &mut self.pileups[self.region.index(start)];
            pileup.phys_cov += 1;
            pileup.insert_size += size;
        } else if self.region.before_region(start) && !self.region.before_region(end) {
            self.phys_cov_start += 1;
            self.insert_size_start += size;
        }
        if self.region.in_region(end) {
            let pileup = &mut self.pileups[self.region.index(end)];
            pileup.phys_cov -= 1;
            pileup.insert_size -= size;
        }
        size
    }

    pub fn compute_phys_cov(&mut self) {
        let mut physical = self.phys_cov_start;
        let mut insert = self.insert_size_start;
        for pileup in &mut self.pileups {
            physical += pileup.phys_cov;
            insert += pileup.insert_size;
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

    pub(crate) fn add_pileup_read(
        &mut self,
        read: PileupRead<'_>,
        reference: &[u8],
        long_read: ReadType,
        config: &Config,
    ) -> i32 {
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
        let clipped: usize = read
            .cigar
            .iter()
            .filter(|op| op.kind() == Kind::SoftClip)
            .map(|op| op.len())
            .sum();
        let adj_mq = round_div(read.mapq * (length as i64 - clipped as i64), length as i64);
        let indel_mq = if long_read == ReadType::Short {
            adj_mq
        } else {
            adj_mq.min(8)
        };
        let mut read_offset = 0;
        let mut ref_offset = 0;
        for op in read.cigar {
            let len = op.len();
            let locus = read.start + ref_offset;
            match op.kind() {
                Kind::Insertion
                    if valid && trusted(read_offset) && len > 0 && self.region.in_region(locus) =>
                {
                    let mut insertion = read.bases[read_offset..read_offset + len].to_vec();
                    let mut place = locus;
                    while place > 1 && reference.get((place - 2) as usize) == insertion.last() {
                        place -= 1;
                        insertion.rotate_right(1);
                    }
                    if self.region.in_region(place)
                        && (long_read == ReadType::Short || homo_run(reference, place as usize) < 4)
                    {
                        self.pileups[self.region.index(place)].add_insertion(
                            insertion,
                            quality(read_offset),
                            indel_mq,
                        );
                    }
                }
                Kind::Deletion
                    if valid
                        && trusted(read_offset)
                        && self.region.in_region(locus)
                        && self.region.in_region(locus + len as i32 - 1) =>
                {
                    let mut place = locus;
                    let mut pos = read_offset;
                    while place > 1
                        && pos > 0
                        && reference[(place - 2) as usize] == reference[(place - 2) as usize + len]
                    {
                        place -= 1;
                        pos -= 1;
                        if trusted(pos) && self.region.in_region(place) {
                            self.remove(place, valid);
                            self.add(
                                place + len as i32,
                                read.bases[pos],
                                quality(pos),
                                adj_mq,
                                valid,
                                config.options.minqual,
                            );
                        }
                    }
                    if self.region.in_region(place) {
                        let index = self.region.index(place);
                        if long_read == ReadType::Short
                            || (homo_run(reference, index) < 4
                                && (long_read != ReadType::Nanopore
                                    || !nanopore_exclude(reference, index, self.region.size())))
                        {
                            let start = (place - 1) as usize;
                            self.pileups[index].add_deletion(
                                reference[start..start + len].to_vec(),
                                quality(read_offset),
                                indel_mq,
                            );
                        }
                    }
                }
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for i in 0..len {
                        let offset = read_offset + i;
                        let place = locus + i as i32;
                        if trusted(offset) && self.region.in_region(place) {
                            let index = self.region.index(place);
                            let qual = if long_read == ReadType::Nanopore
                                && nanopore_exclude(reference, index, self.region.size())
                            {
                                0
                            } else {
                                quality(offset)
                            };
                            self.add(
                                place,
                                read.bases[offset],
                                qual,
                                adj_mq,
                                valid,
                                config.options.minqual,
                            );
                        }
                    }
                }
                Kind::SoftClip if len > 0 => {
                    let start = if read_offset == 0 {
                        locus - len as i32
                    } else {
                        locus
                    };
                    let end = start + len as i32 - 1;
                    for place in [start, end] {
                        if self.region.in_region(place) {
                            self.pileups[self.region.index(place)].clips += 1;
                        }
                    }
                    for i in 0..len {
                        let offset = read_offset + i;
                        self.add(
                            start + i as i32,
                            read.bases[offset],
                            quality(offset),
                            adj_mq,
                            false,
                            config.options.minqual,
                        );
                    }
                }
                _ => {}
            }
            if op.kind().consumes_read() {
                read_offset += len;
            }
            if op.kind().consumes_reference() {
                ref_offset += len as i32;
            }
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

pub fn homo_run(bases: &[u8], start: usize) -> usize {
    bases.get(start..).map_or(0, |tail| {
        tail.iter().take_while(|base| **base == tail[0]).count()
    })
}

pub fn nanopore_exclude(bases: &[u8], index: usize, region_size: usize) -> bool {
    index >= 2
        && index + 2 < region_size
        && bases[index - 2..index] == *b"CC"
        && bases[index + 1..index + 3] == *b"GG"
}
