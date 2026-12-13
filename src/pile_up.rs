// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 PileUp.scala (2026-12-13).

use std::{collections::BTreeMap, fmt};

use crate::{
    base_sum::BaseSum,
    bases,
    pilon::MIN_MIN_DEPTH,
    utils::{pct, round_div},
};

#[derive(Clone, Debug, Default)]
pub struct PileUp {
    pub base_count: BaseSum,
    pub qual_sum: BaseSum,
    pub mq_sum: i64,
    pub q_sum: i64,
    pub phys_cov: i32,
    pub insert_size: i32,
    pub bad_pair: i32,
    pub deletions: i64,
    pub del_qual: i64,
    pub insertions: i64,
    pub ins_qual: i64,
    pub clips: i32,
    pub insertion_list: Vec<Vec<u8>>,
    pub deletion_list: Vec<Vec<u8>>,
}

impl PileUp {
    pub fn base_index(base: u8) -> Option<usize> {
        bases::to_index(base)
    }

    pub fn index_base(index: usize) -> u8 {
        b"ACGT"[index]
    }

    pub fn count(&self) -> i64 {
        self.base_count.sum()
    }
    pub fn depth(&self) -> i64 {
        self.count() + self.deletions
    }
    pub fn weighted_mq(&self) -> i64 {
        round_div(self.qual_sum.sum(), self.q_sum)
    }
    pub fn weighted_qual(&self) -> i64 {
        round_div(self.qual_sum.sum(), self.mq_sum)
    }

    pub fn mean_qual(&self) -> i64 {
        round_div(
            self.qual_sum.sum(),
            round_div(self.mq_sum * self.count(), self.depth()),
        )
    }

    pub fn mean_mq(&self) -> i64 {
        round_div(self.mq_sum - self.depth(), self.depth())
    }

    pub fn add(&mut self, base: u8, qual: i64, mq: i64, min_qual: i64) {
        if let Some(index) = Self::base_index(base).filter(|_| qual >= min_qual) {
            self.base_count.add(index, 1);
            self.qual_sum.add(index, qual * (mq + 1));
            self.mq_sum += mq + 1;
            self.q_sum += qual;
        }
    }

    pub fn remove(&mut self, base: u8, qual: i64, mq: i64) {
        if let Some(index) = Self::base_index(base) {
            self.base_count.remove(index, 1);
            self.qual_sum.remove(index, qual * (mq + 1));
            self.mq_sum -= mq + 1;
            self.q_sum -= qual;
        }
    }

    pub fn add_insertion(&mut self, insertion: Vec<u8>, qual: i64, mq: i64) {
        self.ins_qual += mq + 1;
        self.q_sum += qual;
        self.insertion_list.push(insertion);
        self.insertions += 1;
    }

    pub fn add_deletion(&mut self, deletion: Vec<u8>, qual: i64, mq: i64) {
        self.mq_sum += mq + 1;
        self.del_qual += mq + 1;
        self.q_sum += qual;
        self.deletion_list.push(deletion);
        self.deletions += 1;
    }

    pub fn total_q_sum(&self) -> i64 {
        self.qual_sum.sum() + self.ins_qual + self.del_qual
    }
    pub fn ins_pct(&self) -> i64 {
        pct(self.ins_qual, self.mq_sum).max(pct(self.insertions, self.count()))
    }
    pub fn del_pct(&self) -> i64 {
        pct(self.del_qual, self.mq_sum).max(pct(self.deletions, self.depth()))
    }
    pub fn qual_pct(&self) -> i64 {
        let (_, max, total) = self.qual_sum.max_base();
        pct(max, total)
    }
    pub fn clip_pct(&self) -> i64 {
        pct(i64::from(self.clips), self.depth())
    }

    pub fn base_call(&self, old_indel: bool) -> BaseCall<'_> {
        let n = self.count();
        let [base_index, alt_base_index, ..] = if self.q_sum > 0 {
            self.qual_sum.order()
        } else {
            self.base_count.order()
        };
        let base = if n > 0 {
            Self::index_base(base_index)
        } else {
            b'N'
        };
        let base_sum = self.qual_sum.sums[base_index];
        let alt_base = Self::index_base(alt_base_index);
        let alt_base_sum = self.qual_sum.sums[alt_base_index];
        let total = self.qual_sum.sum();
        let homo_score = base_sum - (total - base_sum);
        let half = total / 2;
        let hetero_score = total - (half - base_sum).abs() - (half - alt_base_sum).abs();
        let score = if self.mq_sum > 0 {
            (homo_score - hetero_score).abs() * n / self.mq_sum
        } else {
            0
        };
        let (insertion, homo_insert) = self.insert_call(old_indel);
        let (deletion, homo_indel) = if insertion.is_empty() {
            self.deletion_call(old_indel)
        } else {
            (&[][..], homo_insert)
        };
        BaseCall {
            n,
            base,
            base_sum,
            alt_base,
            alt_base_sum,
            homo: homo_score >= hetero_score,
            score,
            insertion,
            deletion,
            homo_indel,
        }
    }

    pub fn insert_call(&self, old_indel: bool) -> (&[u8], bool) {
        if self.insertions > 2 && self.insertions > self.deletions {
            self.het_indel_call(&self.insertion_list, self.ins_pct(), old_indel)
        } else {
            (b"", true)
        }
    }

    pub fn deletion_call(&self, old_indel: bool) -> (&[u8], bool) {
        if self.deletions > 2 && self.deletions > self.insertions {
            self.het_indel_call(&self.deletion_list, self.del_pct(), old_indel)
        } else {
            (b"", true)
        }
    }

    pub fn describe(&self, old_indel: bool) -> impl fmt::Display + '_ {
        PileUpDescription {
            pileup: self,
            old_indel,
        }
    }

    pub fn indel_call<'a>(&self, list: &'a [Vec<u8>], percent: i64) -> &'a [u8] {
        if self.depth() < MIN_MIN_DEPTH || percent < 33 || list.is_empty() {
            return b"";
        }
        let (event, count) = indel_winner(list);
        if count >= list.len() / 2 && percent >= 50 - event.len() as i64 {
            event
        } else {
            b""
        }
    }

    pub fn het_indel_call<'a>(
        &self,
        list: &'a [Vec<u8>],
        percent: i64,
        old_indel: bool,
    ) -> (&'a [u8], bool) {
        if self.depth() < MIN_MIN_DEPTH || percent < 5 || list.is_empty() {
            return (b"", true);
        }
        let (event, count) = indel_winner(list);
        if count < 2 || count <= list.len() / 2 || event.contains(&b'N') {
            return (b"", true);
        }
        if old_indel {
            return if percent >= 33 && percent >= 50 - event.len() as i64 {
                (event, true)
            } else {
                (b"", true)
            };
        }
        let middle = (45 - event.len() as i64).max(10);
        let low = middle / 2;
        let high = middle + middle - low;
        if percent > high {
            (event, true)
        } else if percent >= low {
            (event, false)
        } else {
            (b"", true)
        }
    }
}

struct PileUpDescription<'a> {
    pileup: &'a PileUp,
    old_indel: bool,
}

impl fmt::Display for PileUpDescription<'_> {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        let pu = self.pileup;
        let call = pu.base_call(self.old_indel);
        write!(output, "<PileUp ")?;
        if call.is_insertion() {
            write!(
                output,
                "bc=i({},{}),cq={}",
                String::from_utf8_lossy(call.insertion),
                call.homo_indel,
                pu.ins_qual / pu.insertions
            )?;
        } else if call.is_deletion() {
            write!(
                output,
                "bc=d({},{}),cq={}",
                String::from_utf8_lossy(call.deletion),
                call.homo_indel,
                pu.del_qual / pu.deletions
            )?;
        } else {
            write!(output, "bc={}", char::from(call.base))?;
            if !call.homo {
                write!(output, "/{}", char::from(call.alt_base))?;
            }
            write!(output, ",cq={}", call.q())?;
        }
        write!(
            output,
            ",b={}/{},c={}/{},i={},d={},q={},mq={},p={},s={},x={}>",
            pu.base_count,
            pu.qual_sum.to_string_pct(),
            pu.depth(),
            pu.depth() + i64::from(pu.bad_pair),
            pu.insertions,
            pu.deletions,
            pu.weighted_qual(),
            pu.weighted_mq(),
            pu.phys_cov,
            pu.insert_size,
            pu.clips,
        )
    }
}

fn indel_winner(events: &[Vec<u8>]) -> (&[u8], usize) {
    let mut counts = BTreeMap::<&[u8], usize>::new();
    for event in events {
        *counts.entry(event).or_default() += 1;
    }
    counts
        .into_iter()
        .max_by_key(|&(_, count)| count)
        .unwrap_or_default()
}

#[derive(Clone, Copy, Debug)]
pub struct BaseCall<'a> {
    pub n: i64,
    pub base: u8,
    pub base_sum: i64,
    pub alt_base: u8,
    pub alt_base_sum: i64,
    pub homo: bool,
    pub score: i64,
    pub insertion: &'a [u8],
    pub deletion: &'a [u8],
    pub homo_indel: bool,
}

impl BaseCall<'_> {
    pub fn is_insertion(&self) -> bool {
        !self.insertion.is_empty()
    }
    pub fn is_deletion(&self) -> bool {
        !self.deletion.is_empty()
    }
    pub fn indel(&self) -> bool {
        self.is_insertion() || self.is_deletion()
    }
    pub fn called(&self) -> bool {
        self.base != b'N' || self.indel()
    }
    pub fn q(&self) -> i64 {
        if self.n > 0 {
            self.score / self.n
        } else {
            0
        }
    }
    pub fn high_confidence(&self) -> bool {
        self.q() >= 10
    }
    pub fn base_match(&self, reference: u8) -> bool {
        reference == self.base
    }
    pub fn iupac_base(&self) -> u8 {
        if self.homo {
            self.base
        } else {
            bases::to_iupac(self.base, self.alt_base)
        }
    }
    pub fn call_string(&self, indel_ok: bool) -> String {
        if indel_ok && self.indel() {
            String::from_utf8_lossy(if self.is_insertion() {
                self.insertion
            } else {
                self.deletion
            })
            .into_owned()
        } else {
            char::from(self.base).to_string()
        }
    }
}
