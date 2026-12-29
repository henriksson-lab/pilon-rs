// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 BaseSum.scala (2026-12-13).

use std::fmt;

#[derive(Clone, Debug, Default)]
pub struct BaseSum {
    pub sums: [i64; 4],
}

impl BaseSum {
    pub fn add(&mut self, base: usize, n: i64) {
        self.sums[base] += n;
    }

    pub fn remove(&mut self, base: usize, n: i64) {
        self.sums[base] -= n;
    }

    pub fn sum(&self) -> i64 {
        self.sums.iter().sum()
    }

    pub fn max_base(&self) -> (usize, i64, i64) {
        let mut best = 0;
        for index in 1..4 {
            if self.sums[index] > self.sums[best] {
                best = index;
            }
        }
        (best, self.sums[best], self.sum())
    }

    pub fn excess_base(&self) -> (usize, i64, i64) {
        let (base, max, total) = self.max_base();
        (base, 2 * max - total, total)
    }

    pub fn order(&self) -> [usize; 4] {
        let mut indices = [0, 1, 2, 3];
        indices.sort_by_key(|&index| std::cmp::Reverse(self.sums[index]));
        indices
    }

    pub fn to_string_pct(&self) -> String {
        // Quality sums can be negative.
        let sum = self.sum();
        let percent = |x: i64| (100 * x + sum / 2).checked_div(sum).unwrap_or(0);
        self.sums.map(|x| percent(x).to_string()).join(",")
    }
}

impl std::ops::Div<i64> for &BaseSum {
    type Output = BaseSum;

    fn div(self, divisor: i64) -> BaseSum {
        BaseSum {
            sums: self.sums.map(|x| x.checked_div(divisor).unwrap_or(0)),
        }
    }
}

impl fmt::Display for BaseSum {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}", self.sums.map(|x| x.to_string()).join(","))
    }
}
