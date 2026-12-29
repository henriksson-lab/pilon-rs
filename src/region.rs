// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Region.scala (2026-12-13).

use std::fmt;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Region {
    pub name: String,
    pub start: i32,
    pub stop: i32,
}

impl Region {
    pub fn new(name: impl Into<String>, start: i32, stop: i32) -> Self {
        Self {
            name: name.into(),
            start,
            stop,
        }
    }

    pub fn in_region(&self, locus: i32) -> bool {
        (self.start..=self.stop).contains(&locus)
    }

    pub fn before_region(&self, locus: i32) -> bool {
        locus < self.start
    }
    pub fn after_region(&self, locus: i32) -> bool {
        locus > self.stop
    }
    pub fn index(&self, locus: i32) -> usize {
        (locus - self.start) as usize
    }
    pub fn locus(&self, index: usize) -> i32 {
        self.start + index as i32
    }
    pub fn size(&self) -> usize {
        (i64::from(self.stop) + 1 - i64::from(self.start)).max(0) as usize
    }
    pub fn midpoint(&self) -> i32 {
        (i64::from(self.start) + (i64::from(self.stop) - i64::from(self.start)) / 2) as i32
    }

    pub fn overlaps(&self, other: &Self) -> bool {
        other.start <= self.stop && other.stop >= self.start && other.name == self.name
    }

    pub fn contains(&self, other: &Self) -> bool {
        other.start >= self.start && other.stop <= self.stop && other.name == self.name
    }

    pub fn near(&self, other: &Self, distance: i32) -> bool {
        other.name == self.name
            && (self.overlaps(other)
                || (other.stop - self.start).abs() <= distance
                || (other.start - self.stop).abs() <= distance)
    }

    pub fn near_any(&self, others: &[Self], distance: i32) -> bool {
        others.iter().any(|other| other.near(self, distance))
    }
}

impl fmt::Display for Region {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}:{}", self.name, self.start)?;
        if self.size() >= 2 {
            write!(out, "-{}", self.stop)?;
        }
        Ok(())
    }
}
