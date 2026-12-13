// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Utils.scala (2026-12-13).

pub fn round_div(n: i64, d: i64) -> i64 {
    if d > 0 {
        (n + d / 2) / d
    } else {
        0
    }
}

pub fn pct(n: i64, d: i64) -> i64 {
    round_div(100 * n, d)
}
