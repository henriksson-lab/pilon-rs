// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 NormalDistribution.scala (2026-12-13).

use std::fmt;

#[derive(Clone, Debug)]
pub struct NormalDistribution {
    pub mean: f64,
    pub median: f64,
    pub moments: Vec<f64>,
    n: usize,
}

impl NormalDistribution {
    pub fn new<T: Copy + Into<f64>>(values: &[T], n_moments: usize) -> Self {
        assert!(!values.is_empty() && n_moments > 1);
        let n = values.len();
        let value = |i: usize| values[i].into();
        let mean = values.iter().map(|&v| v.into()).sum::<f64>() / n as f64;
        // The Scala implementation obtains its middle values from the original sample.
        let median = if n.is_multiple_of(2) {
            (value(n / 2) + value(n / 2 - 1)) / 2.0
        } else {
            value(n / 2)
        };
        let mut moments = vec![mean];
        for order in 2..=n_moments {
            let sum: f64 = values
                .iter()
                .map(|&v| (v.into() - mean).powi(order as i32))
                .sum();
            moments.push((sum / n as f64).powf(1.0 / order as f64));
        }
        Self {
            mean,
            median,
            moments,
            n,
        }
    }

    pub fn to_sigma(&self, value: f64) -> f64 {
        (value - self.moments[0]) / self.moments[1]
    }

    pub fn to_sigma_10x(&self, value: f64) -> i32 {
        ((self.to_sigma(value) * 10.0 + 0.5).floor() as i64) as i32
    }

    pub fn from_sigma(&self, sigma: f64) -> f64 {
        self.moments[0] + sigma * self.moments[1]
    }
}

impl fmt::Display for NormalDistribution {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            out,
            "<moments: n={},moments={}>",
            self.n,
            self.moments
                .iter()
                .map(f64::to_string)
                .collect::<Vec<_>>()
                .join(",")
        )
    }
}
