// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Utils.scala (2026-12-13).

use std::{
    fs::File,
    io::{self, BufWriter},
    path::Path,
};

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

/// Format like Java's `%.Nf`: round the shortest decimal representation half up.
pub fn java_fixed(value: f64, decimals: usize) -> String {
    let text = value.abs().to_string();
    if !value.is_finite() {
        return value.to_string();
    }
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let mut digits: Vec<u8> = whole.bytes().chain(fraction.bytes()).collect();
    let keep = whole.len() + decimals;
    let round_up = digits.get(keep).is_some_and(|&digit| digit >= b'5');
    digits.resize(keep, b'0');
    if round_up {
        match digits.iter().rposition(|&digit| digit != b'9') {
            Some(last) => {
                digits[last] += 1;
                digits[last + 1..].fill(b'0');
            }
            None => {
                digits.fill(b'0');
                digits.insert(0, b'1');
            }
        }
    }
    let point = digits.len() - decimals;
    let mut out = String::from(if value < 0.0 { "-" } else { "" });
    out.extend(digits[..point].iter().map(|&digit| char::from(digit)));
    if decimals > 0 {
        out.push('.');
        out.extend(digits[point..].iter().map(|&digit| char::from(digit)));
    }
    out
}

/// Add the name of a file to an error.
pub(crate) fn in_file(path: impl AsRef<Path>) -> impl FnOnce(io::Error) -> io::Error {
    move |error| {
        io::Error::new(
            error.kind(),
            format!("{}: {error}", path.as_ref().display()),
        )
    }
}

pub(crate) fn create_file(path: impl AsRef<Path>) -> io::Result<BufWriter<File>> {
    let file = File::create(&path).map_err(in_file(path))?;
    Ok(BufWriter::new(file))
}

#[cfg(test)]
mod tests {
    use super::java_fixed;

    #[test]
    fn fixed_point_rounds_like_java() {
        for (value, decimals, expected) in [
            (96.975, 2, "96.98"),
            (0.5, 0, "1"),
            (200.5, 0, "201"),
            (99.995, 2, "100.00"),
            (999.9, 0, "1000"),
            (0.004, 2, "0.00"),
            (3.0, 2, "3.00"),
            (-1.25, 1, "-1.3"),
        ] {
            assert_eq!(java_fixed(value, decimals), expected);
        }
    }
}
