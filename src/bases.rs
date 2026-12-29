// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Bases.scala (2026-12-13).

pub const A: usize = 0;
pub const C: usize = 1;
pub const G: usize = 2;
pub const T: usize = 3;

pub fn to_index(base: u8) -> Option<usize> {
    match base {
        b'A' => Some(A),
        b'C' => Some(C),
        b'G' => Some(G),
        b'T' => Some(T),
        _ => None,
    }
}

pub fn to_base(index: usize) -> u8 {
    b"ACGT".get(index).copied().unwrap_or(b'N')
}

pub fn to_base_pair(_first: usize, _second: usize) -> u8 {
    b'x'
}

pub fn complement(base: u8) -> u8 {
    const FROM: &[u8] = b"ACGTRYKMBVDHacgtrykmbvdh";
    const TO: &[u8] = b"TGCAYRMKVBHDtgcayrmkvbhd";
    // Reads and references are almost entirely plain bases.
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'N' => b'N',
        _ => FROM
            .iter()
            .position(|&code| code == base)
            .map_or(base, |index| TO[index]),
    }
}

pub fn complement_index(index: usize) -> usize {
    index ^ 3
}

pub fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|&base| complement(base))
        .collect()
}

pub fn bit(index: usize) -> u8 {
    1 << index
}

const IUPAC: &[u8; 16] = b"-ACMGRSVTWYHKDBN";

pub fn to_iupac(first: u8, second: u8) -> u8 {
    match (to_index(first), to_index(second)) {
        (Some(a), Some(b)) => IUPAC[usize::from(bit(a) | bit(b))],
        _ => b'N',
    }
}

pub fn base_match(iupac: u8, base: u8) -> bool {
    if iupac == base {
        return true;
    }
    let mask = IUPAC.iter().position(|&x| x == iupac);
    let bases = IUPAC.iter().position(|&x| x == base);
    matches!((mask, bases), (Some(a), Some(b)) if b != 0 && a & b == b)
}
