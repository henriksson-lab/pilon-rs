// SPDX-License-Identifier: GPL-2.0-only

use std::{io, ops::Range};

use noodles::sam::{
    self,
    alignment::record::{cigar::Op, Flags},
};

/// The alignment fields used for polishing base substitutions and small indels.
/// Coordinates are one-based and the end is inclusive.
pub struct PileupRead<'a> {
    pub flags: Flags,
    pub start: i32,
    pub end: i32,
    pub insert: i32,
    pub mapq: i64,
    pub same_reference: bool,
    pub cigar: &'a [Op],
    pub bases: &'a [u8],
    pub qualities: &'a [u8],
}

/// Typed, per-reference storage for base polishing. Each reference keeps its
/// read bytes and CIGARs in contiguous buffers and sorts only their offsets.
pub struct AlignmentBatch {
    pub(crate) header: sam::Header,
    references: Vec<Reference>,
}

#[derive(Default)]
struct Reference {
    records: Vec<AlignmentOffset>,
    blocks: Vec<Payload>,
    max_span: i32,
}

#[derive(Default)]
struct Payload {
    bytes: Vec<u8>,
    cigar: Vec<Op>,
}

struct AlignmentOffset {
    flags: Flags,
    start: i32,
    end: i32,
    insert: i32,
    mapq: u8,
    same_reference: bool,
    block: u32,
    base_start: u32,
    base_end: u32,
    quality_end: u32,
    cigar: Range<u32>,
}

impl AlignmentBatch {
    /// Reference IDs refer to entries in this header's reference dictionary.
    pub fn new(header: sam::Header) -> Self {
        let references = (0..header.reference_sequences().len())
            .map(|_| Reference::default())
            .collect();
        Self { header, references }
    }

    /// Append a positioned alignment. Scores are numeric Phred values.
    /// Use an empty quality slice to indicate missing qualities.
    pub fn push(&mut self, reference: usize, read: PileupRead<'_>) -> io::Result<()> {
        let invalid = |message| io::Error::new(io::ErrorKind::InvalidInput, message);
        let reference = self
            .references
            .get_mut(reference)
            .ok_or_else(|| invalid("invalid alignment reference ID"))?;
        if read.start <= 0
            || read.end < read.start - 1
            || (!read.qualities.is_empty() && read.qualities.len() != read.bases.len())
        {
            return Err(invalid("invalid alignment coordinates or qualities"));
        }
        let mapq = u8::try_from(read.mapq).map_err(|_| invalid("invalid mapping quality"))?;
        let reference_span: usize = read
            .cigar
            .iter()
            .filter(|op| op.kind().consumes_reference())
            .map(|op| op.len())
            .sum();
        let read_span: usize = read
            .cigar
            .iter()
            .filter(|op| op.kind().consumes_read())
            .map(|op| op.len())
            .sum();
        if (reference_span as i64 != i64::from(read.end) - i64::from(read.start) + 1)
            || (!read.cigar.is_empty()
                && read_span != read.bases.len()
                && !read.flags.is_secondary())
        {
            return Err(invalid("alignment lengths do not match CIGAR"));
        }
        let offset =
            |len| u32::try_from(len).map_err(|_| invalid("alignment payload exceeds 4 GiB"));
        let size = read.bases.len().saturating_add(read.qualities.len());
        offset(size)?;
        offset(read.cigar.len())?;
        const BLOCK_BYTES: usize = 256 * 1024;
        const BLOCK_OPS: usize = 32 * 1024;
        if reference.blocks.last().is_none_or(|payload| {
            payload.bytes.len().saturating_add(size) > BLOCK_BYTES
                || payload.cigar.len().saturating_add(read.cigar.len()) > BLOCK_OPS
        }) {
            reference.blocks.push(Payload::default());
        }
        let block = offset(reference.blocks.len() - 1)?;
        let payload = &mut reference.blocks[block as usize];
        let base_start = payload.bytes.len() as u32;
        payload.bytes.extend_from_slice(read.bases);
        let base_end = payload.bytes.len() as u32;
        payload.bytes.extend_from_slice(read.qualities);
        let quality_end = payload.bytes.len() as u32;
        let cigar_start = payload.cigar.len() as u32;
        payload.cigar.extend_from_slice(read.cigar);
        let cigar_end = payload.cigar.len() as u32;
        reference.max_span = reference.max_span.max(read.end - read.start);
        reference.records.push(AlignmentOffset {
            flags: read.flags,
            start: read.start,
            end: read.end,
            insert: read.insert,
            mapq,
            same_reference: read.same_reference,
            block,
            base_start,
            base_end,
            quality_end,
            cigar: cigar_start..cigar_end,
        });
        Ok(())
    }

    pub(crate) fn sort(&mut self) {
        for reference in &mut self.references {
            reference
                .records
                .sort_by_key(|read| (read.start, read.flags.is_reverse_complemented()));
        }
    }

    pub(crate) fn query(
        &self,
        id: usize,
        start: i32,
        stop: i32,
    ) -> impl Iterator<Item = PileupRead<'_>> {
        let reference = &self.references[id];
        let first = reference
            .records
            .partition_point(|read| read.start < start.saturating_sub(reference.max_span));
        reference.records[first..]
            .iter()
            .take_while(move |read| read.start <= stop)
            .filter(move |read| read.end.max(read.start) >= start)
            .map(move |read| {
                let payload = &reference.blocks[read.block as usize];
                PileupRead {
                    flags: read.flags,
                    start: read.start,
                    end: read.end,
                    insert: read.insert,
                    mapq: i64::from(read.mapq),
                    same_reference: read.same_reference,
                    cigar: &payload.cigar[read.cigar.start as usize..read.cigar.end as usize],
                    bases: &payload.bytes[read.base_start as usize..read.base_end as usize],
                    qualities: &payload.bytes[read.base_end as usize..read.quality_end as usize],
                }
            })
    }
}
