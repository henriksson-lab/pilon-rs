// SPDX-License-Identifier: GPL-2.0-only
//! Bounded readers for BAM headers, records and indexes.
//!
//! noodles trusts the sizes and bin numbers in these files. The checks here turn
//! malformed input into errors before it can cause a panic or a huge allocation.

use std::{
    fs,
    io::{self, BufRead, Read, Seek, SeekFrom},
    num::NonZeroUsize,
    ops::ControlFlow,
    path::{Path, PathBuf},
};

use noodles::{
    bam, bgzf, csi,
    sam::{
        self,
        header::{
            record::value::{map, Map},
            ReferenceSequences,
        },
    },
};

pub(crate) type BoxedIndex = Box<dyn csi::BinningIndex + Send + Sync>;

/// The fixed fields that start every BAM record.
const MIN_RECORD_BYTES: u32 = 32;
/// Far above any sequencing read, and low enough to allocate safely.
const MAX_RECORD_BYTES: u32 = 1 << 28;
/// A BGZF block header, up to and including the block size.
const BLOCK_HEADER_BYTES: usize = 18;
const MAX_BLOCK_BYTES: u32 = 1 << 16;
const MAX_NAME_BYTES: u32 = 1 << 16;

pub(crate) fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// Fill a buffer. Returns false if the stream ends before the first byte.
fn read_or_end(reader: &mut impl Read, buffer: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0;
    while filled < buffer.len() {
        match reader.read(&mut buffer[filled..]) {
            Ok(0) if filled == 0 => return Ok(false),
            Ok(0) => return Err(invalid("truncated BAM or index")),
            Ok(n) => filled += n,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
            Err(error) => return Err(not_an_end(error)),
        }
    }
    Ok(true)
}

/// noodles takes `UnexpectedEof` for a normal end in some places. A source can
/// also report a lost connection that way.
fn not_an_end(error: io::Error) -> io::Error {
    match error.kind() {
        io::ErrorKind::UnexpectedEof => invalid(error.to_string()),
        _ => error,
    }
}

/// Passes BGZF blocks through whole, after checking their sizes.
struct BlockFrames<R> {
    inner: R,
    block: Vec<u8>,
    at: usize,
    sought: bool,
}

impl<R: Read> BlockFrames<R> {
    /// Read the next block. Returns false at the end of the stream.
    fn next_block(&mut self) -> io::Result<bool> {
        self.at = 0;
        self.block.clear();
        let mut header = [0; BLOCK_HEADER_BYTES];
        if !read_or_end(&mut self.inner, &mut header)? {
            // noodles would go on with the block from before the seek.
            return if self.sought {
                Err(invalid("the index points past the end of the BAM"))
            } else {
                Ok(false)
            };
        }
        self.sought = false;
        let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        if size < BLOCK_HEADER_BYTES + 8 {
            return Err(invalid("invalid BGZF block size"));
        }
        self.block.extend_from_slice(&header);
        self.block.resize(size, 0);
        if !read_or_end(&mut self.inner, &mut self.block[BLOCK_HEADER_BYTES..])? {
            return Err(invalid("truncated BAM or index"));
        }
        let inflated = self.block.last_chunk().map(|n| u32::from_le_bytes(*n));
        if inflated.is_none_or(|size| size > MAX_BLOCK_BYTES) {
            return Err(invalid("invalid BGZF block size"));
        }
        Ok(true)
    }
}

impl<R: Read> Read for BlockFrames<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() || (self.at == self.block.len() && !self.next_block()?) {
            return Ok(0);
        }
        let n = out.len().min(self.block.len() - self.at);
        out[..n].copy_from_slice(&self.block[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

impl<R: Seek> Seek for BlockFrames<R> {
    fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
        self.block.clear();
        self.at = 0;
        self.sought = true;
        self.inner.seek(position).map_err(not_an_end)
    }
}

/// A BGZF reader that reports malformed blocks and index positions as errors.
pub(crate) struct BlockReader<R>(bgzf::io::Reader<BlockFrames<R>>);

impl<R: Read> BlockReader<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self(bgzf::io::Reader::new(BlockFrames {
            inner,
            block: Vec::new(),
            at: 0,
            sought: false,
        }))
    }
}

impl<R: Read> Read for BlockReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        // For large buffers, `read` in noodles repeats the last block at the end.
        let n = self.0.fill_buf()?.read(out)?;
        self.0.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for BlockReader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.0.fill_buf()
    }

    fn consume(&mut self, amount: usize) {
        self.0.consume(amount);
    }
}

impl<R: Read> bgzf::io::Read for BlockReader<R> {
    fn virtual_position(&self) -> bgzf::VirtualPosition {
        self.0.virtual_position()
    }
}

impl<R: Read> bgzf::io::BufRead for BlockReader<R> {}

impl<R: Read + Seek> bgzf::io::Seek for BlockReader<R> {
    fn seek_to_virtual_position(
        &mut self,
        position: bgzf::VirtualPosition,
    ) -> io::Result<bgzf::VirtualPosition> {
        let offset = usize::from(position.uncompressed());
        let block = bgzf::VirtualPosition::from(u64::from(position) & !0xffff);
        self.0.seek(block)?;
        if self.0.fill_buf()?.len() < offset {
            return Err(invalid("the index points past the end of a BGZF block"));
        }
        self.0.consume(offset);
        Ok(position)
    }

    fn seek_with_index(&mut self, _: &bgzf::gzi::Index, _: SeekFrom) -> io::Result<u64> {
        Err(io::ErrorKind::Unsupported.into())
    }
}

/// The length prefix of a BAM record, and its fixed fields.
const PREFIX_BYTES: usize = 4 + MIN_RECORD_BYTES as usize;

/// Passes a stream of BAM records through after checking the lengths in each.
struct RecordFrames<R> {
    inner: R,
    prefix: [u8; PREFIX_BYTES],
    prefix_at: usize,
    remaining: usize,
}

impl<R: Read> RecordFrames<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            prefix: [0; PREFIX_BYTES],
            prefix_at: PREFIX_BYTES,
            remaining: 0,
        }
    }

    /// Read the start of the next record. Returns false at the end of the stream.
    fn next_frame(&mut self) -> io::Result<bool> {
        let (size, fields) = self.prefix.split_at_mut(4);
        if !read_or_end(&mut self.inner, size)? {
            return Ok(false);
        }
        let size = u32::from_le_bytes([size[0], size[1], size[2], size[3]]);
        if !(MIN_RECORD_BYTES..=MAX_RECORD_BYTES).contains(&size) {
            return Err(invalid(format!("invalid BAM record size {size}")));
        }
        if !read_or_end(&mut self.inner, fields)? {
            return Err(invalid("truncated BAM or index"));
        }
        let name = u64::from(fields[8]);
        let operations = u64::from(u16::from_le_bytes([fields[12], fields[13]]));
        let bases = u32::from_le_bytes([fields[16], fields[17], fields[18], fields[19]]);
        let bases = u64::from(bases);
        let variable = name + 4 * operations + bases.div_ceil(2) + bases;
        if u64::from(MIN_RECORD_BYTES) + variable > u64::from(size) {
            return Err(invalid("BAM record is shorter than its fields"));
        }
        self.prefix_at = 0;
        self.remaining = (size - MIN_RECORD_BYTES) as usize;
        Ok(true)
    }
}

impl<R: Read> Read for RecordFrames<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty()
            || (self.prefix_at == PREFIX_BYTES && self.remaining == 0 && !self.next_frame()?)
        {
            return Ok(0);
        }
        if self.prefix_at < PREFIX_BYTES {
            let n = out.len().min(PREFIX_BYTES - self.prefix_at);
            out[..n].copy_from_slice(&self.prefix[self.prefix_at..self.prefix_at + n]);
            self.prefix_at += n;
            return Ok(n);
        }
        let limit = out.len().min(self.remaining);
        let n = self.inner.read(&mut out[..limit])?;
        if n == 0 {
            return Err(invalid("truncated BAM or index"));
        }
        self.remaining -= n;
        Ok(n)
    }
}

/// Visit records until the stream ends or the visitor breaks. The record buffer is reused.
pub(crate) fn visit_records(
    reader: impl Read,
    mut visit: impl FnMut(&bam::Record) -> io::Result<ControlFlow<()>>,
) -> io::Result<()> {
    let mut reader = bam::io::Reader::from(RecordFrames::new(reader));
    let mut record = bam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        if visit(&record)?.is_break() {
            break;
        }
    }
    Ok(())
}

fn read_u32(reader: &mut impl Read) -> io::Result<u32> {
    let mut bytes = [0; 4];
    reader.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

/// Read a header, leaving the stream at the first record.
///
/// Like htsjdk's silent mode, this skips text lines that do not follow the SAM
/// specification. The binary reference dictionary is authoritative.
pub(crate) fn read_header(reader: &mut impl Read) -> io::Result<sam::Header> {
    let mut magic = [0; 4];
    reader.read_exact(&mut magic)?;
    if magic != *b"BAM\x01" {
        return Err(invalid("invalid BAM header"));
    }
    let length = u64::from(read_u32(reader)?);
    let mut text = Vec::new();
    if reader.by_ref().take(length).read_to_end(&mut text)? as u64 != length {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    let mut parser = sam::header::Parser::default();
    for line in text.split(|&byte| matches!(byte, b'\n' | 0)) {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if !line.is_empty() {
            let _ = parser.parse_partial(line);
        }
    }
    let mut header = parser.finish();

    let mut references = ReferenceSequences::new();
    for _ in 0..read_u32(reader)? {
        let length = read_u32(reader)?;
        if !(1..=MAX_NAME_BYTES).contains(&length) {
            return Err(invalid("invalid BAM reference name length"));
        }
        let mut name = vec![0; length as usize];
        reader.read_exact(&mut name)?;
        if name.pop() != Some(0) || name.contains(&0) {
            return Err(invalid("invalid BAM reference name"));
        }
        let size = i32::try_from(read_u32(reader)?)
            .ok()
            .and_then(|size| NonZeroUsize::new(size as usize))
            .ok_or_else(|| invalid("invalid BAM reference length"))?;
        // A duplicate would shift the IDs of all later references.
        if references
            .insert(name.into(), Map::<map::ReferenceSequence>::new(size))
            .is_some()
        {
            return Err(invalid("duplicate BAM reference name"));
        }
    }
    let same = header.reference_sequences().len() == references.len()
        && header
            .reference_sequences()
            .iter()
            .zip(&references)
            .all(|((a, x), (b, y))| a == b && x.length() == y.length());
    if !same {
        *header.reference_sequences_mut() = references;
    }
    Ok(header)
}

/// Find an index the way htsjdk does: beside the BAM, then beside the file it links to.
pub(crate) fn read_index(path: &Path) -> io::Result<BoxedIndex> {
    let beside = |path: &Path| {
        let appended = |suffix: &str| {
            let mut name = path.as_os_str().to_os_string();
            name.push(suffix);
            PathBuf::from(name)
        };
        // Another extension may belong to a different file with its own index.
        let replaced = path
            .extension()
            .filter(|extension| *extension == "bam")
            .map(|_| [path.with_extension("bai"), path.with_extension("csi")]);
        (replaced.into_iter().flatten())
            .chain([appended(".bai"), appended(".csi")])
            .find(|index| index.is_file())
    };
    let index = beside(path)
        .or_else(|| beside(&fs::canonicalize(path).ok()?))
        .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "no BAI or CSI index found"))?;
    let bytes = fs::read(&index)?;
    if bytes.starts_with(b"BAI\x01") {
        check_bai(&bytes)?;
        Ok(Box::new(
            bam::bai::io::Reader::new(&bytes[..]).read_index()?,
        ))
    } else {
        let mut raw = Vec::new();
        BlockReader::new(&bytes[..]).read_to_end(&mut raw)?;
        check_csi(&raw)?;
        Ok(Box::new(csi::io::Reader::new(&bytes[..]).read_index()?))
    }
}

/// Check the geometry noodles uses to compute bins and positions.
pub(crate) fn check_geometry(min_shift: u8, depth: u8) -> io::Result<()> {
    if min_shift == 0 || depth > 9 || u32::from(min_shift) + 3 * u32::from(depth) >= usize::BITS - 1
    {
        return Err(invalid(format!(
            "unsupported index geometry: min_shift={min_shift}, depth={depth}"
        )));
    }
    Ok(())
}

struct Fields<'a>(&'a [u8]);

impl<'a> Fields<'a> {
    fn take(&mut self, count: usize) -> io::Result<&'a [u8]> {
        let (head, tail) = self
            .0
            .split_at_checked(count)
            .ok_or_else(|| invalid("truncated or malformed BAM index"))?;
        self.0 = tail;
        Ok(head)
    }

    fn u32(&mut self) -> io::Result<u32> {
        read_u32(&mut self.take(4)?)
    }

    /// Read a count of items that each occupy at least `item` bytes.
    fn count(&mut self, item: usize) -> io::Result<usize> {
        let count = self.u32()? as usize;
        if count > self.0.len() / item {
            return Err(invalid("truncated or malformed BAM index"));
        }
        Ok(count)
    }

    fn bins(&mut self, depth: u8, loffset: usize) -> io::Result<()> {
        let bins = ((1u64 << (3 * (u32::from(depth) + 1))) - 1) / 7;
        for _ in 0..self.count(8 + loffset)? {
            let id = u64::from(self.u32()?);
            // The pseudo-bin with record counts follows directly after the last real bin.
            if id >= bins && id != bins + 1 {
                return Err(invalid(format!("invalid index bin {id}")));
            }
            self.take(loffset)?;
            let chunks = self.count(16)?;
            self.take(chunks * 16)?;
        }
        Ok(())
    }
}

fn check_bai(bytes: &[u8]) -> io::Result<()> {
    let mut fields = Fields(bytes);
    fields.take(4)?;
    for _ in 0..fields.count(8)? {
        fields.bins(5, 0)?;
        let intervals = fields.count(8)?;
        fields.take(intervals * 8)?;
    }
    Ok(())
}

fn check_csi(bytes: &[u8]) -> io::Result<()> {
    let mut fields = Fields(bytes);
    if fields.take(4)? != b"CSI\x01" {
        return Err(invalid("expected a BAI or CSI index"));
    }
    let geometry = [fields.u32()?, fields.u32()?].map(|n| u8::try_from(n).unwrap_or(u8::MAX));
    check_geometry(geometry[0], geometry[1])?;
    let auxiliary = fields.count(1)?;
    fields.take(auxiliary)?;
    for _ in 0..fields.count(4)? {
        fields.bins(geometry[1], 8)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::Write;

    use super::*;

    fn words(values: &[u32]) -> Vec<u8> {
        values.iter().flat_map(|n| n.to_le_bytes()).collect()
    }

    fn header(text: &str, references: &[(&str, u32)]) -> Vec<u8> {
        let mut bytes = b"BAM\x01".to_vec();
        bytes.extend(words(&[text.len() as u32]));
        bytes.extend(text.as_bytes());
        bytes.extend(words(&[references.len() as u32]));
        for (name, length) in references {
            bytes.extend(words(&[name.len() as u32 + 1]));
            bytes.extend(name.as_bytes());
            bytes.push(0);
            bytes.extend(words(&[*length]));
        }
        bytes
    }

    #[test]
    fn lenient_header_keeps_the_binary_dictionary() {
        let text = "@CO\n@HD\tVN:1\n@SQ\tSN:a\tLN:7\n@RG\tSM:x\n@RG\tID:g\tSM:x\n@RG\tID:g\n@xx\n";
        let bytes = header(text, &[("a", 5), ("b", 6)]);
        let parsed = read_header(&mut &bytes[..]).unwrap();
        let lengths: Vec<_> = parsed
            .reference_sequences()
            .iter()
            .map(|(name, map)| (name.to_string(), map.length().get()))
            .collect();
        assert_eq!(lengths, [("a".to_string(), 5), ("b".to_string(), 6)]);
        assert_eq!(parsed.read_groups().len(), 1);
    }

    #[test]
    fn malformed_headers_are_errors() {
        for bytes in [
            header("", &[("a", 5), ("a", 6)]),
            header("", &[("a", 0)]),
            [&b"BAM\x01"[..], &words(&[0, u32::MAX])].concat(),
            [&b"BAM\x01"[..], &words(&[u32::MAX])].concat(),
        ] {
            assert!(read_header(&mut &bytes[..]).is_err());
        }
    }

    #[test]
    fn record_sizes_are_checked_before_allocation() {
        for size in [0, 31, u32::MAX] {
            let bytes = words(&[size, 0, 0]);
            let result = visit_records(&bytes[..], |_| Ok(ControlFlow::Continue(())));
            assert_eq!(result.unwrap_err().kind(), io::ErrorKind::InvalidData);
        }
        assert!(visit_records(&[][..], |_| unreachable!()).is_ok());
        assert!(visit_records(&[40, 0][..], |_| unreachable!()).is_err());
    }

    fn block(data: &[u8]) -> Vec<u8> {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(data).unwrap();
        let mut bytes = writer.finish().unwrap();
        bytes.truncate(bytes.len() - 28); // the end marker
        bytes
    }

    #[test]
    fn malformed_blocks_are_errors() {
        let read = |bytes: &[u8]| {
            let mut out = Vec::new();
            BlockReader::new(bytes).read_to_end(&mut out).map(|_| out)
        };
        let bytes = [block(b"first"), block(b"second")].concat();
        assert_eq!(read(&bytes).unwrap(), b"firstsecond");
        // Without an end marker, a buffer larger than a block must still see the end.
        let mut reader = BlockReader::new(&bytes[..]);
        let mut buffer = vec![0; 70_000];
        let sizes = [(); 4].map(|()| reader.read(&mut buffer).unwrap());
        assert_eq!(sizes, [5, 6, 0, 0]);
        let mut oversized = bytes.clone();
        *oversized.last_mut().unwrap() = 1;
        assert!(read(&oversized).is_err());
        let second = block(b"first").len();
        for end in (1..bytes.len()).filter(|&end| end != second) {
            assert!(read(&bytes[..end]).is_err(), "cut at {end}");
        }
    }

    #[test]
    fn seeks_past_the_data_are_errors() {
        use bgzf::io::Seek as _;
        let bytes = block(b"first");
        let end = bytes.len() as u64;
        let seek = |place: u64, offset: u64| {
            let mut reader = BlockReader::new(io::Cursor::new(&bytes));
            reader.read_exact(&mut [0; 2])?;
            reader.seek_to_virtual_position(bgzf::VirtualPosition::from(place << 16 | offset))?;
            let mut rest = Vec::new();
            reader.read_to_end(&mut rest).map(|_| rest)
        };
        assert_eq!(seek(0, 3).unwrap(), b"st");
        assert_eq!(seek(0, 5).unwrap(), b"");
        for (place, offset) in [(0, 6), (end, 0), (end, 9), (end + 99, 0)] {
            assert!(seek(place, offset).is_err(), "{place} {offset}");
        }
    }

    #[test]
    fn record_fields_must_fit_in_the_record() {
        let mut record = words(&[33, 0, 0, 1, 0, 0, 0, 0, 0]);
        record.push(0);
        let visit = |bytes: &[u8]| visit_records(bytes, |_| Ok(ControlFlow::Continue(())));
        assert!(visit(&record).is_ok());
        assert!(visit(&record[..36]).is_err());
        record[20..24].fill(255);
        assert!(visit(&record).is_err());
    }

    #[test]
    fn malformed_indexes_are_errors() {
        let bai = |fields: &[u32]| check_bai(&[&b"BAI\x01"[..], &words(fields)].concat());
        assert!(bai(&[1, 0, 0]).is_ok());
        assert!(bai(&[1, 1, 37450, 0, 0]).is_ok());
        assert!(bai(&[1, 1, 50000, 0, 0]).is_err());
        assert!(bai(&[u32::MAX]).is_err());
        assert!(bai(&[1, u32::MAX, 0, 0]).is_err());
        let csi = |fields: &[u32]| check_csi(&[&b"CSI\x01"[..], &words(fields)].concat());
        assert!(csi(&[14, 5, 0, 1, 0]).is_ok());
        for geometry in [[0, 5], [14, 10], [14, 200], [300, 5], [40, 8]] {
            assert!(csi(&[geometry[0], geometry[1], 0, 1, 0]).is_err());
        }
    }
}
