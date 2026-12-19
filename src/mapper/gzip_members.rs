//! Gzip files written as independent members of whole lines, each naming its own length in an
//! extra-field subfield of its header, so that a reader can split the file into members without
//! decompressing it and decompress the members on several threads. Any gzip reader reads such
//! a file as the one text it holds: a gzip file may hold several members, and readers skip extra
//! subfields they do not know (RFC 1952).

use std::io::{self, Read, Write};
use std::sync::OnceLock;

use flate2::bufread::GzDecoder;
use flate2::{Compress, Compression, Crc, FlushCompress, Status};

/// Text a member holds before it ends at the next line end.
pub const MEMBER_TEXT_BYTES: usize = 4 << 20;

/// A member's header: the gzip magic, deflate, FEXTRA, no time, no extra flags, an unknown
/// system, 8 bytes of extra field holding the subfield `MX` of 4 bytes, then (not part of this
/// constant) the member's length in bytes, header and trailer included, little-endian.
const HEADER_PREFIX: [u8; 16] = [0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255, 8, 0, b'M', b'X', 4, 0];
const HEADER_BYTES: usize = HEADER_PREFIX.len() + 4;
/// CRC-32 and length of the text.
const TRAILER_BYTES: usize = 8;

/// Writes text as gzip members of whole lines of about `member_bytes` each (a member ends
/// without a line end only when a line is longer than 16 members). [`Self::finish`] writes the
/// rest; a writer dropped without it leaves the last text unwritten.
pub struct GzipMemberWriter<W: Write> {
    inner: W,
    member_bytes: usize,
    text: Vec<u8>,
    member: Vec<u8>,
    compress: Compress,
    members: u64,
}

impl<W: Write> GzipMemberWriter<W> {
    pub fn new(inner: W) -> Self {
        Self::with_member_bytes(inner, MEMBER_TEXT_BYTES)
    }

    pub(crate) fn with_member_bytes(inner: W, member_bytes: usize) -> Self {
        Self {
            inner,
            member_bytes: member_bytes.max(1),
            text: Vec::with_capacity(member_bytes.max(1) + (64 << 10)),
            member: Vec::new(),
            compress: Compress::new(Compression::fast(), false),
            members: 0,
        }
    }

    /// Write the last member (an empty one when nothing was written, so the file is still
    /// gzip), flush, and give back the inner writer.
    pub fn finish(mut self) -> io::Result<W> {
        if !self.text.is_empty() || self.members == 0 {
            self.write_member(self.text.len())?;
        }
        self.inner.flush()?;
        Ok(self.inner)
    }

    /// Compress the first `end` bytes of the text as one member and write it.
    fn write_member(&mut self, end: usize) -> io::Result<()> {
        compress_member(&mut self.compress, &self.text[..end], &mut self.member)?;
        self.inner.write_all(&self.member)?;
        self.text.drain(..end);
        self.members += 1;
        Ok(())
    }
}

/// `data` compressed as one member that names its length (as [`GzipMemberWriter`] writes them,
/// but of any data, cut where the caller chooses).
pub fn member(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut member = Vec::with_capacity(data.len() / 8 + 1024);
    compress_member(
        &mut Compress::new(Compression::fast(), false),
        data,
        &mut member,
    )?;
    Ok(member)
}

/// Text one member holds at most when text is cut into several ([`line_members`],
/// [`ZeroRunText::into_members`]), well below the 4 GiB a member can name.
pub const MEMBER_TEXT_LIMIT: usize = 1 << 30;

/// `text` compressed as members (as [`member`]) of whole lines of at most `limit` bytes each; a
/// longer line is a member of its own, and text of at most `limit` bytes is one member.
pub fn line_members(text: &[u8], limit: usize) -> io::Result<Vec<u8>> {
    if text.len() <= limit {
        return member(text);
    }
    let mut members = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let end = if rest.len() <= limit {
            rest.len()
        } else {
            match rest[..limit].iter().rposition(|&byte| byte == b'\n') {
                Some(last) => last + 1,
                None => rest
                    .iter()
                    .position(|&byte| byte == b'\n')
                    .map_or(rest.len(), |line_end| line_end + 1),
            }
        };
        members.extend(member(&rest[..end])?);
        rest = &rest[end..];
    }
    Ok(members)
}

/// `data` compressed by `compress` as one member into `member`, which it replaces.
fn compress_member(compress: &mut Compress, data: &[u8], member: &mut Vec<u8>) -> io::Result<()> {
    member.clear();
    start_member(member);
    compress.reset();
    loop {
        if member.capacity() - member.len() < 1 << 16 {
            member.reserve(1 << 20);
        }
        let consumed = compress.total_in() as usize;
        let status = compress
            .compress_vec(&data[consumed..], member, FlushCompress::Finish)
            .map_err(io::Error::other)?;
        if status == Status::StreamEnd {
            break;
        }
    }
    let mut crc = Crc::new();
    crc.update(data);
    end_member(member, 0, crc.sum(), data.len() as u64)
}

/// Begin a member at the end of `out`: its header, the length still 0.
fn start_member(out: &mut Vec<u8>) {
    out.extend_from_slice(&HEADER_PREFIX);
    out.extend_from_slice(&[0; 4]);
}

/// End the member that begins at `start` in `out` after its compressed text: the text's CRC-32
/// and `size`, and the member's length in its header.
fn end_member(out: &mut Vec<u8>, start: usize, crc: u32, size: u64) -> io::Result<()> {
    let size = u32::try_from(size)
        .map_err(|_| io::Error::other("gzip member text does not fit in 4 GiB"))?;
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&size.to_le_bytes());
    let length = u32::try_from(out.len() - start)
        .map_err(|_| io::Error::other("gzip member does not fit in 4 GiB"))?;
    out[start + HEADER_PREFIX.len()..start + HEADER_BYTES].copy_from_slice(&length.to_le_bytes());
    Ok(())
}

/// Zero bytes in a row that [`ZeroRunText`] keeps as a run: compressing fewer with the text
/// costs less than starting the next piece of text apart.
const ZERO_RUN_BYTES: u64 = 8 << 10;

/// The longest run of zero bytes compressed once ([`zero_streams`]): a longer run repeats it.
const ZERO_STREAM_BITS: u32 = 20;

/// The last block of a deflate stream: empty, in the fixed codes.
const LAST_EMPTY_BLOCK: [u8; 2] = [0x03, 0x00];

/// Text that is mostly zero bytes, such as a depth track, held with its long runs of zeros as
/// their length and compressed ([`Self::into_members`]) without passing those runs through the
/// compressor.
#[derive(Default)]
pub struct ZeroRunText {
    /// The text without its runs.
    bytes: Vec<u8>,
    /// The runs of zeros: where each stands in `bytes`, and its length.
    runs: Vec<(usize, u64)>,
    /// Zero bytes at the end, not yet placed ([`Self::place_zeros`]).
    zeros: u64,
}

impl ZeroRunText {
    pub fn extend_from_slice(&mut self, bytes: &[u8]) {
        self.place_zeros();
        self.bytes.extend_from_slice(bytes);
    }

    /// Add `count` zero bytes.
    pub fn zeros(&mut self, count: usize) {
        self.zeros += count as u64;
    }

    /// The zero bytes at the end: a run when there are at least [`ZERO_RUN_BYTES`], else text.
    fn place_zeros(&mut self) {
        let zeros = std::mem::take(&mut self.zeros);
        if zeros >= ZERO_RUN_BYTES {
            self.runs.push((self.bytes.len(), zeros));
        } else {
            self.bytes.resize(self.bytes.len() + zeros as usize, 0);
        }
    }

    /// The text as members that name their length (as [`member`]) of `limit` bytes of text
    /// each, the last one shorter; text of at most `limit` bytes, empty text too, is one member.
    /// A member's deflate stream is a row of pieces that each end on a byte (a sync flush) and
    /// refer to nothing before them, closed by an empty last block: the text between runs is
    /// compressed piece by piece, and a run of zeros is copied as runs of 2^k zero bytes
    /// compressed once ([`zero_streams`]), its CRC-32 combined with the text's
    /// ([`add_zeros_to_crc`]).
    pub fn into_members(mut self, limit: usize) -> io::Result<Vec<u8>> {
        assert!(limit > 0, "a member holds some text");
        self.place_zeros();
        let limit = limit as u64;
        let mut out = Vec::with_capacity(self.bytes.len() / 8 + 64 * self.runs.len() + 1024);
        let mut compress = Compress::new(Compression::fast(), false);
        let mut member = PieceMember::start(&mut out);
        let mut from = 0;
        for (at, mut zeros) in self.runs.iter().copied().chain([(self.bytes.len(), 0)]) {
            let mut text = &self.bytes[from..at];
            while !text.is_empty() {
                member.make_room(&mut out, limit)?;
                let (piece, rest) = text.split_at(text.len().min((limit - member.size) as usize));
                member.text(&mut compress, piece, &mut out)?;
                text = rest;
            }
            while zeros > 0 {
                member.make_room(&mut out, limit)?;
                let piece = zeros.min(limit - member.size);
                member.zeros(piece, &mut out);
                zeros -= piece;
            }
            from = at;
        }
        member.end(&mut out)?;
        Ok(out)
    }
}

/// A member of [`ZeroRunText::into_members`] being written to the end of the output.
struct PieceMember {
    start: usize,
    crc: crc32fast::Hasher,
    size: u64,
}

impl PieceMember {
    fn start(out: &mut Vec<u8>) -> Self {
        let start = out.len();
        start_member(out);
        Self {
            start,
            crc: crc32fast::Hasher::new(),
            size: 0,
        }
    }

    /// End this member and start the next when it holds `limit` bytes of text.
    fn make_room(&mut self, out: &mut Vec<u8>, limit: u64) -> io::Result<()> {
        if self.size == limit {
            self.end(out)?;
            *self = Self::start(out);
        }
        Ok(())
    }

    fn text(&mut self, compress: &mut Compress, text: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        compress_piece(compress, text, out)?;
        self.crc.update(text);
        self.size += text.len() as u64;
        Ok(())
    }

    fn zeros(&mut self, zeros: u64, out: &mut Vec<u8>) {
        let streams = zero_streams();
        for _ in 0..zeros >> ZERO_STREAM_BITS {
            out.extend_from_slice(&streams[ZERO_STREAM_BITS as usize]);
        }
        for k in (0..ZERO_STREAM_BITS).rev() {
            if zeros >> k & 1 == 1 {
                out.extend_from_slice(&streams[k as usize]);
            }
        }
        add_zeros_to_crc(&mut self.crc, zeros);
        self.size += zeros;
    }

    fn end(&self, out: &mut Vec<u8>) -> io::Result<()> {
        out.extend_from_slice(&LAST_EMPTY_BLOCK);
        end_member(out, self.start, self.crc.clone().finalize(), self.size)
    }
}

/// `text` compressed by `compress`, started afresh, onto `out`, ending on a byte (a sync flush)
/// and not in a last block, so that another piece can follow.
fn compress_piece(compress: &mut Compress, text: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    compress.reset();
    loop {
        if out.capacity() - out.len() < 1 << 12 {
            out.reserve((text.len() / 4).max(1 << 16));
        }
        let consumed = compress.total_in() as usize;
        compress
            .compress_vec(&text[consumed..], out, FlushCompress::Sync)
            .map_err(io::Error::other)?;
        // The flush is complete once all text is in and room is left over.
        if compress.total_in() as usize == text.len() && out.len() < out.capacity() {
            return Ok(());
        }
    }
}

/// Runs of 2^k zero bytes, k from 0 to [`ZERO_STREAM_BITS`], each compressed once as a piece
/// ([`compress_piece`]) at the best level.
fn zero_streams() -> &'static [Vec<u8>] {
    static STREAMS: OnceLock<Vec<Vec<u8>>> = OnceLock::new();
    STREAMS.get_or_init(|| {
        let zeros = vec![0u8; 1 << ZERO_STREAM_BITS];
        let mut compress = Compress::new(Compression::best(), false);
        (0..=ZERO_STREAM_BITS)
            .map(|k| {
                let mut stream = Vec::new();
                compress_piece(&mut compress, &zeros[..1 << k], &mut stream)
                    .expect("zeros compress in memory");
                stream
            })
            .collect()
    })
}

/// Add `zeros` zero bytes to the text whose CRC-32 is `crc`. Zero bytes multiply the CRC
/// register by the power of x by which combining two CRCs shifts the first, so the run's own
/// CRC is the complement of that power applied to the starting register of all ones; it is then
/// combined like any other.
fn add_zeros_to_crc(crc: &mut crc32fast::Hasher, zeros: u64) {
    let mut ones = crc32fast::Hasher::new_with_initial(u32::MAX);
    ones.combine(&crc32fast::Hasher::new_with_initial_len(0, zeros));
    let run = !ones.finalize();
    crc.combine(&crc32fast::Hasher::new_with_initial_len(run, zeros));
}

impl<W: Write> Write for GzipMemberWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.text.extend_from_slice(data);
        if self.text.len() >= self.member_bytes {
            match self.text.iter().rposition(|&byte| byte == b'\n') {
                Some(last) => self.write_member(last + 1)?,
                None if self.text.len() >= 16 * self.member_bytes => {
                    self.write_member(self.text.len())?
                }
                None => {}
            }
        }
        Ok(data.len())
    }

    /// Flush the inner writer; text short of a member stays until it fills one or
    /// [`Self::finish`].
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Whether `bytes` begin with a member written by [`GzipMemberWriter`].
pub fn starts_with_member(bytes: &[u8]) -> bool {
    bytes.len() >= HEADER_BYTES && bytes[..HEADER_PREFIX.len()] == HEADER_PREFIX
}

/// The next member of `reader`, compressed; `None` at the end of the input.
pub fn read_member<R: Read>(reader: &mut R) -> io::Result<Option<Vec<u8>>> {
    read_member_header(reader)?
        .map(|header| header.read_rest(reader))
        .transpose()
}

/// The header of a member that names its length ([`read_member_header`]).
pub struct MemberHeader {
    bytes: [u8; HEADER_BYTES],
    length: usize,
}

impl MemberHeader {
    /// The bytes of the member after its header.
    pub fn rest(&self) -> usize {
        self.length - HEADER_BYTES
    }

    /// The whole member, compressed: the header and the rest of it from `reader`.
    pub fn read_rest<R: Read>(&self, reader: &mut R) -> io::Result<Vec<u8>> {
        let mut member = vec![0u8; self.length];
        member[..HEADER_BYTES].copy_from_slice(&self.bytes);
        reader.read_exact(&mut member[HEADER_BYTES..])?;
        Ok(member)
    }
}

/// The header of the next member of `reader`; `None` at the end of the input. The rest of the
/// member follows in `reader`: read it ([`MemberHeader::read_rest`]) or skip it
/// ([`MemberHeader::rest`] bytes).
pub fn read_member_header<R: Read>(reader: &mut R) -> io::Result<Option<MemberHeader>> {
    let mut header = [0u8; HEADER_BYTES];
    let mut filled = 0;
    while filled < HEADER_BYTES {
        match reader.read(&mut header[filled..]) {
            Ok(0) => break,
            Ok(read) => filled += read,
            Err(err) if err.kind() == io::ErrorKind::Interrupted => {}
            Err(err) => return Err(err),
        }
    }
    if filled == 0 {
        return Ok(None);
    }
    if !starts_with_member(&header[..filled]) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "a gzip member without its length follows the members that name theirs",
        ));
    }
    let length = u32::from_le_bytes(header[HEADER_PREFIX.len()..].try_into().unwrap()) as usize;
    if length < HEADER_BYTES + TRAILER_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("gzip member of {length} bytes is shorter than its header and trailer"),
        ));
    }
    Ok(Some(MemberHeader {
        bytes: header,
        length,
    }))
}

/// The text of one member from [`read_member`], its CRC-32 and length checked.
pub fn inflate_member(member: &[u8]) -> io::Result<Vec<u8>> {
    let size = member
        .len()
        .checked_sub(4)
        .map(|at| u32::from_le_bytes(member[at..].try_into().unwrap()) as usize)
        .unwrap_or(0);
    let mut text = Vec::with_capacity(size);
    let mut decoder = GzDecoder::new(member);
    decoder.read_to_end(&mut text)?;
    if !decoder.into_inner().is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "gzip member is followed by bytes beyond its length",
        ));
    }
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;

    fn lines(count: usize) -> Vec<u8> {
        let mut text = Vec::new();
        let mut state = 12345u64;
        for line in 0..count {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            text.extend_from_slice(
                format!("read{line}\tref{}\t{}\n", state >> 50, state >> 20).as_bytes(),
            );
        }
        text
    }

    fn written(text: &[u8], member_bytes: usize, write_bytes: usize) -> Vec<u8> {
        let mut writer = GzipMemberWriter::with_member_bytes(Vec::new(), member_bytes);
        for part in text.chunks(write_bytes.max(1)) {
            writer.write_all(part).unwrap();
        }
        writer.finish().unwrap()
    }

    fn members(file: &[u8]) -> Vec<Vec<u8>> {
        let mut reader = file;
        let mut members = Vec::new();
        while let Some(member) = read_member(&mut reader).unwrap() {
            members.push(member);
        }
        members
    }

    #[test]
    fn members_hold_whole_lines_and_read_back_as_one_gzip_text() {
        let text = lines(5000);
        let long_line = [vec![b'x'; 2000], b"\n".to_vec(), lines(10)].concat();
        for (text, member_bytes, write_bytes) in [
            (text.clone(), 1000, 37),
            (text.clone(), 1 << 20, 4096),
            (long_line, 100, 7),
            (b"no line end".to_vec(), 4, 3),
            (Vec::new(), 1000, 1),
        ] {
            let file = written(&text, member_bytes, write_bytes);
            let mut whole = Vec::new();
            MultiGzDecoder::new(&file[..])
                .read_to_end(&mut whole)
                .unwrap();
            assert_eq!(whole, text);
            assert!(starts_with_member(&file));
            let parts: Vec<Vec<u8>> = members(&file)
                .iter()
                .map(|member| inflate_member(member).unwrap())
                .collect();
            assert_eq!(parts.concat(), text);
            for part in &parts[..parts.len() - 1] {
                // Every member but the last ends at a line end unless a line outgrew it.
                assert!(part.ends_with(b"\n") || part.len() >= 16 * member_bytes);
            }
        }
        // 5000 lines of ~30 bytes in members of 1000 bytes.
        assert!(members(&written(&lines(5000), 1000, 37)).len() > 100);
    }

    #[test]
    fn members_of_any_data_read_as_one_text_and_can_be_skipped() {
        use std::io::BufReader;
        // Zeros, nothing, binary noise, and text: one member each.
        let mut state = 99u64;
        let noise: Vec<u8> = (0..300_000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 56) as u8
            })
            .collect();
        let parts = [vec![0u8; 2_000_000], Vec::new(), noise, lines(100)];
        let file: Vec<u8> = parts
            .iter()
            .flat_map(|part| member(part).unwrap())
            .collect();
        assert!(starts_with_member(&file));
        let mut text = Vec::new();
        MultiGzDecoder::new(&file[..])
            .read_to_end(&mut text)
            .unwrap();
        assert!(text == parts.concat());
        // Read the second and the fourth; skip the others by their length.
        let mut reader = BufReader::new(&file[..]);
        let mut kept = Vec::new();
        for i in 0..parts.len() {
            let header = read_member_header(&mut reader).unwrap().unwrap();
            if i % 2 == 1 {
                kept.push(inflate_member(&header.read_rest(&mut reader).unwrap()).unwrap());
            } else {
                let rest = header.rest() as u64;
                assert_eq!(
                    io::copy(&mut (&mut reader).take(rest), &mut io::sink()).unwrap(),
                    rest
                );
            }
        }
        assert!(read_member_header(&mut reader).unwrap().is_none());
        assert!(kept == [parts[1].clone(), parts[3].clone()]);
    }

    #[test]
    fn a_damaged_member_is_an_error() {
        let file = written(&lines(200), 1000, 50);
        let mut member = members(&file)[1].clone();
        let middle = member.len() / 2;
        member[middle] ^= 0x55;
        assert!(inflate_member(&member).is_err());
        let mut short = &file[..file.len() - 3];
        let result: io::Result<Vec<_>> =
            std::iter::from_fn(|| read_member(&mut short).transpose()).collect();
        assert!(result.is_err());
        let mut plain = Vec::new();
        let mut encoder = flate2::write::GzEncoder::new(&mut plain, Compression::fast());
        encoder.write_all(b"text\n").unwrap();
        encoder.finish().unwrap();
        assert!(!starts_with_member(&plain));
        let mut mixed = &[file.clone(), plain].concat()[..];
        let result: io::Result<Vec<_>> =
            std::iter::from_fn(|| read_member(&mut mixed).transpose()).collect();
        assert!(result.is_err());
    }

    fn texts(file: &[u8]) -> Vec<Vec<u8>> {
        members(file)
            .iter()
            .map(|member| inflate_member(member).unwrap())
            .collect()
    }

    #[test]
    fn text_over_the_limit_takes_several_members_of_whole_lines() {
        // Whole lines of at most 20 bytes; a longer line alone; short text is one member.
        let text = b"aaaa\nbbbbbbbbbb\ncccc\ndddddddddddddddddddddddd\nee\nff".to_vec();
        let parts = texts(&line_members(&text, 20).unwrap());
        assert_eq!(
            parts,
            [
                b"aaaa\nbbbbbbbbbb\n".to_vec(),
                b"cccc\n".to_vec(),
                b"dddddddddddddddddddddddd\n".to_vec(),
                b"ee\nff".to_vec()
            ]
        );
        assert_eq!(line_members(&text, 100).unwrap(), member(&text).unwrap());
        let many = lines(5000);
        let parts = texts(&line_members(&many, 1000).unwrap());
        assert_eq!(parts.concat(), many);
        assert!(parts
            .iter()
            .all(|part| part.len() <= 1000 && part.ends_with(b"\n")));
    }

    #[test]
    fn text_with_runs_of_zeros_reads_back_whole_in_members_of_the_limit() {
        // Bytes, short zero runs (compressed with the text), runs of at least ZERO_RUN_BYTES, and
        // runs longer than the longest run compressed once.
        let mut state = 7u64;
        let mut next = move |below: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % below
        };
        let mut steps: Vec<(bool, usize)> = Vec::new();
        for round in 0..300 {
            steps.push(match next(4) {
                0 => (false, next(300) as usize),
                1 => (true, next(100) as usize),
                2 => (true, (ZERO_RUN_BYTES + next(50_000)) as usize),
                _ if round % 60 == 0 => (true, (2 << ZERO_STREAM_BITS) + 12_345),
                _ => (false, 1 + next(5) as usize),
            });
        }
        let mut expected = Vec::new();
        for &(zeros, count) in &steps {
            if zeros {
                expected.resize(expected.len() + count, 0);
            } else {
                expected.extend((0..count).map(|i| 1 + (i % 7) as u8));
            }
        }
        let build = |steps: &[(bool, usize)]| {
            let mut text = ZeroRunText::default();
            for &(zeros, count) in steps {
                if zeros {
                    text.zeros(count);
                } else {
                    text.extend_from_slice(
                        &(0..count).map(|i| 1 + (i % 7) as u8).collect::<Vec<_>>(),
                    );
                }
            }
            text
        };
        for limit in [MEMBER_TEXT_LIMIT, 1 << 20, 100_003, 4096] {
            let file = build(&steps).into_members(limit).unwrap();
            let mut whole = Vec::new();
            MultiGzDecoder::new(&file[..])
                .read_to_end(&mut whole)
                .unwrap();
            assert!(whole == expected, "members of {limit}");
            let parts = texts(&file);
            assert_eq!(
                parts.len(),
                expected.len().div_ceil(limit),
                "members of {limit}"
            );
            for (part, expected) in parts.iter().zip(expected.chunks(limit)) {
                assert!(part == expected, "members of {limit}");
            }
        }
        // Runs far smaller than the text of the same length compressed.
        let zeros = build(&[(true, 50 << 20)])
            .into_members(MEMBER_TEXT_LIMIT)
            .unwrap();
        assert!(zeros.len() < 60_000, "{}", zeros.len());
        // Text of exactly two members; empty text is one empty member, as `member` writes it.
        let file = build(&[(false, 10), (true, 20_000), (false, 2)])
            .into_members(20_012 / 2)
            .unwrap();
        assert_eq!(texts(&file).len(), 2);
        let empty = ZeroRunText::default().into_members(4096).unwrap();
        assert_eq!(empty, member(&[]).unwrap());
        assert_eq!(
            texts(&build(&[(true, 3)]).into_members(4096).unwrap()),
            [vec![0; 3]]
        );
    }

    #[test]
    fn a_run_of_zeros_adds_the_crc_of_its_bytes() {
        for (text, zeros) in [
            (&b""[..], 0u64),
            (b"", 1),
            (b"abc", 7),
            (b"xyz\n", 4096),
            (b"", 1 << 20),
            (b"q", (1 << 21) + 3),
        ] {
            let mut combined = crc32fast::Hasher::new();
            combined.update(text);
            add_zeros_to_crc(&mut combined, zeros);
            let mut plain = crc32fast::Hasher::new();
            plain.update(text);
            plain.update(&vec![0; zeros as usize]);
            assert_eq!(combined.finalize(), plain.finalize(), "{zeros} zeros");
        }
    }
}
