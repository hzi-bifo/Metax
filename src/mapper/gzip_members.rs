//! Gzip files written as independent members of whole lines, each naming its own length in an
//! extra-field subfield of its header, so that a reader can split the file into members without
//! decompressing it and decompress the members on several threads. Any gzip reader reads such
//! a file as the one text it holds: a gzip file may hold several members, and readers skip extra
//! subfields they do not know (RFC 1952).

use std::io::{self, Read, Write};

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

/// Text one member holds at most when data is cut into several ([`members`], [`line_members`]),
/// well below the 4 GiB a member can name.
pub const MEMBER_TEXT_LIMIT: usize = 1 << 30;

/// `data` compressed as one member (as [`member`]) per `piece` bytes, the last one shorter; data
/// of at most `piece` bytes, empty data too, is one member.
pub fn members(data: &[u8], piece: usize) -> io::Result<Vec<u8>> {
    if data.len() <= piece {
        return member(data);
    }
    let mut members = Vec::new();
    for part in data.chunks(piece) {
        members.extend(member(part)?);
    }
    Ok(members)
}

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
    let size = u32::try_from(data.len())
        .map_err(|_| io::Error::other("gzip member text does not fit in 4 GiB"))?;
    member.clear();
    member.extend_from_slice(&HEADER_PREFIX);
    member.extend_from_slice(&[0; 4]);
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
    member.extend_from_slice(&crc.sum().to_le_bytes());
    member.extend_from_slice(&size.to_le_bytes());
    let length = u32::try_from(member.len())
        .map_err(|_| io::Error::other("gzip member does not fit in 4 GiB"))?;
    member[HEADER_PREFIX.len()..HEADER_BYTES].copy_from_slice(&length.to_le_bytes());
    Ok(())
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

    #[test]
    fn data_over_the_limit_takes_several_members_of_pieces_or_whole_lines() {
        let texts = |file: &[u8]| -> Vec<Vec<u8>> {
            members(file)
                .iter()
                .map(|member| inflate_member(member).unwrap())
                .collect()
        };
        // Pieces of 4 bytes, the last shorter; at most one piece, or nothing, is one member.
        let data: Vec<u8> = (0..10).collect();
        assert_eq!(
            texts(&super::members(&data, 4).unwrap()),
            [vec![0, 1, 2, 3], vec![4, 5, 6, 7], vec![8, 9]]
        );
        assert_eq!(super::members(&data, 10).unwrap(), member(&data).unwrap());
        assert_eq!(super::members(&[], 4).unwrap(), member(&[]).unwrap());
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
}
