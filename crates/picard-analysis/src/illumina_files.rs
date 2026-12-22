//! The metrics files of an Illumina run directory, and the read structure that cuts its cycles.
//!
//! A `TileMetricsOut.bin` is a version byte, a record size, and then that many bytes per record. A
//! version-two record is a lane, a tile and a metric code as unsigned shorts, and a float, all
//! little-endian. The basecall, filter and locs files are read by `illumina_reader`.
//!
//! Ported from `picard.illumina.parser.readers.TileMetricsOutReader`,
//! `picard.illumina.parser.readers.EmpiricalPhasingMetricsOutReader` and
//! `picard.illumina.parser.ReadStructure` in Picard 3.5.0.

/// One record of a tile metrics file. A version-three one has no code but a type, `t` for the
/// tile's cluster count and `r` for one of its reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TileMetric {
    pub lane: u16,
    pub tile: i32,
    pub code: u16,
    pub kind: u8,
    pub value: f32,
}

/// A tile metrics file. Version three gives the density once, in the header.
#[derive(Debug, Clone, PartialEq)]
pub struct TileMetrics {
    pub version: u8,
    pub density: f32,
    pub records: Vec<TileMetric>,
}

/// `MMapBackedIteratorFactory.checkFactoryVars`, for the file at `path`.
fn check_header(path: &str, bytes: &[u8], header: usize) -> Result<(), String> {
    if header > bytes.len() {
        return Err(format!(
            "picard.PicardException: Header size({header}) is greater than file size({}) for file {}",
            bytes.len(),
            crate::fingerprint::reference_path(path)
        ));
    }
    Ok(())
}

/// `TileMetricsOutReader` over a whole file: the refusal is the exception it throws. A version-three
/// record ends in four bytes it does not read.
pub fn parse_tile_metrics(path: &str, bytes: &[u8]) -> Result<TileMetrics, String> {
    check_header(path, bytes, 1)?;
    let version = bytes[0];
    let (header, size) = match version {
        2 => (2, 10),
        3 => (6, 15),
        _ => {
            return Err(
                "java.lang.NullPointerException: Cannot read field \"headerSize\" because \
                 \"this.version\" is null"
                    .to_string(),
            )
        }
    };
    check_header(path, bytes, header)?;
    if usize::from(bytes[1]) != size {
        return Err(format!(
            "picard.PicardException: TileMetricsOutReader expects the record size to be {size}.  \
             Actual Record Size in Header({})",
            bytes[1]
        ));
    }
    let records = bytes[header..].chunks_exact(size).map(|record| {
        let short = |at| u16::from_le_bytes([record[at], record[at + 1]]);
        if version == 2 {
            TileMetric {
                lane: short(0),
                tile: i32::from(short(2)),
                code: short(4),
                kind: 0,
                value: f32::from_bits(int(record, 6)),
            }
        } else {
            TileMetric {
                lane: short(0),
                tile: int(record, 2) as i32,
                code: 0,
                kind: record[6],
                value: f32::from_bits(int(record, 7)),
            }
        }
    });
    Ok(TileMetrics {
        version,
        density: match version {
            3 => f32::from_bits(int(bytes, 2)),
            _ => 0.0,
        },
        records: records.collect(),
    })
}

/// One tile's weights in a cycle's `EmpiricalPhasingMetricsOut.bin`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhasingMetric {
    pub lane: u16,
    pub tile: i32,
    pub phasing: f32,
    pub prephasing: f32,
}

/// `EmpiricalPhasingMetricsOutReader`: a header of two bytes, which it does not check, then a lane,
/// a tile, a cycle and the two weights.
pub fn parse_phasing_metrics(path: &str, bytes: &[u8]) -> Result<Vec<PhasingMetric>, String> {
    check_header(path, bytes, 2)?;
    let records = bytes[2..].as_chunks::<16>().0.iter();
    let records = records.map(|record| PhasingMetric {
        lane: u16::from_le_bytes([record[0], record[1]]),
        tile: int(record, 2) as i32,
        phasing: f32::from_bits(int(record, 8)),
        prephasing: f32::from_bits(int(record, 12)),
    });
    Ok(records.collect())
}

fn int(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes([bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]])
}

/// One segment of a read structure: how many cycles, and what they are for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Segment {
    pub cycles: usize,
    pub kind: SegmentKind,
}

/// `ReadType`: what a segment's cycles become.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegmentKind {
    /// A read that is written out.
    Template,
    /// A barcode, which is read and not written as a read.
    Barcode,
    /// A molecular index.
    MolecularIndex,
    /// Cycles nobody reads.
    Skip,
}

/// `ReadDescriptor.toString`: `8B`.
impl std::fmt::Display for Segment {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let letter = match self.kind {
            SegmentKind::Template => 'T',
            SegmentKind::Barcode => 'B',
            SegmentKind::MolecularIndex => 'M',
            SegmentKind::Skip => 'S',
        };
        write!(f, "{}{letter}", self.cycles)
    }
}

/// `ReadStructure`: `4T`, `2T2B`, `4T8B4T`, and so on.
///
/// The letters are the reference's: `T`, `B`, `M` and `S`. A structure with a letter it does not
/// know, a small one among them, or a segment with no count or a count of 0, is not a structure.
pub fn parse_read_structure(text: &str) -> Option<Vec<Segment>> {
    let mut segments = Vec::new();
    let mut digits = String::new();
    for character in text.chars() {
        if character.is_ascii_digit() {
            digits.push(character);
            continue;
        }
        let kind = match character {
            'T' => SegmentKind::Template,
            'B' => SegmentKind::Barcode,
            'M' => SegmentKind::MolecularIndex,
            'S' => SegmentKind::Skip,
            _ => return None,
        };
        let cycles = digits.parse::<i32>().ok().filter(|cycles| *cycles > 0)?;
        digits.clear();
        let cycles = cycles as usize;
        segments.push(Segment { cycles, kind });
    }
    if !digits.is_empty() || segments.is_empty() {
        return None;
    }
    Some(segments)
}

/// How many cycles a structure asks for, which is what decides whether a directory is complete.
pub fn total_cycles(structure: &[Segment]) -> usize {
    structure.iter().map(|segment| segment.cycles).sum()
}

/// The cycles of each segment, one-based, in order.
pub fn segment_cycles(structure: &[Segment]) -> Vec<Vec<usize>> {
    let mut cycle = 1;
    let mut out = Vec::new();
    for segment in structure {
        out.push((cycle..cycle + segment.cycles).collect());
        cycle += segment.cycles;
    }
    out
}

#[cfg(test)]
mod tile_metrics_record_size {
    use super::parse_tile_metrics;

    /// A record size of 0 would never advance; Java refuses anything but 10, and at version three
    /// but 15 (TileMetricsOutReader.java:57).
    #[test]
    fn only_a_version_s_own_records_are_read() {
        let mut bytes = vec![2u8, 10];
        bytes.extend_from_slice(&[1, 0, 2, 0, 100, 0, 0, 0, 128, 63]);
        let parse = |bytes: &[u8]| parse_tile_metrics("/run/TileMetricsOut.bin", bytes);
        assert_eq!(parse(&bytes).expect("ten").records.len(), 1);
        for size in [0, 6, 15] {
            bytes[1] = size;
            assert_eq!(
                parse(&bytes).unwrap_err(),
                format!(
                    "picard.PicardException: TileMetricsOutReader expects the record size to be \
                     10.  Actual Record Size in Header({size})"
                )
            );
        }
        // The head of a NovaSeq run's file in Picard's tests: a density, and tiles of no lane.
        let mut bytes = vec![3u8, 15, 0x26, 0xdf, 0xb0, 0x3f];
        bytes.extend_from_slice(&[0; 15]);
        bytes.extend_from_slice(&[
            1, 0, 0x35, 8, 0, 0, b't', 0, 0xc0, 0x79, 0x4a, 0x5c, 0x45, 0x2c, 0x4a,
        ]);
        let read = parse(&bytes).expect("fifteen");
        assert_eq!((read.version, read.density), (3, 1.38181));
        assert_eq!((read.records[1].lane, read.records[1].tile), (1, 2101));
        assert_eq!(
            (read.records[1].kind, read.records[1].value),
            (b't', 4091904.0)
        );
        assert!(parse(&bytes[..5]).is_err());
    }
}
