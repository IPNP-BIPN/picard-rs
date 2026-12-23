//! The clusters of an Illumina run, as `picard.illumina.parser.IlluminaDataProvider` hands them
//! out for a per-tile `.bcl` run, and `NewIlluminaDataProvider` for a NovaSeq's `.cbcl` files: per
//! tile, per cluster, the bases and qualities of each output read, the filter's verdict and the
//! position.
//!
//! Ported from `picard.illumina.parser.IlluminaDataProviderFactory`, `IlluminaDataProvider`,
//! `NewIlluminaDataProvider`, `BclParser`, `BaseBclReader`, `CbclReader`, `FilterParser`,
//! `LocsFileReader` and `BclQualityEvaluationStrategy` at tag 3.5.0. A basecall byte's low two bits
//! are the base and its high six the quality, a byte of zero is a no-call (`N`), and every quality
//! is raised to at least `minimum_quality` (Illumina's alleged minimum, two). A position is
//! `Math.round(coordinate * 10 + 1000)` in float arithmetic.
//!
//! The multi-tile layout (a NextSeq's `<cycle>.bcl.bgzf`) is not read: such a lane is refused as
//! one without base calls.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use crate::illumina_dir::{
    cbcl_files, long_lane, per_tile_files, CbclFiles, Layout, PerTilePerCycle,
};

/// One cluster.
#[derive(Debug, Clone)]
pub struct Cluster {
    pub tile: i32,
    pub x: i32,
    pub y: i32,
    pub pf: bool,
    /// Per output read, its bases and qualities.
    pub reads: Vec<(Vec<u8>, Vec<u8>)>,
}

/// `AbstractIlluminaPositionFileReader.posToQSeqCoord`.
pub fn qseq_coordinate(pos: f32) -> i32 {
    let value = pos * 10.0 + 1000.0;
    (value + 0.5).floor() as i32
}

fn absolute(path: &std::path::Path) -> String {
    std::path::absolute(path)
        .unwrap_or_else(|_| path.to_path_buf())
        .display()
        .to_string()
}

fn u32_at(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes([bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]])
}

/// The file read whole, a missing or unreadable one being `IOUtil`'s refusal.
fn read(path: &std::path::Path) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| {
        format!(
            "picard.PicardException: IOException opening cluster binary file {}: {e}",
            path.display()
        )
    })
}

/// The file's bytes, inflated when its name ends in `.gz`, as `BclReader` and `IOUtil` open it.
pub fn inflated(path: &std::path::Path) -> Result<Vec<u8>, String> {
    use std::io::Read;
    let bytes = read(path)?;
    // shortcut: `IOUtil` also opens a `.bz2`, which nothing here writes; add a decoder if a run has
    // one.
    if path.extension().is_some_and(|e| e == "bz2") {
        return Err(format!("picard-rs does not read bzip2: {}", path.display()));
    }
    if path.extension().is_none_or(|e| e != "gz") {
        return Ok(bytes);
    }
    let mut out = Vec::new();
    match flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_end(&mut out) {
        Ok(_) => Ok(out),
        Err(e) => Err(format!(
            "htsjdk.samtools.util.RuntimeIOException: Error reading {}: {e}",
            path.display()
        )),
    }
}

/// `MMapBackedIteratorFactory`'s header check and `assertTotalElementsEqual`.
fn elements(
    bytes: &[u8],
    header: usize,
    size: usize,
    expected: u64,
    path: &std::path::Path,
) -> Result<(), String> {
    if bytes.len() < header {
        return Err(format!(
            "picard.PicardException: Header size({header}) is greater than file size({}) for file {}",
            bytes.len(),
            absolute(path)
        ));
    }
    let found = ((bytes.len() - header) / size) as u64;
    if found != expected {
        return Err(format!(
            "picard.PicardException: Expected {expected} elements in file but found {found} elements! File({})",
            absolute(path)
        ));
    }
    if !(bytes.len() - header).is_multiple_of(size) {
        return Err(format!(
            "picard.PicardException: Malformed file, expected {} bytes in file, found {} bytes for file({})",
            header as u64 + expected * size as u64,
            bytes.len(),
            absolute(path)
        ));
    }
    Ok(())
}

/// `FilterFileReader`: four zero bytes, version three, a count, a byte per cluster.
fn filter(path: &std::path::Path) -> Result<Vec<bool>, String> {
    let bytes = read(path)?;
    if bytes.len() < 12 {
        return elements(&bytes, 12, 1, 0, path).map(|_| Vec::new());
    }
    if let Some(i) = bytes[..4].iter().position(|&b| b != 0) {
        return Err(format!(
            "picard.PicardException: The first four bytes of a Filter File should be 0 but byte {i} was {} in file {}",
            bytes[i] as i8,
            absolute(path)
        ));
    }
    let version = u32_at(&bytes, 4) as i32;
    if version != 3 {
        return Err(format!(
            "picard.PicardException: Expected version is 3 but version found was {version} in file {}",
            absolute(path)
        ));
    }
    let count = u32_at(&bytes, 8);
    elements(&bytes, 12, 1, u64::from(count), path)?;
    Ok(bytes[12..].iter().map(|b| b & 1 == 1).collect())
}

/// `LocsFileReader`: a one, a float 1.0, a count, and a pair of floats per cluster.
pub fn locs(path: &std::path::Path) -> Result<Vec<(f32, f32)>, String> {
    let bytes = read(path)?;
    if bytes.len() < 12 {
        return elements(&bytes, 12, 4, 0, path).map(|_| Vec::new());
    }
    let first = u32_at(&bytes, 0) as i32;
    if first != 1 || f32::from_le_bytes(bytes[4..8].try_into().expect("four bytes")) != 1.0 {
        let version = if first != 1 { "1" } else { "1.0" };
        return Err(format!(
            "picard.PicardException: First header byte of locs files should be {version} value found({first})"
        ));
    }
    let count = u32_at(&bytes, 8) as usize;
    elements(&bytes, 12, 4, 2 * count as u64, path)?;
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let at = 12 + i * 8;
        let x = f32::from_le_bytes([bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]]);
        let y = f32::from_le_bytes([bytes[at + 4], bytes[at + 5], bytes[at + 6], bytes[at + 7]]);
        out.push((x, y));
    }
    Ok(out)
}

/// `ClocsFileReader`: a byte, a bin count, then per 25-pixel bin a cluster count and a byte pair
/// per cluster, tenths of a pixel from the bin's corner. 82 bins make a row of the 2048-wide image.
fn clocs(path: &std::path::Path) -> Result<Vec<(f32, f32)>, String> {
    const BLOCK: f32 = 25.0;
    const BINS_IN_ROW: u64 = 82;
    let bytes = read(path)?;
    if bytes.len() < 5 {
        return elements(&bytes, 5, 1, 0, path).map(|_| Vec::new());
    }
    let bins = u64::from(u32_at(&bytes, 1));
    let mut rest = bytes[5..].iter().copied();
    let mut next = || {
        rest.next()
            .ok_or("java.util.NoSuchElementException".to_string())
    };
    let (mut x_offset, mut y_offset) = (0f32, 0f32);
    let mut bin = 0u64;
    let mut in_bin = next()?;
    let mut current = 0u8;
    let mut out = Vec::new();
    loop {
        // `checkAndAdvanceBin`, a loop so empty bins are skipped.
        while current >= in_bin && bin < bins {
            if (bin + 1).is_multiple_of(BINS_IN_ROW) {
                x_offset = 0.0;
                y_offset += BLOCK;
            } else {
                x_offset += BLOCK;
            }
            bin += 1;
            if bin < bins {
                in_bin = next()?;
                current = 0;
            }
        }
        // `hasNext`.
        if current >= in_bin && (bin as i64) >= bins as i64 - 1 {
            break;
        }
        let x = f32::from(next()?) / 10.0 + x_offset;
        let y = f32::from(next()?) / 10.0 + y_offset;
        out.push((x, y));
        current = current.saturating_add(1);
    }
    let at = bytes.len() - rest.len();
    if at < bytes.len() {
        return Err(format!(
            "picard.PicardException: Read the number of expected bins( {bins}) but still had more elements in file( {}) ",
            absolute(path)
        ));
    }
    Ok(out)
}

/// `PosFileReader`: a whitespace-separated x and y per line, neither negative.
fn pos(path: &std::path::Path) -> Result<Vec<(f32, f32)>, String> {
    let text = String::from_utf8_lossy(&inflated(path)?).into_owned();
    let mut out = Vec::new();
    for (number, line) in text.lines().enumerate() {
        let values: Vec<&str> = line.split_whitespace().collect();
        if values.is_empty() {
            continue;
        }
        let at = || {
            format!(
                "pos file( {} ) on line number( {} ) with current line = {line}",
                path.display(),
                number + 1
            )
        };
        if values.len() != 2 {
            return Err(format!(
                "picard.PicardException: Pos file number of values != 2, found ({}){}",
                values.len(),
                at()
            ));
        }
        // shortcut: Rust's float parsing, which refuses Java's `1f` and hex forms.
        match (values[0].parse::<f32>(), values[1].parse::<f32>()) {
            (Ok(x), Ok(y)) if x >= 0.0 && y >= 0.0 => out.push((x, y)),
            _ => {
                return Err(format!(
                    "picard.PicardException: Bad x or y value in {}",
                    at()
                ))
            }
        }
    }
    Ok(out)
}

/// `PerTileParser`'s refusal of a tile it has no file for.
fn no_file(tile: i32, files: &std::collections::BTreeMap<i32, std::path::PathBuf>) -> String {
    let keys: Vec<String> = files.keys().map(i32::to_string).collect();
    format!(
        "picard.PicardException: PerTileParser does not contain key({tile}) keys available ({})",
        keys.join(",")
    )
}

/// Reads a file of positions: [`locs`], [`clocs`] or [`pos`].
type ReadPositions = fn(&Path) -> Result<Vec<(f32, f32)>, String>;

/// A lane as `IlluminaDataProviderFactory` opens it: of each data type asked for, the files of the
/// first format in `DATA_TYPE_TO_PREFERRED_FORMATS` that the lane has files of.
pub struct Run {
    layout: Layout,
    bcl: PerTilePerCycle,
    cbcl: CbclFiles,
    filters: BTreeMap<i32, PathBuf>,
    positions: BTreeMap<i32, PathBuf>,
    read_positions: ReadPositions,
    /// `getAvailableTiles`.
    pub tiles: Vec<i32>,
}

impl Run {
    /// The factory's constructor. `wanted` holds names of `IlluminaDataType`; `barcodes` is where
    /// `Barcodes` are read from.
    pub fn new(
        basecalls: &Path,
        lane: i32,
        wanted: &[&str],
        barcodes: &Path,
    ) -> Result<Run, String> {
        let layout = Layout::new(basecalls);
        let calls_dir = basecalls.join(long_lane(lane));
        let places_dir = layout.intensities.join(long_lane(lane));
        let asks = |kind: &str| wanted.contains(&kind);
        // The formats chosen, in `SupportedIlluminaFormat` order: the extension, and the tiles, but
        // for a format that does not say which it has (`checkTileCount`).
        let mut formats: Vec<(&str, Option<Vec<i32>>)> = Vec::new();
        let mut unmatched: Vec<&str> = Vec::new();

        let cbcl = cbcl_files(&calls_dir, lane);
        let mut bcl = PerTilePerCycle {
            extension: ".bcl".to_string(),
            base: calls_dir.clone(),
            files: BTreeMap::new(),
        };
        if asks("BaseCalls") || asks("QualityScores") {
            bcl = PerTilePerCycle::bcl(&calls_dir, lane)?;
            if bcl.files_available() {
                let mut tiles: Vec<i32> =
                    bcl.files.values().flat_map(|m| m.keys().copied()).collect();
                tiles.sort_unstable();
                tiles.dedup();
                formats.push((&bcl.extension, Some(tiles)));
            } else if !cbcl.is_empty() {
                formats.push((".cbcl", None));
            } else {
                unmatched.extend(["BaseCalls", "QualityScores"]);
            }
        }

        let tile_locs = per_tile_files(&places_dir, lane, ".locs");
        let run_locs = Some(layout.intensities.join("s.locs")).filter(|path| path.exists());
        let tile_clocs = per_tile_files(&places_dir, lane, ".clocs");
        let mut positions = per_tile_files(&layout.intensities, lane, "_pos.txt");
        let mut read_positions: ReadPositions = pos;
        if asks("Position") {
            if run_locs.is_some() || !tile_locs.is_empty() {
                let named = tile_locs.keys().copied().collect();
                formats.push((".locs", run_locs.is_none().then_some(named)));
                (positions, read_positions) = (tile_locs, locs);
            } else if !tile_clocs.is_empty() {
                formats.push((".clocs", Some(tile_clocs.keys().copied().collect())));
                (positions, read_positions) = (tile_clocs, clocs);
            } else if !positions.is_empty() {
                formats.push(("_pos.txt", Some(positions.keys().copied().collect())));
            } else {
                unmatched.push("Position");
            }
        } else {
            positions.clear();
        }

        let filters = per_tile_files(&calls_dir, lane, ".filter");
        if asks("PF") {
            match filters.is_empty() {
                true => unmatched.push("PF"),
                false => formats.push((".filter", Some(filters.keys().copied().collect()))),
            }
        }
        if asks("Barcodes") {
            let files = per_tile_files(barcodes, lane, "_barcode.txt");
            match files.is_empty() {
                true => unmatched.push("Barcodes"),
                false => formats.push(("_barcode.txt", Some(files.keys().copied().collect()))),
            }
        }
        // `findUnmatchedTypes`, in the order asked for: Picard's is that of a `HashSet` of enums,
        // which their identity hashes decide.
        if !unmatched.is_empty() {
            let unmatched: Vec<&str> = (wanted.iter().copied())
                .filter(|kind| unmatched.contains(kind))
                .collect();
            return Err(format!(
                "picard.PicardException: Could not find a format with available files for the following data types: {}",
                unmatched.join(", ")
            ));
        }

        // `getActualTiles`, then the sort by `TILE_NUMBER_COMPARATOR`.
        let mut counted = formats.iter().filter_map(|(_, tiles)| tiles.as_ref());
        let mut tiles = counted.next().cloned().unwrap_or_default();
        if counted.any(|other| *other != tiles) {
            let summary = |(extension, tiles): &(&str, Option<Vec<i32>>)| {
                let tiles: Vec<String> = tiles.iter().flatten().map(i32::to_string).collect();
                format!("{extension}({})", tiles.join(", "))
            };
            let all: Vec<String> = formats[..1].iter().chain(&formats).map(summary).collect();
            return Err(format!(
                "picard.PicardException: Formats do not have the same number of tiles! {}",
                all.join(", ")
            ));
        }
        if tiles.is_empty() {
            return Err(format!(
                "picard.PicardException: No available tiles were found, make sure that {} has a lane {lane}",
                crate::fingerprint::reference_path(&basecalls.display().to_string()),
            ));
        }
        tiles.sort_by(crate::basecalls_converter::tile_order);
        // `setTilesForPerRunFile`: the run's one `s.locs` stands for every tile.
        if let (Some(run_locs), true) = (run_locs, asks("Position")) {
            positions = tiles.iter().map(|tile| (*tile, run_locs.clone())).collect();
        }
        Ok(Run {
            layout,
            bcl,
            cbcl,
            filters,
            positions,
            read_positions,
            tiles,
        })
    }

    /// `makeDataProvider(tile)` drained: every cluster of the tile, `reads` being each output
    /// read's cycles.
    pub fn clusters(
        &self,
        tile: i32,
        reads: &[Vec<i32>],
        minimum_quality: u8,
    ) -> Result<Vec<Cluster>, String> {
        let tile = self.tile(tile, reads, minimum_quality)?;
        Ok((0..tile.len()).map(|i| tile.cluster(i)).collect())
    }

    /// `makeDataProvider(tile)`: the tile's files read, its clusters decoded one at a time by
    /// [`Tile::cluster`].
    pub fn tile(&self, tile: i32, reads: &[Vec<i32>], minimum_quality: u8) -> Result<Tile, String> {
        if !self.cbcl.is_empty() {
            return self.cbcl_tile(tile, reads);
        }
        let cycles: Vec<i32> = reads.iter().flatten().copied().collect();
        let available = self.bcl.files.len();
        if cycles.iter().any(|c| !self.bcl.files.contains_key(c)) {
            return Err(format!(
                "picard.PicardException: Expected CycledIlluminaFileMap to contain {} cycles but only {available} were found!",
                cycles.len()
            ));
        }
        // `CycleIlluminaFileMap.assertValid`, which counts the tiles of the lowest cycle alone.
        if let Some(first) = cycles.iter().min().and_then(|c| self.bcl.files.get(c)) {
            let found = self.tiles.iter().filter(|t| first.contains_key(t)).count();
            if found != self.tiles.len() {
                return Err(format!(
                    "picard.PicardException: Expected CycledIlluminaFileMap to contain {} tiles but only {found} were found!",
                    self.tiles.len()
                ));
            }
        }
        // `BclReader`: every cycle's file there, its header whole and its count its length.
        let read_bcl = |index: usize, cycle: i32| -> Result<Vec<u8>, String> {
            let path = self.bcl.files.get(&cycle).and_then(|m| m.get(&tile)).ok_or_else(|| {
                format!("htsjdk.samtools.util.RuntimeIOException: Could not find BCL file for cycle {index}")
            })?;
            let bytes = inflated(path).map_err(|_| {
                format!(
                    "picard.PicardException: File not found: ({})",
                    path.display()
                )
            })?;
            if bytes.len() < 4 {
                return Err(format!(
                    "htsjdk.samtools.util.RuntimeIOException: BCL {} has invalid header structure.",
                    absolute(path)
                ));
            }
            // `assertProperFileStructure`, of a file whose length says how many clusters it holds.
            let count = u32_at(&bytes, 0) as i32;
            let plain = self.bcl.extension == ".bcl";
            if plain && i64::from(count) != bytes.len() as i64 - 4 {
                return Err(format!(
                    "picard.PicardException: Expected {count} in file {} but found {}",
                    absolute(path),
                    bytes.len() - 4
                ));
            }
            Ok(bytes)
        };
        let of = |files: &BTreeMap<i32, PathBuf>| {
            files
                .get(&tile)
                .cloned()
                .ok_or_else(|| no_file(tile, files))
        };
        let pf = filter(&of(&self.filters)?)?;
        let positions = match self.positions.is_empty() {
            true => Vec::new(),
            false => (self.read_positions)(&of(&self.positions)?)?,
        };
        // shortcut: a tile's BCLs are held whole, a byte per cluster per cycle (12 MB for 200,000
        // clusters of 58 cycles); read them a block of clusters at a time if tiles grow far past that.
        let data = cycles
            .iter()
            .enumerate()
            .map(|(index, &cycle)| read_bcl(index, cycle))
            .collect::<Result<Vec<_>, _>>()?;
        // The clusters are counted by the first BCL, or by the filter file when no cycle is read
        // (a provider of PF and positions alone).
        let count = match data.first() {
            Some(d) => d.len() - 4,
            None => pf.len(),
        };
        Ok(Tile {
            tile,
            count,
            lengths: reads.iter().map(Vec::len).collect(),
            minimum_quality,
            data,
            bins: Vec::new(),
            pf,
            positions,
        })
    }

    /// `NewIlluminaDataProvider` over one `CbclReader`: the clusters that passed the filter, whose
    /// calls are a nibble each in the block the tile has in every cycle's file.
    fn cbcl_tile(&self, tile: i32, reads: &[Vec<i32>]) -> Result<Tile, String> {
        let pf = filter(self.filters.get(&tile).ok_or_else(|| {
            format!("picard.PicardException: Filter file for tile {tile} does not exist.")
        })?)?;
        let positions = locs(&self.layout.intensities.join("s.locs"))?;
        let positions: Vec<_> = (positions.into_iter().zip(&pf))
            .filter_map(|(place, passed)| passed.then_some(place))
            .collect();
        let mut count = positions.len();
        let (mut data, mut bins) = (Vec::new(), Vec::new());
        let cycles: Vec<i32> = reads.iter().flatten().copied().collect();
        for (index, surfaces) in cbcl_headers(&self.cbcl, &cycles)?.into_iter().enumerate() {
            let found = surfaces.into_iter().rev().find_map(|(path, header)| {
                let at = header.tiles.iter().rposition(|t| t.tile == tile)?;
                Some((path, header, at))
            });
            // The tile in no file leaves `cycleData[0]` null.
            let (path, header, at) =
                found.ok_or_else(|| "java.lang.NullPointerException".to_string())?;
            let mut calls = header.block(path, at, index + 1)?;
            let known = |call: &u8| *call == 0 || usize::from(call >> 2) < header.bins.len();
            if header.bins.len() < 4 && !calls.iter().all(known) {
                return Err("java.lang.ArrayIndexOutOfBoundsException".to_string());
            }
            if !header.pf_only {
                let mut passed = pf.iter();
                calls.retain(|_| passed.next().is_some_and(|passed| *passed));
            }
            count = count
                .min(calls.len())
                .min(header.tiles[at].clusters as usize);
            data.push(calls);
            bins.push(header.bins);
        }
        Ok(Tile {
            tile,
            count,
            lengths: reads.iter().map(Vec::len).collect(),
            minimum_quality: 0,
            data,
            bins,
            pf: vec![true; count],
            positions,
        })
    }
}

/// `CbclReader.readHeader`: per cycle read, each surface's file and what its header says.
pub fn cbcl_headers<'a>(
    files: &'a CbclFiles,
    cycles: &[i32],
) -> Result<Vec<Vec<(&'a Path, CbclHeader)>>, String> {
    let mut headers: Vec<Vec<(&Path, CbclHeader)>> = cycles.iter().map(|_| Vec::new()).collect();
    for (surface, files) in files {
        for (index, cycle) in cycles.iter().enumerate() {
            let path = files.get(cycle).ok_or_else(|| {
                format!(
                    "picard.PicardException: Expected cbcl file for surface {surface} cycle {} but it was not found.",
                    index + 1
                )
            })?;
            headers[index].push((path, CbclHeader::read(path)?));
        }
    }
    Ok(headers)
}

/// What a `.cbcl` file says before its blocks.
pub struct CbclHeader {
    /// Its length, which is where the first tile's block is.
    pub size: u64,
    /// The quality that each value of a call's high two bits stands for.
    bins: Vec<u8>,
    pub tiles: Vec<CbclTile>,
    /// Whether the clusters that failed the filter were left out.
    pf_only: bool,
}

/// One tile's gzip block in a `.cbcl` file.
pub struct CbclTile {
    pub tile: i32,
    clusters: u32,
    inflated: u32,
    pub deflated: u32,
}

impl CbclHeader {
    pub fn read(path: &Path) -> Result<CbclHeader, String> {
        use std::io::Read;
        let invalid = |class: &str| {
            let name = absolute(path);
            format!("{class}: BCL {name} has invalid header structure.")
        };
        let mut file = std::fs::File::open(path).map_err(|_| {
            format!(
                "picard.PicardException: File not found: ({})",
                absolute(path)
            )
        })?;
        let mut first = [0; 6];
        file.read_exact(&mut first)
            .map_err(|_| invalid("htsjdk.samtools.util.RuntimeIOException"))?;
        let size = u32_at(&first, 2);
        let malformed = || invalid("picard.PicardException");
        let mut rest = vec![0; size.checked_sub(6).ok_or_else(malformed)? as usize];
        file.read_exact(&mut rest).map_err(|_| malformed())?;
        let mut rest = &rest[..];
        let bits = rest.split_off(..2).ok_or_else(malformed)?;
        if bits[0] != 2 && bits[0] != bits[1] {
            return Err(format!(
                "picard.PicardException: CBCL data not encoded in nibbles. (not currently supported) bitsPerBasecall : {} bitsPerQualityScore : {}",
                bits[0] as i8, bits[1] as i8
            ));
        }
        let mut int = || Some(u32::from_le_bytes(*rest.split_off(..4)?.first_chunk()?));
        // A bin is a pair: the quality it was made of, which nothing reads, and the one it is.
        let bins = (0..int().ok_or_else(malformed)?)
            .map(|_| int().and(int()).map(|quality| quality as u8))
            .collect::<Option<Vec<u8>>>();
        let tiles = (0..int().ok_or_else(malformed)?)
            .map(|_| {
                Some(CbclTile {
                    tile: int()? as i32,
                    clusters: int()?,
                    inflated: int()?,
                    deflated: int()?,
                })
            })
            .collect::<Option<Vec<CbclTile>>>();
        Ok(CbclHeader {
            size: u64::from(size),
            bins: bins.ok_or_else(malformed)?,
            tiles: tiles.ok_or_else(malformed)?,
            pf_only: *rest.first().ok_or_else(malformed)? == 1,
        })
    }

    /// `cacheTile`: the calls of the tile at `at`, a byte each. `cycle` is counted among the
    /// cycles that are read, as Picard's message has it.
    fn block(&self, path: &Path, at: usize, cycle: usize) -> Result<Vec<u8>, String> {
        use std::io::{Read, Seek};
        let tile = &self.tiles[at];
        let before: u64 = self.tiles[..at].iter().map(|t| u64::from(t.deflated)).sum();
        let mut deflated = vec![0; tile.deflated as usize];
        (std::fs::File::open(path))
            .and_then(|mut file| {
                file.seek(std::io::SeekFrom::Start(self.size + before))?;
                file.read_exact(&mut deflated)
            })
            .map_err(|_| {
                format!(
                    "picard.PicardException: Error while reading from BCL file for cycle {cycle}. Offending file on disk is {}",
                    absolute(path)
                )
            })?;
        let mut calls = Vec::with_capacity(tile.inflated as usize);
        if tile.inflated > 0 {
            let read = flate2::read::MultiGzDecoder::new(&deflated[..])
                .take(u64::from(tile.inflated))
                .read_to_end(&mut calls);
            if read.is_err() {
                return Err(format!(
                    "picard.PicardException: Unexpected end of file {} this file is likely corrupt or truncated. We have read {} and were expecting to read {}",
                    absolute(path),
                    calls.len(),
                    tile.inflated
                ));
            }
            if calls.len() != tile.inflated as usize {
                return Err(format!(
                    "picard.PicardException: Error while decompressing from BCL file for cycle {cycle}. Offending file on disk is {}",
                    absolute(path)
                ));
            }
        }
        Ok(calls.iter().flat_map(|b| [b & 0xf, b >> 4]).collect())
    }
}

/// One tile's files as read: a byte per cluster per cycle, the filter's verdicts and the positions.
/// A `.cbcl` tile's byte is a nibble, and `bins` has the qualities its high two bits stand for.
pub struct Tile {
    pub tile: i32,
    count: usize,
    lengths: Vec<usize>,
    minimum_quality: u8,
    data: Vec<Vec<u8>>,
    bins: Vec<Vec<u8>>,
    pf: Vec<bool>,
    positions: Vec<(f32, f32)>,
}

impl Tile {
    /// Whether the qualities are EAMSS-masked when asked for: `BclParser` does it, `CbclReader`
    /// does not.
    pub fn masks_qualities(&self) -> bool {
        self.bins.is_empty()
    }

    /// The clusters the tile holds.
    pub fn len(&self) -> usize {
        self.count
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Whether cluster `i` passed the filter.
    pub fn pf(&self, i: usize) -> bool {
        self.pf.get(i).copied().unwrap_or(false)
    }

    /// Where cluster `i` sat, as a read name carries it.
    pub fn position(&self, i: usize) -> (i32, i32) {
        let (x, y) = self.positions.get(i).copied().unwrap_or((0.0, 0.0));
        (qseq_coordinate(x), qseq_coordinate(y))
    }

    /// `decodeQualityBinnedBasecall`: the quality is its bin's, whatever that is, and an empty
    /// nibble is a no-call of quality two.
    fn binned(&self, i: usize) -> Cluster {
        let mut cycles = self.data.iter().zip(&self.bins);
        let call = |(calls, bins): (&Vec<u8>, &Vec<u8>)| match calls[i] {
            0 => (b'N', 2),
            call => (b"ACGT"[usize::from(call & 3)], bins[usize::from(call >> 2)]),
        };
        let reads = (self.lengths.iter())
            .map(|length| cycles.by_ref().take(*length).map(call).unzip())
            .collect();
        let (x, y) = self.position(i);
        Cluster {
            tile: self.tile,
            x,
            y,
            pf: true,
            reads,
        }
    }

    /// Cluster `i`, decoded.
    pub fn cluster(&self, i: usize) -> Cluster {
        if !self.bins.is_empty() {
            return self.binned(i);
        }
        let minimum_quality = self.minimum_quality;
        let mut at = 0;
        let mut read_data = Vec::with_capacity(self.lengths.len());
        for &length in &self.lengths {
            let calls: Vec<u8> = (self.data[at..at + length].iter())
                .map(|cycle| cycle.get(4 + i).copied().unwrap_or(0))
                .collect();
            at += length;
            // A call of no base and no quality is 0; the rest have the base in their low two bits.
            // As sums, which the compiler makes vectors of.
            let bases = calls.iter().map(|&call| {
                let is = |base: u8| u8::from(call & 3 == base);
                b'A' + (b'C' - b'A') * is(1)
                    + (b'G' - b'A') * is(2)
                    + (b'T' - b'A') * is(3)
                    + (b'N' - b'A') * u8::from(call == 0)
            });
            let quals = (calls.iter()).map(|&call| (call >> 2).max(minimum_quality));
            read_data.push((bases.collect(), quals.collect()));
        }
        let (x, y) = self.position(i);
        Cluster {
            tile: self.tile,
            x,
            y,
            pf: self.pf(i),
            reads: read_data,
        }
    }
}

/// `BclParser.runEamssForReadInPlace`: from the end of a read, a tally that falls by two at a
/// quality of thirty or more and rises by one under fifteen; where it peaks at one or more, every
/// quality from there on is masked to two, the mask first pulled back over a run of ten or more
/// `G`s (allowing one exception per ten).
pub fn eamss(bases: &[u8], qualities: &mut [u8]) {
    let mut tally: i32 = 0;
    let mut max_tally = i32::MIN;
    let mut index_of_max: i32 = -1;
    for i in (0..bases.len()).rev() {
        let quality = qualities[i];
        if quality >= 30 {
            tally -= 2;
        } else if quality < 15 {
            tally += 1;
        }
        if tally >= max_tally {
            index_of_max = i as i32;
            max_tally = tally;
        }
    }
    if max_tally < 1 {
        return;
    }
    let mut gs: i32 = 0;
    let mut exceptions: i32 = 0;
    let mut i = index_of_max;
    while i >= 0 {
        if bases[i as usize] == b'G' {
            gs += 1;
        } else {
            // `skipBy`: the nearest `G` behind, within the exceptions a run this long allows.
            let mut skip = None;
            for backup in 1..=i {
                let limit = ((gs + backup) / 10).max(1);
                if exceptions + backup > limit {
                    break;
                }
                if bases[(i - backup) as usize] == b'G' {
                    skip = Some(backup);
                    break;
                }
            }
            match skip {
                Some(s) => {
                    exceptions += s;
                    gs += s;
                    i -= s - 1;
                }
                None => break,
            }
        }
        i -= 1;
    }
    if gs >= 10 {
        index_of_max = (index_of_max + 1) - gs;
    }
    for q in qualities.iter_mut().skip(index_of_max.max(0) as usize) {
        *q = 2;
    }
}

/// `BarcodeFileReader`: per cluster of a tile, the barcode it matched (`Y` in the second column,
/// the third column then), from `s_<lane>_<tile>_barcode.txt` in `dir`, compressed or not. `None`
/// when the tile has no such file.
pub fn matched_barcodes(
    dir: &Path,
    lane: i32,
    tile: i32,
) -> Result<Option<Vec<Option<String>>>, String> {
    let files = per_tile_files(dir, lane, "_barcode.txt");
    let Some(path) = files.get(&tile) else {
        return Ok(None);
    };
    let text = String::from_utf8_lossy(&inflated(path)?).into_owned();
    let barcode = |line: &str| {
        let fields: Vec<&str> = line.split_whitespace().collect();
        (fields.get(1) == Some(&"Y")).then(|| fields.get(2).unwrap_or(&"").to_string())
    };
    Ok(Some(text.lines().map(barcode).collect()))
}

#[cfg(test)]
mod unmatched_types {
    use super::Run;

    /// A lane with no files but the run's `s.locs`: every requested type but Position is named,
    /// Barcodes among them when asked for.
    #[test]
    fn a_lane_without_files_names_every_type_it_lacks() {
        let root = std::env::temp_dir().join(format!("picard-rs-unmatched-{}", std::process::id()));
        let basecalls = root.join("Data/Intensities/BaseCalls");
        std::fs::create_dir_all(&basecalls).unwrap();
        std::fs::write(root.join("Data/Intensities/s.locs"), b"").unwrap();
        let wanted = ["Position", "BaseCalls", "QualityScores", "PF", "Barcodes"];
        assert_eq!(
            Run::new(&basecalls, 2, &wanted, &basecalls)
                .err()
                .as_deref(),
            Some(
                "picard.PicardException: Could not find a format with available files for the \
                 following data types: BaseCalls, QualityScores, PF, Barcodes"
            )
        );
        let refused = Run::new(&basecalls, 2, &["Position"], &basecalls).err();
        assert!(refused.unwrap().contains("No available tiles were found"));
        std::fs::remove_dir_all(&root).unwrap();
    }
}

#[cfg(test)]
mod position_files {
    use super::clocs;

    /// Two bins: the second starts 25 pixels to the right of the first, and an empty third bin
    /// is skipped.
    #[test]
    fn clocs_positions_are_offset_by_their_bin() {
        let mut bytes = vec![1];
        bytes.extend_from_slice(&3u32.to_le_bytes());
        bytes.extend_from_slice(&[1, 10, 20, 1, 5, 0, 0]);
        let path = std::env::temp_dir().join(format!("clocs-{}.clocs", std::process::id()));
        std::fs::write(&path, &bytes).unwrap();
        let positions = clocs(&path).unwrap();
        bytes.push(9);
        std::fs::write(&path, &bytes).unwrap();
        let extra = clocs(&path).unwrap_err();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(positions, vec![(1.0, 2.0), (25.5, 0.0)]);
        assert!(extra.contains("still had more elements"), "{extra}");
    }
}

#[cfg(test)]
mod layouts {
    use super::{locs, matched_barcodes, Run};
    use std::io::Write;
    use std::path::{Path, PathBuf};

    const EVERY_TYPE: [&str; 5] = ["Position", "BaseCalls", "QualityScores", "PF", "Barcodes"];

    /// A run's basecalls directory, whose lane 1 has a tile 1101 of three clusters, the second of
    /// which failed the filter, at (0, 0), (1, 1) and (2, 2).
    fn basecalls(name: &str) -> PathBuf {
        let root = std::env::temp_dir().join(format!("picard-rs-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let basecalls = root.join("Data/Intensities/BaseCalls");
        for cycle in ["C1.1", "C2.1"] {
            std::fs::create_dir_all(basecalls.join("L001").join(cycle)).unwrap();
        }
        let filter = [0, 0, 0, 0, 3, 0, 0, 0, 3, 0, 0, 0, 1, 0, 1];
        std::fs::write(basecalls.join("L001/s_1_1101.filter"), filter).unwrap();
        let floats = [1.0f32, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0];
        let mut places = [1u32, 0, 3].map(u32::to_le_bytes).concat();
        places.extend(floats[1..].iter().flat_map(|f| f.to_le_bytes()));
        places[4..8].copy_from_slice(&floats[0].to_le_bytes());
        let run_wide = root.join("Data/Intensities/s.locs");
        std::fs::write(&run_wide, places).unwrap();
        assert_eq!(locs(&run_wide).unwrap()[2], (2.0, 2.0));
        basecalls
    }

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut writer = crate::java_writer::gzip_writer(Vec::new(), 6);
        writer.write_all(bytes).unwrap();
        writer.finish().unwrap()
    }

    fn remove(basecalls: &Path) {
        std::fs::remove_dir_all(basecalls.ancestors().nth(3).unwrap()).unwrap();
    }

    /// `ParameterizedFileUtil.java:163` takes a compressed `.txt`, `IlluminaFileUtil.getUtil` a
    /// lane of `.bcl.gz`, and refuses one of both.
    #[test]
    fn a_compressed_lane_reads_as_a_plain_one() {
        let basecalls = basecalls("compressed");
        let calls = [3, 0, 0, 0, 30 << 2, 0, 1 << 2 | 3];
        for cycle in ["C1.1", "C2.1"] {
            let file = basecalls.join("L001").join(cycle).join("s_1_1101.bcl.gz");
            std::fs::write(file, gzip(&calls)).unwrap();
        }
        let barcodes = gzip(b"AC\tY\tAC\t0\t2\nGG\tN\t\t2\t2\nTT\tY\tTT\t0\t2\n");
        std::fs::write(basecalls.join("s_1_1101_barcode.txt.gz"), barcodes).unwrap();
        let run = Run::new(&basecalls, 1, &EVERY_TYPE, &basecalls).unwrap();
        let clusters = run.clusters(1101, &[vec![1, 2]], 2).unwrap();
        let reads: Vec<_> = clusters.iter().map(|c| c.reads[0].clone()).collect();
        assert_eq!(
            reads,
            [
                (b"AA".to_vec(), vec![30, 30]),
                (b"NN".to_vec(), vec![2, 2]),
                (b"TT".to_vec(), vec![2, 2]),
            ]
        );
        assert!(clusters.iter().map(|c| c.pf).eq([true, false, true]));
        let matched = matched_barcodes(&basecalls, 1, 1101).unwrap().unwrap();
        assert_eq!(matched, [Some("AC".into()), None, Some("TT".into())]);

        std::fs::write(basecalls.join("L001/C1.1/s_1_1101.bcl"), calls).unwrap();
        let refused = Run::new(&basecalls, 1, &EVERY_TYPE, &basecalls).err();
        let refused = refused.unwrap();
        assert!(refused.starts_with("picard.PicardException: Not all BCL files in "));
        assert!(refused.ends_with("/BaseCalls/L001 have the same extension!"));
        remove(&basecalls);
    }

    /// A `.cbcl` file: a header of `bins` and tiles, then each tile's calls, two to a byte.
    fn cbcl(tiles: &[(u32, &[u8])], passed_only: bool) -> Vec<u8> {
        let mut ints = vec![4u32, 0, 2, 11, 11, 25, 25, 37, 37, tiles.len() as u32];
        let mut blocks = Vec::new();
        for (tile, calls) in tiles {
            let pairs = calls.chunks(2);
            let bytes: Vec<u8> = pairs
                .map(|pair| pair[0] | pair.get(1).unwrap_or(&0) << 4)
                .collect();
            let block = gzip(&bytes);
            let sizes = [calls.len(), bytes.len(), block.len()].map(|n| n as u32);
            ints.push(*tile);
            ints.extend(sizes);
            blocks.extend(block);
        }
        let size = 2 + 4 + 2 + 4 * ints.len() + 1;
        let mut file = vec![1, 0];
        file.extend((size as u32).to_le_bytes());
        file.extend([2, 2]);
        file.extend(ints.into_iter().flat_map(u32::to_le_bytes));
        file.push(u8::from(passed_only));
        file.extend(blocks);
        file
    }

    /// `CbclReader`: only the clusters that passed, whether the file left the others out
    /// (`filterNonPfReads`) or not; a quality is its bin's, and an empty nibble is `N` at two
    /// (`BaseBclReader.decodeQualityBinnedBasecall`). The tile is in the second surface's files.
    #[test]
    fn a_novaseq_lane_has_the_clusters_that_passed() {
        let basecalls = basecalls("cbcl");
        let lane = basecalls.join("L001");
        let other: &[(u32, &[u8])] = &[(2101, &[5, 5])];
        std::fs::write(lane.join("C1.1/L001_1.cbcl"), cbcl(other, false)).unwrap();
        std::fs::write(lane.join("C2.1/L001_1.cbcl"), cbcl(other, false)).unwrap();
        let all = cbcl(&[(1201, &[9]), (1101, &[3 << 2, 7, 1 << 2 | 1])], false);
        std::fs::write(lane.join("C1.1/L001_2.cbcl"), all).unwrap();
        let passed = cbcl(&[(1101, &[0, 2 << 2 | 2])], true);
        std::fs::write(lane.join("C2.1/L001_2.cbcl"), passed).unwrap();
        let run = Run::new(&basecalls, 1, &EVERY_TYPE[..4], &basecalls).unwrap();
        assert_eq!(run.tiles, [1101]);
        let tile = run.tile(1101, &[vec![1, 2]], 2).unwrap();
        assert!(!tile.masks_qualities());
        let clusters = run.clusters(1101, &[vec![1, 2]], 2).unwrap();
        let reads: Vec<_> = clusters.iter().map(|c| c.reads[0].clone()).collect();
        assert_eq!(
            reads,
            [
                (b"AN".to_vec(), vec![37, 2]),
                (b"CG".to_vec(), vec![11, 25])
            ]
        );
        assert!(clusters.iter().all(|c| c.pf));
        assert!(clusters.iter().map(|c| c.x).eq([1000, 1020]));

        std::fs::remove_file(lane.join("C2.1/L001_1.cbcl")).unwrap();
        let run = Run::new(&basecalls, 1, &EVERY_TYPE[..4], &basecalls).unwrap();
        assert_eq!(
            run.tile(1101, &[vec![1, 2]], 2).err().as_deref(),
            Some("picard.PicardException: Expected cbcl file for surface 1 cycle 2 but it was not found.")
        );
        remove(&basecalls);
    }

    /// `IlluminaFileUtil.getActualTiles`: `s.locs` is for whatever tiles there are, and names none.
    #[test]
    fn the_formats_must_have_the_same_tiles() {
        let basecalls = basecalls("tiles");
        for tile in [1101, 1102] {
            let file = basecalls.join(format!("L001/C1.1/s_1_{tile}.bcl"));
            std::fs::write(file, [0; 4]).unwrap();
        }
        let refused = Run::new(&basecalls, 1, &EVERY_TYPE[..4], &basecalls).err();
        assert_eq!(
            refused.as_deref(),
            Some(
                "picard.PicardException: Formats do not have the same number of tiles! \
                 .bcl(1101, 1102), .bcl(1101, 1102), .locs(), .filter(1101)"
            )
        );
        remove(&basecalls);
    }
}
