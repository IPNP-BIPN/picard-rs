//! An Illumina run directory as `picard.illumina.parser.IlluminaFileUtil` finds its way around it:
//! which lane and cycle directories exist, which tiles each per-tile file covers, and which tiles
//! the lane has according to `InterOp/TileMetricsOut.bin`.
//!
//! Ported from `picard.illumina.parser.IlluminaFileUtil`, `ParameterizedFileUtil`,
//! `PerTileFileUtil`, `PerTileOrPerRunFileUtil`, `PerTilePerCycleFileUtil`, `MultiTileFileUtil`,
//! `TileIndex` and the `fakers` at tag 3.5.0: the per-tile formats (`.bcl`, `.bcl.gz`, `.filter`,
//! `.locs`, `s.locs`, `.clocs`, `_pos.txt`), a NovaSeq's `.cbcl` files, and the one `.filter` and
//! one `.locs` file a lane has beside a tile index (`.bci`).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// `IlluminaFileUtil.longLaneStr`: `L` and the lane, zero-padded to three digits.
pub fn long_lane(lane: i32) -> String {
    format!("L{lane:03}")
}

/// The places a run's files sit, from its basecalls directory.
pub struct Layout {
    pub basecalls: PathBuf,
    pub intensities: PathBuf,
    pub tile_metrics: PathBuf,
}

impl Layout {
    /// `new IlluminaFileUtil(basecallDir, lane)`: the intensities directory is the basecalls one's
    /// parent, and `InterOp` sits beside the parent of that.
    pub fn new(basecalls: &Path) -> Layout {
        let intensities = basecalls
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_default();
        let data = intensities
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_default();
        let run = data.parent().map(Path::to_path_buf).unwrap_or_default();
        Layout {
            basecalls: basecalls.to_path_buf(),
            intensities,
            tile_metrics: run.join("InterOp").join("TileMetricsOut.bin"),
        }
    }
}

/// The files in `dir` that [`tiled_files`] finds, but the empty ones: an `IlluminaFileMap`, which is
/// a `TreeMap`. An empty file of barcodes is one all the same: the tile has no cluster that passed
/// the filter.
pub fn per_tile_files(dir: &Path, lane: i32, extension: &str) -> BTreeMap<i32, PathBuf> {
    let mut files = tiled_files(dir, lane, extension);
    if extension != "_barcode.txt" {
        files.retain(|_, path| length(path) > 0);
    }
    files
}

/// `getTiledFiles`: the files in `dir` named `s_<lane>_<tile><extension>`, by tile. A `.txt` may be
/// compressed (`processTxtExtension`).
pub fn tiled_files(dir: &Path, lane: i32, extension: &str) -> BTreeMap<i32, PathBuf> {
    let mut map = BTreeMap::new();
    let prefix = format!("s_{lane}_");
    let compressed: &[&str] = match extension.ends_with(".txt") {
        true => &["", ".gz", ".bz2"],
        false => &[""],
    };
    let Ok(entries) = std::fs::read_dir(dir) else {
        return map;
    };
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        let Some(rest) = name.strip_prefix(&prefix) else {
            continue;
        };
        let Some(tile) =
            (compressed.iter()).find_map(|end| rest.strip_suffix(end)?.strip_suffix(extension))
        else {
            continue;
        };
        if tile.is_empty() || tile.len() > 5 || !tile.bytes().all(|b| b.is_ascii_digit()) {
            continue;
        }
        map.insert(tile.parse().unwrap_or(0), entry.path());
    }
    map
}

fn length(path: &Path) -> u64 {
    std::fs::metadata(path).map(|m| m.len()).unwrap_or(0)
}

/// The cycle directories of a lane, `C<cycle>.1`, by cycle.
pub fn cycle_dirs(lane_dir: &Path) -> BTreeMap<i32, PathBuf> {
    let mut map = BTreeMap::new();
    let Ok(entries) = std::fs::read_dir(lane_dir) else {
        return map;
    };
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        if let Some(cycle) = name.strip_prefix('C').and_then(|r| r.strip_suffix(".1")) {
            if !cycle.is_empty() && cycle.bytes().all(|b| b.is_ascii_digit()) {
                map.insert(cycle.parse().unwrap_or(0), entry.path());
            }
        }
    }
    map
}

/// A lane's `.cbcl` files, by surface then cycle.
pub type CbclFiles = BTreeMap<i32, BTreeMap<i32, PathBuf>>;

/// `CbclReader.sortCbcls`: none but on a NovaSeq.
pub fn cbcl_files(lane_dir: &Path, lane: i32) -> CbclFiles {
    let prefix = format!("{}_", long_lane(lane));
    let mut surfaces = CbclFiles::new();
    for (cycle, dir) in cycle_dirs(lane_dir) {
        for entry in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let name = entry.file_name().to_string_lossy().into_owned();
            let surface = (name.strip_prefix(&prefix))
                .and_then(|rest| rest.strip_suffix(".cbcl")?.parse().ok());
            if let Some(surface) = surface {
                let cycles = surfaces.entry(surface).or_default();
                cycles.insert(cycle, entry.path());
            }
        }
    }
    surfaces
}

/// `IlluminaFileUtil.getExpectedTiles`: the tiles `TileMetricsOut.bin` names for the lane, sorted.
pub fn expected_tiles(layout: &Layout, lane: i32) -> Result<Vec<i32>, String> {
    let bytes = std::fs::read(&layout.tile_metrics).map_err(|_| {
        format!(
            "htsjdk.samtools.SAMException: Cannot read non-existent file: file://{}",
            crate::fingerprint::reference_path(&layout.tile_metrics.display().to_string())
        )
    })?;
    let path = layout.tile_metrics.display().to_string();
    let mut tiles: Vec<i32> = crate::illumina_files::parse_tile_metrics(&path, &bytes)?
        .records
        .iter()
        .filter(|m| i32::from(m.lane) == lane)
        .map(|m| m.tile)
        .collect();
    tiles.sort_unstable();
    tiles.dedup();
    Ok(tiles)
}

/// `PerTilePerCycleFileUtil` for one extension.
pub struct PerTilePerCycle {
    pub extension: String,
    pub base: PathBuf,
    /// Cycle to tile to file.
    pub files: BTreeMap<i32, BTreeMap<i32, PathBuf>>,
}

impl PerTilePerCycle {
    pub fn new(extension: &str, lane_dir: &Path, lane: i32) -> PerTilePerCycle {
        let files = cycle_dirs(lane_dir)
            .into_iter()
            .map(|(cycle, dir)| (cycle, per_tile_files(&dir, lane, extension)))
            .collect();
        PerTilePerCycle {
            extension: extension.to_string(),
            base: lane_dir.to_path_buf(),
            files,
        }
    }

    /// `getUtil(Bcl)`: the lane's `.bcl` files, or its `.bcl.gz` ones when it has no others.
    pub fn bcl(lane_dir: &Path, lane: i32) -> Result<PerTilePerCycle, String> {
        let plain = PerTilePerCycle::new(".bcl", lane_dir, lane);
        let gzipped = PerTilePerCycle::new(".bcl.gz", lane_dir, lane);
        match (plain.files_available(), gzipped.files_available()) {
            (true, true) => Err(format!(
                "picard.PicardException: Not all BCL files in {} have the same extension!",
                crate::fingerprint::reference_path(&lane_dir.display().to_string())
            )),
            (false, true) => Ok(gzipped),
            _ => Ok(plain),
        }
    }

    pub fn files_available(&self) -> bool {
        self.files.values().any(|m| !m.is_empty())
    }

    /// `fakeFiles`: per cycle, a file of no-calls for each tile that has none, with as many
    /// clusters as the tile's file of an earlier cycle.
    pub fn fake(&self, tiles: &[i32], cycles: &[i32], lane: i32) {
        let mut clusters: BTreeMap<i32, u32> = BTreeMap::new();
        for &cycle in cycles {
            let dir = self.base.join(format!("C{cycle}.1"));
            let _ = std::fs::create_dir_all(&dir);
            let found = per_tile_files(&dir, lane, &self.extension);
            for tile in tiles {
                if let Some(file) = found.get(tile) {
                    let bytes = crate::illumina_reader::inflated(file).unwrap_or_default();
                    let header = bytes.first_chunk().map_or(1, |b| u32::from_le_bytes(*b));
                    clusters.entry(*tile).or_insert(header);
                    continue;
                }
                let count = clusters.get(tile).copied().unwrap_or(1);
                let mut bytes = count.to_le_bytes().to_vec();
                bytes.resize(4 + count as usize, 0);
                let name = format!("s_{lane}_{tile}{}", self.extension);
                let _ = fake_file(&dir.join(name), &bytes);
            }
        }
    }

    /// `verify`: per expected cycle, per expected tile, a file of the same length as the tile's
    /// first.
    pub fn verify(&self, tiles: &[i32], cycles: &[i32]) -> Vec<String> {
        let mut failures = Vec::new();
        let base = crate::fingerprint::reference_path(&self.base.display().to_string());
        if !self.base.exists() {
            failures.push(format!("Base directory({base}) does not exist!"));
            return failures;
        }
        let mut first_length: BTreeMap<i32, u64> = BTreeMap::new();
        for &cycle in cycles {
            let Some(map) = self.files.get(&cycle) else {
                failures.push(format!(
                    "Missing file for cycle {cycle} in directory {base} for file type {}",
                    self.extension
                ));
                continue;
            };
            for &tile in tiles {
                match map.get(&tile) {
                    Some(file) => {
                        let length = length(file);
                        match first_length.get(&tile) {
                            None => {
                                first_length.insert(tile, length);
                            }
                            Some(&first) if self.extension != ".bcl.gz" && first != length => {
                                failures.push(format!(
                                    "File type {} has cycles files of different length.  Current cycle ({cycle}) Length of first non-empty file ({first}) length of current cycle ({length}) File({})",
                                    self.extension,
                                    crate::fingerprint::reference_path(&file.display().to_string())
                                ));
                            }
                            _ => {}
                        }
                    }
                    None => failures.push(format!(
                        "File type {} is missing a file for cycle {cycle} and tile {tile}",
                        self.extension
                    )),
                }
            }
        }
        failures
    }
}

/// `PerTileFileUtil`, and `PerTileOrPerRunFileUtil` when `run_file` is set.
pub struct PerTile {
    pub extension: String,
    pub base: PathBuf,
    pub files: BTreeMap<i32, PathBuf>,
    pub run_file: Option<PathBuf>,
}

impl PerTile {
    pub fn new(extension: &str, base: &Path, lane: i32) -> PerTile {
        PerTile {
            extension: extension.to_string(),
            base: base.to_path_buf(),
            files: per_tile_files(base, lane, extension),
            run_file: None,
        }
    }

    /// `PerTileOrPerRunFileUtil`: also `s<extension>` in the base's parent.
    pub fn or_per_run(extension: &str, base: &Path, lane: i32) -> PerTile {
        let mut util = PerTile::new(extension, base, lane);
        let candidate = base
            .parent()
            .map(|p| p.join(format!("s{extension}")))
            .filter(|p| p.is_file());
        util.run_file = candidate;
        util
    }

    pub fn files_available(&self) -> bool {
        !self.files.is_empty() || self.run_file.is_some()
    }

    /// `setTilesForPerRunFile`, then `verify`.
    pub fn verify(&mut self, tiles: &[i32]) -> Vec<String> {
        let base = match &self.run_file {
            Some(run) => {
                for &t in tiles {
                    self.files.insert(t, run.clone());
                }
                run.parent().map(Path::to_path_buf).unwrap_or_default()
            }
            None => self.base.clone(),
        };
        let mut failures = Vec::new();
        if !base.exists() {
            failures.push(format!(
                "Base directory({}) does not exist!",
                crate::fingerprint::reference_path(&base.display().to_string())
            ));
        } else {
            let missing: Vec<String> = tiles
                .iter()
                .filter(|t| !self.files.contains_key(t))
                .map(|t| t.to_string())
                .collect();
            if !missing.is_empty() {
                failures.push(format!(
                    "Missing tile [{}] for file type {}.",
                    missing.join(", "),
                    self.extension
                ));
            }
        }
        failures
    }
}

impl PerTile {
    /// `fakeFiles`: a file for each tile that has none, or an empty one.
    pub fn fake(&self, tiles: &[i32], lane: i32) {
        if !self.base.exists() {
            return;
        }
        for tile in tiles {
            if self.files.get(tile).is_none_or(|file| length(file) == 0) {
                let name = fake_name(lane, Some(*tile), &self.extension);
                let _ = fake_file(&self.base.join(name), &one_cluster(&self.extension));
            }
        }
    }
}

/// `MultiTileFileUtil`: one file for all the tiles of a lane, beside the index that says which.
pub struct MultiTile {
    extension: String,
    base: PathBuf,
    index: PathBuf,
    /// The index's tiles, if there is an index.
    pub tiles: Option<Vec<i32>>,
}

impl MultiTile {
    pub fn new(
        extension: &str,
        base: &Path,
        index_dir: &Path,
        lane: i32,
    ) -> Result<MultiTile, String> {
        let index = index_dir.join(format!("s_{lane}.bci"));
        Ok(MultiTile {
            extension: extension.to_string(),
            base: base.to_path_buf(),
            tiles: index.exists().then(|| tile_index(&index)).transpose()?,
            index,
        })
    }

    pub fn files_available(&self, lane: i32) -> bool {
        let data = format!("s_{lane}{}", self.extension);
        self.tiles.is_some() && self.base.join(data).exists()
    }

    /// `TileIndex.verify`.
    pub fn verify(&self, tiles: &[i32]) -> Vec<String> {
        let index = crate::fingerprint::reference_path(&self.index.display().to_string());
        let found = self.tiles.as_deref().unwrap_or_default();
        (tiles.iter())
            .filter(|tile| !found.contains(tile))
            .map(|tile| format!("Tile {tile} not found in {index}"))
            .collect()
    }

    /// `fakeFiles`: an index of one cluster per tile, and their file.
    pub fn fake(&self, tiles: &[i32], lane: i32) {
        let one_each = tiles.iter().flat_map(|tile| [*tile, 1]);
        let index: Vec<u8> = one_each.flat_map(i32::to_le_bytes).collect();
        if fake_file(&self.index, &index).is_err() || std::fs::create_dir_all(&self.base).is_err() {
            return;
        }
        let only = Some(tiles).filter(|t| t.len() == 1).map(|t| t[0]);
        let bytes = match self.extension.as_str() {
            // `MultiTileLocsFileFaker`: a position per tile, after a header that counts one.
            ".locs" => (0..tiles.len()).fold(locs_header().to_vec(), |mut bytes, at| {
                let place = (5.0 + at as f32 * 0.5).to_le_bytes();
                bytes.extend([place, place].concat());
                bytes
            }),
            extension => one_cluster(extension),
        };
        let name = fake_name(lane, only, &self.extension);
        let _ = fake_file(&self.base.join(name), &bytes);
    }
}

/// `MultiTileBclFileUtil`'s cycles: a lane's files named `<cycle, in four digits>.bcl.bgzf`.
pub fn multi_tile_cycles(lane_dir: &Path) -> Vec<i32> {
    (std::fs::read_dir(lane_dir).into_iter().flatten().flatten())
        .filter_map(|entry| {
            let name = entry.file_name().to_string_lossy().into_owned();
            let cycle = name.strip_suffix(".bcl.bgzf").filter(|c| c.len() == 4)?;
            cycle.parse().ok()
        })
        .collect()
}

/// `TileIndex`: per tile, its number and its number of clusters, four bytes each.
fn tile_index(path: &Path) -> Result<Vec<i32>, String> {
    let name = crate::fingerprint::reference_path(&path.display().to_string());
    let bytes = std::fs::read(path)
        .map_err(|_| format!("picard.PicardException: Problem reading {name}"))?;
    let mut tiles = Vec::with_capacity(bytes.len() / 8);
    for record in bytes.chunks(8) {
        let Ok(record) = <[u8; 8]>::try_from(record) else {
            return Err(format!(
                "picard.PicardException: {name} has incomplete last block"
            ));
        };
        let [a, b, c, d, e, f, g, h] = record;
        if i32::from_le_bytes([a, b, c, d]) < 0 {
            return Err(format!(
                "picard.PicardException: Tile number too large in {name}"
            ));
        }
        if i32::from_le_bytes([e, f, g, h]) < 0 {
            return Err(format!(
                "picard.PicardException: Cluster size too large in {name}"
            ));
        }
        tiles.push(i32::from_le_bytes([a, b, c, d]));
    }
    Ok(tiles)
}

/// `FileFaker.fakeFile`'s name: only a `.filter`'s tile gets leading zeros.
fn fake_name(lane: i32, tile: Option<i32>, extension: &str) -> String {
    match tile {
        None => format!("s_{lane}{extension}"),
        Some(tile) if extension == ".filter" => format!("s_{lane}_{tile:04}{extension}"),
        Some(tile) => format!("s_{lane}_{tile}{extension}"),
    }
}

fn locs_header() -> [u8; 12] {
    let mut bytes = [1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0];
    bytes[4..8].copy_from_slice(&1f32.to_le_bytes());
    bytes
}

/// What `picard.illumina.parser.fakers` writes for each type of file: one cluster.
fn one_cluster(extension: &str) -> Vec<u8> {
    match extension {
        ".filter" => vec![0, 0, 0, 0, 3, 0, 0, 0, 1, 0, 0, 0, 0],
        ".locs" => [&locs_header()[..], &5f32.to_le_bytes(), &5f32.to_le_bytes()].concat(),
        ".clocs" => vec![1, 1, 0, 0, 0, 1, 5, 5],
        "_pos.txt" => b"102.0\t303.3\n".to_vec(),
        _ => b"1\tn\t \n".to_vec(),
    }
}

/// `FileFaker.fakeFile`. `CheckIlluminaDirectory` says nothing of a file that cannot be written.
fn fake_file(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    use std::io::Write;
    if path.extension().is_none_or(|e| e != "gz") {
        return std::fs::write(path, bytes);
    }
    let mut writer = crate::java_writer::gzip_writer(std::fs::File::create(path)?, 6);
    writer.write_all(bytes)?;
    writer.finish().map(drop)
}

/// An `htsjdk.samtools.util.Log` line at INFO, with a clock the harness drops.
pub fn log_info(class: &str, message: &str) {
    eprintln!("INFO\t1970-01-01 00:00:00\t{class}\t{message}");
}
