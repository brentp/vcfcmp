use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use rust_lapper::{Interval, Lapper};

/// Merged, sorted 0-based half-open `[start, end)` intervals indexed by contig name using `rust-lapper`.
#[derive(Debug, Clone, Default)]
pub struct RegionSet {
    lappers: HashMap<String, Lapper<u64, ()>>,
}

impl RegionSet {
    /// Parse `--region` argument:
    /// - If it names an existing file, parse as a 0-based half-open BED file (`.bed` / `.bed.gz`).
    /// - Else if it contains `:`, parse as 1-based inclusive region string(s) (comma-separated).
    /// - Otherwise, treat it as a BED path (and report that it cannot be opened).
    pub fn from_arg(spec: &str) -> Result<Self> {
        if !Path::new(spec).is_file() && spec.contains(':') {
            Self::from_region_string(spec)
        } else {
            Self::from_bed_file(Path::new(spec))
        }
    }

    /// Parse comma-separated 1-based inclusive genomic region strings:
    /// `chrom:start-end` or `chrom:pos` (commas inside numbers like `1,000` are rejected only if
    /// ambiguous; use standard `chr1:1000-2000` or `chr1:1000-2000,chr2:500-600`).
    pub fn from_region_string(spec: &str) -> Result<Self> {
        let mut raw: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for token in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let (chrom, coords) = token.split_once(':').with_context(|| {
                format!("Invalid region token '{token}': expected chrom:start-end or chrom:pos")
            })?;
            if chrom.is_empty() {
                bail!("Empty contig name in region '{token}'");
            }
            let (start_1, end_1) = if let Some((s, e)) = coords.split_once('-') {
                let s: u64 = s
                    .parse()
                    .with_context(|| format!("Invalid start position in region '{token}'"))?;
                let e: u64 = e
                    .parse()
                    .with_context(|| format!("Invalid end position in region '{token}'"))?;
                (s, e)
            } else {
                let p: u64 = coords
                    .parse()
                    .with_context(|| format!("Invalid position in region '{token}'"))?;
                (p, p)
            };

            if start_1 == 0 {
                bail!(
                    "Region '{token}' uses 1-based coordinates, so start must be >= 1 (got 0)"
                );
            }
            if start_1 > end_1 {
                bail!("Region '{token}' has start ({start_1}) > end ({end_1})");
            }

            // Convert 1-based inclusive [start_1, end_1] -> 0-based half-open [start_1 - 1, end_1)
            raw.entry(chrom.to_string())
                .or_default()
                .push((start_1 - 1, end_1));
        }

        if raw.is_empty() {
            bail!("No regions parsed from '{spec}'");
        }

        Ok(Self::from_raw(raw))
    }

    /// Parse a 0-based half-open BED file (plain text or gzip-compressed).
    pub fn from_bed_file(path: &Path) -> Result<Self> {
        let mut file =
            File::open(path).with_context(|| format!("Failed to open BED file {:?}", path))?;
        let mut magic = [0u8; 2];
        let n = file.read(&mut magic)?;
        let is_gz = n == 2 && magic == [0x1f, 0x8b];

        let file =
            File::open(path).with_context(|| format!("Failed to reopen BED file {:?}", path))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(file)))
        } else {
            Box::new(BufReader::new(file))
        };

        let mut raw: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for (line_idx, line) in reader.lines().enumerate() {
            let line = line.with_context(|| {
                format!("Error reading line {} of {:?}", line_idx + 1, path)
            })?;
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            let mut fields = trimmed.split_whitespace();
            let chrom = fields.next().with_context(|| {
                format!("Missing chrom on line {} of {:?}", line_idx + 1, path)
            })?;
            let start: u64 = fields
                .next()
                .with_context(|| format!("Missing start on line {} of {:?}", line_idx + 1, path))?
                .parse()
                .with_context(|| format!("Invalid BED start on line {} of {:?}", line_idx + 1, path))?;
            let end: u64 = fields
                .next()
                .with_context(|| format!("Missing end on line {} of {:?}", line_idx + 1, path))?
                .parse()
                .with_context(|| format!("Invalid BED end on line {} of {:?}", line_idx + 1, path))?;

            if start > end {
                bail!(
                    "BED line {} of {:?} has start ({start}) > end ({end})",
                    line_idx + 1,
                    path
                );
            }
            if start == end {
                continue;
            }
            raw.entry(chrom.to_string()).or_default().push((start, end));
        }

        if raw.is_empty() {
            bail!("BED file {:?} contained no valid intervals", path);
        }

        Ok(Self::from_raw(raw))
    }

    fn from_raw(mut raw: HashMap<String, Vec<(u64, u64)>>) -> Self {
        let mut lappers = HashMap::with_capacity(raw.len());
        for (chrom, mut ivs) in raw.drain() {
            ivs.sort_unstable();
            // Merge overlapping and bookended intervals before building Lapper.
            let mut merged: Vec<Interval<u64, ()>> = Vec::with_capacity(ivs.len());
            for (start, stop) in ivs {
                if let Some(last) = merged.last_mut()
                    && start <= last.stop
                {
                    if stop > last.stop {
                        last.stop = stop;
                    }
                    continue;
                }
                merged.push(Interval {
                    start,
                    stop,
                    val: (),
                });
            }
            lappers.insert(chrom, Lapper::new(merged));
        }
        Self { lappers }
    }

    pub fn contigs(&self) -> impl Iterator<Item = &str> {
        self.lappers.keys().map(String::as_str)
    }

    /// Check whether 0-based half-open variant span `[start, end)` overlaps any region on `chrom`.
    /// If so, returns `Some(dist_to_nearest_bound)`:
    /// - `0` if the variant crosses or touches a region boundary (or spans a gap between regions),
    /// - `min(start - r_start, r_end - end)` if strictly inside a single merged region `[r_start, r_end)`.
    ///
    /// Returns `None` if the variant does not overlap any region.
    pub fn overlap_distance(&self, chrom: &str, start: u64, end: u64) -> Option<u64> {
        let lapper = self.lappers.get(chrom)?;
        if start >= end {
            return None;
        }

        let iv = lapper.find(start, end).next()?;
        // Because intervals are disjoint & merged, if the variant extends past [iv.start, iv.stop)
        // on either side (or spans into another interval), it crosses a boundary -> 0.
        if start < iv.start || end > iv.stop {
            return Some(0);
        }

        let dist_left = start - iv.start;
        let dist_right = iv.stop - end;
        Some(dist_left.min(dist_right))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_region_string_one_based_semantics() {
        // 1-based inclusive chr1:101-200 == 0-based half-open [100, 200)
        let rs = RegionSet::from_region_string("chr1:101-200").unwrap();
        // Base 100 (0-based [99, 100)) -> outside
        assert_eq!(rs.overlap_distance("chr1", 99, 100), None);
        // Base 101 (0-based [100, 101)) -> on left bound -> 0
        assert_eq!(rs.overlap_distance("chr1", 100, 101), Some(0));
        // Base 102 (0-based [101, 102)) -> 1bp from left bound
        assert_eq!(rs.overlap_distance("chr1", 101, 102), Some(1));
        // Base 150 (0-based [149, 150)) -> min(49, 50) = 49
        assert_eq!(rs.overlap_distance("chr1", 149, 150), Some(49));
        // Base 200 (0-based [199, 200)) -> on right bound -> 0
        assert_eq!(rs.overlap_distance("chr1", 199, 200), Some(0));
        // Base 201 (0-based [200, 201)) -> outside
        assert_eq!(rs.overlap_distance("chr1", 200, 201), None);
        // Deletion spanning left bound [98, 102) -> 0
        assert_eq!(rs.overlap_distance("chr1", 98, 102), Some(0));
        // Deletion inside [110, 115) -> min(10, 85) = 10
        assert_eq!(rs.overlap_distance("chr1", 110, 115), Some(10));
    }

    #[test]
    fn test_bookended_intervals_merge() {
        let rs = RegionSet::from_region_string("chr1:101-150,chr1:151-200").unwrap();
        // Merged into [100, 200), so 0-based [149, 150) has dist 49, not 0
        assert_eq!(rs.overlap_distance("chr1", 149, 150), Some(49));
    }
}
