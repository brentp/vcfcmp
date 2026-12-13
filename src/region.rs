use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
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
        let file =
            File::open(path).with_context(|| format!("Failed to open BED file {:?}", path))?;
        let mut buf = BufReader::new(file);
        let is_gz = buf.fill_buf()?.starts_with(&[0x1f, 0x8b]);
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(buf)))
        } else {
            Box::new(buf)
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

    /// Iterate over `(chrom, start, stop)` for every merged 0-based half-open interval in this set.
    pub fn iter_intervals(&self) -> impl Iterator<Item = (&str, u64, u64)> {
        self.lappers.iter().flat_map(|(chrom, lapper)| {
            lapper
                .intervals
                .iter()
                .map(move |iv| (chrom.as_str(), iv.start, iv.stop))
        })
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

/// Default maximum number of distinct region labels allowed from `col<N>:` BED files (protects
/// against accidentally splitting a per-exon/per-target BED4 into thousands of strata).
pub const DEFAULT_MAX_REGION_LABELS: usize = 50;

/// Metadata for one region stratum inside [`RegionIndex`].
#[derive(Debug, Clone)]
pub struct RegionMeta {
    pub name: String,
    pub spec: String,
    pub contigs: HashSet<String>,
}

/// Multi-label genomic region index backed by a single `Lapper<u64, u32>` per contig.
/// Supports both single-set `--regions [NAME=]PATH_OR_REGION` specs and multi-label
/// `--regions col4:PATH.bed[.gz]` (or any `col<N>:`, `N >= 4`) specs in one unified index so
/// every variant performs a single `lapper.find(start, end)` lookup per contig.
#[derive(Debug, Clone, Default)]
pub struct RegionIndex {
    pub entries: Vec<RegionMeta>,
    lappers: HashMap<String, Lapper<u64, u32>>,
}

impl RegionIndex {
    pub fn from_specs(specs: &[String], max_labels: usize) -> Result<Self> {
        let mut entries: Vec<RegionMeta> = Vec::new();
        let mut seen_names: HashSet<String> = HashSet::new();
        // Intervals grouped by (chrom, label_id) so each label's overlapping/bookended intervals
        // are merged before all labels on a contig are combined into one `Lapper<u64, u32>`.
        let mut per_chrom_label: HashMap<String, HashMap<u32, Vec<(u64, u64)>>> = HashMap::new();

        for raw in specs {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                bail!("Empty --regions argument");
            }

            if let Some((col_1based, bed_path)) = parse_col_prefix(trimmed)? {
                let loaded = read_labeled_bed(Path::new(bed_path), col_1based, max_labels)?;
                for (label, chrom_ivs) in loaded {
                    if label == "ALL" {
                        bail!(
                            "Region label 'ALL' (from 'col{col_1based}:{bed_path}') is reserved for the overall summary"
                        );
                    }
                    if !seen_names.insert(label.clone()) {
                        bail!(
                            "Duplicate region name '{}' (from 'col{col_1based}:{bed_path}'); \
                             region names must be unique across all --regions arguments",
                            label
                        );
                    }
                    let id = entries.len() as u32;
                    let mut contigs = HashSet::new();
                    for (chrom, ivs) in chrom_ivs {
                        contigs.insert(chrom.clone());
                        per_chrom_label
                            .entry(chrom)
                            .or_default()
                            .entry(id)
                            .or_default()
                            .extend(ivs);
                    }
                    entries.push(RegionMeta {
                        name: label,
                        spec: format!("col{col_1based}:{bed_path}"),
                        contigs,
                    });
                }
            } else {
                let (name, spec) = if !Path::new(trimmed).is_file()
                    && let Some((lhs, rhs)) = trimmed.split_once('=')
                {
                    let name = lhs.trim();
                    let rhs = rhs.trim();
                    if name.is_empty() || rhs.is_empty() {
                        bail!(
                            "Invalid --regions '{raw}': expected [NAME=]PATH_OR_REGION or col4:PATH.bed[.gz]"
                        );
                    }
                    (name.to_string(), rhs.to_string())
                } else {
                    (derive_region_name(trimmed), trimmed.to_string())
                };

                if name == "ALL" {
                    bail!(
                        "Region name 'ALL' is reserved for the overall summary; choose a different name via NAME={spec}"
                    );
                }
                if !seen_names.insert(name.clone()) {
                    bail!(
                        "Duplicate region name '{}'; give each --regions entry a distinct name via NAME=PATH",
                        name
                    );
                }

                let set = RegionSet::from_arg(&spec)
                    .with_context(|| format!("Failed to load region set '{name}' from '{spec}'"))?;
                let id = entries.len() as u32;
                let mut contigs = HashSet::new();
                for (chrom, start, stop) in set.iter_intervals() {
                    contigs.insert(chrom.to_string());
                    per_chrom_label
                        .entry(chrom.to_string())
                        .or_default()
                        .entry(id)
                        .or_default()
                        .push((start, stop));
                }
                entries.push(RegionMeta {
                    name,
                    spec,
                    contigs,
                });
            }
        }

        // Build one `Lapper<u64, u32>` per contig, merging overlapping/bookended intervals per label.
        let mut lappers = HashMap::with_capacity(per_chrom_label.len());
        for (chrom, label_map) in per_chrom_label {
            let mut all_ivs: Vec<Interval<u64, u32>> = Vec::new();
            for (label_id, mut ivs) in label_map {
                ivs.sort_unstable();
                let mut cur: Option<(u64, u64)> = None;
                for (start, stop) in ivs {
                    match cur {
                        Some((s, e)) if start <= e => {
                            cur = Some((s, e.max(stop)));
                        }
                        Some((s, e)) => {
                            all_ivs.push(Interval {
                                start: s,
                                stop: e,
                                val: label_id,
                            });
                            cur = Some((start, stop));
                        }
                        None => cur = Some((start, stop)),
                    }
                }
                if let Some((s, e)) = cur {
                    all_ivs.push(Interval {
                        start: s,
                        stop: e,
                        val: label_id,
                    });
                }
            }
            lappers.insert(chrom, Lapper::new(all_ivs));
        }

        Ok(Self { entries, lappers })
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Populate `hits[i] = true` iff `[start, end)` on `chrom` overlaps region `i`.
    /// Uses a single `lapper.find(start, end)` query across all regions on `chrom`.
    pub fn query_into(&self, chrom: &str, start: u64, end: u64, hits: &mut [bool]) {
        hits.fill(false);
        if start >= end {
            return;
        }
        let Some(lapper) = self.lappers.get(chrom) else {
            return;
        };
        for iv in lapper.find(start, end) {
            hits[iv.val as usize] = true;
        }
    }
}

/// Detect `col<N>:<PATH>` (e.g. `col4:strata.bed.gz`), returning `Ok(Some((N, PATH)))`.
/// Only matches when `raw` is not itself an existing file and the prefix before `:` is `col<digits>`.
fn parse_col_prefix(raw: &str) -> Result<Option<(usize, &str)>> {
    if Path::new(raw).is_file() {
        return Ok(None);
    }
    let Some((prefix, rest)) = raw.split_once(':') else {
        return Ok(None);
    };
    let lower = prefix.trim().to_ascii_lowercase();
    let Some(digits) = lower.strip_prefix("col") else {
        return Ok(None);
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Ok(None);
    }
    let col: usize = digits
        .parse()
        .with_context(|| format!("Invalid column number in --regions '{raw}'"))?;
    if col < 4 {
        bail!(
            "Invalid --regions '{raw}': BED label column must be >= 4 (columns 1-3 are chrom, start, end)"
        );
    }
    let path = rest.trim();
    if path.is_empty() {
        bail!("Missing BED file path after '{prefix}:' in --regions '{raw}'");
    }
    Ok(Some((col, path)))
}

fn derive_region_name(spec: &str) -> String {
    if !Path::new(spec).is_file() && spec.contains(':') {
        return spec.to_string();
    }
    let fname = Path::new(spec)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(spec);
    let stripped = fname
        .strip_suffix(".bed.gz")
        .or_else(|| fname.strip_suffix(".bed"))
        .or_else(|| fname.strip_suffix(".gz"))
        .unwrap_or(fname);
    stripped.to_string()
}

type LabeledBedEntries = Vec<(String, HashMap<String, Vec<(u64, u64)>>)>;

/// Read a 0-based half-open BED file (plain or gzipped) grouped by 1-based column `col_1based`
/// (`>= 4`), preserving first-seen label order and failing fast if distinct labels exceed `max_labels`.
fn read_labeled_bed(
    path: &Path,
    col_1based: usize,
    max_labels: usize,
) -> Result<LabeledBedEntries> {
    let file =
        File::open(path).with_context(|| format!("Failed to open BED file {:?}", path))?;
    let mut buf = BufReader::new(file);
    let is_gz = buf.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(buf)))
    } else {
        Box::new(buf)
    };

    let label_idx = col_1based - 1;
    let mut order: Vec<String> = Vec::new();
    let mut by_label: HashMap<String, HashMap<String, Vec<(u64, u64)>>> = HashMap::new();

    for (line_idx, line) in reader.lines().enumerate() {
        let line = line
            .with_context(|| format!("Error reading line {} of {:?}", line_idx + 1, path))?;
        let trimmed = line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed.starts_with("track ")
            || trimmed.starts_with("browser ")
        {
            continue;
        }
        let fields: Vec<&str> = if trimmed.contains('\t') {
            trimmed.split('\t').collect()
        } else {
            trimmed.split_whitespace().collect()
        };
        let chrom = fields
            .first()
            .copied()
            .with_context(|| format!("Missing chrom on line {} of {:?}", line_idx + 1, path))?;
        let start: u64 = fields
            .get(1)
            .with_context(|| format!("Missing start on line {} of {:?}", line_idx + 1, path))?
            .trim()
            .parse()
            .with_context(|| format!("Invalid BED start on line {} of {:?}", line_idx + 1, path))?;
        let end: u64 = fields
            .get(2)
            .with_context(|| format!("Missing end on line {} of {:?}", line_idx + 1, path))?
            .trim()
            .parse()
            .with_context(|| format!("Invalid BED end on line {} of {:?}", line_idx + 1, path))?;
        let label = fields
            .get(label_idx)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && *s != ".")
            .with_context(|| {
                format!(
                    "Missing or empty label in column {col_1based} on line {} of {:?}",
                    line_idx + 1,
                    path
                )
            })?;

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

        if !by_label.contains_key(label) {
            if order.len() >= max_labels {
                bail!(
                    "BED file {:?} has more than {} distinct labels in column {col_1based} \
                     (hit label '{}' after {}); if this is a per-feature BED, pass it without \
                     'col{col_1based}:' or raise --max-region-labels",
                    path,
                    max_labels,
                    label,
                    order.len()
                );
            }
            order.push(label.to_string());
        }
        by_label
            .entry(label.to_string())
            .or_default()
            .entry(chrom.to_string())
            .or_default()
            .push((start, end));
    }

    if order.is_empty() {
        bail!("BED file {:?} contained no valid labeled intervals", path);
    }

    let out = order
        .into_iter()
        .map(|lbl| {
            let chroms = by_label.remove(&lbl).unwrap_or_default();
            (lbl, chroms)
        })
        .collect();
    Ok(out)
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

    #[test]
    fn test_labeled_bed_col4_and_max_labels_guard() {
        let dir = tempfile::tempdir().unwrap();
        let bed = dir.path().join("strata.bed");
        std::fs::write(
            &bed,
            "# header\nchr1\t0\t100\texome\nchr1\t50\t150\thomopolymer\nchr1\t100\t200\texome\n",
        )
        .unwrap();

        let idx = RegionIndex::from_specs(
            &[format!("col4:{}", bed.to_str().unwrap())],
            DEFAULT_MAX_REGION_LABELS,
        )
        .unwrap();
        assert_eq!(idx.entries.len(), 2);
        assert_eq!(idx.entries[0].name, "exome");
        assert_eq!(idx.entries[1].name, "homopolymer");

        let mut hits = vec![false; idx.len()];
        // [20, 21): exome only
        idx.query_into("chr1", 20, 21, &mut hits);
        assert_eq!(hits, vec![true, false]);
        // [75, 76): overlaps BOTH exome and homopolymer!
        idx.query_into("chr1", 75, 76, &mut hits);
        assert_eq!(hits, vec![true, true]);
        // [250, 251): neither
        idx.query_into("chr1", 250, 251, &mut hits);
        assert_eq!(hits, vec![false, false]);

        // col3 is rejected
        assert!(
            RegionIndex::from_specs(&[format!("col3:{}", bed.to_str().unwrap())], 50).is_err()
        );

        // > 50 distinct labels fails fast by default
        let big_bed = dir.path().join("too_many.bed");
        let mut content = String::new();
        for i in 0..51 {
            content.push_str(&format!("chr1\t{}\t{}\tfeat_{i}\n", i * 10, i * 10 + 5));
        }
        std::fs::write(&big_bed, content).unwrap();
        let err = RegionIndex::from_specs(
            &[format!("col4:{}", big_bed.to_str().unwrap())],
            DEFAULT_MAX_REGION_LABELS,
        )
        .unwrap_err();
        assert!(err.to_string().contains("more than 50 distinct labels"));

        // Raising max_labels succeeds
        let ok = RegionIndex::from_specs(&[format!("col4:{}", big_bed.to_str().unwrap())], 60)
            .unwrap();
        assert_eq!(ok.len(), 51);
    }
}
