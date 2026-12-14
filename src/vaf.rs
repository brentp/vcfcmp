use anyhow::{Context, Result, bail};
use rust_htslib::bcf;
use rust_htslib::bcf::record::Numeric;

/// One source to attempt when extracting VAF from a VCF/BCF record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VafField {
    /// Extract from `FORMAT/<tag>` (with special handling for `AD` and `AO`).
    Format(String),
    /// Extract from `INFO/<tag>`.
    Info(String),
    /// Try `FORMAT/<tag>` first (in sample mode), then `INFO/<tag>`.
    AutoTag(String),
}

/// Strategy for discovering VAF from a VCF/BCF source.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub enum VafSpec {
    /// Auto-detect:
    /// - Sample mode: `FORMAT/VAF` → `FORMAT/AF` → `FORMAT/AD` → `FORMAT/AO+RO/DP` → `INFO/VAF`
    ///   (`INFO/AF` is intentionally excluded in sample mode so population/cohort allele frequencies
    ///   such as gnomAD `INFO/AF` are not mistaken for sample VAF; pass `--vaf-a INFO:AF` explicitly if needed).
    /// - Site-only mode: `INFO/VAF` → `INFO/AF`.
    #[default]
    Auto,
    /// Ordered fallback chain of explicitly configured fields.
    Chain(Vec<VafField>),
}

impl VafSpec {
    /// Parse a CLI VAF specifier such as:
    /// - `"auto"`
    /// - `"FORMAT:VAF"`, `"FORMAT:AF"`, `"FORMAT:AD"`, `"FORMAT:AO"`, `"INFO:AF"`
    /// - bare tag `"AF"` (tries FORMAT then INFO)
    /// - comma-separated fallback list `"FORMAT:VAF,FORMAT:AD,INFO:AF"`
    pub fn parse(spec: &str) -> Result<Self> {
        let trimmed = spec.trim();
        if trimmed.is_empty() {
            bail!("Empty VAF specifier");
        }
        if trimmed.eq_ignore_ascii_case("auto") {
            return Ok(Self::Auto);
        }

        let mut fields = Vec::new();
        for raw_tok in trimmed.split(',') {
            let tok = raw_tok.trim();
            if tok.is_empty() {
                continue;
            }
            if let Some((scope, tag)) = tok.split_once(':') {
                let tag = tag.trim();
                if tag.is_empty() {
                    bail!("Missing tag name in VAF specifier '{tok}'");
                }
                match scope.trim().to_ascii_uppercase().as_str() {
                    "FORMAT" | "FMT" => fields.push(VafField::Format(tag.to_string())),
                    "INFO" => fields.push(VafField::Info(tag.to_string())),
                    other => bail!(
                        "Unknown VAF field scope '{other}' in '{tok}' (expected FORMAT:<TAG> or INFO:<TAG>)"
                    ),
                }
            } else {
                fields.push(VafField::AutoTag(tok.to_string()));
            }
        }

        if fields.is_empty() {
            bail!("No valid fields parsed from VAF specifier '{spec}'");
        }
        Ok(Self::Chain(fields))
    }

    pub fn describe(&self) -> String {
        match self {
            Self::Auto => {
                "auto (FORMAT/VAF → FORMAT/AF → FORMAT/AD → FORMAT/AO+RO/DP → INFO/VAF; site-only adds INFO/AF)"
                    .to_string()
            }
            Self::Chain(fields) => fields
                .iter()
                .map(|f| match f {
                    VafField::Format(t) => format!("FORMAT/{t}"),
                    VafField::Info(t) => format!("INFO/{t}"),
                    VafField::AutoTag(t) => format!("FORMAT|INFO/{t}"),
                })
                .collect::<Vec<_>>()
                .join(" → "),
        }
    }

    /// Extract VAF for a record and 1-based ALT allele index (`alt_idx >= 1`).
    pub fn extract(
        &self,
        record: &bcf::Record,
        sample_idx: Option<usize>,
        alt_idx: usize,
    ) -> Option<f64> {
        match self {
            Self::Auto => extract_auto(record, sample_idx, alt_idx),
            Self::Chain(fields) => {
                for field in fields {
                    let v = match field {
                        VafField::Format(tag) => sample_idx
                            .and_then(|sidx| extract_format_vaf(record, tag, sidx, alt_idx)),
                        VafField::Info(tag) => extract_info_vaf(record, tag, alt_idx),
                        VafField::AutoTag(tag) => sample_idx
                            .and_then(|sidx| extract_format_vaf(record, tag, sidx, alt_idx))
                            .or_else(|| extract_info_vaf(record, tag, alt_idx)),
                    };
                    if v.is_some() {
                        return v;
                    }
                }
                None
            }
        }
    }
}

fn extract_auto(record: &bcf::Record, sample_idx: Option<usize>, alt_idx: usize) -> Option<f64> {
    if let Some(sidx) = sample_idx {
        if let Some(v) = extract_format_float_or_str(record, b"VAF", sidx, alt_idx) {
            return Some(v);
        }
        if let Some(v) = extract_format_float_or_str(record, b"AF", sidx, alt_idx) {
            return Some(v);
        }
        if let Some(v) = extract_format_ad(record, sidx, alt_idx) {
            return Some(v);
        }
        if let Some(v) = extract_format_ao(record, sidx, alt_idx) {
            return Some(v);
        }
        return extract_info_vaf(record, "VAF", alt_idx);
    }
    if let Some(v) = extract_info_vaf(record, "VAF", alt_idx) {
        return Some(v);
    }
    extract_info_vaf(record, "AF", alt_idx)
}

fn extract_format_vaf(record: &bcf::Record, tag: &str, sidx: usize, alt_idx: usize) -> Option<f64> {
    match tag {
        "AD" => extract_format_ad(record, sidx, alt_idx),
        "AO" => extract_format_ao(record, sidx, alt_idx),
        _ => extract_format_float_or_str(record, tag.as_bytes(), sidx, alt_idx),
    }
}

/// Extract VAF from `FORMAT/AD`: `AD[alt_idx] / sum(non-missing non-negative AD)`.
fn extract_format_ad(record: &bcf::Record, sidx: usize, alt_idx: usize) -> Option<f64> {
    let vals = record.format(b"AD").integer().ok()?;
    let slice = vals.get(sidx)?;
    let &alt_raw = slice.get(alt_idx)?;
    if alt_raw.is_missing() || alt_raw < 0 {
        return None;
    }
    let mut total: f64 = 0.0;
    for &v in *slice {
        if !v.is_missing() && v >= 0 {
            total += v as f64;
        }
    }
    if total <= 0.0 {
        return None;
    }
    Some((alt_raw as f64 / total).clamp(0.0, 1.0))
}

/// Extract VAF from `FORMAT/AO` + `FORMAT/RO` (preferred) or `FORMAT/DP`.
/// `FORMAT/AO` is `Number=A`, so `ao_idx = alt_idx - 1` is indexed strictly without falling back
/// to ALT 1 when ALT 2+ is requested.
fn extract_format_ao(record: &bcf::Record, sidx: usize, alt_idx: usize) -> Option<f64> {
    let ao_vals = record.format(b"AO").integer().ok()?;
    let ao_slice = ao_vals.get(sidx)?;
    let ao_idx = alt_idx.saturating_sub(1);
    let &ao_raw = ao_slice.get(ao_idx)?;
    if ao_raw.is_missing() || ao_raw < 0 {
        return None;
    }
    let ao = ao_raw as f64;

    if let Ok(ro_vals) = record.format(b"RO").integer()
        && let Some(ro_slice) = ro_vals.get(sidx)
        && let Some(&ro_raw) = ro_slice.first()
        && !ro_raw.is_missing()
        && ro_raw >= 0
    {
        let denom = ro_raw as f64 + ao;
        if denom > 0.0 {
            return Some((ao / denom).clamp(0.0, 1.0));
        }
        return None;
    }

    if let Ok(dp_vals) = record.format(b"DP").integer()
        && let Some(dp_slice) = dp_vals.get(sidx)
        && let Some(&dp_raw) = dp_slice.first()
        && !dp_raw.is_missing()
        && dp_raw > 0
    {
        return Some((ao / dp_raw as f64).clamp(0.0, 1.0));
    }

    None
}

/// Pick the value for 0-based ALT index `a_pos`: exact index for `Number=A` multi-element arrays,
/// or index 0 only when the field has a single scalar (`Number=1`) value.
fn pick_alt_elem<T>(slice: &[T], a_pos: usize) -> Option<&T> {
    if slice.len() == 1 {
        Some(&slice[0])
    } else {
        slice.get(a_pos)
    }
}

fn extract_format_float_or_str(
    record: &bcf::Record,
    tag: &[u8],
    sidx: usize,
    alt_idx: usize,
) -> Option<f64> {
    let a_pos = alt_idx.saturating_sub(1);
    if let Ok(vals) = record.format(tag).float()
        && let Some(slice) = vals.get(sidx)
        && let Some(&v) = pick_alt_elem(slice, a_pos)
        && !v.is_missing()
        && v.is_finite()
        && v >= 0.0
    {
        return Some((v as f64).clamp(0.0, 1.0));
    }
    if let Ok(vals) = record.format(tag).string()
        && let Some(raw) = vals.get(sidx)
    {
        let s = std::str::from_utf8(raw).ok()?;
        return parse_vaf_list_str(s, a_pos);
    }
    None
}

fn extract_info_vaf(record: &bcf::Record, tag: &str, alt_idx: usize) -> Option<f64> {
    let tag_bytes = tag.as_bytes();
    let a_pos = alt_idx.saturating_sub(1);
    if let Ok(Some(vals)) = record.info(tag_bytes).float()
        && let Some(&v) = pick_alt_elem(&vals, a_pos)
        && !v.is_missing()
        && v.is_finite()
        && v >= 0.0
    {
        return Some((v as f64).clamp(0.0, 1.0));
    }
    if let Ok(Some(vals)) = record.info(tag_bytes).string()
        && let Some(raw) = pick_alt_elem(&vals, a_pos)
    {
        let s = std::str::from_utf8(raw).ok()?;
        return parse_vaf_list_str(s, a_pos);
    }
    None
}

fn parse_vaf_list_str(s: &str, a_pos: usize) -> Option<f64> {
    let parts: Vec<&str> = s.split(',').collect();
    let tok = pick_alt_elem(&parts, a_pos)?.trim();
    if tok.is_empty() || tok == "." {
        return None;
    }
    if let Some(pct) = tok.strip_suffix('%') {
        let v: f64 = pct.trim().parse().ok()?;
        if v.is_finite() && v >= 0.0 {
            return Some((v / 100.0).clamp(0.0, 1.0));
        }
        return None;
    }
    let v: f64 = tok.parse().ok()?;
    if v.is_finite() && v >= 0.0 {
        return Some(v.clamp(0.0, 1.0));
    }
    None
}

/// Format a VAF value concisely with up to 6 decimal places (trimming trailing zeros).
pub fn format_vaf(v: f64) -> String {
    let s = format!("{v:.6}");
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    if trimmed.is_empty() || trimmed == "-0" {
        "0".to_string()
    } else {
        trimmed.to_string()
    }
}

pub const DEFAULT_WIGGLE_FRAC: f64 = 0.25;
pub const DEFAULT_WIGGLE_MAX: f64 = 0.2;

/// Configured VAF bins and bin-edge wiggle parameters.
#[derive(Debug, Clone)]
pub struct VafBins {
    /// Strictly ascending boundaries in `(0.0, 1.0)`, e.g. `[0.05, 0.1, 0.2]`.
    pub edges: Vec<f64>,
    /// Human/TSV labels for each numeric bin plus the final `"NA"` slot.
    pub labels: Vec<String>,
    /// Proportional wiggle around each bin edge (`0.25` in `min(0.2, 0.25 * edge)`).
    pub wiggle_frac: f64,
    /// Maximum wiggle cap (`0.2` in `min(0.2, 0.25 * edge)`).
    pub wiggle_max: f64,
}

impl VafBins {
    pub fn new(edges: Vec<f64>, wiggle_frac: f64, wiggle_max: f64) -> Result<Self> {
        if edges.is_empty() {
            bail!("--vaf-bins must specify at least one boundary in (0, 1), e.g. 0.05,0.1,0.2");
        }
        if !wiggle_frac.is_finite() || wiggle_frac < 0.0 {
            bail!("--vaf-wiggle-frac must be a finite number >= 0 (got {wiggle_frac})");
        }
        if !wiggle_max.is_finite() || wiggle_max < 0.0 {
            bail!("--vaf-wiggle-max must be a finite number >= 0 (got {wiggle_max})");
        }
        let mut prev = 0.0;
        for &e in &edges {
            if !e.is_finite() || e <= 0.0 || e >= 1.0 {
                bail!("VAF bin edge {e} must be strictly between 0 and 1");
            }
            if e <= prev {
                bail!("VAF bin edges must be strictly ascending (got {e} after {prev})");
            }
            prev = e;
        }

        let mut labels = Vec::with_capacity(edges.len() + 2);
        labels.push(format!("<{}", format_vaf(edges[0])));
        for w in edges.windows(2) {
            labels.push(format!("{}-{}", format_vaf(w[0]), format_vaf(w[1])));
        }
        labels.push(format!(">={}", format_vaf(*edges.last().unwrap())));
        labels.push("NA".to_string());

        Ok(Self {
            edges,
            labels,
            wiggle_frac,
            wiggle_max,
        })
    }

    pub fn parse_edges(spec: &str, wiggle_frac: f64, wiggle_max: f64) -> Result<Self> {
        let mut edges = Vec::new();
        for tok in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let v: f64 = tok
                .parse()
                .with_context(|| format!("Invalid VAF bin boundary '{tok}' in '{spec}'"))?;
            edges.push(v);
        }
        Self::new(edges, wiggle_frac, wiggle_max)
    }

    /// Number of bins including the trailing `NA` slot.
    pub fn total_bins(&self) -> usize {
        self.labels.len()
    }

    /// Index of the trailing `NA` bin.
    pub fn na_idx(&self) -> usize {
        self.edges.len() + 1
    }

    /// Number of numeric bins (excluding `NA`).
    pub fn numeric_bins(&self) -> usize {
        self.edges.len() + 1
    }

    /// Wiggle allowance `min(wiggle_max, wiggle_frac * edge)` at a bin boundary.
    pub fn edge_wiggle(&self, edge: f64) -> f64 {
        (self.wiggle_frac * edge).min(self.wiggle_max)
    }

    /// Half-open bin index: `[0, e0)`, `[e0, e1)`, ..., `[e_last, inf)`, or `na_idx` if `None`.
    pub fn bin_index(&self, vaf: Option<f64>) -> usize {
        let Some(v) = vaf else {
            return self.na_idx();
        };
        for (i, &edge) in self.edges.iter().enumerate() {
            if v < edge {
                return i;
            }
        }
        self.edges.len()
    }

    /// Whether numeric `v` lies inside `bin_idx` expanded on both edges by `edge_wiggle`.
    pub fn in_expanded_bin(&self, v: f64, bin_idx: usize) -> bool {
        if bin_idx >= self.numeric_bins() {
            return false;
        }
        const EPS: f64 = 1e-12;
        let lo_ok = if bin_idx == 0 {
            true
        } else {
            let edge = self.edges[bin_idx - 1];
            v + EPS >= edge - self.edge_wiggle(edge)
        };
        let hi_ok = if bin_idx == self.edges.len() {
            true
        } else {
            let edge = self.edges[bin_idx];
            v - EPS <= edge + self.edge_wiggle(edge)
        };
        lo_ok && hi_ok
    }

    /// Classify agreement between truth VAF `a` and query VAF `b`.
    pub fn classify_pair(&self, a: Option<f64>, b: Option<f64>) -> VafAgreement {
        match (a, b) {
            (Some(va), Some(vb)) => {
                let ba = self.bin_index(Some(va));
                let bb = self.bin_index(Some(vb));
                if ba == bb {
                    VafAgreement::ExactBin
                } else if self.in_expanded_bin(vb, ba) && self.in_expanded_bin(va, bb) {
                    VafAgreement::WiggleBin
                } else {
                    VafAgreement::Mismatch
                }
            }
            _ => VafAgreement::Missing,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VafAgreement {
    /// Both VAFs are present and fall in the same bin.
    ExactBin,
    /// Both VAFs are present, fall in different bins, and both lie within the bin-edge wiggle.
    WiggleBin,
    /// Both VAFs are present and fall outside bin-edge wiggle.
    Mismatch,
    /// At least one side lacks a VAF value (cannot evaluate VAF mismatch).
    Missing,
}

impl VafAgreement {
    pub fn is_mismatch(self) -> bool {
        self == VafAgreement::Mismatch
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vaf_spec_parse() {
        assert_eq!(VafSpec::parse("auto").unwrap(), VafSpec::Auto);
        assert_eq!(VafSpec::parse("AUTO").unwrap(), VafSpec::Auto);
        assert_eq!(
            VafSpec::parse("FORMAT:VAF,FORMAT:AD,INFO:AF").unwrap(),
            VafSpec::Chain(vec![
                VafField::Format("VAF".to_string()),
                VafField::Format("AD".to_string()),
                VafField::Info("AF".to_string()),
            ])
        );
        assert_eq!(
            VafSpec::parse("fmt:FREQ,AF").unwrap(),
            VafSpec::Chain(vec![
                VafField::Format("FREQ".to_string()),
                VafField::AutoTag("AF".to_string()),
            ])
        );
        assert!(VafSpec::parse("").is_err());
        assert!(VafSpec::parse("BAD:AF").is_err());
        assert!(VafSpec::parse("FORMAT:").is_err());
    }

    #[test]
    fn test_parse_vaf_list_str_and_format() {
        assert_eq!(parse_vaf_list_str("0.045", 0), Some(0.045));
        assert_eq!(parse_vaf_list_str("12.5%", 0), Some(0.125));
        assert_eq!(parse_vaf_list_str("0.1,0.25", 1), Some(0.25));
        assert_eq!(parse_vaf_list_str(".", 0), None);
        assert_eq!(format_vaf(0.05), "0.05");
        assert_eq!(format_vaf(0.0), "0");
        assert_eq!(format_vaf(1.0), "1");
        assert_eq!(format_vaf(0.00125), "0.00125");
    }

    #[test]
    fn test_vaf_bins_and_wiggle_semantics() {
        let bins = VafBins::parse_edges("0.05,0.1,0.2", 0.25, 0.2).unwrap();
        assert_eq!(
            bins.labels,
            vec!["<0.05", "0.05-0.1", "0.1-0.2", ">=0.2", "NA"]
        );

        // Bin assignment (half-open)
        assert_eq!(bins.bin_index(Some(0.0)), 0);
        assert_eq!(bins.bin_index(Some(0.0499)), 0);
        assert_eq!(bins.bin_index(Some(0.05)), 1);
        assert_eq!(bins.bin_index(Some(0.0999)), 1);
        assert_eq!(bins.bin_index(Some(0.10)), 2);
        assert_eq!(bins.bin_index(Some(0.20)), 3);
        assert_eq!(bins.bin_index(Some(0.85)), 3);
        assert_eq!(bins.bin_index(None), 4);

        // User's canonical example: target = 0.06, query = 0.04 across 0.05 edge
        // edge wiggle at 0.05 is min(0.2, 0.25 * 0.05) = 0.0125 -> [0.0375, 0.0625]
        assert_eq!(
            bins.classify_pair(Some(0.06), Some(0.04)),
            VafAgreement::WiggleBin
        );
        // Symmetric
        assert_eq!(
            bins.classify_pair(Some(0.04), Some(0.06)),
            VafAgreement::WiggleBin
        );
        // Exact boundary of wiggle (0.0375 vs 0.0625)
        assert_eq!(
            bins.classify_pair(Some(0.0625), Some(0.0375)),
            VafAgreement::WiggleBin
        );
        // Outside wiggle on one side (0.09 vs 0.04): 0.09 is > 0.0625 -> Mismatch!
        assert_eq!(
            bins.classify_pair(Some(0.09), Some(0.04)),
            VafAgreement::Mismatch
        );
        // Outside wiggle on 0.05 edge (0.03 vs 0.06): 0.03 < 0.0375 -> Mismatch!
        assert_eq!(
            bins.classify_pair(Some(0.06), Some(0.03)),
            VafAgreement::Mismatch
        );
        // Across 0.10 edge (wiggle = 0.025 -> [0.075, 0.125])
        assert_eq!(
            bins.classify_pair(Some(0.12), Some(0.08)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.14), Some(0.08)),
            VafAgreement::Mismatch
        );
        // Across 0.20 edge (wiggle = 0.05 -> [0.15, 0.25])
        assert_eq!(
            bins.classify_pair(Some(0.24), Some(0.16)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.50), Some(0.04)),
            VafAgreement::Mismatch
        );
        // Same bin is always ExactBin
        assert_eq!(
            bins.classify_pair(Some(0.25), Some(0.90)),
            VafAgreement::ExactBin
        );
        // Missing VAF is never a mismatch
        assert_eq!(bins.classify_pair(Some(0.06), None), VafAgreement::Missing);
    }

    #[test]
    fn test_wiggle_cap_at_high_edge() {
        // Edge 0.90: 0.25 * 0.90 = 0.225, capped at 0.2 -> [0.70, 1.10]
        let bins = VafBins::parse_edges("0.5,0.9", 0.25, 0.2).unwrap();
        assert!((bins.edge_wiggle(0.9) - 0.2).abs() < 1e-12);
        assert_eq!(
            bins.classify_pair(Some(0.95), Some(0.71)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.95), Some(0.69)),
            VafAgreement::Mismatch
        );
    }
}
