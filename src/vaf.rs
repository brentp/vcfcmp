use anyhow::{Result, bail};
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
                        VafField::Format(tag) => {
                            sample_idx.and_then(|sidx| extract_format_vaf(record, tag, sidx, alt_idx))
                        }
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

fn extract_format_vaf(
    record: &bcf::Record,
    tag: &str,
    sidx: usize,
    alt_idx: usize,
) -> Option<f64> {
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
}
