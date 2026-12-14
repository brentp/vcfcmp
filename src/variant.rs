use std::fmt;
use std::sync::Arc;

/// Unique normalized variant key within a contig (0-based `pos`).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VariantKey {
    pub pos: u64,
    pub ref_allele: String,
    pub alt_allele: String,
}

impl VariantKey {
    /// 0-based half-open reference span `[start, end)`.
    pub fn span(&self) -> (u64, u64) {
        let len = self.ref_allele.len().max(1) as u64;
        (self.pos, self.pos + len)
    }

    /// Minimal 0-based edit `(start, end, replacement)` after stripping matching prefix/suffix
    /// anchor bases. Pure insertions have `start == end`; symbolic or empty alleles fall back to
    /// `self.span()` with an empty replacement.
    pub fn minimal_edit(&self) -> (u64, u64, &[u8]) {
        if is_symbolic(&self.alt_allele) || self.ref_allele.is_empty() || self.alt_allele.is_empty()
        {
            let (s, e) = self.span();
            return (s, e, b"");
        }
        let r = self.ref_allele.as_bytes();
        let a = self.alt_allele.as_bytes();
        let (mut rs, mut re) = (0usize, r.len());
        let (mut as_, mut ae) = (0usize, a.len());
        while rs < re && as_ < ae && r[rs] == a[as_] {
            rs += 1;
            as_ += 1;
        }
        while rs < re && as_ < ae && r[re - 1] == a[ae - 1] {
            re -= 1;
            ae -= 1;
        }
        (self.pos + rs as u64, self.pos + re as u64, &a[as_..ae])
    }

    /// 1-based VCF POS.
    pub fn pos_1based(&self) -> u64 {
        self.pos + 1
    }

    pub fn var_type(&self) -> VarType {
        classify_variant(&self.ref_allele, &self.alt_allele)
    }

    pub fn detailed_type(&self) -> &'static str {
        if is_symbolic(&self.alt_allele) {
            "OTHER"
        } else if self.ref_allele.len() == 1 && self.alt_allele.len() == 1 {
            "SNP"
        } else if self.alt_allele.len() > self.ref_allele.len() {
            "INS"
        } else if self.alt_allele.len() < self.ref_allele.len() {
            "DEL"
        } else {
            "MNV"
        }
    }

    /// Returns `Some(true)` for transition, `Some(false)` for transversion, `None` if not a canonical SNP.
    pub fn is_transition(&self) -> Option<bool> {
        if self.ref_allele.len() != 1 || self.alt_allele.len() != 1 {
            return None;
        }
        let r = self.ref_allele.as_bytes()[0].to_ascii_uppercase();
        let a = self.alt_allele.as_bytes()[0].to_ascii_uppercase();
        if r == a
            || !matches!(r, b'A' | b'C' | b'G' | b'T')
            || !matches!(a, b'A' | b'C' | b'G' | b'T')
        {
            return None;
        }
        Some(matches!(
            (r, a),
            (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VarType {
    Snp,
    Indel,
    Mnv,
    Other,
}

pub fn is_symbolic(alt: &str) -> bool {
    alt == "*" || alt.starts_with('<') || alt.contains('[') || alt.contains(']')
}

pub fn classify_variant(ref_allele: &str, alt_allele: &str) -> VarType {
    if is_symbolic(alt_allele) || ref_allele.is_empty() || alt_allele.is_empty() {
        VarType::Other
    } else if ref_allele.len() == 1 && alt_allele.len() == 1 {
        VarType::Snp
    } else if ref_allele.len() != alt_allele.len() {
        VarType::Indel
    } else {
        VarType::Mnv
    }
}

/// Normalized biallelic genotype class (phasing-agnostic) for a specific ALT allele.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum GenotypeClass {
    /// Site-only VCF (no sample column).
    SiteOnly,
    /// Diploid heterozygous (`0/1`, `0|1`, `1|0`; multiallelic records are rejected on read).
    Het,
    /// Diploid homozygous alternate (`1/1`, `1|1`).
    HomAlt,
    /// Diploid half-call (`./1`, `1/.`).
    HalfCall,
    /// Haploid alternate (`1`).
    HaploidAlt,
    /// Polyploid carrying `alt_count` copies out of `ploidy`.
    Polyploid { alt_count: u8, ploidy: u8 },
    /// Sample column present but no genotype (no FORMAT/GT, or all alleles missing such as
    /// `./.`); only kept with `--missing-gt vaf`.
    Missing,
}

impl GenotypeClass {
    /// Whether this call carries a genotype that can be compared (not site-only or missing).
    pub fn has_genotype(&self) -> bool {
        !matches!(self, GenotypeClass::SiteOnly | GenotypeClass::Missing)
    }
}

impl fmt::Display for GenotypeClass {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GenotypeClass::SiteOnly => write!(f, "."),
            GenotypeClass::Het => write!(f, "0/1"),
            GenotypeClass::HomAlt => write!(f, "1/1"),
            GenotypeClass::HalfCall => write!(f, "./1"),
            GenotypeClass::HaploidAlt => write!(f, "1"),
            GenotypeClass::Polyploid { alt_count, ploidy } => {
                write!(f, "{alt_count}/{ploidy}_alt")
            }
            GenotypeClass::Missing => write!(f, "./."),
        }
    }
}

/// A single normalized, decomposed variant entry from one VCF.
#[derive(Debug, Clone)]
pub struct VariantRecord {
    pub key: VariantKey,
    pub filter: Arc<str>,
    pub gt: GenotypeClass,
    pub dp: Option<i32>,
    pub gq: Option<i32>,
    pub vaf: Option<f64>,
}

impl VariantRecord {
    pub fn is_pass(&self) -> bool {
        self.filter.as_ref() == "PASS"
    }

    /// Compact representation used in the `overlapping_other` TSV column.
    pub fn format_overlap_summary(&self) -> String {
        let gt_str = if self.gt == GenotypeClass::SiteOnly {
            ".".to_string()
        } else {
            self.gt.to_string()
        };
        format!(
            "{}:{}>{}:{}:{}",
            self.key.pos_1based(),
            self.key.ref_allele,
            self.key.alt_allele,
            self.filter,
            gt_str
        )
    }
}

/// Apply standard parsimonious trimming (right-trim then left-trim while both lengths > 1).
/// Preserves the 1-base anchor for pure insertions/deletions and leaves symbolic alleles untouched.
pub fn trim_variant(mut pos: u64, ref_allele: &[u8], alt_allele: &[u8]) -> VariantKey {
    let ref_str = String::from_utf8_lossy(ref_allele).to_ascii_uppercase();
    let alt_str = String::from_utf8_lossy(alt_allele).to_ascii_uppercase();
    if is_symbolic(&alt_str) || ref_str.is_empty() || alt_str.is_empty() {
        return VariantKey {
            pos,
            ref_allele: ref_str,
            alt_allele: alt_str,
        };
    }

    let r = ref_str.as_bytes();
    let a = alt_str.as_bytes();
    let mut r_start = 0usize;
    let mut r_end = r.len();
    let mut a_start = 0usize;
    let mut a_end = a.len();

    // Right-trim common suffix while keeping at least 1 base in both alleles.
    while (r_end - r_start) > 1 && (a_end - a_start) > 1 && r[r_end - 1] == a[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }

    // Left-trim common prefix while keeping at least 1 base in both alleles.
    while (r_end - r_start) > 1 && (a_end - a_start) > 1 && r[r_start] == a[a_start] {
        r_start += 1;
        a_start += 1;
        pos += 1;
    }

    VariantKey {
        pos,
        ref_allele: ref_str[r_start..r_end].to_string(),
        alt_allele: alt_str[a_start..a_end].to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trim_variant() {
        // Multiallelic split artifact: ATG -> AG becomes AT -> A
        let k = trim_variant(100, b"ATG", b"AG");
        assert_eq!(k.pos, 100);
        assert_eq!(k.ref_allele, "AT");
        assert_eq!(k.alt_allele, "A");

        // Padded SNP: TC -> TT becomes pos+1, C -> T
        let k2 = trim_variant(100, b"TC", b"TT");
        assert_eq!(k2.pos, 101);
        assert_eq!(k2.ref_allele, "C");
        assert_eq!(k2.alt_allele, "T");
        assert_eq!(k2.var_type(), VarType::Snp);

        // Simple deletion keeps anchor
        let k3 = trim_variant(100, b"AT", b"A");
        assert_eq!(k3.pos, 100);
        assert_eq!(k3.ref_allele, "AT");
        assert_eq!(k3.alt_allele, "A");
        assert_eq!(k3.var_type(), VarType::Indel);
    }
}
