//! Thin adapter connecting `vcfcmp` types and reporting summaries to the `hapmatch` crate.

use hapmatch::{Context, ContextGroup, Genotype, Matcher, SkipReason, Variant};

pub use hapmatch::{DEFAULT_WINDOW_BP as HAP_WINDOW_BP, MatchMode};

use crate::variant::{GenotypeClass, VariantKey};

/// Input variant on one side (A or B) for local haplotype reconciliation.
#[derive(Debug, Clone)]
pub struct HapVariant {
    /// Caller-provided identifier (e.g. index into discordant list or unique ID).
    pub id: usize,
    /// Shared locus ID when a `gt_mismatch` variant is present on BOTH A and B;
    /// if `Some(s)`, either both sides must include it in a match or neither may.
    pub shared_id: Option<usize>,
    pub key: VariantKey,
    pub gt: GenotypeClass,
}

/// A reconciled haplotype equivalence between a non-empty subset of A variants and B variants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HaplotypeMatch {
    /// Caller `id`s of matched variants on side A (ascending).
    pub a_ids: Vec<usize>,
    /// Caller `id`s of matched variants on side B (ascending).
    pub b_ids: Vec<usize>,
}

/// Summary stats for one haplotype reconciliation pass across all contigs.
#[derive(Debug, Clone, Default)]
pub struct HaplotypeSummary {
    pub clusters_evaluated: usize,
    pub clusters_skipped_too_large: usize,
    pub clusters_skipped_ref_mismatch: usize,
    pub clusters_skipped_out_of_bounds: usize,
    pub contigs_missing_in_fasta: Vec<String>,
    pub matched_clusters: usize,
    pub matched_a_variants: usize,
    pub matched_b_variants: usize,
    /// Candidate variants offered to this pass (A / B).
    pub candidate_a_variants: usize,
    pub candidate_b_variants: usize,
    /// Candidate variants that sat in clusters that could not be evaluated
    /// (too large, REF/FASTA mismatch, or past the FASTA contig end).
    pub unevaluated_a_variants: usize,
    pub unevaluated_b_variants: usize,
}

/// An atomic group of variants matched by an earlier reconciliation pass.
#[derive(Debug, Clone, Default)]
pub struct HapContextGroup {
    pub a: Vec<HapVariant>,
    pub b: Vec<HapVariant>,
}

/// Background variants already on A's and B's haplotypes (exact matches and prior-pass groups).
#[derive(Debug, Clone, Default)]
pub struct HapContext {
    pub a: Vec<HapVariant>,
    pub b: Vec<HapVariant>,
    pub groups: Vec<HapContextGroup>,
}

pub(crate) fn to_genotype(gt: &GenotypeClass) -> Genotype {
    match gt {
        GenotypeClass::Het => Genotype::Het,
        GenotypeClass::HomAlt => Genotype::HomAlt,
        GenotypeClass::HaploidAlt => Genotype::Haploid,
        GenotypeClass::SiteOnly => Genotype::SiteOnly,
        // Missing genotypes are excluded in Genotype mode (both diploid and haploid clusters)
        // and still usable in Allele mode.
        GenotypeClass::HalfCall | GenotypeClass::Polyploid { .. } | GenotypeClass::Missing => {
            Genotype::Other
        }
    }
}

fn to_variant(v: &HapVariant) -> Variant<'_> {
    Variant {
        pos: v.key.pos,
        ref_allele: v.key.ref_allele.as_bytes(),
        alt_allele: v.key.alt_allele.as_bytes(),
        gt: to_genotype(&v.gt),
        shared_id: v.shared_id,
    }
}

/// Reconcile discordant variants on a single contig given its full uppercased reference
/// sequence (`None` if the contig is absent from the FASTA).
pub fn reconcile_contig(
    chrom: &str,
    seq: Option<&[u8]>,
    a_vars: &[HapVariant],
    b_vars: &[HapVariant],
    context: &HapContext,
    mode: MatchMode,
    summary: &mut HaplotypeSummary,
) -> Vec<HaplotypeMatch> {
    summary.candidate_a_variants += a_vars.len();
    summary.candidate_b_variants += b_vars.len();
    if a_vars.is_empty() || b_vars.is_empty() {
        return Vec::new();
    }

    let Some(seq) = seq else {
        if !summary.contigs_missing_in_fasta.iter().any(|c| c == chrom) {
            summary.contigs_missing_in_fasta.push(chrom.to_string());
        }
        summary.unevaluated_a_variants += a_vars.len();
        summary.unevaluated_b_variants += b_vars.len();
        return Vec::new();
    };

    let a_hm: Vec<Variant<'_>> = a_vars.iter().map(to_variant).collect();
    let b_hm: Vec<Variant<'_>> = b_vars.iter().map(to_variant).collect();
    let ctx_hm = Context {
        a: context.a.iter().map(to_variant).collect(),
        b: context.b.iter().map(to_variant).collect(),
        groups: context
            .groups
            .iter()
            .map(|g| ContextGroup {
                a: g.a.iter().map(to_variant).collect(),
                b: g.b.iter().map(to_variant).collect(),
            })
            .collect(),
    };

    let res = Matcher::new(mode)
        .max_alternatives(0)
        .reconcile_contig_with_context(seq, &a_hm, &b_hm, &ctx_hm);

    summary.clusters_evaluated += res.clusters_evaluated;
    for s in res.skipped {
        summary.unevaluated_a_variants += s.a.len();
        summary.unevaluated_b_variants += s.b.len();
        match s.reason {
            SkipReason::TooLarge => summary.clusters_skipped_too_large += 1,
            SkipReason::RefMismatch => summary.clusters_skipped_ref_mismatch += 1,
            SkipReason::OutOfBounds => summary.clusters_skipped_out_of_bounds += 1,
        }
    }

    let mut matches = Vec::with_capacity(res.matches.len());
    for m in res.matches {
        let mut a_ids: Vec<usize> = m.a.into_iter().map(|i| a_vars[i].id).collect();
        let mut b_ids: Vec<usize> = m.b.into_iter().map(|i| b_vars[i].id).collect();
        a_ids.sort_unstable();
        b_ids.sort_unstable();
        summary.matched_clusters += 1;
        summary.matched_a_variants += a_ids.len();
        summary.matched_b_variants += b_ids.len();
        matches.push(HaplotypeMatch { a_ids, b_ids });
    }
    matches
}

pub(crate) fn repeat_span(seq: &[u8], key: &VariantKey) -> Option<(u64, u64)> {
    hapmatch::repeat::repeat_span(
        seq,
        key.pos,
        key.ref_allele.as_bytes(),
        key.alt_allele.as_bytes(),
    )
}

pub(crate) fn flex_span(seq: &[u8], key: &VariantKey) -> (u64, u64) {
    hapmatch::repeat::flex_span(
        seq,
        key.pos,
        key.ref_allele.as_bytes(),
        key.alt_allele.as_bytes(),
    )
}

pub(crate) fn canonical_edit(seq: &[u8], key: &VariantKey) -> Option<(u64, u64, Vec<u8>)> {
    hapmatch::repeat::canonical_edit(
        seq,
        key.pos,
        key.ref_allele.as_bytes(),
        key.alt_allele.as_bytes(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::Reference;
    use std::fs;
    use tempfile::tempdir;

    fn load_chr1(seq: &str) -> Vec<u8> {
        let dir = tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
        Reference::open(&fa).unwrap().load("chr1").unwrap().unwrap()
    }

    fn hv(id: usize, pos: u64, ref_a: &str, alt_a: &str, gt: GenotypeClass) -> HapVariant {
        HapVariant {
            id,
            shared_id: None,
            key: VariantKey {
                pos,
                ref_allele: ref_a.to_string(),
                alt_allele: alt_a.to_string(),
            },
            gt,
        }
    }

    #[test]
    fn test_reconcile_contig_with_real_fasta_and_faidx() {
        let seq = load_chr1("CCCCCCCCCCAAAAAAAAAAACGTACGTAC");

        let a = vec![
            hv(0, 9, "CA", "C", GenotypeClass::Het),
            hv(1, 21, "C", "T", GenotypeClass::Het),
            hv(2, 22, "G", "A", GenotypeClass::Het),
        ];
        let b = vec![
            hv(10, 18, "AA", "A", GenotypeClass::Het),
            hv(11, 21, "CG", "TA", GenotypeClass::Het),
        ];

        let mut summary = HaplotypeSummary::default();
        let matches = reconcile_contig(
            "chr1",
            Some(&seq),
            &a,
            &b,
            &HapContext::default(),
            MatchMode::Genotype,
            &mut summary,
        );
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0].a_ids, vec![0, 1, 2]);
        assert_eq!(matches[0].b_ids, vec![10, 11]);
        assert_eq!(summary.matched_a_variants, 3);
        assert_eq!(summary.matched_b_variants, 2);
    }

    #[test]
    fn test_missing_contig_in_fasta_skips_cleanly_without_crashing() {
        let a = vec![hv(0, 1, "C", "T", GenotypeClass::Het)];
        let b = vec![hv(10, 1, "CG", "TA", GenotypeClass::Het)];

        let mut summary = HaplotypeSummary::default();
        let matches = reconcile_contig(
            "chr1",
            None,
            &a,
            &b,
            &HapContext::default(),
            MatchMode::Genotype,
            &mut summary,
        );
        assert!(matches.is_empty());
        assert_eq!(summary.contigs_missing_in_fasta, vec!["chr1".to_string()]);
        assert_eq!(summary.unevaluated_a_variants, 1);
    }
}
