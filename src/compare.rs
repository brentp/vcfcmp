use std::cmp::Reverse;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::Arc;

use anyhow::Result;
use rust_lapper::{Interval, Lapper};

use crate::haplotype::{
    HAP_WINDOW_BP, HapVariant, HaplotypeSummary, MatchMode, canonical_edit, flex_span,
    is_pure_indel, reconcile_contig,
};
use crate::homopolymer::annotate_homopolymer_distance;
use crate::reference::Reference;
use crate::region::RegionSet;
use crate::variant::{GenotypeClass, VarType, VariantKey, VariantRecord};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Category {
    /// Same normalized key in A and B, both PASS, same genotype. Counted, never emitted.
    SharedPass,
    /// Different representation, same genotype-aware haplotypes (both PASS).
    HapMatch,
    /// Same key in A and B, both PASS, different genotype.
    GtMismatch,
    /// Different representation, same alleles but different genotypes (both PASS).
    HapGtMismatch,
    APassBFilt,
    /// Different representation of the same alleles; A PASS, B filtered.
    HapAPassBFilt,
    AFiltBPass,
    /// Different representation of the same alleles; A filtered, B PASS.
    HapAFiltBPass,
    AOnlyPass,
    BOnlyPass,
    SharedFilt,
    /// Different representation of the same alleles; both filtered.
    HapSharedFilt,
    AOnlyFilt,
    BOnlyFilt,
}

impl Category {
    pub fn as_str(self) -> &'static str {
        match self {
            Category::SharedPass => "shared_pass",
            Category::HapMatch => "hap_match",
            Category::GtMismatch => "gt_mismatch",
            Category::HapGtMismatch => "hap_gt_mismatch",
            Category::APassBFilt => "a_pass_b_filt",
            Category::HapAPassBFilt => "hap_a_pass_b_filt",
            Category::AFiltBPass => "a_filt_b_pass",
            Category::HapAFiltBPass => "hap_a_filt_b_pass",
            Category::AOnlyPass => "a_only_pass",
            Category::BOnlyPass => "b_only_pass",
            Category::SharedFilt => "shared_filt",
            Category::HapSharedFilt => "hap_shared_filt",
            Category::AOnlyFilt => "a_only_filt",
            Category::BOnlyFilt => "b_only_filt",
        }
    }

    pub fn should_emit(self, include_filtered: bool) -> bool {
        match self {
            Category::SharedPass => false,
            Category::HapMatch
            | Category::GtMismatch
            | Category::HapGtMismatch
            | Category::APassBFilt
            | Category::HapAPassBFilt
            | Category::AFiltBPass
            | Category::HapAFiltBPass
            | Category::AOnlyPass
            | Category::BOnlyPass => true,
            Category::SharedFilt
            | Category::HapSharedFilt
            | Category::AOnlyFilt
            | Category::BOnlyFilt => include_filtered,
        }
    }
}

/// A count measured separately in A's variants and in B's variants. The two differ only when a
/// haplotype match pairs N variants in A with M != N variants in B (e.g. two SNPs vs one MNV).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SidePair {
    pub a: u64,
    pub b: u64,
}

impl SidePair {
    fn add(&mut self, a: bool, b: bool) {
        self.a += u64::from(a);
        self.b += u64::from(b);
    }

    fn mean(&self) -> f64 {
        0.5 * (self.a as f64 + self.b as f64)
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct ContingencyCounts {
    /// Genotype-level true positives: exact `shared_pass` + `hap_match`.
    pub tp: SidePair,
    /// Alleles match but genotypes differ: exact `gt_mismatch` + `hap_gt_mismatch`.
    pub gt_mismatch: SidePair,
    pub a_only_pass: u64,
    pub b_only_pass: u64,
    pub a_pass_b_filt: SidePair,
    pub a_filt_b_pass: SidePair,
    pub shared_filt: SidePair,
    pub a_only_filt: u64,
    pub b_only_filt: u64,
}

fn ratio(num: u64, denom: u64) -> Option<f64> {
    (denom > 0).then(|| num as f64 / denom as f64)
}

fn f1(recall: Option<f64>, precision: Option<f64>) -> Option<f64> {
    let (r, p) = (recall?, precision?);
    if r + p == 0.0 {
        Some(0.0)
    } else {
        Some(2.0 * p * r / (p + r))
    }
}

impl ContingencyCounts {
    pub fn is_empty(&self) -> bool {
        self.a_pass_total() == 0
            && self.b_pass_total() == 0
            && self.a_filt_b_pass.a == 0
            && self.a_pass_b_filt.b == 0
            && self.shared_filt.a == 0
            && self.shared_filt.b == 0
            && self.a_only_filt == 0
            && self.b_only_filt == 0
    }

    /// All PASS variants in A (the truth set for Recall).
    pub fn a_pass_total(&self) -> u64 {
        self.tp.a + self.gt_mismatch.a + self.a_only_pass + self.a_pass_b_filt.a
    }

    /// All PASS variants in B (the query set for Precision).
    pub fn b_pass_total(&self) -> u64 {
        self.tp.b + self.gt_mismatch.b + self.b_only_pass + self.a_filt_b_pass.b
    }

    /// Genotype-level false negatives (A PASS variants without a genotype-matched partner).
    pub fn fn_count(&self) -> u64 {
        self.a_pass_total() - self.tp.a
    }

    /// Genotype-level false positives (B PASS variants without a genotype-matched partner).
    pub fn fp_count(&self) -> u64 {
        self.b_pass_total() - self.tp.b
    }

    /// Genotype-level Recall (`tp.a / A PASS`), comparable to `vcfeval` default mode.
    pub fn recall(&self) -> Option<f64> {
        ratio(self.tp.a, self.a_pass_total())
    }

    /// Genotype-level Precision (`tp.b / B PASS`), comparable to `vcfeval` default mode.
    pub fn precision(&self) -> Option<f64> {
        ratio(self.tp.b, self.b_pass_total())
    }

    pub fn f1(&self) -> Option<f64> {
        f1(self.recall(), self.precision())
    }

    /// Allele-level true positives (genotype ignored): `tp + gt_mismatch`.
    pub fn allele_tp(&self) -> SidePair {
        SidePair {
            a: self.tp.a + self.gt_mismatch.a,
            b: self.tp.b + self.gt_mismatch.b,
        }
    }

    pub fn allele_fn_count(&self) -> u64 {
        self.a_pass_total() - self.allele_tp().a
    }

    pub fn allele_fp_count(&self) -> u64 {
        self.b_pass_total() - self.allele_tp().b
    }

    /// Allele-level Recall, comparable to `vcfeval --squash-ploidy`.
    pub fn allele_recall(&self) -> Option<f64> {
        ratio(self.allele_tp().a, self.a_pass_total())
    }

    /// Allele-level Precision, comparable to `vcfeval --squash-ploidy`.
    pub fn allele_precision(&self) -> Option<f64> {
        ratio(self.allele_tp().b, self.b_pass_total())
    }

    pub fn allele_f1(&self) -> Option<f64> {
        f1(self.allele_recall(), self.allele_precision())
    }

    /// Jaccard index over PASS variants (genotype-level TP / PASS union). When N-to-M haplotype
    /// matches make A and B counts differ, the mean of the two sides is used.
    pub fn jaccard(&self) -> Option<f64> {
        let tp = self.tp.mean();
        let discordant = self.gt_mismatch.mean()
            + self.a_only_pass as f64
            + self.b_only_pass as f64
            + self.a_pass_b_filt.mean()
            + self.a_filt_b_pass.mean();
        let denom = tp + discordant;
        (denom > 0.0).then(|| tp / denom)
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct TiTvCounts {
    pub ti: u64,
    pub tv: u64,
}

impl TiTvCounts {
    pub fn add(&mut self, is_ti: bool) {
        if is_ti {
            self.ti += 1;
        } else {
            self.tv += 1;
        }
    }

    pub fn ratio(&self) -> Option<f64> {
        ratio(self.ti, self.tv)
    }
}

#[derive(Debug, Clone, Default)]
pub struct TiTvSummary {
    pub a_pass: TiTvCounts,
    pub b_pass: TiTvCounts,
    /// Genotype-level TP SNPs, in A's representation.
    pub shared_pass: TiTvCounts,
    pub a_only_pass: TiTvCounts,
    pub b_only_pass: TiTvCounts,
}

#[derive(Debug, Clone)]
pub struct VepAnnotation {
    pub impact: String,
    pub consequence: String,
    pub symbol: String,
}

#[derive(Debug, Clone)]
pub struct DiscordantVariant {
    pub chrom: String,
    pub key: VariantKey,
    pub category: Category,
    /// `Some` iff the variant is present in A.
    pub a_filter: Option<Arc<str>>,
    /// `Some` iff the variant is present in B.
    pub b_filter: Option<Arc<str>>,
    pub a_gt: Option<GenotypeClass>,
    pub b_gt: Option<GenotypeClass>,
    pub a_dp: Option<i32>,
    pub a_gq: Option<i32>,
    pub b_dp: Option<i32>,
    pub b_gq: Option<i32>,
    pub overlapping_other: Vec<String>,
    pub dist_to_region_bound: Option<u64>,
    pub dist_to_homopolymer: Option<u64>,
    pub vep: Option<VepAnnotation>,
}

/// Per-pass haplotype reconciliation statistics.
#[derive(Debug, Clone, Default)]
pub struct HaplotypeReport {
    /// Genotype-aware matching of PASS vs PASS (`hap_match`).
    pub genotype: HaplotypeSummary,
    /// Allele-level matching of the remaining PASS vs PASS (`hap_gt_mismatch`).
    pub allele: HaplotypeSummary,
    /// Allele-level matching where at least one side is filtered (`hap_*_filt*`).
    pub filtered: HaplotypeSummary,
    pub contigs_missing_in_fasta: Vec<String>,
}

#[derive(Debug, Clone, Default)]
pub struct ComparisonResult {
    /// Filled in by [`ComparisonResult::finalize`].
    pub all: ContingencyCounts,
    pub snp: ContingencyCounts,
    pub indel: ContingencyCounts,
    pub mnv: ContingencyCounts,
    pub other: ContingencyCounts,
    pub titv: TiTvSummary,
    /// Every non-`shared_pass` variant, including rows that are not written to the TSV
    /// (see [`Category::should_emit`]).
    pub discordant: Vec<DiscordantVariant>,
    pub haplotype: Option<HaplotypeReport>,
    /// Alternate/duplicate representations of the same variant within A or B deduplicated
    /// during comparison and haplotype reconciliation.
    pub dedup_alt_reps: SidePair,
    /// Exact `shared_pass` counts by [`VarType`] index (never stored as rows).
    exact_shared: [u64; 4],
    exact_shared_titv: TiTvCounts,
}

fn vt_index(vt: VarType) -> usize {
    match vt {
        VarType::Snp => 0,
        VarType::Indel => 1,
        VarType::Mnv => 2,
        VarType::Other => 3,
    }
}

impl ComparisonResult {
    /// Compute all counts and Ti/Tv summaries from the final row categories. Call once after
    /// all comparison and haplotype reconciliation steps.
    pub fn finalize(&mut self) {
        let mut by_type = [ContingencyCounts::default(); 4];
        for (i, n) in self.exact_shared.iter().enumerate() {
            by_type[i].tp.a += n;
            by_type[i].tp.b += n;
        }
        self.titv.a_pass = self.exact_shared_titv;
        self.titv.b_pass = self.exact_shared_titv;
        self.titv.shared_pass = self.exact_shared_titv;
        self.titv.a_only_pass = TiTvCounts::default();
        self.titv.b_only_pass = TiTvCounts::default();

        for row in &self.discordant {
            let (ha, hb) = (row.a_filter.is_some(), row.b_filter.is_some());
            let c = &mut by_type[vt_index(row.key.var_type())];
            match row.category {
                Category::SharedPass => {}
                Category::HapMatch => c.tp.add(ha, hb),
                Category::GtMismatch | Category::HapGtMismatch => c.gt_mismatch.add(ha, hb),
                Category::APassBFilt | Category::HapAPassBFilt => c.a_pass_b_filt.add(ha, hb),
                Category::AFiltBPass | Category::HapAFiltBPass => c.a_filt_b_pass.add(ha, hb),
                Category::SharedFilt | Category::HapSharedFilt => c.shared_filt.add(ha, hb),
                Category::AOnlyPass => c.a_only_pass += 1,
                Category::BOnlyPass => c.b_only_pass += 1,
                Category::AOnlyFilt => c.a_only_filt += 1,
                Category::BOnlyFilt => c.b_only_filt += 1,
            }
            if let Some(is_ti) = row.key.is_transition() {
                if row.a_filter.as_deref() == Some("PASS") {
                    self.titv.a_pass.add(is_ti);
                }
                if row.b_filter.as_deref() == Some("PASS") {
                    self.titv.b_pass.add(is_ti);
                }
                match row.category {
                    Category::HapMatch if ha => self.titv.shared_pass.add(is_ti),
                    Category::AOnlyPass => self.titv.a_only_pass.add(is_ti),
                    Category::BOnlyPass => self.titv.b_only_pass.add(is_ti),
                    _ => {}
                }
            }
        }

        let mut all = ContingencyCounts::default();
        for c in &by_type {
            all.tp.a += c.tp.a;
            all.tp.b += c.tp.b;
            all.gt_mismatch.a += c.gt_mismatch.a;
            all.gt_mismatch.b += c.gt_mismatch.b;
            all.a_only_pass += c.a_only_pass;
            all.b_only_pass += c.b_only_pass;
            all.a_pass_b_filt.a += c.a_pass_b_filt.a;
            all.a_pass_b_filt.b += c.a_pass_b_filt.b;
            all.a_filt_b_pass.a += c.a_filt_b_pass.a;
            all.a_filt_b_pass.b += c.a_filt_b_pass.b;
            all.shared_filt.a += c.shared_filt.a;
            all.shared_filt.b += c.shared_filt.b;
            all.a_only_filt += c.a_only_filt;
            all.b_only_filt += c.b_only_filt;
        }
        self.all = all;
        [self.snp, self.indel, self.mnv, self.other] = by_type;
    }
}

/// Interval index backed by `rust-lapper` for fast overlap queries on a single contig.
struct IntervalIndex<'a> {
    records: Vec<&'a VariantRecord>,
    lapper: Lapper<u64, usize>,
}

impl<'a> IntervalIndex<'a> {
    fn build(map: &'a HashMap<VariantKey, VariantRecord>) -> Self {
        let mut records: Vec<&'a VariantRecord> = map.values().collect();
        records.sort_unstable_by(|a, b| a.key.cmp(&b.key));

        let intervals: Vec<Interval<u64, usize>> = records
            .iter()
            .enumerate()
            .map(|(idx, rec)| {
                let (start, stop) = rec.key.span();
                Interval {
                    start,
                    stop,
                    val: idx,
                }
            })
            .collect();

        Self {
            records,
            lapper: Lapper::new(intervals),
        }
    }

    fn overlapping(
        &self,
        start: u64,
        end: u64,
        slop: u64,
        exclude: &VariantKey,
    ) -> Vec<&'a VariantRecord> {
        let q_start = start.saturating_sub(slop);
        let q_end = end.saturating_add(slop);

        let mut out: Vec<&'a VariantRecord> = self
            .lapper
            .find(q_start, q_end)
            .map(|iv| self.records[iv.val])
            .filter(|rec| &rec.key != exclude)
            .collect();
        out.sort_unstable_by(|a, b| a.key.cmp(&b.key));
        out
    }
}

/// Settings shared by every [`compare_contig`] call.
pub struct CompareOptions<'a> {
    pub regions: Option<&'a RegionSet>,
    pub overlap_slop: u64,
    pub homopolymer_min_len: u64,
    pub include_filtered: bool,
}

pub type VariantMap = HashMap<VariantKey, VariantRecord>;

/// Compare all variants from A and B on a single contig, run local haplotype reconciliation,
/// deduplicate alternate/redundant representations of the same variant within either VCF, and
/// annotate homopolymer distance, updating `result` in place.
/// Calling this contig-by-contig lets callers drop each contig's maps before reading the next.
/// The contig's reference sequence is loaded once here and dropped on return.
pub fn compare_contig(
    chrom: &str,
    mut a_map: VariantMap,
    mut b_map: VariantMap,
    reference: &Reference,
    opts: &CompareOptions<'_>,
    result: &mut ComparisonResult,
) -> Result<()> {
    let regions = opts.regions;
    let overlap_slop = opts.overlap_slop;
    let in_region = |key: &VariantKey| {
        regions.is_none_or(|reg| {
            let (s, e) = key.span();
            reg.overlap_distance(chrom, s, e).is_some()
        })
    };
    if !a_map.keys().chain(b_map.keys()).any(in_region) {
        return Ok(());
    }

    let seq = reference.load(chrom)?;
    let seq = seq.as_deref();

    // Phase 0: within each VCF, collapse the same indel placed differently in a repeat. Only
    // placements overlapping --region take part: a merge must never replace an in-region record
    // with an out-of-region one (which would then be skipped), and out-of-region duplicates are
    // not part of the comparison, so they are neither merged nor counted. Both sides are
    // planned against the other's unmodified state before either map changes, so the result
    // does not depend on which VCF is A.
    if let Some(seq) = seq {
        let a_groups = event_groups(seq, &a_map, in_region);
        let b_groups = event_groups(seq, &b_map, in_region);
        let a_plans = plan_merges(&a_map, &a_groups, &b_map, &b_groups);
        let b_plans = plan_merges(&b_map, &b_groups, &a_map, &a_groups);
        result.dedup_alt_reps.a += apply_merges(&mut a_map, a_plans);
        result.dedup_alt_reps.b += apply_merges(&mut b_map, b_plans);
    }
    let (a_map, b_map) = (&a_map, &b_map);

    // Build overlap indices across ALL variants on the contig (including outside --region bounds)
    // so that an unshared variant inside --region still reports overlapping variants across the bound.
    let a_idx = IntervalIndex::build(a_map);
    let b_idx = IntervalIndex::build(b_map);

    let contig_start = result.discordant.len();
    let mut shared_pass: HashSet<VariantKey> = HashSet::new();

    let mut all_keys: BTreeSet<&VariantKey> = BTreeSet::new();
    all_keys.extend(a_map.keys());
    all_keys.extend(b_map.keys());

    for key in all_keys {
        let (v_start, v_end) = key.span();
        let dist_to_bound = if let Some(reg) = regions {
            match reg.overlap_distance(chrom, v_start, v_end) {
                Some(d) => Some(d),
                None => continue,
            }
        } else {
            None
        };

        let opt_a = a_map.get(key);
        let opt_b = b_map.get(key);

        let category = match (opt_a, opt_b) {
            (Some(a), Some(b)) => match (a.is_pass, b.is_pass) {
                (true, true) if a.gt == b.gt => Category::SharedPass,
                (true, true) => Category::GtMismatch,
                (true, false) => Category::APassBFilt,
                (false, true) => Category::AFiltBPass,
                (false, false) => Category::SharedFilt,
            },
            (Some(a), None) if a.is_pass => Category::AOnlyPass,
            (Some(_), None) => Category::AOnlyFilt,
            (None, Some(b)) if b.is_pass => Category::BOnlyPass,
            (None, Some(_)) => Category::BOnlyFilt,
            (None, None) => unreachable!(),
        };

        if category == Category::SharedPass {
            result.exact_shared[vt_index(key.var_type())] += 1;
            if let Some(is_ti) = key.is_transition() {
                result.exact_shared_titv.add(is_ti);
            }
            shared_pass.insert(key.clone());
            continue;
        }

        let overlapping_other = match category {
            Category::AOnlyPass | Category::AOnlyFilt => b_idx
                .overlapping(v_start, v_end, overlap_slop, key)
                .into_iter()
                .map(|r| r.format_overlap_summary())
                .collect(),
            Category::BOnlyPass | Category::BOnlyFilt => a_idx
                .overlapping(v_start, v_end, overlap_slop, key)
                .into_iter()
                .map(|r| r.format_overlap_summary())
                .collect(),
            _ => {
                let mut ov = Vec::new();
                for r in a_idx.overlapping(v_start, v_end, overlap_slop, key) {
                    ov.push(format!("a:{}", r.format_overlap_summary()));
                }
                for r in b_idx.overlapping(v_start, v_end, overlap_slop, key) {
                    ov.push(format!("b:{}", r.format_overlap_summary()));
                }
                ov
            }
        };

        result.discordant.push(DiscordantVariant {
            chrom: chrom.to_string(),
            key: key.clone(),
            category,
            a_filter: opt_a.map(|a| Arc::clone(&a.filter)),
            b_filter: opt_b.map(|b| Arc::clone(&b.filter)),
            a_gt: opt_a.map(|a| a.gt.clone()),
            b_gt: opt_b.map(|b| b.gt.clone()),
            a_dp: opt_a.and_then(|a| a.dp),
            a_gq: opt_a.and_then(|a| a.gq),
            b_dp: opt_b.and_then(|b| b.dp),
            b_gq: opt_b.and_then(|b| b.gq),
            overlapping_other,
            dist_to_region_bound: dist_to_bound,
            dist_to_homopolymer: None,
            vep: None,
        });
    }

    if result.discordant.len() == contig_start {
        return Ok(());
    }

    let ctx = seq.map(|seq| ContigFasta { chrom, seq });
    let mut removed = vec![false; result.discordant.len() - contig_start];

    // Phase 2: Before haplotype reconciliation, remove unshared rows that duplicate exact-matched
    // `SharedPass` variants on the same contig (prevents TP+FP/FN and double-TP).
    if let Some(ref ctx) = ctx
        && !shared_pass.is_empty()
    {
        for (side_a, side_idx, dedup_cnt) in [
            (true, &a_idx, &mut result.dedup_alt_reps.a),
            (false, &b_idx, &mut result.dedup_alt_reps.b),
        ] {
            let unshared: Vec<usize> = (0..removed.len())
                .filter(|&i| {
                    let cat = result.discordant[contig_start + i].category;
                    if side_a {
                        matches!(cat, Category::AOnlyPass | Category::AOnlyFilt)
                    } else {
                        matches!(cat, Category::BOnlyPass | Category::BOnlyFilt)
                    }
                })
                .collect();
            *dedup_cnt += dedup_against_set(
                ctx,
                &result.discordant[contig_start..],
                &mut removed,
                &unshared,
                side_idx,
                &shared_pass,
            );
        }
    }

    // Phase 3: Local haplotype reconciliation across the 5 passes.
    let report = result.haplotype.get_or_insert_with(HaplotypeReport::default);
    for (pass, group) in &PASSES {
        let slice = &result.discordant[contig_start..];
        let a_vars = candidates(slice, &removed, pass.a_cats, true);
        let b_vars = candidates(slice, &removed, pass.b_cats, false);
        let summary = match group {
            PassGroup::Genotype => &mut report.genotype,
            PassGroup::Allele => &mut report.allele,
            PassGroup::Filtered => &mut report.filtered,
        };
        let matches = reconcile_contig(
            chrom,
            seq,
            &a_vars,
            &b_vars,
            pass.mode,
            summary,
        );

        for m in matches {
            if m.a_ids.len() == 1 && m.b_ids.len() == 1 && m.a_ids[0] == m.b_ids[0] {
                continue;
            }
            let a_labels: Vec<(usize, String)> = m
                .a_ids
                .iter()
                .map(|&i| (i, partner_label(&result.discordant[contig_start + i], true)))
                .collect();
            let b_labels: Vec<(usize, String)> = m
                .b_ids
                .iter()
                .map(|&i| (i, partner_label(&result.discordant[contig_start + i], false)))
                .collect();

            let a_set: HashSet<usize> = m.a_ids.iter().copied().collect();
            let b_set: HashSet<usize> = m.b_ids.iter().copied().collect();
            let mut all_ids: Vec<usize> = m.a_ids.iter().chain(m.b_ids.iter()).copied().collect();
            all_ids.sort_unstable();
            all_ids.dedup();

            for rel_idx in all_ids {
                let (in_a, in_b) = (a_set.contains(&rel_idx), b_set.contains(&rel_idx));
                let row = &mut result.discordant[contig_start + rel_idx];

                // If a two-sided row matched on only one side, split off the unmatched side.
                let split_row = match (in_a, in_b) {
                    (true, false) if row.b_filter.is_some() => {
                        Some(split_unmatched_side(row, true, &a_idx, overlap_slop))
                    }
                    (false, true) if row.a_filter.is_some() => {
                        Some(split_unmatched_side(row, false, &b_idx, overlap_slop))
                    }
                    _ => None,
                };

                row.category = pass.target;
                for (active, labels) in [(in_a, &b_labels), (in_b, &a_labels)] {
                    if active {
                        for (other, label) in labels {
                            if *other != rel_idx && !row.overlapping_other.contains(label) {
                                row.overlapping_other.push(label.clone());
                            }
                        }
                    }
                }
                if let Some(extra) = split_row {
                    result.discordant.push(extra);
                    removed.push(false);
                }
            }
        }
    }

    // Phase 4: Post-reconciliation duplicate resolution on each side independently.
    if let Some(ref ctx) = ctx {
        for (side_a, side_idx, dedup_cnt) in [
            (true, &a_idx, &mut result.dedup_alt_reps.a),
            (false, &b_idx, &mut result.dedup_alt_reps.b),
        ] {
            *dedup_cnt += dedup_side_post_reconcile(
                ctx,
                &result.discordant[contig_start..],
                &mut removed,
                side_idx,
                &shared_pass,
                side_a,
            );
        }
    }

    // Phase 5: Drop deduplicated rows from this contig's discordant slice.
    if removed.iter().any(|&r| r) {
        let tail = result.discordant.split_off(contig_start);
        for (idx, row) in tail.into_iter().enumerate() {
            if !removed[idx] {
                result.discordant.push(row);
            }
        }
    }

    if let Some(seq) = seq {
        annotate_homopolymer_distance(
            &mut result.discordant[contig_start..],
            seq,
            opts.homopolymer_min_len,
            opts.include_filtered,
        );
    }
    Ok(())
}

type CanonEdit = (u64, u64, Vec<u8>);

/// One VCF's in-region placements of the same indel event (identical canonical edit).
struct EventGroup {
    /// Placements with the best filter status (PASS over filtered); the merge keeps one.
    pool: Vec<VariantKey>,
    /// Placements with a worse filter status, which the merge drops.
    dropped: Vec<VariantKey>,
    /// Exactly two het placements in `pool`: merged into one hom-alt call. Unphased, that is the
    /// only diploid reading in which both are this event (in cis they would be a longer indel).
    upgrade: bool,
}

impl EventGroup {
    /// The genotype(s) this side calls for the event once merged.
    fn genotypes<'a>(&'a self, map: &'a VariantMap) -> Vec<&'a GenotypeClass> {
        if self.upgrade {
            vec![&GenotypeClass::HomAlt]
        } else {
            self.pool.iter().map(|k| &map[k].gt).collect()
        }
    }
}

/// Group a side's pure indels that pass `keep` (the `--region` filter) by canonical
/// (left-shifted) edit, including single placements (needed for the other side's lookups).
fn event_groups(
    seq: &[u8],
    map: &VariantMap,
    keep: impl Fn(&VariantKey) -> bool,
) -> HashMap<CanonEdit, EventGroup> {
    let mut keys_by_edit: HashMap<CanonEdit, Vec<VariantKey>> = HashMap::new();
    for key in map.keys().filter(|k| is_pure_indel(k) && keep(k)) {
        if let Some(ce) = canonical_edit(seq, key) {
            keys_by_edit.entry(ce).or_default().push(key.clone());
        }
    }
    keys_by_edit
        .into_iter()
        .map(|(ce, keys)| {
            let any_pass = keys.iter().any(|k| map[k].is_pass);
            let (pool, dropped): (Vec<_>, Vec<_>) =
                keys.into_iter().partition(|k| map[k].is_pass == any_pass);
            let upgrade = pool.len() == 2 && pool.iter().all(|k| map[k].gt == GenotypeClass::Het);
            (ce, EventGroup { pool, dropped, upgrade })
        })
        .collect()
}

/// How one multi-placement event group collapses to a single record.
struct MergePlan {
    keep: VariantKey,
    remove: Vec<VariantKey>,
    upgrade: bool,
}

/// Plan the collapse of each multi-placement event group in `map` (see [`EventGroup`]). Any
/// combination other than the het+het upgrade (hom + het, 3+ hets, ...) has no consistent
/// diploid reading and is treated as a redundant duplicate. The kept placement prefers agreeing
/// with the other VCF's merged genotype for the same event, then a placement the other VCF also
/// keeps a candidate at, then higher GQ, then the leftmost key.
fn plan_merges(
    map: &VariantMap,
    groups: &HashMap<CanonEdit, EventGroup>,
    other: &VariantMap,
    other_groups: &HashMap<CanonEdit, EventGroup>,
) -> Vec<MergePlan> {
    let mut plans = Vec::new();
    for (ce, group) in groups {
        if group.pool.len() + group.dropped.len() < 2 {
            continue;
        }
        let other_group = other_groups.get(ce);
        let other_gts = other_group.map(|g| g.genotypes(other)).unwrap_or_default();
        let other_pool: &[VariantKey] = other_group.map_or(&[], |g| &g.pool);
        let keep = group
            .pool
            .iter()
            .max_by_key(|k| {
                let r = &map[*k];
                let gt = if group.upgrade { &GenotypeClass::HomAlt } else { &r.gt };
                (other_gts.contains(&gt), other_pool.contains(k), r.gq, Reverse(*k))
            })
            .expect("pool holds the best filter status, so it is non-empty")
            .clone();
        let remove = group
            .pool
            .iter()
            .chain(&group.dropped)
            .filter(|k| **k != keep)
            .cloned()
            .collect();
        plans.push(MergePlan { keep, remove, upgrade: group.upgrade });
    }
    plans
}

/// Apply [`plan_merges`] output to `map`, returning the number of records removed.
fn apply_merges(map: &mut VariantMap, plans: Vec<MergePlan>) -> u64 {
    let mut removed = 0u64;
    for plan in plans {
        for key in &plan.remove {
            map.remove(key);
            removed += 1;
        }
        if plan.upgrade
            && let Some(rec) = map.get_mut(&plan.keep)
        {
            rec.gt = GenotypeClass::HomAlt;
        }
    }
    removed
}

/// Detach the unmatched side (`!keep_a`) from a two-sided row into its own unshared row.
fn split_unmatched_side(
    row: &mut DiscordantVariant,
    keep_a: bool,
    other_idx: &IntervalIndex<'_>,
    overlap_slop: u64,
) -> DiscordantVariant {
    let (filter, gt, dp, gq) = if keep_a {
        (
            row.b_filter.take().unwrap(),
            row.b_gt.take(),
            row.b_dp.take(),
            row.b_gq.take(),
        )
    } else {
        (
            row.a_filter.take().unwrap(),
            row.a_gt.take(),
            row.a_dp.take(),
            row.a_gq.take(),
        )
    };
    let is_pass = filter.as_ref() == "PASS";
    let category = match (keep_a, is_pass) {
        (true, true) => Category::BOnlyPass,
        (true, false) => Category::BOnlyFilt,
        (false, true) => Category::AOnlyPass,
        (false, false) => Category::AOnlyFilt,
    };
    let (v_start, v_end) = row.key.span();
    let overlapping_other = other_idx
        .overlapping(v_start, v_end, overlap_slop, &row.key)
        .into_iter()
        .map(|r| r.format_overlap_summary())
        .collect();
    DiscordantVariant {
        chrom: row.chrom.clone(),
        key: row.key.clone(),
        category,
        a_filter: (!keep_a).then(|| Arc::clone(&filter)),
        b_filter: keep_a.then_some(filter),
        a_gt: if keep_a { None } else { gt.clone() },
        b_gt: if keep_a { gt } else { None },
        a_dp: if keep_a { None } else { dp },
        a_gq: if keep_a { None } else { gq },
        b_dp: if keep_a { dp } else { None },
        b_gq: if keep_a { gq } else { None },
        overlapping_other,
        dist_to_region_bound: row.dist_to_region_bound,
        dist_to_homopolymer: None,
        vep: None,
    }
}

/// One haplotype reconciliation pass: which rows are candidates on each side, how genotypes are
/// used, and what the matched rows become.
struct Pass {
    mode: MatchMode,
    a_cats: &'static [Category],
    b_cats: &'static [Category],
    target: Category,
}

/// Passes run in order; each only sees rows still unmatched after the previous ones.
const PASSES: [(Pass, PassGroup); 5] = [
    (
        Pass {
            mode: MatchMode::Genotype,
            a_cats: &[Category::AOnlyPass, Category::GtMismatch, Category::APassBFilt],
            b_cats: &[Category::BOnlyPass, Category::GtMismatch, Category::AFiltBPass],
            target: Category::HapMatch,
        },
        PassGroup::Genotype,
    ),
    (
        Pass {
            mode: MatchMode::Allele,
            a_cats: &[Category::AOnlyPass, Category::APassBFilt],
            b_cats: &[Category::BOnlyPass, Category::AFiltBPass],
            target: Category::HapGtMismatch,
        },
        PassGroup::Allele,
    ),
    (
        Pass {
            mode: MatchMode::Allele,
            a_cats: &[Category::AOnlyPass],
            b_cats: &[Category::BOnlyFilt],
            target: Category::HapAPassBFilt,
        },
        PassGroup::Filtered,
    ),
    (
        Pass {
            mode: MatchMode::Allele,
            a_cats: &[Category::AOnlyFilt],
            b_cats: &[Category::BOnlyPass],
            target: Category::HapAFiltBPass,
        },
        PassGroup::Filtered,
    ),
    (
        Pass {
            mode: MatchMode::Allele,
            a_cats: &[Category::AOnlyFilt],
            b_cats: &[Category::BOnlyFilt],
            target: Category::HapSharedFilt,
        },
        PassGroup::Filtered,
    ),
];

#[derive(Clone, Copy)]
enum PassGroup {
    Genotype,
    Allele,
    Filtered,
}

fn partner_label(v: &DiscordantVariant, side_a: bool) -> String {
    let (filter, gt) = if side_a {
        (v.a_filter.as_deref(), v.a_gt.as_ref())
    } else {
        (v.b_filter.as_deref(), v.b_gt.as_ref())
    };
    format!(
        "{}:{}>{}:{}:{}",
        v.key.pos_1based(),
        v.key.ref_allele,
        v.key.alt_allele,
        filter.unwrap_or("PASS"),
        gt.map(ToString::to_string).unwrap_or_else(|| ".".to_string())
    )
}

fn candidates(
    rows: &[DiscordantVariant],
    removed: &[bool],
    cats: &[Category],
    side_a: bool,
) -> Vec<HapVariant> {
    rows.iter()
        .enumerate()
        .filter_map(|(idx, v)| {
            if removed[idx] || !cats.contains(&v.category) {
                return None;
            }
            let gt = if side_a { v.a_gt.as_ref() } else { v.b_gt.as_ref() }?;
            Some(HapVariant {
                id: idx,
                shared_id: None,
                key: v.key.clone(),
                gt: gt.clone(),
            })
        })
        .collect()
}

/// Reference context for deduplication on a single contig present in the FASTA.
struct ContigFasta<'a> {
    chrom: &'a str,
    seq: &'a [u8],
}

impl ContigFasta<'_> {
    fn flex(&self, key: &VariantKey) -> (u64, u64) {
        flex_span(self.seq, key)
    }

    fn allele_matches(&self, a: &[HapVariant], b: &[HapVariant]) -> Vec<crate::haplotype::HaplotypeMatch> {
        let mut scratch = HaplotypeSummary::default();
        reconcile_contig(self.chrom, Some(self.seq), a, b, MatchMode::Allele, &mut scratch)
    }
}

fn allele_hv(id: usize, key: &VariantKey) -> HapVariant {
    HapVariant {
        id,
        shared_id: None,
        key: key.clone(),
        gt: GenotypeClass::SiteOnly,
    }
}

/// Remove rows in `unmatched` that produce the exact same alternate allele(s) as any subset of
/// `reference` (in `MatchMode::Allele`). Returns the number of rows removed.
fn dedup_against_set(
    ctx: &ContigFasta<'_>,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    unmatched: &[usize],
    side_idx: &IntervalIndex<'_>,
    reference: &HashSet<VariantKey>,
) -> u64 {
    if unmatched.is_empty() || reference.is_empty() {
        return 0;
    }

    let mut nearby: HashSet<&VariantKey> = HashSet::new();
    for &i in unmatched {
        if removed[i] {
            continue;
        }
        let (fs, fe) = ctx.flex(&rows[i].key);
        for iv in side_idx
            .lapper
            .find(fs.saturating_sub(HAP_WINDOW_BP), fe.saturating_add(HAP_WINDOW_BP))
        {
            let key = &side_idx.records[iv.val].key;
            if reference.contains(key) {
                nearby.insert(key);
            }
        }
    }
    if nearby.is_empty() {
        return 0;
    }

    let mut sorted_nearby: Vec<&VariantKey> = nearby.into_iter().collect();
    sorted_nearby.sort_unstable();
    let ref_vars: Vec<HapVariant> = sorted_nearby
        .into_iter()
        .enumerate()
        .map(|(id, key)| allele_hv(id, key))
        .collect();

    // Haplotype check (e.g. shifted indel, MNV vs SNPs, complex indel vs SNP+indel). Same-event
    // indels within one VCF were already merged, so identical unmatched rows cannot combine.
    let mut count = 0u64;
    loop {
        let u_vars: Vec<HapVariant> = unmatched
            .iter()
            .filter(|&&i| !removed[i])
            .map(|&i| allele_hv(i, &rows[i].key))
            .collect();
        if u_vars.is_empty() {
            break;
        }
        let matches = ctx.allele_matches(&ref_vars, &u_vars);
        if matches.is_empty() {
            break;
        }
        for m in matches {
            for i in m.b_ids {
                if !removed[i] {
                    removed[i] = true;
                    count += 1;
                }
            }
        }
    }
    count
}

/// Collapse multi-variant self-duplicates among remaining unmatched rows (e.g. an unmatched MNV
/// alongside its constituent SNPs). Same-event indels were already merged in phase 0.
fn dedup_multi_variant_self(
    ctx: &ContigFasta<'_>,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    indices: &[usize],
    side_idx: &IntervalIndex<'_>,
) -> u64 {
    let mut active: Vec<usize> = indices.iter().copied().filter(|&i| !removed[i]).collect();
    if active.len() < 3 {
        return 0;
    }
    let key_to_idx: HashMap<&VariantKey, usize> =
        active.iter().map(|&i| (&rows[i].key, i)).collect();
    // Test longer/more composite variants first (e.g. drop MNV in favor of constituent SNPs).
    active.sort_by(|&i, &j| {
        let (ki, kj) = (&rows[i].key, &rows[j].key);
        let li = ki.ref_allele.len().max(ki.alt_allele.len());
        let lj = kj.ref_allele.len().max(kj.alt_allele.len());
        lj.cmp(&li).then_with(|| ki.cmp(kj))
    });

    let mut count = 0u64;
    for cand in active {
        if removed[cand] {
            continue;
        }
        let (fs, fe) = ctx.flex(&rows[cand].key);
        let others: Vec<HapVariant> = side_idx
            .lapper
            .find(fs.saturating_sub(HAP_WINDOW_BP), fe.saturating_add(HAP_WINDOW_BP))
            .filter_map(|iv| key_to_idx.get(&side_idx.records[iv.val].key).copied())
            .filter(|&o| o != cand && !removed[o])
            .map(|o| allele_hv(o, &rows[o].key))
            .collect();
        if others.len() >= 2 && !ctx.allele_matches(&[allele_hv(cand, &rows[cand].key)], &others).is_empty() {
            removed[cand] = true;
            count += 1;
        }
    }
    count
}

/// Post-reconciliation deduplication for one side (A or B) on a single contig.
fn dedup_side_post_reconcile(
    ctx: &ContigFasta<'_>,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    side_idx: &IntervalIndex<'_>,
    shared_pass: &HashSet<VariantKey>,
    side_a: bool,
) -> u64 {
    let (only_pass_cat, only_filt_cat) = if side_a {
        (Category::AOnlyPass, Category::AOnlyFilt)
    } else {
        (Category::BOnlyPass, Category::BOnlyFilt)
    };
    let collect_cat = |cat, removed: &[bool]| -> Vec<usize> {
        (0..rows.len())
            .filter(|&i| !removed[i] && rows[i].category == cat)
            .collect()
    };

    let mut count = 0u64;
    let only_pass = collect_cat(only_pass_cat, removed);
    if !only_pass.is_empty() {
        let mut matched_pass = shared_pass.clone();
        for (i, row) in rows.iter().enumerate() {
            if removed[i] {
                continue;
            }
            let matched = if side_a {
                row.a_filter.as_deref() == Some("PASS")
                    && matches!(
                        row.category,
                        Category::HapMatch
                            | Category::GtMismatch
                            | Category::HapGtMismatch
                            | Category::APassBFilt
                            | Category::HapAPassBFilt
                    )
            } else {
                row.b_filter.as_deref() == Some("PASS")
                    && matches!(
                        row.category,
                        Category::HapMatch
                            | Category::GtMismatch
                            | Category::HapGtMismatch
                            | Category::AFiltBPass
                            | Category::HapAFiltBPass
                    )
            };
            if matched {
                matched_pass.insert(row.key.clone());
            }
        }
        count += dedup_against_set(ctx, rows, removed, &only_pass, side_idx, &matched_pass);
        count += dedup_multi_variant_self(ctx, rows, removed, &only_pass, side_idx);
    }

    let only_filt = collect_cat(only_filt_cat, removed);
    if !only_filt.is_empty() {
        let mut kept = shared_pass.clone();
        for (i, row) in rows.iter().enumerate() {
            let present = if side_a { row.a_filter.is_some() } else { row.b_filter.is_some() };
            if !removed[i] && row.category != only_filt_cat && present {
                kept.insert(row.key.clone());
            }
        }
        count += dedup_against_set(ctx, rows, removed, &only_filt, side_idx, &kept);
    }

    count
}

/// Consolidate per-contig haplotype reconciliation diagnostics and print warnings once.
pub fn finalize_haplotype_report(result: &mut ComparisonResult) {
    let report = result.haplotype.get_or_insert_with(HaplotypeReport::default);

    let mut missing: HashSet<String> = HashSet::new();
    for s in [&report.genotype, &report.allele, &report.filtered] {
        for c in &s.contigs_missing_in_fasta {
            if missing.insert(c.clone()) {
                report.contigs_missing_in_fasta.push(c.clone());
            }
        }
    }
    for c in &report.contigs_missing_in_fasta {
        eprintln!(
            "Warning: contig '{c}' not found in FASTA; skipping haplotype reconciliation on this contig"
        );
    }
    let all_passes = [&report.genotype, &report.allele, &report.filtered];
    let ref_mismatch: usize = all_passes.iter().map(|s| s.clusters_skipped_ref_mismatch).sum();
    let oob: usize = all_passes.iter().map(|s| s.clusters_skipped_out_of_bounds).sum();
    if ref_mismatch > 0 {
        eprintln!(
            "Warning: skipped {ref_mismatch} haplotype cluster(s) because VCF REF allele did not match FASTA (check reference genome build)"
        );
    }
    if oob > 0 {
        eprintln!("Warning: skipped {oob} haplotype cluster(s) extending past contig end in FASTA");
    }
}
