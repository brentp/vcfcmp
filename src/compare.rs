use std::cmp::Reverse;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::Arc;

use anyhow::Result;
use hapmatch::{Call, Comparator, Genotype, Level, Status, StepStats};
use rust_lapper::{Interval, Lapper};

use crate::haplotype::{
    HAP_WINDOW_BP, HapContext, HapVariant, HaplotypeSummary, MatchMode, canonical_edit, flex_span,
    reconcile_contig, repeat_span, to_genotype,
};
use crate::homopolymer::annotate_homopolymer_distance;
use crate::reference::Reference;
use crate::region::RegionSet;
use crate::vaf::VafBins;
use crate::variant::{GenotypeClass, VarType, VariantKey, VariantRecord, is_symbolic};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Category {
    /// Same normalized key in A and B, both PASS, same genotype (with `--missing-gt vaf`, VAFs
    /// agree instead when either side lacks a genotype). Always emitted in TSV.
    SharedPass,
    /// Different representation, same genotype-aware haplotypes (both PASS).
    HapMatch,
    /// Same key in A and B, both PASS, different genotype (with `--missing-gt vaf`, VAFs disagree
    /// when either side lacks a genotype).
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
            Category::SharedPass
            | Category::HapMatch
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

    /// Genotype-level true positive (counted in [`ContingencyCounts::tp`]).
    pub fn is_tp(self) -> bool {
        matches!(self, Category::SharedPass | Category::HapMatch)
    }

    /// Whether this row is a discordant or haplotype-reconciled row that should receive
    /// expensive per-variant annotations (VEP and homopolymer distance; exact `shared_pass`
    /// matches are skipped to keep WGS runs fast).
    pub fn should_annotate_discordant(self, include_filtered: bool) -> bool {
        self != Category::SharedPass && self.should_emit(include_filtered)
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

impl std::ops::AddAssign for SidePair {
    fn add_assign(&mut self, rhs: Self) {
        self.a += rhs.a;
        self.b += rhs.b;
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

/// One VCF's call attributes for a variant row.
#[derive(Debug, Clone)]
pub struct SideCall {
    pub filter: Arc<str>,
    pub gt: GenotypeClass,
    pub dp: Option<i32>,
    pub gq: Option<i32>,
    pub vaf: Option<f64>,
}

impl SideCall {
    fn from_record(rec: &VariantRecord) -> Self {
        Self {
            filter: Arc::clone(&rec.filter),
            gt: rec.gt.clone(),
            dp: rec.dp,
            gq: rec.gq,
            vaf: rec.vaf,
        }
    }

    pub fn is_pass(&self) -> bool {
        self.filter.as_ref() == "PASS"
    }
}

#[derive(Debug, Clone)]
pub struct DiscordantVariant {
    pub chrom: Arc<str>,
    pub key: VariantKey,
    pub category: Category,
    /// `Some` iff the variant is present in A.
    pub a: Option<SideCall>,
    /// `Some` iff the variant is present in B.
    pub b: Option<SideCall>,
    pub overlapping_other: Vec<String>,
    pub hap_group: Option<u64>,
    pub dist_to_region_bound: Option<u64>,
    pub dist_to_homopolymer: Option<u64>,
    pub vep: Option<VepAnnotation>,
    /// One value per `--echtvar` column (empty when no archive was given).
    pub echtvar: Vec<String>,
}

impl DiscordantVariant {
    fn side(&self, side_a: bool) -> Option<&SideCall> {
        if side_a {
            self.a.as_ref()
        } else {
            self.b.as_ref()
        }
    }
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
    /// All evaluated variants (including `shared_pass` and rows not written unless
    /// `--include-filtered`; see [`Category::should_emit`]).
    pub discordant: Vec<DiscordantVariant>,
    pub haplotype: Option<HaplotypeReport>,
    /// Alternate/duplicate representations of the same variant within A or B deduplicated
    /// during comparison and haplotype reconciliation.
    pub dedup_alt_reps: SidePair,
    /// Non-symbolic in-region records whose REF allele did not match the FASTA sequence.
    pub ref_mismatch: SidePair,
    /// Non-symbolic in-region records extending past the contig end in the FASTA.
    pub out_of_bounds: SidePair,
    /// Monotonically increasing ID assigned to haplotype-reconciled clusters across contigs.
    next_hap_group: u64,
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
    fn alloc_hap_group(&mut self) -> u64 {
        self.next_hap_group += 1;
        self.next_hap_group
    }

    /// Compute all counts and Ti/Tv summaries from the final row categories. Call once after
    /// all comparison and haplotype reconciliation steps.
    pub fn finalize(&mut self) {
        let mut by_type = [ContingencyCounts::default(); 4];
        self.titv = TiTvSummary::default();

        for row in &self.discordant {
            let (ha, hb) = (row.a.is_some(), row.b.is_some());
            let c = &mut by_type[vt_index(row.key.var_type())];
            match row.category {
                Category::SharedPass | Category::HapMatch => c.tp.add(ha, hb),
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
                if row.a.as_ref().is_some_and(SideCall::is_pass) {
                    self.titv.a_pass.add(is_ti);
                }
                if row.b.as_ref().is_some_and(SideCall::is_pass) {
                    self.titv.b_pass.add(is_ti);
                }
                match row.category {
                    c if ha && c.is_tp() => self.titv.shared_pass.add(is_ti),
                    Category::AOnlyPass => self.titv.a_only_pass.add(is_ti),
                    Category::BOnlyPass => self.titv.b_only_pass.add(is_ti),
                    _ => {}
                }
            }
        }

        let mut all = ContingencyCounts::default();
        for c in &by_type {
            all.tp += c.tp;
            all.gt_mismatch += c.gt_mismatch;
            all.a_only_pass += c.a_only_pass;
            all.b_only_pass += c.b_only_pass;
            all.a_pass_b_filt += c.a_pass_b_filt;
            all.a_filt_b_pass += c.a_filt_b_pass;
            all.shared_filt += c.shared_filt;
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

    /// Return records whose span overlaps `[start - slop, end + slop)`, sorted by key.
    /// `exclude: Some(key)` omits that key; `None` keeps every overlapping record.
    fn overlapping(
        &self,
        start: u64,
        end: u64,
        slop: u64,
        exclude: Option<&VariantKey>,
    ) -> Vec<&'a VariantRecord> {
        let q_start = start.saturating_sub(slop);
        let q_end = end.saturating_add(slop);

        let mut out: Vec<&'a VariantRecord> = self
            .lapper
            .find(q_start, q_end)
            .map(|iv| self.records[iv.val])
            .filter(|rec| exclude.is_none_or(|ex| &rec.key != ex))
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
    /// `Some` with `--missing-gt vaf`: wherever either side lacks a genotype, VAF agreement under
    /// these bins decides whether the calls match.
    pub missing_gt_vaf: Option<&'a VafBins>,
    /// `--dedup-vaf-ratio`: within one VCF, calls are only collapsed as alternate representations
    /// of one event when their VAFs agree (see [`vafs_compatible`]); `0` disables the check.
    pub dedup_vaf_ratio: f64,
}

/// Two VAFs differing by at most this much always agree, however large their ratio.
pub const DEDUP_VAF_ABS_SLACK: f64 = 0.05;

/// Whether two VAFs of calls in one VCF can be the same event on one haplotype: the larger is at
/// most `max_ratio` times the smaller, or they differ by at most [`DEDUP_VAF_ABS_SLACK`]
/// (low VAFs are noisy). `max_ratio == 0` accepts everything.
pub fn vafs_compatible(x: f64, y: f64, max_ratio: f64) -> bool {
    if max_ratio == 0.0 {
        return true;
    }
    let (lo, hi) = if x <= y { (x, y) } else { (y, x) };
    hi - lo <= DEDUP_VAF_ABS_SLACK + 1e-9 || hi <= max_ratio * lo + 1e-9
}

/// Whether a pair of calls at the same allele agree when `seq` is absent or for VAF rescue:
/// genotypes must be equal, unless `missing_gt_vaf` is set and either side has no genotype, in
/// which case their VAFs must not disagree (a missing VAF on either side counts as agreement).
fn calls_agree(
    a_gt: &GenotypeClass,
    a_vaf: Option<f64>,
    b_gt: &GenotypeClass,
    b_vaf: Option<f64>,
    missing_gt_vaf: Option<&VafBins>,
) -> bool {
    match missing_gt_vaf {
        Some(bins) if !a_gt.has_genotype() || !b_gt.has_genotype() => {
            !bins.classify_pair(a_vaf, b_vaf).is_mismatch()
        }
        _ => a_gt == b_gt,
    }
}

/// With `--missing-gt vaf`, an allele-level group in which any member lacks a genotype is upgraded
/// to a genotype-level match when every A/B VAF pair in it agrees.
fn vaf_rescues_group(
    a_recs: &[&VariantRecord],
    b_recs: &[&VariantRecord],
    a_indices: &[usize],
    b_indices: &[usize],
    missing_gt_vaf: Option<&VafBins>,
) -> bool {
    let Some(bins) = missing_gt_vaf else {
        return false;
    };
    let a_calls = || a_indices.iter().map(|&i| a_recs[i]);
    let b_calls = || b_indices.iter().map(|&j| b_recs[j]);
    let any_missing = a_calls().chain(b_calls()).any(|r| !r.gt.has_genotype());
    let vafs_agree = a_calls()
        .all(|a| b_calls().all(|b| !bins.classify_pair(a.vaf, b.vaf).is_mismatch()));
    any_missing && vafs_agree
}

fn add_step_stats(summary: &mut HaplotypeSummary, step: &StepStats) {
    summary.candidate_a_variants += step.candidates_a;
    summary.candidate_b_variants += step.candidates_b;
    summary.clusters_evaluated += step.clusters_evaluated;
    summary.matched_clusters += step.matched_clusters;
    summary.matched_a_variants += step.matched_a;
    summary.matched_b_variants += step.matched_b;
    summary.clusters_skipped_too_large += step.skipped_too_large;
    summary.clusters_skipped_ref_mismatch += step.skipped_ref_mismatch;
    summary.clusters_skipped_out_of_bounds += step.skipped_out_of_bounds;
    summary.unevaluated_a_variants += step.unevaluated_a;
    summary.unevaluated_b_variants += step.unevaluated_b;
}

fn format_overlaps_one_sided(
    other_idx: &IntervalIndex<'_>,
    key: &VariantKey,
    slop: u64,
) -> Vec<String> {
    let (v_start, v_end) = key.span();
    other_idx
        .overlapping(v_start, v_end, slop, None)
        .into_iter()
        .map(|r| r.format_overlap_summary())
        .collect()
}

fn format_overlaps_two_sided(
    a_idx: &IntervalIndex<'_>,
    b_idx: &IntervalIndex<'_>,
    key: &VariantKey,
    slop: u64,
) -> Vec<String> {
    let (v_start, v_end) = key.span();
    let mut ov = Vec::new();
    for r in a_idx.overlapping(v_start, v_end, slop, Some(key)) {
        ov.push(format!("a:{}", r.format_overlap_summary()));
    }
    for r in b_idx.overlapping(v_start, v_end, slop, Some(key)) {
        ov.push(format!("b:{}", r.format_overlap_summary()));
    }
    ov
}

fn record_to_call<'a>(rec: &'a VariantRecord, missing_gt_vaf: bool) -> Call<'a> {
    let gt = if missing_gt_vaf && !rec.gt.has_genotype() {
        Genotype::Other
    } else {
        to_genotype(&rec.gt)
    };
    Call {
        pos: rec.key.pos,
        ref_allele: rec.key.ref_allele.as_bytes(),
        alt_allele: rec.key.alt_allele.as_bytes(),
        gt,
        filtered: !rec.is_pass(),
    }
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

    // With --region, matching runs on every variant that could share a haplotype cluster with
    // an in-region variant, and the region is applied to the results afterwards (like `vcfeval
    // --evaluation-regions`), so a match whose partner lies just across a bound is still found.
    // Phase 0 merges only remove keys, so this set stays a superset of what is needed.
    let considered = regions.map(|_| clustered_with_region(seq, &a_map, &b_map, in_region));
    let is_considered = |key: &VariantKey| considered.as_ref().is_none_or(|c| c.contains(key));

    // Phase 0: within each VCF, collapse the same indel placed differently in a repeat. Both
    // sides are planned against the other's unmodified state before either map changes, so the
    // result does not depend on which VCF is A.
    if let Some(seq) = seq {
        let a_groups = event_groups(seq, &a_map, is_considered);
        let b_groups = event_groups(seq, &b_map, is_considered);
        let a_merges = plan_merges(&a_map, &a_groups, &b_map, &b_groups, in_region);
        let b_merges = plan_merges(&b_map, &b_groups, &a_map, &a_groups, in_region);
        result.dedup_alt_reps.a += apply_merges(&mut a_map, a_merges, in_region);
        result.dedup_alt_reps.b += apply_merges(&mut b_map, b_merges, in_region);
        let (a_mm, a_oob) = count_ref_issues(seq, &a_map, in_region);
        let (b_mm, b_oob) = count_ref_issues(seq, &b_map, in_region);
        result.ref_mismatch += SidePair { a: a_mm, b: b_mm };
        result.out_of_bounds += SidePair { a: a_oob, b: b_oob };
    }
    let (a_map, b_map) = (&a_map, &b_map);

    // Build overlap indices across ALL variants on the contig (including outside --region bounds)
    // so that an unshared variant inside --region still reports overlapping variants across the bound.
    let a_idx = IntervalIndex::build(a_map);
    let b_idx = IntervalIndex::build(b_map);

    // Exact PASS/PASS genotype matches, in or out of --region (out-of-region ones are only
    // haplotype context and are not counted or emitted).
    let chrom_arc: Arc<str> = Arc::from(chrom);
    let mut shared_pass: HashSet<VariantKey> = HashSet::new();
    let mut shared_rows: Vec<DiscordantVariant> = Vec::new();
    let mut rows: Vec<ContigRow> = Vec::new();
    let mut group_in_region: Vec<bool> = Vec::new();

    if let Some(seq) = seq {
        // Phase 1 & 2: Exact pairing + tiered local haplotype reconciliation via `hapmatch::Comparator`.
        let mut a_recs: Vec<&VariantRecord> =
            a_map.values().filter(|r| is_considered(&r.key)).collect();
        let mut b_recs: Vec<&VariantRecord> =
            b_map.values().filter(|r| is_considered(&r.key)).collect();
        a_recs.sort_unstable_by(|x, y| x.key.cmp(&y.key));
        b_recs.sort_unstable_by(|x, y| x.key.cmp(&y.key));

        let missing_vaf = opts.missing_gt_vaf.is_some();
        let a_calls: Vec<Call<'_>> = a_recs
            .iter()
            .map(|r| record_to_call(r, missing_vaf))
            .collect();
        let b_calls: Vec<Call<'_>> = b_recs
            .iter()
            .map(|r| record_to_call(r, missing_vaf))
            .collect();

        let cmp = Comparator::new().compare_contig(seq, &a_calls, &b_calls);

        if cmp
            .steps
            .iter()
            .any(|s| s.candidates_a > 0 || s.candidates_b > 0)
        {
            let report = result
                .haplotype
                .get_or_insert_with(HaplotypeReport::default);
            for step in &cmp.steps {
                let summary = if step.level == Level::Genotype {
                    &mut report.genotype
                } else if !step.a_filtered && !step.b_filtered {
                    &mut report.allele
                } else {
                    &mut report.filtered
                };
                add_step_stats(summary, step);
            }
        }

        let region_info = |key: &VariantKey| {
            let (s, e) = key.span();
            let dist = regions.and_then(|reg| reg.overlap_distance(chrom, s, e));
            let in_reg = regions.is_none() || dist.is_some();
            (dist, in_reg)
        };

        for g in cmp.groups {
            if g.exact {
                let ra = a_recs[g.a[0]];
                let rb = b_recs[g.b[0]];
                let (dist_to_bound, key_in_region) = region_info(&ra.key);
                let category = match (g.level, ra.is_pass(), rb.is_pass()) {
                    (Level::Genotype, true, true) => Category::SharedPass,
                    (Level::Allele, true, true)
                        if vaf_rescues_group(&a_recs, &b_recs, &g.a, &g.b, opts.missing_gt_vaf) =>
                    {
                        Category::SharedPass
                    }
                    (Level::Allele, true, true) => Category::GtMismatch,
                    (_, true, false) => Category::APassBFilt,
                    (_, false, true) => Category::AFiltBPass,
                    (_, false, false) => Category::SharedFilt,
                };
                if category == Category::SharedPass {
                    if key_in_region {
                        shared_rows.push(DiscordantVariant {
                            chrom: Arc::clone(&chrom_arc),
                            key: ra.key.clone(),
                            category,
                            a: Some(SideCall::from_record(ra)),
                            b: Some(SideCall::from_record(rb)),
                            overlapping_other: Vec::new(),
                            hap_group: None,
                            dist_to_region_bound: dist_to_bound,
                            dist_to_homopolymer: None,
                            echtvar: Vec::new(),
                            vep: None,
                        });
                    }
                    shared_pass.insert(ra.key.clone());
                } else {
                    rows.push(ContigRow {
                        row: DiscordantVariant {
                            chrom: Arc::clone(&chrom_arc),
                            key: ra.key.clone(),
                            category,
                            a: Some(SideCall::from_record(ra)),
                            b: Some(SideCall::from_record(rb)),
                            overlapping_other: format_overlaps_two_sided(
                                &a_idx,
                                &b_idx,
                                &ra.key,
                                overlap_slop,
                            ),
                            hap_group: None,
                            dist_to_region_bound: dist_to_bound,
                            dist_to_homopolymer: None,
                            echtvar: Vec::new(),
                            vep: None,
                        },
                        in_region: key_in_region,
                        removed: false,
                        group: None,
                    });
                }
                continue;
            }

            // Haplotype-reconciled group (`!g.exact`).
            let a_pass = a_recs[g.a[0]].is_pass();
            let b_pass = b_recs[g.b[0]].is_pass();
            let category = match (g.level, a_pass, b_pass) {
                (Level::Genotype, true, true) => Category::HapMatch,
                (Level::Allele, true, true)
                    if vaf_rescues_group(&a_recs, &b_recs, &g.a, &g.b, opts.missing_gt_vaf) =>
                {
                    Category::HapMatch
                }
                (Level::Allele, true, true) => Category::HapGtMismatch,
                (_, true, false) => Category::HapAPassBFilt,
                (_, false, true) => Category::HapAFiltBPass,
                (_, false, false) => Category::HapSharedFilt,
            };

            let group_id = group_in_region.len();
            let global_hap_group = result.alloc_hap_group();
            let any_in_reg = g
                .a
                .iter()
                .map(|&i| &a_recs[i].key)
                .chain(g.b.iter().map(|&j| &b_recs[j].key))
                .any(|k| region_info(k).1);
            group_in_region.push(any_in_reg);

            let a_labels: Vec<(&VariantKey, String)> = g
                .a
                .iter()
                .map(|&i| (&a_recs[i].key, a_recs[i].format_overlap_summary()))
                .collect();
            let b_labels: Vec<(&VariantKey, String)> = g
                .b
                .iter()
                .map(|&j| (&b_recs[j].key, b_recs[j].format_overlap_summary()))
                .collect();

            let b_by_key: HashMap<&VariantKey, &VariantRecord> =
                g.b.iter().map(|&j| (&b_recs[j].key, b_recs[j])).collect();
            let mut emitted_b_keys: HashSet<&VariantKey> = HashSet::new();

            for &i in &g.a {
                let ra = a_recs[i];
                let rb = b_by_key.get(&ra.key).copied();
                if rb.is_some() {
                    emitted_b_keys.insert(&ra.key);
                }
                let two_sided = rb.is_some();
                let mut overlapping_other = if two_sided {
                    format_overlaps_two_sided(&a_idx, &b_idx, &ra.key, overlap_slop)
                } else {
                    format_overlaps_one_sided(&b_idx, &ra.key, overlap_slop)
                };
                for &(bk, ref label) in &b_labels {
                    if *bk != ra.key {
                        let entry = if two_sided {
                            format!("b:{label}")
                        } else {
                            label.clone()
                        };
                        if !overlapping_other.contains(&entry) {
                            overlapping_other.push(entry);
                        }
                    }
                }
                if two_sided {
                    for &(ak, ref label) in &a_labels {
                        if *ak != ra.key {
                            let entry = format!("a:{label}");
                            if !overlapping_other.contains(&entry) {
                                overlapping_other.push(entry);
                            }
                        }
                    }
                }
                let (dist_to_bound, key_in_region) = region_info(&ra.key);
                rows.push(ContigRow {
                    row: DiscordantVariant {
                        chrom: Arc::clone(&chrom_arc),
                        key: ra.key.clone(),
                        category,
                        a: Some(SideCall::from_record(ra)),
                        b: rb.map(SideCall::from_record),
                        overlapping_other,
                        hap_group: Some(global_hap_group),
                        dist_to_region_bound: dist_to_bound,
                        dist_to_homopolymer: None,
                        echtvar: Vec::new(),
                        vep: None,
                    },
                    in_region: key_in_region,
                    removed: false,
                    group: Some(group_id),
                });
            }

            for &j in &g.b {
                let rb = b_recs[j];
                if emitted_b_keys.contains(&rb.key) {
                    continue;
                }
                let mut overlapping_other =
                    format_overlaps_one_sided(&a_idx, &rb.key, overlap_slop);
                for &(ak, ref label) in &a_labels {
                    if *ak != rb.key && !overlapping_other.contains(label) {
                        overlapping_other.push(label.clone());
                    }
                }
                let (dist_to_bound, key_in_region) = region_info(&rb.key);
                rows.push(ContigRow {
                    row: DiscordantVariant {
                        chrom: Arc::clone(&chrom_arc),
                        key: rb.key.clone(),
                        category,
                        a: None,
                        b: Some(SideCall::from_record(rb)),
                        overlapping_other,
                        hap_group: Some(global_hap_group),
                        dist_to_region_bound: dist_to_bound,
                        dist_to_homopolymer: None,
                        echtvar: Vec::new(),
                        vep: None,
                    },
                    in_region: key_in_region,
                    removed: false,
                    group: Some(group_id),
                });
            }
        }

        // Unmatched / unevaluated calls from A and B.
        for (i, st) in cmp.a.iter().enumerate() {
            if matches!(st, Status::Unmatched | Status::Unevaluated(_)) {
                let ra = a_recs[i];
                let (dist_to_bound, key_in_region) = region_info(&ra.key);
                let category = if ra.is_pass() {
                    Category::AOnlyPass
                } else {
                    Category::AOnlyFilt
                };
                rows.push(ContigRow {
                    row: DiscordantVariant {
                        chrom: Arc::clone(&chrom_arc),
                        key: ra.key.clone(),
                        category,
                        a: Some(SideCall::from_record(ra)),
                        b: None,
                        overlapping_other: format_overlaps_one_sided(
                            &b_idx,
                            &ra.key,
                            overlap_slop,
                        ),
                        hap_group: None,
                        dist_to_region_bound: dist_to_bound,
                        dist_to_homopolymer: None,
                        echtvar: Vec::new(),
                        vep: None,
                    },
                    in_region: key_in_region,
                    removed: false,
                    group: None,
                });
            }
        }
        for (j, st) in cmp.b.iter().enumerate() {
            if matches!(st, Status::Unmatched | Status::Unevaluated(_)) {
                let rb = b_recs[j];
                let (dist_to_bound, key_in_region) = region_info(&rb.key);
                let category = if rb.is_pass() {
                    Category::BOnlyPass
                } else {
                    Category::BOnlyFilt
                };
                rows.push(ContigRow {
                    row: DiscordantVariant {
                        chrom: Arc::clone(&chrom_arc),
                        key: rb.key.clone(),
                        category,
                        a: None,
                        b: Some(SideCall::from_record(rb)),
                        overlapping_other: format_overlaps_one_sided(
                            &a_idx,
                            &rb.key,
                            overlap_slop,
                        ),
                        hap_group: None,
                        dist_to_region_bound: dist_to_bound,
                        dist_to_homopolymer: None,
                        echtvar: Vec::new(),
                        vep: None,
                    },
                    in_region: key_in_region,
                    removed: false,
                    group: None,
                });
            }
        }
    } else {
        // Contig absent from FASTA: exact-key comparison only, recording missing contig stats.
        let mut all_keys: BTreeSet<&VariantKey> = BTreeSet::new();
        all_keys.extend(a_map.keys());
        all_keys.extend(b_map.keys());

        for key in all_keys {
            if !is_considered(key) {
                continue;
            }
            let (v_start, v_end) = key.span();
            let dist_to_bound = regions.and_then(|reg| reg.overlap_distance(chrom, v_start, v_end));
            let key_in_region = regions.is_none() || dist_to_bound.is_some();

            let opt_a = a_map.get(key);
            let opt_b = b_map.get(key);

            let category = match (opt_a, opt_b) {
                (Some(a), Some(b)) => match (a.is_pass(), b.is_pass()) {
                    (true, true)
                        if calls_agree(&a.gt, a.vaf, &b.gt, b.vaf, opts.missing_gt_vaf) =>
                    {
                        Category::SharedPass
                    }
                    (true, true) => Category::GtMismatch,
                    (true, false) => Category::APassBFilt,
                    (false, true) => Category::AFiltBPass,
                    (false, false) => Category::SharedFilt,
                },
                (Some(a), None) if a.is_pass() => Category::AOnlyPass,
                (Some(_), None) => Category::AOnlyFilt,
                (None, Some(b)) if b.is_pass() => Category::BOnlyPass,
                (None, Some(_)) => Category::BOnlyFilt,
                (None, None) => unreachable!(),
            };

            if category == Category::SharedPass {
                if key_in_region {
                    shared_rows.push(DiscordantVariant {
                        chrom: Arc::clone(&chrom_arc),
                        key: key.clone(),
                        category,
                        a: opt_a.map(SideCall::from_record),
                        b: opt_b.map(SideCall::from_record),
                        overlapping_other: Vec::new(),
                        hap_group: None,
                        dist_to_region_bound: dist_to_bound,
                        dist_to_homopolymer: None,
                        echtvar: Vec::new(),
                        vep: None,
                    });
                }
                shared_pass.insert(key.clone());
                continue;
            }

            let overlapping_other = match category {
                Category::AOnlyPass | Category::AOnlyFilt => {
                    format_overlaps_one_sided(&b_idx, key, overlap_slop)
                }
                Category::BOnlyPass | Category::BOnlyFilt => {
                    format_overlaps_one_sided(&a_idx, key, overlap_slop)
                }
                _ => format_overlaps_two_sided(&a_idx, &b_idx, key, overlap_slop),
            };

            rows.push(ContigRow {
                row: DiscordantVariant {
                    chrom: Arc::clone(&chrom_arc),
                    key: key.clone(),
                    category,
                    a: opt_a.map(SideCall::from_record),
                    b: opt_b.map(SideCall::from_record),
                    overlapping_other,
                    hap_group: None,
                    dist_to_region_bound: dist_to_bound,
                    dist_to_homopolymer: None,
                    echtvar: Vec::new(),
                    vep: None,
                },
                in_region: key_in_region,
                removed: false,
                group: None,
            });
        }

        if !rows.is_empty() {
            let report = result
                .haplotype
                .get_or_insert_with(HaplotypeReport::default);
            let a_unmatched = rows.iter().filter(|r| r.row.a.is_some()).count();
            let b_unmatched = rows.iter().filter(|r| r.row.b.is_some()).count();
            if a_unmatched > 0 && b_unmatched > 0 {
                if !report
                    .genotype
                    .contigs_missing_in_fasta
                    .iter()
                    .any(|c| c == chrom)
                {
                    report.genotype.contigs_missing_in_fasta.push(chrom.to_string());
                }
                report.genotype.unevaluated_a_variants += a_unmatched;
                report.genotype.unevaluated_b_variants += b_unmatched;
            }
        }
    }

    if rows.is_empty() {
        if !shared_rows.is_empty() {
            let contig_start = result.discordant.len();
            result.discordant.extend(shared_rows);
            result.discordant[contig_start..].sort_by(|a, b| a.key.cmp(&b.key));
        }
        return Ok(());
    }

    // Phase 3: Post-reconciliation duplicate resolution on each side independently.
    if let Some(seq) = seq {
        for (side_a, side_idx) in [(true, &a_idx), (false, &b_idx)] {
            dedup_side_post_reconcile(
                chrom,
                seq,
                &mut rows,
                side_idx,
                &shared_pass,
                side_a,
                opts.dedup_vaf_ratio,
            );
        }
    }

    // Phase 4: Commit surviving rows, counting only in-region removed duplicates, and keep
    // out-of-region rows belonging to a haplotype match with an in-region member.
    let contig_start = result.discordant.len();
    result.discordant.extend(shared_rows);
    for cr in rows {
        if cr.removed {
            if cr.in_region {
                if cr.row.a.is_some() {
                    result.dedup_alt_reps.a += 1;
                } else {
                    result.dedup_alt_reps.b += 1;
                }
            }
            continue;
        }
        if cr.in_region || cr.group.is_some_and(|g| group_in_region[g]) {
            result.discordant.push(cr.row);
        }
    }
    // Keep contig rows coordinate-sorted (rows detached by `split_unmatched_side` were appended).
    result.discordant[contig_start..].sort_by(|a, b| a.key.cmp(&b.key));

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

/// Per-row working state inside [`compare_contig`].
struct ContigRow {
    row: DiscordantVariant,
    in_region: bool,
    removed: bool,
    group: Option<usize>,
}

type CanonEdit = (u64, u64, Vec<u8>);

/// One VCF's considered placements of the same indel event (identical canonical edit).
struct EventGroup {
    /// Placements with the best filter status (PASS over filtered); the merge keeps one.
    pool: Vec<VariantKey>,
    /// Placements with a worse filter status, which the merge drops.
    dropped: Vec<VariantKey>,
    /// Exactly two het placements in `pool`: merged into one hom-alt call. Unphased, that is the
    /// only diploid reading in which both are this event (in cis they would be a longer indel).
    upgrade: bool,
    /// Another variant of the same VCF that breaks the repeat (e.g. a SNP inside it) lies within
    /// the placements' slide range. The placements are equivalent on the bare reference, but on
    /// the haplotype they may fall on either side of that variant and be different events, so
    /// they are never merged.
    blocked: bool,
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

/// Group a side's pure indels that pass `keep` by canonical (left-shifted) edit, including
/// single placements (needed for the other side's lookups).
fn event_groups(
    seq: &[u8],
    map: &VariantMap,
    keep: impl Fn(&VariantKey) -> bool,
) -> HashMap<CanonEdit, EventGroup> {
    let mut keys_by_edit: HashMap<CanonEdit, Vec<VariantKey>> = HashMap::new();
    for key in map.keys().filter(|k| keep(k)) {
        if let Some(ce) = canonical_edit(seq, key) {
            keys_by_edit.entry(ce).or_default().push(key.clone());
        }
    }
    // Span index over every record of this VCF, built only if some event has 2+ placements.
    let span_index = keys_by_edit
        .values()
        .any(|keys| keys.len() > 1)
        .then(|| IntervalIndex::build(map));
    keys_by_edit
        .into_iter()
        .map(|(ce, keys)| {
            let blocked = span_index.as_ref().is_some_and(|idx| {
                keys.len() > 1 && {
                    let (lo, hi) = keys
                        .iter()
                        .filter_map(|k| repeat_span(seq, k))
                        .fold((u64::MAX, 0), |(lo, hi), (s, e)| (lo.min(s), hi.max(e)));
                    let is_ins = !ce.2.is_empty();
                    let q_lo = if is_ins { lo.saturating_sub(1) } else { lo };
                    // Only edits that actually hit the unpadded repeat `[lo, hi)` can break it
                    // (flanking SNPs on the anchor base do not). Another pure indel that slides
                    // across the whole range keeps the repeat intact, so it does not block.
                    lo < hi
                        && idx.lapper.find(q_lo, hi).any(|iv| {
                            let other = &idx.records[iv.val].key;
                            if keys.contains(other) {
                                return false;
                            }
                            let (e_start, e_end, _) = other.minimal_edit();
                            let hits_repeat = if e_start == e_end {
                                // For insertion groups, a foreign insertion exactly at `lo` or
                                // `hi` counts as a hit on purpose: two insertions at the same
                                // point have an ambiguous order, so this errs toward blocking.
                                if is_ins {
                                    lo <= e_start && e_start <= hi
                                } else {
                                    lo < e_start && e_start < hi
                                }
                            } else {
                                e_start < hi && e_end > lo
                            };
                            hits_repeat
                                && !repeat_span(seq, other)
                                    .is_some_and(|(o_lo, o_hi)| o_lo <= lo && o_hi >= hi)
                        })
                }
            });
            let any_pass = keys.iter().any(|k| map[k].is_pass());
            let (pool, dropped): (Vec<_>, Vec<_>) =
                keys.into_iter().partition(|k| map[k].is_pass() == any_pass);
            let upgrade =
                !blocked && pool.len() == 2 && pool.iter().all(|k| map[k].gt == GenotypeClass::Het);
            (
                ce,
                EventGroup {
                    pool,
                    dropped,
                    upgrade,
                    blocked,
                },
            )
        })
        .collect()
}

/// Plan the collapse of each multi-placement event group in `map` (see [`EventGroup`]). Returns
/// `(keep, remove, upgrade)` per merged group. The kept placement prefers inside --region (so an
/// in-region placement is never evicted in favor of an out-of-region duplicate), then agreeing
/// with the other VCF's merged genotype for the same event, then a shared candidate key, then
/// higher GQ, then leftmost key.
fn plan_merges(
    map: &VariantMap,
    groups: &HashMap<CanonEdit, EventGroup>,
    other: &VariantMap,
    other_groups: &HashMap<CanonEdit, EventGroup>,
    in_region: impl Fn(&VariantKey) -> bool,
) -> Vec<(VariantKey, Vec<VariantKey>, bool)> {
    groups
        .iter()
        .filter(|(_, g)| !g.blocked && g.pool.len() + g.dropped.len() >= 2)
        .map(|(ce, group)| {
            let other_group = other_groups.get(ce);
            let other_gts = other_group.map(|g| g.genotypes(other)).unwrap_or_default();
            let other_pool: &[VariantKey] = other_group.map_or(&[], |g| &g.pool);
            let keep = group
                .pool
                .iter()
                .max_by_key(|k| {
                    let r = &map[*k];
                    let gt = if group.upgrade {
                        &GenotypeClass::HomAlt
                    } else {
                        &r.gt
                    };
                    (
                        in_region(k),
                        other_gts.contains(&gt),
                        other_pool.contains(k),
                        r.gq,
                        Reverse(*k),
                    )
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
            (keep, remove, group.upgrade)
        })
        .collect()
}

/// Apply [`plan_merges`] output to `map`, returning the number of in-region records removed.
fn apply_merges(
    map: &mut VariantMap,
    plans: Vec<(VariantKey, Vec<VariantKey>, bool)>,
    in_region: impl Fn(&VariantKey) -> bool,
) -> u64 {
    let mut removed = 0u64;
    for (keep, remove, upgrade) in plans {
        for key in &remove {
            map.remove(key);
            removed += u64::from(in_region(key));
        }
        if upgrade && let Some(rec) = map.get_mut(&keep) {
            rec.gt = GenotypeClass::HomAlt;
        }
    }
    removed
}

/// Keys of A and B that can share a haplotype cluster with an in-region variant. Variants are
/// chained when their flexible spans (see [`flex_span`]) lie within `HAP_WINDOW_BP` of each
/// other, and every chain holding an in-region variant is kept whole. Haplotype clusters and
/// duplicate checks only ever link variants within that distance, so they stay inside a chain.
fn clustered_with_region(
    seq: Option<&[u8]>,
    a_map: &VariantMap,
    b_map: &VariantMap,
    in_region: impl Fn(&VariantKey) -> bool,
) -> HashSet<VariantKey> {
    let mut spans: Vec<(u64, u64, &VariantKey)> = a_map
        .keys()
        .chain(b_map.keys().filter(|k| !a_map.contains_key(*k)))
        .map(|k| {
            let (s, e) = seq.map_or_else(|| k.span(), |seq| flex_span(seq, k));
            (s, e, k)
        })
        .collect();
    spans.sort_unstable_by_key(|&(s, e, _)| (s, e));

    let mut kept = HashSet::new();
    let mut chain: Vec<&VariantKey> = Vec::new();
    let mut chain_end = 0u64;
    let mut chain_hit = false;
    for (s, e, key) in spans {
        if !chain.is_empty() && s > chain_end.saturating_add(HAP_WINDOW_BP) {
            if chain_hit {
                kept.extend(chain.drain(..).cloned());
            } else {
                chain.clear();
            }
            chain_hit = false;
        }
        chain_end = if chain.is_empty() {
            e
        } else {
            chain_end.max(e)
        };
        chain_hit |= in_region(key);
        chain.push(key);
    }
    if chain_hit {
        kept.extend(chain.into_iter().cloned());
    }
    kept
}

fn allele_hv(id: usize, key: &VariantKey) -> HapVariant {
    HapVariant {
        id,
        shared_id: None,
        key: key.clone(),
        gt: GenotypeClass::SiteOnly,
    }
}

fn allele_matches(
    chrom: &str,
    seq: &[u8],
    a: &[HapVariant],
    b: &[HapVariant],
    context: &HapContext,
) -> Vec<crate::haplotype::HaplotypeMatch> {
    let mut scratch = HaplotypeSummary::default();
    reconcile_contig(
        chrom,
        Some(seq),
        a,
        b,
        context,
        MatchMode::Allele,
        &mut scratch,
    )
}

fn row_hvs(rows: &[ContigRow], ids: impl IntoIterator<Item = usize>) -> Vec<HapVariant> {
    ids.into_iter()
        .map(|i| allele_hv(i, &rows[i].row.key))
        .collect()
}

/// Per-side post-reconciliation deduplication state for a single contig.
///
/// Calls collapsed as one event written two ways sit on one haplotype, so they must show similar
/// VAFs: a group is only collapsed when every pair of VAFs in it (the calls removed and the calls
/// they are equivalent to) is [`vafs_compatible`]; a missing VAF counts as agreement. This keeps
/// e.g. an MNV at VAF 0.41 apart from one of its SNPs called at 0.03 (other reads), and a +1 A at
/// 0.33 apart from a -1 A and +2 A at 0.06/0.04, while an MNV and its SNPs at 0.19-0.29 collapse.
struct SideDedup<'a> {
    chrom: &'a str,
    seq: &'a [u8],
    side_idx: &'a IntervalIndex<'a>,
    removed: HashSet<VariantKey>,
    max_vaf_ratio: f64,
    vafs: HashMap<&'a VariantKey, Option<f64>>,
}

impl<'a> SideDedup<'a> {
    fn new(
        chrom: &'a str,
        seq: &'a [u8],
        side_idx: &'a IntervalIndex<'a>,
        max_vaf_ratio: f64,
    ) -> Self {
        let vafs = side_idx
            .records
            .iter()
            .map(|rec| (&rec.key, rec.vaf))
            .collect();
        Self {
            chrom,
            seq,
            side_idx,
            removed: HashSet::new(),
            max_vaf_ratio,
            vafs,
        }
    }

    /// Whether every pair of VAFs among `keys` agrees (missing VAFs never disagree).
    fn vafs_agree<'k>(&self, keys: impl IntoIterator<Item = &'k VariantKey>) -> bool {
        let vafs: Vec<f64> = keys
            .into_iter()
            .filter_map(|k| self.vafs.get(k).copied().flatten())
            .collect();
        vafs.iter().enumerate().all(|(i, &x)| {
            vafs[i + 1..]
                .iter()
                .all(|&y| vafs_compatible(x, y, self.max_vaf_ratio))
        })
    }

    fn remove(&mut self, rows: &mut [ContigRow], i: usize) -> bool {
        if rows[i].removed {
            return false;
        }
        rows[i].removed = true;
        self.removed.insert(rows[i].row.key.clone());
        true
    }

    /// Confirm a candidate allele-level dedup match (`used` vs `cand`) against all other surviving
    /// variants on this side in the local `flex_span` window (PASS-only when `pass_only` is set),
    /// returning the confirmed `cand` ids.
    fn confirm_local(
        &self,
        used: &[HapVariant],
        cand: &[HapVariant],
        pass_only: bool,
    ) -> Vec<usize> {
        let (lo, hi) = used
            .iter()
            .chain(cand)
            .map(|v| flex_span(self.seq, &v.key))
            .fold((u64::MAX, 0u64), |(lo, hi), (s, e)| (lo.min(s), hi.max(e)));
        let mut ctx = HapContext::default();
        for iv in self.side_idx.lapper.find(lo, hi) {
            let rec = self.side_idx.records[iv.val];
            if (pass_only && !rec.is_pass())
                || self.removed.contains(&rec.key)
                || used.iter().chain(cand).any(|v| v.key == rec.key)
            {
                continue;
            }
            let hv = HapVariant {
                shared_id: Some(ctx.a.len()),
                ..allele_hv(iv.val, &rec.key)
            };
            ctx.a.push(hv.clone());
            ctx.b.push(hv);
        }
        if ctx.a.is_empty() {
            cand.iter().map(|v| v.id).collect()
        } else {
            allele_matches(self.chrom, self.seq, used, cand, &ctx)
                .into_iter()
                .flat_map(|vm| vm.b_ids)
                .collect()
        }
    }

    /// Mark rows in `unmatched` as removed when they produce the exact same alternate allele(s) as
    /// any subset of `reference` (in `MatchMode::Allele`).
    fn against_set(
        &mut self,
        rows: &mut [ContigRow],
        unmatched: &[usize],
        reference: &HashSet<VariantKey>,
        pass_only: bool,
    ) {
        if unmatched.is_empty() || reference.is_empty() {
            return;
        }

        let mut nearby: HashSet<&VariantKey> = HashSet::new();
        for &i in unmatched {
            if rows[i].removed {
                continue;
            }
            let (fs, fe) = flex_span(self.seq, &rows[i].row.key);
            for iv in self.side_idx.lapper.find(
                fs.saturating_sub(HAP_WINDOW_BP),
                fe.saturating_add(HAP_WINDOW_BP),
            ) {
                let key = &self.side_idx.records[iv.val].key;
                if reference.contains(key) {
                    nearby.insert(key);
                }
            }
        }
        if nearby.is_empty() {
            return;
        }

        let mut sorted_nearby: Vec<&VariantKey> = nearby.into_iter().collect();
        sorted_nearby.sort_unstable();
        let ref_vars: Vec<HapVariant> = sorted_nearby
            .into_iter()
            .enumerate()
            .map(|(id, key)| allele_hv(id, key))
            .collect();

        // Haplotype check (e.g. shifted indel, MNV vs SNPs, complex indel vs SNP+indel). Same-event
        // indels within one VCF were already merged in phase 0. When other surviving variants on this
        // side lie in the match's local window, confirm the match with them applied as context on
        // both sides so repeat-breaking variants (e.g. a SNP inside a repeat, matched or unmatched)
        // are respected.
        loop {
            let u_vars = row_hvs(
                rows,
                unmatched.iter().copied().filter(|&i| !rows[i].removed),
            );
            if u_vars.is_empty() {
                break;
            }
            let mut progressed = false;
            for m in allele_matches(
                self.chrom,
                self.seq,
                &ref_vars,
                &u_vars,
                &HapContext::default(),
            ) {
                let used: Vec<HapVariant> =
                    m.a_ids.iter().map(|&id| ref_vars[id].clone()).collect();
                let cand = row_hvs(rows, m.b_ids);
                let confirmed = self.confirm_local(&used, &cand, pass_only);
                let group = used
                    .iter()
                    .map(|v| &v.key)
                    .chain(confirmed.iter().map(|&i| &rows[i].row.key));
                if !self.vafs_agree(group) {
                    continue;
                }
                for i in confirmed {
                    progressed |= self.remove(rows, i);
                }
            }
            if !progressed {
                break;
            }
        }
    }

    /// Collapse multi-variant self-duplicates among remaining unmatched rows (e.g. an unmatched MNV
    /// alongside its constituent SNPs). Same-event indels were already merged in phase 0.
    fn multi_variant_self(&mut self, rows: &mut [ContigRow], indices: &[usize]) {
        let mut active: Vec<usize> = indices
            .iter()
            .copied()
            .filter(|&i| !rows[i].removed)
            .collect();
        if active.len() < 3 {
            return;
        }
        let key_to_idx: HashMap<VariantKey, usize> = active
            .iter()
            .map(|&i| (rows[i].row.key.clone(), i))
            .collect();
        // Test longer/more composite variants first (e.g. drop MNV in favor of constituent SNPs).
        active.sort_by(|&i, &j| {
            let (ki, kj) = (&rows[i].row.key, &rows[j].row.key);
            let li = ki.ref_allele.len().max(ki.alt_allele.len());
            let lj = kj.ref_allele.len().max(kj.alt_allele.len());
            lj.cmp(&li).then_with(|| ki.cmp(kj))
        });

        for cand in active {
            if rows[cand].removed {
                continue;
            }
            let (fs, fe) = flex_span(self.seq, &rows[cand].row.key);
            let others = row_hvs(
                rows,
                self.side_idx
                    .lapper
                    .find(
                        fs.saturating_sub(HAP_WINDOW_BP),
                        fe.saturating_add(HAP_WINDOW_BP),
                    )
                    .filter_map(|iv| key_to_idx.get(&self.side_idx.records[iv.val].key).copied())
                    .filter(|&o| o != cand && !rows[o].removed),
            );
            if others.len() < 2 {
                continue;
            }
            let cand_hv = [allele_hv(cand, &rows[cand].row.key)];
            let matched = allele_matches(
                self.chrom,
                self.seq,
                &cand_hv,
                &others,
                &HapContext::default(),
            )
            .into_iter()
            .any(|m| {
                let partner = row_hvs(rows, m.b_ids);
                let group =
                    std::iter::once(&rows[cand].row.key).chain(partner.iter().map(|v| &v.key));
                self.vafs_agree(group) && !self.confirm_local(&cand_hv, &partner, true).is_empty()
            });
            if matched {
                self.remove(rows, cand);
            }
        }
    }
}

/// Post-reconciliation deduplication for one side (A or B) on a single contig.
fn dedup_side_post_reconcile(
    chrom: &str,
    seq: &[u8],
    rows: &mut [ContigRow],
    side_idx: &IntervalIndex<'_>,
    shared_pass: &HashSet<VariantKey>,
    side_a: bool,
    max_vaf_ratio: f64,
) {
    let (only_pass_cat, only_filt_cat) = if side_a {
        (Category::AOnlyPass, Category::AOnlyFilt)
    } else {
        (Category::BOnlyPass, Category::BOnlyFilt)
    };
    let collect_cat = |cat, rows: &[ContigRow]| -> Vec<usize> {
        rows.iter()
            .enumerate()
            .filter_map(|(i, cr)| (!cr.removed && cr.row.category == cat).then_some(i))
            .collect()
    };

    let mut dedup = SideDedup::new(chrom, seq, side_idx, max_vaf_ratio);
    let only_pass = collect_cat(only_pass_cat, rows);
    if !only_pass.is_empty() {
        let mut matched_pass = shared_pass.clone();
        for cr in rows.iter() {
            if !cr.removed
                && cr.row.category != only_pass_cat
                && cr.row.side(side_a).is_some_and(SideCall::is_pass)
            {
                matched_pass.insert(cr.row.key.clone());
            }
        }
        dedup.against_set(rows, &only_pass, &matched_pass, true);
        dedup.multi_variant_self(rows, &only_pass);
    }

    let only_filt = collect_cat(only_filt_cat, rows);
    if !only_filt.is_empty() {
        let mut kept = shared_pass.clone();
        for cr in rows.iter() {
            if !cr.removed && cr.row.category != only_filt_cat && cr.row.side(side_a).is_some() {
                kept.insert(cr.row.key.clone());
            }
        }
        dedup.against_set(rows, &only_filt, &kept, false);
    }
}

/// Count non-symbolic records passing `keep` whose REF disagrees with `seq` or extends past `seq`.
fn count_ref_issues(
    seq: &[u8],
    map: &VariantMap,
    keep: impl Fn(&VariantKey) -> bool,
) -> (u64, u64) {
    let seq_len = seq.len() as u64;
    let (mut mismatch, mut oob) = (0u64, 0u64);
    for key in map
        .keys()
        .filter(|k| keep(k) && !is_symbolic(&k.alt_allele))
    {
        let (s, e) = key.span();
        if e > seq_len {
            oob += 1;
        } else if &seq[s as usize..e as usize] != key.ref_allele.as_bytes() {
            mismatch += 1;
        }
    }
    (mismatch, oob)
}

/// Consolidate per-contig haplotype reconciliation diagnostics and print warnings once.
pub fn finalize_haplotype_report(result: &mut ComparisonResult) {
    let report = result
        .haplotype
        .get_or_insert_with(HaplotypeReport::default);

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
    let mm = result.ref_mismatch;
    if mm.a + mm.b > 0 {
        eprintln!(
            "Warning: {} VCF record(s) (A={}, B={}) had a REF allele that did not match the FASTA (check reference genome build)",
            mm.a + mm.b,
            mm.a,
            mm.b
        );
    }
    let oob = result.out_of_bounds;
    if oob.a + oob.b > 0 {
        eprintln!(
            "Warning: {} VCF record(s) (A={}, B={}) extended past the contig end in the FASTA",
            oob.a + oob.b,
            oob.a,
            oob.b
        );
    }
}

#[cfg(test)]
mod dedup_vaf_tests {
    use super::vafs_compatible;

    #[test]
    fn vaf_ratio_rule() {
        // CBL complex indel and its pieces: one event.
        assert!(vafs_compatible(0.1946, 0.292, 2.5));
        // KMT2C: +1 A at 0.33 vs -1 A at 0.056 are different reads.
        assert!(!vafs_compatible(0.333, 0.0564, 2.5));
        // MNV at 0.41 vs one of its SNPs at 0.03.
        assert!(!vafs_compatible(0.406, 0.0302, 2.5));
        // Low VAFs within the absolute slack always agree.
        assert!(vafs_compatible(0.02, 0.06, 2.5));
        assert!(!vafs_compatible(0.02, 0.0701, 2.5));
        // Exactly at the ratio agrees; 0 disables the check.
        assert!(vafs_compatible(0.2, 0.5, 2.5));
        assert!(vafs_compatible(0.01, 0.9, 0.0));
    }
}
