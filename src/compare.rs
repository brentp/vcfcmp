use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::Arc;

use rust_htslib::faidx;
use rust_lapper::{Interval, Lapper};

use crate::haplotype::{
    HAP_WINDOW_BP, HapVariant, HaplotypeSummary, MatchMode, canonical_edit, flex_span,
    reconcile_contig_with_reader,
};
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

/// Compare all variants from A and B on a single contig, run local haplotype reconciliation,
/// and deduplicate alternate/redundant representations of the same variant within either VCF,
/// updating `result` in place.
/// Calling this contig-by-contig lets callers drop each contig's maps before reading the next.
#[allow(clippy::too_many_arguments)]
pub fn compare_contig(
    chrom: &str,
    a_map: &HashMap<VariantKey, VariantRecord>,
    b_map: &HashMap<VariantKey, VariantRecord>,
    regions: Option<&RegionSet>,
    overlap_slop: u64,
    fa_reader: &faidx::Reader,
    fasta_contigs: &HashSet<String>,
    result: &mut ComparisonResult,
) {
    // Build overlap indices across ALL variants on the contig (including outside --region bounds)
    // so that an unshared variant inside --region still reports overlapping variants across the bound.
    let a_idx = IntervalIndex::build(a_map);
    let b_idx = IntervalIndex::build(b_map);

    let contig_start = result.discordant.len();
    let mut shared_pass: HashMap<VariantKey, GenotypeClass> = HashMap::new();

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
            shared_pass.insert(key.clone(), opt_a.expect("shared_pass has A").gt.clone());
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
        return;
    }

    let has_fasta_contig = fasta_contigs.contains(chrom);
    let seq_len = if has_fasta_contig {
        fa_reader.fetch_seq_len(chrom)
    } else {
        0
    };
    let mut removed = vec![false; result.discordant.len() - contig_start];

    // Phase 2: Before haplotype reconciliation, remove any unshared rows on A or B that are
    // alternate/duplicate representations of already exact-matched `SharedPass` variants on the
    // same contig. This ensures a variant represented twice in one VCF (or both) is not counted
    // as both a TP and an FP/FN (or double-counted as two TPs).
    if has_fasta_contig && !shared_pass.is_empty() {
        let a_only: Vec<usize> = (0..removed.len())
            .filter(|&i| {
                matches!(
                    result.discordant[contig_start + i].category,
                    Category::AOnlyPass | Category::AOnlyFilt
                )
            })
            .collect();
        result.dedup_alt_reps.a += dedup_against_matched(
            chrom,
            fa_reader,
            fasta_contigs,
            seq_len,
            &result.discordant[contig_start..],
            &mut removed,
            &a_only,
            &a_idx,
            &shared_pass,
            true,
        );

        let b_only: Vec<usize> = (0..removed.len())
            .filter(|&i| {
                matches!(
                    result.discordant[contig_start + i].category,
                    Category::BOnlyPass | Category::BOnlyFilt
                )
            })
            .collect();
        result.dedup_alt_reps.b += dedup_against_matched(
            chrom,
            fa_reader,
            fasta_contigs,
            seq_len,
            &result.discordant[contig_start..],
            &mut removed,
            &b_only,
            &b_idx,
            &shared_pass,
            false,
        );
    }

    // Phase 3: Local haplotype reconciliation across the 5 passes.
    let report = result.haplotype.get_or_insert_with(HaplotypeReport::default);
    for (pass, group) in &PASSES {
        let a_vars = candidates(
            &result.discordant[contig_start..],
            &removed,
            pass.a_cats,
            true,
            pass.mode,
        );
        let b_vars = candidates(
            &result.discordant[contig_start..],
            &removed,
            pass.b_cats,
            false,
            pass.mode,
        );
        let summary = match group {
            PassGroup::Genotype => &mut report.genotype,
            PassGroup::Allele => &mut report.allele,
            PassGroup::Filtered => &mut report.filtered,
        };
        let matches = reconcile_contig_with_reader(
            fa_reader,
            fasta_contigs,
            chrom,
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
                let in_a = a_set.contains(&rel_idx);
                let in_b = b_set.contains(&rel_idx);
                let abs_idx = contig_start + rel_idx;

                // If a two-sided row (e.g. `a_pass_b_filt`, `a_filt_b_pass`, or `gt_mismatch`)
                // matched on only one side, split off the unmatched side into its own row so it
                // is properly evaluated by later passes and duplicate resolution.
                let split_row = match (in_a, in_b) {
                    (true, false) if result.discordant[abs_idx].b_filter.is_some() => {
                        let row = &mut result.discordant[abs_idx];
                        let b_filter = row.b_filter.take().unwrap();
                        let b_gt = row.b_gt.take();
                        let b_dp = row.b_dp.take();
                        let b_gq = row.b_gq.take();
                        let b_cat = if b_filter.as_ref() == "PASS" {
                            Category::BOnlyPass
                        } else {
                            Category::BOnlyFilt
                        };
                        let (v_start, v_end) = row.key.span();
                        let ov = a_idx
                            .overlapping(v_start, v_end, overlap_slop, &row.key)
                            .into_iter()
                            .map(|r| r.format_overlap_summary())
                            .collect();
                        Some(DiscordantVariant {
                            chrom: row.chrom.clone(),
                            key: row.key.clone(),
                            category: b_cat,
                            a_filter: None,
                            b_filter: Some(b_filter),
                            a_gt: None,
                            b_gt,
                            a_dp: None,
                            a_gq: None,
                            b_dp,
                            b_gq,
                            overlapping_other: ov,
                            dist_to_region_bound: row.dist_to_region_bound,
                            dist_to_homopolymer: None,
                            vep: None,
                        })
                    }
                    (false, true) if result.discordant[abs_idx].a_filter.is_some() => {
                        let row = &mut result.discordant[abs_idx];
                        let a_filter = row.a_filter.take().unwrap();
                        let a_gt = row.a_gt.take();
                        let a_dp = row.a_dp.take();
                        let a_gq = row.a_gq.take();
                        let a_cat = if a_filter.as_ref() == "PASS" {
                            Category::AOnlyPass
                        } else {
                            Category::AOnlyFilt
                        };
                        let (v_start, v_end) = row.key.span();
                        let ov = b_idx
                            .overlapping(v_start, v_end, overlap_slop, &row.key)
                            .into_iter()
                            .map(|r| r.format_overlap_summary())
                            .collect();
                        Some(DiscordantVariant {
                            chrom: row.chrom.clone(),
                            key: row.key.clone(),
                            category: a_cat,
                            a_filter: Some(a_filter),
                            b_filter: None,
                            a_gt,
                            b_gt: None,
                            a_dp,
                            a_gq,
                            b_dp: None,
                            b_gq: None,
                            overlapping_other: ov,
                            dist_to_region_bound: row.dist_to_region_bound,
                            dist_to_homopolymer: None,
                            vep: None,
                        })
                    }
                    _ => None,
                };

                let row = &mut result.discordant[abs_idx];
                row.category = pass.target;
                if in_a {
                    for (other, label) in &b_labels {
                        if *other != rel_idx && !row.overlapping_other.contains(label) {
                            row.overlapping_other.push(label.clone());
                        }
                    }
                }
                if in_b {
                    for (other, label) in &a_labels {
                        if *other != rel_idx && !row.overlapping_other.contains(label) {
                            row.overlapping_other.push(label.clone());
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
    // Catches any remaining unshared variants that are alternate representations of:
    //  - already matched variants (`SharedPass`, `HapMatch`, `GtMismatch`, `HapGtMismatch`, etc.),
    //  - or other remaining unshared variants in the same VCF.
    if has_fasta_contig {
        result.dedup_alt_reps.a += dedup_side_post_reconcile(
            chrom,
            fa_reader,
            fasta_contigs,
            seq_len,
            &result.discordant[contig_start..],
            &mut removed,
            &a_idx,
            &shared_pass,
            true,
        );
        result.dedup_alt_reps.b += dedup_side_post_reconcile(
            chrom,
            fa_reader,
            fasta_contigs,
            seq_len,
            &result.discordant[contig_start..],
            &mut removed,
            &b_idx,
            &shared_pass,
            false,
        );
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
    mode: MatchMode,
) -> Vec<HapVariant> {
    rows.iter()
        .enumerate()
        .filter_map(|(idx, v)| {
            if removed[idx] || !cats.contains(&v.category) {
                return None;
            }
            // Prevent a haploid-vs-het `gt_mismatch` at the same site from trivially matching
            // itself in genotype mode where HaploidAlt occupies one diploid haplotype slot.
            if mode == MatchMode::Genotype
                && v.category == Category::GtMismatch
                && matches!(
                    (v.a_gt.as_ref(), v.b_gt.as_ref()),
                    (Some(GenotypeClass::HaploidAlt), Some(GenotypeClass::Het))
                        | (Some(GenotypeClass::Het), Some(GenotypeClass::HaploidAlt))
                )
            {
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

type CanonEdit = (u64, u64, Vec<u8>);

/// Remove rows in `unmatched_indices` that produce the exact same alternate allele(s) as any
/// subset of `matched_lookup` (in `MatchMode::Allele`). Returns the number of rows removed.
#[allow(clippy::too_many_arguments)]
fn dedup_against_matched(
    chrom: &str,
    reader: &faidx::Reader,
    fasta_contigs: &HashSet<String>,
    seq_len: u64,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    unmatched_indices: &[usize],
    side_idx: &IntervalIndex<'_>,
    matched_lookup: &HashMap<VariantKey, GenotypeClass>,
    side_a: bool,
) -> u64 {
    if unmatched_indices.is_empty() || matched_lookup.is_empty() {
        return 0;
    }

    // Collect only matched variants lying within `HAP_WINDOW_BP` of any unmatched candidate's
    // flexible repeat span, avoiding O(N) work over distant exact matches.
    let mut nearby_matched: HashSet<&VariantKey> = HashSet::new();
    for &rel_idx in unmatched_indices {
        if removed[rel_idx] {
            continue;
        }
        let (fs, fe) = flex_span(reader, chrom, seq_len, &rows[rel_idx].key);
        let q_start = fs.saturating_sub(HAP_WINDOW_BP);
        let q_end = fe.saturating_add(HAP_WINDOW_BP);
        for iv in side_idx.lapper.find(q_start, q_end) {
            let rec = side_idx.records[iv.val];
            if matched_lookup.contains_key(&rec.key) {
                nearby_matched.insert(&rec.key);
            }
        }
    }
    if nearby_matched.is_empty() {
        return 0;
    }

    // Deduplicate canonical edits inside `nearby_matched` so two trans-het copies of the same
    // indel on the matched side cannot combine in Allele mode into a double-length indel.
    let mut matched_canon: HashSet<CanonEdit> = HashSet::new();
    let mut matched_hap_vars: Vec<HapVariant> = Vec::new();
    let mut sorted_matched: Vec<&VariantKey> = nearby_matched.into_iter().collect();
    sorted_matched.sort_unstable();
    for (m_id, key) in sorted_matched.into_iter().enumerate() {
        let gt = matched_lookup[key].clone();
        if let Some(ce) = canonical_edit(reader, chrom, seq_len, key)
            && !matched_canon.insert(ce)
        {
            continue;
        }
        matched_hap_vars.push(HapVariant {
            id: m_id,
            shared_id: None,
            key: key.clone(),
            gt,
        });
    }

    let mut count = 0u64;
    // Fast path: single-variant canonical edit match against `matched_canon`, and group remaining
    // candidates by canonical edit so two identical unmatched indels cannot combine into a 2x indel.
    let mut by_canon: HashMap<CanonEdit, Vec<usize>> = HashMap::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &rel_idx in unmatched_indices {
        if removed[rel_idx] {
            continue;
        }
        if let Some(ce) = canonical_edit(reader, chrom, seq_len, &rows[rel_idx].key) {
            if matched_canon.contains(&ce) {
                removed[rel_idx] = true;
                count += 1;
            } else {
                by_canon.entry(ce).or_default().push(rel_idx);
            }
        } else {
            groups.push(vec![rel_idx]);
        }
    }
    for (_, g) in by_canon {
        groups.push(g);
    }
    if groups.is_empty() {
        return count;
    }
    // Deterministic order by first row index.
    groups.sort_unstable_by_key(|g| g[0]);

    // Multi-variant haplotype check (e.g. MNV vs constituent SNPs, complex indel vs SNP+indel).
    // Loop in case multiple overlapping duplicate representations exist in `groups`.
    let mut scratch = HaplotypeSummary::default();
    loop {
        let mut u_vars: Vec<HapVariant> = Vec::new();
        for (g_idx, g) in groups.iter().enumerate() {
            if g.iter().all(|&i| removed[i]) {
                continue;
            }
            let rep = g[0];
            let gt = if side_a {
                rows[rep].a_gt.clone()
            } else {
                rows[rep].b_gt.clone()
            }
            .unwrap_or(GenotypeClass::SiteOnly);
            u_vars.push(HapVariant {
                id: g_idx,
                shared_id: None,
                key: rows[rep].key.clone(),
                gt,
            });
        }
        if u_vars.is_empty() {
            break;
        }
        let matches = reconcile_contig_with_reader(
            reader,
            fasta_contigs,
            chrom,
            &matched_hap_vars,
            &u_vars,
            MatchMode::Allele,
            &mut scratch,
        );
        if matches.is_empty() {
            break;
        }
        let mut any_removed = false;
        for m in matches {
            for g_idx in m.b_ids {
                for &rel_idx in &groups[g_idx] {
                    if !removed[rel_idx] {
                        removed[rel_idx] = true;
                        count += 1;
                        any_removed = true;
                    }
                }
            }
        }
        if !any_removed {
            break;
        }
    }

    count
}

/// Deduplicate single-variant canonical edit duplicates among `indices` on one side, keeping the
/// highest-GQ record (tie-breaking by smallest `VariantKey`).
fn dedup_single_variant_unmatched(
    chrom: &str,
    reader: &faidx::Reader,
    seq_len: u64,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    indices: &[usize],
    side_a: bool,
) -> u64 {
    let mut by_canon: HashMap<CanonEdit, Vec<usize>> = HashMap::new();
    for &rel_idx in indices {
        if removed[rel_idx] {
            continue;
        }
        if let Some(ce) = canonical_edit(reader, chrom, seq_len, &rows[rel_idx].key) {
            by_canon.entry(ce).or_default().push(rel_idx);
        }
    }

    let mut count = 0u64;
    for (_, group) in by_canon {
        if group.len() < 2 {
            continue;
        }
        let best = *group
            .iter()
            .min_by(|&&i, &&j| {
                let gq_i = if side_a { rows[i].a_gq } else { rows[i].b_gq };
                let gq_j = if side_a { rows[j].a_gq } else { rows[j].b_gq };
                gq_j.cmp(&gq_i).then_with(|| rows[i].key.cmp(&rows[j].key))
            })
            .unwrap();
        for rel_idx in group {
            if rel_idx != best && !removed[rel_idx] {
                removed[rel_idx] = true;
                count += 1;
            }
        }
    }
    count
}

/// Deduplicate multi-variant self-duplicates among remaining unmatched rows on one side
/// (e.g. an unmatched MNV together with its constituent SNPs). Expects single-variant duplicates
/// to have been collapsed already.
#[allow(clippy::too_many_arguments)]
fn dedup_multi_variant_self(
    chrom: &str,
    reader: &faidx::Reader,
    fasta_contigs: &HashSet<String>,
    seq_len: u64,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    indices: &[usize],
    side_a: bool,
) -> u64 {
    let active: Vec<usize> = indices.iter().copied().filter(|&i| !removed[i]).collect();
    if active.len() < 3 {
        // Needs at least 1 composite + 2 constituent variants (1-to-1 duplicates already collapsed).
        return 0;
    }

    // Group active rows into local clusters using flexible spans + HAP_WINDOW_BP.
    let mut spanned: Vec<(u64, u64, usize)> = active
        .iter()
        .map(|&i| {
            let (s, e) = flex_span(reader, chrom, seq_len, &rows[i].key);
            (s, e, i)
        })
        .collect();
    spanned.sort_unstable_by_key(|&(s, e, _)| (s, e));

    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    let mut cur_end = 0u64;
    for (s, e, idx) in spanned {
        if cur.is_empty() {
            cur.push(idx);
            cur_end = e;
        } else if s <= cur_end.saturating_add(HAP_WINDOW_BP) {
            cur.push(idx);
            cur_end = cur_end.max(e);
        } else {
            if cur.len() >= 3 {
                clusters.push(std::mem::take(&mut cur));
            } else {
                cur.clear();
            }
            cur.push(idx);
            cur_end = e;
        }
    }
    if cur.len() >= 3 {
        clusters.push(cur);
    }

    let mut count = 0u64;
    let mut scratch = HaplotypeSummary::default();
    let make_hv = |rel_idx: usize| -> HapVariant {
        let gt = if side_a {
            rows[rel_idx].a_gt.clone()
        } else {
            rows[rel_idx].b_gt.clone()
        }
        .unwrap_or(GenotypeClass::SiteOnly);
        HapVariant {
            id: rel_idx,
            shared_id: None,
            key: rows[rel_idx].key.clone(),
            gt,
        }
    };

    for mut cluster in clusters {
        // Test longer/more composite variants first so e.g. MNVs are dropped in favor of SNPs.
        cluster.sort_by(|&i, &j| {
            let ki = &rows[i].key;
            let kj = &rows[j].key;
            let li = ki.ref_allele.len().max(ki.alt_allele.len());
            let lj = kj.ref_allele.len().max(kj.alt_allele.len());
            lj.cmp(&li).then_with(|| ki.cmp(kj))
        });

        for &cand in &cluster {
            if removed[cand] {
                continue;
            }
            let others: Vec<HapVariant> = cluster
                .iter()
                .copied()
                .filter(|&o| o != cand && !removed[o])
                .map(make_hv)
                .collect();
            if others.len() < 2 {
                continue;
            }
            let matches = reconcile_contig_with_reader(
                reader,
                fasta_contigs,
                chrom,
                &[make_hv(cand)],
                &others,
                MatchMode::Allele,
                &mut scratch,
            );
            if !matches.is_empty() {
                removed[cand] = true;
                count += 1;
            }
        }
    }

    count
}

/// Post-reconciliation deduplication for one side (A or B) on a single contig.
#[allow(clippy::too_many_arguments)]
fn dedup_side_post_reconcile(
    chrom: &str,
    reader: &faidx::Reader,
    fasta_contigs: &HashSet<String>,
    seq_len: u64,
    rows: &[DiscordantVariant],
    removed: &mut [bool],
    side_idx: &IntervalIndex<'_>,
    shared_pass: &HashMap<VariantKey, GenotypeClass>,
    side_a: bool,
) -> u64 {
    let mut count = 0u64;
    let only_pass_cat = if side_a {
        Category::AOnlyPass
    } else {
        Category::BOnlyPass
    };
    let only_filt_cat = if side_a {
        Category::AOnlyFilt
    } else {
        Category::BOnlyFilt
    };

    let only_pass: Vec<usize> = (0..rows.len())
        .filter(|&i| !removed[i] && rows[i].category == only_pass_cat)
        .collect();

    if !only_pass.is_empty() {
        // 4a. Collapse single-variant equivalent duplicates among remaining unshared PASS rows.
        count += dedup_single_variant_unmatched(
            chrom,
            reader,
            seq_len,
            rows,
            removed,
            &only_pass,
            side_a,
        );

        // 4b. Remove remaining unshared PASS rows that duplicate any matched PASS variant on this side.
        let mut matched_pass: HashMap<VariantKey, GenotypeClass> = shared_pass.clone();
        for (i, row) in rows.iter().enumerate() {
            if removed[i] {
                continue;
            }
            let is_matched_pass = if side_a {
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
            if is_matched_pass {
                let gt = if side_a {
                    row.a_gt.clone()
                } else {
                    row.b_gt.clone()
                }
                .unwrap_or(GenotypeClass::SiteOnly);
                matched_pass.insert(row.key.clone(), gt);
            }
        }
        count += dedup_against_matched(
            chrom,
            reader,
            fasta_contigs,
            seq_len,
            rows,
            removed,
            &only_pass,
            side_idx,
            &matched_pass,
            side_a,
        );

        // 4c. Collapse multi-variant self-duplicates among remaining unmatched PASS rows.
        count += dedup_multi_variant_self(
            chrom,
            reader,
            fasta_contigs,
            seq_len,
            rows,
            removed,
            &only_pass,
            side_a,
        );
    }

    // 4d. Deduplicate remaining unshared Filtered rows against each other and against all kept
    // PASS + matched Filtered variants on the same side.
    let only_filt: Vec<usize> = (0..rows.len())
        .filter(|&i| !removed[i] && rows[i].category == only_filt_cat)
        .collect();
    if !only_filt.is_empty() {
        count += dedup_single_variant_unmatched(
            chrom,
            reader,
            seq_len,
            rows,
            removed,
            &only_filt,
            side_a,
        );

        let mut kept_non_filt_only: HashMap<VariantKey, GenotypeClass> = shared_pass.clone();
        for (i, row) in rows.iter().enumerate() {
            if removed[i] || row.category == only_filt_cat {
                continue;
            }
            let present = if side_a {
                row.a_filter.is_some()
            } else {
                row.b_filter.is_some()
            };
            if present {
                let gt = if side_a {
                    row.a_gt.clone()
                } else {
                    row.b_gt.clone()
                }
                .unwrap_or(GenotypeClass::SiteOnly);
                kept_non_filt_only.insert(row.key.clone(), gt);
            }
        }
        count += dedup_against_matched(
            chrom,
            reader,
            fasta_contigs,
            seq_len,
            rows,
            removed,
            &only_filt,
            side_idx,
            &kept_non_filt_only,
            side_a,
        );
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
