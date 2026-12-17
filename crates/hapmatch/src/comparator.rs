//! Whole-contig VCF comparison built on top of [`Matcher`].
//!
//! [`Comparator`] pairs identical keys first, feeds matched variants back as background
//! [`Context`], and runs genotype-level, allele-level, and filter-tiered haplotype reconciliation
//! passes in order.

use std::collections::HashMap;

use crate::{
    Context, ContextGroup, Genotype, MatchMode, Matcher, SkipReason, Variant,
};

/// One ALT allele of a VCF record (split multi-allelic records first).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Call<'a> {
    /// 0-based reference position.
    pub pos: u64,
    pub ref_allele: &'a [u8],
    pub alt_allele: &'a [u8],
    pub gt: Genotype,
    /// `true` when `FILTER` is neither `PASS` nor `.`.
    pub filtered: bool,
}

impl<'a> Call<'a> {
    /// Create a PASS call (`filtered = false`); chain [`.filtered(true)`](Self::filtered) for a
    /// filtered call.
    pub fn new(pos: u64, ref_allele: &'a [u8], alt_allele: &'a [u8], gt: Genotype) -> Self {
        Self {
            pos,
            ref_allele,
            alt_allele,
            gt,
            filtered: false,
        }
    }

    /// Set whether this call is filtered.
    pub fn filtered(mut self, filtered: bool) -> Self {
        self.filtered = filtered;
        self
    }

    fn to_variant(self) -> Variant<'a> {
        Variant::new(self.pos, self.ref_allele, self.alt_allele, self.gt)
    }
}

/// Which matching levels [`Comparator`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Levels {
    /// Match PASS/PASS at genotype level first, then remaining calls at allele level.
    #[default]
    GenotypeThenAllele,
    /// Only run genotype-level matching.
    Genotype,
    /// Ignore genotypes and match at allele level only.
    Allele,
}

/// How [`Comparator`] treats filtered calls (`Call::filtered == true`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Filters {
    /// Match PASS/PASS first, then PASS vs filtered, filtered vs PASS, and filtered vs filtered.
    #[default]
    Tiered,
    /// Ignore all filtered calls (they receive [`Status::Ignored`]).
    PassOnly,
    /// Treat filtered calls the same as PASS calls.
    Ignore,
}

/// Level at which a [`Group`] matched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Level {
    /// Both alleles and genotypes agree.
    Genotype,
    /// Alleles agree (genotypes differ, are unknown/`Other`, or at least one side is filtered).
    Allele,
}

/// Per-call outcome in [`Comparison`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Status {
    /// Matched as a member of `Comparison::groups[idx]`.
    Matched(usize),
    /// Evaluated (or had no nearby partner) and did not match.
    Unmatched,
    /// Unmatched, and at least one haplotype step skipped this call's cluster.
    Unevaluated(SkipReason),
    /// Excluded up front (e.g. a filtered call under [`Filters::PassOnly`]).
    Ignored,
}

/// A matched group of A and B calls (either a 1:1 exact key match or an N:M haplotype match).
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Group {
    /// Indices into input `a` (ascending).
    pub a: Vec<usize>,
    /// Indices into input `b` (ascending).
    pub b: Vec<usize>,
    /// Whether genotypes agreed or only the alleles did.
    pub level: Level,
    /// `true` for a 1:1 pair with identical `(pos, ref_allele, alt_allele)` (case-insensitive).
    pub exact: bool,
    /// `true` if more than one distinct optimal subset achieved the same score in this cluster.
    pub tied: bool,
}

/// Diagnostics for one haplotype reconciliation step executed by [`Comparator::compare_contig`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct StepStats {
    pub level: Level,
    /// Filter tier of A's candidates in this step.
    pub a_filtered: bool,
    /// Filter tier of B's candidates in this step.
    pub b_filtered: bool,
    pub candidates_a: usize,
    pub candidates_b: usize,
    pub clusters_evaluated: usize,
    pub matched_clusters: usize,
    pub matched_a: usize,
    pub matched_b: usize,
    pub skipped_too_large: usize,
    pub skipped_ref_mismatch: usize,
    pub skipped_out_of_bounds: usize,
    pub unevaluated_a: usize,
    pub unevaluated_b: usize,
}

/// Whole-contig comparison result returned by [`Comparator::compare_contig`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Comparison {
    /// Status for each call in input `a`, in input order.
    pub a: Vec<Status>,
    /// Status for each call in input `b`, in input order.
    pub b: Vec<Status>,
    /// Matched groups referenced by [`Status::Matched`].
    pub groups: Vec<Group>,
    /// One entry per haplotype reconciliation step that ran, in execution order.
    pub steps: Vec<StepStats>,
}

/// Precision, recall, and F1 summary counts over PASS calls, counting A's calls for Recall
/// (baseline/truth) and B's calls for Precision (query/call) so N:M haplotype matches are
/// accounted for accurately (matching RTG `vcfeval`).
///
/// Implements [`std::ops::AddAssign`] and [`std::ops::Add`] so per-contig metrics can be summed
/// across a genome.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Metrics {
    /// Genotype-level true positives counted in A (truth/baseline).
    pub tp_a: u64,
    /// Genotype-level true positives counted in B (query/call).
    pub tp_b: u64,
    /// Allele-level true positives counted in A (includes genotype-level TPs).
    pub allele_tp_a: u64,
    /// Allele-level true positives counted in B (includes genotype-level TPs).
    pub allele_tp_b: u64,
    /// Total evaluated PASS calls in A (`tp_a + fn_count`).
    pub a_total: u64,
    /// Total evaluated PASS calls in B (`tp_b + fp_count`).
    pub b_total: u64,
    /// Unevaluated PASS calls in A (a subset of `fn_count`).
    pub unevaluated_a: u64,
    /// Unevaluated PASS calls in B (a subset of `fp_count`).
    pub unevaluated_b: u64,
}

fn ratio(num: u64, denom: u64) -> Option<f64> {
    (denom > 0).then(|| num as f64 / denom as f64)
}

fn f1_score(recall: Option<f64>, precision: Option<f64>) -> Option<f64> {
    let (r, p) = (recall?, precision?);
    if r + p == 0.0 {
        Some(0.0)
    } else {
        Some(2.0 * p * r / (p + r))
    }
}

impl Metrics {
    /// Genotype-level false negatives (`a_total - tp_a`).
    pub fn fn_count(&self) -> u64 {
        self.a_total - self.tp_a
    }

    /// Genotype-level false positives (`b_total - tp_b`).
    pub fn fp_count(&self) -> u64 {
        self.b_total - self.tp_b
    }

    /// Genotype-level recall (`tp_a / a_total`).
    pub fn recall(&self) -> Option<f64> {
        ratio(self.tp_a, self.a_total)
    }

    /// Genotype-level precision (`tp_b / b_total`).
    pub fn precision(&self) -> Option<f64> {
        ratio(self.tp_b, self.b_total)
    }

    /// Genotype-level F1 score.
    pub fn f1(&self) -> Option<f64> {
        f1_score(self.recall(), self.precision())
    }

    /// Allele-level false negatives (`a_total - allele_tp_a`).
    pub fn allele_fn_count(&self) -> u64 {
        self.a_total - self.allele_tp_a
    }

    /// Allele-level false positives (`b_total - allele_tp_b`).
    pub fn allele_fp_count(&self) -> u64 {
        self.b_total - self.allele_tp_b
    }

    /// Allele-level recall (`allele_tp_a / a_total`).
    pub fn allele_recall(&self) -> Option<f64> {
        ratio(self.allele_tp_a, self.a_total)
    }

    /// Allele-level precision (`allele_tp_b / b_total`).
    pub fn allele_precision(&self) -> Option<f64> {
        ratio(self.allele_tp_b, self.b_total)
    }

    /// Allele-level F1 score.
    pub fn allele_f1(&self) -> Option<f64> {
        f1_score(self.allele_recall(), self.allele_precision())
    }
}

impl std::ops::AddAssign for Metrics {
    fn add_assign(&mut self, rhs: Self) {
        self.tp_a += rhs.tp_a;
        self.tp_b += rhs.tp_b;
        self.allele_tp_a += rhs.allele_tp_a;
        self.allele_tp_b += rhs.allele_tp_b;
        self.a_total += rhs.a_total;
        self.b_total += rhs.b_total;
        self.unevaluated_a += rhs.unevaluated_a;
        self.unevaluated_b += rhs.unevaluated_b;
    }
}

impl std::ops::Add for Metrics {
    type Output = Self;

    fn add(mut self, rhs: Self) -> Self {
        self += rhs;
        self
    }
}

impl Comparison {
    /// Compute precision/recall/F1 counts over PASS calls (`!call.filtered`, excluding
    /// [`Status::Ignored`]).
    ///
    /// A PASS call counts as a TP only when every partner on the opposite side of its matched
    /// [`Group`] is also PASS (so PASS-vs-filtered matches count as FN/FP, matching `vcfeval`).
    ///
    /// # Panics
    /// Panics if `a.len() != self.a.len()` or `b.len() != self.b.len()`.
    pub fn metrics(&self, a: &[Call<'_>], b: &[Call<'_>]) -> Metrics {
        assert_eq!(a.len(), self.a.len(), "a slice length must match Comparison::a");
        assert_eq!(b.len(), self.b.len(), "b slice length must match Comparison::b");

        let mut m = Metrics::default();
        for (&st, call) in self.a.iter().zip(a) {
            if call.filtered || st == Status::Ignored {
                continue;
            }
            m.a_total += 1;
            match st {
                Status::Matched(gid) => {
                    let g = &self.groups[gid];
                    if g.b.iter().all(|&j| !b[j].filtered) {
                        m.allele_tp_a += 1;
                        if g.level == Level::Genotype {
                            m.tp_a += 1;
                        }
                    }
                }
                Status::Unevaluated(_) => m.unevaluated_a += 1,
                Status::Unmatched | Status::Ignored => {}
            }
        }
        for (&st, call) in self.b.iter().zip(b) {
            if call.filtered || st == Status::Ignored {
                continue;
            }
            m.b_total += 1;
            match st {
                Status::Matched(gid) => {
                    let g = &self.groups[gid];
                    if g.a.iter().all(|&i| !a[i].filtered) {
                        m.allele_tp_b += 1;
                        if g.level == Level::Genotype {
                            m.tp_b += 1;
                        }
                    }
                }
                Status::Unevaluated(_) => m.unevaluated_b += 1,
                Status::Unmatched | Status::Ignored => {}
            }
        }
        m
    }
}

/// Whole-contig variant comparator that pairs exact keys, manages background context, and runs
/// tiered genotype/allele/filter haplotype reconciliation passes.
#[derive(Debug, Clone)]
pub struct Comparator {
    matcher: Matcher,
    levels: Levels,
    filters: Filters,
}

impl Default for Comparator {
    fn default() -> Self {
        Self::new()
    }
}

impl Comparator {
    /// Create a comparator with default settings ([`Levels::GenotypeThenAllele`],
    /// [`Filters::Tiered`], and default [`Matcher`] limits).
    pub fn new() -> Self {
        Self {
            matcher: Matcher::new(MatchMode::Genotype).max_alternatives(0),
            levels: Levels::GenotypeThenAllele,
            filters: Filters::Tiered,
        }
    }

    /// Configure which matching levels to run.
    pub fn levels(mut self, levels: Levels) -> Self {
        self.levels = levels;
        self
    }

    /// Configure how filtered calls are handled.
    pub fn filters(mut self, filters: Filters) -> Self {
        self.filters = filters;
        self
    }

    /// Supply a configured [`Matcher`] to customize window, state, and span limits.
    /// The matcher's `MatchMode` is overridden per step according to [`Levels`].
    pub fn matcher(mut self, matcher: Matcher) -> Self {
        self.matcher = matcher;
        self
    }

    /// Compare all calls from A and B on a single contig against reference sequence `seq`.
    pub fn compare_contig(&self, seq: &[u8], a: &[Call<'_>], b: &[Call<'_>]) -> Comparison {
        let eff_filt = |c: &Call<'_>| match self.filters {
            Filters::Ignore => false,
            Filters::Tiered | Filters::PassOnly => c.filtered,
        };

        let mut a_status = vec![Status::Unmatched; a.len()];
        let mut b_status = vec![Status::Unmatched; b.len()];
        let mut a_done = vec![false; a.len()];
        let mut b_done = vec![false; b.len()];
        let mut a_skip: Vec<Option<SkipReason>> = vec![None; a.len()];
        let mut b_skip: Vec<Option<SkipReason>> = vec![None; b.len()];

        if self.filters == Filters::PassOnly {
            for (i, c) in a.iter().enumerate() {
                if c.filtered {
                    a_status[i] = Status::Ignored;
                    a_done[i] = true;
                }
            }
            for (j, c) in b.iter().enumerate() {
                if c.filtered {
                    b_status[j] = Status::Ignored;
                    b_done[j] = true;
                }
            }
        }

        let mut groups: Vec<Group> = Vec::new();
        let mut final_exact: Vec<(usize, usize)> = Vec::new();
        let mut open_pairs: Vec<OpenPair> = Vec::new();
        let mut a_open: Vec<Option<usize>> = vec![None; a.len()];
        let mut b_open: Vec<Option<usize>> = vec![None; b.len()];

        // Step 1: Pair identical (pos, ref, alt) keys greedily (case-insensitive).
        type ExactKey = (u64, Vec<u8>, Vec<u8>);
        let mut by_key: HashMap<ExactKey, (Vec<usize>, Vec<usize>)> = HashMap::new();
        for (i, c) in a.iter().enumerate() {
            if !a_done[i] {
                let key = (
                    c.pos,
                    c.ref_allele.to_ascii_uppercase(),
                    c.alt_allele.to_ascii_uppercase(),
                );
                by_key.entry(key).or_default().0.push(i);
            }
        }
        for (j, c) in b.iter().enumerate() {
            if !b_done[j] {
                let key = (
                    c.pos,
                    c.ref_allele.to_ascii_uppercase(),
                    c.alt_allele.to_ascii_uppercase(),
                );
                if let Some(entry) = by_key.get_mut(&key) {
                    entry.1.push(j);
                }
            }
        }

        let mut shared_keys: Vec<(ExactKey, Vec<usize>, Vec<usize>)> = by_key
            .into_iter()
            .filter_map(|(k, (ai, bj))| (!ai.is_empty() && !bj.is_empty()).then_some((k, ai, bj)))
            .collect();
        shared_keys.sort_unstable_by(|x, y| x.0.cmp(&y.0));

        let final_exact_level = match self.levels {
            Levels::Allele => Level::Allele,
            Levels::GenotypeThenAllele | Levels::Genotype => Level::Genotype,
        };
        let gt_agrees = |ga: Genotype, gb: Genotype| match self.levels {
            Levels::Allele => true,
            Levels::GenotypeThenAllele | Levels::Genotype => ga == gb && ga != Genotype::Other,
        };

        for (_, a_list, b_list) in shared_keys {
            let mut a_used = vec![false; a_list.len()];
            let mut b_used = vec![false; b_list.len()];

            // Bucket 1: PASS/PASS with agreeing genotype -> final exact group.
            for (ia, &ai) in a_list.iter().enumerate() {
                if a_used[ia] || eff_filt(&a[ai]) {
                    continue;
                }
                if let Some((ib, &bi)) = b_list.iter().enumerate().find(|&(ib, &bi)| {
                    !b_used[ib] && !eff_filt(&b[bi]) && gt_agrees(a[ai].gt, b[bi].gt)
                }) {
                    a_used[ia] = true;
                    b_used[ib] = true;
                    let gid = groups.len();
                    groups.push(Group {
                        a: vec![ai],
                        b: vec![bi],
                        level: final_exact_level,
                        exact: true,
                        tied: false,
                    });
                    a_status[ai] = Status::Matched(gid);
                    b_status[bi] = Status::Matched(gid);
                    a_done[ai] = true;
                    b_done[bi] = true;
                    final_exact.push((ai, bi));
                }
            }

            // Buckets 2-4: open exact pairs (PASS/PASS diff GT, PASS/filt, filt/filt).
            let open_buckets: [(OpenKind, fn(bool, bool) -> bool); 3] = [
                (OpenKind::PassPass, |fa, fb| !fa && !fb),
                (OpenKind::OneFilt, |fa, fb| fa != fb),
                (OpenKind::FiltFilt, |fa, fb| fa && fb),
            ];
            for (kind, pred) in open_buckets {
                for (ia, &ai) in a_list.iter().enumerate() {
                    if a_used[ia] {
                        continue;
                    }
                    let fa = eff_filt(&a[ai]);
                    if let Some((ib, &bi)) = b_list
                        .iter()
                        .enumerate()
                        .find(|&(ib, &bi)| !b_used[ib] && pred(fa, eff_filt(&b[bi])))
                    {
                        a_used[ia] = true;
                        b_used[ib] = true;
                        let op_idx = open_pairs.len();
                        open_pairs.push(OpenPair {
                            a: ai,
                            b: bi,
                            kind,
                            alive: true,
                        });
                        a_open[ai] = Some(op_idx);
                        b_open[bi] = Some(op_idx);
                    }
                }
            }
        }

        // Build haplotype step schedule.
        let mut schedule: Vec<StepDef> = Vec::with_capacity(5);
        if matches!(self.levels, Levels::GenotypeThenAllele | Levels::Genotype) {
            schedule.push(StepDef {
                level: Level::Genotype,
                a_filtered: false,
                b_filtered: false,
                include_open_pass_pass: true,
                include_open_one_filt_pass_side: true,
                ctx_open_pass_pass: false,
                ctx_open_all: false,
            });
        }
        if matches!(self.levels, Levels::GenotypeThenAllele | Levels::Allele) {
            schedule.push(StepDef {
                level: Level::Allele,
                a_filtered: false,
                b_filtered: false,
                include_open_pass_pass: false,
                include_open_one_filt_pass_side: true,
                ctx_open_pass_pass: true,
                ctx_open_all: false,
            });
            if self.filters == Filters::Tiered {
                for (a_f, b_f) in [(false, true), (true, false), (true, true)] {
                    schedule.push(StepDef {
                        level: Level::Allele,
                        a_filtered: a_f,
                        b_filtered: b_f,
                        include_open_pass_pass: false,
                        include_open_one_filt_pass_side: false,
                        ctx_open_pass_pass: false,
                        ctx_open_all: true,
                    });
                }
            }
        }

        let mut hap_group_ids: Vec<usize> = Vec::new();
        let mut steps: Vec<StepStats> = Vec::with_capacity(schedule.len());

        // Steps 2-4: Run scheduled haplotype reconciliation passes.
        for step in schedule {
            let cand_a: Vec<usize> = (0..a.len())
                .filter(|&i| {
                    if a_done[i] || eff_filt(&a[i]) != step.a_filtered {
                        return false;
                    }
                    match a_open[i].filter(|&op| open_pairs[op].alive) {
                        None => true,
                        Some(op) => match open_pairs[op].kind {
                            OpenKind::PassPass => step.include_open_pass_pass,
                            OpenKind::OneFilt => {
                                !eff_filt(&a[i]) && step.include_open_one_filt_pass_side
                            }
                            OpenKind::FiltFilt => false,
                        },
                    }
                })
                .collect();
            let cand_b: Vec<usize> = (0..b.len())
                .filter(|&j| {
                    if b_done[j] || eff_filt(&b[j]) != step.b_filtered {
                        return false;
                    }
                    match b_open[j].filter(|&op| open_pairs[op].alive) {
                        None => true,
                        Some(op) => match open_pairs[op].kind {
                            OpenKind::PassPass => step.include_open_pass_pass,
                            OpenKind::OneFilt => {
                                !eff_filt(&b[j]) && step.include_open_one_filt_pass_side
                            }
                            OpenKind::FiltFilt => false,
                        },
                    }
                })
                .collect();

            let mut stats = StepStats {
                level: step.level,
                a_filtered: step.a_filtered,
                b_filtered: step.b_filtered,
                candidates_a: cand_a.len(),
                candidates_b: cand_b.len(),
                clusters_evaluated: 0,
                matched_clusters: 0,
                matched_a: 0,
                matched_b: 0,
                skipped_too_large: 0,
                skipped_ref_mismatch: 0,
                skipped_out_of_bounds: 0,
                unevaluated_a: 0,
                unevaluated_b: 0,
            };

            if cand_a.is_empty() || cand_b.is_empty() {
                steps.push(stats);
                continue;
            }

            let a_vars: Vec<Variant<'_>> = cand_a.iter().map(|&i| a[i].to_variant()).collect();
            let b_vars: Vec<Variant<'_>> = cand_b.iter().map(|&j| b[j].to_variant()).collect();

            let mut ctx = Context::default();
            let mut push_pair = |ai: usize, bi: usize| {
                let sid = ctx.a.len();
                ctx.a.push(a[ai].to_variant().with_shared_id(sid));
                ctx.b.push(b[bi].to_variant().with_shared_id(sid));
            };
            for &(ai, bi) in &final_exact {
                push_pair(ai, bi);
            }
            for op in &open_pairs {
                if !op.alive {
                    continue;
                }
                if step.ctx_open_all || (step.ctx_open_pass_pass && op.kind == OpenKind::PassPass) {
                    push_pair(op.a, op.b);
                }
            }
            for &gid in &hap_group_ids {
                let g = &groups[gid];
                ctx.groups.push(ContextGroup {
                    a: g.a.iter().map(|&i| a[i].to_variant()).collect(),
                    b: g.b.iter().map(|&j| b[j].to_variant()).collect(),
                });
            }

            let mode = match step.level {
                Level::Genotype => MatchMode::Genotype,
                Level::Allele => MatchMode::Allele,
            };
            let res = self
                .matcher
                .with_mode(mode)
                .reconcile_contig_with_context(seq, &a_vars, &b_vars, &ctx);

            stats.clusters_evaluated = res.clusters_evaluated;
            for s in res.skipped {
                stats.unevaluated_a += s.a.len();
                stats.unevaluated_b += s.b.len();
                match s.reason {
                    SkipReason::TooLarge => stats.skipped_too_large += 1,
                    SkipReason::RefMismatch => stats.skipped_ref_mismatch += 1,
                    SkipReason::OutOfBounds => stats.skipped_out_of_bounds += 1,
                }
                for &ci in &s.a {
                    a_skip[cand_a[ci]].get_or_insert(s.reason);
                }
                for &cj in &s.b {
                    b_skip[cand_b[cj]].get_or_insert(s.reason);
                }
            }

            for m in res.matches {
                let mut a_orig: Vec<usize> = m.a.into_iter().map(|ci| cand_a[ci]).collect();
                let mut b_orig: Vec<usize> = m.b.into_iter().map(|cj| cand_b[cj]).collect();
                a_orig.sort_unstable();
                b_orig.sort_unstable();

                // A 1:1 match of an already-paired exact open pair stays an exact pair for Step 5.
                if a_orig.len() == 1
                    && b_orig.len() == 1
                    && a_open[a_orig[0]].is_some_and(|op| {
                        open_pairs[op].alive && open_pairs[op].b == b_orig[0]
                    })
                {
                    continue;
                }

                stats.matched_clusters += 1;
                stats.matched_a += a_orig.len();
                stats.matched_b += b_orig.len();

                let gid = groups.len();
                for &ai in &a_orig {
                    a_done[ai] = true;
                    a_status[ai] = Status::Matched(gid);
                    if let Some(op) = a_open[ai] {
                        open_pairs[op].alive = false;
                    }
                }
                for &bi in &b_orig {
                    b_done[bi] = true;
                    b_status[bi] = Status::Matched(gid);
                    if let Some(op) = b_open[bi] {
                        open_pairs[op].alive = false;
                    }
                }
                groups.push(Group {
                    a: a_orig,
                    b: b_orig,
                    level: step.level,
                    exact: false,
                    tied: m.tied,
                });
                hap_group_ids.push(gid);
            }

            steps.push(stats);
        }

        // Step 5: Remaining alive open pairs become exact Allele-level groups.
        for op in &open_pairs {
            if !op.alive {
                continue;
            }
            let gid = groups.len();
            groups.push(Group {
                a: vec![op.a],
                b: vec![op.b],
                level: Level::Allele,
                exact: true,
                tied: false,
            });
            a_status[op.a] = Status::Matched(gid);
            b_status[op.b] = Status::Matched(gid);
        }

        // Apply Unevaluated precedence: Matched always wins; Unmatched calls whose cluster was
        // skipped in at least one step become Unevaluated(first_reason).
        for (st, skip) in a_status.iter_mut().zip(a_skip) {
            if *st == Status::Unmatched
                && let Some(reason) = skip
            {
                *st = Status::Unevaluated(reason);
            }
        }
        for (st, skip) in b_status.iter_mut().zip(b_skip) {
            if *st == Status::Unmatched
                && let Some(reason) = skip
            {
                *st = Status::Unevaluated(reason);
            }
        }

        Comparison {
            a: a_status,
            b: b_status,
            groups,
            steps,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OpenKind {
    PassPass,
    OneFilt,
    FiltFilt,
}

#[derive(Debug, Clone, Copy)]
struct OpenPair {
    a: usize,
    b: usize,
    kind: OpenKind,
    alive: bool,
}

struct StepDef {
    level: Level,
    a_filtered: bool,
    b_filtered: bool,
    include_open_pass_pass: bool,
    include_open_one_filt_pass_side: bool,
    ctx_open_pass_pass: bool,
    ctx_open_all: bool,
}
