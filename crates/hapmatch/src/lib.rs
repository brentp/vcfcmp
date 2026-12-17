//! Local haplotype reconciliation and whole-contig variant comparison between two call sets
//! (A = baseline/truth, B = query).
//!
//! For comparing two VCFs on a contig, start with [`Comparator`]: it pairs identical keys,
//! manages background context automatically, and runs genotype-level, allele-level, and
//! filter-tiered haplotype reconciliation passes in one call.
//!
//! For lower-level control (custom clusters, single local windows, or explicit [`Context`]),
//! use [`Matcher`] directly.
//!
//! # Example
//! ```
//! use hapmatch::{Call, Comparator, Genotype, Level, Status};
//!
//! let seq = b"ACGTACGT";
//! let a = [
//!     Call::new(1, b"C", b"T", Genotype::Het),
//!     Call::new(2, b"G", b"A", Genotype::Het),
//! ];
//! let b = [Call::new(1, b"CG", b"TA", Genotype::Het)];
//!
//! let res = Comparator::new().compare_contig(seq, &a, &b);
//! assert_eq!(res.a, vec![Status::Matched(0), Status::Matched(0)]);
//! assert_eq!(res.b, vec![Status::Matched(0)]);
//! assert_eq!(res.groups[0].level, Level::Genotype);
//! assert!(!res.groups[0].exact);
//! ```

mod comparator;
pub mod repeat;
mod search;

pub use crate::comparator::{
    Call, Comparator, Comparison, Filters, Group, Level, Levels, Metrics, Status, StepStats,
};

use crate::repeat::flex_span;
use crate::search::{ClusterParams, ContextIndex, reconcile_cluster_outcome};

/// Default maximum genomic distance (bp) between adjacent variants in a haplotype cluster.
pub const DEFAULT_WINDOW_BP: u64 = 50;

/// Default maximum number of candidate variants per side (A or B) in a single cluster.
pub const DEFAULT_MAX_SIDE_VARIANTS: usize = 2_000;

/// Default maximum number of distinct search states kept after any single step of the search.
pub const DEFAULT_MAX_STATES: usize = 50_000;

/// Default maximum reference span (bp) of a cluster after widening for overlapping context.
pub const DEFAULT_MAX_CLUSTER_SPAN: u64 = 100_000;

/// Default maximum number of alternative tied optimal solutions recorded per matched cluster.
pub const DEFAULT_MAX_ALTERNATIVES: usize = 8;

/// Normalized, phasing-agnostic genotype class for a single ALT allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Genotype {
    /// Diploid heterozygous (`0/1`, `0|1`, `1|0`).
    Het,
    /// Diploid homozygous alternate (`1/1`, `1|1`).
    HomAlt,
    /// Haploid alternate (`1`).
    Haploid,
    /// Site-only record (no sample genotype).
    SiteOnly,
    /// Half-call (`./1`), polyploid, or missing genotype: excluded in [`MatchMode::Genotype`],
    /// usable in [`MatchMode::Allele`].
    Other,
}

/// How genotypes are used when matching haplotypes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum MatchMode {
    /// Diploid/haploid genotype-aware matching: both haplotypes of A must equal both haplotypes
    /// of B (comparable to `vcfeval` default mode).
    Genotype,
    /// Genotype-agnostic matching on a single squashed haplotype: every included variant is
    /// placed on one haplotype (comparable to `vcfeval --squash-ploidy`).
    Allele,
}

/// A 0-based variant allele on one side (A or B).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Variant<'a> {
    /// 0-based reference position.
    pub pos: u64,
    pub ref_allele: &'a [u8],
    pub alt_allele: &'a [u8],
    pub gt: Genotype,
    /// Optional locus ID shared across A and B (e.g. a same-site genotype mismatch):
    /// if `Some(id)`, either both sides must include it in a match or neither may.
    pub shared_id: Option<usize>,
}

impl<'a> Variant<'a> {
    /// Create a new variant without a `shared_id`.
    pub fn new(pos: u64, ref_allele: &'a [u8], alt_allele: &'a [u8], gt: Genotype) -> Self {
        Self {
            pos,
            ref_allele,
            alt_allele,
            gt,
            shared_id: None,
        }
    }

    /// Attach a shared locus ID pairing this variant with a counterpart on the opposite side.
    pub fn with_shared_id(mut self, id: usize) -> Self {
        self.shared_id = Some(id);
        self
    }
}

/// An atomic group of variants matched by an earlier reconciliation pass: A's variants and B's
/// variants only produce equal haplotypes when pulled into a cluster together as a unit.
#[derive(Debug, Clone, Default)]
pub struct ContextGroup<'a> {
    pub a: Vec<Variant<'a>>,
    pub b: Vec<Variant<'a>>,
}

/// Background variants already present on A's and B's haplotypes that are not themselves
/// candidates for matching (e.g. exact matches paired via `shared_id`, and atomic groups matched
/// by an earlier pass).
///
/// A context variant is applied whenever its edit fits the haplotype; it is skipped only when it
/// physically overlaps an edit already applied there. Context variants never appear in a [`Match`]
/// and do not count toward the match objective.
#[derive(Debug, Clone, Default)]
pub struct Context<'a> {
    pub a: Vec<Variant<'a>>,
    pub b: Vec<Variant<'a>>,
    pub groups: Vec<ContextGroup<'a>>,
}

/// A reconciled haplotype equivalence between non-empty subsets of A and B variants.
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Match {
    /// Indices into input `a` (ascending).
    pub a: Vec<usize>,
    /// Indices into input `b` (ascending).
    pub b: Vec<usize>,
    /// Additional distinct optimal `(a, b)` index pairs with the same score, up to
    /// `max_alternatives`. Empty when the optimal match is unique (or `max_alternatives == 0`).
    pub alternatives: Vec<(Vec<usize>, Vec<usize>)>,
    /// `true` if more than one distinct variant subset achieved the optimal score.
    pub tied: bool,
}

impl Match {
    /// Returns `true` if more than one distinct variant subset achieved the optimal score.
    pub fn is_tied(&self) -> bool {
        self.tied
    }
}

/// Reason a haplotype cluster could not be evaluated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum SkipReason {
    /// Exceeded `max_side_variants`, `max_cluster_span`, or the per-step `max_states` budget.
    TooLarge,
    /// One or more candidate variants had a `ref_allele` that did not match the reference.
    RefMismatch,
    /// The cluster window extended past the end of the reference sequence.
    OutOfBounds,
}

/// Outcome of evaluating a single local haplotype cluster.
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ClusterOutcome {
    Matched(Match),
    NoMatch,
    Skipped(SkipReason),
}

/// A cluster that could not be evaluated during [`Matcher::reconcile_contig`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct SkippedCluster {
    pub reason: SkipReason,
    /// 0-based half-open reference window `[start, end)` of the cluster.
    pub span: (u64, u64),
    /// Indices into input `a` belonging to this cluster (ascending).
    pub a: Vec<usize>,
    /// Indices into input `b` belonging to this cluster (ascending).
    pub b: Vec<usize>,
}

/// Result of reconciling a full contig.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ContigResult {
    pub matches: Vec<Match>,
    pub skipped: Vec<SkippedCluster>,
    pub clusters_evaluated: usize,
}

/// Configurable local haplotype matcher.
#[derive(Debug, Clone)]
pub struct Matcher {
    mode: MatchMode,
    window_bp: u64,
    max_states: usize,
    max_side_variants: usize,
    max_cluster_span: u64,
    max_alternatives: usize,
}

impl Matcher {
    /// Create a matcher with default limits for the given [`MatchMode`].
    pub fn new(mode: MatchMode) -> Self {
        Self {
            mode,
            window_bp: DEFAULT_WINDOW_BP,
            max_states: DEFAULT_MAX_STATES,
            max_side_variants: DEFAULT_MAX_SIDE_VARIANTS,
            max_cluster_span: DEFAULT_MAX_CLUSTER_SPAN,
            max_alternatives: DEFAULT_MAX_ALTERNATIVES,
        }
    }

    /// Set the maximum genomic distance (bp) between adjacent variants in a cluster.
    pub fn window_bp(mut self, bp: u64) -> Self {
        self.window_bp = bp;
        self
    }

    /// Set the maximum number of distinct DP states retained per step.
    pub fn max_states(mut self, n: usize) -> Self {
        self.max_states = n;
        self
    }

    /// Set the maximum number of candidate variants per side (A or B) in a single cluster.
    pub fn max_side_variants(mut self, n: usize) -> Self {
        self.max_side_variants = n;
        self
    }

    /// Set the maximum reference span (bp) of a cluster after widening for overlapping context.
    pub fn max_cluster_span(mut self, bp: u64) -> Self {
        self.max_cluster_span = bp;
        self
    }

    /// Set the maximum number of tied alternative solutions recorded on each [`Match`].
    /// Set to `0` to skip storing alternatives while still computing [`Match::tied`].
    pub fn max_alternatives(mut self, n: usize) -> Self {
        self.max_alternatives = n;
        self
    }

    pub(crate) fn with_mode(&self, mode: MatchMode) -> Self {
        Self {
            mode,
            ..self.clone()
        }
    }

    fn cluster_params(&self) -> ClusterParams {
        ClusterParams {
            mode: self.mode,
            max_states: self.max_states,
            max_side_variants: self.max_side_variants,
            max_alternatives: self.max_alternatives,
        }
    }

    /// Cluster and reconcile variants across a contig given its reference sequence.
    pub fn reconcile_contig(
        &self,
        seq: &[u8],
        a: &[Variant<'_>],
        b: &[Variant<'_>],
    ) -> ContigResult {
        self.reconcile_contig_with_context(seq, a, b, &Context::default())
    }

    /// Cluster and reconcile variants across a contig while applying background [`Context`]
    /// variants to every cluster they overlap.
    pub fn reconcile_contig_with_context(
        &self,
        seq: &[u8],
        a: &[Variant<'_>],
        b: &[Variant<'_>],
        ctx: &Context<'_>,
    ) -> ContigResult {
        let mut result = ContigResult::default();
        if a.is_empty() || b.is_empty() {
            return result;
        }

        let seq_len = seq.len() as u64;
        let a_spans: Vec<(u64, u64)> = a
            .iter()
            .map(|v| flex_span(seq, v.pos, v.ref_allele, v.alt_allele))
            .collect();
        let b_spans: Vec<(u64, u64)> = b
            .iter()
            .map(|v| flex_span(seq, v.pos, v.ref_allele, v.alt_allele))
            .collect();

        let ctx_index = ContextIndex::build(ctx);
        let params = self.cluster_params();

        for (cluster_a, cluster_b, (win_start, win_end)) in
            build_clusters(a, &a_spans, b, &b_spans, self.window_bp)
        {
            result.clusters_evaluated += 1;
            let make_skipped = |reason: SkipReason, span: (u64, u64)| {
                let mut a_idx: Vec<usize> = cluster_a.iter().map(|&(i, _)| i).collect();
                let mut b_idx: Vec<usize> = cluster_b.iter().map(|&(i, _)| i).collect();
                a_idx.sort_unstable();
                b_idx.sort_unstable();
                SkippedCluster {
                    reason,
                    span,
                    a: a_idx,
                    b: b_idx,
                }
            };

            if cluster_a.len() > self.max_side_variants || cluster_b.len() > self.max_side_variants
            {
                result
                    .skipped
                    .push(make_skipped(SkipReason::TooLarge, (win_start, win_end)));
                continue;
            }
            let Some((ref_start, ref_end)) =
                ctx_index.widen(win_start, win_end, self.max_cluster_span)
            else {
                result
                    .skipped
                    .push(make_skipped(SkipReason::TooLarge, (win_start, win_end)));
                continue;
            };
            if ref_start >= ref_end || ref_end > seq_len {
                result
                    .skipped
                    .push(make_skipped(SkipReason::OutOfBounds, (ref_start, ref_end)));
                continue;
            }

            let (ctx_a, ctx_b, ctx_groups) = ctx_index.overlapping(ctx, ref_start, ref_end);
            let ref_seq = &seq[ref_start as usize..ref_end as usize];

            match reconcile_cluster_outcome(
                &cluster_a,
                &cluster_b,
                &ctx_a,
                &ctx_b,
                &ctx_groups,
                ref_start,
                ref_seq,
                &params,
            ) {
                ClusterOutcome::Matched(m) => result.matches.push(m),
                ClusterOutcome::Skipped(reason) => {
                    result
                        .skipped
                        .push(make_skipped(reason, (ref_start, ref_end)));
                }
                ClusterOutcome::NoMatch => {}
            }
        }

        result
    }

    /// Reconcile a single local window `[ref_start, ref_start + ref_seq.len())`.
    pub fn reconcile_cluster(
        &self,
        ref_start: u64,
        ref_seq: &[u8],
        a: &[Variant<'_>],
        b: &[Variant<'_>],
    ) -> ClusterOutcome {
        let a_indexed: Vec<(usize, Variant<'_>)> = a.iter().copied().enumerate().collect();
        let b_indexed: Vec<(usize, Variant<'_>)> = b.iter().copied().enumerate().collect();
        reconcile_cluster_outcome(
            &a_indexed,
            &b_indexed,
            &[],
            &[],
            &[],
            ref_start,
            ref_seq,
            &self.cluster_params(),
        )
    }
}

/// A cluster's indexed A variants, B variants, and reference window `[start, end)`.
type Cluster<'a> = (
    Vec<(usize, Variant<'a>)>,
    Vec<(usize, Variant<'a>)>,
    (u64, u64),
);

/// Group nearby variants from A and B into superlocus clusters: variants whose (flexible)
/// spans lie within `window_bp` of each other are chained together. Only clusters with
/// variants on both sides are returned.
fn build_clusters<'a>(
    a_vars: &[Variant<'a>],
    a_spans: &[(u64, u64)],
    b_vars: &[Variant<'a>],
    b_spans: &[(u64, u64)],
    window_bp: u64,
) -> Vec<Cluster<'a>> {
    #[derive(Clone, Copy)]
    enum Side {
        A,
        B,
    }
    let mut tagged: Vec<(u64, u64, Side, usize)> = Vec::with_capacity(a_vars.len() + b_vars.len());
    tagged.extend(
        a_spans
            .iter()
            .enumerate()
            .map(|(i, &(s, e))| (s, e, Side::A, i)),
    );
    tagged.extend(
        b_spans
            .iter()
            .enumerate()
            .map(|(i, &(s, e))| (s, e, Side::B, i)),
    );
    tagged.sort_unstable_by_key(|&(s, e, _, _)| (s, e));

    let mut clusters = Vec::new();
    let mut cur_a = Vec::new();
    let mut cur_b = Vec::new();
    let mut cur: Option<(u64, u64)> = None;

    for (s, e, side, idx) in tagged {
        match cur {
            Some((c_start, c_end)) if s <= c_end.saturating_add(window_bp) => {
                cur = Some((c_start, c_end.max(e)));
            }
            Some(bounds) => {
                if !cur_a.is_empty() && !cur_b.is_empty() {
                    clusters.push((
                        std::mem::take(&mut cur_a),
                        std::mem::take(&mut cur_b),
                        bounds,
                    ));
                } else {
                    cur_a.clear();
                    cur_b.clear();
                }
                cur = Some((s, e));
            }
            None => cur = Some((s, e)),
        }
        match side {
            Side::A => cur_a.push((idx, a_vars[idx])),
            Side::B => cur_b.push((idx, b_vars[idx])),
        }
    }
    if let Some(bounds) = cur
        && !cur_a.is_empty()
        && !cur_b.is_empty()
    {
        clusters.push((cur_a, cur_b, bounds));
    }
    clusters
}
