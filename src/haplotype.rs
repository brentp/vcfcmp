//! Local haplotype reconciliation between two call sets (A = baseline/truth, B = query).
//!
//! Nearby discordant variants from A and B are grouped into clusters. Within each cluster a joint
//! left-to-right search (in the spirit of RTG `vcfeval`) finds the largest subsets of A and B
//! variants whose applied haplotypes are identical. Partial paths whose emitted haplotype
//! sequences already disagree are pruned, and paths that reach an equivalent state (same
//! reference cursors and same pending unmatched sequence on every haplotype pairing) are merged,
//! keeping the one with the most matched variants. This keeps the search roughly linear in
//! cluster size outside of genuinely ambiguous repeat regions.

use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use rust_lapper::{Interval, Lapper};

use crate::variant::{GenotypeClass, VariantKey, is_symbolic};

/// Maximum genomic distance (bp) between adjacent discordant variants in a haplotype cluster.
pub(crate) const HAP_WINDOW_BP: u64 = 50;

/// Maximum number of candidate variants per side (A or B) in a single cluster. The joint search
/// is bounded by `MAX_STATES_PER_STEP`; this only guards against pathological inputs.
const MAX_SIDE_VARIANTS: usize = 2_000;

/// Maximum number of distinct search states kept after any single step of the joint search.
pub const MAX_STATES_PER_STEP: usize = 50_000;

/// Maximum reference span (bp) of a cluster after widening for overlapping context variants/groups.
/// Guards against pathological chains of overlapping large deletions or groups; safely above
/// `2 * MAX_SLIDE_BP` so long-STR indels are unaffected.
const MAX_CLUSTER_WINDOW_BP: u64 = 100_000;

/// How genotypes are used when matching haplotypes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchMode {
    /// Diploid, genotype-aware matching: both haplotypes of A must equal both haplotypes of B
    /// (comparable to `vcfeval` default mode).
    Genotype,
    /// Genotype-agnostic matching on a single squashed haplotype: every included variant is
    /// placed on one haplotype (comparable to `vcfeval --squash-ploidy`).
    Allele,
}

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

/// Minimal edit representation after stripping matching anchor prefix/suffix bases.
///
/// `pos` is the variant's (normalized) VCF position. Two indels at the same position are
/// alternative alleles (e.g. a split multi-allelic site, or calls of different lengths in one
/// homopolymer such as `100:G>GAA` and `100:GA>G`), so at most one of them is placed on any one
/// haplotype; each may still be used on its own, and a het pair may sit on the two haplotypes.
/// A SNP/MNV and an indel at the same anchor may still compose, as a complex event split into
/// records does: `100:A>G` (`[100,101)->G`) + `100:A>AT` (`[101,101)->T`) = `100:A>GT`.
#[derive(Debug, Clone)]
struct Edit {
    pos: u64,
    start: u64,
    end: u64,
    repl: Vec<u8>,
}

impl Edit {
    fn is_indel(&self) -> bool {
        self.repl.len() as u64 != self.end - self.start
    }
}

#[derive(Debug, Clone)]
struct PreparedVar {
    var: HapVariant,
    edit: Edit,
    /// `false` for variants that may never be part of a match (symbolic alleles; half-calls and
    /// polyploid genotypes in genotype mode). They are simply treated as excluded.
    includable: bool,
    /// A [`HapContext`] variant: applied whenever it fits, never reported or counted.
    context: bool,
}

/// A reconciled haplotype equivalence between a non-empty subset of A variants and B variants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HaplotypeMatch {
    /// Caller `id`s of matched variants on side A (ascending).
    pub a_ids: Vec<usize>,
    /// Caller `id`s of matched variants on side B (ascending).
    pub b_ids: Vec<usize>,
}

/// Explicit outcome of evaluating a single haplotype cluster.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ClusterOutcome {
    Matched(HaplotypeMatch),
    NoMatch,
    /// Exceeded `MAX_SIDE_VARIANTS` or the per-step state budget.
    TooLarge,
    /// One or more variants had a `REF` allele that did not match the FASTA sequence.
    RefMismatch,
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

/// An atomic group of variants matched by an earlier reconciliation pass: A's variants and B's
/// variants only produce equal haplotypes when pulled into a cluster together as a unit.
#[derive(Debug, Clone, Default)]
pub struct HapContextGroup {
    pub a: Vec<HapVariant>,
    pub b: Vec<HapVariant>,
}

/// Variants already on A's and B's haplotypes that are not themselves candidates for matching:
/// exact matches (`a`/`b`, paired via `shared_id`), and atomic groups matched by an earlier pass
/// (`groups`). Without them a cluster would be evaluated as if those positions were reference,
/// which can both invent matches (an indel placed on either side of a shared SNP in a repeat) and
/// miss them (indels equivalent only once a shared SNP extends the repeat).
///
/// A context variant is applied whenever its edit fits the haplotype; it is skipped only when it
/// physically overlaps an edit already applied there. An `a` and a `b` entry with the same
/// `shared_id` are one locus present in both VCFs, applied to both sides or to neither. Each
/// [`HapContextGroup`] is pulled into a cluster's window as a unit and included only if its sides
/// agree under the cluster's ploidy and paired context; within the search its members are applied
/// individually like other unpaired context. Context variants never appear in a [`HaplotypeMatch`]
/// and do not count toward the match objective.
#[derive(Debug, Clone, Default)]
pub struct HapContext {
    pub a: Vec<HapVariant>,
    pub b: Vec<HapVariant>,
    pub groups: Vec<HapContextGroup>,
}

/// Reconcile discordant variants on a single contig given its full uppercased reference
/// sequence (`None` if the contig is absent from the FASTA). `context` variants are applied to
/// the haplotypes of every cluster they overlap (see [`HapContext`]).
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

    let seq_len = seq.len() as u64;
    let flex = |vars: &[HapVariant]| -> Vec<(u64, u64)> {
        vars.iter().map(|v| flex_span(seq, &v.key)).collect()
    };
    let (a_spans, b_spans) = (flex(a_vars), flex(b_vars));
    let ctx_index = ContextIndex::build(context);
    let mut matches = Vec::new();
    for (cluster_a, cluster_b, (win_start, win_end)) in
        build_clusters(a_vars, &a_spans, b_vars, &b_spans)
    {
        summary.clusters_evaluated += 1;
        let skip = |summary: &mut HaplotypeSummary| {
            summary.unevaluated_a_variants += cluster_a.len();
            summary.unevaluated_b_variants += cluster_b.len();
        };
        if cluster_a.len() > MAX_SIDE_VARIANTS || cluster_b.len() > MAX_SIDE_VARIANTS {
            summary.clusters_skipped_too_large += 1;
            skip(summary);
            continue;
        }
        let Some((ref_start, ref_end)) = ctx_index.widen(win_start, win_end, MAX_CLUSTER_WINDOW_BP)
        else {
            summary.clusters_skipped_too_large += 1;
            skip(summary);
            continue;
        };

        if ref_start >= ref_end || ref_end > seq_len {
            summary.clusters_skipped_out_of_bounds += 1;
            skip(summary);
            continue;
        }
        let (ctx_a, ctx_b, ctx_groups) = ctx_index.overlapping(context, ref_start, ref_end);
        let ref_seq = &seq[ref_start as usize..ref_end as usize];

        match reconcile_cluster_outcome(
            &cluster_a,
            &cluster_b,
            &ctx_a,
            &ctx_b,
            &ctx_groups,
            ref_start,
            ref_seq,
            mode,
            MAX_STATES_PER_STEP,
        ) {
            ClusterOutcome::Matched(m) => {
                summary.matched_clusters += 1;
                summary.matched_a_variants += m.a_ids.len();
                summary.matched_b_variants += m.b_ids.len();
                matches.push(m);
            }
            ClusterOutcome::TooLarge => {
                summary.clusters_skipped_too_large += 1;
                skip(summary);
            }
            ClusterOutcome::RefMismatch => {
                summary.clusters_skipped_ref_mismatch += 1;
                skip(summary);
            }
            ClusterOutcome::NoMatch => {}
        }
    }

    matches
}

/// Cluster matching with per-side context variants (see [`HapContext`]); every context variant
/// must lie within `[ref_start, ref_start + ref_seq.len())`.
#[allow(clippy::too_many_arguments)]
fn reconcile_cluster_outcome(
    a_vars: &[HapVariant],
    b_vars: &[HapVariant],
    ctx_a: &[HapVariant],
    ctx_b: &[HapVariant],
    ctx_groups: &[HapContextGroup],
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
    max_states_per_step: usize,
) -> ClusterOutcome {
    if a_vars.is_empty() || b_vars.is_empty() {
        return ClusterOutcome::NoMatch;
    }
    if a_vars.len() > MAX_SIDE_VARIANTS || b_vars.len() > MAX_SIDE_VARIANTS {
        return ClusterOutcome::TooLarge;
    }

    let Some(mut prep_a) = prepare_side(a_vars, ref_start, ref_seq, mode) else {
        return ClusterOutcome::RefMismatch;
    };
    let Some(mut prep_b) = prepare_side(b_vars, ref_start, ref_seq, mode) else {
        return ClusterOutcome::RefMismatch;
    };
    if !prep_a.iter().any(|p| p.includable) || !prep_b.iter().any(|p| p.includable) {
        return ClusterOutcome::NoMatch;
    }

    // Ploidy follows the candidates, as without context (a context variant the cluster's ploidy
    // cannot place is simply not applied).
    let ploidy = match mode {
        MatchMode::Allele => 1,
        MatchMode::Genotype => {
            let diploid = prep_a.iter().chain(prep_b.iter()).any(|pv| {
                pv.includable && matches!(pv.var.gt, GenotypeClass::Het | GenotypeClass::HomAlt)
            });
            if diploid { 2 } else { 1 }
        }
    };
    let mut ctx_prep_a = prepare_context(ctx_a, ref_start, ref_seq, mode);
    let mut ctx_prep_b = prepare_context(ctx_b, ref_start, ref_seq, mode);
    // Only include a prior-pass group when its A and B sides agree under this cluster's ploidy
    // and paired context (e.g. a diploid-only trans match from Pass 1 cannot be squashed onto
    // ploidy 1 without diverging and killing every candidate path in Passes 2-5).
    for g in ctx_groups {
        let (na, nb) = (ctx_prep_a.len(), ctx_prep_b.len());
        ctx_prep_a.extend(prepare_context(&g.a, ref_start, ref_seq, mode));
        ctx_prep_b.extend(prepare_context(&g.b, ref_start, ref_seq, mode));
        let check = JointSearch {
            prep_a: &ctx_prep_a,
            prep_b: &ctx_prep_b,
            ploidy,
            ref_start,
            ref_seq,
        };
        if !check.has_synced_path(&build_items(&ctx_prep_a, &ctx_prep_b), max_states_per_step) {
            ctx_prep_a.truncate(na);
            ctx_prep_b.truncate(nb);
        }
    }
    prep_a.extend(ctx_prep_a);
    prep_b.extend(ctx_prep_b);

    let items = build_items(&prep_a, &prep_b);
    let search = JointSearch {
        prep_a: &prep_a,
        prep_b: &prep_b,
        ploidy,
        ref_start,
        ref_seq,
    };
    match search.run(&items, max_states_per_step) {
        Err(TooManyStates) => ClusterOutcome::TooLarge,
        Ok(None) => ClusterOutcome::NoMatch,
        Ok(Some((a_ids, b_ids))) => ClusterOutcome::Matched(HaplotypeMatch { a_ids, b_ids }),
    }
}

/// Returns `None` if any variant's REF does not match the FASTA sequence.
fn prepare_side(
    vars: &[HapVariant],
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
) -> Option<Vec<PreparedVar>> {
    vars.iter()
        .map(|v| prepare_one(v, ref_start, ref_seq, mode, false))
        .collect()
}

/// Prepare context variants; one whose REF does not match the FASTA is kept but never applied
/// (it must not make the whole cluster unevaluable).
fn prepare_context(
    vars: &[HapVariant],
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
) -> Vec<PreparedVar> {
    vars.iter()
        .map(|v| {
            prepare_one(v, ref_start, ref_seq, mode, true).unwrap_or_else(|| {
                let (start, end, repl) = v.key.minimal_edit();
                PreparedVar {
                    var: v.clone(),
                    edit: Edit {
                        pos: v.key.pos,
                        start,
                        end,
                        repl: repl.to_vec(),
                    },
                    includable: false,
                    context: true,
                }
            })
        })
        .collect()
}

/// `None` if `v`'s REF does not match the FASTA sequence (or lies outside the window).
fn prepare_one(
    v: &HapVariant,
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
    context: bool,
) -> Option<PreparedVar> {
    let ref_end = ref_start + ref_seq.len() as u64;
    let symbolic = is_symbolic(&v.key.alt_allele);
    let gt_ok = match mode {
        MatchMode::Allele => true,
        MatchMode::Genotype => !matches!(
            v.gt,
            GenotypeClass::HalfCall | GenotypeClass::Polyploid { .. }
        ),
    };
    let (s, e) = v.key.span();
    if !symbolic {
        if s < ref_start || e > ref_end {
            return None;
        }
        let expected_ref = &ref_seq[(s - ref_start) as usize..(e - ref_start) as usize];
        if expected_ref != v.key.ref_allele.as_bytes() {
            return None;
        }
    }
    let (start, end, repl) = v.key.minimal_edit();
    Some(PreparedVar {
        var: v.clone(),
        edit: Edit {
            pos: v.key.pos,
            start,
            end,
            repl: repl.to_vec(),
        },
        includable: !symbolic && gt_ok,
        context,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum CtxEntry {
    A(usize),
    B(usize),
    Group(usize),
}

/// Interval index over [`HapContext`] spans for per-cluster lookups.
struct ContextIndex {
    lapper: Lapper<u64, CtxEntry>,
}

impl ContextIndex {
    fn build(ctx: &HapContext) -> Self {
        let mut ivs: Vec<Interval<u64, CtxEntry>> =
            Vec::with_capacity(ctx.a.len() + ctx.b.len() + ctx.groups.len());
        for (i, v) in ctx.a.iter().enumerate() {
            let (start, stop) = v.key.span();
            ivs.push(Interval {
                start,
                stop,
                val: CtxEntry::A(i),
            });
        }
        for (i, v) in ctx.b.iter().enumerate() {
            let (start, stop) = v.key.span();
            ivs.push(Interval {
                start,
                stop,
                val: CtxEntry::B(i),
            });
        }
        for (gi, g) in ctx.groups.iter().enumerate() {
            let (start, stop) =
                g.a.iter()
                    .chain(&g.b)
                    .map(|v| v.key.span())
                    .fold((u64::MAX, 0), |(lo, hi), (s, e)| (lo.min(s), hi.max(e)));
            if start < stop {
                ivs.push(Interval {
                    start,
                    stop,
                    val: CtxEntry::Group(gi),
                });
            }
        }
        Self {
            lapper: Lapper::new(ivs),
        }
    }

    /// Widen `[start, end)` until no overlapping indexed entry extends it; `None` if the span
    /// exceeds `max_len`.
    fn widen(&self, mut start: u64, mut end: u64, max_len: u64) -> Option<(u64, u64)> {
        loop {
            if end.saturating_sub(start) > max_len {
                return None;
            }
            let next = self
                .lapper
                .find(start, end)
                .fold((start, end), |(lo, hi), iv| {
                    (lo.min(iv.start), hi.max(iv.stop))
                });
            if next == (start, end) {
                return Some(next);
            }
            (start, end) = next;
        }
    }

    /// Context variants (A, B) and atomic groups whose span overlaps `[start, end)`, in input order.
    fn overlapping(
        &self,
        ctx: &HapContext,
        start: u64,
        end: u64,
    ) -> (Vec<HapVariant>, Vec<HapVariant>, Vec<HapContextGroup>) {
        let mut hits: Vec<CtxEntry> = self.lapper.find(start, end).map(|iv| iv.val).collect();
        hits.sort_unstable();
        let mut a = Vec::new();
        let mut b = Vec::new();
        let mut groups = Vec::new();
        for entry in hits {
            match entry {
                CtxEntry::A(i) => a.push(ctx.a[i].clone()),
                CtxEntry::B(i) => b.push(ctx.b[i].clone()),
                CtxEntry::Group(gi) => groups.push(ctx.groups[gi].clone()),
            }
        }
        (a, b, groups)
    }
}

/// One step of the joint search: a variant from A, from B, or a `gt_mismatch` locus present on
/// both (which must be included on both sides or on neither).
/// A context item (`mandatory`) is applied whenever its edit fits; see [`HapContext`].
#[derive(Debug, Clone)]
struct Item {
    a: Option<usize>,
    b: Option<usize>,
    start: u64,
    end: u64,
    mandatory: bool,
}

fn build_items(prep_a: &[PreparedVar], prep_b: &[PreparedVar]) -> Vec<Item> {
    // Candidates pair only with candidates and context only with context.
    let mut b_shared: HashMap<(bool, usize), usize> = HashMap::new();
    for (j, pv) in prep_b.iter().enumerate() {
        if let Some(sid) = pv.var.shared_id {
            b_shared.insert((pv.context, sid), j);
        }
    }
    let mut paired_b: HashSet<usize> = HashSet::new();
    let mut items = Vec::with_capacity(prep_a.len() + prep_b.len());
    for (i, pv) in prep_a.iter().enumerate() {
        let b = pv
            .var
            .shared_id
            .and_then(|sid| b_shared.get(&(pv.context, sid)).copied());
        if let Some(j) = b {
            paired_b.insert(j);
        }
        items.push(Item {
            a: Some(i),
            b,
            start: pv.edit.start,
            end: pv.edit.end,
            mandatory: pv.context,
        });
    }
    for (j, pv) in prep_b.iter().enumerate() {
        if !paired_b.contains(&j) {
            items.push(Item {
                a: None,
                b: Some(j),
                start: pv.edit.start,
                end: pv.edit.end,
                mandatory: pv.context,
            });
        }
    }
    let key_of = |it: &Item| -> (u64, u64, u8, VariantKey) {
        let (side, key) = match (it.a, it.b) {
            (Some(i), _) => (0u8, prep_a[i].var.key.clone()),
            (None, Some(j)) => (1u8, prep_b[j].var.key.clone()),
            (None, None) => unreachable!(),
        };
        (it.start, it.end, side, key)
    };
    items.sort_by_cached_key(key_of);
    items
}

/// Per-haplotype reference cursor.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct HapCursor {
    /// Reference position up to which this haplotype has been emitted.
    pos: u64,
    /// Set when the last applied edit was a pure insertion at this position (a second pure
    /// insertion at the same point cannot be ordered unambiguously, so it conflicts).
    last_ins: Option<u64>,
    /// VCF position of the last indel applied to this haplotype: a second indel at the same
    /// position is an alternative allele and conflicts (see [`Edit`]). Cleared in `run_layers` once
    /// no remaining indel on this side can share the position, so synced states still merge.
    last_pos: Option<u64>,
}

/// Emitted-but-unmatched sequence between one A haplotype and one B haplotype.
/// Invariant: `bases` empty means the pair is in sync (`a_ahead` is then `false`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Residue {
    a_ahead: bool,
    bases: Vec<u8>,
}

impl Residue {
    fn synced() -> Self {
        Self {
            a_ahead: false,
            bases: Vec::new(),
        }
    }

    fn is_synced(&self) -> bool {
        self.bases.is_empty()
    }

    /// Append newly emitted bases to each side; `None` if the sequences diverge.
    fn advance(&self, da: &[u8], db: &[u8]) -> Option<Self> {
        if da.is_empty() && db.is_empty() {
            return Some(self.clone());
        }
        let (pa, pb): (&[u8], &[u8]) = if self.a_ahead {
            (&self.bases, &[])
        } else {
            (&[], &self.bases)
        };
        let a_len = pa.len() + da.len();
        let b_len = pb.len() + db.len();
        let a_at = |k: usize| {
            if k < pa.len() {
                pa[k]
            } else {
                da[k - pa.len()]
            }
        };
        let b_at = |k: usize| {
            if k < pb.len() {
                pb[k]
            } else {
                db[k - pb.len()]
            }
        };
        let common = a_len.min(b_len);
        for k in 0..common {
            if a_at(k) != b_at(k) {
                return None;
            }
        }
        if a_len > b_len {
            Some(Self {
                a_ahead: true,
                bases: (common..a_len).map(a_at).collect(),
            })
        } else {
            Some(Self {
                a_ahead: false,
                bases: (common..b_len).map(b_at).collect(),
            })
        }
    }
}

/// Search state. For ploidy 1 only index 0 of each array is used.
/// `res[i][j]` is the residue between A haplotype `i` and B haplotype `j`; `None` means that
/// pairing of haplotypes has diverged. For ploidy 2, the state is alive while either
/// `{(0,0),(1,1)}` or `{(0,1),(1,0)}` is fully alive.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct StateKey {
    a: [HapCursor; 2],
    b: [HapCursor; 2],
    res: [[Option<Residue>; 2]; 2],
}

#[derive(Debug)]
struct Choice {
    side_a: bool,
    idx: usize,
    parent: Option<Rc<Choice>>,
}

#[derive(Debug, Clone)]
struct StateVal {
    na: u32,
    nb: u32,
    chain: Option<Rc<Choice>>,
}

impl StateVal {
    fn better_than(&self, other: &StateVal) -> bool {
        let s = self.na + self.nb;
        let o = other.na + other.nb;
        s > o || (s == o && self.na > other.na)
    }
}

struct TooManyStates;

/// Matched caller ids on side A and side B.
type MatchedIds = (Vec<usize>, Vec<usize>);

struct JointSearch<'a> {
    prep_a: &'a [PreparedVar],
    prep_b: &'a [PreparedVar],
    ploidy: usize,
    ref_start: u64,
    ref_seq: &'a [u8],
}

impl JointSearch<'_> {
    fn ref_slice(&self, from: u64, to: u64) -> &[u8] {
        &self.ref_seq[(from - self.ref_start) as usize..(to - self.ref_start) as usize]
    }

    /// Possible haplotype placements (bitmask over haplotypes) when including a variant.
    fn placements(&self, pv: &PreparedVar) -> &'static [u8] {
        if !pv.includable {
            return &[];
        }
        if self.ploidy == 1 {
            return &[0b01];
        }
        match pv.var.gt {
            GenotypeClass::HomAlt => &[0b11],
            GenotypeClass::Het => &[0b01, 0b10],
            GenotypeClass::SiteOnly => &[0b01],
            // A haploid call inside a diploid cluster cannot match genotype-aware: placing it on
            // one haplotype would make it indistinguishable from a het (an exact-key `1` vs `0/1`
            // is a `gt_mismatch`, so alternate representations must not become `hap_match`).
            // It is still matched by the allele-level pass.
            GenotypeClass::HaploidAlt
            | GenotypeClass::HalfCall
            | GenotypeClass::Polyploid { .. }
            | GenotypeClass::Missing => &[],
        }
    }

    fn initial(&self) -> StateKey {
        let c = HapCursor {
            pos: self.ref_start,
            last_ins: None,
            last_pos: None,
        };
        let res = if self.ploidy == 1 {
            [[Some(Residue::synced()), None], [None, None]]
        } else {
            [
                [Some(Residue::synced()), Some(Residue::synced())],
                [Some(Residue::synced()), Some(Residue::synced())],
            ]
        };
        StateKey {
            a: [c.clone(), c.clone()],
            b: [c.clone(), c],
            res,
        }
    }

    /// Advance all residues with per-haplotype emitted deltas; returns `false` if the state died.
    fn advance(&self, k: &mut StateKey, da: &[Vec<u8>; 2], db: &[Vec<u8>; 2]) -> bool {
        for (row, d_a) in k.res.iter_mut().zip(da).take(self.ploidy) {
            for (cell, d_b) in row.iter_mut().zip(db).take(self.ploidy) {
                if let Some(r) = cell.as_ref() {
                    *cell = r.advance(d_a, d_b);
                }
            }
        }
        if self.ploidy == 1 {
            return k.res[0][0].is_some();
        }
        let p0 = k.res[0][0].is_some() && k.res[1][1].is_some();
        let p1 = k.res[0][1].is_some() && k.res[1][0].is_some();
        if !p0 {
            k.res[0][0] = None;
            k.res[1][1] = None;
        }
        if !p1 {
            k.res[0][1] = None;
            k.res[1][0] = None;
        }
        p0 || p1
    }

    /// Emit reference bases on every haplotype up to `to`.
    fn extend_to(&self, k: &mut StateKey, to: u64) -> bool {
        let mut da: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
        let mut db: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
        for h in 0..self.ploidy {
            for (cur, out) in [(&mut k.a[h], &mut da[h]), (&mut k.b[h], &mut db[h])] {
                if cur.pos < to {
                    out.extend_from_slice(self.ref_slice(cur.pos, to));
                    cur.pos = to;
                    cur.last_ins = None;
                }
            }
        }
        self.advance(k, &da, &db)
    }

    /// Apply `edit` to the haplotypes in `mask`; returns `false` on an overlap conflict or when
    /// the haplotype already carries a record at the same VCF position.
    fn apply(cursors: &mut [HapCursor; 2], out: &mut [Vec<u8>; 2], mask: u8, edit: &Edit) -> bool {
        let is_ins = edit.start == edit.end;
        let is_indel = edit.is_indel();
        for h in 0..2 {
            if mask & (1 << h) == 0 {
                continue;
            }
            let cur = &mut cursors[h];
            if edit.start < cur.pos
                || (is_ins && cur.last_ins == Some(edit.start))
                || (is_indel && cur.last_pos == Some(edit.pos))
            {
                return false;
            }
            out[h].extend_from_slice(&edit.repl);
            cur.pos = edit.end;
            cur.last_ins = if is_ins { Some(edit.start) } else { None };
            if is_indel {
                cur.last_pos = Some(edit.pos);
            }
        }
        true
    }

    /// Canonical representative under swapping the two A haplotypes and/or the two B haplotypes
    /// (unphased genotypes make these states equivalent).
    fn canonical(&self, k: StateKey) -> StateKey {
        if self.ploidy == 1 {
            return k;
        }
        let swap_a = |s: &StateKey| StateKey {
            a: [s.a[1].clone(), s.a[0].clone()],
            b: s.b.clone(),
            res: [s.res[1].clone(), s.res[0].clone()],
        };
        let swap_b = |s: &StateKey| StateKey {
            a: s.a.clone(),
            b: [s.b[1].clone(), s.b[0].clone()],
            res: [
                [s.res[0][1].clone(), s.res[0][0].clone()],
                [s.res[1][1].clone(), s.res[1][0].clone()],
            ],
        };
        let sa = swap_a(&k);
        let sb = swap_b(&k);
        let sab = swap_b(&sa);
        [k, sa, sb, sab].into_iter().min().expect("non-empty")
    }

    fn is_final_synced(&self, k: &StateKey) -> bool {
        let synced = |r: &Option<Residue>| r.as_ref().is_some_and(Residue::is_synced);
        if self.ploidy == 1 {
            return synced(&k.res[0][0]);
        }
        (synced(&k.res[0][0]) && synced(&k.res[1][1]))
            || (synced(&k.res[0][1]) && synced(&k.res[1][0]))
    }

    fn run_layers(
        &self,
        items: &[Item],
        max_states: usize,
    ) -> std::result::Result<Vec<(StateKey, StateVal)>, TooManyStates> {
        let mut layer: Vec<(StateKey, StateVal)> = vec![(
            self.initial(),
            StateVal {
                na: 0,
                nb: 0,
                chain: None,
            },
        )];

        // Suffix minimum of `edit.pos` for remaining indels on each side; once no later indel can
        // share `cur.last_pos`, clearing it lets synced states merge in `index`.
        let mut min_indel_after = vec![(u64::MAX, u64::MAX); items.len()];
        let (mut min_a, mut min_b) = (u64::MAX, u64::MAX);
        for (slot, item) in min_indel_after.iter_mut().zip(items).rev() {
            *slot = (min_a, min_b);
            if let Some(i) = item.a
                && self.prep_a[i].edit.is_indel()
            {
                min_a = min_a.min(self.prep_a[i].edit.pos);
            }
            if let Some(j) = item.b
                && self.prep_b[j].edit.is_indel()
            {
                min_b = min_b.min(self.prep_b[j].edit.pos);
            }
        }

        for (item, &(next_min_a, next_min_b)) in items.iter().zip(&min_indel_after) {
            let mut next: Vec<(StateKey, StateVal)> = Vec::with_capacity(layer.len() * 2);
            let mut index: HashMap<StateKey, usize> = HashMap::with_capacity(layer.len() * 2);
            let mut push = |mut k: StateKey, v: StateVal| {
                for cur in &mut k.a[..self.ploidy] {
                    if cur.last_pos.is_some_and(|lp| lp < next_min_a) {
                        cur.last_pos = None;
                    }
                }
                for cur in &mut k.b[..self.ploidy] {
                    if cur.last_pos.is_some_and(|lp| lp < next_min_b) {
                        cur.last_pos = None;
                    }
                }
                let k = self.canonical(k);
                match index.get(&k) {
                    Some(&pos) => {
                        if v.better_than(&next[pos].1) {
                            next[pos].1 = v;
                        }
                    }
                    None => {
                        index.insert(k.clone(), next.len());
                        next.push((k, v));
                    }
                }
            };

            let a_pv = item.a.map(|i| &self.prep_a[i]);
            let b_pv = item.b.map(|j| &self.prep_b[j]);
            let shared = a_pv.is_some() && b_pv.is_some();
            // A context item offers no "exclude" option on a side it belongs to; it is skipped
            // only when none of its placements fits (see below).
            let opts = |pv: Option<&PreparedVar>| -> Vec<u8> {
                let mut opts = Vec::new();
                if pv.is_none() || !item.mandatory {
                    opts.push(0);
                }
                if let Some(pv) = pv {
                    opts.extend_from_slice(self.placements(pv));
                }
                opts
            };
            let (a_opts, b_opts) = (opts(a_pv), opts(b_pv));

            for (key, val) in &layer {
                let mut base = key.clone();
                if !self.extend_to(&mut base, item.start) {
                    continue;
                }
                let mut fits = false;
                for &ma in &a_opts {
                    for &mb in &b_opts {
                        if shared && ((ma == 0) != (mb == 0)) {
                            continue;
                        }
                        let mut k = base.clone();
                        let mut da: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
                        let mut db: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
                        if ma != 0 {
                            let edit = &a_pv.expect("a option").edit;
                            if !Self::apply(&mut k.a, &mut da, ma, edit) {
                                continue;
                            }
                        }
                        if mb != 0 {
                            let edit = &b_pv.expect("b option").edit;
                            if !Self::apply(&mut k.b, &mut db, mb, edit) {
                                continue;
                            }
                        }
                        // The edits fit; a divergence below is a genuine haplotype mismatch.
                        fits = true;
                        if (ma != 0 || mb != 0) && !self.advance(&mut k, &da, &db) {
                            continue;
                        }

                        let mut v = val.clone();
                        if !item.mandatory {
                            if ma != 0 {
                                v.na += 1;
                                v.chain = Some(Rc::new(Choice {
                                    side_a: true,
                                    idx: item.a.expect("a item"),
                                    parent: v.chain.take(),
                                }));
                            }
                            if mb != 0 {
                                v.nb += 1;
                                v.chain = Some(Rc::new(Choice {
                                    side_a: false,
                                    idx: item.b.expect("b item"),
                                    parent: v.chain.take(),
                                }));
                            }
                        }
                        push(k, v);
                    }
                }
                // A context variant that physically conflicts with this path's edits (or that
                // the cluster's ploidy cannot place) is left off the haplotypes.
                if item.mandatory && !fits {
                    push(base, val.clone());
                }
            }

            if next.len() > max_states {
                return Err(TooManyStates);
            }
            layer = next;
        }

        Ok(layer)
    }

    fn final_synced(
        &self,
        layer: Vec<(StateKey, StateVal)>,
    ) -> impl Iterator<Item = StateVal> + '_ {
        let ref_end = self.ref_start + self.ref_seq.len() as u64;
        layer.into_iter().filter_map(move |(mut key, val)| {
            (self.extend_to(&mut key, ref_end) && self.is_final_synced(&key)).then_some(val)
        })
    }

    fn has_synced_path(&self, items: &[Item], max_states: usize) -> bool {
        self.run_layers(items, max_states)
            .is_ok_and(|layer| self.final_synced(layer).next().is_some())
    }

    fn run(
        &self,
        items: &[Item],
        max_states: usize,
    ) -> std::result::Result<Option<MatchedIds>, TooManyStates> {
        let layer = self.run_layers(items, max_states)?;
        let mut best: Option<StateVal> = None;
        for val in self.final_synced(layer) {
            if val.na > 0 && val.nb > 0 && best.as_ref().is_none_or(|b| val.better_than(b)) {
                best = Some(val);
            }
        }

        let Some(best) = best else {
            return Ok(None);
        };
        let mut a_ids = Vec::new();
        let mut b_ids = Vec::new();
        let mut node = best.chain;
        while let Some(c) = node {
            if c.side_a {
                a_ids.push(self.prep_a[c.idx].var.id);
            } else {
                b_ids.push(self.prep_b[c.idx].var.id);
            }
            node = c.parent.clone();
        }
        a_ids.sort_unstable();
        b_ids.sort_unstable();
        Ok(Some((a_ids, b_ids)))
    }
}

/// Maximum distance (bp) an indel is slid in each direction when measuring its repeat context.
const MAX_SLIDE_BP: u64 = 16_384;

/// Slide a pure deletion or pure insertion across identical repeat context in `seq`.
/// Returns `(lo, hi, ref_matches)` where `[lo, hi)` is the full slide interval and `ref_matches`
/// indicates whether `key.ref_allele` matched the reference. `None` if the key is out of bounds.
fn slide_indel(
    seq: &[u8],
    key: &VariantKey,
    e_start: u64,
    e_end: u64,
    repl: &[u8],
) -> Option<(u64, u64, bool)> {
    let seq_len = seq.len() as u64;
    let (key_s, key_e) = key.span();
    if key_e > seq_len || e_end > seq_len {
        return None;
    }
    let ref_ok = &seq[key_s as usize..key_e as usize] == key.ref_allele.as_bytes();
    let at = |p: u64| seq[p as usize];
    let min_pos = e_start.saturating_sub(MAX_SLIDE_BP);
    let max_pos = e_end.saturating_add(MAX_SLIDE_BP).min(seq_len);
    let (lo, hi) = if repl.is_empty() {
        // Deleting [s, e) equals deleting [s+1, e+1) iff ref[s] == ref[e].
        let (mut s, mut e) = (e_start, e_end);
        while e < max_pos && at(s) == at(e) {
            s += 1;
            e += 1;
        }
        let hi = e;
        let (mut s, mut e) = (e_start, e_end);
        while s > min_pos && at(s - 1) == at(e - 1) {
            s -= 1;
            e -= 1;
        }
        (s, hi)
    } else {
        // Inserting I before ref[i] equals inserting rot(I) before ref[i+1] iff ref[i] == I[0].
        let n = repl.len();
        let (mut i, mut k) = (e_start, 0usize);
        while i < max_pos && at(i) == repl[k % n] {
            i += 1;
            k += 1;
        }
        let hi = i;
        let (mut i, mut k) = (e_start, 0usize);
        while i > min_pos && at(i - 1) == repl[n - 1 - (k % n)] {
            i -= 1;
            k += 1;
        }
        (i, hi)
    };
    Some((lo, hi, ref_ok))
}

/// `(e_start, e_end, repl)` of `key`'s minimal edit if it is a pure insertion or deletion.
fn pure_indel_edit(key: &VariantKey) -> Option<(u64, u64, &[u8])> {
    if is_symbolic(&key.alt_allele) || key.ref_allele.is_empty() || key.alt_allele.is_empty() {
        return None;
    }
    let (s, e, repl) = key.minimal_edit();
    let is_del = repl.is_empty() && e > s;
    let is_ins = s == e && !repl.is_empty();
    (is_del || is_ins).then_some((s, e, repl))
}

/// Unpadded reference interval `[lo, hi)` a pure indel can slide across without changing the
/// haplotype it produces (`None` for non-pure-indels or out-of-bounds keys).
pub(crate) fn repeat_span(seq: &[u8], key: &VariantKey) -> Option<(u64, u64)> {
    let (e_start, e_end, repl) = pure_indel_edit(key)?;
    let (lo, hi, _) = slide_indel(seq, key, e_start, e_end, repl)?;
    Some((lo, hi))
}

/// Reference interval an indel can slide across without changing the haplotype it produces
/// (e.g. the whole repeat for an indel inside an STR), padded by one anchor base on each side.
/// Non-indels return their own span. Clustering on this interval keeps differently placed
/// copies of the same indel in a long repeat in one cluster, however far apart they are.
pub(crate) fn flex_span(seq: &[u8], key: &VariantKey) -> (u64, u64) {
    let span = key.span();
    match repeat_span(seq, key) {
        Some((lo, hi)) => (
            lo.saturating_sub(1).min(span.0),
            (hi + 1).min(seq.len() as u64).max(span.1),
        ),
        None => span,
    }
}

/// Canonical (maximally left-shifted) minimal edit `(start, end, repl)` for a pure indel.
/// Two pure indels produce the exact same mutated haplotype on `seq` iff they share this key.
/// Returns `None` for non-pure-indels, out-of-bounds keys, or when REF disagrees with `seq`.
pub(crate) fn canonical_edit(seq: &[u8], key: &VariantKey) -> Option<(u64, u64, Vec<u8>)> {
    let (e_start, e_end, repl) = pure_indel_edit(key)?;
    let (lo, _, ref_ok) = slide_indel(seq, key, e_start, e_end, repl)?;
    if !ref_ok {
        return None;
    }
    if repl.is_empty() {
        Some((lo, lo + (e_end - e_start), Vec::new()))
    } else {
        let mut ins = repl.to_vec();
        ins.rotate_right(((e_start - lo) as usize) % repl.len());
        Some((lo, lo, ins))
    }
}

/// A cluster's A variants, B variants and reference window `[start, end)`.
type Cluster = (Vec<HapVariant>, Vec<HapVariant>, (u64, u64));

/// Group nearby variants from A and B into superlocus clusters: variants whose (flexible)
/// spans lie within `HAP_WINDOW_BP` of each other are chained together. Only clusters with
/// variants on both sides are returned.
fn build_clusters(
    a_vars: &[HapVariant],
    a_spans: &[(u64, u64)],
    b_vars: &[HapVariant],
    b_spans: &[(u64, u64)],
) -> Vec<Cluster> {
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
            Some((c_start, c_end)) if s <= c_end.saturating_add(HAP_WINDOW_BP) => {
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
            Side::A => cur_a.push(a_vars[idx].clone()),
            Side::B => cur_b.push(b_vars[idx].clone()),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::Reference;
    use std::fs;
    use tempfile::tempdir;

    /// Write `seq` as `chr1` of a FASTA and load it back through faidx.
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

    fn hv_shared(
        id: usize,
        shared_id: usize,
        pos: u64,
        ref_a: &str,
        alt_a: &str,
        gt: GenotypeClass,
    ) -> HapVariant {
        HapVariant {
            shared_id: Some(shared_id),
            ..hv(id, pos, ref_a, alt_a, gt)
        }
    }

    fn reconcile_cluster_with_ref_outcome(
        a_vars: &[HapVariant],
        b_vars: &[HapVariant],
        ref_start: u64,
        ref_seq: &[u8],
        mode: MatchMode,
        max_states_per_step: usize,
    ) -> ClusterOutcome {
        reconcile_cluster_outcome(
            a_vars,
            b_vars,
            &[],
            &[],
            &[],
            ref_start,
            ref_seq,
            mode,
            max_states_per_step,
        )
    }

    fn reconcile_cluster_with_ref(
        a_vars: &[HapVariant],
        b_vars: &[HapVariant],
        ref_start: u64,
        ref_seq: &[u8],
    ) -> Option<HaplotypeMatch> {
        match reconcile_cluster_with_ref_outcome(
            a_vars,
            b_vars,
            ref_start,
            ref_seq,
            MatchMode::Genotype,
            MAX_STATES_PER_STEP,
        ) {
            ClusterOutcome::Matched(m) => Some(m),
            _ => None,
        }
    }

    fn allele(
        a: &[HapVariant],
        b: &[HapVariant],
        start: u64,
        seq: &[u8],
    ) -> Option<HaplotypeMatch> {
        match reconcile_cluster_with_ref_outcome(
            a,
            b,
            start,
            seq,
            MatchMode::Allele,
            MAX_STATES_PER_STEP,
        ) {
            ClusterOutcome::Matched(m) => Some(m),
            _ => None,
        }
    }

    #[test]
    fn test_two_snps_equal_mnv_het_and_hom() {
        let ref_seq = b"ACGTACGT";
        let a = vec![
            hv(0, 101, "C", "T", GenotypeClass::Het),
            hv(1, 102, "G", "A", GenotypeClass::Het),
        ];
        let b = vec![hv(10, 101, "CG", "TA", GenotypeClass::Het)];
        let m = reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10]);

        // Different zygosity (het SNPs vs hom MNV) must NOT match at genotype level...
        let b_hom = vec![hv(10, 101, "CG", "TA", GenotypeClass::HomAlt)];
        assert_eq!(reconcile_cluster_with_ref(&a, &b_hom, 100, ref_seq), None);
        // ...but does match at allele level (squashed ploidy).
        let m = allele(&a, &b_hom, 100, ref_seq).expect("allele-level match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10]);
    }

    #[test]
    fn test_haploid_does_not_genotype_match_het_representation() {
        // A haploid MNV vs the same change as two het SNPs: like an exact-key `1` vs `0/1`, this
        // is a genotype mismatch, not a genotype-level match; it still matches allele-level.
        let ref_seq = b"ACGTACGT";
        let a = vec![hv(0, 101, "CG", "TA", GenotypeClass::HaploidAlt)];
        let b = vec![
            hv(10, 101, "C", "T", GenotypeClass::Het),
            hv(11, 102, "G", "A", GenotypeClass::Het),
        ];
        assert_eq!(reconcile_cluster_with_ref(&a, &b, 100, ref_seq), None);
        let m = allele(&a, &b, 100, ref_seq).expect("allele-level match");
        assert_eq!((m.a_ids, m.b_ids), (vec![0], vec![10, 11]));

        // Haploid vs haploid representations still match at genotype level.
        let b_hap = vec![
            hv(10, 101, "C", "T", GenotypeClass::HaploidAlt),
            hv(11, 102, "G", "A", GenotypeClass::HaploidAlt),
        ];
        let m = reconcile_cluster_with_ref(&a, &b_hap, 100, ref_seq).expect("haploid match");
        assert_eq!((m.a_ids, m.b_ids), (vec![0], vec![10, 11]));
    }

    #[test]
    fn test_trans_hets_do_not_match_cis_mnv_at_genotype_level() {
        // A: two hets that, when placed on different haplotypes, cannot form B's single het MNV;
        // genotype mode must find the cis placement, and a HomAlt + Het pair cannot match a het MNV.
        let ref_seq = b"ACGTACGT";
        let a = vec![
            hv(0, 101, "C", "T", GenotypeClass::HomAlt),
            hv(1, 102, "G", "A", GenotypeClass::Het),
        ];
        let b = vec![hv(10, 101, "CG", "TA", GenotypeClass::Het)];
        assert_eq!(reconcile_cluster_with_ref(&a, &b, 100, ref_seq), None);
    }

    #[test]
    fn test_tier2_subset_matching_ignores_nearby_fp() {
        let ref_seq = b"ACGTACGTAC";
        let a = vec![
            hv(0, 101, "C", "T", GenotypeClass::Het),
            hv(1, 102, "G", "A", GenotypeClass::Het),
            hv(2, 108, "A", "G", GenotypeClass::Het),
        ];
        let b = vec![
            hv(10, 101, "CG", "TA", GenotypeClass::Het),
            hv(11, 106, "G", "C", GenotypeClass::Het),
        ];
        let m = reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected subset match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10]);
    }

    #[test]
    fn test_snp_plus_indel_equals_complex_indel_same_anchor() {
        let ref_seq = b"ATGCTAGC";
        let a = vec![
            hv(0, 100, "A", "G", GenotypeClass::HomAlt),
            hv(1, 100, "A", "ATT", GenotypeClass::HomAlt),
        ];
        let b = vec![hv(10, 100, "A", "GTT", GenotypeClass::HomAlt)];
        let m = reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected SNP+INS match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10]);

        let a2 = vec![
            hv(0, 100, "A", "G", GenotypeClass::Het),
            hv(1, 100, "ATG", "A", GenotypeClass::Het),
        ];
        let b2 = vec![hv(10, 100, "ATG", "G", GenotypeClass::Het)];
        let m2 =
            reconcile_cluster_with_ref(&a2, &b2, 100, ref_seq).expect("expected SNP+DEL match");
        assert_eq!(m2.a_ids, vec![0, 1]);
        assert_eq!(m2.b_ids, vec![10]);
    }

    #[test]
    fn test_homopolymer_length_alleles_do_not_combine() {
        // KMT2C 7:151919159: G + A x 11. -1 A and +2 A are other lengths of the run, not one
        // haplotype that adds up to +1 A; each record can still match on its own. (A SNP and an
        // indel at one anchor still compose: see test_snp_plus_indel_equals_complex_indel_same_anchor.)
        let ref_seq = b"CGAAAAAAAAAAATC";
        let plus1 = || hv(10, 101, "G", "GA", GenotypeClass::Het);
        let a = vec![
            hv(0, 101, "G", "GAA", GenotypeClass::Het),
            hv(1, 101, "GA", "G", GenotypeClass::Het),
        ];
        assert_eq!(allele(&a, &[plus1()], 100, ref_seq), None);
        assert_eq!(
            reconcile_cluster_with_ref(&a, &[plus1()], 100, ref_seq),
            None
        );

        // Not skipped: a lone +1 A among them matches the other side's +1 A at a shifted spot.
        let a2 = vec![
            hv(0, 101, "G", "GAA", GenotypeClass::Het),
            hv(1, 101, "G", "GA", GenotypeClass::Het),
        ];
        let b2 = vec![hv(10, 105, "A", "AA", GenotypeClass::Het)];
        let m2 = allele(&a2, &b2, 100, ref_seq).expect("+1 A matches +1 A");
        assert_eq!((m2.a_ids, m2.b_ids), (vec![1], vec![10]));
    }

    #[test]
    fn test_shifted_homopolymer_indel_and_two_snps_vs_indel() {
        let ref_seq = b"CAAAAAAGTTTT";
        let a = vec![hv(0, 100, "CA", "C", GenotypeClass::Het)];
        let b = vec![hv(10, 105, "AA", "A", GenotypeClass::Het)];
        let m =
            reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected shifted indel match");
        assert_eq!(m.a_ids, vec![0]);
        assert_eq!(m.b_ids, vec![10]);

        let ref2 = b"CATG";
        let a2 = vec![
            hv(0, 100, "CA", "C", GenotypeClass::Het),
            hv(1, 102, "T", "TT", GenotypeClass::Het),
        ];
        let b2 = vec![hv(10, 101, "A", "T", GenotypeClass::Het)];
        let m2 = reconcile_cluster_with_ref(&a2, &b2, 100, ref2).expect("expected DEL+INS == SNP");
        assert_eq!(m2.a_ids, vec![0, 1]);
        assert_eq!(m2.b_ids, vec![10]);
    }

    #[test]
    fn test_compound_gt_mismatch_reconciles_but_isolated_gt_mismatch_does_not() {
        let ref_seq = b"ACGT";
        let a = vec![
            hv_shared(0, 99, 100, "A", "G", GenotypeClass::HomAlt),
            hv(1, 101, "C", "T", GenotypeClass::Het),
        ];
        let b = vec![
            hv_shared(0, 99, 100, "A", "G", GenotypeClass::Het),
            hv(2, 100, "AC", "GT", GenotypeClass::Het),
        ];
        let m =
            reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected compound gt match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![0, 2]);

        let a_iso = vec![hv_shared(0, 99, 100, "A", "G", GenotypeClass::Het)];
        let b_iso = vec![hv_shared(0, 99, 100, "A", "G", GenotypeClass::HomAlt)];
        assert_eq!(
            reconcile_cluster_with_ref(&a_iso, &b_iso, 100, ref_seq),
            None
        );
    }

    #[test]
    fn test_trans_compound_het() {
        let ref_seq = b"ATGCA";
        let a = vec![
            hv(0, 100, "A", "G", GenotypeClass::Het),
            hv(1, 100, "ATG", "A", GenotypeClass::Het),
        ];
        let b = vec![
            hv(10, 100, "ATG", "GTG", GenotypeClass::Het),
            hv(11, 100, "ATG", "A", GenotypeClass::Het),
        ];
        let m = reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("expected trans match");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10, 11]);
    }

    #[test]
    fn test_half_call_is_excluded_not_cluster_killing() {
        // A half-call in the cluster must not prevent the rest of the cluster from matching.
        let ref_seq = b"ACGTACGTAC";
        let a = vec![
            hv(0, 101, "C", "T", GenotypeClass::Het),
            hv(1, 102, "G", "A", GenotypeClass::Het),
            hv(2, 107, "T", "C", GenotypeClass::HalfCall),
        ];
        let b = vec![hv(10, 101, "CG", "TA", GenotypeClass::Het)];
        let m = reconcile_cluster_with_ref(&a, &b, 100, ref_seq).expect("match despite half-call");
        assert_eq!(m.a_ids, vec![0, 1]);
        assert_eq!(m.b_ids, vec![10]);
    }

    #[test]
    fn test_dense_cluster_is_tractable() {
        // 40 alternating het SNPs on A vs the same changes as 20 het 2bp MNVs on B (all cis).
        // The old per-side subset enumeration (3^40 states) could not evaluate this cluster.
        let ref_seq: Vec<u8> = b"AC".repeat(60);
        let mut a = Vec::new();
        let mut b = Vec::new();
        for k in 0..20u64 {
            let p = 100 + 4 * k;
            a.push(hv(2 * k as usize, p, "A", "G", GenotypeClass::Het));
            a.push(hv(2 * k as usize + 1, p + 1, "C", "T", GenotypeClass::Het));
            b.push(hv(1000 + k as usize, p, "AC", "GT", GenotypeClass::Het));
        }
        let m = reconcile_cluster_with_ref(&a, &b, 100, &ref_seq).expect("dense cluster match");
        assert_eq!(m.a_ids.len(), 40);
        assert_eq!(m.b_ids.len(), 20);

        // 20 het deletions in adjacent short runs (left- vs right-aligned): stale `last_pos`
        // values must be cleared once past each position so synced states still merge.
        let indel_ref: Vec<u8> = b"GAAA".repeat(25);
        let mut ia = Vec::new();
        let mut ib = Vec::new();
        for k in 0..20u64 {
            let p = 100 + 4 * k;
            ia.push(hv(k as usize, p, "GA", "G", GenotypeClass::Het));
            ib.push(hv(1000 + k as usize, p + 2, "AA", "A", GenotypeClass::Het));
        }
        let im = reconcile_cluster_with_ref(&ia, &ib, 100, &indel_ref)
            .expect("dense indel cluster match");
        assert_eq!(im.a_ids.len(), 20);
        assert_eq!(im.b_ids.len(), 20);
    }

    #[test]
    fn test_context_variants_change_haplotype_equivalence() {
        // 0-based: 10 = C, 11..15 = AAAA, 15 = G.
        let seq = load_chr1(&format!(
            "{}CAAAAG{}",
            "ACGT".repeat(2) + "AC",
            "TC".repeat(20)
        ));
        let shared_snp = |gt: GenotypeClass| HapContext {
            a: vec![hv_shared(100, 0, 12, "A", "T", gt.clone())],
            b: vec![hv_shared(200, 0, 12, "A", "T", gt)],
            groups: vec![],
        };
        let a = vec![hv(0, 10, "CA", "C", GenotypeClass::Het)];
        let b = vec![hv(1, 13, "AA", "A", GenotypeClass::Het)];
        let run = |ctx: &HapContext, mode| {
            let mut summary = HaplotypeSummary::default();
            reconcile_contig("chr1", Some(&seq), &a, &b, ctx, mode, &mut summary)
        };
        // On the bare reference the two deletions are the same event ...
        assert_eq!(run(&HapContext::default(), MatchMode::Genotype).len(), 1);
        // ... but not with a hom SNP inside the run: `CTAAG` vs `CATAG`.
        assert!(run(&shared_snp(GenotypeClass::HomAlt), MatchMode::Genotype).is_empty());
        assert!(run(&shared_snp(GenotypeClass::HomAlt), MatchMode::Allele).is_empty());
        // With a het SNP the deletion can sit on the other haplotype, so they still match.
        assert_eq!(
            run(&shared_snp(GenotypeClass::Het), MatchMode::Genotype).len(),
            1
        );

        // A context variant that overlaps a candidate's edit is skipped rather than killing the
        // cluster: a one-sided context SNP inside A's deleted base.
        let ctx = HapContext {
            a: vec![hv(100, 11, "A", "G", GenotypeClass::Het)],
            b: vec![],
            groups: vec![],
        };
        assert_eq!(run(&ctx, MatchMode::Allele).len(), 1);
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
    fn test_shifted_indel_in_long_repeat_beyond_cluster_window() {
        // A 120 bp (AC)n repeat: A places a 2 bp deletion at the left end, B at the right end,
        // ~118 bp apart (> HAP_WINDOW_BP). Clustering on the slide range must still pair them.
        let seq = load_chr1(&format!("G{}TTTTTTTTTT", "AC".repeat(60)));
        let a = vec![hv(0, 0, "GAC", "G", GenotypeClass::Het)];
        let b = vec![hv(10, 118, "CAC", "C", GenotypeClass::Het)];
        let a_ins = vec![hv(1, 0, "G", "GAC", GenotypeClass::HomAlt)];
        let b_ins = vec![hv(11, 120, "C", "CAC", GenotypeClass::HomAlt)];

        let mut summary = HaplotypeSummary::default();
        let m = reconcile_contig(
            "chr1",
            Some(&seq),
            &a,
            &b,
            &HapContext::default(),
            MatchMode::Genotype,
            &mut summary,
        );
        assert_eq!(m.len(), 1);
        assert_eq!(
            (m[0].a_ids.clone(), m[0].b_ids.clone()),
            (vec![0], vec![10])
        );

        let m = reconcile_contig(
            "chr1",
            Some(&seq),
            &a_ins,
            &b_ins,
            &HapContext::default(),
            MatchMode::Genotype,
            &mut summary,
        );
        assert_eq!(m.len(), 1);
        assert_eq!(
            (m[0].a_ids.clone(), m[0].b_ids.clone()),
            (vec![1], vec![11])
        );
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

    #[test]
    fn test_state_cap_and_ref_mismatch_reported_explicitly() {
        let ref_seq = b"ACGTACGTACGTACGTACGT";
        let a_many: Vec<HapVariant> = (0..6)
            .map(|i| {
                let r = ref_seq[i * 2] as char;
                let alt = if r == 'A' { "G" } else { "A" };
                hv(
                    i,
                    100 + (i as u64) * 2,
                    &r.to_string(),
                    alt,
                    GenotypeClass::Het,
                )
            })
            .collect();
        let b_one = vec![hv(10, 100, "A", "G", GenotypeClass::Het)];
        assert_eq!(
            reconcile_cluster_with_ref_outcome(
                &a_many,
                &b_one,
                100,
                ref_seq,
                MatchMode::Genotype,
                1
            ),
            ClusterOutcome::TooLarge
        );

        let a_bad_ref = vec![hv(0, 100, "G", "T", GenotypeClass::Het)]; // ref at 100 is 'A'
        assert_eq!(
            reconcile_cluster_with_ref_outcome(
                &a_bad_ref,
                &b_one,
                100,
                ref_seq,
                MatchMode::Genotype,
                1000
            ),
            ClusterOutcome::RefMismatch
        );
    }

    #[test]
    fn test_canonical_edit_left_shifts_indels_and_rotates_insertions() {
        // 0: G, 1..13: ACACACACACAC (6x AC), 13..23: TTTTTTTTTT
        let seq = load_chr1(&format!("G{}{}", "AC".repeat(6), "T".repeat(10)));

        // Shifted 2bp deletions in (AC)n repeat must share the same canonical edit.
        let del_left = VariantKey {
            pos: 0,
            ref_allele: "GAC".to_string(),
            alt_allele: "G".to_string(),
        };
        let del_mid = VariantKey {
            pos: 4,
            ref_allele: "CAC".to_string(),
            alt_allele: "C".to_string(),
        };
        let del_right = VariantKey {
            pos: 10,
            ref_allele: "CAC".to_string(),
            alt_allele: "C".to_string(),
        };
        let c1 = canonical_edit(&seq, &del_left).unwrap();
        let c2 = canonical_edit(&seq, &del_mid).unwrap();
        let c3 = canonical_edit(&seq, &del_right).unwrap();
        assert_eq!(c1, (1, 3, Vec::new()));
        assert_eq!(c1, c2);
        assert_eq!(c1, c3);

        // Shifted 2bp insertions (AC vs CA at odd/even offset) must rotate to the same canonical edit.
        let ins_left = VariantKey {
            pos: 0,
            ref_allele: "G".to_string(),
            alt_allele: "GAC".to_string(),
        };
        let ins_odd = VariantKey {
            pos: 3,
            ref_allele: "A".to_string(),
            alt_allele: "ACA".to_string(),
        };
        let ins_right = VariantKey {
            pos: 12,
            ref_allele: "C".to_string(),
            alt_allele: "CAC".to_string(),
        };
        let i1 = canonical_edit(&seq, &ins_left).unwrap();
        let i2 = canonical_edit(&seq, &ins_odd).unwrap();
        let i3 = canonical_edit(&seq, &ins_right).unwrap();
        assert_eq!(i1, (1, 1, b"AC".to_vec()));
        assert_eq!(i1, i2);
        assert_eq!(i1, i3);

        // 1bp vs 2bp deletion in homopolymer must have distinct canonical edits.
        let t_del1 = VariantKey {
            pos: 12,
            ref_allele: "CT".to_string(),
            alt_allele: "C".to_string(),
        };
        let t_del1_right = VariantKey {
            pos: 21,
            ref_allele: "TT".to_string(),
            alt_allele: "T".to_string(),
        };
        let t_del2 = VariantKey {
            pos: 12,
            ref_allele: "CTT".to_string(),
            alt_allele: "C".to_string(),
        };
        assert_eq!(
            canonical_edit(&seq, &t_del1),
            canonical_edit(&seq, &t_del1_right)
        );
        assert_ne!(canonical_edit(&seq, &t_del1), canonical_edit(&seq, &t_del2));

        // REF mismatch returns None.
        let bad_ref = VariantKey {
            pos: 12,
            ref_allele: "GT".to_string(),
            alt_allele: "G".to_string(),
        };
        assert_eq!(canonical_edit(&seq, &bad_ref), None);
    }

    #[test]
    fn test_context_groups_are_atomic_and_ploidy_checked() {
        // 1) Atomic group pull-in: 0-based 10..19 = CCCAAAAAA, 19 = G.
        //    Group matches 12:CA>C (A) <-> 17:AA>A (B). Candidates at [11, 13) only touch
        //    12:CA>C, so both members must be pulled in together rather than only A's half.
        let seq1 = load_chr1(&format!(
            "{}CCCAAAAAAG{}",
            "ACGT".repeat(2) + "AC",
            "TC".repeat(10)
        ));
        let ctx1 = HapContext {
            a: vec![],
            b: vec![],
            groups: vec![HapContextGroup {
                a: vec![hv(100, 12, "CA", "C", GenotypeClass::Het)],
                b: vec![hv(200, 17, "AA", "A", GenotypeClass::Het)],
            }],
        };
        let a1 = vec![
            hv(0, 11, "C", "T", GenotypeClass::Het),
            hv(1, 12, "C", "T", GenotypeClass::Het),
        ];
        let b1 = vec![hv(10, 11, "CC", "TT", GenotypeClass::HomAlt)];
        let mut s1 = HaplotypeSummary::default();
        let m1 = reconcile_contig(
            "chr1",
            Some(&seq1),
            &a1,
            &b1,
            &ctx1,
            MatchMode::Allele,
            &mut s1,
        );
        assert_eq!(m1.len(), 1);
        assert_eq!(
            (m1[0].a_ids.clone(), m1[0].b_ids.clone()),
            (vec![0, 1], vec![10])
        );

        // 2) Diploid-only prior-pass group (compound het) sits inside a MatchMode::Allele cluster
        //    window: it cannot be squashed onto ploidy 1 without diverging, so it must be omitted
        //    rather than killing an unrelated allele-level match in the same window.
        let seq2 = load_chr1(&"ACGT".repeat(15));
        let ctx2 = HapContext {
            a: vec![],
            b: vec![],
            groups: vec![HapContextGroup {
                a: vec![
                    hv(100, 20, "A", "G", GenotypeClass::HomAlt),
                    hv(101, 21, "C", "T", GenotypeClass::Het),
                ],
                b: vec![
                    hv(200, 20, "A", "G", GenotypeClass::Het),
                    hv(201, 20, "AC", "GT", GenotypeClass::Het),
                ],
            }],
        };
        let a2 = vec![
            hv(0, 12, "A", "G", GenotypeClass::Het),
            hv(1, 13, "C", "T", GenotypeClass::Het),
            hv(2, 32, "A", "C", GenotypeClass::Het), // chains window across pos 20..22
        ];
        let b2 = vec![hv(10, 12, "AC", "GT", GenotypeClass::HomAlt)];
        let mut s2 = HaplotypeSummary::default();
        let m2 = reconcile_contig(
            "chr1",
            Some(&seq2),
            &a2,
            &b2,
            &ctx2,
            MatchMode::Allele,
            &mut s2,
        );
        assert_eq!(m2.len(), 1);
        assert_eq!(
            (m2[0].a_ids.clone(), m2[0].b_ids.clone()),
            (vec![0, 1], vec![10])
        );

        // 3) Fixpoint window widening: candidates at [10, 12) touch group [11, 15) (11:CA>C vs
        //    13:GA>G), which only agrees once paired context 13:G>A is also pulled in.
        let seq3 = load_chr1(&format!(
            "{}CCAGA{}",
            "ACGT".repeat(2) + "AC",
            "TC".repeat(10)
        ));
        let ctx3 = HapContext {
            a: vec![hv_shared(100, 0, 13, "G", "A", GenotypeClass::HomAlt)],
            b: vec![hv_shared(200, 0, 13, "G", "A", GenotypeClass::HomAlt)],
            groups: vec![HapContextGroup {
                a: vec![hv(101, 11, "CA", "C", GenotypeClass::HomAlt)],
                b: vec![hv(201, 13, "GA", "G", GenotypeClass::HomAlt)],
            }],
        };
        let a3 = vec![
            hv(0, 10, "C", "T", GenotypeClass::Het),
            hv(1, 11, "C", "T", GenotypeClass::Het),
        ];
        let b3 = vec![hv(10, 10, "CC", "TT", GenotypeClass::HomAlt)];
        let mut s3 = HaplotypeSummary::default();
        let m3 = reconcile_contig(
            "chr1",
            Some(&seq3),
            &a3,
            &b3,
            &ctx3,
            MatchMode::Allele,
            &mut s3,
        );
        assert_eq!(m3.len(), 1);
        assert_eq!(
            (m3[0].a_ids.clone(), m3[0].b_ids.clone()),
            (vec![0, 1], vec![10])
        );
    }
}
