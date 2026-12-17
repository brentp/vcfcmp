use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use rust_lapper::{Interval, Lapper};

use crate::repeat::{is_symbolic, minimal_edit, variant_span};
use crate::{ClusterOutcome, Context, ContextGroup, Genotype, Match, MatchMode, SkipReason, Variant};

/// Minimal edit representation after stripping matching anchor prefix/suffix bases.
///
/// `pos` is the variant's (normalized) 0-based position. Two indels at the same position are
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
    /// Original index into the caller's `a` or `b` slice (unused for context variants).
    orig_idx: usize,
    shared_id: Option<usize>,
    gt: Genotype,
    /// Deterministic sort key `(pos, upper_ref, upper_alt)`.
    sort_key: (u64, Vec<u8>, Vec<u8>),
    edit: Edit,
    /// `false` for variants that may never be part of a match (symbolic alleles; `Other`
    /// genotypes in genotype mode). They are simply treated as excluded.
    includable: bool,
    /// A [`Context`] variant: applied whenever it fits, never reported or counted.
    context: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum CtxEntry {
    A(usize),
    B(usize),
    Group(usize),
}

/// Interval index over [`Context`] spans for per-cluster lookups.
pub(crate) struct ContextIndex {
    lapper: Lapper<u64, CtxEntry>,
}

impl ContextIndex {
    pub(crate) fn build(ctx: &Context<'_>) -> Self {
        let mut ivs: Vec<Interval<u64, CtxEntry>> =
            Vec::with_capacity(ctx.a.len() + ctx.b.len() + ctx.groups.len());
        for (i, v) in ctx.a.iter().enumerate() {
            let (start, stop) = variant_span(v.pos, v.ref_allele);
            ivs.push(Interval {
                start,
                stop,
                val: CtxEntry::A(i),
            });
        }
        for (i, v) in ctx.b.iter().enumerate() {
            let (start, stop) = variant_span(v.pos, v.ref_allele);
            ivs.push(Interval {
                start,
                stop,
                val: CtxEntry::B(i),
            });
        }
        for (gi, g) in ctx.groups.iter().enumerate() {
            let (start, stop) = g
                .a
                .iter()
                .chain(&g.b)
                .map(|v| variant_span(v.pos, v.ref_allele))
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
    pub(crate) fn widen(&self, mut start: u64, mut end: u64, max_len: u64) -> Option<(u64, u64)> {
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
    pub(crate) fn overlapping<'a>(
        &self,
        ctx: &Context<'a>,
        start: u64,
        end: u64,
    ) -> (Vec<Variant<'a>>, Vec<Variant<'a>>, Vec<ContextGroup<'a>>) {
        let mut hits: Vec<CtxEntry> = self.lapper.find(start, end).map(|iv| iv.val).collect();
        hits.sort_unstable();
        let mut a = Vec::new();
        let mut b = Vec::new();
        let mut groups = Vec::new();
        for entry in hits {
            match entry {
                CtxEntry::A(i) => a.push(ctx.a[i]),
                CtxEntry::B(i) => b.push(ctx.b[i]),
                CtxEntry::Group(gi) => groups.push(ctx.groups[gi].clone()),
            }
        }
        (a, b, groups)
    }
}

/// Parameters controlling single-cluster evaluation.
pub(crate) struct ClusterParams {
    pub(crate) mode: MatchMode,
    pub(crate) max_states: usize,
    pub(crate) max_side_variants: usize,
    pub(crate) max_alternatives: usize,
}

/// Cluster matching with per-side context variants (see [`Context`]); every candidate and context
/// variant must lie within `[ref_start, ref_start + ref_seq.len())`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn reconcile_cluster_outcome(
    a_vars: &[(usize, Variant<'_>)],
    b_vars: &[(usize, Variant<'_>)],
    ctx_a: &[Variant<'_>],
    ctx_b: &[Variant<'_>],
    ctx_groups: &[ContextGroup<'_>],
    ref_start: u64,
    ref_seq: &[u8],
    params: &ClusterParams,
) -> ClusterOutcome {
    if a_vars.is_empty() || b_vars.is_empty() {
        return ClusterOutcome::NoMatch;
    }
    if a_vars.len() > params.max_side_variants || b_vars.len() > params.max_side_variants {
        return ClusterOutcome::Skipped(SkipReason::TooLarge);
    }

    let ref_upper: Cow<'_, [u8]> = if ref_seq.iter().any(u8::is_ascii_lowercase) {
        Cow::Owned(ref_seq.to_ascii_uppercase())
    } else {
        Cow::Borrowed(ref_seq)
    };
    let ref_seq = ref_upper.as_ref();

    let prep_a = match prepare_side(a_vars, ref_start, ref_seq, params.mode) {
        Ok(p) => p,
        Err(reason) => return ClusterOutcome::Skipped(reason),
    };
    let prep_b = match prepare_side(b_vars, ref_start, ref_seq, params.mode) {
        Ok(p) => p,
        Err(reason) => return ClusterOutcome::Skipped(reason),
    };
    let (mut prep_a, mut prep_b) = (prep_a, prep_b);
    if !prep_a.iter().any(|p| p.includable) || !prep_b.iter().any(|p| p.includable) {
        return ClusterOutcome::NoMatch;
    }

    // Ploidy follows the candidates, as without context (a context variant the cluster's ploidy
    // cannot place is simply not applied).
    let ploidy = match params.mode {
        MatchMode::Allele => 1,
        MatchMode::Genotype => {
            let diploid = prep_a
                .iter()
                .chain(prep_b.iter())
                .any(|pv| pv.includable && matches!(pv.gt, Genotype::Het | Genotype::HomAlt));
            if diploid { 2 } else { 1 }
        }
    };
    let mut ctx_prep_a = prepare_context(ctx_a, ref_start, ref_seq, params.mode);
    let mut ctx_prep_b = prepare_context(ctx_b, ref_start, ref_seq, params.mode);
    // Only include a prior-pass group when its A and B sides agree under this cluster's ploidy
    // and paired context (e.g. a diploid-only trans match from an earlier pass cannot be squashed
    // onto ploidy 1 without diverging and killing every candidate path).
    for g in ctx_groups {
        let (na, nb) = (ctx_prep_a.len(), ctx_prep_b.len());
        ctx_prep_a.extend(prepare_context(&g.a, ref_start, ref_seq, params.mode));
        ctx_prep_b.extend(prepare_context(&g.b, ref_start, ref_seq, params.mode));
        let check = JointSearch {
            prep_a: &ctx_prep_a,
            prep_b: &ctx_prep_b,
            ploidy,
            ref_start,
            ref_seq,
            max_alternatives: 0,
        };
        if !check.has_synced_path(&build_items(&ctx_prep_a, &ctx_prep_b), params.max_states) {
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
        max_alternatives: params.max_alternatives,
    };
    match search.run(&items, params.max_states) {
        Err(TooManyStates) => ClusterOutcome::Skipped(SkipReason::TooLarge),
        Ok(None) => ClusterOutcome::NoMatch,
        Ok(Some(m)) => ClusterOutcome::Matched(m),
    }
}

/// Returns `Err(OutOfBounds)` if any variant lies outside `[ref_start, ref_start + ref_seq.len())`,
/// or `Err(RefMismatch)` if any non-symbolic variant's REF does not match the reference sequence.
fn prepare_side(
    vars: &[(usize, Variant<'_>)],
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
) -> Result<Vec<PreparedVar>, SkipReason> {
    vars.iter()
        .map(|&(orig_idx, v)| prepare_one(orig_idx, v, ref_start, ref_seq, mode, false))
        .collect()
}

/// Prepare context variants; out-of-bounds entries are dropped and REF mismatches are kept as
/// non-includable (they must not make the whole cluster unevaluable).
fn prepare_context(
    vars: &[Variant<'_>],
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
) -> Vec<PreparedVar> {
    vars.iter()
        .filter_map(|&v| match prepare_one(0, v, ref_start, ref_seq, mode, true) {
            Ok(pv) => Some(pv),
            Err(SkipReason::OutOfBounds) => None,
            Err(SkipReason::RefMismatch | SkipReason::TooLarge) => {
                let (start, end, repl) = minimal_edit(v.pos, v.ref_allele, v.alt_allele);
                Some(PreparedVar {
                    orig_idx: 0,
                    shared_id: v.shared_id,
                    gt: v.gt,
                    sort_key: (
                        v.pos,
                        v.ref_allele.to_ascii_uppercase(),
                        v.alt_allele.to_ascii_uppercase(),
                    ),
                    edit: Edit {
                        pos: v.pos,
                        start,
                        end,
                        repl,
                    },
                    includable: false,
                    context: true,
                })
            }
        })
        .collect()
}

fn prepare_one(
    orig_idx: usize,
    v: Variant<'_>,
    ref_start: u64,
    ref_seq: &[u8],
    mode: MatchMode,
    context: bool,
) -> Result<PreparedVar, SkipReason> {
    let ref_end = ref_start + ref_seq.len() as u64;
    let symbolic = is_symbolic(v.alt_allele);
    let gt_ok = match mode {
        MatchMode::Allele => true,
        MatchMode::Genotype => !matches!(v.gt, Genotype::Other),
    };
    let (s, e) = variant_span(v.pos, v.ref_allele);
    if s < ref_start || e > ref_end {
        return Err(SkipReason::OutOfBounds);
    }
    if !symbolic {
        let expected_ref = &ref_seq[(s - ref_start) as usize..(e - ref_start) as usize];
        if !expected_ref.eq_ignore_ascii_case(v.ref_allele) {
            return Err(SkipReason::RefMismatch);
        }
    }
    let (start, end, repl) = minimal_edit(v.pos, v.ref_allele, v.alt_allele);
    Ok(PreparedVar {
        orig_idx,
        shared_id: v.shared_id,
        gt: v.gt,
        sort_key: (
            v.pos,
            v.ref_allele.to_ascii_uppercase(),
            v.alt_allele.to_ascii_uppercase(),
        ),
        edit: Edit {
            pos: v.pos,
            start,
            end,
            repl,
        },
        includable: !symbolic && gt_ok,
        context,
    })
}

/// One step of the joint search: a variant from A, from B, or a shared locus present on both
/// (which must be included on both sides or on neither).
/// A context item (`mandatory`) is applied whenever its edit fits.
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
        if let Some(sid) = pv.shared_id {
            b_shared.insert((pv.context, sid), j);
        }
    }
    let mut paired_b: HashSet<usize> = HashSet::new();
    let mut items = Vec::with_capacity(prep_a.len() + prep_b.len());
    for (i, pv) in prep_a.iter().enumerate() {
        let b = pv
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
    let key_of = |it: &Item| -> (u64, u64, u8, (u64, Vec<u8>, Vec<u8>)) {
        let (side, key) = match (it.a, it.b) {
            (Some(i), _) => (0u8, prep_a[i].sort_key.clone()),
            (None, Some(j)) => (1u8, prep_b[j].sort_key.clone()),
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
    hash: u64,
    parent: Option<Rc<Choice>>,
}

fn push_choice(parent: Option<Rc<Choice>>, side_a: bool, idx: usize) -> Option<Rc<Choice>> {
    let prev_hash = parent.as_ref().map_or(0xcbf29ce484222325u64, |p| p.hash);
    let tag = ((idx as u64) << 1) | u64::from(side_a);
    let hash = (prev_hash ^ tag).wrapping_mul(0x100000001b3);
    Some(Rc::new(Choice {
        side_a,
        idx,
        hash,
        parent,
    }))
}

fn same_chain(mut a: Option<&Rc<Choice>>, mut b: Option<&Rc<Choice>>) -> bool {
    loop {
        match (a, b) {
            (None, None) => return true,
            (Some(ca), Some(cb)) => {
                if Rc::ptr_eq(ca, cb) {
                    return true;
                }
                if ca.hash != cb.hash || ca.side_a != cb.side_a || ca.idx != cb.idx {
                    return false;
                }
                a = ca.parent.as_ref();
                b = cb.parent.as_ref();
            }
            _ => return false,
        }
    }
}

#[derive(Debug, Clone)]
struct StateVal {
    na: u32,
    nb: u32,
    best: Option<Rc<Choice>>,
    /// Distinct tied variant subsets with the exact same `(na, nb)`, up to `max_alternatives`.
    alts: Vec<Option<Rc<Choice>>>,
    /// `true` if more than one distinct variant subset reached this state with the optimal score.
    tied: bool,
}

impl StateVal {
    fn score(&self) -> (u32, u32) {
        (self.na + self.nb, self.na)
    }

    fn extend(&mut self, side_a: bool, idx: usize) {
        if side_a {
            self.na += 1;
        } else {
            self.nb += 1;
        }
        let prev = self.best.take();
        self.best = push_choice(prev, side_a, idx);
        for alt in &mut self.alts {
            let p = alt.take();
            *alt = push_choice(p, side_a, idx);
        }
    }

    /// Merge another state with the exact same score `(na + nb, na)` into `self`, ignoring
    /// phasing-symmetry duplicates (identical variant subsets) and recording genuine ties.
    fn merge_equal(&mut self, other: StateVal, max_alternatives: usize) {
        self.tied |= other.tied;
        for chain in std::iter::once(other.best).chain(other.alts) {
            let dup = same_chain(self.best.as_ref(), chain.as_ref())
                || self
                    .alts
                    .iter()
                    .any(|e| same_chain(e.as_ref(), chain.as_ref()));
            if !dup {
                self.tied = true;
                if self.alts.len() < max_alternatives {
                    self.alts.push(chain);
                }
            }
        }
    }
}

struct TooManyStates;

struct JointSearch<'a> {
    prep_a: &'a [PreparedVar],
    prep_b: &'a [PreparedVar],
    ploidy: usize,
    ref_start: u64,
    ref_seq: &'a [u8],
    max_alternatives: usize,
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
        match pv.gt {
            Genotype::HomAlt => &[0b11],
            Genotype::Het => &[0b01, 0b10],
            Genotype::SiteOnly => &[0b01],
            // A haploid call inside a diploid cluster cannot match genotype-aware: placing it on
            // one haplotype would make it indistinguishable from a het. It is still matched in
            // `MatchMode::Allele`.
            Genotype::Haploid | Genotype::Other => &[],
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
    ) -> Result<Vec<(StateKey, StateVal)>, TooManyStates> {
        let mut layer: Vec<(StateKey, StateVal)> = vec![(
            self.initial(),
            StateVal {
                na: 0,
                nb: 0,
                best: None,
                alts: Vec::new(),
                tied: false,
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

        let max_alts = self.max_alternatives;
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
                        let existing = &mut next[pos].1;
                        match v.score().cmp(&existing.score()) {
                            std::cmp::Ordering::Greater => *existing = v,
                            std::cmp::Ordering::Equal => existing.merge_equal(v, max_alts),
                            std::cmp::Ordering::Less => {}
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
                                v.extend(true, item.a.expect("a item"));
                            }
                            if mb != 0 {
                                v.extend(false, item.b.expect("b item"));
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

    fn extract_indices(&self, mut node: Option<Rc<Choice>>) -> (Vec<usize>, Vec<usize>) {
        let mut a = Vec::new();
        let mut b = Vec::new();
        while let Some(c) = node {
            if c.side_a {
                a.push(self.prep_a[c.idx].orig_idx);
            } else {
                b.push(self.prep_b[c.idx].orig_idx);
            }
            node = c.parent.clone();
        }
        a.sort_unstable();
        b.sort_unstable();
        (a, b)
    }

    fn run(&self, items: &[Item], max_states: usize) -> Result<Option<Match>, TooManyStates> {
        let layer = self.run_layers(items, max_states)?;
        let mut best: Option<StateVal> = None;
        for val in self.final_synced(layer) {
            if val.na == 0 || val.nb == 0 {
                continue;
            }
            match &mut best {
                None => best = Some(val),
                Some(b) => match val.score().cmp(&b.score()) {
                    std::cmp::Ordering::Greater => *b = val,
                    std::cmp::Ordering::Equal => b.merge_equal(val, self.max_alternatives),
                    std::cmp::Ordering::Less => {}
                },
            }
        }

        let Some(best) = best else {
            return Ok(None);
        };
        let (a, b) = self.extract_indices(best.best);
        let alternatives = best
            .alts
            .into_iter()
            .map(|c| self.extract_indices(c))
            .collect();
        Ok(Some(Match {
            a,
            b,
            alternatives,
            tied: best.tied,
        }))
    }
}
