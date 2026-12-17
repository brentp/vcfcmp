//! Indel repeat-sliding and canonicalization utilities.
//!
//! Pure insertions and deletions inside tandem repeats or homopolymers can be placed at multiple
//! coordinates while producing the exact same mutated haplotype. These helpers compute the
//! maximal slide interval and the canonical (maximally left-shifted) edit for a variant against a
//! reference sequence.

/// Maximum distance (bp) an indel is slid in each direction when measuring its repeat context.
const MAX_SLIDE_BP: u64 = 16_384;

/// Returns `true` if `alt` is a VCF symbolic allele (`*`, `<DEL>`, breakend `[` / `]`).
pub fn is_symbolic(alt: &[u8]) -> bool {
    alt == b"*" || alt.starts_with(b"<") || alt.contains(&b'[') || alt.contains(&b']')
}

/// Parsimoniously trim a variant allele pair (right-trim common suffix, then left-trim common
/// prefix while keeping at least 1 base in both alleles, ASCII case-insensitive).
///
/// Preserves the 1-base anchor for pure insertions/deletions and leaves symbolic or empty alleles
/// untouched. Useful when splitting multiallelic VCF records so padded alleles (e.g. `ATG>AG`)
/// normalize to minimal VCF form (`AT>A`) and pair as exact matches.
pub fn trim<'a>(mut pos: u64, ref_allele: &'a [u8], alt_allele: &'a [u8]) -> (u64, &'a [u8], &'a [u8]) {
    if is_symbolic(alt_allele) || ref_allele.is_empty() || alt_allele.is_empty() {
        return (pos, ref_allele, alt_allele);
    }
    let mut r_start = 0usize;
    let mut r_end = ref_allele.len();
    let mut a_start = 0usize;
    let mut a_end = alt_allele.len();

    while (r_end - r_start) > 1
        && (a_end - a_start) > 1
        && ref_allele[r_end - 1].eq_ignore_ascii_case(&alt_allele[a_end - 1])
    {
        r_end -= 1;
        a_end -= 1;
    }
    while (r_end - r_start) > 1
        && (a_end - a_start) > 1
        && ref_allele[r_start].eq_ignore_ascii_case(&alt_allele[a_start])
    {
        r_start += 1;
        a_start += 1;
        pos += 1;
    }

    (pos, &ref_allele[r_start..r_end], &alt_allele[a_start..a_end])
}

/// 0-based half-open reference span `[start, end)` of a variant.
pub(crate) fn variant_span(pos: u64, ref_allele: &[u8]) -> (u64, u64) {
    let len = ref_allele.len().max(1) as u64;
    (pos, pos + len)
}

/// Minimal 0-based edit `(start, end, replacement)` after stripping matching prefix/suffix anchor
/// bases (ASCII case-insensitive). Pure insertions have `start == end`; symbolic or empty alleles
/// fall back to `variant_span` with an empty replacement.
pub(crate) fn minimal_edit(pos: u64, ref_allele: &[u8], alt_allele: &[u8]) -> (u64, u64, Vec<u8>) {
    if is_symbolic(alt_allele) || ref_allele.is_empty() || alt_allele.is_empty() {
        let (s, e) = variant_span(pos, ref_allele);
        return (s, e, Vec::new());
    }
    let (mut rs, mut re) = (0usize, ref_allele.len());
    let (mut as_, mut ae) = (0usize, alt_allele.len());
    while rs < re && as_ < ae && ref_allele[rs].eq_ignore_ascii_case(&alt_allele[as_]) {
        rs += 1;
        as_ += 1;
    }
    while rs < re && as_ < ae && ref_allele[re - 1].eq_ignore_ascii_case(&alt_allele[ae - 1]) {
        re -= 1;
        ae -= 1;
    }
    let repl = alt_allele[as_..ae]
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    (pos + rs as u64, pos + re as u64, repl)
}

/// `(e_start, e_end, repl)` of a variant's minimal edit if it is a pure insertion or deletion.
fn pure_indel_edit(pos: u64, ref_allele: &[u8], alt_allele: &[u8]) -> Option<(u64, u64, Vec<u8>)> {
    if is_symbolic(alt_allele) || ref_allele.is_empty() || alt_allele.is_empty() {
        return None;
    }
    let (s, e, repl) = minimal_edit(pos, ref_allele, alt_allele);
    let is_del = repl.is_empty() && e > s;
    let is_ins = s == e && !repl.is_empty();
    (is_del || is_ins).then_some((s, e, repl))
}

/// Slide a pure deletion or pure insertion across identical repeat context in `seq`.
/// Returns `(lo, hi, ref_matches)` where `[lo, hi)` is the full slide interval and `ref_matches`
/// indicates whether `ref_allele` matched the reference (ASCII case-insensitive). `None` if out of
/// bounds.
fn slide_indel(
    seq: &[u8],
    pos: u64,
    ref_allele: &[u8],
    e_start: u64,
    e_end: u64,
    repl: &[u8],
) -> Option<(u64, u64, bool)> {
    let seq_len = seq.len() as u64;
    let (key_s, key_e) = variant_span(pos, ref_allele);
    if key_e > seq_len || e_end > seq_len {
        return None;
    }
    let ref_ok = seq[key_s as usize..key_e as usize].eq_ignore_ascii_case(ref_allele);
    let at = |p: u64| seq[p as usize].to_ascii_uppercase();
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

/// Unpadded 0-based reference interval `[lo, hi)` a pure indel can slide across without changing
/// the haplotype it produces.
///
/// Returns `None` for non-pure-indels (SNPs, MNVs, complex indels, symbolic alleles) or
/// out-of-bounds coordinates.
pub fn repeat_span(seq: &[u8], pos: u64, ref_allele: &[u8], alt_allele: &[u8]) -> Option<(u64, u64)> {
    let (e_start, e_end, repl) = pure_indel_edit(pos, ref_allele, alt_allele)?;
    let (lo, hi, _) = slide_indel(seq, pos, ref_allele, e_start, e_end, &repl)?;
    Some((lo, hi))
}

/// 0-based reference interval an indel can slide across without changing the haplotype it
/// produces, padded by one anchor base on each side. Non-indels return their own reference span.
///
/// Clustering on this interval keeps differently placed copies of the same indel in a long repeat
/// in one cluster, however far apart they are.
pub fn flex_span(seq: &[u8], pos: u64, ref_allele: &[u8], alt_allele: &[u8]) -> (u64, u64) {
    let span = variant_span(pos, ref_allele);
    match repeat_span(seq, pos, ref_allele, alt_allele) {
        Some((lo, hi)) => (
            lo.saturating_sub(1).min(span.0),
            (hi + 1).min(seq.len() as u64).max(span.1),
        ),
        None => span,
    }
}

/// Canonical (maximally left-shifted) minimal edit `(start, end, replacement)` for a pure indel,
/// with uppercased replacement bases.
///
/// Two pure indels produce the exact same mutated haplotype on `seq` iff they share this key.
/// Returns `None` for non-pure-indels, out-of-bounds coordinates, or when `ref_allele` disagrees
/// with `seq`.
pub fn canonical_edit(
    seq: &[u8],
    pos: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> Option<(u64, u64, Vec<u8>)> {
    let (e_start, e_end, mut repl) = pure_indel_edit(pos, ref_allele, alt_allele)?;
    let (lo, _, ref_ok) = slide_indel(seq, pos, ref_allele, e_start, e_end, &repl)?;
    if !ref_ok {
        return None;
    }
    if repl.is_empty() {
        Some((lo, lo + (e_end - e_start), Vec::new()))
    } else {
        let n = repl.len();
        repl.rotate_right(((e_start - lo) as usize) % n);
        Some((lo, lo, repl))
    }
}
