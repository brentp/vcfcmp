//! On-the-fly calculation of distance from variants to the nearest reference homopolymer.
//!
//! A homopolymer is a contiguous run of identical canonical DNA bases (`A`, `C`, `G`, `T`,
//! case-insensitive) of length `>= min_len` (default `5`). Non-canonical bases such as `N` are
//! never counted as homopolymers.
//!
//! Distance semantics (using minimal edit coordinates after stripping matching VCF anchor bases):
//! - Base-occupying edits (`[e_start, e_end)`): `0` if overlapping any homopolymer `[h_start, h_end)`,
//!   else `h_start - e_end + 1` (left) or `e_start - h_end + 1` (right), so `1` means immediately adjacent.
//! - Pure insertions (cut point `p = e_start == e_end` between base `p - 1` and base `p`):
//!   `0` if `h_start <= p <= h_end`, else `h_start - p` (left) or `p - h_end` (right).

use crate::compare::DiscordantVariant;
use crate::variant::VariantKey;

/// Default minimum run length (bp) for a reference homopolymer.
pub const DEFAULT_HOMOPOLYMER_MIN_LEN: u64 = 5;

/// Maximum distance (bp) searched on each side of a variant before reporting `None` (`.`).
pub const MAX_HOMOPOLYMER_SEARCH_BP: u64 = 50_000;

/// Populate `dist_to_homopolymer` on the emitted discordant variants of one contig, given the
/// contig's full uppercased reference sequence.
pub fn annotate_homopolymer_distance(
    variants: &mut [DiscordantVariant],
    seq: &[u8],
    min_len: u64,
    include_filtered: bool,
) {
    for v in variants
        .iter_mut()
        .filter(|v| v.category.should_annotate_discordant(include_filtered))
    {
        v.dist_to_homopolymer = distance_to_homopolymer(seq, &v.key, min_len);
    }
}

/// Distance from `key`'s minimal edit to the nearest homopolymer of length `>= min_len` in the
/// uppercased contig sequence `seq` (see module docs for semantics).
fn distance_to_homopolymer(seq: &[u8], key: &VariantKey, min_len: u64) -> Option<u64> {
    let (e_start, e_end, _) = key.minimal_edit();
    if seq.is_empty() || e_end > seq.len() as u64 {
        return None;
    }
    search_in_slice(
        seq,
        e_start,
        e_end,
        min_len.max(2) as usize,
        MAX_HOMOPOLYMER_SEARCH_BP,
    )
}

#[inline]
fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Maximal canonical homopolymer run `[start, end)` containing `idx` (or `(idx, idx)` if non-ACGT).
fn run_bounds(seq: &[u8], idx: usize) -> (usize, usize) {
    let b = seq[idx];
    if !is_acgt(b) {
        return (idx, idx);
    }
    let mut s = idx;
    while s > 0 && seq[s - 1] == b {
        s -= 1;
    }
    let mut e = idx + 1;
    while e < seq.len() && seq[e] == b {
        e += 1;
    }
    (s, e)
}

/// Search uppercase contig sequence `seq` for the nearest
/// homopolymer of length `>= min_len` within `max_dist` of `[e_start, e_end)`.
fn search_in_slice(
    seq: &[u8],
    e_start: u64,
    e_end: u64,
    min_len: usize,
    max_dist: u64,
) -> Option<u64> {
    let lo = e_start as usize;
    let hi = e_end as usize;
    let is_ins = lo == hi;
    let adj = u64::from(!is_ins);

    // 1. Distance 0: overlapping (or, for pure insertions, touching) any homopolymer.
    if is_ins {
        for idx in [lo.checked_sub(1), (lo < seq.len()).then_some(lo)]
            .into_iter()
            .flatten()
        {
            let (s, e) = run_bounds(seq, idx);
            if e - s >= min_len {
                return Some(0);
            }
        }
    } else {
        let mut i = lo;
        while i < hi {
            let (s, e) = run_bounds(seq, i);
            if e - s >= min_len {
                return Some(0);
            }
            i = e.max(i + 1);
        }
    }

    // 2. Scan left from `lo`.
    let mut left = None;
    let mut i = lo;
    while i > 0 {
        let d = e_start - i as u64 + adj;
        if d > max_dist {
            break;
        }
        let b = seq[i - 1];
        if !is_acgt(b) {
            i -= 1;
            continue;
        }
        let mut s = i - 1;
        while s > 0 && seq[s - 1] == b {
            s -= 1;
        }
        if i - s >= min_len {
            left = Some(d);
            break;
        }
        i = s;
    }

    if left == Some(1) {
        return left;
    }

    // 3. Scan right from `hi`, stopping as soon as we can no longer beat `left`.
    let limit = left.map_or(max_dist, |l| (l - 1).min(max_dist));
    let mut i = hi;
    while i < seq.len() {
        let d = i as u64 - e_end + adj;
        if d > limit {
            break;
        }
        let b = seq[i];
        if !is_acgt(b) {
            i += 1;
            continue;
        }
        let mut e = i + 1;
        while e < seq.len() && seq[e] == b {
            e += 1;
        }
        if e - i >= min_len {
            return Some(d);
        }
        i = e;
    }

    left
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vk(pos: u64, r: &str, a: &str) -> VariantKey {
        VariantKey {
            pos,
            ref_allele: r.to_string(),
            alt_allele: a.to_string(),
        }
    }

    fn dist_on_seq(seq: &str, key: &VariantKey, min_len: u64) -> Option<u64> {
        distance_to_homopolymer(seq.to_ascii_uppercase().as_bytes(), key, min_len)
    }

    #[test]
    fn test_snp_distances_inside_adjacent_and_flanking() {
        // 0..4: ACGT, 4..9: AAAAA (len 5), 9..13: CGTA
        let seq = "ACGTAAAAACGTA";
        for p in 4..9 {
            assert_eq!(dist_on_seq(seq, &vk(p, "A", "G"), 5), Some(0));
        }
        assert_eq!(dist_on_seq(seq, &vk(3, "T", "G"), 5), Some(1));
        assert_eq!(dist_on_seq(seq, &vk(9, "C", "G"), 5), Some(1));
        assert_eq!(dist_on_seq(seq, &vk(2, "G", "C"), 5), Some(2));
        assert_eq!(dist_on_seq(seq, &vk(10, "G", "C"), 5), Some(2));
        assert_eq!(dist_on_seq(seq, &vk(0, "A", "C"), 5), Some(4));
        assert_eq!(dist_on_seq(seq, &vk(5, "A", "G"), 6), None);
    }

    #[test]
    fn test_deletions_and_insertions_anchor_semantics() {
        // 0..5: CCCCC (HP), 5..9: GTAC, 9..14: AAAAA (HP), 14..18: GTAC
        let seq = "CCCCCGTACAAAAAGTAC";
        // Anchor C is in CCCCC, but deleted base G at 5 is 1 bp right of CCCCC.
        assert_eq!(dist_on_seq(seq, &vk(4, "CG", "C"), 5), Some(1));
        // Deleted base A at 9 is inside AAAAA -> 0.
        assert_eq!(dist_on_seq(seq, &vk(8, "CA", "C"), 5), Some(0));
        // Pure insertions at start/end of AAAAA and right after CCCCC -> 0.
        assert_eq!(dist_on_seq(seq, &vk(8, "C", "CA"), 5), Some(0));
        assert_eq!(dist_on_seq(seq, &vk(13, "A", "AA"), 5), Some(0));
        assert_eq!(dist_on_seq(seq, &vk(4, "C", "CT"), 5), Some(0));
        // Pure insertions strictly between the two homopolymers.
        assert_eq!(dist_on_seq(seq, &vk(6, "T", "TG"), 5), Some(2));
        assert_eq!(dist_on_seq(seq, &vk(7, "A", "AG"), 5), Some(1));
        // Multi-base deletion spanning AAAAA -> 0.
        assert_eq!(dist_on_seq(seq, &vk(6, "TACAAAAAG", "T"), 5), Some(0));
    }

    #[test]
    fn test_n_runs_and_lowercase_bases() {
        let seq = "NNNNNNNNNNacgtaaaaa";
        assert_eq!(dist_on_seq(seq, &vk(2, "N", "A"), 5), Some(12));
        assert_eq!(dist_on_seq(seq, &vk(15, "A", "G"), 5), Some(0));
    }

    #[test]
    fn test_distant_homopolymers_and_search_limit() {
        let mut bytes = b"ACGT".repeat(20_000); // 80,000 bp, no homopolymers
        bytes[12_000..12_005].copy_from_slice(b"CCCCC");
        bytes[75_000..75_005].copy_from_slice(b"GGGGG");
        // 12000 - 2001 + 1 = 10000
        assert_eq!(
            distance_to_homopolymer(&bytes, &vk(2_000, "A", "G"), 5),
            Some(10_000)
        );
        // 75000 - 70001 + 1 = 5000
        assert_eq!(
            distance_to_homopolymer(&bytes, &vk(70_000, "A", "G"), 5),
            Some(5_000)
        );
        // Nearest homopolymer is > MAX_HOMOPOLYMER_SEARCH_BP away on both sides.
        let mut far = b"ACGT".repeat(40_000);
        far[0..5].copy_from_slice(b"TTTTT");
        assert_eq!(
            distance_to_homopolymer(&far, &vk(80_000, "A", "G"), 5),
            None
        );
    }
}
