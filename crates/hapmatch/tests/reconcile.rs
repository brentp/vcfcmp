use hapmatch::repeat::canonical_edit;
use hapmatch::{ClusterOutcome, Context, ContextGroup, Genotype, Match, MatchMode, Matcher, SkipReason, Variant};

fn v<'a>(pos: u64, r: &'a [u8], a: &'a [u8], gt: Genotype) -> Variant<'a> {
    Variant::new(pos, r, a, gt)
}

fn gt_cluster(a: &[Variant<'_>], b: &[Variant<'_>], start: u64, seq: &[u8]) -> Option<Match> {
    match Matcher::new(MatchMode::Genotype).reconcile_cluster(start, seq, a, b) {
        ClusterOutcome::Matched(m) => Some(m),
        _ => None,
    }
}

fn allele_cluster(a: &[Variant<'_>], b: &[Variant<'_>], start: u64, seq: &[u8]) -> Option<Match> {
    match Matcher::new(MatchMode::Allele).reconcile_cluster(start, seq, a, b) {
        ClusterOutcome::Matched(m) => Some(m),
        _ => None,
    }
}

#[test]
fn two_snps_equal_mnv_het_and_hom() {
    let ref_seq = b"ACGTACGT";
    let a = [
        v(101, b"C", b"T", Genotype::Het),
        v(102, b"G", b"A", Genotype::Het),
    ];
    let b = [v(101, b"CG", b"TA", Genotype::Het)];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected match");
    assert_eq!(m.a, vec![0, 1]);
    assert_eq!(m.b, vec![0]);
    assert!(!m.is_tied());
    assert!(m.alternatives.is_empty());

    // Different zygosity (het SNPs vs hom MNV) must NOT match at genotype level...
    let b_hom = [v(101, b"CG", b"TA", Genotype::HomAlt)];
    assert_eq!(gt_cluster(&a, &b_hom, 100, ref_seq), None);
    // ...but does match at allele level (squashed ploidy).
    let m = allele_cluster(&a, &b_hom, 100, ref_seq).expect("allele-level match");
    assert_eq!(m.a, vec![0, 1]);
    assert_eq!(m.b, vec![0]);
    assert!(!m.is_tied());
}

#[test]
fn haploid_does_not_genotype_match_het_representation() {
    let ref_seq = b"ACGTACGT";
    let a = [v(101, b"CG", b"TA", Genotype::Haploid)];
    let b = [
        v(101, b"C", b"T", Genotype::Het),
        v(102, b"G", b"A", Genotype::Het),
    ];
    assert_eq!(gt_cluster(&a, &b, 100, ref_seq), None);
    let m = allele_cluster(&a, &b, 100, ref_seq).expect("allele-level match");
    assert_eq!((m.a, m.b), (vec![0], vec![0, 1]));

    let b_hap = [
        v(101, b"C", b"T", Genotype::Haploid),
        v(102, b"G", b"A", Genotype::Haploid),
    ];
    let m = gt_cluster(&a, &b_hap, 100, ref_seq).expect("haploid match");
    assert_eq!((m.a, m.b), (vec![0], vec![0, 1]));
}

#[test]
fn trans_hets_and_hom_het_do_not_match_cis_mnv() {
    let ref_seq = b"ACGTACGT";
    let a = [
        v(101, b"C", b"T", Genotype::HomAlt),
        v(102, b"G", b"A", Genotype::Het),
    ];
    let b = [v(101, b"CG", b"TA", Genotype::Het)];
    assert_eq!(gt_cluster(&a, &b, 100, ref_seq), None);
}

#[test]
fn subset_matching_ignores_nearby_fp() {
    let ref_seq = b"ACGTACGTAC";
    let a = [
        v(101, b"C", b"T", Genotype::Het),
        v(102, b"G", b"A", Genotype::Het),
        v(108, b"A", b"G", Genotype::Het),
    ];
    let b = [
        v(101, b"CG", b"TA", Genotype::Het),
        v(106, b"G", b"C", Genotype::Het),
    ];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected subset match");
    assert_eq!(m.a, vec![0, 1]);
    assert_eq!(m.b, vec![0]);
    assert!(!m.is_tied());
}

#[test]
fn snp_plus_indel_equals_complex_indel_same_anchor() {
    let ref_seq = b"ATGCTAGC";
    let a = [
        v(100, b"A", b"G", Genotype::HomAlt),
        v(100, b"A", b"ATT", Genotype::HomAlt),
    ];
    let b = [v(100, b"A", b"GTT", Genotype::HomAlt)];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected SNP+INS match");
    assert_eq!((m.a, m.b), (vec![0, 1], vec![0]));

    let a2 = [
        v(100, b"A", b"G", Genotype::Het),
        v(100, b"ATG", b"A", Genotype::Het),
    ];
    let b2 = [v(100, b"ATG", b"G", Genotype::Het)];
    let m2 = gt_cluster(&a2, &b2, 100, ref_seq).expect("expected SNP+DEL match");
    assert_eq!((m2.a, m2.b), (vec![0, 1], vec![0]));
}

#[test]
fn homopolymer_length_alleles_do_not_combine() {
    let ref_seq = b"CGAAAAAAAAAAATC";
    let plus1 = [v(101, b"G", b"GA", Genotype::Het)];
    let a = [
        v(101, b"G", b"GAA", Genotype::Het),
        v(101, b"GA", b"G", Genotype::Het),
    ];
    assert_eq!(allele_cluster(&a, &plus1, 100, ref_seq), None);
    assert_eq!(gt_cluster(&a, &plus1, 100, ref_seq), None);

    let a2 = [
        v(101, b"G", b"GAA", Genotype::Het),
        v(101, b"G", b"GA", Genotype::Het),
    ];
    let b2 = [v(105, b"A", b"AA", Genotype::Het)];
    let m2 = allele_cluster(&a2, &b2, 100, ref_seq).expect("+1 A matches +1 A");
    assert_eq!((m2.a, m2.b), (vec![1], vec![0]));
}

#[test]
fn shifted_homopolymer_indel_and_two_snps_vs_indel() {
    let ref_seq = b"CAAAAAAGTTTT";
    let a = [v(100, b"CA", b"C", Genotype::Het)];
    let b = [v(105, b"AA", b"A", Genotype::Het)];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected shifted indel match");
    assert_eq!((m.a, m.b), (vec![0], vec![0]));

    let ref2 = b"CATG";
    let a2 = [
        v(100, b"CA", b"C", Genotype::Het),
        v(102, b"T", b"TT", Genotype::Het),
    ];
    let b2 = [v(101, b"A", b"T", Genotype::Het)];
    let m2 = gt_cluster(&a2, &b2, 100, ref2).expect("expected DEL+INS == SNP");
    assert_eq!((m2.a, m2.b), (vec![0, 1], vec![0]));
}

#[test]
fn compound_gt_mismatch_reconciles_but_isolated_does_not() {
    let ref_seq = b"ACGT";
    let a = [
        v(100, b"A", b"G", Genotype::HomAlt).with_shared_id(99),
        v(101, b"C", b"T", Genotype::Het),
    ];
    let b = [
        v(100, b"A", b"G", Genotype::Het).with_shared_id(99),
        v(100, b"AC", b"GT", Genotype::Het),
    ];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected compound gt match");
    assert_eq!((m.a, m.b), (vec![0, 1], vec![0, 1]));

    let a_iso = [v(100, b"A", b"G", Genotype::Het).with_shared_id(99)];
    let b_iso = [v(100, b"A", b"G", Genotype::HomAlt).with_shared_id(99)];
    assert_eq!(gt_cluster(&a_iso, &b_iso, 100, ref_seq), None);
}

#[test]
fn trans_compound_het() {
    let ref_seq = b"ATGCA";
    let a = [
        v(100, b"A", b"G", Genotype::Het),
        v(100, b"ATG", b"A", Genotype::Het),
    ];
    let b = [
        v(100, b"ATG", b"GTG", Genotype::Het),
        v(100, b"ATG", b"A", Genotype::Het),
    ];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("expected trans match");
    assert!(!m.is_tied());
    assert_eq!((m.a, m.b), (vec![0, 1], vec![0, 1]));
}

#[test]
fn other_genotype_excluded_not_cluster_killing() {
    let ref_seq = b"ACGTACGTAC";
    let a = [
        v(101, b"C", b"T", Genotype::Het),
        v(102, b"G", b"A", Genotype::Het),
        v(107, b"T", b"C", Genotype::Other),
    ];
    let b = [v(101, b"CG", b"TA", Genotype::Het)];
    let m = gt_cluster(&a, &b, 100, ref_seq).expect("match despite Other gt");
    assert_eq!((m.a, m.b), (vec![0, 1], vec![0]));
}

#[test]
fn dense_cluster_is_tractable() {
    let ref_seq: Vec<u8> = b"AC".repeat(60);
    let mut a = Vec::new();
    let mut b = Vec::new();
    for k in 0..20u64 {
        let p = 100 + 4 * k;
        a.push(v(p, b"A", b"G", Genotype::Het));
        a.push(v(p + 1, b"C", b"T", Genotype::Het));
        b.push(v(p, b"AC", b"GT", Genotype::Het));
    }
    let m = gt_cluster(&a, &b, 100, &ref_seq).expect("dense cluster match");
    assert_eq!(m.a.len(), 40);
    assert_eq!(m.b.len(), 20);
    assert!(!m.is_tied());

    let indel_ref: Vec<u8> = b"GAAA".repeat(25);
    let mut ia = Vec::new();
    let mut ib = Vec::new();
    for k in 0..20u64 {
        let p = 100 + 4 * k;
        ia.push(v(p, b"GA", b"G", Genotype::Het));
        ib.push(v(p + 2, b"AA", b"A", Genotype::Het));
    }
    let im = gt_cluster(&ia, &ib, 100, &indel_ref).expect("dense indel cluster match");
    assert_eq!(im.a.len(), 20);
    assert_eq!(im.b.len(), 20);
    assert!(!im.is_tied());
}

#[test]
fn context_variants_change_haplotype_equivalence() {
    let seq = format!("{}CAAAAG{}", "ACGT".repeat(2) + "AC", "TC".repeat(20)).into_bytes();
    let shared_snp = |gt: Genotype| Context {
        a: vec![v(12, b"A", b"T", gt).with_shared_id(0)],
        b: vec![v(12, b"A", b"T", gt).with_shared_id(0)],
        groups: vec![],
    };
    let a = [v(10, b"CA", b"C", Genotype::Het)];
    let b = [v(13, b"AA", b"A", Genotype::Het)];

    let run = |ctx: &Context<'_>, mode| {
        Matcher::new(mode).reconcile_contig_with_context(&seq, &a, &b, ctx)
    };
    assert_eq!(run(&Context::default(), MatchMode::Genotype).matches.len(), 1);
    assert!(run(&shared_snp(Genotype::HomAlt), MatchMode::Genotype).matches.is_empty());
    assert!(run(&shared_snp(Genotype::HomAlt), MatchMode::Allele).matches.is_empty());
    assert_eq!(run(&shared_snp(Genotype::Het), MatchMode::Genotype).matches.len(), 1);

    // One-sided context SNP overlapping A's deleted base is skipped rather than killing cluster.
    let ctx = Context {
        a: vec![v(11, b"A", b"G", Genotype::Het)],
        b: vec![],
        groups: vec![],
    };
    assert_eq!(run(&ctx, MatchMode::Allele).matches.len(), 1);
}

#[test]
fn shifted_indel_in_long_repeat_beyond_cluster_window() {
    let seq = format!("G{}TTTTTTTTTT", "AC".repeat(60)).into_bytes();
    let a = [v(0, b"GAC", b"G", Genotype::Het)];
    let b = [v(118, b"CAC", b"C", Genotype::Het)];
    let res = Matcher::new(MatchMode::Genotype).reconcile_contig(&seq, &a, &b);
    assert_eq!(res.matches.len(), 1);
    assert_eq!((&res.matches[0].a, &res.matches[0].b), (&vec![0], &vec![0]));

    let a_ins = [v(0, b"G", b"GAC", Genotype::HomAlt)];
    let b_ins = [v(120, b"C", b"CAC", Genotype::HomAlt)];
    let res2 = Matcher::new(MatchMode::Genotype).reconcile_contig(&seq, &a_ins, &b_ins);
    assert_eq!(res2.matches.len(), 1);
    assert_eq!((&res2.matches[0].a, &res2.matches[0].b), (&vec![0], &vec![0]));
}

#[test]
fn state_cap_ref_mismatch_and_out_of_bounds_reported_explicitly() {
    let ref_seq = b"ACGTACGTACGTACGTACGT";
    let ref_strs: Vec<[u8; 1]> = (0..6).map(|i| [ref_seq[i * 2]]).collect();
    let a_many: Vec<Variant<'_>> = (0..6)
        .map(|i| {
            let alt: &[u8] = if ref_strs[i][0] == b'A' { b"G" } else { b"A" };
            v(100 + (i as u64) * 2, &ref_strs[i], alt, Genotype::Het)
        })
        .collect();
    let b_one = [v(100, b"A", b"G", Genotype::Het)];
    assert_eq!(
        Matcher::new(MatchMode::Genotype)
            .max_states(1)
            .reconcile_cluster(100, ref_seq, &a_many, &b_one),
        ClusterOutcome::Skipped(SkipReason::TooLarge)
    );

    let a_bad_ref = [v(100, b"G", b"T", Genotype::Het)];
    assert_eq!(
        Matcher::new(MatchMode::Genotype).reconcile_cluster(100, ref_seq, &a_bad_ref, &b_one),
        ClusterOutcome::Skipped(SkipReason::RefMismatch)
    );

    // Out-of-bounds in reconcile_cluster (both non-symbolic and symbolic) returns OutOfBounds
    // rather than RefMismatch or panicking.
    let a_cluster_oob = [v(200, b"A", b"G", Genotype::Het)];
    assert_eq!(
        Matcher::new(MatchMode::Genotype).reconcile_cluster(100, ref_seq, &a_cluster_oob, &b_one),
        ClusterOutcome::Skipped(SkipReason::OutOfBounds)
    );
    let b_sym_oob = [v(200, b"N", b"<DEL>", Genotype::Het)];
    assert_eq!(
        Matcher::new(MatchMode::Genotype).reconcile_cluster(100, ref_seq, &b_one, &b_sym_oob),
        ClusterOutcome::Skipped(SkipReason::OutOfBounds)
    );

    // Out-of-bounds in reconcile_contig reports exact indices.
    let a_oob = [v(100, b"A", b"G", Genotype::Het)];
    let b_oob = [v(100, b"A", b"T", Genotype::Het)];
    let res = Matcher::new(MatchMode::Genotype).reconcile_contig(ref_seq, &a_oob, &b_oob);
    assert!(res.matches.is_empty());
    assert_eq!(res.skipped.len(), 1);
    assert_eq!(res.skipped[0].reason, SkipReason::OutOfBounds);
    assert_eq!(res.skipped[0].a, vec![0]);
    assert_eq!(res.skipped[0].b, vec![0]);
}

#[test]
fn canonical_edit_left_shifts_indels_and_rotates_insertions() {
    let seq = format!("G{}{}", "AC".repeat(6), "T".repeat(10)).into_bytes();

    let c1 = canonical_edit(&seq, 0, b"GAC", b"G").unwrap();
    let c2 = canonical_edit(&seq, 4, b"CAC", b"C").unwrap();
    let c3 = canonical_edit(&seq, 10, b"CAC", b"C").unwrap();
    assert_eq!(c1, (1, 3, Vec::new()));
    assert_eq!(c1, c2);
    assert_eq!(c1, c3);

    let i1 = canonical_edit(&seq, 0, b"G", b"GAC").unwrap();
    let i2 = canonical_edit(&seq, 3, b"A", b"ACA").unwrap();
    let i3 = canonical_edit(&seq, 12, b"C", b"CAC").unwrap();
    assert_eq!(i1, (1, 1, b"AC".to_vec()));
    assert_eq!(i1, i2);
    assert_eq!(i1, i3);

    assert_eq!(
        canonical_edit(&seq, 12, b"CT", b"C"),
        canonical_edit(&seq, 21, b"TT", b"T")
    );
    assert_ne!(
        canonical_edit(&seq, 12, b"CT", b"C"),
        canonical_edit(&seq, 12, b"CTT", b"C")
    );
    assert_eq!(canonical_edit(&seq, 12, b"GT", b"G"), None);
}

#[test]
fn context_groups_are_atomic_and_ploidy_checked() {
    let seq1 = format!("{}CCCAAAAAAG{}", "ACGT".repeat(2) + "AC", "TC".repeat(10)).into_bytes();
    let ctx1 = Context {
        a: vec![],
        b: vec![],
        groups: vec![ContextGroup {
            a: vec![v(12, b"CA", b"C", Genotype::Het)],
            b: vec![v(17, b"AA", b"A", Genotype::Het)],
        }],
    };
    let a1 = [
        v(11, b"C", b"T", Genotype::Het),
        v(12, b"C", b"T", Genotype::Het),
    ];
    let b1 = [v(11, b"CC", b"TT", Genotype::HomAlt)];
    let r1 = Matcher::new(MatchMode::Allele).reconcile_contig_with_context(&seq1, &a1, &b1, &ctx1);
    assert_eq!(r1.matches.len(), 1);
    assert_eq!((&r1.matches[0].a, &r1.matches[0].b), (&vec![0, 1], &vec![0]));

    // Diploid-only prior-pass group omitted in Allele mode rather than killing cluster.
    let seq2 = "ACGT".repeat(15).into_bytes();
    let ctx2 = Context {
        a: vec![],
        b: vec![],
        groups: vec![ContextGroup {
            a: vec![
                v(20, b"A", b"G", Genotype::HomAlt),
                v(21, b"C", b"T", Genotype::Het),
            ],
            b: vec![
                v(20, b"A", b"G", Genotype::Het),
                v(20, b"AC", b"GT", Genotype::Het),
            ],
        }],
    };
    let a2 = [
        v(12, b"A", b"G", Genotype::Het),
        v(13, b"C", b"T", Genotype::Het),
        v(32, b"A", b"C", Genotype::Het),
    ];
    let b2 = [v(12, b"AC", b"GT", Genotype::HomAlt)];
    let r2 = Matcher::new(MatchMode::Allele).reconcile_contig_with_context(&seq2, &a2, &b2, &ctx2);
    assert_eq!(r2.matches.len(), 1);
    assert_eq!((&r2.matches[0].a, &r2.matches[0].b), (&vec![0, 1], &vec![0]));

    // Fixpoint window widening.
    let seq3 = format!("{}CCAGA{}", "ACGT".repeat(2) + "AC", "TC".repeat(10)).into_bytes();
    let ctx3 = Context {
        a: vec![v(13, b"G", b"A", Genotype::HomAlt).with_shared_id(0)],
        b: vec![v(13, b"G", b"A", Genotype::HomAlt).with_shared_id(0)],
        groups: vec![ContextGroup {
            a: vec![v(11, b"CA", b"C", Genotype::HomAlt)],
            b: vec![v(13, b"GA", b"G", Genotype::HomAlt)],
        }],
    };
    let a3 = [
        v(10, b"C", b"T", Genotype::Het),
        v(11, b"C", b"T", Genotype::Het),
    ];
    let b3 = [v(10, b"CC", b"TT", Genotype::HomAlt)];
    let r3 = Matcher::new(MatchMode::Allele).reconcile_contig_with_context(&seq3, &a3, &b3, &ctx3);
    assert_eq!(r3.matches.len(), 1);
    assert_eq!((&r3.matches[0].a, &r3.matches[0].b), (&vec![0, 1], &vec![0]));
}

#[test]
fn ties_detected_and_alternatives_returned() {
    // A has one 1bp deletion in a homopolymer; B has three equivalent placements of that deletion.
    // All three (A[0] <-> B[0], A[0] <-> B[1], A[0] <-> B[2]) produce the exact same haplotype
    // with score (na=1, nb=1) and merge mid-DP.
    let seq = b"CAAAAAAAG";
    let a = [v(0, b"CA", b"C", Genotype::Het)];
    let b = [
        v(2, b"AA", b"A", Genotype::Het),
        v(4, b"AA", b"A", Genotype::Het),
        v(6, b"AA", b"A", Genotype::Het),
    ];

    let res = Matcher::new(MatchMode::Genotype).reconcile_contig(seq, &a, &b);
    assert_eq!(res.matches.len(), 1);
    let m = &res.matches[0];
    assert!(m.is_tied());
    let mut all_pairs: Vec<(Vec<usize>, Vec<usize>)> =
        std::iter::once((m.a.clone(), m.b.clone()))
            .chain(m.alternatives.clone())
            .collect();
    all_pairs.sort();
    assert_eq!(
        all_pairs,
        vec![
            (vec![0], vec![0]),
            (vec![0], vec![1]),
            (vec![0], vec![2]),
        ]
    );

    // Cap alternatives to 1: still flagged as tied, with 1 alternative recorded.
    let res_cap1 = Matcher::new(MatchMode::Genotype)
        .max_alternatives(1)
        .reconcile_contig(seq, &a, &b);
    assert!(res_cap1.matches[0].is_tied());
    assert_eq!(res_cap1.matches[0].alternatives.len(), 1);

    // Cap alternatives to 0: still flagged as tied, alternatives is empty.
    let res_cap0 = Matcher::new(MatchMode::Genotype)
        .max_alternatives(0)
        .reconcile_contig(seq, &a, &b);
    assert!(res_cap0.matches[0].is_tied());
    assert!(res_cap0.matches[0].alternatives.is_empty());
}

#[test]
fn case_insensitive_reference_and_alleles() {
    let seq = b"acgtacgt";
    let a = [
        v(1, b"c", b"t", Genotype::Het),
        v(2, b"G", b"a", Genotype::Het),
    ];
    let b = [v(1, b"cG", b"Ta", Genotype::Het)];
    let res = Matcher::new(MatchMode::Genotype).reconcile_contig(seq, &a, &b);
    assert_eq!(res.matches.len(), 1);
    assert_eq!((&res.matches[0].a, &res.matches[0].b), (&vec![0, 1], &vec![0]));
    assert!(!res.matches[0].is_tied());
}
