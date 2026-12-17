use hapmatch::{
    Call, Comparator, Filters, Genotype, Level, Levels, MatchMode, Matcher, SkipReason, Status,
};

#[test]
fn exact_and_haplotype_matches_with_background_context() {
    // 0-based: 10 = C, 11..15 = AAAA, 15 = G.
    // Exact hom SNP at 12:A>T breaks the AAAA run, so 10:CA>C and 13:AA>A are NOT equivalent!
    let seq = format!("{}CAAAAG{}", "ACGT".repeat(2) + "AC", "TC".repeat(20)).into_bytes();
    let a = [
        Call::new(10, b"CA", b"C", Genotype::Het),
        Call::new(12, b"A", b"T", Genotype::HomAlt),
    ];
    let b = [
        Call::new(12, b"A", b"T", Genotype::HomAlt),
        Call::new(13, b"AA", b"A", Genotype::Het),
    ];
    let res = Comparator::new().compare_contig(&seq, &a, &b);
    assert_eq!(res.groups.len(), 1);
    assert!(res.groups[0].exact);
    assert_eq!(res.groups[0].level, Level::Genotype);
    assert_eq!(res.a[0], Status::Unmatched);
    assert_eq!(res.a[1], Status::Matched(0));
    assert_eq!(res.b[0], Status::Matched(0));
    assert_eq!(res.b[1], Status::Unmatched);
}

#[test]
fn tiered_levels_and_filters() {
    let seq = b"ACGTACGTACGTACGTACGT";
    // pos 1..3: CG -> TA (PASS het SNPs vs PASS hom MNV => Allele-level hap match)
    // pos 9..11: CG -> TA (PASS SNPs vs FILTERED MNV => Tiered PASS vs filt hap match)
    let a = [
        Call::new(1, b"C", b"T", Genotype::Het),
        Call::new(2, b"G", b"A", Genotype::Het),
        Call::new(9, b"C", b"T", Genotype::Het),
        Call::new(10, b"G", b"A", Genotype::Het),
    ];
    let b = [
        Call::new(1, b"CG", b"TA", Genotype::HomAlt),
        Call::new(9, b"CG", b"TA", Genotype::Het).filtered(true),
    ];

    // Default: GenotypeThenAllele + Tiered
    let res = Comparator::new().compare_contig(seq, &a, &b);
    assert_eq!(res.groups.len(), 2);
    assert_eq!(res.a[0], Status::Matched(0));
    assert_eq!(res.a[1], Status::Matched(0));
    assert_eq!(res.b[0], Status::Matched(0));
    assert_eq!(res.groups[0].level, Level::Allele);
    assert!(!res.groups[0].exact);

    assert_eq!(res.a[2], Status::Matched(1));
    assert_eq!(res.a[3], Status::Matched(1));
    assert_eq!(res.b[1], Status::Matched(1));
    assert_eq!(res.groups[1].level, Level::Allele);
    assert!(!res.groups[1].exact);

    // PassOnly ignores b[1], leaving a[2] and a[3] unmatched.
    let res_po = Comparator::new()
        .filters(Filters::PassOnly)
        .compare_contig(seq, &a, &b);
    assert_eq!(res_po.b[1], Status::Ignored);
    assert_eq!(res_po.a[2], Status::Unmatched);
    assert_eq!(res_po.a[3], Status::Unmatched);
    assert_eq!(res_po.groups.len(), 1);

    // Filters::Ignore treats b[1] as PASS -> matches at Genotype level!
    let res_ign = Comparator::new()
        .filters(Filters::Ignore)
        .compare_contig(seq, &a, &b);
    let g_idx = match res_ign.b[1] {
        Status::Matched(g) => g,
        other => panic!("expected Matched, got {other:?}"),
    };
    assert_eq!(res_ign.groups[g_idx].level, Level::Genotype);

    // Levels::Genotype skips allele-level steps: neither pair matches.
    let res_gt = Comparator::new()
        .levels(Levels::Genotype)
        .compare_contig(seq, &a, &b);
    assert!(res_gt.groups.is_empty());
    assert!(res_gt.a.iter().all(|s| *s == Status::Unmatched));
}

#[test]
fn levels_allele_never_emits_genotype_level() {
    let seq = b"ACGTACGT";
    let a = [Call::new(1, b"C", b"T", Genotype::Het)];
    let b = [Call::new(1, b"C", b"T", Genotype::Het)];
    let res = Comparator::new()
        .levels(Levels::Allele)
        .compare_contig(seq, &a, &b);
    assert_eq!(res.groups.len(), 1);
    assert!(res.groups[0].exact);
    assert_eq!(res.groups[0].level, Level::Allele);
}

#[test]
fn genotype_other_never_matches_at_genotype_level() {
    let seq = b"ACGTACGT";
    let a = [Call::new(1, b"C", b"T", Genotype::Other)];
    let b = [Call::new(1, b"C", b"T", Genotype::Other)];
    let res = Comparator::new().compare_contig(seq, &a, &b);
    assert_eq!(res.groups.len(), 1);
    assert!(res.groups[0].exact);
    assert_eq!(res.groups[0].level, Level::Allele);
}

#[test]
fn duplicate_keys_greedy_pairing_order() {
    let seq = b"ACGTACGT";
    // A has a filtered copy first, then a PASS HomAlt copy, then a PASS Het copy.
    // B has a PASS Het copy and a filtered copy.
    // Bucket 1 pairs A[2] (PASS Het) with B[0] (PASS Het);
    // Bucket 3 (PASS with filtered) pairs A[1] (PASS HomAlt) with B[1] (filtered),
    // leaving A[0] (filtered) unmatched.
    let a = [
        Call::new(1, b"C", b"T", Genotype::Het).filtered(true),
        Call::new(1, b"C", b"T", Genotype::HomAlt),
        Call::new(1, b"C", b"T", Genotype::Het),
    ];
    let b = [
        Call::new(1, b"C", b"T", Genotype::Het),
        Call::new(1, b"C", b"T", Genotype::Het).filtered(true),
    ];
    let res = Comparator::new().compare_contig(seq, &a, &b);
    assert_eq!(res.a[2], Status::Matched(0));
    assert_eq!(res.b[0], Status::Matched(0));
    assert_eq!(res.groups[0].level, Level::Genotype);
    assert!(res.groups[0].exact);

    assert_eq!(res.a[0], Status::Unmatched);
    assert!(matches!(res.a[1], Status::Matched(_)));
    assert_eq!(res.a[1], res.b[1]);
}

#[test]
fn open_pair_breaks_when_one_side_matches_haplotype() {
    // A: 1:C>T (PASS, Het) + 2:G>A (PASS, Het)
    // B: 1:C>T (FILTERED, Het) + 1:CG>TA (PASS, Het)
    // Open pair (A[0], B[0]) breaks in Step 2 because A[0]+A[1] matches B[1];
    // B[0] is left unmatched.
    let seq = b"ACGTACGT";
    let a = [
        Call::new(1, b"C", b"T", Genotype::Het),
        Call::new(2, b"G", b"A", Genotype::Het),
    ];
    let b = [
        Call::new(1, b"C", b"T", Genotype::Het).filtered(true),
        Call::new(1, b"CG", b"TA", Genotype::Het),
    ];
    let res = Comparator::new().compare_contig(seq, &a, &b);
    assert_eq!(res.groups.len(), 1);
    assert_eq!(res.groups[0].a, vec![0, 1]);
    assert_eq!(res.groups[0].b, vec![1]);
    assert_eq!(res.groups[0].level, Level::Genotype);
    assert!(!res.groups[0].exact);
    assert_eq!(res.b[0], Status::Unmatched);
}

#[test]
fn unevaluated_precedence_and_step_stats() {
    // Ref mismatch on A[0] skips cluster in Step 2 and Step 3 -> Unevaluated(RefMismatch).
    let seq = b"ACGTACGT";
    let a = [Call::new(1, b"A", b"T", Genotype::Het)]; // ref at 1 is C, not A
    let b = [Call::new(1, b"CG", b"TA", Genotype::Het)];
    let res = Comparator::new().compare_contig(seq, &a, &b);
    assert_eq!(res.a[0], Status::Unevaluated(SkipReason::RefMismatch));
    assert_eq!(res.b[0], Status::Unevaluated(SkipReason::RefMismatch));
    assert!(res.steps[0].skipped_ref_mismatch == 1);
    assert_eq!(res.steps[0].unevaluated_a, 1);
    assert_eq!(res.steps[0].unevaluated_b, 1);

    // TooLarge in Step 2, but if a variant matches in Step 3, Matched wins over Unevaluated.
    let seq2 = b"ACGTACGTACGTACGTACGT";
    let a2 = [
        Call::new(1, b"C", b"T", Genotype::Het),
        Call::new(2, b"G", b"A", Genotype::Het),
    ];
    let b2 = [Call::new(1, b"CG", b"TA", Genotype::HomAlt)];
    let res2 = Comparator::new()
        .matcher(Matcher::new(MatchMode::Genotype).max_states(1))
        .compare_contig(seq2, &a2, &b2);
    // Both steps cap at 1 state -> TooLarge
    assert_eq!(res2.a[0], Status::Unevaluated(SkipReason::TooLarge));
}

#[test]
fn metrics_handles_n_to_m_allele_vs_genotype_and_filters() {
    let seq = b"ACGTACGTACGTACGTACGTACGT";
    // pos 1..3: 2 het SNPs in A vs 1 het MNV in B => genotype TP (tp_a=2, tp_b=1)
    // pos 8..10: 1 het SNP in A vs 1 hom SNP in B => allele TP only (allele_tp += 1)
    // pos 16: PASS in A vs filtered in B => APassBFilt (not a TP; FN for A)
    // pos 20: extra FP in B
    let a = [
        Call::new(1, b"C", b"T", Genotype::Het),
        Call::new(2, b"G", b"A", Genotype::Het),
        Call::new(8, b"A", b"G", Genotype::Het),
        Call::new(16, b"A", b"T", Genotype::Het),
    ];
    let b = [
        Call::new(1, b"CG", b"TA", Genotype::Het),
        Call::new(8, b"A", b"G", Genotype::HomAlt),
        Call::new(16, b"A", b"T", Genotype::Het).filtered(true),
        Call::new(20, b"A", b"C", Genotype::Het),
    ];

    let res = Comparator::new().compare_contig(seq, &a, &b);
    let m = res.metrics(&a, &b);
    assert_eq!(m.a_total, 4);
    assert_eq!(m.b_total, 3); // b[2] is filtered
    assert_eq!((m.tp_a, m.tp_b), (2, 1));
    assert_eq!((m.fn_count(), m.fp_count()), (2, 2));
    assert_eq!((m.allele_tp_a, m.allele_tp_b), (3, 2));
    assert_eq!((m.allele_fn_count(), m.allele_fp_count()), (1, 1));
    assert_eq!(m.recall(), Some(0.5));
    assert!((m.precision().unwrap() - 1.0 / 3.0).abs() < 1e-12);
    assert_eq!(m.allele_recall(), Some(0.75));
    assert!((m.allele_precision().unwrap() - 2.0 / 3.0).abs() < 1e-12);

    // Add / AddAssign across contigs
    let doubled = m + m;
    assert_eq!(doubled.tp_a, 4);
    assert_eq!(doubled.tp_b, 2);
    assert_eq!(doubled.a_total, 8);
    assert_eq!(doubled.b_total, 6);
}

#[test]
fn repeat_trim_parsimonious() {
    use hapmatch::repeat::trim;

    assert_eq!(trim(100, b"ATG", b"AG"), (100, b"AT".as_slice(), b"A".as_slice()));
    assert_eq!(trim(100, b"TC", b"TT"), (101, b"C".as_slice(), b"T".as_slice()));
    assert_eq!(trim(100, b"AT", b"A"), (100, b"AT".as_slice(), b"A".as_slice()));
    assert_eq!(trim(100, b"N", b"<DEL>"), (100, b"N".as_slice(), b"<DEL>".as_slice()));
}
