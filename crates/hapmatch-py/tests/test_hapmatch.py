import unittest

import hapmatch
from hapmatch import (
    DEFAULT_MAX_ALTERNATIVES,
    DEFAULT_MAX_CLUSTER_SPAN,
    DEFAULT_MAX_SIDE_VARIANTS,
    DEFAULT_MAX_STATES,
    DEFAULT_WINDOW_BP,
    Call,
    Comparator,
    Context,
    ContextGroup,
    Filters,
    Genotype,
    Level,
    Levels,
    Matcher,
    MatchMode,
    Metrics,
    SkipReason,
    Status,
    Variant,
    repeat,
)
from hapmatch.repeat import canonical_edit, flex_span, is_symbolic, repeat_span, trim


class TestHapmatchBindings(unittest.TestCase):
    def test_constants(self) -> None:
        self.assertEqual(DEFAULT_WINDOW_BP, 50)
        self.assertEqual(DEFAULT_MAX_SIDE_VARIANTS, 2000)
        self.assertEqual(DEFAULT_MAX_STATES, 50000)
        self.assertEqual(DEFAULT_MAX_CLUSTER_SPAN, 100000)
        self.assertEqual(DEFAULT_MAX_ALTERNATIVES, 8)

    def test_quickstart_comparator(self) -> None:
        seq = "ACGTACGTACGT"
        a = [
            Call(1, "C", "T", Genotype.Het),
            Call(2, "G", "A", Genotype.Het),
        ]
        b = [
            Call(1, "CG", "TA", Genotype.Het),
            Call(8, "A", "G", Genotype.Het),
        ]

        res = Comparator().compare_contig(seq, a, b)
        self.assertEqual(res.a, [Status.matched(0), Status.matched(0)])
        self.assertEqual(res.b, [Status.matched(0), Status.unmatched()])
        self.assertTrue(res.a[0].is_matched)
        self.assertEqual(res.a[0].group_id, 0)
        self.assertIsNone(res.a[0].skip_reason)
        self.assertTrue(res.b[1].is_unmatched)
        self.assertEqual(res.b[1].kind, "unmatched")

        self.assertEqual(len(res.groups), 1)
        g = res.groups[0]
        self.assertEqual(g.a, [0, 1])
        self.assertEqual(g.b, [0])
        self.assertEqual(g.level, Level.Genotype)
        self.assertFalse(g.exact)
        self.assertFalse(g.tied)

        m = res.metrics(a, b)
        self.assertEqual((m.tp_a, m.tp_b), (2, 1))
        self.assertEqual((m.fn_count(), m.fp_count()), (0, 1))
        self.assertEqual(m.recall(), 1.0)
        self.assertEqual(m.precision(), 0.5)
        self.assertAlmostEqual(m.f1() or 0.0, 2.0 / 3.0)

    def test_bytes_and_bytearray_and_case_insensitivity(self) -> None:
        seq = bytearray(b"acgtacgtacgt")
        a = [Call(1, b"c", b"t", Genotype.HomAlt)]
        b = [Call(1, "C", "T", Genotype.HomAlt)]

        res = Comparator().compare_contig(seq, a, b)
        self.assertEqual(res.a, [Status.matched(0)])
        self.assertEqual(res.b, [Status.matched(0)])
        self.assertTrue(res.groups[0].exact)
        self.assertEqual(res.groups[0].level, Level.Genotype)

    def test_levels_and_filters(self) -> None:
        seq = "ACGTACGTACGT"
        # Haplotype-equivalent alleles with different genotypes (Het vs HomAlt) + filtered pair
        a = [
            Call(1, "C", "T", Genotype.Het),
            Call(2, "G", "A", Genotype.Het),
            Call(8, "A", "G", Genotype.Het, filtered=True),
        ]
        b = [
            Call(1, "CG", "TA", Genotype.HomAlt),
            Call(8, "A", "G", Genotype.Het, filtered=True),
        ]

        # Genotype only + PassOnly: haplotype mismatch stays unmatched, filtered calls ignored
        res_gt = Comparator(levels=Levels.Genotype, filters=Filters.PassOnly).compare_contig(
            seq, a, b
        )
        self.assertEqual(res_gt.a, [Status.unmatched(), Status.unmatched(), Status.ignored()])
        self.assertEqual(res_gt.b, [Status.unmatched(), Status.ignored()])
        self.assertTrue(res_gt.a[2].is_ignored)

        # GenotypeThenAllele + Tiered: haplotype pair matches at Allele level, filtered pair matches
        res_both = Comparator(
            levels=Levels.GenotypeThenAllele, filters=Filters.Tiered
        ).compare_contig(seq, a, b)
        self.assertTrue(res_both.a[0].is_matched)
        self.assertTrue(res_both.a[1].is_matched)
        self.assertTrue(res_both.a[2].is_matched)
        g0 = res_both.groups[res_both.a[0].group_id]
        self.assertEqual(g0.level, Level.Allele)
        self.assertFalse(g0.exact)

        # Filters.Ignore treats filtered as PASS -> Genotype level
        res_ign = Comparator(filters=Filters.Ignore).compare_contig(seq, a, b)
        g_filt = res_ign.groups[res_ign.a[2].group_id]
        self.assertEqual(g_filt.level, Level.Genotype)

    def test_metrics_addition_and_validation(self) -> None:
        m1 = Metrics(tp_a=2, tp_b=1, allele_tp_a=2, allele_tp_b=1, a_total=2, b_total=2)
        m2 = Metrics(tp_a=1, tp_b=1, allele_tp_a=1, allele_tp_b=1, a_total=2, b_total=1)
        m_sum = m1 + m2
        self.assertEqual(m_sum.tp_a, 3)
        self.assertEqual(m_sum.tp_b, 2)
        self.assertEqual(m_sum.a_total, 4)
        self.assertEqual(m_sum.b_total, 3)

        m_acc = Metrics()
        m_acc += m1
        m_acc += m2
        self.assertEqual(m_acc, m_sum)

        res = Comparator().compare_contig("ACGT", [Call(1, "C", "T", Genotype.Het)], [])
        with self.assertRaises(ValueError):
            res.metrics([], [])

    def test_skip_reasons_and_type_error(self) -> None:
        seq = "ACGTACGT"
        # RefMismatch (e.g. passing 1-based pos instead of 0-based)
        a = [Call(1, "G", "T", Genotype.Het)]
        b = [Call(2, "G", "A", Genotype.Het)]
        res = Comparator().compare_contig(seq, a, b)
        self.assertTrue(res.a[0].is_unevaluated)
        self.assertEqual(res.a[0].skip_reason, SkipReason.RefMismatch)

        # TooLarge via max_side_variants=0
        a2 = [Call(1, "C", "T", Genotype.Het)]
        b2 = [Call(2, "G", "A", Genotype.Het)]
        res_tl = Comparator(max_side_variants=0).compare_contig(seq, a2, b2)
        self.assertEqual(res_tl.a[0], Status.unevaluated(SkipReason.TooLarge))

        with self.assertRaises(TypeError):
            Comparator().compare_contig(12345, [], [])  # type: ignore[arg-type]

    def test_matcher_low_level(self) -> None:
        seq = "ACGTACGTACGT"
        a = [
            Variant(1, "C", "T", Genotype.Het),
            Variant(2, "G", "A", Genotype.Het),
        ]
        b = [Variant(1, "CG", "TA", Genotype.Het)]

        matcher = Matcher(MatchMode.Genotype, window_bp=50, max_alternatives=4)
        res = matcher.reconcile_contig(seq, a, b)
        self.assertEqual(res.clusters_evaluated, 1)
        self.assertEqual(len(res.skipped), 0)
        self.assertEqual(len(res.matches), 1)
        self.assertEqual(res.matches[0].a, [0, 1])
        self.assertEqual(res.matches[0].b, [0])
        self.assertFalse(res.matches[0].is_tied())

        # Single cluster API
        out = matcher.reconcile_cluster(0, seq, a, b)
        self.assertTrue(out.is_matched)
        self.assertEqual(out.kind, "matched")
        assert out.match is not None
        self.assertEqual(out.match.a, [0, 1])
        self.assertEqual(out.match.b, [0])

        out_none = matcher.reconcile_cluster(
            0,
            seq,
            [Variant(1, "C", "T", Genotype.Het)],
            [Variant(1, "C", "A", Genotype.Het)],
        )
        self.assertTrue(out_none.is_no_match)
        self.assertIsNone(out_none.match)

        # Context API
        ctx = Context(
            a=[Variant(5, "C", "A", Genotype.HomAlt, shared_id=0)],
            b=[Variant(5, "C", "A", Genotype.HomAlt, shared_id=0)],
            groups=[ContextGroup([], [])],
        )
        res_ctx = matcher.reconcile_contig_with_context(seq, a, b, ctx)
        self.assertEqual(len(res_ctx.matches), 1)

    def test_repeat_utilities(self) -> None:
        self.assertTrue(is_symbolic("*"))
        self.assertTrue(is_symbolic("<DEL>"))
        self.assertTrue(is_symbolic("A[chr2:100["))
        self.assertFalse(is_symbolic("ACGT"))

        self.assertEqual(trim(10, "ATG", "AG"), (10, "AT", "A"))
        self.assertEqual(repeat.trim(10, b"ATG", b"AG"), (10, "AT", "A"))

        seq = "CAAAAAG"
        self.assertEqual(repeat_span(seq, 0, "CA", "C"), (1, 6))
        self.assertEqual(flex_span(seq, 0, "CA", "C"), (0, 7))
        self.assertEqual(canonical_edit(seq, 4, "AA", "A"), (1, 2, ""))
        self.assertIsNone(repeat_span(seq, 0, "C", "T"))
        self.assertIsNone(canonical_edit(seq, 0, "C", "T"))

        # Confirm module namespace
        self.assertIs(hapmatch.repeat.trim, trim)

    def test_seq_offset(self) -> None:
        offset = 1000
        seq = "ACGTACGTACGT"
        a_calls = [
            Call(offset + 1, "C", "T", Genotype.Het),
            Call(offset + 2, "G", "A", Genotype.Het),
        ]
        b_calls = [
            Call(offset + 1, "CG", "TA", Genotype.Het),
            Call(offset + 8, "A", "G", Genotype.Het),
        ]

        res = Comparator().compare_contig(seq, a_calls, b_calls, seq_offset=offset)
        self.assertEqual(res.a, [Status.matched(0), Status.matched(0)])
        self.assertEqual(res.b, [Status.matched(0), Status.unmatched()])

        # Call before seq_offset raises ValueError
        with self.assertRaises(ValueError):
            Comparator().compare_contig(
                seq, [Call(offset - 1, "C", "T", Genotype.Het)], [], seq_offset=offset
            )

        # Matcher.reconcile_contig & reconcile_contig_with_context with seq_offset
        a_vars = [
            Variant(offset + 1, "C", "T", Genotype.Het),
            Variant(offset + 2, "G", "A", Genotype.Het),
        ]
        b_vars = [Variant(offset + 1, "CG", "TA", Genotype.Het)]
        matcher = Matcher(MatchMode.Genotype)
        mres = matcher.reconcile_contig(seq, a_vars, b_vars, seq_offset=offset)
        self.assertEqual(len(mres.matches), 1)
        self.assertEqual(mres.matches[0].a, [0, 1])
        self.assertEqual(mres.matches[0].b, [0])

        ctx = Context(
            a=[Variant(offset + 5, "C", "A", Genotype.HomAlt, shared_id=0)],
            b=[Variant(offset + 5, "C", "A", Genotype.HomAlt, shared_id=0)],
        )
        mres_ctx = matcher.reconcile_contig_with_context(
            seq, a_vars, b_vars, ctx, seq_offset=offset
        )
        self.assertEqual(len(mres_ctx.matches), 1)

        # SkippedCluster.span is reported in original (un-shifted) coordinates
        skip_res = Matcher(max_side_variants=0).reconcile_contig(
            seq, a_vars, b_vars, seq_offset=offset
        )
        self.assertEqual(len(skip_res.skipped), 1)
        self.assertEqual(skip_res.skipped[0].span, (offset + 1, offset + 3))

        # Variant before seq_offset raises ValueError
        with self.assertRaises(ValueError):
            matcher.reconcile_contig(
                seq, [Variant(offset - 1, "C", "T", Genotype.Het)], b_vars, seq_offset=offset
            )
        with self.assertRaises(ValueError):
            bad_ctx = Context(a=[Variant(offset - 1, "C", "T", Genotype.Het)])
            matcher.reconcile_contig_with_context(
                seq, a_vars, b_vars, bad_ctx, seq_offset=offset
            )

        # Repeat utilities with seq_offset
        rep_seq = "CAAAAAG"
        self.assertEqual(repeat_span(rep_seq, offset + 0, "CA", "C", seq_offset=offset), (offset + 1, offset + 6))
        self.assertEqual(flex_span(rep_seq, offset + 0, "CA", "C", seq_offset=offset), (offset + 0, offset + 7))
        self.assertEqual(canonical_edit(rep_seq, offset + 4, "AA", "A", seq_offset=offset), (offset + 1, offset + 2, ""))
        self.assertIsNone(repeat_span(rep_seq, offset - 1, "CA", "C", seq_offset=offset))
        self.assertEqual(flex_span(rep_seq, offset - 1, "CA", "C", seq_offset=offset), (offset - 1, offset + 1))
        self.assertIsNone(canonical_edit(rep_seq, offset - 1, "CA", "C", seq_offset=offset))


if __name__ == "__main__":
    unittest.main()
