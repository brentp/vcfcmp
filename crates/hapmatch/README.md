# hapmatch

Pure-Rust local haplotype reconciliation and whole-contig variant comparison between two call sets (baseline/truth **A** vs. query **B**), in the spirit of RTG `vcfeval`.

`hapmatch` has no C or `htslib` dependencies—its only default dependency is `rust-lapper`—so it embeds cleanly in `noodles`, `rust-htslib`, WASM, or Python/PyO3 projects.

## Quickstart

```rust
use hapmatch::{Call, Comparator, Genotype, Level, Status};

let seq = b"ACGTACGTACGT";

// A has two het SNPs; B represents the same event as a single het MNV.
let a = [
    Call::new(1, b"C", b"T", Genotype::Het),
    Call::new(2, b"G", b"A", Genotype::Het),
];
let b = [
    Call::new(1, b"CG", b"TA", Genotype::Het),
    Call::new(8, b"A", b"G", Genotype::Het), // extra FP in B
];

let res = Comparator::new().compare_contig(seq, &a, &b);

// Inspect per-record status aligned with input slices
assert_eq!(res.a, vec![Status::Matched(0), Status::Matched(0)]);
assert_eq!(res.b, vec![Status::Matched(0), Status::Unmatched]);
assert_eq!(res.groups[0].level, Level::Genotype);
assert!(!res.groups[0].exact);

// Compute vcfeval-style precision/recall/F1 (A calls for Recall, B calls for Precision)
let m = res.metrics(&a, &b);
assert_eq!((m.tp_a, m.tp_b), (2, 1));
assert_eq!(m.recall(), Some(1.0));
assert_eq!(m.precision(), Some(0.5));
```

`Metrics` implements `Add` and `AddAssign`, so you can sum `res.metrics(&a, &b)` across contigs.

## Preparing VCF records

Before passing calls to `Comparator::compare_contig`:

1. **Use 0-based coordinates** (`VCF POS - 1`). Passing 1-based positions will trigger `SkipReason::RefMismatch`.
2. **Split multi-allelic records** into one `Call` per ALT allele, and **skip homozygous-reference (`0/0`) or non-carrier records**.
3. **Parsimoniously trim alleles** with `hapmatch::repeat::trim(pos, ref_allele, alt_allele)` if you want padded split alleles (e.g. `ATG>AG` vs `AT>A`) to pair as `exact: true`. (Un-trimmed alleles still reconcile in the haplotype passes with `exact: false`.)
4. **ASCII case does not matter:** both `seq` and allele slices are handled case-insensitively.

### Evaluation regions (BED boundaries)

Like `vcfeval --evaluation-regions`, avoid clipping variants strictly at BED boundaries *before* matching—otherwise a shifted indel sitting just across a boundary becomes a false FN/FP. Instead, pass variants in a padded window around your evaluation regions (or the whole contig), and keep any `Group` with at least one in-region member.

## Configuration & Low-Level API

- **`Comparator`** (`Levels::{GenotypeThenAllele, Genotype, Allele}`, `Filters::{Tiered, PassOnly, Ignore}`, `.matcher(Matcher)`): pairs exact keys first, feeds matched variants back as background context (so repeat-breaking SNPs are respected), and runs tiered haplotype passes.
- **`Matcher`** (`reconcile_contig`, `reconcile_contig_with_context`, `reconcile_cluster`): low-level DP search for custom clustering, single local reference windows, explicit `Context` / `ContextGroup`, and enumerating tied `alternatives`.
- **`hapmatch::repeat`** (`trim`, `repeat_span`, `flex_span`, `canonical_edit`, `is_symbolic`): indel repeat-sliding and canonicalization utilities.
- **Optional `serde` feature:** enable `features = ["serde"]` to derive `Serialize`/`Deserialize` on `Comparison`, `Group`, `Status`, `Metrics`, `StepStats`, `ContigResult`, and `Match`.

## Current scope / non-goals

- **Phasing (`PS`) and polyploid (>2) genotypes:** diploid genotypes (`Het`, `HomAlt`) are matched unphased; haploid calls match haploid calls; half-calls, missing genotypes, and polyploid genotypes (`Genotype::Other`) are excluded from genotype-level matching and still matched at allele level.
- **ROC / score thresholding:** `Comparator` operates on fixed PASS/filtered tiers rather than sweeping a score threshold.
- **Intra-VCF deduplication:** if a single VCF emits redundant representations of the same event (e.g. both an MNV and its constituent SNPs), `Comparator` treats them as distinct records.
