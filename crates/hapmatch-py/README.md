# hapmatch (Python bindings)

Python bindings for [`hapmatch`](../hapmatch), providing local haplotype reconciliation and whole-contig variant comparison between two call sets (baseline/truth **A** vs. query **B**), in the spirit of RTG `vcfeval`.

## Building / Installing

Using `maturin` (or `uv`/`pip` with a Rust toolchain installed):

```bash
cd crates/hapmatch-py
maturin develop --release
# or:
uv pip install -e crates/hapmatch-py
```

## Quickstart

```python
from hapmatch import Call, Comparator, Genotype, Level, Status

seq = "ACGTACGTACGT"  # str or bytes (0-based coordinates)

# A has two het SNPs; B represents the same event as a single het MNV.
a = [
    Call(1, "C", "T", Genotype.Het),
    Call(2, "G", "A", Genotype.Het),
]
b = [
    Call(1, "CG", "TA", Genotype.Het),
    Call(8, "A", "G", Genotype.Het),  # extra FP in B
]

res = Comparator().compare_contig(seq, a, b)

assert res.a == [Status.matched(0), Status.matched(0)]
assert res.b == [Status.matched(0), Status.unmatched()]
assert res.groups[0].level == Level.Genotype
assert not res.groups[0].exact

m = res.metrics(a, b)
assert (m.tp_a, m.tp_b) == (2, 1)
assert m.recall() == 1.0
assert m.precision() == 0.5
```

`Metrics` supports `+` and `+=`, so per-contig metrics can be summed across a genome.

## Low-level API & Repeat Utilities

- `Matcher(mode=MatchMode.Genotype, window_bp=..., max_states=..., ...)` exposes `reconcile_contig`, `reconcile_contig_with_context`, and `reconcile_cluster`.
- `hapmatch.repeat` exposes `trim`, `is_symbolic`, `repeat_span`, `flex_span`, and `canonical_edit`.
- Both `str` and `bytes` are accepted for reference sequences and alleles; heavy matching calls release the Python GIL.
- If `seq` is a regional slice rather than a full contig starting at 0, pass `seq_offset=<0-based start>` to `compare_contig`, `reconcile_contig`, `reconcile_contig_with_context`, or `hapmatch.repeat.*`.
