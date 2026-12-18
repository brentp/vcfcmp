from __future__ import annotations

from collections.abc import Sequence
from typing import Literal, Union

BytesLike = Union[str, bytes, bytearray]

DEFAULT_WINDOW_BP: int
DEFAULT_MAX_SIDE_VARIANTS: int
DEFAULT_MAX_STATES: int
DEFAULT_MAX_CLUSTER_SPAN: int
DEFAULT_MAX_ALTERNATIVES: int

class Genotype:
    Het: Genotype
    HomAlt: Genotype
    Haploid: Genotype
    SiteOnly: Genotype
    Other: Genotype
    def __int__(self) -> int: ...

class MatchMode:
    Genotype: MatchMode
    Allele: MatchMode
    def __int__(self) -> int: ...

class Levels:
    GenotypeThenAllele: Levels
    Genotype: Levels
    Allele: Levels
    def __int__(self) -> int: ...

class Filters:
    Tiered: Filters
    PassOnly: Filters
    Ignore: Filters
    def __int__(self) -> int: ...

class Level:
    Genotype: Level
    Allele: Level
    def __int__(self) -> int: ...

class SkipReason:
    TooLarge: SkipReason
    RefMismatch: SkipReason
    OutOfBounds: SkipReason
    def __int__(self) -> int: ...

class Call:
    pos: int
    ref_allele: str
    alt_allele: str
    gt: Genotype
    filtered: bool
    def __init__(
        self,
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
        gt: Genotype,
        filtered: bool = False,
    ) -> None: ...

class Variant:
    pos: int
    ref_allele: str
    alt_allele: str
    gt: Genotype
    shared_id: int | None
    def __init__(
        self,
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
        gt: Genotype,
        shared_id: int | None = None,
    ) -> None: ...

class ContextGroup:
    a: list[Variant]
    b: list[Variant]
    def __init__(
        self,
        a: Sequence[Variant] = ...,
        b: Sequence[Variant] = ...,
    ) -> None: ...

class Context:
    a: list[Variant]
    b: list[Variant]
    groups: list[ContextGroup]
    def __init__(
        self,
        a: Sequence[Variant] = ...,
        b: Sequence[Variant] = ...,
        groups: Sequence[ContextGroup] = ...,
    ) -> None: ...

class Status:
    kind: Literal["matched", "unmatched", "unevaluated", "ignored"]
    group_id: int | None
    skip_reason: SkipReason | None
    is_matched: bool
    is_unmatched: bool
    is_unevaluated: bool
    is_ignored: bool
    @classmethod
    def matched(cls, group_id: int) -> Status: ...
    @classmethod
    def unmatched(cls) -> Status: ...
    @classmethod
    def unevaluated(cls, reason: SkipReason) -> Status: ...
    @classmethod
    def ignored(cls) -> Status: ...

class Group:
    a: list[int]
    b: list[int]
    level: Level
    exact: bool
    tied: bool

class StepStats:
    level: Level
    a_filtered: bool
    b_filtered: bool
    candidates_a: int
    candidates_b: int
    clusters_evaluated: int
    matched_clusters: int
    matched_a: int
    matched_b: int
    skipped_too_large: int
    skipped_ref_mismatch: int
    skipped_out_of_bounds: int
    unevaluated_a: int
    unevaluated_b: int

class Metrics:
    tp_a: int
    tp_b: int
    allele_tp_a: int
    allele_tp_b: int
    a_total: int
    b_total: int
    unevaluated_a: int
    unevaluated_b: int
    def __init__(
        self,
        tp_a: int = 0,
        tp_b: int = 0,
        allele_tp_a: int = 0,
        allele_tp_b: int = 0,
        a_total: int = 0,
        b_total: int = 0,
        unevaluated_a: int = 0,
        unevaluated_b: int = 0,
    ) -> None: ...
    def fn_count(self) -> int: ...
    def fp_count(self) -> int: ...
    def recall(self) -> float | None: ...
    def precision(self) -> float | None: ...
    def f1(self) -> float | None: ...
    def allele_fn_count(self) -> int: ...
    def allele_fp_count(self) -> int: ...
    def allele_recall(self) -> float | None: ...
    def allele_precision(self) -> float | None: ...
    def allele_f1(self) -> float | None: ...
    def __add__(self, rhs: Metrics) -> Metrics: ...
    def __iadd__(self, rhs: Metrics) -> Metrics: ...

class Comparison:
    a: list[Status]
    b: list[Status]
    groups: list[Group]
    steps: list[StepStats]
    def metrics(self, a: Sequence[Call], b: Sequence[Call]) -> Metrics: ...

class Match:
    a: list[int]
    b: list[int]
    alternatives: list[tuple[list[int], list[int]]]
    tied: bool
    def is_tied(self) -> bool: ...

class SkippedCluster:
    reason: SkipReason
    span: tuple[int, int]
    a: list[int]
    b: list[int]

class ContigResult:
    matches: list[Match]
    skipped: list[SkippedCluster]
    clusters_evaluated: int

class ClusterOutcome:
    kind: Literal["matched", "no_match", "skipped"]
    match: Match | None
    skip_reason: SkipReason | None
    is_matched: bool
    is_no_match: bool
    is_skipped: bool

class Matcher:
    def __init__(
        self,
        mode: MatchMode = ...,
        *,
        window_bp: int = ...,
        max_states: int = ...,
        max_side_variants: int = ...,
        max_cluster_span: int = ...,
        max_alternatives: int = ...,
    ) -> None: ...
    def reconcile_contig(
        self,
        seq: BytesLike,
        a: Sequence[Variant],
        b: Sequence[Variant],
        seq_offset: int = 0,
    ) -> ContigResult: ...
    def reconcile_contig_with_context(
        self,
        seq: BytesLike,
        a: Sequence[Variant],
        b: Sequence[Variant],
        ctx: Context,
        seq_offset: int = 0,
    ) -> ContigResult: ...
    def reconcile_cluster(
        self,
        ref_start: int,
        ref_seq: BytesLike,
        a: Sequence[Variant],
        b: Sequence[Variant],
    ) -> ClusterOutcome: ...

class Comparator:
    def __init__(
        self,
        *,
        levels: Levels = ...,
        filters: Filters = ...,
        matcher: Matcher | None = None,
        window_bp: int | None = None,
        max_states: int | None = None,
        max_side_variants: int | None = None,
        max_cluster_span: int | None = None,
        max_alternatives: int | None = None,
    ) -> None: ...
    def compare_contig(
        self,
        seq: BytesLike,
        a: Sequence[Call],
        b: Sequence[Call],
        seq_offset: int = 0,
    ) -> Comparison: ...

class repeat:
    @staticmethod
    def is_symbolic(alt: BytesLike) -> bool: ...
    @staticmethod
    def trim(
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
    ) -> tuple[int, str, str]: ...
    @staticmethod
    def repeat_span(
        seq: BytesLike,
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
        seq_offset: int = 0,
    ) -> tuple[int, int] | None: ...
    @staticmethod
    def flex_span(
        seq: BytesLike,
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
        seq_offset: int = 0,
    ) -> tuple[int, int]: ...
    @staticmethod
    def canonical_edit(
        seq: BytesLike,
        pos: int,
        ref_allele: BytesLike,
        alt_allele: BytesLike,
        seq_offset: int = 0,
    ) -> tuple[int, int, str] | None: ...
