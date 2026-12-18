use hapmatch as hm;
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyByteArray, PyBytes, PyString};

/// Borrow a Python `str`, `bytes`, or `bytearray` as bytes without copying when possible.
enum SeqBuf<'a> {
    Borrowed(&'a [u8]),
    Owned(Vec<u8>),
}

impl<'a> SeqBuf<'a> {
    fn as_slice(&self) -> &[u8] {
        match self {
            SeqBuf::Borrowed(s) => s,
            SeqBuf::Owned(v) => v.as_slice(),
        }
    }
}

fn borrow_seq<'py>(obj: &'py Bound<'py, PyAny>) -> PyResult<SeqBuf<'py>> {
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(SeqBuf::Borrowed(b.as_bytes()));
    }
    if let Ok(s) = obj.cast::<PyString>() {
        return Ok(match s.to_cow()? {
            std::borrow::Cow::Borrowed(st) => SeqBuf::Borrowed(st.as_bytes()),
            std::borrow::Cow::Owned(st) => SeqBuf::Owned(st.into_bytes()),
        });
    }
    if let Ok(ba) = obj.cast::<PyByteArray>() {
        return Ok(SeqBuf::Owned(ba.to_vec()));
    }
    if let Ok(v) = obj.extract::<Vec<u8>>() {
        return Ok(SeqBuf::Owned(v));
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, or bytearray for sequence/allele",
    ))
}

fn extract_bytes(obj: &Bound<'_, PyAny>) -> PyResult<Vec<u8>> {
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(b.as_bytes().to_vec());
    }
    if let Ok(s) = obj.cast::<PyString>() {
        return Ok(s.to_cow()?.into_owned().into_bytes());
    }
    if let Ok(ba) = obj.cast::<PyByteArray>() {
        return Ok(ba.to_vec());
    }
    if let Ok(v) = obj.extract::<Vec<u8>>() {
        return Ok(v);
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, or bytearray for sequence/allele",
    ))
}

fn bytes_to_str(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

// ---------------------------------------------------------------------------
// Enums
// ---------------------------------------------------------------------------

/// Normalized, phasing-agnostic genotype class for a single ALT allele.
#[pyclass(name = "Genotype", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyGenotype {
    /// Diploid heterozygous (`0/1`, `0|1`, `1|0`).
    Het,
    /// Diploid homozygous alternate (`1/1`, `1|1`).
    HomAlt,
    /// Haploid alternate (`1`).
    Haploid,
    /// Site-only record (no sample genotype).
    SiteOnly,
    /// Half-call (`./1`), polyploid, or missing genotype.
    Other,
}

impl From<PyGenotype> for hm::Genotype {
    fn from(g: PyGenotype) -> Self {
        match g {
            PyGenotype::Het => hm::Genotype::Het,
            PyGenotype::HomAlt => hm::Genotype::HomAlt,
            PyGenotype::Haploid => hm::Genotype::Haploid,
            PyGenotype::SiteOnly => hm::Genotype::SiteOnly,
            PyGenotype::Other => hm::Genotype::Other,
        }
    }
}

impl From<hm::Genotype> for PyGenotype {
    fn from(g: hm::Genotype) -> Self {
        match g {
            hm::Genotype::Het => PyGenotype::Het,
            hm::Genotype::HomAlt => PyGenotype::HomAlt,
            hm::Genotype::Haploid => PyGenotype::Haploid,
            hm::Genotype::SiteOnly => PyGenotype::SiteOnly,
            hm::Genotype::Other => PyGenotype::Other,
            _ => PyGenotype::Other,
        }
    }
}

/// How genotypes are used when matching haplotypes.
#[pyclass(name = "MatchMode", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyMatchMode {
    /// Diploid/haploid genotype-aware matching.
    Genotype,
    /// Genotype-agnostic matching on a single squashed haplotype.
    Allele,
}

impl From<PyMatchMode> for hm::MatchMode {
    fn from(m: PyMatchMode) -> Self {
        match m {
            PyMatchMode::Genotype => hm::MatchMode::Genotype,
            PyMatchMode::Allele => hm::MatchMode::Allele,
        }
    }
}

/// Which matching levels `Comparator` runs.
#[pyclass(name = "Levels", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyLevels {
    /// Match PASS/PASS at genotype level first, then remaining calls at allele level.
    GenotypeThenAllele,
    /// Only run genotype-level matching.
    Genotype,
    /// Ignore genotypes and match at allele level only.
    Allele,
}

impl From<PyLevels> for hm::Levels {
    fn from(l: PyLevels) -> Self {
        match l {
            PyLevels::GenotypeThenAllele => hm::Levels::GenotypeThenAllele,
            PyLevels::Genotype => hm::Levels::Genotype,
            PyLevels::Allele => hm::Levels::Allele,
        }
    }
}

/// How `Comparator` treats filtered calls (`Call.filtered == True`).
#[pyclass(name = "Filters", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyFilters {
    /// Match PASS/PASS first, then PASS vs filtered, filtered vs PASS, and filtered vs filtered.
    Tiered,
    /// Ignore all filtered calls (they receive `Status.ignored()`).
    PassOnly,
    /// Treat filtered calls the same as PASS calls.
    Ignore,
}

impl From<PyFilters> for hm::Filters {
    fn from(f: PyFilters) -> Self {
        match f {
            PyFilters::Tiered => hm::Filters::Tiered,
            PyFilters::PassOnly => hm::Filters::PassOnly,
            PyFilters::Ignore => hm::Filters::Ignore,
        }
    }
}

/// Level at which a `Group` matched.
#[pyclass(name = "Level", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyLevel {
    /// Both alleles and genotypes agree.
    Genotype,
    /// Alleles agree (genotypes differ, are unknown/Other, or at least one side is filtered).
    Allele,
}

impl From<hm::Level> for PyLevel {
    fn from(l: hm::Level) -> Self {
        match l {
            hm::Level::Genotype => PyLevel::Genotype,
            hm::Level::Allele => PyLevel::Allele,
        }
    }
}

/// Reason a haplotype cluster could not be evaluated.
#[pyclass(name = "SkipReason", eq, eq_int, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PySkipReason {
    /// Exceeded `max_side_variants`, `max_cluster_span`, or `max_states`.
    TooLarge,
    /// One or more candidate variants had a `ref_allele` that did not match the reference.
    RefMismatch,
    /// The cluster window extended past the end of the reference sequence.
    OutOfBounds,
}

impl From<hm::SkipReason> for PySkipReason {
    fn from(r: hm::SkipReason) -> Self {
        match r {
            hm::SkipReason::TooLarge => PySkipReason::TooLarge,
            hm::SkipReason::RefMismatch => PySkipReason::RefMismatch,
            hm::SkipReason::OutOfBounds => PySkipReason::OutOfBounds,
        }
    }
}

impl From<PySkipReason> for hm::SkipReason {
    fn from(r: PySkipReason) -> Self {
        match r {
            PySkipReason::TooLarge => hm::SkipReason::TooLarge,
            PySkipReason::RefMismatch => hm::SkipReason::RefMismatch,
            PySkipReason::OutOfBounds => hm::SkipReason::OutOfBounds,
        }
    }
}

// ---------------------------------------------------------------------------
// Input records: Call, Variant, ContextGroup, Context
// ---------------------------------------------------------------------------

/// One ALT allele of a VCF record (split multi-allelic records first).
#[pyclass(name = "Call", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyCall {
    #[pyo3(get)]
    pub pos: u64,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    #[pyo3(get)]
    pub gt: PyGenotype,
    #[pyo3(get)]
    pub filtered: bool,
}

impl PyCall {
    fn as_rust(&self) -> hm::Call<'_> {
        self.as_rust_with_offset(0)
    }

    fn as_rust_with_offset(&self, seq_offset: u64) -> hm::Call<'_> {
        hm::Call::new(
            self.pos - seq_offset,
            &self.ref_allele,
            &self.alt_allele,
            self.gt.into(),
        )
        .filtered(self.filtered)
    }
}

fn check_call_offsets(calls: &[PyCall], seq_offset: u64) -> PyResult<()> {
    if seq_offset == 0 {
        return Ok(());
    }
    for c in calls {
        if c.pos < seq_offset {
            return Err(PyValueError::new_err(format!(
                "call pos ({}) is less than seq_offset ({})",
                c.pos, seq_offset
            )));
        }
    }
    Ok(())
}

#[pymethods]
impl PyCall {
    #[new]
    #[pyo3(signature = (pos, ref_allele, alt_allele, gt, filtered = false))]
    fn new(
        pos: u64,
        ref_allele: &Bound<'_, PyAny>,
        alt_allele: &Bound<'_, PyAny>,
        gt: PyGenotype,
        filtered: bool,
    ) -> PyResult<Self> {
        Ok(Self {
            pos,
            ref_allele: extract_bytes(ref_allele)?,
            alt_allele: extract_bytes(alt_allele)?,
            gt,
            filtered,
        })
    }

    #[getter]
    fn ref_allele(&self) -> String {
        bytes_to_str(&self.ref_allele)
    }

    #[getter]
    fn alt_allele(&self) -> String {
        bytes_to_str(&self.alt_allele)
    }

    fn __repr__(&self) -> String {
        format!(
            "Call(pos={}, ref_allele={:?}, alt_allele={:?}, gt=Genotype.{:?}, filtered={})",
            self.pos,
            bytes_to_str(&self.ref_allele),
            bytes_to_str(&self.alt_allele),
            self.gt,
            if self.filtered { "True" } else { "False" },
        )
    }
}

/// A 0-based variant allele on one side (A or B) for low-level `Matcher` calls.
#[pyclass(name = "Variant", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyVariant {
    #[pyo3(get)]
    pub pos: u64,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    #[pyo3(get)]
    pub gt: PyGenotype,
    #[pyo3(get)]
    pub shared_id: Option<usize>,
}

impl PyVariant {
    fn as_rust_with_offset(&self, seq_offset: u64) -> hm::Variant<'_> {
        let v = hm::Variant::new(
            self.pos - seq_offset,
            &self.ref_allele,
            &self.alt_allele,
            self.gt.into(),
        );
        match self.shared_id {
            Some(id) => v.with_shared_id(id),
            None => v,
        }
    }
}

fn check_variant_offsets(vars: &[PyVariant], seq_offset: u64) -> PyResult<()> {
    if seq_offset == 0 {
        return Ok(());
    }
    for v in vars {
        if v.pos < seq_offset {
            return Err(PyValueError::new_err(format!(
                "variant pos ({}) is less than seq_offset ({})",
                v.pos, seq_offset
            )));
        }
    }
    Ok(())
}

#[pymethods]
impl PyVariant {
    #[new]
    #[pyo3(signature = (pos, ref_allele, alt_allele, gt, shared_id = None))]
    fn new(
        pos: u64,
        ref_allele: &Bound<'_, PyAny>,
        alt_allele: &Bound<'_, PyAny>,
        gt: PyGenotype,
        shared_id: Option<usize>,
    ) -> PyResult<Self> {
        Ok(Self {
            pos,
            ref_allele: extract_bytes(ref_allele)?,
            alt_allele: extract_bytes(alt_allele)?,
            gt,
            shared_id,
        })
    }

    #[getter]
    fn ref_allele(&self) -> String {
        bytes_to_str(&self.ref_allele)
    }

    #[getter]
    fn alt_allele(&self) -> String {
        bytes_to_str(&self.alt_allele)
    }

    fn __repr__(&self) -> String {
        match self.shared_id {
            Some(id) => format!(
                "Variant(pos={}, ref_allele={:?}, alt_allele={:?}, gt=Genotype.{:?}, shared_id={})",
                self.pos,
                bytes_to_str(&self.ref_allele),
                bytes_to_str(&self.alt_allele),
                self.gt,
                id,
            ),
            None => format!(
                "Variant(pos={}, ref_allele={:?}, alt_allele={:?}, gt=Genotype.{:?})",
                self.pos,
                bytes_to_str(&self.ref_allele),
                bytes_to_str(&self.alt_allele),
                self.gt,
            ),
        }
    }
}

/// An atomic group of variants matched by an earlier reconciliation pass.
#[pyclass(name = "ContextGroup", eq, from_py_object)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PyContextGroup {
    #[pyo3(get)]
    pub a: Vec<PyVariant>,
    #[pyo3(get)]
    pub b: Vec<PyVariant>,
}

#[pymethods]
impl PyContextGroup {
    #[new]
    #[pyo3(signature = (a = Vec::new(), b = Vec::new()))]
    fn new(a: Vec<PyVariant>, b: Vec<PyVariant>) -> Self {
        Self { a, b }
    }

    fn __repr__(&self) -> String {
        format!("ContextGroup(a={:?}, b={:?})", self.a, self.b)
    }
}

/// Background variants already present on A's and B's haplotypes.
#[pyclass(name = "Context", eq, from_py_object)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PyContext {
    #[pyo3(get)]
    pub a: Vec<PyVariant>,
    #[pyo3(get)]
    pub b: Vec<PyVariant>,
    #[pyo3(get)]
    pub groups: Vec<PyContextGroup>,
}

#[pymethods]
impl PyContext {
    #[new]
    #[pyo3(signature = (a = Vec::new(), b = Vec::new(), groups = Vec::new()))]
    fn new(a: Vec<PyVariant>, b: Vec<PyVariant>, groups: Vec<PyContextGroup>) -> Self {
        Self { a, b, groups }
    }

    fn __repr__(&self) -> String {
        format!(
            "Context(a={:?}, b={:?}, groups={:?})",
            self.a, self.b, self.groups
        )
    }
}

// ---------------------------------------------------------------------------
// Comparator result types: Status, Group, StepStats, Metrics, Comparison
// ---------------------------------------------------------------------------

/// Per-call outcome in `Comparison`.
#[pyclass(name = "Status", eq, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PyStatus {
    inner: hm::Status,
}

impl From<hm::Status> for PyStatus {
    fn from(inner: hm::Status) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl PyStatus {
    #[classmethod]
    fn matched(_cls: &Bound<'_, pyo3::types::PyType>, group_id: usize) -> Self {
        Self {
            inner: hm::Status::Matched(group_id),
        }
    }

    #[classmethod]
    fn unmatched(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        Self {
            inner: hm::Status::Unmatched,
        }
    }

    #[classmethod]
    fn unevaluated(_cls: &Bound<'_, pyo3::types::PyType>, reason: PySkipReason) -> Self {
        Self {
            inner: hm::Status::Unevaluated(reason.into()),
        }
    }

    #[classmethod]
    fn ignored(_cls: &Bound<'_, pyo3::types::PyType>) -> Self {
        Self {
            inner: hm::Status::Ignored,
        }
    }

    #[getter]
    fn kind(&self) -> &'static str {
        match self.inner {
            hm::Status::Matched(_) => "matched",
            hm::Status::Unmatched => "unmatched",
            hm::Status::Unevaluated(_) => "unevaluated",
            hm::Status::Ignored => "ignored",
        }
    }

    #[getter]
    fn group_id(&self) -> Option<usize> {
        match self.inner {
            hm::Status::Matched(id) => Some(id),
            _ => None,
        }
    }

    #[getter]
    fn skip_reason(&self) -> Option<PySkipReason> {
        match self.inner {
            hm::Status::Unevaluated(r) => Some(r.into()),
            _ => None,
        }
    }

    #[getter]
    fn is_matched(&self) -> bool {
        matches!(self.inner, hm::Status::Matched(_))
    }

    #[getter]
    fn is_unmatched(&self) -> bool {
        matches!(self.inner, hm::Status::Unmatched)
    }

    #[getter]
    fn is_unevaluated(&self) -> bool {
        matches!(self.inner, hm::Status::Unevaluated(_))
    }

    #[getter]
    fn is_ignored(&self) -> bool {
        matches!(self.inner, hm::Status::Ignored)
    }

    fn __repr__(&self) -> String {
        match self.inner {
            hm::Status::Matched(id) => format!("Status.matched({})", id),
            hm::Status::Unmatched => "Status.unmatched()".to_string(),
            hm::Status::Unevaluated(r) => {
                format!("Status.unevaluated(SkipReason.{:?})", PySkipReason::from(r))
            }
            hm::Status::Ignored => "Status.ignored()".to_string(),
        }
    }
}

/// A matched group of A and B calls (either a 1:1 exact key match or an N:M haplotype match).
#[pyclass(name = "Group", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyGroup {
    #[pyo3(get)]
    pub a: Vec<usize>,
    #[pyo3(get)]
    pub b: Vec<usize>,
    #[pyo3(get)]
    pub level: PyLevel,
    #[pyo3(get)]
    pub exact: bool,
    #[pyo3(get)]
    pub tied: bool,
}

impl From<&hm::Group> for PyGroup {
    fn from(g: &hm::Group) -> Self {
        Self {
            a: g.a.clone(),
            b: g.b.clone(),
            level: g.level.into(),
            exact: g.exact,
            tied: g.tied,
        }
    }
}

#[pymethods]
impl PyGroup {
    fn __repr__(&self) -> String {
        format!(
            "Group(a={:?}, b={:?}, level=Level.{:?}, exact={}, tied={})",
            self.a,
            self.b,
            self.level,
            if self.exact { "True" } else { "False" },
            if self.tied { "True" } else { "False" },
        )
    }
}

/// Diagnostics for one haplotype reconciliation step executed by `Comparator.compare_contig`.
#[pyclass(name = "StepStats", eq, from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PyStepStats {
    #[pyo3(get)]
    pub level: PyLevel,
    #[pyo3(get)]
    pub a_filtered: bool,
    #[pyo3(get)]
    pub b_filtered: bool,
    #[pyo3(get)]
    pub candidates_a: usize,
    #[pyo3(get)]
    pub candidates_b: usize,
    #[pyo3(get)]
    pub clusters_evaluated: usize,
    #[pyo3(get)]
    pub matched_clusters: usize,
    #[pyo3(get)]
    pub matched_a: usize,
    #[pyo3(get)]
    pub matched_b: usize,
    #[pyo3(get)]
    pub skipped_too_large: usize,
    #[pyo3(get)]
    pub skipped_ref_mismatch: usize,
    #[pyo3(get)]
    pub skipped_out_of_bounds: usize,
    #[pyo3(get)]
    pub unevaluated_a: usize,
    #[pyo3(get)]
    pub unevaluated_b: usize,
}

impl From<hm::StepStats> for PyStepStats {
    fn from(s: hm::StepStats) -> Self {
        Self {
            level: s.level.into(),
            a_filtered: s.a_filtered,
            b_filtered: s.b_filtered,
            candidates_a: s.candidates_a,
            candidates_b: s.candidates_b,
            clusters_evaluated: s.clusters_evaluated,
            matched_clusters: s.matched_clusters,
            matched_a: s.matched_a,
            matched_b: s.matched_b,
            skipped_too_large: s.skipped_too_large,
            skipped_ref_mismatch: s.skipped_ref_mismatch,
            skipped_out_of_bounds: s.skipped_out_of_bounds,
            unevaluated_a: s.unevaluated_a,
            unevaluated_b: s.unevaluated_b,
        }
    }
}

#[pymethods]
impl PyStepStats {
    fn __repr__(&self) -> String {
        format!(
            "StepStats(level=Level.{:?}, a_filtered={}, b_filtered={}, candidates_a={}, candidates_b={}, clusters_evaluated={}, matched_clusters={}, matched_a={}, matched_b={})",
            self.level,
            self.a_filtered,
            self.b_filtered,
            self.candidates_a,
            self.candidates_b,
            self.clusters_evaluated,
            self.matched_clusters,
            self.matched_a,
            self.matched_b,
        )
    }
}

/// Precision, recall, and F1 summary counts over PASS calls.
#[pyclass(name = "Metrics", eq, from_py_object)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PyMetrics {
    inner: hm::Metrics,
}

impl From<hm::Metrics> for PyMetrics {
    fn from(inner: hm::Metrics) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl PyMetrics {
    #[new]
    #[pyo3(signature = (
        tp_a = 0,
        tp_b = 0,
        allele_tp_a = 0,
        allele_tp_b = 0,
        a_total = 0,
        b_total = 0,
        unevaluated_a = 0,
        unevaluated_b = 0,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        tp_a: u64,
        tp_b: u64,
        allele_tp_a: u64,
        allele_tp_b: u64,
        a_total: u64,
        b_total: u64,
        unevaluated_a: u64,
        unevaluated_b: u64,
    ) -> Self {
        Self {
            inner: hm::Metrics {
                tp_a,
                tp_b,
                allele_tp_a,
                allele_tp_b,
                a_total,
                b_total,
                unevaluated_a,
                unevaluated_b,
            },
        }
    }

    #[getter]
    fn tp_a(&self) -> u64 {
        self.inner.tp_a
    }
    #[getter]
    fn tp_b(&self) -> u64 {
        self.inner.tp_b
    }
    #[getter]
    fn allele_tp_a(&self) -> u64 {
        self.inner.allele_tp_a
    }
    #[getter]
    fn allele_tp_b(&self) -> u64 {
        self.inner.allele_tp_b
    }
    #[getter]
    fn a_total(&self) -> u64 {
        self.inner.a_total
    }
    #[getter]
    fn b_total(&self) -> u64 {
        self.inner.b_total
    }
    #[getter]
    fn unevaluated_a(&self) -> u64 {
        self.inner.unevaluated_a
    }
    #[getter]
    fn unevaluated_b(&self) -> u64 {
        self.inner.unevaluated_b
    }

    fn fn_count(&self) -> u64 {
        self.inner.fn_count()
    }
    fn fp_count(&self) -> u64 {
        self.inner.fp_count()
    }
    fn recall(&self) -> Option<f64> {
        self.inner.recall()
    }
    fn precision(&self) -> Option<f64> {
        self.inner.precision()
    }
    fn f1(&self) -> Option<f64> {
        self.inner.f1()
    }
    fn allele_fn_count(&self) -> u64 {
        self.inner.allele_fn_count()
    }
    fn allele_fp_count(&self) -> u64 {
        self.inner.allele_fp_count()
    }
    fn allele_recall(&self) -> Option<f64> {
        self.inner.allele_recall()
    }
    fn allele_precision(&self) -> Option<f64> {
        self.inner.allele_precision()
    }
    fn allele_f1(&self) -> Option<f64> {
        self.inner.allele_f1()
    }

    fn __add__(&self, rhs: &PyMetrics) -> PyMetrics {
        PyMetrics {
            inner: self.inner + rhs.inner,
        }
    }

    fn __iadd__(&mut self, rhs: &PyMetrics) {
        self.inner += rhs.inner;
    }

    fn __repr__(&self) -> String {
        format!(
            "Metrics(tp_a={}, tp_b={}, allele_tp_a={}, allele_tp_b={}, a_total={}, b_total={}, unevaluated_a={}, unevaluated_b={})",
            self.inner.tp_a,
            self.inner.tp_b,
            self.inner.allele_tp_a,
            self.inner.allele_tp_b,
            self.inner.a_total,
            self.inner.b_total,
            self.inner.unevaluated_a,
            self.inner.unevaluated_b,
        )
    }
}

/// Whole-contig comparison result returned by `Comparator.compare_contig`.
#[pyclass(name = "Comparison", eq, skip_from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyComparison {
    inner: hm::Comparison,
}

#[pymethods]
impl PyComparison {
    #[getter]
    fn a(&self) -> Vec<PyStatus> {
        self.inner.a.iter().copied().map(PyStatus::from).collect()
    }

    #[getter]
    fn b(&self) -> Vec<PyStatus> {
        self.inner.b.iter().copied().map(PyStatus::from).collect()
    }

    #[getter]
    fn groups(&self) -> Vec<PyGroup> {
        self.inner.groups.iter().map(PyGroup::from).collect()
    }

    #[getter]
    fn steps(&self) -> Vec<PyStepStats> {
        self.inner
            .steps
            .iter()
            .copied()
            .map(PyStepStats::from)
            .collect()
    }

    /// Compute precision/recall/F1 counts over PASS calls.
    fn metrics(&self, a: Vec<PyCall>, b: Vec<PyCall>) -> PyResult<PyMetrics> {
        if a.len() != self.inner.a.len() {
            return Err(PyValueError::new_err(format!(
                "a length ({}) must match Comparison.a ({})",
                a.len(),
                self.inner.a.len()
            )));
        }
        if b.len() != self.inner.b.len() {
            return Err(PyValueError::new_err(format!(
                "b length ({}) must match Comparison.b ({})",
                b.len(),
                self.inner.b.len()
            )));
        }
        let a_calls: Vec<hm::Call<'_>> = a.iter().map(PyCall::as_rust).collect();
        let b_calls: Vec<hm::Call<'_>> = b.iter().map(PyCall::as_rust).collect();
        Ok(self.inner.metrics(&a_calls, &b_calls).into())
    }

    fn __repr__(&self) -> String {
        format!(
            "Comparison(a_len={}, b_len={}, groups={}, steps={})",
            self.inner.a.len(),
            self.inner.b.len(),
            self.inner.groups.len(),
            self.inner.steps.len(),
        )
    }
}

// ---------------------------------------------------------------------------
// Matcher result types: Match, SkippedCluster, ContigResult, ClusterOutcome
// ---------------------------------------------------------------------------

/// A reconciled haplotype equivalence between non-empty subsets of A and B variants.
#[pyclass(name = "Match", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyMatch {
    #[pyo3(get)]
    pub a: Vec<usize>,
    #[pyo3(get)]
    pub b: Vec<usize>,
    #[pyo3(get)]
    pub alternatives: Vec<(Vec<usize>, Vec<usize>)>,
    #[pyo3(get)]
    pub tied: bool,
}

impl From<hm::Match> for PyMatch {
    fn from(m: hm::Match) -> Self {
        Self {
            a: m.a,
            b: m.b,
            alternatives: m.alternatives,
            tied: m.tied,
        }
    }
}

#[pymethods]
impl PyMatch {
    fn is_tied(&self) -> bool {
        self.tied
    }

    fn __repr__(&self) -> String {
        format!(
            "Match(a={:?}, b={:?}, tied={}, alternatives={})",
            self.a,
            self.b,
            if self.tied { "True" } else { "False" },
            self.alternatives.len(),
        )
    }
}

/// A cluster that could not be evaluated during `Matcher.reconcile_contig`.
#[pyclass(name = "SkippedCluster", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PySkippedCluster {
    #[pyo3(get)]
    pub reason: PySkipReason,
    #[pyo3(get)]
    pub span: (u64, u64),
    #[pyo3(get)]
    pub a: Vec<usize>,
    #[pyo3(get)]
    pub b: Vec<usize>,
}

impl From<hm::SkippedCluster> for PySkippedCluster {
    fn from(s: hm::SkippedCluster) -> Self {
        Self {
            reason: s.reason.into(),
            span: s.span,
            a: s.a,
            b: s.b,
        }
    }
}

#[pymethods]
impl PySkippedCluster {
    fn __repr__(&self) -> String {
        format!(
            "SkippedCluster(reason=SkipReason.{:?}, span={:?}, a={:?}, b={:?})",
            self.reason, self.span, self.a, self.b
        )
    }
}

/// Result of reconciling a full contig with `Matcher`.
#[pyclass(name = "ContigResult", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyContigResult {
    #[pyo3(get)]
    pub matches: Vec<PyMatch>,
    #[pyo3(get)]
    pub skipped: Vec<PySkippedCluster>,
    #[pyo3(get)]
    pub clusters_evaluated: usize,
}

impl PyContigResult {
    fn from_shifted(r: hm::ContigResult, seq_offset: u64) -> Self {
        Self {
            matches: r.matches.into_iter().map(PyMatch::from).collect(),
            skipped: r
                .skipped
                .into_iter()
                .map(|mut s| {
                    s.span = (s.span.0 + seq_offset, s.span.1 + seq_offset);
                    PySkippedCluster::from(s)
                })
                .collect(),
            clusters_evaluated: r.clusters_evaluated,
        }
    }
}

#[pymethods]
impl PyContigResult {
    fn __repr__(&self) -> String {
        format!(
            "ContigResult(matches={}, skipped={}, clusters_evaluated={})",
            self.matches.len(),
            self.skipped.len(),
            self.clusters_evaluated,
        )
    }
}

/// Outcome of evaluating a single local haplotype cluster.
#[pyclass(name = "ClusterOutcome", eq, from_py_object)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyClusterOutcome {
    kind: &'static str,
    matched: Option<PyMatch>,
    skip_reason: Option<PySkipReason>,
}

impl From<hm::ClusterOutcome> for PyClusterOutcome {
    fn from(o: hm::ClusterOutcome) -> Self {
        match o {
            hm::ClusterOutcome::Matched(m) => Self {
                kind: "matched",
                matched: Some(m.into()),
                skip_reason: None,
            },
            hm::ClusterOutcome::NoMatch => Self {
                kind: "no_match",
                matched: None,
                skip_reason: None,
            },
            hm::ClusterOutcome::Skipped(r) => Self {
                kind: "skipped",
                matched: None,
                skip_reason: Some(r.into()),
            },
        }
    }
}

#[pymethods]
impl PyClusterOutcome {
    #[getter]
    fn kind(&self) -> &'static str {
        self.kind
    }

    #[getter(r#match)]
    fn matched(&self) -> Option<PyMatch> {
        self.matched.clone()
    }

    #[getter]
    fn skip_reason(&self) -> Option<PySkipReason> {
        self.skip_reason
    }

    #[getter]
    fn is_matched(&self) -> bool {
        self.matched.is_some()
    }

    #[getter]
    fn is_no_match(&self) -> bool {
        self.kind == "no_match"
    }

    #[getter]
    fn is_skipped(&self) -> bool {
        self.skip_reason.is_some()
    }

    fn __repr__(&self) -> String {
        if let Some(m) = &self.matched {
            format!("ClusterOutcome(matched={})", m.__repr__())
        } else if let Some(r) = self.skip_reason {
            format!("ClusterOutcome(skipped=SkipReason.{:?})", r)
        } else {
            "ClusterOutcome(no_match)".to_string()
        }
    }
}

// ---------------------------------------------------------------------------
// Matcher & Comparator
// ---------------------------------------------------------------------------

/// Configurable local haplotype matcher.
#[pyclass(name = "Matcher", from_py_object)]
#[derive(Debug, Clone)]
pub struct PyMatcher {
    inner: hm::Matcher,
}

#[pymethods]
impl PyMatcher {
    #[new]
    #[pyo3(signature = (
        mode = PyMatchMode::Genotype,
        *,
        window_bp = hm::DEFAULT_WINDOW_BP,
        max_states = hm::DEFAULT_MAX_STATES,
        max_side_variants = hm::DEFAULT_MAX_SIDE_VARIANTS,
        max_cluster_span = hm::DEFAULT_MAX_CLUSTER_SPAN,
        max_alternatives = hm::DEFAULT_MAX_ALTERNATIVES,
    ))]
    fn new(
        mode: PyMatchMode,
        window_bp: u64,
        max_states: usize,
        max_side_variants: usize,
        max_cluster_span: u64,
        max_alternatives: usize,
    ) -> Self {
        let inner = hm::Matcher::new(mode.into())
            .window_bp(window_bp)
            .max_states(max_states)
            .max_side_variants(max_side_variants)
            .max_cluster_span(max_cluster_span)
            .max_alternatives(max_alternatives);
        Self { inner }
    }

    /// Cluster and reconcile variants across a contig given its reference sequence.
    ///
    /// If `seq` is a slice starting at 0-based coordinate `seq_offset`, pass `seq_offset` so
    /// variant positions are shifted relative to `seq` (and any skipped cluster spans are
    /// reported in original coordinates).
    #[pyo3(signature = (seq, a, b, seq_offset = 0))]
    fn reconcile_contig(
        &self,
        py: Python<'_>,
        seq: &Bound<'_, PyAny>,
        a: Vec<PyVariant>,
        b: Vec<PyVariant>,
        seq_offset: u64,
    ) -> PyResult<PyContigResult> {
        check_variant_offsets(&a, seq_offset)?;
        check_variant_offsets(&b, seq_offset)?;
        let seq_buf = borrow_seq(seq)?;
        let seq_slice = seq_buf.as_slice();
        let matcher = self.inner.clone();
        let res = py.detach(move || {
            let a_vars: Vec<hm::Variant<'_>> = a
                .iter()
                .map(|v| v.as_rust_with_offset(seq_offset))
                .collect();
            let b_vars: Vec<hm::Variant<'_>> = b
                .iter()
                .map(|v| v.as_rust_with_offset(seq_offset))
                .collect();
            matcher.reconcile_contig(seq_slice, &a_vars, &b_vars)
        });
        Ok(PyContigResult::from_shifted(res, seq_offset))
    }

    /// Cluster and reconcile variants across a contig while applying background `Context`.
    ///
    /// If `seq` is a slice starting at 0-based coordinate `seq_offset`, pass `seq_offset` so
    /// variant and context positions are shifted relative to `seq` (and any skipped cluster
    /// spans are reported in original coordinates).
    #[pyo3(signature = (seq, a, b, ctx, seq_offset = 0))]
    fn reconcile_contig_with_context(
        &self,
        py: Python<'_>,
        seq: &Bound<'_, PyAny>,
        a: Vec<PyVariant>,
        b: Vec<PyVariant>,
        ctx: PyContext,
        seq_offset: u64,
    ) -> PyResult<PyContigResult> {
        check_variant_offsets(&a, seq_offset)?;
        check_variant_offsets(&b, seq_offset)?;
        check_variant_offsets(&ctx.a, seq_offset)?;
        check_variant_offsets(&ctx.b, seq_offset)?;
        for g in &ctx.groups {
            check_variant_offsets(&g.a, seq_offset)?;
            check_variant_offsets(&g.b, seq_offset)?;
        }
        let seq_buf = borrow_seq(seq)?;
        let seq_slice = seq_buf.as_slice();
        let matcher = self.inner.clone();
        let res = py.detach(move || {
            let a_vars: Vec<hm::Variant<'_>> = a
                .iter()
                .map(|v| v.as_rust_with_offset(seq_offset))
                .collect();
            let b_vars: Vec<hm::Variant<'_>> = b
                .iter()
                .map(|v| v.as_rust_with_offset(seq_offset))
                .collect();
            let rust_ctx = hm::Context {
                a: ctx
                    .a
                    .iter()
                    .map(|v| v.as_rust_with_offset(seq_offset))
                    .collect(),
                b: ctx
                    .b
                    .iter()
                    .map(|v| v.as_rust_with_offset(seq_offset))
                    .collect(),
                groups: ctx
                    .groups
                    .iter()
                    .map(|g| hm::ContextGroup {
                        a: g.a
                            .iter()
                            .map(|v| v.as_rust_with_offset(seq_offset))
                            .collect(),
                        b: g.b
                            .iter()
                            .map(|v| v.as_rust_with_offset(seq_offset))
                            .collect(),
                    })
                    .collect(),
            };
            matcher.reconcile_contig_with_context(seq_slice, &a_vars, &b_vars, &rust_ctx)
        });
        Ok(PyContigResult::from_shifted(res, seq_offset))
    }

    /// Reconcile a single local window `[ref_start, ref_start + len(ref_seq))`.
    fn reconcile_cluster(
        &self,
        py: Python<'_>,
        ref_start: u64,
        ref_seq: &Bound<'_, PyAny>,
        a: Vec<PyVariant>,
        b: Vec<PyVariant>,
    ) -> PyResult<PyClusterOutcome> {
        let seq_buf = borrow_seq(ref_seq)?;
        let seq_slice = seq_buf.as_slice();
        let matcher = self.inner.clone();
        let res = py.detach(move || {
            let a_vars: Vec<hm::Variant<'_>> =
                a.iter().map(|v| v.as_rust_with_offset(0)).collect();
            let b_vars: Vec<hm::Variant<'_>> =
                b.iter().map(|v| v.as_rust_with_offset(0)).collect();
            matcher.reconcile_cluster(ref_start, seq_slice, &a_vars, &b_vars)
        });
        Ok(res.into())
    }
}

/// Whole-contig variant comparator that pairs exact keys, manages background context,
/// and runs tiered genotype/allele/filter haplotype reconciliation passes.
#[pyclass(name = "Comparator", skip_from_py_object)]
#[derive(Debug, Clone)]
pub struct PyComparator {
    inner: hm::Comparator,
}

#[pymethods]
impl PyComparator {
    #[new]
    #[pyo3(signature = (
        *,
        levels = PyLevels::GenotypeThenAllele,
        filters = PyFilters::Tiered,
        matcher = None,
        window_bp = None,
        max_states = None,
        max_side_variants = None,
        max_cluster_span = None,
        max_alternatives = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        levels: PyLevels,
        filters: PyFilters,
        matcher: Option<PyMatcher>,
        window_bp: Option<u64>,
        max_states: Option<usize>,
        max_side_variants: Option<usize>,
        max_cluster_span: Option<u64>,
        max_alternatives: Option<usize>,
    ) -> Self {
        let mut comp = hm::Comparator::new()
            .levels(levels.into())
            .filters(filters.into());
        let has_override = window_bp.is_some()
            || max_states.is_some()
            || max_side_variants.is_some()
            || max_cluster_span.is_some()
            || max_alternatives.is_some();
        if matcher.is_some() || has_override {
            let mut m = matcher
                .map(|pm| pm.inner)
                .unwrap_or_else(|| hm::Matcher::new(hm::MatchMode::Genotype).max_alternatives(0));
            if let Some(v) = window_bp {
                m = m.window_bp(v);
            }
            if let Some(v) = max_states {
                m = m.max_states(v);
            }
            if let Some(v) = max_side_variants {
                m = m.max_side_variants(v);
            }
            if let Some(v) = max_cluster_span {
                m = m.max_cluster_span(v);
            }
            if let Some(v) = max_alternatives {
                m = m.max_alternatives(v);
            }
            comp = comp.matcher(m);
        }
        Self { inner: comp }
    }

    /// Compare all calls from A and B on a single contig against reference sequence `seq`.
    ///
    /// If `seq` is a slice starting at 0-based coordinate `seq_offset`, pass `seq_offset` so
    /// call positions are shifted relative to `seq`.
    #[pyo3(signature = (seq, a, b, seq_offset = 0))]
    fn compare_contig(
        &self,
        py: Python<'_>,
        seq: &Bound<'_, PyAny>,
        a: Vec<PyCall>,
        b: Vec<PyCall>,
        seq_offset: u64,
    ) -> PyResult<PyComparison> {
        check_call_offsets(&a, seq_offset)?;
        check_call_offsets(&b, seq_offset)?;
        let seq_buf = borrow_seq(seq)?;
        let seq_slice = seq_buf.as_slice();
        let comp = self.inner.clone();
        let res = py.detach(move || {
            let a_calls: Vec<hm::Call<'_>> = a
                .iter()
                .map(|c| c.as_rust_with_offset(seq_offset))
                .collect();
            let b_calls: Vec<hm::Call<'_>> = b
                .iter()
                .map(|c| c.as_rust_with_offset(seq_offset))
                .collect();
            comp.compare_contig(seq_slice, &a_calls, &b_calls)
        });
        Ok(PyComparison { inner: res })
    }
}

// ---------------------------------------------------------------------------
// Repeat utilities submodule
// ---------------------------------------------------------------------------

/// Returns `True` if `alt` is a VCF symbolic allele (`*`, `<DEL>`, breakend `[` / `]`).
#[pyfunction]
fn is_symbolic(alt: &Bound<'_, PyAny>) -> PyResult<bool> {
    let b = borrow_seq(alt)?;
    Ok(hm::repeat::is_symbolic(b.as_slice()))
}

/// Parsimoniously trim a variant allele pair (right-trim common suffix, then left-trim common
/// prefix while keeping at least 1 base in both alleles, ASCII case-insensitive).
#[pyfunction]
fn trim(
    pos: u64,
    ref_allele: &Bound<'_, PyAny>,
    alt_allele: &Bound<'_, PyAny>,
) -> PyResult<(u64, String, String)> {
    let r = borrow_seq(ref_allele)?;
    let a = borrow_seq(alt_allele)?;
    let (new_pos, new_ref, new_alt) = hm::repeat::trim(pos, r.as_slice(), a.as_slice());
    Ok((new_pos, bytes_to_str(new_ref), bytes_to_str(new_alt)))
}

/// Unpadded 0-based reference interval `(lo, hi)` a pure indel can slide across without changing
/// the haplotype it produces. Returns `None` for non-pure-indels or out-of-bounds coordinates.
#[pyfunction]
#[pyo3(signature = (seq, pos, ref_allele, alt_allele, seq_offset = 0))]
fn repeat_span(
    seq: &Bound<'_, PyAny>,
    pos: u64,
    ref_allele: &Bound<'_, PyAny>,
    alt_allele: &Bound<'_, PyAny>,
    seq_offset: u64,
) -> PyResult<Option<(u64, u64)>> {
    let s = borrow_seq(seq)?;
    let r = borrow_seq(ref_allele)?;
    let a = borrow_seq(alt_allele)?;
    let Some(rel_pos) = pos.checked_sub(seq_offset) else {
        return Ok(None);
    };
    Ok(
        hm::repeat::repeat_span(s.as_slice(), rel_pos, r.as_slice(), a.as_slice())
            .map(|(lo, hi)| (lo + seq_offset, hi + seq_offset)),
    )
}

/// 0-based reference interval an indel can slide across, padded by one anchor base on each side.
/// Non-indels return their own reference span.
#[pyfunction]
#[pyo3(signature = (seq, pos, ref_allele, alt_allele, seq_offset = 0))]
fn flex_span(
    seq: &Bound<'_, PyAny>,
    pos: u64,
    ref_allele: &Bound<'_, PyAny>,
    alt_allele: &Bound<'_, PyAny>,
    seq_offset: u64,
) -> PyResult<(u64, u64)> {
    let s = borrow_seq(seq)?;
    let r = borrow_seq(ref_allele)?;
    let a = borrow_seq(alt_allele)?;
    let Some(rel_pos) = pos.checked_sub(seq_offset) else {
        let len = r.as_slice().len().max(1) as u64;
        return Ok((pos, pos + len));
    };
    let (lo, hi) = hm::repeat::flex_span(s.as_slice(), rel_pos, r.as_slice(), a.as_slice());
    Ok((lo + seq_offset, hi + seq_offset))
}

/// Canonical (maximally left-shifted) minimal edit `(start, end, replacement)` for a pure indel,
/// with uppercased replacement bases. Returns `None` for non-pure-indels, out-of-bounds, or
/// reference mismatch.
#[pyfunction]
#[pyo3(signature = (seq, pos, ref_allele, alt_allele, seq_offset = 0))]
fn canonical_edit(
    seq: &Bound<'_, PyAny>,
    pos: u64,
    ref_allele: &Bound<'_, PyAny>,
    alt_allele: &Bound<'_, PyAny>,
    seq_offset: u64,
) -> PyResult<Option<(u64, u64, String)>> {
    let s = borrow_seq(seq)?;
    let r = borrow_seq(ref_allele)?;
    let a = borrow_seq(alt_allele)?;
    let Some(rel_pos) = pos.checked_sub(seq_offset) else {
        return Ok(None);
    };
    Ok(
        hm::repeat::canonical_edit(s.as_slice(), rel_pos, r.as_slice(), a.as_slice())
            .map(|(lo, hi, repl)| (lo + seq_offset, hi + seq_offset, bytes_to_str(&repl))),
    )
}

#[pymodule]
fn _hapmatch(py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    // Constants
    m.add("DEFAULT_WINDOW_BP", hm::DEFAULT_WINDOW_BP)?;
    m.add("DEFAULT_MAX_SIDE_VARIANTS", hm::DEFAULT_MAX_SIDE_VARIANTS)?;
    m.add("DEFAULT_MAX_STATES", hm::DEFAULT_MAX_STATES)?;
    m.add("DEFAULT_MAX_CLUSTER_SPAN", hm::DEFAULT_MAX_CLUSTER_SPAN)?;
    m.add("DEFAULT_MAX_ALTERNATIVES", hm::DEFAULT_MAX_ALTERNATIVES)?;

    // Enums
    m.add_class::<PyGenotype>()?;
    m.add_class::<PyMatchMode>()?;
    m.add_class::<PyLevels>()?;
    m.add_class::<PyFilters>()?;
    m.add_class::<PyLevel>()?;
    m.add_class::<PySkipReason>()?;

    // Input records
    m.add_class::<PyCall>()?;
    m.add_class::<PyVariant>()?;
    m.add_class::<PyContextGroup>()?;
    m.add_class::<PyContext>()?;

    // Results
    m.add_class::<PyStatus>()?;
    m.add_class::<PyGroup>()?;
    m.add_class::<PyStepStats>()?;
    m.add_class::<PyMetrics>()?;
    m.add_class::<PyComparison>()?;
    m.add_class::<PyMatch>()?;
    m.add_class::<PySkippedCluster>()?;
    m.add_class::<PyContigResult>()?;
    m.add_class::<PyClusterOutcome>()?;

    // Engines
    m.add_class::<PyMatcher>()?;
    m.add_class::<PyComparator>()?;

    // repeat submodule
    let repeat_mod = PyModule::new(py, "repeat")?;
    repeat_mod.add_function(wrap_pyfunction!(is_symbolic, &repeat_mod)?)?;
    repeat_mod.add_function(wrap_pyfunction!(trim, &repeat_mod)?)?;
    repeat_mod.add_function(wrap_pyfunction!(repeat_span, &repeat_mod)?)?;
    repeat_mod.add_function(wrap_pyfunction!(flex_span, &repeat_mod)?)?;
    repeat_mod.add_function(wrap_pyfunction!(canonical_edit, &repeat_mod)?)?;
    m.add_submodule(&repeat_mod)?;

    Ok(())
}
