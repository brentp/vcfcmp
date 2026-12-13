use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;

use crate::region::RegionIndex;
use crate::vaf::format_vaf;
use crate::variant::VarType;

pub const DEFAULT_WIGGLE_FRAC: f64 = 0.25;
pub const DEFAULT_WIGGLE_MAX: f64 = 0.2;
/// Number of fine-grained equal-width bins across `[0.0, 1.0]` for FN/FP marginal VAF histograms.
pub const VAF_HIST_BINS: usize = 100;

const MAX_SCATTER_CONCORDANT: usize = 2_500;
const MAX_SCATTER_MISMATCH: usize = 1_500;
const MAX_TRIAGE_ROWS: usize = 250;

/// Matching strictness mode for Precision/Recall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchMode {
    /// Allele-level matching (ignores genotype mismatches; primary mode for somatic/VAF reports).
    Allele,
    /// Genotype-level matching (requires matching genotypes; secondary comparison mode).
    Genotype,
}

impl MatchMode {
    pub fn as_str(self) -> &'static str {
        match self {
            MatchMode::Allele => "allele",
            MatchMode::Genotype => "genotype",
        }
    }
}

/// Configured VAF bins and bin-edge wiggle parameters.
#[derive(Debug, Clone)]
pub struct VafBins {
    /// Strictly ascending boundaries in `(0.0, 1.0)`, e.g. `[0.05, 0.1, 0.2]`.
    pub edges: Vec<f64>,
    /// Human/TSV labels for each numeric bin plus the final `"NA"` slot.
    pub labels: Vec<String>,
    /// Proportional wiggle around each bin edge (`0.25` in `min(0.2, 0.25 * edge)`).
    pub wiggle_frac: f64,
    /// Maximum wiggle cap (`0.2` in `min(0.2, 0.25 * edge)`).
    pub wiggle_max: f64,
}

impl VafBins {
    pub fn new(edges: Vec<f64>, wiggle_frac: f64, wiggle_max: f64) -> Result<Self> {
        if edges.is_empty() {
            bail!("--vaf-bins must specify at least one boundary in (0, 1), e.g. 0.05,0.1,0.2");
        }
        if !wiggle_frac.is_finite() || wiggle_frac < 0.0 {
            bail!("--vaf-wiggle-frac must be a finite number >= 0 (got {wiggle_frac})");
        }
        if !wiggle_max.is_finite() || wiggle_max < 0.0 {
            bail!("--vaf-wiggle-max must be a finite number >= 0 (got {wiggle_max})");
        }
        let mut prev = 0.0;
        for &e in &edges {
            if !e.is_finite() || e <= 0.0 || e >= 1.0 {
                bail!("VAF bin edge {e} must be strictly between 0 and 1");
            }
            if e <= prev {
                bail!("VAF bin edges must be strictly ascending (got {e} after {prev})");
            }
            prev = e;
        }

        let mut labels = Vec::with_capacity(edges.len() + 2);
        labels.push(format!("<{}", format_vaf(edges[0])));
        for w in edges.windows(2) {
            labels.push(format!("{}-{}", format_vaf(w[0]), format_vaf(w[1])));
        }
        labels.push(format!(">={}", format_vaf(*edges.last().unwrap())));
        labels.push("NA".to_string());

        Ok(Self {
            edges,
            labels,
            wiggle_frac,
            wiggle_max,
        })
    }

    pub fn parse_edges(spec: &str, wiggle_frac: f64, wiggle_max: f64) -> Result<Self> {
        let mut edges = Vec::new();
        for tok in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let v: f64 = tok
                .parse()
                .with_context(|| format!("Invalid VAF bin boundary '{tok}' in '{spec}'"))?;
            edges.push(v);
        }
        Self::new(edges, wiggle_frac, wiggle_max)
    }

    /// Number of bins including the trailing `NA` slot.
    pub fn total_bins(&self) -> usize {
        self.labels.len()
    }

    /// Index of the trailing `NA` bin.
    pub fn na_idx(&self) -> usize {
        self.edges.len() + 1
    }

    /// Number of numeric bins (excluding `NA`).
    pub fn numeric_bins(&self) -> usize {
        self.edges.len() + 1
    }

    /// Wiggle allowance `min(wiggle_max, wiggle_frac * edge)` at a bin boundary.
    pub fn edge_wiggle(&self, edge: f64) -> f64 {
        (self.wiggle_frac * edge).min(self.wiggle_max)
    }

    /// Half-open bin index: `[0, e0)`, `[e0, e1)`, ..., `[e_last, inf)`, or `na_idx` if `None`.
    pub fn bin_index(&self, vaf: Option<f64>) -> usize {
        let Some(v) = vaf else {
            return self.na_idx();
        };
        for (i, &edge) in self.edges.iter().enumerate() {
            if v < edge {
                return i;
            }
        }
        self.edges.len()
    }

    /// Whether numeric `v` lies inside `bin_idx` expanded on both edges by `edge_wiggle`.
    pub fn in_expanded_bin(&self, v: f64, bin_idx: usize) -> bool {
        if bin_idx >= self.numeric_bins() {
            return false;
        }
        const EPS: f64 = 1e-12;
        let lo_ok = if bin_idx == 0 {
            true
        } else {
            let edge = self.edges[bin_idx - 1];
            v + EPS >= edge - self.edge_wiggle(edge)
        };
        let hi_ok = if bin_idx == self.edges.len() {
            true
        } else {
            let edge = self.edges[bin_idx];
            v - EPS <= edge + self.edge_wiggle(edge)
        };
        lo_ok && hi_ok
    }

    /// Classify agreement between truth VAF `a` and query VAF `b`.
    pub fn classify_pair(&self, a: Option<f64>, b: Option<f64>) -> VafAgreement {
        match (a, b) {
            (Some(va), Some(vb)) => {
                let ba = self.bin_index(Some(va));
                let bb = self.bin_index(Some(vb));
                if ba == bb {
                    VafAgreement::ExactBin
                } else if self.in_expanded_bin(vb, ba) && self.in_expanded_bin(va, bb) {
                    VafAgreement::WiggleBin
                } else {
                    VafAgreement::Mismatch
                }
            }
            _ => VafAgreement::Missing,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VafAgreement {
    /// Both VAFs are present and fall in the same bin.
    ExactBin,
    /// Both VAFs are present, fall in different bins, and both lie within the bin-edge wiggle.
    WiggleBin,
    /// Both VAFs are present and fall outside bin-edge wiggle.
    Mismatch,
    /// At least one side lacks a VAF value (cannot evaluate VAF mismatch).
    Missing,
}

impl VafAgreement {
    pub fn is_mismatch(self) -> bool {
        self == VafAgreement::Mismatch
    }
}

/// Counts for one `(var_type, vaf_bin)` cell — or rolled up into a global `ALL` row.
#[derive(Debug, Clone, Copy, Default)]
pub struct BinCounts {
    /// Matched A PASS variants (within wiggle for a specific bin; all matched A PASS for global ALL).
    pub tp_a: u64,
    /// Matched B PASS variants (within wiggle for a specific bin; all matched B PASS for global ALL).
    pub tp_b: u64,
    /// Unmatched A PASS variants (pure variant-level FN; never includes VAF mismatches).
    pub fn_count: u64,
    /// Unmatched B PASS variants (pure variant-level FP; never includes VAF mismatches).
    pub fp_count: u64,
    /// Matched A PASS variants outside bin-edge wiggle (tracked separately from global FN/FP).
    pub vaf_mm_a: u64,
    /// Matched B PASS variants outside bin-edge wiggle (tracked separately from global FN/FP).
    pub vaf_mm_b: u64,
    /// Diagnostic subset counts.
    pub a_pass_b_filt: u64,
    pub a_filt_b_pass: u64,
    pub gt_mismatch_a: u64,
    pub gt_mismatch_b: u64,
}

fn ratio(num: u64, denom: u64) -> Option<f64> {
    (denom > 0).then(|| num as f64 / denom as f64)
}

fn compute_f1(recall: Option<f64>, precision: Option<f64>) -> Option<f64> {
    let (r, p) = (recall?, precision?);
    if r + p == 0.0 {
        Some(0.0)
    } else {
        Some(2.0 * p * r / (p + r))
    }
}

impl BinCounts {
    pub fn is_empty(&self) -> bool {
        self.tp_a == 0
            && self.tp_b == 0
            && self.fn_count == 0
            && self.fp_count == 0
            && self.vaf_mm_a == 0
            && self.vaf_mm_b == 0
    }

    pub fn add_assign(&mut self, rhs: &BinCounts) {
        self.tp_a += rhs.tp_a;
        self.tp_b += rhs.tp_b;
        self.fn_count += rhs.fn_count;
        self.fp_count += rhs.fp_count;
        self.vaf_mm_a += rhs.vaf_mm_a;
        self.vaf_mm_b += rhs.vaf_mm_b;
        self.a_pass_b_filt += rhs.a_pass_b_filt;
        self.a_filt_b_pass += rhs.a_filt_b_pass;
        self.gt_mismatch_a += rhs.gt_mismatch_a;
        self.gt_mismatch_b += rhs.gt_mismatch_b;
    }

    /// Total A PASS variants in this cell (`is_global` determines whether `tp_a` already includes `vaf_mm_a`).
    pub fn a_pass_total(&self, is_global: bool) -> u64 {
        if is_global {
            self.tp_a + self.fn_count
        } else {
            self.tp_a + self.vaf_mm_a + self.fn_count
        }
    }

    /// Total B PASS variants in this cell (`is_global` determines whether `tp_b` already includes `vaf_mm_b`).
    pub fn b_pass_total(&self, is_global: bool) -> u64 {
        if is_global {
            self.tp_b + self.fp_count
        } else {
            self.tp_b + self.vaf_mm_b + self.fp_count
        }
    }

    pub fn recall(&self, is_global: bool) -> Option<f64> {
        ratio(self.tp_a, self.a_pass_total(is_global))
    }

    pub fn precision(&self, is_global: bool) -> Option<f64> {
        ratio(self.tp_b, self.b_pass_total(is_global))
    }

    pub fn f1(&self, is_global: bool) -> Option<f64> {
        compute_f1(self.recall(is_global), self.precision(is_global))
    }
}

/// Counts partitioned across `[SNP, INDEL, MNV, OTHER]` and across all VAF bins (`0..total_bins`).
#[derive(Debug, Clone)]
pub struct TypeVafGrid {
    /// Indexed by `[var_type_idx][vaf_bin_idx]`.
    pub by_type: [Vec<BinCounts>; 4],
}

pub const VAR_TYPE_LABELS: [&str; 4] = ["SNP", "INDEL", "MNV", "OTHER"];

pub fn var_type_index(vt: VarType) -> usize {
    match vt {
        VarType::Snp => 0,
        VarType::Indel => 1,
        VarType::Mnv => 2,
        VarType::Other => 3,
    }
}

impl TypeVafGrid {
    pub fn new(total_bins: usize) -> Self {
        Self {
            by_type: std::array::from_fn(|_| vec![BinCounts::default(); total_bins]),
        }
    }

    pub fn add_grid(&mut self, other: &TypeVafGrid) {
        for t in 0..4 {
            for (dst, src) in self.by_type[t].iter_mut().zip(&other.by_type[t]) {
                dst.add_assign(src);
            }
        }
    }

    /// Bins summed across all 4 variant types (`ALL`).
    pub fn all_types_bins(&self) -> Vec<BinCounts> {
        let n = self.by_type[0].len();
        let mut out = vec![BinCounts::default(); n];
        for t in 0..4 {
            for (dst, src) in out.iter_mut().zip(&self.by_type[t]) {
                dst.add_assign(src);
            }
        }
        out
    }

    /// Global `ALL` VAF rollup for a slice of per-bin counts.
    /// Global `tp_a`/`tp_b` include VAF mismatches so global Recall/Precision match variant-level
    /// TP/FN/FP while `vaf_mm_a`/`vaf_mm_b` track VAF mismatches separately.
    pub fn rollup_global(bins: &[BinCounts]) -> BinCounts {
        let mut g = BinCounts::default();
        for b in bins {
            g.add_assign(b);
        }
        g.tp_a += g.vaf_mm_a;
        g.tp_b += g.vaf_mm_b;
        g
    }

    pub fn type_is_empty(&self, vt_idx: usize) -> bool {
        self.by_type[vt_idx].iter().all(BinCounts::is_empty)
    }

    pub fn has_any_na(&self) -> bool {
        let na = self.by_type[0].len().saturating_sub(1);
        (0..4).any(|t| !self.by_type[t][na].is_empty())
    }
}

/// Both Allele-level (primary) and Genotype-level (secondary) grids for a slice (e.g. overall or region in/out).
#[derive(Debug, Clone)]
pub struct DualModeGrid {
    pub allele: TypeVafGrid,
    pub genotype: TypeVafGrid,
}

impl DualModeGrid {
    pub fn new(total_bins: usize) -> Self {
        Self {
            allele: TypeVafGrid::new(total_bins),
            genotype: TypeVafGrid::new(total_bins),
        }
    }

    pub fn get(&self, mode: MatchMode) -> &TypeVafGrid {
        match mode {
            MatchMode::Allele => &self.allele,
            MatchMode::Genotype => &self.genotype,
        }
    }

    pub fn add_dual(&mut self, other: &DualModeGrid) {
        self.allele.add_grid(&other.allele);
        self.genotype.add_grid(&other.genotype);
    }
}

/// Stratified counts for one named region set (`in` vs `out`).
#[derive(Debug, Clone)]
pub struct RegionStratum {
    pub name: String,
    pub spec: String,
    pub inside: DualModeGrid,
    pub outside: DualModeGrid,
}

/// Running VAF concordance summary for matched variants with both A and B VAF present.
#[derive(Debug, Clone, Default)]
pub struct VafConcordance {
    pub n_pairs: u64,
    pub n_exact_bin: u64,
    pub n_wiggle_bin: u64,
    pub n_mismatch: u64,
    sum_a: f64,
    sum_b: f64,
    sum_aa: f64,
    sum_bb: f64,
    sum_ab: f64,
    sum_abs_diff: f64,
    sum_sq_diff: f64,
    sum_diff: f64,
}

impl VafConcordance {
    pub fn record(&mut self, a: f64, b: f64, agr: VafAgreement) {
        self.n_pairs += 1;
        match agr {
            VafAgreement::ExactBin => self.n_exact_bin += 1,
            VafAgreement::WiggleBin => self.n_wiggle_bin += 1,
            VafAgreement::Mismatch => self.n_mismatch += 1,
            VafAgreement::Missing => {}
        }
        let d = b - a;
        self.sum_a += a;
        self.sum_b += b;
        self.sum_aa += a * a;
        self.sum_bb += b * b;
        self.sum_ab += a * b;
        self.sum_abs_diff += d.abs();
        self.sum_sq_diff += d * d;
        self.sum_diff += d;
    }

    pub fn merge(&mut self, other: &VafConcordance) {
        self.n_pairs += other.n_pairs;
        self.n_exact_bin += other.n_exact_bin;
        self.n_wiggle_bin += other.n_wiggle_bin;
        self.n_mismatch += other.n_mismatch;
        self.sum_a += other.sum_a;
        self.sum_b += other.sum_b;
        self.sum_aa += other.sum_aa;
        self.sum_bb += other.sum_bb;
        self.sum_ab += other.sum_ab;
        self.sum_abs_diff += other.sum_abs_diff;
        self.sum_sq_diff += other.sum_sq_diff;
        self.sum_diff += other.sum_diff;
    }

    pub fn mae(&self) -> Option<f64> {
        (self.n_pairs > 0).then(|| self.sum_abs_diff / self.n_pairs as f64)
    }

    pub fn rmse(&self) -> Option<f64> {
        (self.n_pairs > 0).then(|| (self.sum_sq_diff / self.n_pairs as f64).sqrt())
    }

    pub fn mean_bias(&self) -> Option<f64> {
        (self.n_pairs > 0).then(|| self.sum_diff / self.n_pairs as f64)
    }

    pub fn pearson_r(&self) -> Option<f64> {
        if self.n_pairs < 2 {
            return None;
        }
        let n = self.n_pairs as f64;
        let num = n * self.sum_ab - self.sum_a * self.sum_b;
        let da = (n * self.sum_aa - self.sum_a * self.sum_a).max(0.0);
        let db = (n * self.sum_bb - self.sum_b * self.sum_b).max(0.0);
        let denom = (da * db).sqrt();
        if denom == 0.0 {
            None
        } else {
            Some((num / denom).clamp(-1.0, 1.0))
        }
    }

    pub fn bin_match_rate(&self) -> Option<f64> {
        ratio(self.n_exact_bin + self.n_wiggle_bin, self.n_pairs)
    }
}

/// Fine-grained 100-bin (width 0.01) histograms of missed (FN, by truth VAF) and extra
/// (FP, by query VAF) variants, split by SNP / INDEL / OTHER, for marginal scatter-plot axes.
#[derive(Debug, Clone)]
pub struct VafHistograms {
    pub fn_snp: [u64; VAF_HIST_BINS],
    pub fn_indel: [u64; VAF_HIST_BINS],
    pub fn_other: [u64; VAF_HIST_BINS],
    pub fn_na: u64,
    pub fp_snp: [u64; VAF_HIST_BINS],
    pub fp_indel: [u64; VAF_HIST_BINS],
    pub fp_other: [u64; VAF_HIST_BINS],
    pub fp_na: u64,
}

impl Default for VafHistograms {
    fn default() -> Self {
        Self {
            fn_snp: [0; VAF_HIST_BINS],
            fn_indel: [0; VAF_HIST_BINS],
            fn_other: [0; VAF_HIST_BINS],
            fn_na: 0,
            fp_snp: [0; VAF_HIST_BINS],
            fp_indel: [0; VAF_HIST_BINS],
            fp_other: [0; VAF_HIST_BINS],
            fp_na: 0,
        }
    }
}

fn hist_bin_idx(vaf: f64) -> usize {
    let clamped = vaf.clamp(0.0, 1.0);
    let idx = (clamped * VAF_HIST_BINS as f64).floor() as usize;
    idx.min(VAF_HIST_BINS - 1)
}

impl VafHistograms {
    pub fn record_fn(&mut self, vt: VarType, a_vaf: Option<f64>) {
        match a_vaf {
            Some(v) => {
                let idx = hist_bin_idx(v);
                match vt {
                    VarType::Snp => self.fn_snp[idx] += 1,
                    VarType::Indel => self.fn_indel[idx] += 1,
                    VarType::Mnv | VarType::Other => self.fn_other[idx] += 1,
                }
            }
            None => self.fn_na += 1,
        }
    }

    pub fn record_fp(&mut self, vt: VarType, b_vaf: Option<f64>) {
        match b_vaf {
            Some(v) => {
                let idx = hist_bin_idx(v);
                match vt {
                    VarType::Snp => self.fp_snp[idx] += 1,
                    VarType::Indel => self.fp_indel[idx] += 1,
                    VarType::Mnv | VarType::Other => self.fp_other[idx] += 1,
                }
            }
            None => self.fp_na += 1,
        }
    }

    pub fn merge(&mut self, other: &VafHistograms) {
        for i in 0..VAF_HIST_BINS {
            self.fn_snp[i] += other.fn_snp[i];
            self.fn_indel[i] += other.fn_indel[i];
            self.fn_other[i] += other.fn_other[i];
            self.fp_snp[i] += other.fp_snp[i];
            self.fp_indel[i] += other.fp_indel[i];
            self.fp_other[i] += other.fp_other[i];
        }
        self.fn_na += other.fn_na;
        self.fp_na += other.fp_na;
    }
}

#[derive(Debug, Clone, Default)]
pub struct DualVafHistograms {
    pub allele: VafHistograms,
    pub genotype: VafHistograms,
}

impl DualVafHistograms {
    pub fn merge(&mut self, other: &DualVafHistograms) {
        self.allele.merge(&other.allele);
        self.genotype.merge(&other.genotype);
    }
}

/// A point plotted in the HTML Truth-vs-Query VAF scatter chart.
#[derive(Debug, Clone)]
pub struct ScatterPoint {
    pub sample: String,
    pub a_vaf: f64,
    pub b_vaf: f64,
    pub var_type: &'static str,
    pub status: &'static str, // "exact" | "wiggle" | "mismatch"
    pub label: String,
}

/// Detailed row for the VAF mismatch triage table in the HTML report.
#[derive(Debug, Clone)]
pub struct VafMismatchRow {
    pub sample: String,
    pub chrom: String,
    pub pos: u64,
    pub ref_allele: String,
    pub alt_allele: String,
    pub var_type: &'static str,
    pub category: String,
    pub a_vaf: f64,
    pub b_vaf: f64,
    pub a_bin: String,
    pub b_bin: String,
    pub a_dp: Option<i32>,
    pub b_dp: Option<i32>,
    pub regions_in: Vec<String>,
}

/// Aggregated results for a single input TSV file.
#[derive(Debug, Clone)]
pub struct SampleAggregate {
    pub name: String,
    pub total_rows: u64,
    pub filtered_only_rows: u64,
    pub overall: DualModeGrid,
    pub regions: Vec<RegionStratum>,
    pub concordance_all: VafConcordance,
    pub concordance_snp: VafConcordance,
    pub concordance_indel: VafConcordance,
    pub vaf_hist: DualVafHistograms,
}

/// Complete aggregated report across 1+ `snpindel` `variants.tsv` inputs.
#[derive(Debug, Clone)]
pub struct AggregateReport {
    pub title: String,
    pub vaf_bins: VafBins,
    pub pooled_overall: DualModeGrid,
    pub pooled_regions: Vec<RegionStratum>,
    pub samples: Vec<SampleAggregate>,
    pub concordance_all: VafConcordance,
    pub concordance_snp: VafConcordance,
    pub concordance_indel: VafConcordance,
    pub vaf_hist: DualVafHistograms,
    pub scatter_points: Vec<ScatterPoint>,
    pub vaf_mismatches: Vec<VafMismatchRow>,
    pub total_rows: u64,
    pub filtered_only_rows: u64,
    pub warnings: Vec<String>,
}

/// Named input TSV parsed from `[label=]path`.
#[derive(Debug, Clone)]
pub struct NamedInput {
    pub name: String,
    pub path: PathBuf,
}

pub fn resolve_inputs(raw_inputs: &[String]) -> Result<Vec<NamedInput>> {
    if raw_inputs.is_empty() {
        bail!("Provide at least one snpindel variants.tsv file");
    }
    let mut parsed: Vec<(Option<String>, PathBuf)> = Vec::with_capacity(raw_inputs.len());
    for raw in raw_inputs {
        let p = Path::new(raw);
        if !p.is_file()
            && let Some((lhs, rhs)) = raw.split_once('=')
        {
            let lhs = lhs.trim();
            let rhs = rhs.trim();
            if !lhs.is_empty() && !rhs.is_empty() {
                let path = PathBuf::from(rhs);
                if !path.is_file() {
                    bail!("Input file does not exist: {:?}", path);
                }
                parsed.push((Some(lhs.to_string()), path));
                continue;
            }
        }
        if !p.is_file() {
            bail!("Input file does not exist: {:?}", p);
        }
        parsed.push((None, p.to_path_buf()));
    }

    // Derive default stems; disambiguate collisions with parent directory names or numeric suffix.
    let mut prelim: Vec<String> = parsed
        .iter()
        .map(|(explicit, path)| {
            explicit
                .clone()
                .unwrap_or_else(|| strip_tsv_stem(path))
        })
        .collect();

    // Check for duplicate derived names and prepend parent dir if helpful.
    let mut counts: HashMap<String, usize> = HashMap::new();
    for n in &prelim {
        *counts.entry(n.clone()).or_insert(0) += 1;
    }
    for (i, (explicit, path)) in parsed.iter().enumerate() {
        if explicit.is_none()
            && counts[&prelim[i]] > 1
            && let Some(parent) = path
                .parent()
                .and_then(|p| p.file_name())
                .and_then(|s| s.to_str())
            && !parent.is_empty()
        {
            prelim[i] = format!("{parent}/{}", prelim[i]);
        }
    }

    let mut seen: HashMap<String, usize> = HashMap::new();
    let mut out = Vec::with_capacity(parsed.len());
    for (name, (_, path)) in prelim.into_iter().zip(parsed) {
        let entry = seen.entry(name.clone()).or_insert(0);
        *entry += 1;
        let final_name = if *entry == 1 {
            name
        } else {
            format!("{name}#{}", *entry)
        };
        if final_name == "ALL" {
            bail!(
                "Sample label 'ALL' is reserved for the pooled summary (from {:?}); \
                 specify a different label via NAME={}",
                path,
                path.display()
            );
        }
        out.push(NamedInput {
            name: final_name,
            path,
        });
    }
    Ok(out)
}

fn strip_tsv_stem(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let stripped = fname
        .strip_suffix(".variants.tsv.gz")
        .or_else(|| fname.strip_suffix(".variants.tsv"))
        .or_else(|| fname.strip_suffix(".tsv.gz"))
        .or_else(|| fname.strip_suffix(".tsv"))
        .unwrap_or(fname);
    stripped.to_string()
}

struct ParsedRow {
    chrom: String,
    pos_1based: u64,
    ref_allele: String,
    alt_allele: String,
    var_type: VarType,
    category: String,
    a_present: bool,
    b_present: bool,
    a_vaf: Option<f64>,
    b_vaf: Option<f64>,
    a_dp: Option<i32>,
    b_dp: Option<i32>,
    hap_group: Option<u64>,
}

impl ParsedRow {
    fn span_0based(&self) -> (u64, u64) {
        let start = self.pos_1based.saturating_sub(1);
        let len = self.ref_allele.len().max(1) as u64;
        (start, start + len)
    }
}

/// Deterministic fast PRNG (xorshift64*) for reservoir sampling scatter points so outputs are reproducible.
struct DeterministicRng(u64);

impl DeterministicRng {
    fn new() -> Self {
        Self(0x9E37_79B9_7F4A_7C15)
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
}

/// Aggregate 1+ `snpindel` `variants.tsv` files into an [`AggregateReport`].
pub fn aggregate_tsv_files(
    title: String,
    inputs: &[NamedInput],
    regions: &RegionIndex,
    vaf_bins: VafBins,
) -> Result<AggregateReport> {
    let total_bins = vaf_bins.total_bins();
    let mut pooled_overall = DualModeGrid::new(total_bins);
    let mut pooled_regions: Vec<RegionStratum> = regions
        .entries
        .iter()
        .map(|r| RegionStratum {
            name: r.name.clone(),
            spec: r.spec.clone(),
            inside: DualModeGrid::new(total_bins),
            outside: DualModeGrid::new(total_bins),
        })
        .collect();

    let mut samples = Vec::with_capacity(inputs.len());
    let mut concordance_all = VafConcordance::default();
    let mut concordance_snp = VafConcordance::default();
    let mut concordance_indel = VafConcordance::default();
    let mut pooled_hist = DualVafHistograms::default();

    let mut concordant_scatter: Vec<ScatterPoint> = Vec::new();
    let mut mismatch_scatter: Vec<ScatterPoint> = Vec::new();
    let mut concordant_seen: u64 = 0;
    let mut mismatch_seen: u64 = 0;
    let mut rng = DeterministicRng::new();

    let mut vaf_mismatches: Vec<VafMismatchRow> = Vec::new();
    let mut total_rows: u64 = 0;
    let mut filtered_only_rows: u64 = 0;
    let mut warnings: Vec<String> = Vec::new();
    let mut observed_chroms: HashSet<String> = HashSet::new();
    let mut any_shared_pass = false;

    for input in inputs {
        let (rows, file_warnings) = read_variants_tsv(&input.path)?;
        warnings.extend(file_warnings);

        // Precompute haplotype cluster VAF means keyed by `(chrom, hap_group)` so concatenated
        // per-chromosome `variants.tsv` files (whose `hap_group` IDs each start at 1) never collide.
        let mut hap_vafs: HashMap<(String, u64), (Vec<f64>, Vec<f64>)> = HashMap::new();
        for r in &rows {
            if let Some(g) = r.hap_group {
                let entry = hap_vafs.entry((r.chrom.clone(), g)).or_default();
                if r.a_present
                    && let Some(v) = r.a_vaf
                {
                    entry.0.push(v);
                }
                if r.b_present
                    && let Some(v) = r.b_vaf
                {
                    entry.1.push(v);
                }
            }
        }
        let hap_means: HashMap<(String, u64), (Option<f64>, Option<f64>)> = hap_vafs
            .into_iter()
            .map(|(k, (av, bv))| {
                let am = (!av.is_empty()).then(|| av.iter().sum::<f64>() / av.len() as f64);
                let bm = (!bv.is_empty()).then(|| bv.iter().sum::<f64>() / bv.len() as f64);
                (k, (am, bm))
            })
            .collect();

        let mut sample_overall = DualModeGrid::new(total_bins);
        let mut sample_regions: Vec<RegionStratum> = regions
            .entries
            .iter()
            .map(|r| RegionStratum {
                name: r.name.clone(),
                spec: r.spec.clone(),
                inside: DualModeGrid::new(total_bins),
                outside: DualModeGrid::new(total_bins),
            })
            .collect();
        let mut in_flags = vec![false; regions.len()];
        let mut s_conc_all = VafConcordance::default();
        let mut s_conc_snp = VafConcordance::default();
        let mut s_conc_indel = VafConcordance::default();
        let mut s_hist = DualVafHistograms::default();
        let mut s_total: u64 = 0;
        let mut s_filt_only: u64 = 0;

        for r in &rows {
            s_total += 1;
            observed_chroms.insert(r.chrom.clone());
            if r.category == "shared_pass" {
                any_shared_pass = true;
            }

            let vt_idx = var_type_index(r.var_type);
            let (start, end) = r.span_0based();

            // Resolve partner VAFs for haplotype-reconciled rows when one side is absent on this row.
            let (partner_a_vaf, partner_b_vaf) = match r
                .hap_group
                .and_then(|g| hap_means.get(&(r.chrom.clone(), g)))
            {
                Some(&(am, bm)) => (r.a_vaf.or(am), r.b_vaf.or(bm)),
                None => (r.a_vaf, r.b_vaf),
            };

            if !regions.is_empty() {
                regions.query_into(&r.chrom, start, end, &mut in_flags);
            }

            let is_filt_only = matches!(
                r.category.as_str(),
                "shared_filt" | "hap_shared_filt" | "a_only_filt" | "b_only_filt"
            );
            if is_filt_only {
                s_filt_only += 1;
                continue;
            }

            // Apply row to overall grid and each region's inside/outside grid.
            apply_row(
                r,
                vt_idx,
                partner_a_vaf,
                partner_b_vaf,
                &vaf_bins,
                &mut sample_overall,
            );
            record_fn_fp_hist(r, &mut s_hist);
            for (idx, &is_in) in in_flags.iter().enumerate() {
                let target = if is_in {
                    &mut sample_regions[idx].inside
                } else {
                    &mut sample_regions[idx].outside
                };
                apply_row(r, vt_idx, partner_a_vaf, partner_b_vaf, &vaf_bins, target);
            }

            // Record VAF concordance, scatter point, and triage row for allele-level matched variants.
            // To avoid double-counting 1-to-1 haplotype matches (which have an A-side row and a B-side row),
            // record concordance on A-present rows (every 2-sided match and A-side hap_match row).
            let is_allele_tp_a = r.a_present
                && matches!(
                    r.category.as_str(),
                    "shared_pass" | "hap_match" | "gt_mismatch" | "hap_gt_mismatch"
                );
            if is_allele_tp_a
                && let (Some(va), Some(vb)) = (r.a_vaf, partner_b_vaf)
            {
                let agr = vaf_bins.classify_pair(Some(va), Some(vb));
                s_conc_all.record(va, vb, agr);
                match r.var_type {
                    VarType::Snp => s_conc_snp.record(va, vb, agr),
                    VarType::Indel => s_conc_indel.record(va, vb, agr),
                    _ => {}
                }

                let vt_label = VAR_TYPE_LABELS[vt_idx];
                let status = match agr {
                    VafAgreement::ExactBin => "exact",
                    VafAgreement::WiggleBin => "wiggle",
                    VafAgreement::Mismatch => "mismatch",
                    VafAgreement::Missing => "exact",
                };
                let point_label = format!(
                    "{}:{} {}>{} ({})",
                    r.chrom, r.pos_1based, r.ref_allele, r.alt_allele, input.name
                );

                if agr.is_mismatch() {
                    mismatch_seen += 1;
                    let pt = ScatterPoint {
                        sample: input.name.clone(),
                        a_vaf: va,
                        b_vaf: vb,
                        var_type: vt_label,
                        status,
                        label: point_label,
                    };
                    if mismatch_scatter.len() < MAX_SCATTER_MISMATCH {
                        mismatch_scatter.push(pt);
                    } else {
                        let j = (rng.next_u64() % mismatch_seen) as usize;
                        if j < MAX_SCATTER_MISMATCH {
                            mismatch_scatter[j] = pt;
                        }
                    }

                    let regions_in: Vec<String> = regions
                        .entries
                        .iter()
                        .zip(&in_flags)
                        .filter(|&(_, &is_in)| is_in)
                        .map(|(reg, _)| reg.name.clone())
                        .collect();
                    vaf_mismatches.push(VafMismatchRow {
                        sample: input.name.clone(),
                        chrom: r.chrom.clone(),
                        pos: r.pos_1based,
                        ref_allele: r.ref_allele.clone(),
                        alt_allele: r.alt_allele.clone(),
                        var_type: vt_label,
                        category: r.category.clone(),
                        a_vaf: va,
                        b_vaf: vb,
                        a_bin: vaf_bins.labels[vaf_bins.bin_index(Some(va))].clone(),
                        b_bin: vaf_bins.labels[vaf_bins.bin_index(Some(vb))].clone(),
                        a_dp: r.a_dp,
                        b_dp: r.b_dp,
                        regions_in,
                    });
                } else {
                    concordant_seen += 1;
                    let pt = ScatterPoint {
                        sample: input.name.clone(),
                        a_vaf: va,
                        b_vaf: vb,
                        var_type: vt_label,
                        status,
                        label: point_label,
                    };
                    if concordant_scatter.len() < MAX_SCATTER_CONCORDANT {
                        concordant_scatter.push(pt);
                    } else {
                        let j = (rng.next_u64() % concordant_seen) as usize;
                        if j < MAX_SCATTER_CONCORDANT {
                            concordant_scatter[j] = pt;
                        }
                    }
                }
            }
        }

        pooled_overall.add_dual(&sample_overall);
        for (dst, src) in pooled_regions.iter_mut().zip(&sample_regions) {
            dst.inside.add_dual(&src.inside);
            dst.outside.add_dual(&src.outside);
        }
        concordance_all.merge(&s_conc_all);
        concordance_snp.merge(&s_conc_snp);
        concordance_indel.merge(&s_conc_indel);
        pooled_hist.merge(&s_hist);
        total_rows += s_total;
        filtered_only_rows += s_filt_only;

        samples.push(SampleAggregate {
            name: input.name.clone(),
            total_rows: s_total,
            filtered_only_rows: s_filt_only,
            overall: sample_overall,
            regions: sample_regions,
            concordance_all: s_conc_all,
            concordance_snp: s_conc_snp,
            concordance_indel: s_conc_indel,
            vaf_hist: s_hist,
        });
    }

    // Warn on chr-prefix mismatch between region sets and observed TSV contigs.
    for reg in &regions.entries {
        for rc in &reg.contigs {
            if !observed_chroms.contains(rc) {
                let toggled = if let Some(s) = rc.strip_prefix("chr") {
                    s.to_string()
                } else {
                    format!("chr{rc}")
                };
                if observed_chroms.contains(&toggled) {
                    warnings.push(format!(
                        "Region '{}' specifies contig '{rc}' but variants use '{toggled}' (check chr prefix)",
                        reg.name
                    ));
                    break;
                }
            }
        }
    }

    if total_rows > 0 && !any_shared_pass {
        warnings.push(
            "No `shared_pass` rows found in input TSV(s); if these files were generated by an older \
             version of `vcfcmp snpindel`, re-run `snpindel` so true positives and VAFs are included."
                .to_string(),
        );
    }

    // Sort VAF mismatch triage rows by |b_vaf - a_vaf| descending and cap to MAX_TRIAGE_ROWS.
    vaf_mismatches.sort_by(|x, y| {
        let dx = (x.b_vaf - x.a_vaf).abs();
        let dy = (y.b_vaf - y.a_vaf).abs();
        dy.total_cmp(&dx)
            .then_with(|| x.chrom.cmp(&y.chrom))
            .then_with(|| x.pos.cmp(&y.pos))
    });
    vaf_mismatches.truncate(MAX_TRIAGE_ROWS);

    let mut scatter_points = concordant_scatter;
    scatter_points.extend(mismatch_scatter);

    Ok(AggregateReport {
        title,
        vaf_bins,
        pooled_overall,
        pooled_regions,
        samples,
        concordance_all,
        concordance_snp,
        concordance_indel,
        vaf_hist: pooled_hist,
        scatter_points,
        vaf_mismatches,
        total_rows,
        filtered_only_rows,
        warnings,
    })
}

fn record_fn_fp_hist(r: &ParsedRow, hist: &mut DualVafHistograms) {
    match r.category.as_str() {
        "a_only_pass" => {
            hist.allele.record_fn(r.var_type, r.a_vaf);
            hist.genotype.record_fn(r.var_type, r.a_vaf);
        }
        "b_only_pass" => {
            hist.allele.record_fp(r.var_type, r.b_vaf);
            hist.genotype.record_fp(r.var_type, r.b_vaf);
        }
        "a_pass_b_filt" | "hap_a_pass_b_filt" if r.a_present => {
            hist.allele.record_fn(r.var_type, r.a_vaf);
            hist.genotype.record_fn(r.var_type, r.a_vaf);
        }
        "a_filt_b_pass" | "hap_a_filt_b_pass" if r.b_present => {
            hist.allele.record_fp(r.var_type, r.b_vaf);
            hist.genotype.record_fp(r.var_type, r.b_vaf);
        }
        "gt_mismatch" | "hap_gt_mismatch" => {
            if r.a_present {
                hist.genotype.record_fn(r.var_type, r.a_vaf);
            }
            if r.b_present {
                hist.genotype.record_fp(r.var_type, r.b_vaf);
            }
        }
        _ => {}
    }
}

fn apply_row(
    r: &ParsedRow,
    vt_idx: usize,
    partner_a_vaf: Option<f64>,
    partner_b_vaf: Option<f64>,
    vaf_bins: &VafBins,
    grid: &mut DualModeGrid,
) {
    let a_bin = vaf_bins.bin_index(r.a_vaf);
    let b_bin = vaf_bins.bin_index(r.b_vaf);

    match r.category.as_str() {
        "shared_pass" | "hap_match" => {
            if r.a_present {
                let mm = vaf_bins.classify_pair(r.a_vaf, partner_b_vaf).is_mismatch();
                for g in [&mut grid.allele, &mut grid.genotype] {
                    let cell = &mut g.by_type[vt_idx][a_bin];
                    if mm {
                        cell.vaf_mm_a += 1;
                    } else {
                        cell.tp_a += 1;
                    }
                }
            }
            if r.b_present {
                let mm = vaf_bins.classify_pair(partner_a_vaf, r.b_vaf).is_mismatch();
                for g in [&mut grid.allele, &mut grid.genotype] {
                    let cell = &mut g.by_type[vt_idx][b_bin];
                    if mm {
                        cell.vaf_mm_b += 1;
                    } else {
                        cell.tp_b += 1;
                    }
                }
            }
        }
        "gt_mismatch" | "hap_gt_mismatch" => {
            if r.a_present {
                let mm = vaf_bins.classify_pair(r.a_vaf, partner_b_vaf).is_mismatch();
                let a_cell = &mut grid.allele.by_type[vt_idx][a_bin];
                a_cell.gt_mismatch_a += 1;
                if mm {
                    a_cell.vaf_mm_a += 1;
                } else {
                    a_cell.tp_a += 1;
                }

                let g_cell = &mut grid.genotype.by_type[vt_idx][a_bin];
                g_cell.gt_mismatch_a += 1;
                g_cell.fn_count += 1;
            }
            if r.b_present {
                let mm = vaf_bins.classify_pair(partner_a_vaf, r.b_vaf).is_mismatch();
                let a_cell = &mut grid.allele.by_type[vt_idx][b_bin];
                a_cell.gt_mismatch_b += 1;
                if mm {
                    a_cell.vaf_mm_b += 1;
                } else {
                    a_cell.tp_b += 1;
                }

                let g_cell = &mut grid.genotype.by_type[vt_idx][b_bin];
                g_cell.gt_mismatch_b += 1;
                g_cell.fp_count += 1;
            }
        }
        "a_only_pass" => {
            for g in [&mut grid.allele, &mut grid.genotype] {
                g.by_type[vt_idx][a_bin].fn_count += 1;
            }
        }
        "b_only_pass" => {
            for g in [&mut grid.allele, &mut grid.genotype] {
                g.by_type[vt_idx][b_bin].fp_count += 1;
            }
        }
        "a_pass_b_filt" | "hap_a_pass_b_filt" if r.a_present => {
            for g in [&mut grid.allele, &mut grid.genotype] {
                let cell = &mut g.by_type[vt_idx][a_bin];
                cell.fn_count += 1;
                cell.a_pass_b_filt += 1;
            }
        }
        "a_filt_b_pass" | "hap_a_filt_b_pass" if r.b_present => {
            for g in [&mut grid.allele, &mut grid.genotype] {
                let cell = &mut g.by_type[vt_idx][b_bin];
                cell.fp_count += 1;
                cell.a_filt_b_pass += 1;
            }
        }
        _ => {}
    }
}

fn read_variants_tsv(path: &Path) -> Result<(Vec<ParsedRow>, Vec<String>)> {
    let file = File::open(path).with_context(|| format!("Failed to open TSV {:?}", path))?;
    let mut buf = BufReader::new(file);
    let is_gz = buf.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(buf)))
    } else {
        Box::new(buf)
    };

    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .with_context(|| format!("Input TSV {:?} is empty", path))?
        .with_context(|| format!("Failed reading header of {:?}", path))?;
    let cols: HashMap<&str, usize> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .enumerate()
        .map(|(i, name)| (name, i))
        .collect();

    let req = |name: &str| -> Result<usize> {
        cols.get(name)
            .copied()
            .with_context(|| format!("Missing required column '{name}' in {:?}", path))
    };

    let i_chrom = req("chrom")?;
    let i_pos = req("pos")?;
    let i_ref = req("ref")?;
    let i_alt = req("alt")?;
    let i_var_type = req("var_type")?;
    let i_category = req("category")?;
    let i_a_filter = req("a_filter")?;
    let i_b_filter = req("b_filter")?;

    let i_a_vaf = cols.get("a_vaf").copied();
    let i_b_vaf = cols.get("b_vaf").copied();
    let i_a_dp = cols.get("a_dp").copied();
    let i_b_dp = cols.get("b_dp").copied();
    let i_hap_group = cols.get("hap_group").copied();

    let mut warnings = Vec::new();
    if i_a_vaf.is_none() || i_b_vaf.is_none() {
        warnings.push(format!(
            "File {:?} does not contain a_vaf/b_vaf columns; variants will fall into the NA VAF bin",
            path
        ));
    }

    let mut rows = Vec::new();
    for (line_idx, line_res) in lines.enumerate() {
        let line = line_res
            .with_context(|| format!("Error reading line {} of {:?}", line_idx + 2, path))?;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() {
            continue;
        }
        let fields: Vec<&str> = trimmed.split('\t').collect();
        let get = |idx: usize| -> Result<&str> {
            fields.get(idx).copied().with_context(|| {
                format!(
                    "Malformed TSV line {} in {:?} (expected column {})",
                    line_idx + 2,
                    path,
                    idx + 1
                )
            })
        };

        let pos_1based: u64 = get(i_pos)?.parse().with_context(|| {
            format!("Invalid pos '{}' on line {} of {:?}", fields[i_pos], line_idx + 2, path)
        })?;
        let var_type = match get(i_var_type)? {
            "SNP" => VarType::Snp,
            "INS" | "DEL" | "INDEL" => VarType::Indel,
            "MNV" => VarType::Mnv,
            _ => VarType::Other,
        };
        let a_filter = get(i_a_filter)?;
        let b_filter = get(i_b_filter)?;

        rows.push(ParsedRow {
            chrom: get(i_chrom)?.to_string(),
            pos_1based,
            ref_allele: get(i_ref)?.to_string(),
            alt_allele: get(i_alt)?.to_string(),
            var_type,
            category: get(i_category)?.to_string(),
            a_present: a_filter != ".",
            b_present: b_filter != ".",
            a_vaf: i_a_vaf.and_then(|i| parse_opt_f64(fields.get(i).copied())),
            b_vaf: i_b_vaf.and_then(|i| parse_opt_f64(fields.get(i).copied())),
            a_dp: i_a_dp.and_then(|i| parse_opt_i32(fields.get(i).copied())),
            b_dp: i_b_dp.and_then(|i| parse_opt_i32(fields.get(i).copied())),
            hap_group: i_hap_group.and_then(|i| parse_opt_u64(fields.get(i).copied())),
        });
    }

    Ok((rows, warnings))
}

fn parse_opt_f64(tok: Option<&str>) -> Option<f64> {
    let s = tok?.trim();
    if s.is_empty() || s == "." || s.eq_ignore_ascii_case("na") {
        return None;
    }
    let v: f64 = s.parse().ok()?;
    (v.is_finite() && v >= 0.0).then_some(v)
}

fn parse_opt_i32(tok: Option<&str>) -> Option<i32> {
    let s = tok?.trim();
    if s.is_empty() || s == "." {
        return None;
    }
    s.parse().ok()
}

fn parse_opt_u64(tok: Option<&str>) -> Option<u64> {
    let s = tok?.trim();
    if s.is_empty() || s == "." {
        return None;
    }
    s.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vaf_bins_and_wiggle_semantics() {
        let bins = VafBins::parse_edges("0.05,0.1,0.2", 0.25, 0.2).unwrap();
        assert_eq!(bins.labels, vec!["<0.05", "0.05-0.1", "0.1-0.2", ">=0.2", "NA"]);

        // Bin assignment (half-open)
        assert_eq!(bins.bin_index(Some(0.0)), 0);
        assert_eq!(bins.bin_index(Some(0.0499)), 0);
        assert_eq!(bins.bin_index(Some(0.05)), 1);
        assert_eq!(bins.bin_index(Some(0.0999)), 1);
        assert_eq!(bins.bin_index(Some(0.10)), 2);
        assert_eq!(bins.bin_index(Some(0.20)), 3);
        assert_eq!(bins.bin_index(Some(0.85)), 3);
        assert_eq!(bins.bin_index(None), 4);

        // User's canonical example: target = 0.06, query = 0.04 across 0.05 edge
        // edge wiggle at 0.05 is min(0.2, 0.25 * 0.05) = 0.0125 -> [0.0375, 0.0625]
        assert_eq!(
            bins.classify_pair(Some(0.06), Some(0.04)),
            VafAgreement::WiggleBin
        );
        // Symmetric
        assert_eq!(
            bins.classify_pair(Some(0.04), Some(0.06)),
            VafAgreement::WiggleBin
        );
        // Exact boundary of wiggle (0.0375 vs 0.0625)
        assert_eq!(
            bins.classify_pair(Some(0.0625), Some(0.0375)),
            VafAgreement::WiggleBin
        );
        // Outside wiggle on one side (0.09 vs 0.04): 0.09 is > 0.0625 -> Mismatch!
        assert_eq!(
            bins.classify_pair(Some(0.09), Some(0.04)),
            VafAgreement::Mismatch
        );
        // Outside wiggle on 0.05 edge (0.03 vs 0.06): 0.03 < 0.0375 -> Mismatch!
        assert_eq!(
            bins.classify_pair(Some(0.06), Some(0.03)),
            VafAgreement::Mismatch
        );
        // Across 0.10 edge (wiggle = 0.025 -> [0.075, 0.125])
        assert_eq!(
            bins.classify_pair(Some(0.12), Some(0.08)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.14), Some(0.08)),
            VafAgreement::Mismatch
        );
        // Across 0.20 edge (wiggle = 0.05 -> [0.15, 0.25])
        assert_eq!(
            bins.classify_pair(Some(0.24), Some(0.16)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.50), Some(0.04)),
            VafAgreement::Mismatch
        );
        // Same bin is always ExactBin
        assert_eq!(
            bins.classify_pair(Some(0.25), Some(0.90)),
            VafAgreement::ExactBin
        );
        // Missing VAF is never a mismatch
        assert_eq!(bins.classify_pair(Some(0.06), None), VafAgreement::Missing);
    }

    #[test]
    fn test_wiggle_cap_at_high_edge() {
        // Edge 0.90: 0.25 * 0.90 = 0.225, capped at 0.2 -> [0.70, 1.10]
        let bins = VafBins::parse_edges("0.5,0.9", 0.25, 0.2).unwrap();
        assert!((bins.edge_wiggle(0.9) - 0.2).abs() < 1e-12);
        assert_eq!(
            bins.classify_pair(Some(0.95), Some(0.71)),
            VafAgreement::WiggleBin
        );
        assert_eq!(
            bins.classify_pair(Some(0.95), Some(0.69)),
            VafAgreement::Mismatch
        );
    }
}
