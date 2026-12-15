use std::path::PathBuf;

use clap::{Args, Parser, Subcommand};

#[derive(Parser, Debug)]
#[command(
    name = "vcfcmp",
    version,
    about = "Compare VCF/VCF.GZ/BCF files with genotype, filter, region-boundary, overlap, and vep-rs annotation support"
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Subcommand, Debug)]
pub enum Commands {
    /// Compare SNPs and Indels between two VCF/VCF.GZ/BCF files
    Snpindel(Box<SnpIndelArgs>),

    /// Aggregate one or more snpindel variants.tsv outputs into a VAF- and region-stratified HTML + TSV report
    Report(Box<ReportArgs>),

    /// Run the embedded vep-rs engine directly (supports all vep flags, filter, and recode)
    Vep(VepSubcommandArgs),
}

/// What to do with calls that lack a genotype; see `--missing-gt`.
#[derive(clap::ValueEnum, Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum MissingGt {
    /// Skip no-GT records in sample VCFs (default; genotypes must match).
    #[default]
    Skip,
    /// Keep no-GT records and compare VAFs wherever either side lacks a genotype.
    Vaf,
}

/// VAF bin + bin-edge wiggle rules, shared by `snpindel --missing-gt vaf` and `report`.
#[derive(Args, Debug, Clone)]
pub struct VafBinArgs {
    /// Comma-separated ascending VAF bin boundaries in (0, 1)
    #[arg(long = "vaf-bins", default_value = "0.05,0.1,0.2")]
    pub vaf_bins: String,

    /// Proportional bin-edge wiggle factor (w = min(wiggle_max, wiggle_frac * edge))
    #[arg(long = "vaf-wiggle-frac", default_value_t = crate::vaf::DEFAULT_WIGGLE_FRAC)]
    pub vaf_wiggle_frac: f64,

    /// Maximum bin-edge wiggle cap (w = min(wiggle_max, wiggle_frac * edge))
    #[arg(long = "vaf-wiggle-max", default_value_t = crate::vaf::DEFAULT_WIGGLE_MAX)]
    pub vaf_wiggle_max: f64,
}

impl VafBinArgs {
    pub fn to_bins(&self) -> anyhow::Result<crate::vaf::VafBins> {
        crate::vaf::VafBins::parse_edges(&self.vaf_bins, self.vaf_wiggle_frac, self.vaf_wiggle_max)
    }
}

#[derive(Args, Debug, Clone)]
pub struct SnpIndelArgs {
    /// Output file prefix (writes <prefix>.summary.md and <prefix>.variants.tsv, and with
    /// --write-vcfs <prefix>/{tp,tp-baseline,fp,fn}.vcf.gz)
    #[arg(long, default_value = "vcfcmp")]
    pub prefix: String,

    /// Normalize inputs via `bcftools norm -m -any -f <fasta>`
    #[arg(long)]
    pub normalize: bool,

    /// Reference genome FASTA (required; used for local haplotype reconciliation, homopolymer distance, optional --normalize, and --vep)
    #[arg(short = 'f', long)]
    pub fasta: PathBuf,

    /// Minimum run length (bp) of identical canonical bases (A/C/G/T) to count as a homopolymer
    #[arg(long = "homopolymer-min-len", default_value_t = crate::homopolymer::DEFAULT_HOMOPOLYMER_MIN_LEN, value_parser = clap::value_parser!(u64).range(2..))]
    pub homopolymer_min_len: u64,

    /// Limit comparison to regions: if value contains ":", parsed as 1-based region(s)
    /// (e.g. chr1:1000-2000 or comma-separated); otherwise read as a 0-based BED (.bed / .bed.gz)
    #[arg(long)]
    pub region: Option<String>,

    /// Extra base-pair padding when searching for overlapping variants in the other VCF
    #[arg(long, default_value_t = 0)]
    pub overlap_slop: u64,

    /// Sample name to compare in both VCFs (required only when multi-sample VCFs have >1 shared sample)
    #[arg(long)]
    pub sample: Option<String>,

    /// Sample name to compare in VCF A (use with --sample-b when sample names differ across VCFs)
    #[arg(long = "sample-a", conflicts_with = "sample")]
    pub sample_a: Option<String>,

    /// Sample name to compare in VCF B (use with --sample-a when sample names differ across VCFs)
    #[arg(long = "sample-b", conflicts_with = "sample")]
    pub sample_b: Option<String>,

    /// VAF discovery rule for both VCFs (default: auto = FORMAT/VAF, FORMAT/AF, FORMAT/AD,
    /// FORMAT/AO+RO/DP, INFO/VAF, INFO/AF). Accepts comma-separated specs like FORMAT:AF,FORMAT:AD,INFO:AF.
    #[arg(long)]
    pub vaf: Option<String>,

    /// VAF discovery rule for VCF A (truth); overrides auto-detection for A
    #[arg(long = "vaf-a", conflicts_with = "vaf")]
    pub vaf_a: Option<String>,

    /// VAF discovery rule for VCF B (query); overrides auto-detection for B
    #[arg(long = "vaf-b", conflicts_with = "vaf")]
    pub vaf_b: Option<String>,

    /// How to handle calls without a genotype (no FORMAT/GT, an all-missing GT such as `./.`, or a
    /// site-only VCF). `skip`: drop no-GT records from sample VCFs (site-only VCFs compare as
    /// before). `vaf`: keep them, and wherever either side lacks a genotype compare VAFs with the
    /// same bin + wiggle rules as `vcfcmp report` (--vaf-bins, --vaf-wiggle-*): agreeing (or
    /// missing) VAFs count as a match, disagreeing VAFs as `gt_mismatch`. Also allows comparing a
    /// site-only VCF against a sample VCF. Useful for somatic callers.
    #[arg(long = "missing-gt", value_enum, default_value_t = MissingGt::Skip)]
    pub missing_gt: MissingGt,

    #[command(flatten)]
    pub vaf_bins: VafBinArgs,

    /// Within one VCF, collapse calls that are one event written two ways (e.g. an MNV and its
    /// SNPs) only when their VAFs agree: the larger at most this many times the smaller, or within
    /// 0.05 of each other. Calls on one haplotype share a VAF; calls that do not are kept apart
    /// (e.g. an MNV at 0.41 and one of its SNPs at 0.03). 0 disables the check
    #[arg(long = "dedup-vaf-ratio", default_value_t = 2.5, value_name = "RATIO")]
    pub dedup_vaf_ratio: f64,

    /// Also include filtered-only and both-filtered variants in <prefix>.variants.tsv
    /// (they are always counted in the summary contingency table)
    #[arg(long)]
    pub include_filtered: bool,

    /// Also write the input records split by outcome, like `rtg vcfeval`: <prefix>/tp-baseline.vcf.gz
    /// and <prefix>/fn.vcf.gz from A (baseline), <prefix>/tp.vcf.gz and <prefix>/fp.vcf.gz from B
    /// (calls), bgzipped and tabix-indexed. Records are unchanged (as split by --normalize).
    /// Only PASS records are written; a call matches only with the same genotype (a genotype
    /// mismatch goes to fn and fp), and a PASS call whose partner is filtered is unmatched.
    /// Re-reads both inputs after the comparison
    #[arg(long)]
    pub write_vcfs: bool,

    /// Annotate discordant variants using vep-rs (requires --vep-cfg and --vep-release)
    #[arg(long, requires_all = ["vep_cfg", "vep_release"])]
    pub vep: bool,

    /// VEP species and assembly, e.g. "homo_sapiens GRCh37"
    #[arg(long = "vep-cfg")]
    pub vep_cfg: Option<String>,

    /// Ensembl VEP cache release number, e.g. 116
    #[arg(long = "vep-release")]
    pub vep_release: Option<u32>,

    /// Root directory for VEP caches (defaults to $VEP_CACHE_DIR or ~/.vep)
    #[arg(long = "vep-cache-dir")]
    pub vep_cache_dir: Option<PathBuf>,

    /// echtvar archive (e.g. gnomAD, dbSNP) to annotate every emitted variant with; repeatable.
    /// Each field alias in the archive becomes a column of <prefix>.variants.tsv (`.` when the
    /// variant is absent). Matching is exact on position and alleles, so inputs should be
    /// normalized the way the archive's source was (see --normalize)
    #[arg(long = "echtvar", value_name = "ZIP")]
    pub echtvar: Vec<PathBuf>,

    /// Path to first VCF/VCF.GZ/BCF file (A; treated as truth for Recall/Precision)
    pub a_vcf: PathBuf,

    /// Path to second VCF/VCF.GZ/BCF file (B; treated as query for Recall/Precision)
    pub b_vcf: PathBuf,
}

#[derive(Args, Debug, Clone)]
pub struct ReportArgs {
    /// Output file prefix (writes <prefix>.report.html, <prefix>.report.tsv, and <prefix>.vaf_mismatches.tsv)
    #[arg(long, default_value = "vcfcmp_report")]
    pub prefix: String,

    /// Title displayed at the top of the HTML report
    #[arg(long, default_value = "vcfcmp Variant Benchmark Report")]
    pub title: String,

    #[command(flatten)]
    pub vaf_bins: VafBinArgs,

    /// Region set(s) for In vs. Out stratification (repeatable). Accepts:
    ///   - `[NAME=]PATH.bed[.gz]` or `[NAME=]chrom:start-end[,...]` (single region set)
    ///   - `col4:PATH.bed[.gz]` (or `col<N>:`, N >= 4) to split a BED file into one region set per label in column N
    #[arg(short = 'r', long = "regions")]
    pub regions: Vec<String>,

    /// Maximum distinct region labels allowed from a `col<N>:` BED file (guard against per-feature BED4s)
    #[arg(long = "max-region-labels", default_value_t = crate::region::DEFAULT_MAX_REGION_LABELS as u64, value_parser = clap::value_parser!(u64).range(1..))]
    pub max_region_labels: u64,

    /// One or more `<prefix>.variants.tsv` (or `.tsv.gz`) files from `vcfcmp snpindel`,
    /// optionally labeled via `NAME=PATH`
    #[arg(required = true)]
    pub inputs: Vec<String>,
}

#[derive(Args, Debug, Clone)]
#[command(disable_help_flag = true, disable_version_flag = true)]
pub struct VepSubcommandArgs {
    /// Arguments passed directly to the embedded vep-rs engine
    #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
    pub args: Vec<String>,
}
