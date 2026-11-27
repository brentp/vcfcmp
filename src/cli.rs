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

    /// Run the embedded vep-rs engine directly (supports all vep flags, filter, and recode)
    Vep(VepSubcommandArgs),
}

#[derive(Args, Debug, Clone)]
pub struct SnpIndelArgs {
    /// Output file prefix (writes <prefix>.summary.md and <prefix>.variants.tsv)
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

    /// Also include filtered-only and both-filtered variants in <prefix>.variants.tsv
    /// (they are always counted in the summary contingency table)
    #[arg(long)]
    pub include_filtered: bool,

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

    /// Path to first VCF/VCF.GZ/BCF file (A; treated as truth for Recall/Precision)
    pub a_vcf: PathBuf,

    /// Path to second VCF/VCF.GZ/BCF file (B; treated as query for Recall/Precision)
    pub b_vcf: PathBuf,
}

#[derive(Args, Debug, Clone)]
#[command(disable_help_flag = true, disable_version_flag = true)]
pub struct VepSubcommandArgs {
    /// Arguments passed directly to the embedded vep-rs engine
    #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
    pub args: Vec<String>,
}
