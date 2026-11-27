mod cli;
mod compare;
mod haplotype;
mod homopolymer;
mod reader;
mod region;
mod report;
mod vep;
mod variant;

use std::collections::HashMap;
use std::path::PathBuf;

use anyhow::{Context, Result, bail};
use clap::Parser;
use rust_htslib::faidx;

use crate::cli::{Cli, Commands, SnpIndelArgs};
use crate::compare::{ComparisonResult, compare_contig, finalize_haplotype_report};
use crate::haplotype::fasta_seq_names;
use crate::homopolymer::annotate_homopolymer_distance;
use crate::reader::{
    SampleMode, VcfSource, resolve_sample_mode, validate_contigs, validate_observed_contigs,
};
use crate::region::RegionSet;
use crate::report::{ReportMetadata, format_summary_md, write_summary_md, write_variants_tsv};
use crate::variant::{VariantKey, VariantRecord};
use crate::vep::{VepConfig, annotate_discordant, run_embedded_vep_cli};

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Snpindel(args) => run_snpindel(*args),
        Commands::Vep(vep_args) => run_embedded_vep_cli(&vep_args),
    }
}

fn run_snpindel(args: SnpIndelArgs) -> Result<()> {
    // Parse --region up front to catch invalid BED/region specs early.
    let regions = match args.region.as_deref() {
        Some(spec) => Some(RegionSet::from_arg(spec)?),
        None => None,
    };

    // Resolve and validate VEP cache up front (fail fast before scanning VCFs).
    let vep_cfg = if args.vep {
        Some(VepConfig::resolve(
            args.vep_cfg.as_deref().unwrap_or_default(),
            args.vep_release.unwrap_or(0),
            args.vep_cache_dir.as_deref(),
            &args.fasta,
        )?)
    } else {
        None
    };

    // Open and index reference FASTA up front (shared by haplotype reconciliation and homopolymer
    // distance, and guarantees the .fai exists before optional parallel `bcftools norm` runs).
    if !args.fasta.exists() {
        bail!("Reference FASTA file does not exist: {:?}", args.fasta);
    }
    let fa_reader = faidx::Reader::from_path(&args.fasta)
        .with_context(|| format!("Failed to open indexed FASTA {:?}", args.fasta))?;
    let fasta_contigs = fasta_seq_names(&fa_reader);

    // Open both VCF/VCF.GZ/BCF sources (with optional bcftools norm pipe).
    let mut a_src = VcfSource::open(&args.a_vcf, args.normalize, &args.fasta)?;
    let mut b_src = VcfSource::open(&args.b_vcf, args.normalize, &args.fasta)?;

    let region_contigs: Option<Vec<String>> = regions
        .as_ref()
        .map(|r| r.contigs().map(ToString::to_string).collect());

    validate_contigs(&a_src.meta, &b_src.meta, region_contigs.as_deref())?;

    let sample_mode = resolve_sample_mode(
        &a_src.meta,
        &b_src.meta,
        args.sample.as_deref(),
        args.sample_a.as_deref(),
        args.sample_b.as_deref(),
    )?;
    let (a_sidx, b_sidx) = match &sample_mode {
        SampleMode::SiteOnly => (None, None),
        SampleMode::Samples { a_idx, b_idx, .. } => (Some(*a_idx), Some(*b_idx)),
    };

    let a_meta = a_src.meta.clone();
    let b_meta = b_src.meta.clone();

    // Stream and compare contig-by-contig so peak RAM is bounded to one contig at a time
    // when inputs share the same contig order.
    let mut b_stash: HashMap<String, HashMap<VariantKey, VariantRecord>> = HashMap::new();
    let mut b_stash_order: Vec<String> = Vec::new();
    let mut b_done = false;
    let empty_map: HashMap<VariantKey, VariantRecord> = HashMap::new();
    let mut result = ComparisonResult::default();

    while let Some((chrom, a_map)) = a_src.next_contig(a_sidx)? {
        let b_map = if let Some(m) = b_stash.remove(&chrom) {
            Some(m)
        } else {
            let mut found = None;
            while !b_done {
                match b_src.next_contig(b_sidx)? {
                    Some((b_chrom, m)) => {
                        if b_chrom == chrom {
                            found = Some(m);
                            break;
                        } else {
                            b_stash_order.push(b_chrom.clone());
                            b_stash.insert(b_chrom, m);
                        }
                    }
                    None => {
                        b_done = true;
                    }
                }
            }
            found
        };

        compare_contig(
            &chrom,
            &a_map,
            b_map.as_ref().unwrap_or(&empty_map),
            regions.as_ref(),
            args.overlap_slop,
            &fa_reader,
            &fasta_contigs,
            &mut result,
        );
    }

    // Drain any contigs present only in B.
    for b_chrom in b_stash_order {
        if let Some(b_map) = b_stash.remove(&b_chrom) {
            compare_contig(
                &b_chrom,
                &empty_map,
                &b_map,
                regions.as_ref(),
                args.overlap_slop,
                &fa_reader,
                &fasta_contigs,
                &mut result,
            );
        }
    }
    while !b_done {
        match b_src.next_contig(b_sidx)? {
            Some((b_chrom, b_map)) => {
                compare_contig(
                    &b_chrom,
                    &empty_map,
                    &b_map,
                    regions.as_ref(),
                    args.overlap_slop,
                    &fa_reader,
                    &fasta_contigs,
                    &mut result,
                );
            }
            None => b_done = true,
        }
    }

    validate_observed_contigs(
        &a_meta,
        &b_meta,
        &a_src.seen_contigs,
        &b_src.seen_contigs,
        region_contigs.as_deref(),
    )?;

    if a_src.stats.missing_gt > 0 || b_src.stats.missing_gt > 0 {
        eprintln!(
            "Warning: skipped records without FORMAT/GT (A={}, B={})",
            a_src.stats.missing_gt, b_src.stats.missing_gt
        );
    }

    finalize_haplotype_report(&mut result);
    result.finalize();

    annotate_homopolymer_distance(
        &mut result.discordant,
        &fa_reader,
        &fasta_contigs,
        args.homopolymer_min_len,
        args.include_filtered,
    );

    if let Some(ref cfg) = vep_cfg {
        annotate_discordant(&mut result.discordant, cfg, args.include_filtered)?;
    }

    let meta = ReportMetadata {
        args: &args,
        sample_mode: &sample_mode,
        a_stats: &a_src.stats,
        b_stats: &b_src.stats,
    };

    let summary_md = format_summary_md(&result, &meta);
    print!("{summary_md}");

    let summary_path = PathBuf::from(format!("{}.summary.md", args.prefix));
    let variants_path = PathBuf::from(format!("{}.variants.tsv", args.prefix));
    write_summary_md(&summary_path, &summary_md)?;
    write_variants_tsv(
        &variants_path,
        &result,
        regions.is_some(),
        vep_cfg.is_some(),
        args.include_filtered,
    )?;

    Ok(())
}
