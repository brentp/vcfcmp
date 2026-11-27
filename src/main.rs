mod cli;
mod compare;
mod haplotype;
mod homopolymer;
mod reader;
mod reference;
mod region;
mod report;
mod vep;
mod variant;

use std::path::PathBuf;

use anyhow::Result;
use clap::Parser;

use crate::cli::{Cli, Commands, SnpIndelArgs};
use crate::compare::{CompareOptions, ComparisonResult, compare_contig, finalize_haplotype_report};
use crate::reader::{
    ObservedContigs, SampleMode, VcfSource, resolve_sample_mode, contig_length_mismatches,
    validate_contigs,
};
use crate::reference::Reference;
use crate::region::RegionSet;
use crate::report::{ReportMetadata, format_summary_md, write_summary_md, write_variants_tsv};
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

    // Open and index the reference FASTA up front (guarantees the .fai exists before the
    // optional parallel `bcftools norm` runs).
    let reference = Reference::open(&args.fasta)?;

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

    for (label, meta) in [("A", &a_src.meta), ("B", &b_src.meta)] {
        let mismatches = contig_length_mismatches(meta, |c| reference.contig_len(c));
        if let Some((c, vcf_len, fa_len)) = mismatches.first() {
            eprintln!(
                "Warning: {} contig(s) in VCF {label}'s header have a different length than the reference FASTA \
                 (e.g. '{c}': {vcf_len} vs {fa_len}); check that both use the same genome build",
                mismatches.len()
            );
        }
    }

    let a_meta = a_src.meta.clone();
    let b_meta = b_src.meta.clone();
    let opts = CompareOptions {
        regions: regions.as_ref(),
        overlap_slop: args.overlap_slop,
        homopolymer_min_len: args.homopolymer_min_len,
        include_filtered: args.include_filtered,
    };

    // Stream and compare contig-by-contig so peak RAM is bounded to one contig at a time
    // when inputs share the same contig order. B contigs read ahead while looking for A's
    // current contig are stashed (in read order) until A reaches them.
    let mut observed = ObservedContigs::default();
    let mut b_stash: Vec<(String, compare::VariantMap)> = Vec::new();
    let mut b_done = false;
    let mut result = ComparisonResult::default();

    while let Some((chrom, a_map)) = a_src.next_contig(a_sidx)? {
        observed.observe(true, &chrom, &a_meta, &b_meta)?;
        let mut b_map = b_stash
            .iter()
            .position(|(c, _)| *c == chrom)
            .map(|i| b_stash.remove(i).1);
        while b_map.is_none() && !b_done {
            match b_src.next_contig(b_sidx)? {
                Some((b_chrom, m)) => {
                    observed.observe(false, &b_chrom, &a_meta, &b_meta)?;
                    if b_chrom == chrom {
                        b_map = Some(m);
                    } else {
                        b_stash.push((b_chrom, m));
                    }
                }
                None => b_done = true,
            }
        }
        compare_contig(&chrom, a_map, b_map.unwrap_or_default(), &reference, &opts, &mut result)?;
    }

    // Contigs present only in B: the stash, then whatever B has not read yet.
    for (b_chrom, b_map) in b_stash {
        compare_contig(&b_chrom, Default::default(), b_map, &reference, &opts, &mut result)?;
    }
    while !b_done {
        match b_src.next_contig(b_sidx)? {
            Some((b_chrom, b_map)) => {
                observed.observe(false, &b_chrom, &a_meta, &b_meta)?;
                compare_contig(&b_chrom, Default::default(), b_map, &reference, &opts, &mut result)?;
            }
            None => b_done = true,
        }
    }

    observed.validate_regions(region_contigs.as_deref())?;

    if a_src.stats.missing_gt > 0 || b_src.stats.missing_gt > 0 {
        eprintln!(
            "Warning: skipped records without FORMAT/GT (A={}, B={})",
            a_src.stats.missing_gt, b_src.stats.missing_gt
        );
    }

    finalize_haplotype_report(&mut result);
    result.finalize();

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
