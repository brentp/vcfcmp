use std::fmt::Write as FmtWrite;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::cli::SnpIndelArgs;
use crate::compare::{Category, ComparisonResult, ContingencyCounts, SidePair, TiTvCounts};
use crate::haplotype::HaplotypeSummary;
use crate::reader::{ReadStats, SampleMode};
use crate::vaf::{VafBins, VafSpec, format_vaf};

pub struct ReportMetadata<'a> {
    pub args: &'a SnpIndelArgs,
    pub sample_mode: &'a SampleMode,
    pub vaf_a: &'a VafSpec,
    pub vaf_b: &'a VafSpec,
    pub a_stats: &'a ReadStats,
    pub b_stats: &'a ReadStats,
    /// VAF bins used with `--missing-gt vaf`.
    pub missing_gt_vaf: Option<&'a VafBins>,
}

/// Rows shown in the stratified tables: ALL, SNP, INDEL, plus MNV/OTHER when present.
fn strata(result: &ComparisonResult) -> Vec<(&'static str, &ContingencyCounts)> {
    let mut rows = vec![
        ("ALL", &result.all),
        ("SNP", &result.snp),
        ("INDEL", &result.indel),
    ];
    if !result.mnv.is_empty() {
        rows.push(("MNV", &result.mnv));
    }
    if !result.other.is_empty() {
        rows.push(("OTHER", &result.other));
    }
    rows
}

fn hap_pass_line(s: &mut String, label: &str, target: &str, hs: &HaplotypeSummary) {
    let mut line = format!(
        "  - {label}: reconciled {} cluster(s) ({} A ↔ {} B variants → `{target}`)",
        hs.matched_clusters, hs.matched_a_variants, hs.matched_b_variants
    );
    if hs.unevaluated_a_variants + hs.unevaluated_b_variants > 0 {
        let _ = write!(
            line,
            "; not evaluated: {} of {} A and {} of {} B candidates",
            hs.unevaluated_a_variants,
            hs.candidate_a_variants,
            hs.unevaluated_b_variants,
            hs.candidate_b_variants
        );
        let mut reasons = Vec::new();
        if hs.clusters_skipped_too_large > 0 {
            reasons.push(format!(
                "{} cluster(s) hit size/state cap",
                hs.clusters_skipped_too_large
            ));
        }
        if hs.clusters_skipped_ref_mismatch > 0 {
            reasons.push(format!(
                "{} cluster(s) with REF/FASTA mismatch",
                hs.clusters_skipped_ref_mismatch
            ));
        }
        if hs.clusters_skipped_out_of_bounds > 0 {
            reasons.push(format!(
                "{} cluster(s) past contig end",
                hs.clusters_skipped_out_of_bounds
            ));
        }
        if !reasons.is_empty() {
            let _ = write!(line, " ({})", reasons.join(", "));
        }
    }
    let _ = writeln!(s, "{line}");
}

/// Format the full markdown summary & contingency report.
pub fn format_summary_md(result: &ComparisonResult, meta: &ReportMetadata<'_>) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "# vcfcmp snpindel summary\n");
    let _ = writeln!(
        s,
        "- **VCF A (reference/truth):** `{}`",
        meta.args.a_vcf.display()
    );
    let _ = writeln!(s, "- **VCF B (query):** `{}`", meta.args.b_vcf.display());
    let _ = writeln!(s, "- **Reference FASTA:** `{}`", meta.args.fasta.display());
    match meta.sample_mode {
        SampleMode::SiteOnly => {
            let _ = writeln!(s, "- **Comparison mode:** site-only (no sample columns)");
        }
        SampleMode::Mixed {
            a_idx, sample_name, ..
        } => {
            let (sample_side, site_side) = if a_idx.is_some() {
                ("A", "B")
            } else {
                ("B", "A")
            };
            let _ = writeln!(
                s,
                "- **Comparison mode:** {sample_side} sample `{sample_name}` vs site-only {site_side} (VAFs compared)"
            );
        }
        SampleMode::Samples { a_name, b_name, .. } => {
            if a_name == b_name {
                let _ = writeln!(s, "- **Sample:** `{a_name}` (genotypes compared)");
            } else {
                let _ = writeln!(
                    s,
                    "- **Samples:** A=`{a_name}`, B=`{b_name}` (genotypes compared)"
                );
            }
        }
    }
    if meta.args.normalize {
        let _ = writeln!(
            s,
            "- **Normalization:** `bcftools norm -m -any -f {}` + internal parsimonious trimming",
            meta.args.fasta.display()
        );
    } else {
        let _ = writeln!(
            s,
            "- **Normalization:** biallelic records (multiallelics rejected) + parsimonious trimming"
        );
    }
    let _ = writeln!(
        s,
        "- **Homopolymer distance:** min length {} bp (distance 0 = overlapping/touching homopolymer)",
        meta.args.homopolymer_min_len
    );
    if let Some(ref reg) = meta.args.region {
        let _ = writeln!(s, "- **Region:** `{reg}`");
    }
    if *meta.vaf_a != VafSpec::Auto || *meta.vaf_b != VafSpec::Auto {
        if meta.vaf_a == meta.vaf_b {
            let _ = writeln!(s, "- **VAF discovery:** {}", meta.vaf_a.describe());
        } else {
            let _ = writeln!(
                s,
                "- **VAF discovery:** A={}, B={}",
                meta.vaf_a.describe(),
                meta.vaf_b.describe()
            );
        }
    }
    if meta.args.overlap_slop > 0 {
        let _ = writeln!(s, "- **Overlap slop:** {} bp", meta.args.overlap_slop);
    }
    if let Some(ref hr) = result.haplotype {
        let mut msg = "- **Haplotype reconciliation:** enabled (`--fasta`)".to_string();
        if !hr.contigs_missing_in_fasta.is_empty() {
            let _ = write!(
                msg,
                "; {} contig(s) absent from FASTA ({})",
                hr.contigs_missing_in_fasta.len(),
                hr.contigs_missing_in_fasta.join(", ")
            );
        }
        let _ = writeln!(s, "{msg}");
        hap_pass_line(
            &mut s,
            "genotype-level (PASS vs PASS)",
            "hap_match",
            &hr.genotype,
        );
        hap_pass_line(
            &mut s,
            "allele-level (PASS vs PASS, genotype ignored)",
            "hap_gt_mismatch",
            &hr.allele,
        );
        hap_pass_line(
            &mut s,
            "filter-aware (PASS vs filtered, allele-level)",
            "hap_*_filt*",
            &hr.filtered,
        );
    }
    if result.ref_mismatch.a + result.ref_mismatch.b > 0 {
        let _ = writeln!(
            s,
            "- **REF/FASTA mismatches:** A={}, B={} record(s) (check reference genome build)",
            result.ref_mismatch.a, result.ref_mismatch.b
        );
    }
    if result.out_of_bounds.a + result.out_of_bounds.b > 0 {
        let _ = writeln!(
            s,
            "- **Records past FASTA contig end:** A={}, B={}",
            result.out_of_bounds.a, result.out_of_bounds.b
        );
    }
    if meta.args.vep {
        let _ = writeln!(
            s,
            "- **VEP:** enabled (`{}`, release {}) — discordant variants annotated via `vep-rs --pick`",
            meta.args.vep_cfg.as_deref().unwrap_or(""),
            meta.args.vep_release.unwrap_or(0)
        );
    }
    if meta.a_stats.duplicates > 0 || meta.b_stats.duplicates > 0 {
        let _ = writeln!(
            s,
            "- **Deduplicated duplicate keys:** A={}, B={} (kept PASS over filtered, then highest GQ)",
            meta.a_stats.duplicates, meta.b_stats.duplicates
        );
    }
    if result.dedup_alt_reps.a > 0 || result.dedup_alt_reps.b > 0 {
        let _ = writeln!(
            s,
            "- **Deduplicated alternate representations:** A={}, B={} (equivalent variants already represented in the same VCF)",
            result.dedup_alt_reps.a, result.dedup_alt_reps.b
        );
    }
    if let Some(bins) = meta.missing_gt_vaf {
        let _ = writeln!(
            s,
            "- **Missing genotypes (`--missing-gt vaf`):** where either side lacks a genotype, calls match when VAFs agree (bins {}, wiggle min({}, {} × edge)); kept no-GT records: A={}, B={}",
            bins.labels[..bins.numeric_bins()].join(", "),
            bins.wiggle_max,
            bins.wiggle_frac,
            meta.a_stats.kept_missing_gt,
            meta.b_stats.kept_missing_gt
        );
    }
    if meta.a_stats.missing_gt > 0 || meta.b_stats.missing_gt > 0 {
        let _ = writeln!(
            s,
            "- **Skipped records without FORMAT/GT:** A={}, B={} (keep them with `--missing-gt vaf`)",
            meta.a_stats.missing_gt, meta.b_stats.missing_gt
        );
    }

    let rows = strata(result);

    let _ = writeln!(
        s,
        "\n## Genotype-level Metrics (comparable to `vcfeval` default)\n"
    );
    write_metric_header(&mut s);
    for (label, c) in &rows {
        write_metric_row(
            &mut s,
            label,
            c.tp,
            c.fn_count(),
            c.fp_count(),
            c.recall(),
            c.precision(),
            c.f1(),
        );
    }

    let _ = writeln!(
        s,
        "\n## Allele-level Metrics (genotype ignored; comparable to `vcfeval --squash-ploidy`)\n"
    );
    write_metric_header(&mut s);
    for (label, c) in &rows {
        write_metric_row(
            &mut s,
            label,
            c.allele_tp(),
            c.allele_fn_count(),
            c.allele_fp_count(),
            c.allele_recall(),
            c.allele_precision(),
            c.allele_f1(),
        );
    }

    let _ = writeln!(s, "\n## Category Breakdown\n");
    let _ = writeln!(
        s,
        "| Type | GT=<br>(PASS) | GT<br>Mismatch<br>(PASS) | A-only<br>(PASS) | B-only<br>(PASS) | A=PASS /<br>B=Filt | A=Filt /<br>B=PASS | Both<br>Filt | A-only<br>(Filt) | B-only<br>(Filt) | Jaccard |"
    );
    let _ = writeln!(s, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for (label, c) in &rows {
        let _ = writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            label,
            fmt_pair(c.tp),
            fmt_pair(c.gt_mismatch),
            c.a_only_pass,
            c.b_only_pass,
            fmt_pair(c.a_pass_b_filt),
            fmt_pair(c.a_filt_b_pass),
            fmt_pair(c.shared_filt),
            c.a_only_filt,
            c.b_only_filt,
            fmt_opt_rate(c.jaccard()),
        );
    }

    let _ = writeln!(s, "\n## Overall A × B Matrix (ALL Variants)\n");
    let a = &result.all;
    let _ = writeln!(
        s,
        "| A / B | B = PASS | B = Filtered | B = Absent | Row Total |"
    );
    let _ = writeln!(s, "|---|---:|---:|---:|---:|");
    // Rows count A's variants and columns count B's variants (they differ only for N-to-M
    // haplotype matches).
    let a_pass_row = a.a_pass_total();
    let a_filt_row = a.a_filt_b_pass.a + a.shared_filt.a + a.a_only_filt;
    let a_abs_row = a.b_only_pass + a.b_only_filt;
    let b_pass_col = a.b_pass_total();
    let b_filt_col = a.a_pass_b_filt.b + a.shared_filt.b + a.b_only_filt;
    let b_abs_col = a.a_only_pass + a.a_only_filt;
    let balanced = a.tp.a == a.tp.b
        && a.gt_mismatch.a == a.gt_mismatch.b
        && a.a_pass_b_filt.a == a.a_pass_b_filt.b
        && a.a_filt_b_pass.a == a.a_filt_b_pass.b
        && a.shared_filt.a == a.shared_filt.b;
    let grand_total_cell = if balanced {
        format!("{}", a_pass_row + a_filt_row + a_abs_row)
    } else {
        format!(
            "A: {} / B: {}",
            a_pass_row + a_filt_row,
            b_pass_col + b_filt_col
        )
    };
    let pass_pass = SidePair {
        a: a.tp.a + a.gt_mismatch.a,
        b: a.tp.b + a.gt_mismatch.b,
    };
    let _ = writeln!(
        s,
        "| **A = PASS** | {} (GT=: {}, GT≠: {}) | {} | {} | {} |",
        fmt_pair(pass_pass),
        fmt_pair(a.tp),
        fmt_pair(a.gt_mismatch),
        fmt_pair(a.a_pass_b_filt),
        a.a_only_pass,
        a_pass_row
    );
    let _ = writeln!(
        s,
        "| **A = Filtered** | {} | {} | {} | {} |",
        fmt_pair(a.a_filt_b_pass),
        fmt_pair(a.shared_filt),
        a.a_only_filt,
        a_filt_row
    );
    let _ = writeln!(
        s,
        "| **A = Absent** | {} | {} | 0 | {} |",
        a.b_only_pass, a.b_only_filt, a_abs_row
    );
    let _ = writeln!(
        s,
        "| **Col Total** | {} | {} | {} | {} |",
        b_pass_col, b_filt_col, b_abs_col, grand_total_cell
    );

    if !result.snp.is_empty() {
        let _ = writeln!(s, "\n## SNP Ti/Tv Summary (PASS)\n");
        let _ = writeln!(
            s,
            "| Subset | Transitions (Ti) | Transversions (Tv) | Ti/Tv |"
        );
        let _ = writeln!(s, "|---|---:|---:|---:|");
        write_titv_row(&mut s, "A PASS", &result.titv.a_pass);
        write_titv_row(&mut s, "B PASS", &result.titv.b_pass);
        write_titv_row(
            &mut s,
            "Shared PASS (GT=, A side)",
            &result.titv.shared_pass,
        );
        write_titv_row(&mut s, "A-only PASS", &result.titv.a_only_pass);
        write_titv_row(&mut s, "B-only PASS", &result.titv.b_only_pass);
    }

    let emitted: Vec<&crate::compare::DiscordantVariant> = result
        .discordant
        .iter()
        .filter(|v| v.category.should_emit(meta.args.include_filtered))
        .collect();

    write_tsv_breakdown_table(
        &mut s,
        &format!(
            "Variants in TSV by Homopolymer Distance (min length {} bp)",
            meta.args.homopolymer_min_len
        ),
        "Distance",
        &["0 bp", "1-5 bp", "6-20 bp", ">20 bp", "NA"],
        true,
        &emitted,
        |v| match v.dist_to_homopolymer {
            Some(0) => 0,
            Some(1..=5) => 1,
            Some(6..=20) => 2,
            Some(_) => 3,
            None => 4,
        },
    );

    if meta.args.vep {
        write_tsv_breakdown_table(
            &mut s,
            "Variants in TSV by VEP IMPACT",
            "IMPACT",
            &["HIGH", "MODERATE", "LOW", "MODIFIER", "OTHER/NA"],
            false,
            &emitted,
            |v| match v.vep.as_ref().map(|a| a.impact.as_str()) {
                Some("HIGH") => 0,
                Some("MODERATE") => 1,
                Some("LOW") => 2,
                Some("MODIFIER") => 3,
                _ => 4,
            },
        );
    }

    let _ = writeln!(s, "\n## Notes\n");
    let _ = writeln!(
        s,
        "- Missing FILTER (`.`) is treated as `PASS`. Non-carrier genotypes (`0/0`{}) and symbolic `*`/`<NON_REF>` alleles are ignored.",
        if meta.missing_gt_vaf.is_some() {
            "; `./.` is kept and compared by VAF"
        } else {
            ", `./.`"
        }
    );
    let _ = writeln!(
        s,
        "- `TP (A)` counts A's matched PASS variants (`Recall = TP_A / A_PASS`); `TP (B)` counts B's matched PASS variants (`Precision = TP_B / B_PASS`). They differ only when a haplotype match pairs N variants in A with M in B (counted like `vcfeval` TP-baseline / TP-call). Cells shown as `x/y` give A's and B's counts."
    );
    let _ = writeln!(
        s,
        "- Genotype-level TP requires matching alleles and genotypes; allele-level TP also counts `gt_mismatch` and `hap_gt_mismatch` (same alleles, different genotype). Filtered calls in either set are never TP."
    );
    if meta.args.include_filtered {
        let _ = writeln!(
            s,
            "- `{}.variants.tsv` includes all evaluated variants (`shared_pass`, PASS-involved discrepancies, haplotype-reconciled rows, and filtered-only/both-filtered rows via `--include-filtered`).",
            meta.args.prefix
        );
    } else {
        let _ = writeln!(
            s,
            "- `{}.variants.tsv` includes all `shared_pass` true positives, PASS-involved discrepancies, and haplotype-reconciled rows (`hap_*`). Pass `--include-filtered` to also emit filtered-only/both-filtered rows.",
            meta.args.prefix
        );
    }

    s
}

/// Pad every markdown table in `md` to fixed-width columns so it reads well as plain text (it
/// still renders as the same markdown). Columns whose separator is `---:` are right-aligned.
/// Header cells are split at `<br>` and stacked bottom-aligned over several lines, which is for
/// the terminal only; replace `<br>` with a space first for a markdown file.
pub fn align_markdown_tables(md: &str) -> String {
    let mut out = String::with_capacity(md.len() * 2);
    let lines: Vec<&str> = md.lines().collect();
    let mut i = 0;
    while i < lines.len() {
        if !is_table_line(lines[i]) {
            out.push_str(lines[i]);
            out.push('\n');
            i += 1;
            continue;
        }
        let start = i;
        while i < lines.len() && is_table_line(lines[i]) {
            i += 1;
        }
        out.push_str(&align_table(&lines[start..i]));
    }
    out
}

fn is_table_line(line: &str) -> bool {
    let t = line.trim();
    t.len() >= 2 && t.starts_with('|') && t.ends_with('|')
}

fn table_cells(line: &str) -> Vec<String> {
    let t = line.trim();
    t[1..t.len() - 1]
        .split('|')
        .map(|c| c.trim().to_string())
        .collect()
}

fn is_separator_row(cells: &[String]) -> bool {
    cells.iter().all(|c| {
        let c = c.trim_end_matches(':');
        !c.is_empty() && c.chars().all(|ch| ch == '-')
    })
}

/// Align one table: a header row (stacked at `<br>`), a `---` / `---:` separator, then
/// single-line body rows. Anything else is left as is.
fn align_table(lines: &[&str]) -> String {
    let mut rows: Vec<Vec<String>> = lines.iter().map(|l| table_cells(l)).collect();
    let ncols = rows[0].len();
    if rows.len() < 2 || !is_separator_row(&rows[1]) || rows.iter().any(|r| r.len() != ncols) {
        return lines.iter().map(|l| format!("{l}\n")).collect();
    }
    let body = rows.split_off(2);
    let right: Vec<bool> = rows[1].iter().map(|c| c.ends_with(':')).collect();

    // Stack header cells bottom-aligned: a cell with fewer parts is padded with blanks on top.
    let parts: Vec<Vec<&str>> = rows[0]
        .iter()
        .map(|c| c.split("<br>").map(str::trim).collect())
        .collect();
    let height = parts.iter().map(Vec::len).max().unwrap_or(1);
    let header: Vec<Vec<&str>> = (0..height)
        .map(|line| {
            parts
                .iter()
                .map(|p| {
                    if line + p.len() < height {
                        ""
                    } else {
                        p[line + p.len() - height]
                    }
                })
                .collect()
        })
        .collect();

    let mut widths = vec![3usize; ncols];
    let body_cells = body
        .iter()
        .map(|r| r.iter().map(String::as_str).collect::<Vec<_>>());
    for row in header.iter().cloned().chain(body_cells) {
        for (w, cell) in widths.iter_mut().zip(row) {
            *w = (*w).max(cell.chars().count());
        }
    }

    let mut out = String::new();
    let mut push_row = |cells: Vec<&str>| {
        out.push('|');
        for ((&w, &r), cell) in widths.iter().zip(&right).zip(cells) {
            let pad = " ".repeat(w - cell.chars().count());
            let _ = if r {
                write!(out, " {pad}{cell} |")
            } else {
                write!(out, " {cell}{pad} |")
            };
        }
        out.push('\n');
    };
    for row in &header {
        push_row(row.clone());
    }
    let sep: Vec<String> = widths
        .iter()
        .zip(&right)
        .map(|(&w, &r)| {
            if r {
                format!("{}:", "-".repeat(w - 1))
            } else {
                "-".repeat(w)
            }
        })
        .collect();
    push_row(sep.iter().map(String::as_str).collect());
    for row in &body {
        push_row(row.iter().map(String::as_str).collect());
    }
    out
}

fn write_tsv_breakdown_table<F>(
    s: &mut String,
    heading: &str,
    first_col: &str,
    labels: &[&str],
    skip_empty_last: bool,
    emitted: &[&crate::compare::DiscordantVariant],
    bucket_of: F,
) where
    F: Fn(&crate::compare::DiscordantVariant) -> usize,
{
    let _ = writeln!(s, "\n## {heading}\n");
    let _ = writeln!(
        s,
        "| {first_col} | Hap<br>Match | GT<br>Mismatch | A-only<br>(PASS) | B-only<br>(PASS) | A=PASS /<br>B=Filt | A=Filt /<br>B=PASS | Other<br>(Filt) | Total |"
    );
    let _ = writeln!(s, "|---|---:|---:|---:|---:|---:|---:|---:|---:|");
    let mut buckets = vec![[0u64; 7]; labels.len()];
    for v in emitted {
        if let Some(col) = tsv_category_col(v.category) {
            buckets[bucket_of(v)][col] += 1;
        }
    }
    for (idx, (label, cols)) in labels.iter().zip(&buckets).enumerate() {
        let tot: u64 = cols.iter().sum();
        if skip_empty_last && idx + 1 == labels.len() && tot == 0 {
            continue;
        }
        let _ = writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            label, cols[0], cols[1], cols[2], cols[3], cols[4], cols[5], cols[6], tot
        );
    }
}

fn tsv_category_col(cat: Category) -> Option<usize> {
    match cat {
        Category::HapMatch => Some(0),
        Category::GtMismatch | Category::HapGtMismatch => Some(1),
        Category::AOnlyPass => Some(2),
        Category::BOnlyPass => Some(3),
        Category::APassBFilt | Category::HapAPassBFilt => Some(4),
        Category::AFiltBPass | Category::HapAFiltBPass => Some(5),
        Category::SharedFilt
        | Category::HapSharedFilt
        | Category::AOnlyFilt
        | Category::BOnlyFilt => Some(6),
        Category::SharedPass => None,
    }
}

fn write_metric_header(s: &mut String) {
    let _ = writeln!(
        s,
        "| Type | TP (A) | TP (B) | FN | FP | Recall (A→B) | Precision (A→B) | F1 |"
    );
    let _ = writeln!(s, "|---|---:|---:|---:|---:|---:|---:|---:|");
}

#[allow(clippy::too_many_arguments)]
fn write_metric_row(
    s: &mut String,
    label: &str,
    tp: SidePair,
    fn_count: u64,
    fp_count: u64,
    recall: Option<f64>,
    precision: Option<f64>,
    f1: Option<f64>,
) {
    let _ = writeln!(
        s,
        "| {} | {} | {} | {} | {} | {} | {} | {} |",
        label,
        tp.a,
        tp.b,
        fn_count,
        fp_count,
        fmt_opt_pct(recall),
        fmt_opt_pct(precision),
        fmt_opt_pct(f1),
    );
}

fn fmt_pair(p: SidePair) -> String {
    if p.a == p.b {
        p.a.to_string()
    } else {
        format!("{}/{}", p.a, p.b)
    }
}

fn write_titv_row(s: &mut String, label: &str, c: &TiTvCounts) {
    let ratio = match c.ratio() {
        Some(r) => format!("{r:.3}"),
        None => "NA".to_string(),
    };
    let _ = writeln!(s, "| {} | {} | {} | {} |", label, c.ti, c.tv, ratio);
}

/// A rate in `[0, 1]` as a percent with one decimal (e.g. `72.7%`), or `NA`.
fn fmt_opt_pct(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{:.1}%", 100.0 * x),
        None => "NA".to_string(),
    }
}

fn fmt_opt_rate(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{x:.4}"),
        None => "NA".to_string(),
    }
}

fn ensure_parent_dir(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .with_context(|| format!("Failed to create output directory {:?}", parent))?;
    }
    Ok(())
}

pub fn write_summary_md(path: &Path, content: &str) -> Result<()> {
    ensure_parent_dir(path)?;
    let mut f =
        File::create(path).with_context(|| format!("Failed to create summary file {:?}", path))?;
    f.write_all(content.as_bytes())
        .with_context(|| format!("Failed to write summary file {:?}", path))?;
    Ok(())
}

fn opt_to_string<T: ToString>(v: Option<T>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| ".".to_string())
}

/// Columns every `variants.tsv` starts with.
pub const VARIANTS_TSV_COLUMNS: [&str; 19] = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "var_type",
    "category",
    "a_filter",
    "b_filter",
    "a_gt",
    "b_gt",
    "a_dp",
    "a_gq",
    "a_vaf",
    "b_dp",
    "b_gq",
    "b_vaf",
    "overlapping_other",
    "hap_group",
    "dist_to_homopolymer",
];
/// Added after [`VARIANTS_TSV_COLUMNS`] with `--region`.
pub const VARIANTS_TSV_REGION_COLUMN: &str = "dist_to_region_bound";
/// Added after the region column with `--vep`.
pub const VARIANTS_TSV_VEP_COLUMNS: [&str; 3] = ["vep_impact", "vep_consequence", "vep_symbol"];

pub fn write_variants_tsv(
    path: &Path,
    result: &ComparisonResult,
    has_region: bool,
    has_vep: bool,
    echtvar_columns: &[String],
    include_filtered: bool,
) -> Result<()> {
    ensure_parent_dir(path)?;
    let file =
        File::create(path).with_context(|| format!("Failed to create variants TSV {:?}", path))?;
    let mut w = BufWriter::new(file);

    let mut header: Vec<&str> = VARIANTS_TSV_COLUMNS.to_vec();
    if has_region {
        header.push(VARIANTS_TSV_REGION_COLUMN);
    }
    if has_vep {
        header.extend(VARIANTS_TSV_VEP_COLUMNS);
    }
    header.extend(echtvar_columns.iter().map(String::as_str));
    writeln!(w, "{}", header.join("\t"))?;

    for v in result
        .discordant
        .iter()
        .filter(|v| v.category.should_emit(include_filtered))
    {
        let ov = if v.overlapping_other.is_empty() {
            ".".to_string()
        } else {
            v.overlapping_other.join(";")
        };

        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            v.chrom,
            v.key.pos_1based(),
            v.key.ref_allele,
            v.key.alt_allele,
            v.key.detailed_type(),
            v.category.as_str(),
            v.a.as_ref().map_or(".", |s| s.filter.as_ref()),
            v.b.as_ref().map_or(".", |s| s.filter.as_ref()),
            opt_to_string(v.a.as_ref().map(|s| &s.gt)),
            opt_to_string(v.b.as_ref().map(|s| &s.gt)),
            opt_to_string(v.a.as_ref().and_then(|s| s.dp)),
            opt_to_string(v.a.as_ref().and_then(|s| s.gq)),
            v.a.as_ref()
                .and_then(|s| s.vaf)
                .map_or_else(|| ".".to_string(), format_vaf),
            opt_to_string(v.b.as_ref().and_then(|s| s.dp)),
            opt_to_string(v.b.as_ref().and_then(|s| s.gq)),
            v.b.as_ref()
                .and_then(|s| s.vaf)
                .map_or_else(|| ".".to_string(), format_vaf),
            ov,
            opt_to_string(v.hap_group),
            opt_to_string(v.dist_to_homopolymer),
        )?;

        if has_region {
            write!(w, "\t{}", opt_to_string(v.dist_to_region_bound))?;
        }
        if has_vep {
            if let Some(ref ann) = v.vep {
                write!(w, "\t{}\t{}\t{}", ann.impact, ann.consequence, ann.symbol)?;
            } else {
                write!(w, "\t.\t.\t.")?;
            }
        }
        for i in 0..echtvar_columns.len() {
            write!(w, "\t{}", v.echtvar.get(i).map_or(".", String::as_str))?;
        }
        writeln!(w)?;
    }

    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod align_tests {
    use super::align_markdown_tables;

    #[test]
    fn test_align_markdown_tables() {
        let md = "# t\n\n| Type | TP | Recall |\n|---|---:|---:|\n| ALL | 12 | 0.5000 |\n| SNP | 3 | NA |\n\ntext | not a table\n";
        let got = align_markdown_tables(md);
        let want = "# t\n\n\
| Type |  TP | Recall |\n\
| ---- | --: | -----: |\n\
| ALL  |  12 | 0.5000 |\n\
| SNP  |   3 |     NA |\n\
\n\
text | not a table\n";
        assert_eq!(got, want);
    }

    #[test]
    fn test_wrapped_headers_stack_bottom_aligned() {
        let md = "| Type | GT<br>Mismatch<br>(PASS) | Total |\n|---|---:|---:|\n| ALL | 7 | 10 |\n";
        let want = "\
|      |       GT |       |\n\
|      | Mismatch |       |\n\
| Type |   (PASS) | Total |\n\
| ---- | -------: | ----: |\n\
| ALL  |        7 |    10 |\n";
        assert_eq!(align_markdown_tables(md), want);
        // For the markdown file, `<br>` is replaced first so the header stays one line.
        assert!(
            align_markdown_tables(&md.replace("<br>", " "))
                .starts_with("| Type | GT Mismatch (PASS) | Total |")
        );
    }
}
