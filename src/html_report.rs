use std::fmt::Write as FmtWrite;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::aggregate::{
    AggregateReport, BinCounts, DualModeGrid, DualVafHistograms, MatchMode, RegionStratum,
    TypeVafGrid, VAR_TYPE_LABELS, VafConcordance, VafHistograms,
};
use crate::vaf::{VafBins, format_vaf};

fn ensure_parent_dir(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .with_context(|| format!("Failed to create output directory {:?}", parent))?;
    }
    Ok(())
}

fn fmt_opt_rate(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{x:.6}"),
        None => "NA".to_string(),
    }
}

fn fmt_opt_pct(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{:.2}%", x * 100.0),
        None => "NA".to_string(),
    }
}

/// Write the machine-readable tidy TSV report (`<prefix>.report.tsv`).
pub fn write_aggregate_tsv(path: &Path, report: &AggregateReport) -> Result<()> {
    ensure_parent_dir(path)?;
    let file =
        File::create(path).with_context(|| format!("Failed to create report TSV {:?}", path))?;
    let mut w = BufWriter::new(file);

    writeln!(
        w,
        "sample\tmode\tregion\tregion_status\tvar_type\tvaf_bin\ttp_a\ttp_b\tfn\tfp\tvaf_mm_a\tvaf_mm_b\trecall\tprecision\tf1\ta_pass_total\tb_pass_total\ta_pass_b_filt\ta_filt_b_pass\tgt_mismatch_a\tgt_mismatch_b"
    )?;

    write_entity_tsv(
        &mut w,
        "ALL",
        &report.pooled_overall,
        &report.pooled_regions,
        &report.vaf_bins,
    )?;

    if report.samples.len() > 1 {
        for s in &report.samples {
            write_entity_tsv(&mut w, &s.name, &s.overall, &s.regions, &report.vaf_bins)?;
        }
    }

    w.flush()?;
    Ok(())
}

/// Write all allele-level VAF-mismatched variants to `<prefix>.vaf_mismatches.tsv`.
pub fn write_vaf_mismatches_tsv(path: &Path, report: &AggregateReport) -> Result<()> {
    ensure_parent_dir(path)?;
    let file = File::create(path)
        .with_context(|| format!("Failed to create VAF mismatches TSV {:?}", path))?;
    let mut w = BufWriter::new(file);

    writeln!(
        w,
        "sample\tchrom\tpos\tref\talt\tvar_type\tcategory\ta_vaf\tb_vaf\tdelta_vaf\ta_bin\tb_bin\ta_dp\tb_dp\tregions_in"
    )?;

    for m in &report.vaf_mismatches {
        let delta = m.b_vaf - m.a_vaf;
        let a_dp = m.a_dp.map_or_else(|| ".".to_string(), |v| v.to_string());
        let b_dp = m.b_dp.map_or_else(|| ".".to_string(), |v| v.to_string());
        let regs = if m.regions_in.is_empty() {
            ".".to_string()
        } else {
            m.regions_in.join(",")
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
            m.sample,
            m.chrom,
            m.pos,
            m.ref_allele,
            m.alt_allele,
            m.var_type,
            m.category,
            format_vaf(m.a_vaf),
            format_vaf(m.b_vaf),
            delta,
            m.a_bin,
            m.b_bin,
            a_dp,
            b_dp,
            regs,
        )?;
    }

    w.flush()?;
    Ok(())
}

fn write_entity_tsv<W: Write>(
    w: &mut W,
    sample: &str,
    overall: &DualModeGrid,
    regions: &[RegionStratum],
    vaf_bins: &VafBins,
) -> Result<()> {
    for mode in [MatchMode::Allele, MatchMode::Genotype] {
        write_grid_tsv(w, sample, mode, "ALL", "all", overall.get(mode), vaf_bins)?;
        for reg in regions {
            write_grid_tsv(
                w,
                sample,
                mode,
                &reg.name,
                "in",
                reg.inside.get(mode),
                vaf_bins,
            )?;
            write_grid_tsv(
                w,
                sample,
                mode,
                &reg.name,
                "out",
                reg.outside.get(mode),
                vaf_bins,
            )?;
        }
    }
    Ok(())
}

fn write_grid_tsv<W: Write>(
    w: &mut W,
    sample: &str,
    mode: MatchMode,
    region: &str,
    region_status: &str,
    grid: &TypeVafGrid,
    vaf_bins: &VafBins,
) -> Result<()> {
    let show_na = grid.has_any_na();
    let all_bins = grid.all_types_bins();

    let mut type_rows: Vec<(&str, &[BinCounts])> = vec![
        ("ALL", &all_bins),
        ("SNP", &grid.by_type[0]),
        ("INDEL", &grid.by_type[1]),
    ];
    for vt_idx in [2usize, 3usize] {
        if !grid.type_is_empty(vt_idx) {
            type_rows.push((VAR_TYPE_LABELS[vt_idx], &grid.by_type[vt_idx]));
        }
    }

    let num_bins = if show_na {
        vaf_bins.total_bins()
    } else {
        vaf_bins.numeric_bins()
    };

    for (vt_label, bins) in type_rows {
        let global = TypeVafGrid::rollup_global(bins);
        write_tsv_row(
            w,
            sample,
            mode.as_str(),
            region,
            region_status,
            vt_label,
            "ALL",
            &global,
            true,
        )?;
        for (label, bin) in vaf_bins.labels.iter().zip(bins.iter()).take(num_bins) {
            write_tsv_row(
                w,
                sample,
                mode.as_str(),
                region,
                region_status,
                vt_label,
                label,
                bin,
                false,
            )?;
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_tsv_row<W: Write>(
    w: &mut W,
    sample: &str,
    mode: &str,
    region: &str,
    region_status: &str,
    var_type: &str,
    vaf_bin: &str,
    c: &BinCounts,
    is_global: bool,
) -> Result<()> {
    writeln!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        sample,
        mode,
        region,
        region_status,
        var_type,
        vaf_bin,
        c.tp_a,
        c.tp_b,
        c.fn_count,
        c.fp_count,
        c.vaf_mm_a,
        c.vaf_mm_b,
        fmt_opt_rate(c.recall(is_global)),
        fmt_opt_rate(c.precision(is_global)),
        fmt_opt_rate(c.f1(is_global)),
        c.a_pass_total(is_global),
        c.b_pass_total(is_global),
        c.a_pass_b_filt,
        c.a_filt_b_pass,
        c.gt_mismatch_a,
        c.gt_mismatch_b,
    )?;
    Ok(())
}

/// Format a concise terminal summary (printed to stdout by `vcfcmp report`).
pub fn format_stdout_summary(
    report: &AggregateReport,
    html_path: &Path,
    tsv_path: &Path,
    mm_path: &Path,
) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "=== {} ===", report.title);
    let _ = writeln!(
        s,
        "Inputs: {} file(s) | Rows: {} | VAF bins: {} | Wiggle: min({}, {} * edge)",
        report.samples.len(),
        report.total_rows,
        report.vaf_bins.labels[..report.vaf_bins.numeric_bins()].join(", "),
        format_vaf(report.vaf_bins.wiggle_max),
        format_vaf(report.vaf_bins.wiggle_frac),
    );
    let g = &report.pooled_overall.allele;
    let _ = writeln!(s, "\nAllele-level Overall (SNP / INDEL):");
    for (label, bins) in [
        ("ALL  ", g.all_types_bins()),
        ("SNP  ", g.by_type[0].clone()),
        ("INDEL", g.by_type[1].clone()),
    ] {
        let r = TypeVafGrid::rollup_global(&bins);
        let _ = writeln!(
            s,
            "  {label}  Recall={}  Precision={}  F1={}  (TP={}/{}, FN={}, FP={}, VAF_MM={}/{})",
            fmt_opt_pct(r.recall(true)),
            fmt_opt_pct(r.precision(true)),
            fmt_opt_pct(r.f1(true)),
            r.tp_a,
            r.tp_b,
            r.fn_count,
            r.fp_count,
            r.vaf_mm_a,
            r.vaf_mm_b,
        );
    }
    if !report.pooled_regions.is_empty() {
        let _ = writeln!(s, "\nRegion Stratification (Allele-level):");
        for reg in &report.pooled_regions {
            for (status, grid) in [("in ", &reg.inside.allele), ("out", &reg.outside.allele)] {
                let snp = TypeVafGrid::rollup_global(&grid.by_type[0]);
                let ind = TypeVafGrid::rollup_global(&grid.by_type[1]);
                let _ = writeln!(
                    s,
                    "  {} [{}]  SNP R={}/P={}  |  INDEL R={}/P={}",
                    reg.name,
                    status,
                    fmt_opt_pct(snp.recall(true)),
                    fmt_opt_pct(snp.precision(true)),
                    fmt_opt_pct(ind.recall(true)),
                    fmt_opt_pct(ind.precision(true)),
                );
            }
        }
    }
    let _ = writeln!(s, "\nOutputs:");
    let _ = writeln!(s, "  HTML:           {}", html_path.display());
    let _ = writeln!(s, "  TSV:            {}", tsv_path.display());
    let _ = writeln!(s, "  VAF mismatches: {}", mm_path.display());
    s
}

/// Write the self-contained interactive HTML report (`<prefix>.report.html`).
pub fn write_aggregate_html(path: &Path, report: &AggregateReport) -> Result<()> {
    ensure_parent_dir(path)?;
    let json = serialize_report_json(report);
    // Escape `<` and `>` as Unicode escapes so sequences like `</script>` or `<!--` in user-supplied
    // titles, sample names, or region labels can never break out of the embedded JSON script block.
    let safe_json = json.replace('<', "\\u003c").replace('>', "\\u003e");
    let html_title = escape_html(&report.title);

    let mut out = String::with_capacity(safe_json.len() + 40_000);
    out.push_str(HTML_HEAD_PREFIX);
    out.push_str(&html_title);
    out.push_str(HTML_HEAD_SUFFIX);
    out.push_str(&safe_json);
    out.push_str(HTML_BODY_AND_SCRIPT);

    let mut f =
        File::create(path).with_context(|| format!("Failed to create HTML report {:?}", path))?;
    f.write_all(out.as_bytes())
        .with_context(|| format!("Failed to write HTML report {:?}", path))?;
    Ok(())
}

fn escape_html(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}

fn push_json_str(s: &mut String, val: &str) {
    s.push('"');
    for ch in val.chars() {
        match ch {
            '"' => s.push_str("\\\""),
            '\\' => s.push_str("\\\\"),
            '\n' => s.push_str("\\n"),
            '\r' => s.push_str("\\r"),
            '\t' => s.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(s, "\\u{:04x}", c as u32);
            }
            c => s.push(c),
        }
    }
    s.push('"');
}

fn push_json_opt_f64(s: &mut String, val: Option<f64>) {
    match val {
        Some(v) if v.is_finite() => {
            let _ = write!(s, "{v:.6}");
        }
        _ => s.push_str("null"),
    }
}

fn push_bin_counts_json(s: &mut String, c: &BinCounts, is_global: bool) {
    let _ = write!(
        s,
        "{{\"tp_a\":{},\"tp_b\":{},\"fn\":{},\"fp\":{},\"vaf_mm_a\":{},\"vaf_mm_b\":{},\"a_total\":{},\"b_total\":{},\"a_pass_b_filt\":{},\"a_filt_b_pass\":{},\"gt_mm_a\":{},\"gt_mm_b\":{},\"recall\":",
        c.tp_a,
        c.tp_b,
        c.fn_count,
        c.fp_count,
        c.vaf_mm_a,
        c.vaf_mm_b,
        c.a_pass_total(is_global),
        c.b_pass_total(is_global),
        c.a_pass_b_filt,
        c.a_filt_b_pass,
        c.gt_mismatch_a,
        c.gt_mismatch_b,
    );
    push_json_opt_f64(s, c.recall(is_global));
    s.push_str(",\"precision\":");
    push_json_opt_f64(s, c.precision(is_global));
    s.push_str(",\"f1\":");
    push_json_opt_f64(s, c.f1(is_global));
    s.push('}');
}

fn push_type_grid_json(s: &mut String, grid: &TypeVafGrid) {
    let all_bins = grid.all_types_bins();
    let mut entries: Vec<(&str, &[BinCounts])> = vec![
        ("ALL", &all_bins),
        ("SNP", &grid.by_type[0]),
        ("INDEL", &grid.by_type[1]),
    ];
    for vt_idx in [2usize, 3usize] {
        if !grid.type_is_empty(vt_idx) {
            entries.push((VAR_TYPE_LABELS[vt_idx], &grid.by_type[vt_idx]));
        }
    }

    s.push_str("{\"has_na\":");
    s.push_str(if grid.has_any_na() { "true" } else { "false" });
    s.push_str(",\"types\":{");
    for (idx, (label, bins)) in entries.iter().enumerate() {
        if idx > 0 {
            s.push(',');
        }
        push_json_str(s, label);
        s.push_str(":{\"global\":");
        let global = TypeVafGrid::rollup_global(bins);
        push_bin_counts_json(s, &global, true);
        s.push_str(",\"bins\":[");
        for (bi, bc) in bins.iter().enumerate() {
            if bi > 0 {
                s.push(',');
            }
            push_bin_counts_json(s, bc, false);
        }
        s.push_str("]}");
    }
    s.push_str("}}");
}

fn push_dual_grid_json(s: &mut String, dual: &DualModeGrid) {
    s.push_str("{\"allele\":");
    push_type_grid_json(s, &dual.allele);
    s.push_str(",\"genotype\":");
    push_type_grid_json(s, &dual.genotype);
    s.push('}');
}

fn push_concordance_json(s: &mut String, c: &VafConcordance) {
    let _ = write!(
        s,
        "{{\"n_pairs\":{},\"n_exact_bin\":{},\"n_wiggle_bin\":{},\"n_mismatch\":{},\"bin_match_rate\":",
        c.n_pairs, c.n_exact_bin, c.n_wiggle_bin, c.n_mismatch
    );
    push_json_opt_f64(s, c.bin_match_rate());
    s.push_str(",\"pearson_r\":");
    push_json_opt_f64(s, c.pearson_r());
    s.push_str(",\"mae\":");
    push_json_opt_f64(s, c.mae());
    s.push_str(",\"rmse\":");
    push_json_opt_f64(s, c.rmse());
    s.push_str(",\"mean_bias\":");
    push_json_opt_f64(s, c.mean_bias());
    s.push('}');
}

fn push_u64_slice_json(s: &mut String, slice: &[u64]) {
    s.push('[');
    for (i, &v) in slice.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{v}");
    }
    s.push(']');
}

fn push_vaf_hist_json(s: &mut String, h: &VafHistograms) {
    s.push_str("{\"fn_snp\":");
    push_u64_slice_json(s, &h.fn_snp);
    s.push_str(",\"fn_indel\":");
    push_u64_slice_json(s, &h.fn_indel);
    s.push_str(",\"fn_other\":");
    push_u64_slice_json(s, &h.fn_other);
    let _ = write!(s, ",\"fn_na\":{},\"fp_snp\":", h.fn_na);
    push_u64_slice_json(s, &h.fp_snp);
    s.push_str(",\"fp_indel\":");
    push_u64_slice_json(s, &h.fp_indel);
    s.push_str(",\"fp_other\":");
    push_u64_slice_json(s, &h.fp_other);
    let _ = write!(s, ",\"fp_na\":{}}}", h.fp_na);
}

#[allow(clippy::too_many_arguments)]
fn push_entity_json(
    s: &mut String,
    name: &str,
    total_rows: u64,
    filtered_only_rows: u64,
    overall: &DualModeGrid,
    regions: &[RegionStratum],
    conc_all: &VafConcordance,
    conc_snp: &VafConcordance,
    conc_indel: &VafConcordance,
    vaf_hist: &DualVafHistograms,
) {
    s.push_str("{\"name\":");
    push_json_str(s, name);
    let _ = write!(
        s,
        ",\"total_rows\":{total_rows},\"filtered_only_rows\":{filtered_only_rows},\"overall\":"
    );
    push_dual_grid_json(s, overall);
    s.push_str(",\"regions\":[");
    for (i, reg) in regions.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str("{\"name\":");
        push_json_str(s, &reg.name);
        s.push_str(",\"spec\":");
        push_json_str(s, &reg.spec);
        s.push_str(",\"inside\":");
        push_dual_grid_json(s, &reg.inside);
        s.push_str(",\"outside\":");
        push_dual_grid_json(s, &reg.outside);
        s.push('}');
    }
    s.push_str("],\"concordance\":{\"ALL\":");
    push_concordance_json(s, conc_all);
    s.push_str(",\"SNP\":");
    push_concordance_json(s, conc_snp);
    s.push_str(",\"INDEL\":");
    push_concordance_json(s, conc_indel);
    s.push_str("},\"vaf_hist\":{\"allele\":");
    push_vaf_hist_json(s, &vaf_hist.allele);
    s.push_str(",\"genotype\":");
    push_vaf_hist_json(s, &vaf_hist.genotype);
    s.push_str("}}");
}

fn serialize_report_json(report: &AggregateReport) -> String {
    let mut s = String::with_capacity(16_384);
    s.push_str("{\"title\":");
    push_json_str(&mut s, &report.title);
    let _ = write!(
        s,
        ",\"input_count\":{},\"total_rows\":{},\"filtered_only_rows\":{},\"vaf_bins\":{{\"edges\":[",
        report.samples.len(),
        report.total_rows,
        report.filtered_only_rows
    );
    for (i, &e) in report.vaf_bins.edges.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{e}");
    }
    s.push_str("],\"labels\":[");
    for (i, l) in report.vaf_bins.labels.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        push_json_str(&mut s, l);
    }
    let _ = write!(
        s,
        "],\"wiggle_frac\":{},\"wiggle_max\":{}}},\"warnings\":[",
        report.vaf_bins.wiggle_frac, report.vaf_bins.wiggle_max
    );
    for (i, w) in report.warnings.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        push_json_str(&mut s, w);
    }
    s.push_str("],\"pooled\":");
    push_entity_json(
        &mut s,
        "ALL",
        report.total_rows,
        report.filtered_only_rows,
        &report.pooled_overall,
        &report.pooled_regions,
        &report.concordance_all,
        &report.concordance_snp,
        &report.concordance_indel,
        &report.vaf_hist,
    );
    s.push_str(",\"samples\":[");
    for (i, samp) in report.samples.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        push_entity_json(
            &mut s,
            &samp.name,
            samp.total_rows,
            samp.filtered_only_rows,
            &samp.overall,
            &samp.regions,
            &samp.concordance_all,
            &samp.concordance_snp,
            &samp.concordance_indel,
            &samp.vaf_hist,
        );
    }
    s.push_str("],\"scatter\":[");
    for (i, pt) in report.scatter_points.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str("{\"sample\":");
        push_json_str(&mut s, &pt.sample);
        let _ = write!(s, ",\"a\":{:.5},\"b\":{:.5},\"t\":", pt.a_vaf, pt.b_vaf);
        push_json_str(&mut s, pt.var_type);
        s.push_str(",\"s\":");
        push_json_str(&mut s, pt.status);
        s.push_str(",\"l\":");
        push_json_str(&mut s, &pt.label);
        s.push('}');
    }
    s.push_str("]}");
    s
}

const HTML_HEAD_PREFIX: &str = r#"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>"#;

const HTML_HEAD_SUFFIX: &str = r##"</title>
<style>
  :root {
    --bg: #f6f8fb;
    --surface: #ffffff;
    --surface-subtle: #f8fafc;
    --border: #e2e8f0;
    --border-strong: #cbd5e1;
    --text: #0f172a;
    --text-muted: #475569;
    --text-soft: #64748b;
    --accent: #0f766e;
    --accent-soft: #ccfbf1;
    --blue: #2563eb;
    --blue-soft: #dbeafe;
    --indigo: #4f46e5;
    --amber: #d97706;
    --amber-soft: #fef3c7;
    --red: #dc2626;
    --red-soft: #fee2e2;
    --green: #059669;
    --green-soft: #d1fae5;
    --radius: 12px;
    --shadow: 0 1px 3px rgba(15, 23, 42, 0.06), 0 1px 2px rgba(15, 23, 42, 0.04);
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    background: var(--bg);
    color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
    font-size: 14px;
    line-height: 1.5;
    -webkit-font-smoothing: antialiased;
  }
  .wrap { max-width: 1380px; margin: 0 auto; padding: 24px 24px 64px; }
  header.topbar {
    background: linear-gradient(135deg, #0f172a 0%, #1e293b 65%, #134e4a 100%);
    color: #f8fafc;
    border-radius: 16px;
    padding: 24px 28px;
    margin-bottom: 20px;
    box-shadow: 0 10px 25px rgba(15, 23, 42, 0.14);
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 18px;
  }
  .topbar h1 { margin: 0 0 6px; font-size: 22px; font-weight: 700; letter-spacing: -0.02em; }
  .meta-pills { display: flex; flex-wrap: wrap; gap: 8px; font-size: 12px; color: #cbd5e1; }
  .pill {
    background: rgba(255, 255, 255, 0.1);
    border: 1px solid rgba(255, 255, 255, 0.16);
    border-radius: 999px;
    padding: 3px 11px;
    white-space: nowrap;
  }
  .controls { display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }
  .seg {
    display: inline-flex;
    background: rgba(15, 23, 42, 0.45);
    border: 1px solid rgba(255, 255, 255, 0.18);
    border-radius: 9px;
    padding: 3px;
  }
  .seg button {
    border: none;
    background: transparent;
    color: #cbd5e1;
    padding: 6px 13px;
    border-radius: 7px;
    font-size: 12.5px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s ease;
  }
  .seg button.active { background: #ffffff; color: #0f172a; box-shadow: 0 1px 3px rgba(0,0,0,0.2); }
  .seg-light {
    display: inline-flex;
    background: #eef2f7;
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 2px;
  }
  .seg-light button {
    border: none;
    background: transparent;
    color: var(--text-muted);
    padding: 5px 11px;
    border-radius: 6px;
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }
  .seg-light button.active { background: #ffffff; color: var(--text); box-shadow: 0 1px 2px rgba(15,23,42,0.08); }
  select.ctrl-select {
    background: rgba(255, 255, 255, 0.14);
    color: #ffffff;
    border: 1px solid rgba(255, 255, 255, 0.25);
    border-radius: 8px;
    padding: 7px 12px;
    font-size: 12.5px;
    font-weight: 600;
    cursor: pointer;
  }
  select.ctrl-select option { color: #0f172a; background: #ffffff; }
  .warnings {
    background: #fffbeb;
    border: 1px solid #fcd34d;
    border-left: 4px solid #d97706;
    color: #92400e;
    border-radius: 10px;
    padding: 12px 16px;
    margin-bottom: 18px;
    font-size: 13px;
  }
  .warnings ul { margin: 4px 0 0 18px; padding: 0; }
  .kpi-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(310px, 1fr));
    gap: 16px;
    margin-bottom: 22px;
  }
  .kpi-card {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: var(--radius);
    padding: 18px 20px;
    box-shadow: var(--shadow);
    position: relative;
    overflow: hidden;
  }
  .kpi-card::before {
    content: "";
    position: absolute;
    top: 0; left: 0; right: 0; height: 4px;
    background: var(--card-accent, var(--accent));
  }
  .kpi-head { display: flex; justify-content: space-between; align-items: baseline; margin-bottom: 12px; }
  .kpi-title { font-size: 13px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.05em; color: var(--text-muted); }
  .kpi-badge { font-size: 11.5px; font-weight: 600; padding: 2px 8px; border-radius: 999px; background: var(--surface-subtle); border: 1px solid var(--border); color: var(--text-muted); }
  .kpi-metrics { display: grid; grid-template-columns: repeat(3, 1fr); gap: 10px; margin-bottom: 14px; }
  .kpi-num { font-size: 23px; font-weight: 700; font-variant-numeric: tabular-nums; letter-spacing: -0.02em; color: var(--text); }
  .kpi-lbl { font-size: 11.5px; color: var(--text-soft); font-weight: 600; }
  .kpi-sub {
    display: flex;
    flex-wrap: wrap;
    gap: 10px 14px;
    padding-top: 10px;
    border-top: 1px solid var(--border);
    font-size: 12px;
    color: var(--text-muted);
    font-variant-numeric: tabular-nums;
  }
  .kpi-sub b { color: var(--text); }
  .tag-mm {
    background: var(--amber-soft);
    color: #92400e;
    border-radius: 6px;
    padding: 1px 6px;
    font-weight: 700;
  }
  .tag-ok {
    background: var(--green-soft);
    color: #065f46;
    border-radius: 6px;
    padding: 1px 6px;
    font-weight: 700;
  }
  section.card {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: var(--radius);
    padding: 20px 22px;
    margin-bottom: 20px;
    box-shadow: var(--shadow);
  }
  .sec-head {
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 12px;
    margin-bottom: 16px;
  }
  .sec-head h2 { margin: 0; font-size: 17px; font-weight: 700; letter-spacing: -0.01em; }
  .sec-sub { margin: 2px 0 0; font-size: 12.5px; color: var(--text-soft); }
  .two-col { display: grid; grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); gap: 18px; }
  .vaf-joint-layout { display: grid; grid-template-columns: minmax(490px, 1.35fr) minmax(340px, 1fr); gap: 18px; align-items: start; }
  @media (max-width: 980px) { .vaf-joint-layout { grid-template-columns: 1fr; } }
  .reg-legend {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
    margin-bottom: 14px;
  }
  .reg-chip {
    display: inline-flex;
    align-items: center;
    gap: 6px;
    padding: 4px 10px;
    border-radius: 999px;
    border: 1px solid var(--border-strong);
    background: var(--surface);
    font-size: 12px;
    font-weight: 600;
    color: var(--text);
    cursor: pointer;
    transition: all 0.12s ease;
  }
  .reg-chip:hover { border-color: var(--text-muted); background: var(--surface-subtle); }
  .reg-chip.active { border-color: var(--text); background: #0f172a; color: #ffffff; }
  .reg-chip .dot { width: 9px; height: 9px; border-radius: 50%; flex-shrink: 0; }
  .trace-toggle {
    display: inline-flex;
    align-items: center;
    gap: 5px;
    padding: 5px 10px;
    border-radius: 7px;
    border: 1px solid var(--border-strong);
    background: #ffffff;
    color: var(--text);
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.12s ease;
  }
  .trace-toggle.off {
    background: #f1f5f9;
    color: var(--text-soft);
    border-color: var(--border);
    opacity: 0.6;
    text-decoration: line-through;
  }
  .chart-box {
    background: var(--surface-subtle);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px 14px 10px;
  }
  .chart-title { font-size: 13.5px; font-weight: 700; margin: 0 0 8px; display: flex; justify-content: space-between; align-items: center; }
  .legend { display: flex; flex-wrap: wrap; gap: 12px; font-size: 11.5px; color: var(--text-muted); font-weight: 600; }
  .legend span { display: inline-flex; align-items: center; gap: 5px; }
  .swatch { width: 10px; height: 10px; border-radius: 3px; display: inline-block; }
  .swatch-dot { width: 9px; height: 9px; border-radius: 50%; display: inline-block; }
  .table-wrap { overflow-x: auto; }
  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 13px;
    font-variant-numeric: tabular-nums;
  }
  th, td {
    padding: 8px 10px;
    border-bottom: 1px solid var(--border);
    text-align: right;
    white-space: nowrap;
  }
  th:first-child, td:first-child { text-align: left; }
  th {
    background: var(--surface-subtle);
    color: var(--text-muted);
    font-size: 11.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    border-top: 1px solid var(--border);
  }
  tr.row-global { background: #f1f5f9; font-weight: 700; }
  tr.row-global td { border-top: 1.5px solid var(--border-strong); border-bottom: 1.5px solid var(--border-strong); }
  tr:hover:not(.row-global) td { background: #f8fafc; }
  th.sortable { cursor: pointer; user-select: none; }
  th.sortable:hover { background: #eef2f7; color: var(--text); }
  th.sortable .sort-arrow { margin-left: 3px; font-size: 9.5px; opacity: 0.75; }
  tr.sample-row { transition: background 0.1s ease; }
  tr.sample-row.hl-row td { background: #e0f2fe !important; }
  .sample-dot { transition: opacity 0.12s ease, r 0.12s ease, stroke-width 0.12s ease; cursor: pointer; }
  .sample-dot.hl-dim { opacity: 0.18 !important; }
  .sample-dot.hl-focus { opacity: 1 !important; stroke: #0f172a !important; stroke-width: 2.8 !important; }
  .sample-lbl { transition: opacity 0.12s ease; pointer-events: none; }
  .sample-lbl.lbl-hidden { opacity: 0; }
  .sample-lbl.hl-dim:not(.lbl-hidden) { opacity: 0.15 !important; }
  .sample-lbl.hl-focus { opacity: 1 !important; font-weight: 800 !important; }
  .rate-cell { position: relative; min-width: 82px; }
  .rate-bar {
    display: inline-flex;
    align-items: center;
    justify-content: flex-end;
    gap: 6px;
    width: 100%;
  }
  .bar-track {
    width: 44px;
    height: 6px;
    background: #e2e8f0;
    border-radius: 99px;
    overflow: hidden;
    flex-shrink: 0;
  }
  .bar-fill { height: 100%; border-radius: 99px; }
  .stat-strip {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(145px, 1fr));
    gap: 10px;
    margin-bottom: 14px;
  }
  .stat-mini {
    background: var(--surface-subtle);
    border: 1px solid var(--border);
    border-radius: 9px;
    padding: 10px 12px;
  }
  .stat-mini .v { font-size: 18px; font-weight: 700; font-variant-numeric: tabular-nums; }
  .stat-mini .k { font-size: 11.5px; color: var(--text-soft); font-weight: 600; }
  .tooltip {
    position: fixed;
    pointer-events: none;
    background: rgba(15, 23, 42, 0.94);
    color: #f8fafc;
    padding: 8px 11px;
    border-radius: 8px;
    font-size: 12px;
    line-height: 1.45;
    box-shadow: 0 8px 20px rgba(0,0,0,0.25);
    z-index: 9999;
    display: none;
    max-width: 320px;
    font-variant-numeric: tabular-nums;
  }
  .notes-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
    gap: 14px;
    font-size: 12.5px;
    color: var(--text-muted);
  }
  .notes-grid h3 { margin: 0 0 6px; font-size: 13px; color: var(--text); }
  .notes-grid p { margin: 0; }
  code { background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 12px; color: #0f172a; }
  .hidden { display: none !important; }
  @media print {
    body { background: #ffffff; }
    .controls, .seg-light { display: none !important; }
    section.card, .kpi-card { box-shadow: none; break-inside: avoid; }
  }
</style>
</head>
<body>
<div class="wrap" id="app"></div>
<div class="tooltip" id="tooltip"></div>
<script id="vcfcmp-data" type="application/json">"##;

const HTML_BODY_AND_SCRIPT: &str = r##"</script>
<script>
(function() {
  const DATA = JSON.parse(document.getElementById("vcfcmp-data").textContent);
  const state = {
    mode: "allele",
    entity: "ALL",
    highlightRegion: null,
    regionVt: "BOTH",
    regionAutoZoom: true,
    sampleAutoZoom: true,
    sampleSortKey: "name",
    sampleSortDir: "asc",
    scatterZoom: false,
    vafShowSnp: true,
    vafShowIndel: true
  };

  const COLORS = {
    recall: "#0f766e",
    precision: "#2563eb",
    f1: "#6366f1",
    exact: "#0f766e",
    wiggle: "#2563eb",
    mismatch: "#dc2626",
    fnSnp: "#dc2626",
    fnIndel: "#f97316",
    fnOther: "#94a3b8",
    fpSnp: "#7c3aed",
    fpIndel: "#0891b2",
    fpOther: "#94a3b8"
  };

  const REGION_PALETTE = [
    "#0f766e", // teal
    "#2563eb", // blue
    "#dc2626", // red
    "#7c3aed", // violet
    "#d97706", // amber
    "#059669", // emerald
    "#db2777", // pink
    "#0284c7", // sky
    "#4f46e5", // indigo
    "#ea580c"  // orange
  ];

  function regionColor(idx) {
    return REGION_PALETTE[idx % REGION_PALETTE.length];
  }

  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }

  function fmtPct(v) {
    return v == null ? "NA" : (v * 100).toFixed(2) + "%";
  }

  function fmtNum(v, d = 4) {
    return v == null ? "NA" : Number(v).toFixed(d);
  }

  function fmtInt(n) {
    return Number(n).toLocaleString();
  }

  function fmtPair(a, b) {
    return a === b ? fmtInt(a) : `${fmtInt(a)} / ${fmtInt(b)}`;
  }

  function currentEntity() {
    if (state.entity === "ALL") return DATA.pooled;
    return DATA.samples.find(s => s.name === state.entity) || DATA.pooled;
  }

  function barColor(v) {
    if (v == null) return "#94a3b8";
    if (v >= 0.95) return "#059669";
    if (v >= 0.85) return "#0f766e";
    if (v >= 0.70) return "#d97706";
    return "#dc2626";
  }

  function rateCell(v) {
    if (v == null) return `<td class="rate-cell" style="color:var(--text-soft)">NA</td>`;
    const pct = Math.max(0, Math.min(100, v * 100));
    return `<td class="rate-cell"><div class="rate-bar"><span>${pct.toFixed(2)}%</span><span class="bar-track"><span class="bar-fill" style="width:${pct.toFixed(1)}%;background:${barColor(v)}"></span></span></div></td>`;
  }

  function mmCell(a, b) {
    if (a === 0 && b === 0) return `<td style="color:var(--text-soft)">0</td>`;
    return `<td><span class="tag-mm">${fmtPair(a, b)}</span></td>`;
  }

  function buildVafChartSVG(title, typeObj, binLabels, hasNa) {
    const count = hasNa ? binLabels.length : binLabels.length - 1;
    const labels = binLabels.slice(0, count);
    const bins = typeObj.bins.slice(0, count);
    const W = 560, H = 240, padL = 46, padR = 16, padT = 18, padB = 46;
    const plotW = W - padL - padR, plotH = H - padT - padB;
    const groupW = plotW / Math.max(1, count);
    const barW = Math.min(22, (groupW * 0.72) / 3);
    const gap = Math.min(5, groupW * 0.05);

    let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img" aria-label="${esc(title)}">`;
    for (let t = 0; t <= 4; t++) {
      const y = padT + plotH * (1 - t / 4);
      svg += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${W - padR}" y2="${y.toFixed(1)}" stroke="#e2e8f0" stroke-width="1" />`;
      svg += `<text x="${padL - 7}" y="${(y + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="#64748b">${t * 25}%</text>`;
    }

    bins.forEach((b, i) => {
      const cx = padL + groupW * (i + 0.5);
      const totalBarSpan = barW * 3 + gap * 2;
      const startX = cx - totalBarSpan / 2;
      const metrics = [
        { k: "Recall", v: b.recall, c: COLORS.recall },
        { k: "Precision", v: b.precision, c: COLORS.precision },
        { k: "F1", v: b.f1, c: COLORS.f1 }
      ];
      const tip = `<b>${esc(title)} &middot; ${esc(labels[i])}</b><br/>` +
        `Recall: <b>${fmtPct(b.recall)}</b> &middot; Precision: <b>${fmtPct(b.precision)}</b> &middot; F1: <b>${fmtPct(b.f1)}</b><br/>` +
        `TP (A/B): ${fmtPair(b.tp_a, b.tp_b)} &middot; FN: ${fmtInt(b.fn)} &middot; FP: ${fmtInt(b.fp)}<br/>` +
        `VAF MM (A/B): ${fmtPair(b.vaf_mm_a, b.vaf_mm_b)} &middot; GT MM (A/B): ${fmtPair(b.gt_mm_a, b.gt_mm_b)}<br/>` +
        `PASS Totals: A=${fmtInt(b.a_total)}, B=${fmtInt(b.b_total)}<br/>` +
        `Filter Discord: A=PASS/B=Filt=${fmtInt(b.a_pass_b_filt)}, A=Filt/B=PASS=${fmtInt(b.a_filt_b_pass)}`;

      metrics.forEach((m, mi) => {
        const x = startX + mi * (barW + gap);
        if (m.v == null) {
          svg += `<rect x="${x.toFixed(1)}" y="${(padT + plotH - 3).toFixed(1)}" width="${barW.toFixed(1)}" height="3" rx="1.5" fill="#cbd5e1" data-tip="${esc(tip)}" />`;
        } else {
          const h = Math.max(2, m.v * plotH);
          const y = padT + plotH - h;
          svg += `<rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${h.toFixed(1)}" rx="3" fill="${m.c}" opacity="0.92" style="cursor:pointer" data-tip="${esc(tip)}" />`;
        }
      });

      svg += `<text x="${cx.toFixed(1)}" y="${(H - 22).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#1e293b">${esc(labels[i])}</text>`;
      svg += `<text x="${cx.toFixed(1)}" y="${(H - 8).toFixed(1)}" text-anchor="middle" font-size="10" fill="#64748b">n=${fmtInt(b.a_total)}/${fmtInt(b.b_total)}</text>`;
    });

    svg += `</svg>`;
    return svg;
  }

  function computeRegionPRBounds(regions, mode) {
    if (!state.regionAutoZoom) return { lo: 0.0, hi: 1.0 };
    const vts = state.regionVt === "BOTH" ? ["SNP", "INDEL"] : [state.regionVt];
    let minV = 1.0, maxV = 0.0, found = false;
    regions.forEach(reg => {
      ["inside", "outside"].forEach(side => {
        vts.forEach(vt => {
          const g = reg[side][mode].types[vt].global;
          if (g.recall != null && g.precision != null) {
            minV = Math.min(minV, g.recall, g.precision);
            maxV = Math.max(maxV, g.recall, g.precision);
            found = true;
          }
        });
      });
    });
    if (!found) return { lo: 0.0, hi: 1.0 };
    const span = Math.max(0.08, maxV - minV);
    let lo = Math.max(0.0, Math.floor((minV - span * 0.18) * 20) / 20);
    let hi = Math.min(1.0, Math.ceil((maxV + span * 0.10) * 20) / 20);
    if (hi - lo < 0.1) lo = Math.max(0.0, hi - 0.1);
    return { lo, hi };
  }

  function buildRegionPRScatterSVG(regions, overallGrid, mode, sideKey, sideLabel, bounds) {
    const otherSideKey = sideKey === "inside" ? "outside" : "inside";
    const otherLabel = sideKey === "inside" ? "Out-of-Region" : "In-Region";
    const vts = state.regionVt === "BOTH" ? ["SNP", "INDEL"] : [state.regionVt];
    const pts = [];
    const pairs = [];

    regions.forEach((reg, idx) => {
      const col = regionColor(idx);
      const regPts = {};
      vts.forEach(vt => {
        const g = reg[sideKey][mode].types[vt].global;
        const gOther = reg[otherSideKey][mode].types[vt].global;
        if (g.recall != null && g.precision != null) {
          const p = { idx, name: reg.name, vt, r: g.recall, p: g.precision, col, g, gOther };
          pts.push(p);
          regPts[vt] = p;
        }
      });
      if (regPts.SNP && regPts.INDEL) {
        pairs.push({ a: regPts.SNP, b: regPts.INDEL, col });
      }
    });

    const { lo, hi } = bounds;
    const W = 490, H = 410, padL = 58, padR = 26, padT = 20, padB = 50;
    const plotW = W - padL - padR, plotH = H - padT - padB;
    const size = Math.min(plotW, plotH);
    const ox = padL + (plotW - size) / 2;
    const oy = padT + (plotH - size) / 2;
    const sx = v => ox + ((v - lo) / (hi - lo)) * size;
    const sy = v => oy + size - ((v - lo) / (hi - lo)) * size;
    const clipId = `pr-clip-${sideKey}`;

    let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img" aria-label="${esc(sideLabel)} Precision vs Recall">`;
    svg += `<defs><clipPath id="${clipId}"><rect x="${ox}" y="${oy}" width="${size}" height="${size}" /></clipPath></defs>`;
    svg += `<rect x="${ox}" y="${oy}" width="${size}" height="${size}" fill="#ffffff" />`;

    // Grid ticks (5 clean steps)
    const steps = 4;
    for (let i = 0; i <= steps; i++) {
      const val = lo + (hi - lo) * (i / steps);
      const x = sx(val), y = sy(val);
      svg += `<line x1="${x.toFixed(1)}" y1="${oy}" x2="${x.toFixed(1)}" y2="${oy + size}" stroke="#e2e8f0" stroke-width="1" />`;
      svg += `<line x1="${ox}" y1="${y.toFixed(1)}" x2="${ox + size}" y2="${y.toFixed(1)}" stroke="#e2e8f0" stroke-width="1" />`;
      svg += `<text x="${x.toFixed(1)}" y="${(oy + size + 16).toFixed(1)}" text-anchor="middle" font-size="10.5" fill="#64748b">${(val * 100).toFixed(0)}%</text>`;
      svg += `<text x="${(ox - 8).toFixed(1)}" y="${(y + 3.5).toFixed(1)}" text-anchor="end" font-size="10.5" fill="#64748b">${(val * 100).toFixed(0)}%</text>`;
    }

    // Subtle iso-F1 curves clipped to the plot area
    svg += `<g clip-path="url(#${clipId})">`;
    [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95].forEach(f1 => {
      if (f1 <= lo) return;
      const dPts = [];
      const rMin = Math.max(lo, f1 / (2 - f1) + 0.001);
      for (let k = 0; k <= 40; k++) {
        const r = rMin + (hi - rMin) * (k / 40);
        const denom = 2 * r - f1;
        if (denom <= 0.0001) continue;
        const p = (f1 * r) / denom;
        if (p >= lo - 0.02 && p <= hi + 0.02) {
          dPts.push(`${sx(r).toFixed(1)},${sy(p).toFixed(1)}`);
        }
      }
      if (dPts.length >= 2) {
        svg += `<polyline points="${dPts.join(" ")}" fill="none" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="1" />`;
        // Label near right edge if within bounds
        const pAtHi = (f1 * hi) / (2 * hi - f1);
        if (pAtHi >= lo + 0.03 * (hi - lo) && pAtHi <= hi - 0.03 * (hi - lo)) {
          svg += `<text x="${(ox + size - 4).toFixed(1)}" y="${(sy(pAtHi) - 3).toFixed(1)}" text-anchor="end" font-size="9" fill="#94a3b8">F1=${(f1 * 100).toFixed(0)}%</text>`;
        }
      }
    });

    // Subtle overall baseline crosshair (ALL variants or selected type)
    const baseVt = state.regionVt === "BOTH" ? "ALL" : state.regionVt;
    const baseG = overallGrid.types[baseVt].global;
    if (baseG.recall != null && baseG.recall >= lo && baseG.recall <= hi) {
      svg += `<line x1="${sx(baseG.recall).toFixed(1)}" y1="${oy}" x2="${sx(baseG.recall).toFixed(1)}" y2="${oy + size}" stroke="#64748b" stroke-dasharray="4,4" stroke-width="1" opacity="0.45" />`;
    }
    if (baseG.precision != null && baseG.precision >= lo && baseG.precision <= hi) {
      svg += `<line x1="${ox}" y1="${sy(baseG.precision).toFixed(1)}" x2="${ox + size}" y2="${sy(baseG.precision).toFixed(1)}" stroke="#64748b" stroke-dasharray="4,4" stroke-width="1" opacity="0.45" />`;
    }
    svg += `</g>`;

    // Plot border & axis labels
    svg += `<rect x="${ox}" y="${oy}" width="${size}" height="${size}" fill="none" stroke="#cbd5e1" stroke-width="1.2" />`;
    svg += `<text x="${(ox + size / 2).toFixed(1)}" y="${(oy + size + 36).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155">Recall (${esc(sideLabel)})</text>`;
    svg += `<text x="${(ox - 42).toFixed(1)}" y="${(oy + size / 2).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155" transform="rotate(-90 ${(ox - 42).toFixed(1)} ${(oy + size / 2).toFixed(1)})">Precision (${esc(sideLabel)})</text>`;

    if (pts.length === 0) {
      svg += `<text x="${(ox + size / 2).toFixed(1)}" y="${(oy + size / 2).toFixed(1)}" text-anchor="middle" font-size="12" fill="#64748b">No regions with both Recall and Precision ${esc(sideLabel)}</text>`;
      svg += `</svg>`;
      return svg;
    }

    // Connector line between each region's SNP and INDEL points
    const hl = state.highlightRegion;
    pairs.forEach(pr => {
      const dim = hl != null && pr.a.idx !== hl;
      svg += `<line x1="${sx(pr.a.r).toFixed(1)}" y1="${sy(pr.a.p).toFixed(1)}" x2="${sx(pr.b.r).toFixed(1)}" y2="${sy(pr.b.p).toFixed(1)}" stroke="${pr.col}" stroke-width="${dim ? 1 : 1.7}" stroke-dasharray="2,2" opacity="${dim ? 0.16 : 0.65}" />`;
    });

    // Non-overlapping region labels
    const placedLabels = [];
    const labelCandidates = pts.filter(p => vts.length === 1 || p.vt === "SNP" || !pairs.some(pr => pr.a.idx === p.idx));
    labelCandidates.forEach(p => {
      const px = sx(p.r), py = sy(p.p);
      const dim = hl != null && p.idx !== hl;
      const shortName = p.name.length > 15 ? p.name.slice(0, 14) + "…" : p.name;
      const estW = shortName.length * 6.2 + 6;
      const offsets = [
        [9, 4, "start"],
        [-9, 4, "end"],
        [0, -11, "middle"],
        [0, 16, "middle"],
        [9, -10, "start"],
        [-9, -10, "end"],
        [9, 14, "start"],
        [-9, 14, "end"]
      ];
      let chosen = offsets[0];
      for (const cand of offsets) {
        const lx = px + cand[0];
        const ly = py + cand[1];
        const boxL = cand[2] === "start" ? lx : (cand[2] === "end" ? lx - estW : lx - estW / 2);
        const boxR = boxL + estW;
        const boxT = ly - 10, boxB = ly + 3;
        if (boxL < ox + 2 || boxR > ox + size - 2 || boxT < oy + 2 || boxB > oy + size - 2) continue;
        const collides = placedLabels.some(b => !(boxR < b.l || boxL > b.r || boxB < b.t || boxT > b.b));
        if (!collides) {
          chosen = cand;
          placedLabels.push({ l: boxL, r: boxR, t: boxT, b: boxB });
          break;
        }
      }
      const lx = Math.max(ox + 4, Math.min(ox + size - 4, px + chosen[0]));
      const ly = Math.max(oy + 12, Math.min(oy + size - 4, py + chosen[1]));
      svg += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="${chosen[2]}" font-size="10.5" font-weight="700" fill="${p.col}" opacity="${dim ? 0.28 : 1}" stroke="#ffffff" stroke-width="3" paint-order="stroke" style="pointer-events:none">${esc(shortName)}</text>`;
    });

    // Plot points (circles for SNP, diamonds for INDEL)
    pts.forEach(p => {
      const cx = sx(p.r), cy = sy(p.p);
      const isHighlighted = hl === p.idx;
      const dim = hl != null && !isHighlighted;
      const dr = p.gOther.recall != null ? (p.r - p.gOther.recall) * 100 : null;
      const dp = p.gOther.precision != null ? (p.p - p.gOther.precision) * 100 : null;
      const cmpLine = (dr != null && dp != null)
        ? `<br/>${otherLabel}: R=${fmtPct(p.gOther.recall)}, P=${fmtPct(p.gOther.precision)} (&Delta;R=${dr >= 0 ? "+" : ""}${dr.toFixed(2)} pp, &Delta;P=${dp >= 0 ? "+" : ""}${dp.toFixed(2)} pp)`
        : "";
      const tip = `<b>${esc(p.name)} (${sideLabel}) &middot; ${p.vt}</b><br/>` +
        `Recall: <b>${fmtPct(p.r)}</b> &middot; Precision: <b>${fmtPct(p.p)}</b> &middot; F1: <b>${fmtPct(p.g.f1)}</b><br/>` +
        `TP (A/B): ${fmtPair(p.g.tp_a, p.g.tp_b)} &middot; FN: ${fmtInt(p.g.fn)} &middot; FP: ${fmtInt(p.g.fp)} &middot; VAF MM: ${fmtPair(p.g.vaf_mm_a, p.g.vaf_mm_b)}<br/>` +
        `PASS Totals: A=${fmtInt(p.g.a_total)}, B=${fmtInt(p.g.b_total)} &middot; Filt: A/B=${fmtInt(p.g.a_pass_b_filt)}/${fmtInt(p.g.a_filt_b_pass)}` +
        cmpLine +
        `<br/><span style="color:#94a3b8">Click to highlight/clear across In &amp; Out plots</span>`;
      const stroke = isHighlighted ? "#0f172a" : "#ffffff";
      const sw = isHighlighted ? 2.4 : 1.5;
      const op = dim ? 0.22 : 0.96;
      if (p.vt === "INDEL") {
        const r = isHighlighted ? 7.6 : 6.2;
        svg += `<polygon points="${cx.toFixed(1)},${(cy - r).toFixed(1)} ${(cx + r).toFixed(1)},${cy.toFixed(1)} ${cx.toFixed(1)},${(cy + r).toFixed(1)} ${(cx - r).toFixed(1)},${cy.toFixed(1)}" fill="${p.col}" opacity="${op}" stroke="${stroke}" stroke-width="${sw}" style="cursor:pointer" data-ridx="${p.idx}" data-tip="${esc(tip)}" />`;
      } else {
        const r = isHighlighted ? 7.0 : 5.6;
        svg += `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${r}" fill="${p.col}" opacity="${op}" stroke="${stroke}" stroke-width="${sw}" style="cursor:pointer" data-ridx="${p.idx}" data-tip="${esc(tip)}" />`;
      }
    });

    svg += `</svg>`;
    return svg;
  }

  function rebinHist(histObj, maxV) {
    // 100 raw bins (width 0.01). In zoom 0..0.25 -> 25 bins of width 0.01; in full 0..1.0 -> 50 bins of width 0.02.
    const rawCount = maxV <= 0.25 ? 25 : 100;
    const step = maxV <= 0.25 ? 1 : 2;
    const incSnp = state.vafShowSnp;
    const incIndel = state.vafShowIndel;
    const incOther = incSnp && incIndel;
    const fnBins = [], fpBins = [];
    for (let i = 0; i < rawCount; i += step) {
      let fnS = 0, fnI = 0, fnO = 0, fpS = 0, fpI = 0, fpO = 0;
      for (let k = i; k < Math.min(rawCount, i + step); k++) {
        if (incSnp) { fnS += histObj.fn_snp[k]; fpS += histObj.fp_snp[k]; }
        if (incIndel) { fnI += histObj.fn_indel[k]; fpI += histObj.fp_indel[k]; }
        if (incOther) { fnO += histObj.fn_other[k]; fpO += histObj.fp_other[k]; }
      }
      const lo = i / 100, hi = Math.min(rawCount, i + step) / 100;
      fnBins.push({ lo, hi, snp: fnS, indel: fnI, other: fnO, tot: fnS + fnI + fnO });
      fpBins.push({ lo, hi, snp: fpS, indel: fpI, other: fpO, tot: fpS + fpI + fpO });
    }
    return { fnBins, fpBins };
  }

  function buildJointVafScatterSVG(ent) {
    const maxV = state.scatterZoom ? 0.25 : 1.0;
    const histObj = ent.vaf_hist[state.mode];
    const { fnBins, fpBins } = rebinHist(histObj, maxV);
    const maxFn = Math.max(1, ...fnBins.map(b => b.tot));
    const maxFp = Math.max(1, ...fpBins.map(b => b.tot));
    const shownFn = fnBins.reduce((a, b) => a + b.tot, 0);
    const shownFp = fpBins.reduce((a, b) => a + b.tot, 0);

    // Joint-plot geometry: top FN marginal + main scatter + right FP marginal
    const W = 640, H = 490;
    const padL = 56, topH = 82, gap = 10, rightW = 104, padR = 16, padT = 24, padB = 48;
    const plotX = padL;
    const plotY = padT + topH + gap;
    const plotW = W - padL - gap - rightW - padR;
    const plotH = H - plotY - padB;
    const topY = padT;
    const rightX = plotX + plotW + gap;

    const sx = v => plotX + (Math.min(maxV, Math.max(0, v)) / maxV) * plotW;
    const sy = v => plotY + plotH - (Math.min(maxV, Math.max(0, v)) / maxV) * plotH;

    let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img" aria-label="Truth vs Query VAF Scatter with Marginal FN and FP Histograms">`;

    // ---- Top Marginal Panel: Missed (FN) by Truth VAF (X-axis) ----
    svg += `<rect x="${plotX}" y="${topY}" width="${plotW}" height="${topH}" fill="#ffffff" stroke="#e2e8f0" />`;
    svg += `<text x="${plotX + 6}" y="${topY - 6}" font-size="11" font-weight="700" fill="#991b1b">Missed (FN) along Truth VAF — n=${fmtInt(shownFn)}${histObj.fn_na > 0 ? ` (+${fmtInt(histObj.fn_na)} NA)` : ""}</text>`;
    svg += `<text x="${plotX - 6}" y="${topY + 10}" text-anchor="end" font-size="9.5" fill="#64748b">${fmtInt(maxFn)}</text>`;
    svg += `<text x="${plotX - 6}" y="${topY + topH}" text-anchor="end" font-size="9.5" fill="#64748b">0</text>`;
    svg += `<line x1="${plotX}" y1="${(topY + topH * 0.5).toFixed(1)}" x2="${plotX + plotW}" y2="${(topY + topH * 0.5).toFixed(1)}" stroke="#f1f5f9" stroke-width="1" />`;

    fnBins.forEach(b => {
      if (b.tot === 0) return;
      const x0 = sx(b.lo) + 0.6;
      const bw = Math.max(1.8, sx(b.hi) - sx(b.lo) - 1.2);
      const scale = (topH - 6) / maxFn;
      const tip = `<b>Missed (FN) &middot; Truth VAF [${b.lo.toFixed(2)}, ${b.hi.toFixed(2)})</b><br/>Total FN: <b>${fmtInt(b.tot)}</b> (SNP: ${fmtInt(b.snp)}, INDEL: ${fmtInt(b.indel)}${b.other ? `, Other: ${fmtInt(b.other)}` : ""})`;
      let curY = topY + topH;
      [
        { n: b.snp, c: COLORS.fnSnp },
        { n: b.indel, c: COLORS.fnIndel },
        { n: b.other, c: COLORS.fnOther }
      ].forEach(seg => {
        if (seg.n === 0) return;
        const h = Math.max(1.5, seg.n * scale);
        curY -= h;
        svg += `<rect x="${x0.toFixed(1)}" y="${curY.toFixed(1)}" width="${bw.toFixed(1)}" height="${h.toFixed(1)}" rx="1" fill="${seg.c}" opacity="0.88" style="cursor:pointer" data-tip="${esc(tip)}" />`;
      });
    });

    // ---- Right Marginal Panel: Extra (FP) by Query VAF (Y-axis) ----
    svg += `<rect x="${rightX}" y="${plotY}" width="${rightW}" height="${plotH}" fill="#ffffff" stroke="#e2e8f0" />`;
    svg += `<text x="${rightX + rightW / 2}" y="${topY + topH - 18}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#5b21b6">Extra (FP)</text>`;
    svg += `<text x="${rightX + rightW / 2}" y="${topY + topH - 5}" text-anchor="middle" font-size="9.5" fill="#64748b">n=${fmtInt(shownFp)}${histObj.fp_na > 0 ? ` (+${fmtInt(histObj.fp_na)} NA)` : ""}</text>`;
    svg += `<text x="${rightX}" y="${plotY + plotH + 14}" text-anchor="start" font-size="9.5" fill="#64748b">0</text>`;
    svg += `<text x="${rightX + rightW}" y="${plotY + plotH + 14}" text-anchor="end" font-size="9.5" fill="#64748b">${fmtInt(maxFp)}</text>`;
    svg += `<line x1="${(rightX + rightW * 0.5).toFixed(1)}" y1="${plotY}" x2="${(rightX + rightW * 0.5).toFixed(1)}" y2="${plotY + plotH}" stroke="#f1f5f9" stroke-width="1" />`;

    fpBins.forEach(b => {
      if (b.tot === 0) return;
      const yTop = sy(b.hi) + 0.6;
      const bh = Math.max(1.8, sy(b.lo) - sy(b.hi) - 1.2);
      const scale = (rightW - 6) / maxFp;
      const tip = `<b>Extra (FP) &middot; Query VAF [${b.lo.toFixed(2)}, ${b.hi.toFixed(2)})</b><br/>Total FP: <b>${fmtInt(b.tot)}</b> (SNP: ${fmtInt(b.snp)}, INDEL: ${fmtInt(b.indel)}${b.other ? `, Other: ${fmtInt(b.other)}` : ""})`;
      let curX = rightX;
      [
        { n: b.snp, c: COLORS.fpSnp },
        { n: b.indel, c: COLORS.fpIndel },
        { n: b.other, c: COLORS.fpOther }
      ].forEach(seg => {
        if (seg.n === 0) return;
        const w = Math.max(1.5, seg.n * scale);
        svg += `<rect x="${curX.toFixed(1)}" y="${yTop.toFixed(1)}" width="${w.toFixed(1)}" height="${bh.toFixed(1)}" rx="1" fill="${seg.c}" opacity="0.88" style="cursor:pointer" data-tip="${esc(tip)}" />`;
        curX += w;
      });
    });

    // ---- Main Scatter Panel ----
    svg += `<rect x="${plotX}" y="${plotY}" width="${plotW}" height="${plotH}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2" />`;

    // VAF bin boundaries & wiggle squares aligned across scatter + both marginals
    DATA.vaf_bins.edges.forEach(edge => {
      if (edge > maxV) return;
      const w = Math.min(DATA.vaf_bins.wiggle_max, DATA.vaf_bins.wiggle_frac * edge);
      const lo = Math.max(0, edge - w), hi = Math.min(maxV, edge + w);
      svg += `<rect x="${sx(lo).toFixed(1)}" y="${sy(hi).toFixed(1)}" width="${(sx(hi)-sx(lo)).toFixed(1)}" height="${(sy(lo)-sy(hi)).toFixed(1)}" fill="#dbeafe" opacity="0.48" />`;
      // Vertical edge through top marginal + scatter
      svg += `<line x1="${sx(edge).toFixed(1)}" y1="${topY}" x2="${sx(edge).toFixed(1)}" y2="${topY + topH}" stroke="#94a3b8" stroke-dasharray="3,3" stroke-width="0.9" opacity="0.7" />`;
      svg += `<line x1="${sx(edge).toFixed(1)}" y1="${plotY}" x2="${sx(edge).toFixed(1)}" y2="${plotY + plotH}" stroke="#94a3b8" stroke-dasharray="4,3" stroke-width="1" />`;
      // Horizontal edge through scatter + right marginal
      svg += `<line x1="${plotX}" y1="${sy(edge).toFixed(1)}" x2="${plotX + plotW}" y2="${sy(edge).toFixed(1)}" stroke="#94a3b8" stroke-dasharray="4,3" stroke-width="1" />`;
      svg += `<line x1="${rightX}" y1="${sy(edge).toFixed(1)}" x2="${rightX + rightW}" y2="${sy(edge).toFixed(1)}" stroke="#94a3b8" stroke-dasharray="3,3" stroke-width="0.9" opacity="0.7" />`;
    });

    // Diagonal y = x
    svg += `<line x1="${sx(0).toFixed(1)}" y1="${sy(0).toFixed(1)}" x2="${sx(maxV).toFixed(1)}" y2="${sy(maxV).toFixed(1)}" stroke="#475569" stroke-dasharray="3,3" stroke-width="1.2" opacity="0.65" />`;

    // Axis ticks & labels
    const ticks = state.scatterZoom ? [0, 0.05, 0.1, 0.15, 0.2, 0.25] : [0, 0.2, 0.4, 0.6, 0.8, 1.0];
    ticks.forEach(t => {
      svg += `<text x="${sx(t).toFixed(1)}" y="${(plotY + plotH + 17).toFixed(1)}" text-anchor="middle" font-size="10.5" fill="#64748b">${t.toFixed(2)}</text>`;
      svg += `<text x="${(plotX - 8).toFixed(1)}" y="${(sy(t) + 3.5).toFixed(1)}" text-anchor="end" font-size="10.5" fill="#64748b">${t.toFixed(2)}</text>`;
    });
    svg += `<text x="${(plotX + plotW / 2).toFixed(1)}" y="${H - 8}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155">Truth VAF (VCF A)</text>`;
    svg += `<text x="15" y="${(plotY + plotH / 2).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155" transform="rotate(-90 15 ${(plotY + plotH / 2).toFixed(1)})">Query VAF (VCF B)</text>`;

    // Plot matched scatter points (filtered by selected sample and SNP/INDEL trace toggles)
    DATA.scatter.forEach(pt => {
      if (state.entity !== "ALL" && pt.sample !== state.entity) return;
      if (pt.t === "SNP" && !state.vafShowSnp) return;
      if (pt.t === "INDEL" && !state.vafShowIndel) return;
      if (pt.t !== "SNP" && pt.t !== "INDEL" && (!state.vafShowSnp || !state.vafShowIndel)) return;
      if (state.scatterZoom && (pt.a > maxV || pt.b > maxV)) return;
      const cx = sx(pt.a), cy = sy(pt.b);
      const col = pt.s === "mismatch" ? COLORS.mismatch : (pt.s === "wiggle" ? COLORS.wiggle : COLORS.exact);
      const r = pt.s === "mismatch" ? 4.1 : (pt.s === "wiggle" ? 3.7 : 2.8);
      const op = pt.s === "mismatch" ? 0.92 : 0.68;
      const diff = pt.b - pt.a;
      const tip = `<b>${esc(pt.l)}</b><br/>Type: ${pt.t} &middot; Status: <b>${pt.s}</b><br/>Truth VAF: ${pt.a.toFixed(4)} &middot; Query VAF: ${pt.b.toFixed(4)} (&Delta;=${diff >= 0 ? "+" : ""}${diff.toFixed(4)})`;
      if (pt.t === "INDEL") {
        const d = r + 0.6;
        svg += `<polygon points="${cx.toFixed(1)},${(cy-d).toFixed(1)} ${(cx+d).toFixed(1)},${cy.toFixed(1)} ${cx.toFixed(1)},${(cy+d).toFixed(1)} ${(cx-d).toFixed(1)},${cy.toFixed(1)}" fill="${col}" opacity="${op}" style="cursor:pointer" data-tip="${esc(tip)}" />`;
      } else {
        svg += `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${r}" fill="${col}" opacity="${op}" style="cursor:pointer" data-tip="${esc(tip)}" />`;
      }
    });

    svg += `</svg>`;
    return svg;
  }

  function buildSamplePRScatterSVG(samples, pooled, mode, vt, accentCol) {
    const pts = [];
    samples.forEach((s, idx) => {
      const g = s.overall[mode].types[vt].global;
      if (g.recall != null && g.precision != null) {
        pts.push({ idx, name: s.name, r: g.recall, p: g.precision, col: regionColor(idx), g });
      }
    });
    const poolG = pooled.overall[mode].types[vt].global;

    let lo = 0.0, hi = 1.0;
    if (state.sampleAutoZoom && pts.length > 0) {
      let minV = 1.0, maxV = 0.0;
      pts.forEach(pt => {
        minV = Math.min(minV, pt.r, pt.p);
        maxV = Math.max(maxV, pt.r, pt.p);
      });
      if (poolG.recall != null && poolG.precision != null) {
        minV = Math.min(minV, poolG.recall, poolG.precision);
        maxV = Math.max(maxV, poolG.recall, poolG.precision);
      }
      const span = Math.max(0.06, maxV - minV);
      lo = Math.max(0.0, Math.floor((minV - span * 0.22) * 20) / 20);
      hi = Math.min(1.0, Math.ceil((maxV + span * 0.14) * 20) / 20);
      if (hi - lo < 0.08) lo = Math.max(0.0, hi - 0.08);
    }

    const W = 490, H = 370, padL = 58, padR = 26, padT = 18, padB = 48;
    const plotW = W - padL - padR, plotH = H - padT - padB;
    const size = Math.min(plotW, plotH);
    const ox = padL + (plotW - size) / 2;
    const oy = padT + (plotH - size) / 2;
    const sx = v => ox + ((v - lo) / (hi - lo)) * size;
    const sy = v => oy + size - ((v - lo) / (hi - lo)) * size;
    const clipId = `samp-pr-clip-${vt}`;

    let svg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img" aria-label="Per-Sample ${vt} Precision vs Recall">`;
    svg += `<defs><clipPath id="${clipId}"><rect x="${ox}" y="${oy}" width="${size}" height="${size}" /></clipPath></defs>`;
    svg += `<rect x="${ox}" y="${oy}" width="${size}" height="${size}" fill="#ffffff" />`;

    const steps = 4;
    for (let i = 0; i <= steps; i++) {
      const val = lo + (hi - lo) * (i / steps);
      const x = sx(val), y = sy(val);
      svg += `<line x1="${x.toFixed(1)}" y1="${oy}" x2="${x.toFixed(1)}" y2="${oy + size}" stroke="#e2e8f0" stroke-width="1" />`;
      svg += `<line x1="${ox}" y1="${y.toFixed(1)}" x2="${ox + size}" y2="${y.toFixed(1)}" stroke="#e2e8f0" stroke-width="1" />`;
      svg += `<text x="${x.toFixed(1)}" y="${(oy + size + 16).toFixed(1)}" text-anchor="middle" font-size="10.5" fill="#64748b">${(val * 100).toFixed(0)}%</text>`;
      svg += `<text x="${(ox - 8).toFixed(1)}" y="${(y + 3.5).toFixed(1)}" text-anchor="end" font-size="10.5" fill="#64748b">${(val * 100).toFixed(0)}%</text>`;
    }

    // Iso-F1 contours + pooled crosshair
    svg += `<g clip-path="url(#${clipId})">`;
    [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95].forEach(f1 => {
      if (f1 <= lo) return;
      const dPts = [];
      const rMin = Math.max(lo, f1 / (2 - f1) + 0.001);
      for (let k = 0; k <= 40; k++) {
        const r = rMin + (hi - rMin) * (k / 40);
        const denom = 2 * r - f1;
        if (denom <= 0.0001) continue;
        const p = (f1 * r) / denom;
        if (p >= lo - 0.02 && p <= hi + 0.02) {
          dPts.push(`${sx(r).toFixed(1)},${sy(p).toFixed(1)}`);
        }
      }
      if (dPts.length >= 2) {
        svg += `<polyline points="${dPts.join(" ")}" fill="none" stroke="#cbd5e1" stroke-dasharray="3,3" stroke-width="1" />`;
        const pAtHi = (f1 * hi) / (2 * hi - f1);
        if (pAtHi >= lo + 0.03 * (hi - lo) && pAtHi <= hi - 0.03 * (hi - lo)) {
          svg += `<text x="${(ox + size - 4).toFixed(1)}" y="${(sy(pAtHi) - 3).toFixed(1)}" text-anchor="end" font-size="9" fill="#94a3b8">F1=${(f1 * 100).toFixed(0)}%</text>`;
        }
      }
    });
    if (poolG.recall != null && poolG.recall >= lo && poolG.recall <= hi) {
      svg += `<line x1="${sx(poolG.recall).toFixed(1)}" y1="${oy}" x2="${sx(poolG.recall).toFixed(1)}" y2="${oy + size}" stroke="${accentCol}" stroke-dasharray="4,4" stroke-width="1.1" opacity="0.5" />`;
    }
    if (poolG.precision != null && poolG.precision >= lo && poolG.precision <= hi) {
      svg += `<line x1="${ox}" y1="${sy(poolG.precision).toFixed(1)}" x2="${ox + size}" y2="${sy(poolG.precision).toFixed(1)}" stroke="${accentCol}" stroke-dasharray="4,4" stroke-width="1.1" opacity="0.5" />`;
    }
    svg += `</g>`;

    svg += `<rect x="${ox}" y="${oy}" width="${size}" height="${size}" fill="none" stroke="#cbd5e1" stroke-width="1.2" />`;
    svg += `<text x="${(ox + size / 2).toFixed(1)}" y="${(oy + size + 35).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155">${vt} Recall</text>`;
    svg += `<text x="${(ox - 42).toFixed(1)}" y="${(oy + size / 2).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#334155" transform="rotate(-90 ${(ox - 42).toFixed(1)} ${(oy + size / 2).toFixed(1)})">${vt} Precision</text>`;

    if (pts.length === 0) {
      svg += `<text x="${(ox + size / 2).toFixed(1)}" y="${(oy + size / 2).toFixed(1)}" text-anchor="middle" font-size="12" fill="#64748b">No samples with ${vt} Recall &amp; Precision</text>`;
      svg += `</svg>`;
      return svg;
    }

    // Labels (shown cleanly when <= 20 samples; always visible on hover via highlight class)
    const placedLabels = [];
    const showDefaultLbl = pts.length <= 20;
    pts.forEach(pt => {
      const px = sx(pt.r), py = sy(pt.p);
      const shortName = pt.name.length > 16 ? pt.name.slice(0, 15) + "…" : pt.name;
      const estW = shortName.length * 6.0 + 6;
      const offsets = [[8, 4, "start"], [-8, 4, "end"], [0, -10, "middle"], [0, 15, "middle"], [8, -9, "start"], [-8, -9, "end"]];
      let chosen = offsets[0];
      for (const cand of offsets) {
        const lx = px + cand[0], ly = py + cand[1];
        const boxL = cand[2] === "start" ? lx : (cand[2] === "end" ? lx - estW : lx - estW / 2);
        const boxR = boxL + estW, boxT = ly - 10, boxB = ly + 3;
        if (boxL < ox + 2 || boxR > ox + size - 2 || boxT < oy + 2 || boxB > oy + size - 2) continue;
        if (!placedLabels.some(b => !(boxR < b.l || boxL > b.r || boxB < b.t || boxT > b.b))) {
          chosen = cand;
          placedLabels.push({ l: boxL, r: boxR, t: boxT, b: boxB });
          break;
        }
      }
      const lx = Math.max(ox + 4, Math.min(ox + size - 4, px + chosen[0]));
      const ly = Math.max(oy + 12, Math.min(oy + size - 4, py + chosen[1]));
      svg += `<text class="sample-lbl${showDefaultLbl ? "" : " lbl-hidden"}" data-sidx="${pt.idx}" x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="${chosen[2]}" font-size="10" font-weight="600" fill="${pt.col}" opacity="${showDefaultLbl ? 0.92 : 0}" stroke="#ffffff" stroke-width="3" paint-order="stroke">${esc(shortName)}</text>`;
    });

    // Plot sample dots
    pts.forEach(pt => {
      const cx = sx(pt.r), cy = sy(pt.p);
      const tip = `<b>${esc(pt.name)} &middot; ${vt}</b><br/>` +
        `Recall: <b>${fmtPct(pt.r)}</b> &middot; Precision: <b>${fmtPct(pt.p)}</b> &middot; F1: <b>${fmtPct(pt.g.f1)}</b><br/>` +
        `TP (A/B): ${fmtPair(pt.g.tp_a, pt.g.tp_b)} &middot; FN: ${fmtInt(pt.g.fn)} &middot; FP: ${fmtInt(pt.g.fp)}<br/>` +
        `VAF MM (A/B): ${fmtPair(pt.g.vaf_mm_a, pt.g.vaf_mm_b)} &middot; GT MM: ${fmtPair(pt.g.gt_mm_a, pt.g.gt_mm_b)}<br/>` +
        `PASS Totals: A=${fmtInt(pt.g.a_total)}, B=${fmtInt(pt.g.b_total)} &middot; Filt: A/B=${fmtInt(pt.g.a_pass_b_filt)}/${fmtInt(pt.g.a_filt_b_pass)}`;
      svg += `<circle class="sample-dot" data-sidx="${pt.idx}" cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="5.6" fill="${pt.col}" stroke="#ffffff" stroke-width="1.5" opacity="0.92" data-tip="${esc(tip)}" />`;
    });

    svg += `</svg>`;
    return svg;
  }

  function sampleSortVal(s, key, mode) {
    if (key === "name") return s.name.toLowerCase();
    const snp = s.overall[mode].types.SNP.global;
    const ind = s.overall[mode].types.INDEL.global;
    const map = {
      snp_tp: snp.tp_a, snp_fn: snp.fn, snp_fp: snp.fp, snp_mm: snp.vaf_mm_a,
      snp_r: snp.recall, snp_p: snp.precision, snp_f1: snp.f1,
      ind_tp: ind.tp_a, ind_fn: ind.fn, ind_fp: ind.fp, ind_mm: ind.vaf_mm_a,
      ind_r: ind.recall, ind_p: ind.precision, ind_f1: ind.f1
    };
    return map[key];
  }

  function renderKpiCard(title, badge, accent, g, conc) {
    const concStr = conc && conc.n_pairs > 0
      ? `<span>VAF bin match: <b class="${conc.n_mismatch === 0 ? "tag-ok" : "tag-mm"}">${fmtPct(conc.bin_match_rate)}</b>${conc.n_wiggle_bin > 0 ? ` (${fmtInt(conc.n_wiggle_bin)} via wiggle)` : ""}</span>`
      : "";
    return `<div class="kpi-card" style="--card-accent:${accent}">
      <div class="kpi-head"><span class="kpi-title">${esc(title)}</span><span class="kpi-badge">${esc(badge)}</span></div>
      <div class="kpi-metrics">
        <div><div class="kpi-num">${fmtPct(g.recall)}</div><div class="kpi-lbl">Recall</div></div>
        <div><div class="kpi-num">${fmtPct(g.precision)}</div><div class="kpi-lbl">Precision</div></div>
        <div><div class="kpi-num">${fmtPct(g.f1)}</div><div class="kpi-lbl">F1 Score</div></div>
      </div>
      <div class="kpi-sub">
        <span>TP: <b>${fmtPair(g.tp_a, g.tp_b)}</b></span>
        <span>FN: <b>${fmtInt(g.fn)}</b></span>
        <span>FP: <b>${fmtInt(g.fp)}</b></span>
        <span>VAF MM: <b class="${(g.vaf_mm_a + g.vaf_mm_b) > 0 ? "tag-mm" : ""}">${fmtPair(g.vaf_mm_a, g.vaf_mm_b)}</b></span>
        ${concStr}
      </div>
    </div>`;
  }

  function render() {
    const ent = currentEntity();
    const grid = ent.overall[state.mode];
    const modeLabel = state.mode === "allele" ? "Allele-level (Primary)" : "Genotype-level";
    const binLabels = DATA.vaf_bins.labels;
    const numEdgesStr = DATA.vaf_bins.edges.join(", ");
    const wiggleStr = `min(${DATA.vaf_bins.wiggle_max}, ${DATA.vaf_bins.wiggle_frac} × edge)`;

    let html = `<header class="topbar">
      <div>
        <h1>${esc(DATA.title)}</h1>
        <div class="meta-pills">
          <span class="pill">${DATA.input_count} input${DATA.input_count === 1 ? "" : "s"}</span>
          <span class="pill">${fmtInt(ent.total_rows)} variant rows</span>
          <span class="pill">VAF edges: ${esc(numEdgesStr)}</span>
          <span class="pill">Wiggle: ${esc(wiggleStr)}</span>
          ${ent.regions.length > 0 ? `<span class="pill">${ent.regions.length} region set${ent.regions.length === 1 ? "" : "s"}</span>` : ""}
        </div>
      </div>
      <div class="controls">
        <div class="seg" role="group" aria-label="Matching mode">
          <button data-mode="allele" class="${state.mode === "allele" ? "active" : ""}">Allele-level (Primary)</button>
          <button data-mode="genotype" class="${state.mode === "genotype" ? "active" : ""}">Genotype-level</button>
        </div>
        ${DATA.samples.length > 1 ? `<select class="ctrl-select" id="sampleSelect">
          <option value="ALL" ${state.entity === "ALL" ? "selected" : ""}>All Samples (Pooled)</option>
          ${DATA.samples.map(s => `<option value="${esc(s.name)}" ${state.entity === s.name ? "selected" : ""}>${esc(s.name)}</option>`).join("")}
        </select>` : ""}
      </div>
    </header>`;

    if (DATA.warnings.length > 0) {
      html += `<div class="warnings"><strong>Notes &amp; Warnings</strong><ul>${DATA.warnings.map(w => `<li>${esc(w)}</li>`).join("")}</ul></div>`;
    }

    // Executive KPI Row
    html += `<div class="kpi-grid">
      ${renderKpiCard("SNPs", modeLabel, "#0f766e", grid.types.SNP.global, ent.concordance.SNP)}
      ${renderKpiCard("INDELs", modeLabel, "#2563eb", grid.types.INDEL.global, ent.concordance.INDEL)}
      ${renderKpiCard("All Variants", modeLabel, "#4f46e5", grid.types.ALL.global, ent.concordance.ALL)}
    </div>`;

    // Section 1: VAF-Stratified Performance Charts (full tabular breakdown is in <prefix>.report.tsv)
    html += `<section class="card">
      <div class="sec-head">
        <div>
          <h2>Performance by VAF Bin (SNP &amp; INDEL)</h2>
          <p class="sec-sub">Bin-edge wiggle (&plusmn;${esc(wiggleStr)}) credits cross-boundary matched variants as TP in truth's bin (Recall) and query's bin (Precision). Hover any bar for full TP/FN/FP, VAF mismatch, and filter counts; full tabular breakdown is written to <code>.report.tsv</code>.</p>
        </div>
      </div>
      <div class="two-col">
        <div class="chart-box">
          <div class="chart-title">
            <span>SNP — Recall, Precision &amp; F1 by VAF</span>
            <div class="legend">
              <span><i class="swatch" style="background:${COLORS.recall}"></i>Recall</span>
              <span><i class="swatch" style="background:${COLORS.precision}"></i>Precision</span>
              <span><i class="swatch" style="background:${COLORS.f1}"></i>F1</span>
            </div>
          </div>
          ${buildVafChartSVG("SNP", grid.types.SNP, binLabels, grid.has_na)}
        </div>
        <div class="chart-box">
          <div class="chart-title">
            <span>INDEL — Recall, Precision &amp; F1 by VAF</span>
            <div class="legend">
              <span><i class="swatch" style="background:${COLORS.recall}"></i>Recall</span>
              <span><i class="swatch" style="background:${COLORS.precision}"></i>Precision</span>
              <span><i class="swatch" style="background:${COLORS.f1}"></i>F1</span>
            </div>
          </div>
          ${buildVafChartSVG("INDEL", grid.types.INDEL, binLabels, grid.has_na)}
        </div>
      </div>
    </section>`;

    // Section 2: Region Stratification (Precision vs. Recall — In-Region & Out-of-Region)
    if (ent.regions.length > 0) {
      const prBounds = computeRegionPRBounds(ent.regions, state.mode);
      html += `<section class="card">
        <div class="sec-head">
          <div>
            <h2>Region Stratification — Precision vs. Recall (In-Region &amp; Out-of-Region)</h2>
            <p class="sec-sub">Left: performance <b>inside</b> each region. Right: performance <b>outside</b> each region (shared axis scale + iso-F1 contours and overall baseline crosshair). Hover any point for full counts and &Delta;(In &minus; Out), or click a region chip/point to highlight it across both plots; full region &times; VAF tables are in <code>.report.tsv</code>.</p>
          </div>
          <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center">
            <div class="seg-light">
              <button data-rvt="BOTH" class="${state.regionVt === "BOTH" ? "active" : ""}">SNP &amp; INDEL</button>
              <button data-rvt="SNP" class="${state.regionVt === "SNP" ? "active" : ""}">SNP</button>
              <button data-rvt="INDEL" class="${state.regionVt === "INDEL" ? "active" : ""}">INDEL</button>
            </div>
            <div class="seg-light">
              <button data-rzoom="true" class="${state.regionAutoZoom ? "active" : ""}">Auto-Zoom</button>
              <button data-rzoom="false" class="${!state.regionAutoZoom ? "active" : ""}">0–100%</button>
            </div>
          </div>
        </div>
        <div class="reg-legend">
          ${ent.regions.map((r, i) => `<button class="reg-chip ${state.highlightRegion === i ? "active" : ""}" data-ridx="${i}"><span class="dot" style="background:${regionColor(i)}"></span>${esc(r.name)}</button>`).join("")}
          ${state.highlightRegion != null ? `<button class="reg-chip" data-rclear="true" style="border-style:dashed;color:var(--text-muted)">Clear highlight</button>` : ""}
          <span style="margin-left:auto;font-size:12px;color:var(--text-soft);font-weight:600">&#9679; SNP &nbsp;&nbsp; &#9670; INDEL &nbsp;&nbsp; &#8213; Overall baseline</span>
        </div>
        <div class="two-col">
          <div class="chart-box">
            <div class="chart-title">
              <span>IN-Region — Precision vs. Recall</span>
              <span style="font-size:11.5px;color:var(--text-soft);font-weight:600">Top-right = optimal</span>
            </div>
            ${buildRegionPRScatterSVG(ent.regions, grid, state.mode, "inside", "In-Region", prBounds)}
          </div>
          <div class="chart-box">
            <div class="chart-title">
              <span>OUT-of-Region — Precision vs. Recall</span>
              <span style="font-size:11.5px;color:var(--text-soft);font-weight:600">Same scale as In-Region</span>
            </div>
            ${buildRegionPRScatterSVG(ent.regions, grid, state.mode, "outside", "Out-of-Region", prBounds)}
          </div>
        </div>
      </section>`;
    }

    // Section 3: VAF Concordance & Joint Scatter Plot with Marginal FN / FP Histograms
    const cAll = ent.concordance.ALL;
    const cActive = (state.vafShowSnp && state.vafShowIndel) ? ent.concordance.ALL
      : (state.vafShowSnp ? ent.concordance.SNP : (state.vafShowIndel ? ent.concordance.INDEL : { n_pairs: 0, n_exact_bin: 0, n_wiggle_bin: 0, n_mismatch: 0, bin_match_rate: null, pearson_r: null, mae: null, mean_bias: null }));
    const gAll = grid.types.ALL.global;
    if (cAll.n_pairs > 0 || gAll.fn > 0 || gAll.fp > 0) {
      html += `<section class="card">
        <div class="sec-head">
          <div>
            <h2>Truth vs. Query VAF Concordance &amp; FN/FP Distributions</h2>
            <p class="sec-sub">Matched variants plotted as Truth vs. Query VAF (shaded squares = bin-edge wiggle zones), paired with exact marginal histograms of missed variants (<b>FN</b>, top along Truth VAF) and extra calls (<b>FP</b>, right along Query VAF).</p>
          </div>
          <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center">
            <button data-vaf-trace="snp" class="trace-toggle ${state.vafShowSnp ? "" : "off"}" title="Toggle SNP points and FN/FP histogram bars">&#9679; SNP</button>
            <button data-vaf-trace="indel" class="trace-toggle ${state.vafShowIndel ? "" : "off"}" title="Toggle INDEL points and FN/FP histogram bars">&#9670; INDEL</button>
            <div class="seg-light">
              <button data-zoom="false" class="${!state.scatterZoom ? "active" : ""}">Full (0–1.0)</button>
              <button data-zoom="true" class="${state.scatterZoom ? "active" : ""}">Low-VAF Zoom (0–0.25)</button>
            </div>
          </div>
        </div>
        <div class="stat-strip">
          <div class="stat-mini"><div class="v">${fmtInt(cActive.n_pairs)}</div><div class="k">VAF Pairs Evaluated</div></div>
          <div class="stat-mini"><div class="v">${fmtPct(cActive.bin_match_rate)}</div><div class="k">Matched Bin Rate</div></div>
          <div class="stat-mini"><div class="v">${fmtInt(cActive.n_exact_bin)}</div><div class="k">Exact Same Bin</div></div>
          <div class="stat-mini"><div class="v" style="color:var(--blue)">${fmtInt(cActive.n_wiggle_bin)}</div><div class="k">Rescued by Wiggle</div></div>
          <div class="stat-mini"><div class="v" style="color:${cActive.n_mismatch > 0 ? "var(--red)" : "var(--green)"}">${fmtInt(cActive.n_mismatch)}</div><div class="k">VAF Mismatches</div></div>
          <div class="stat-mini"><div class="v">${fmtNum(cActive.pearson_r, 4)}</div><div class="k">Pearson r</div></div>
          <div class="stat-mini"><div class="v">${fmtNum(cActive.mae, 4)}</div><div class="k">Mean Abs Error</div></div>
          <div class="stat-mini"><div class="v">${cActive.mean_bias == null ? "NA" : (cActive.mean_bias >= 0 ? "+" : "") + cActive.mean_bias.toFixed(4)}</div><div class="k">Mean Bias (B &minus; A)</div></div>
        </div>
        <div class="vaf-joint-layout">
          <div class="chart-box">
            <div class="chart-title" style="flex-wrap:wrap;gap:6px">
              <span>Truth VAF (A) vs. Query VAF (B) + FN / FP Marginals</span>
              <div class="legend">
                <span><i class="swatch-dot" style="background:${COLORS.exact}"></i>Exact</span>
                <span><i class="swatch-dot" style="background:${COLORS.wiggle}"></i>Wiggle</span>
                <span><i class="swatch-dot" style="background:${COLORS.mismatch}"></i>VAF MM</span>
                <span><i class="swatch" style="background:${COLORS.fnSnp}"></i>FN SNP</span>
                <span><i class="swatch" style="background:${COLORS.fnIndel}"></i>FN INDEL</span>
                <span><i class="swatch" style="background:${COLORS.fpSnp}"></i>FP SNP</span>
                <span><i class="swatch" style="background:${COLORS.fpIndel}"></i>FP INDEL</span>
              </div>
            </div>
            ${buildJointVafScatterSVG(ent)}
          </div>
          <div class="chart-box">
            <div class="chart-title"><span>VAF Concordance by Variant Type</span></div>
            <div class="table-wrap"><table><thead><tr>
              <th>Type</th><th>Pairs</th><th>Exact Bin</th><th>Wiggle Match</th><th>VAF MM</th><th>Match %</th><th>Pearson r</th><th>MAE</th><th>Bias</th>
            </tr></thead><tbody>
              ${["ALL", "SNP", "INDEL"].map(vt => {
                const c = ent.concordance[vt];
                return `<tr class="${vt === "ALL" ? "row-global" : ""}">
                  <td><b>${vt}</b></td><td>${fmtInt(c.n_pairs)}</td><td>${fmtInt(c.n_exact_bin)}</td>
                  <td style="color:var(--blue);font-weight:600">${fmtInt(c.n_wiggle_bin)}</td>
                  ${mmCell(c.n_mismatch, c.n_mismatch)}
                  ${rateCell(c.bin_match_rate)}<td>${fmtNum(c.pearson_r, 4)}</td><td>${fmtNum(c.mae, 4)}</td>
                  <td>${c.mean_bias == null ? "NA" : (c.mean_bias >= 0 ? "+" : "") + c.mean_bias.toFixed(4)}</td>
                </tr>`;
              }).join("")}
            </tbody></table></div>
            <p class="sec-sub" style="margin-top:12px">Scatter plots up to 2,500 concordant calls (deterministic reservoir sample) plus up to 1,500 VAF-mismatched calls (&#9679; SNP, &#9670; INDEL). Marginal FN and FP histograms and all concordance metrics are exact across all variants. Full list of VAF-mismatched variants is written to <code>.vaf_mismatches.tsv</code>.</p>
          </div>
        </div>
      </section>`;
    }

    // Section 4: Per-Sample Breakdown (when >1 input): SNP & INDEL P-vs-R scatter plots + linked sortable table
    if (DATA.samples.length > 1) {
      const sortArrow = k => state.sampleSortKey === k ? `<span class="sort-arrow">${state.sampleSortDir === "asc" ? "&#9650;" : "&#9660;"}</span>` : `<span class="sort-arrow" style="opacity:0.28">&#8693;</span>`;
      const indexedSamples = DATA.samples.map((s, idx) => ({ s, idx }));
      indexedSamples.sort((a, b) => {
        const va = sampleSortVal(a.s, state.sampleSortKey, state.mode);
        const vb = sampleSortVal(b.s, state.sampleSortKey, state.mode);
        const dir = state.sampleSortDir === "asc" ? 1 : -1;
        if (va == null && vb == null) return 0;
        if (va == null) return 1;
        if (vb == null) return -1;
        if (typeof va === "string") return va.localeCompare(vb) * dir;
        return (va - vb) * dir;
      });
      const poolSnp = DATA.pooled.overall[state.mode].types.SNP.global;
      const poolInd = DATA.pooled.overall[state.mode].types.INDEL.global;
      const cols = [
        ["name", "Sample"],
        ["snp_tp", "SNP TP"], ["snp_fn", "SNP FN"], ["snp_fp", "SNP FP"], ["snp_mm", "SNP VAF MM"],
        ["snp_r", "SNP Recall"], ["snp_p", "SNP Prec"], ["snp_f1", "SNP F1"],
        ["ind_tp", "INDEL TP"], ["ind_fn", "INDEL FN"], ["ind_fp", "INDEL FP"], ["ind_mm", "INDEL VAF MM"],
        ["ind_r", "INDEL Recall"], ["ind_p", "INDEL Prec"], ["ind_f1", "INDEL F1"]
      ];

      html += `<section class="card" id="perSampleCard">
        <div class="sec-head">
          <div>
            <h2>Per-Sample Breakdown (${esc(modeLabel)})</h2>
            <p class="sec-sub">Each dot is one sample (dashed crosshair = pooled average). Hover a table row or dot to highlight that sample across both plots and the table; click any column header to sort.</p>
          </div>
          <div class="seg-light">
            <button data-szoom="true" class="${state.sampleAutoZoom ? "active" : ""}">Auto-Zoom</button>
            <button data-szoom="false" class="${!state.sampleAutoZoom ? "active" : ""}">0–100%</button>
          </div>
        </div>
        <div class="two-col" style="margin-bottom:18px">
          <div class="chart-box">
            <div class="chart-title">
              <span>SNP — Per-Sample Precision vs. Recall</span>
              <span style="font-size:11.5px;color:var(--text-soft);font-weight:600">Crosshair = Pooled</span>
            </div>
            ${buildSamplePRScatterSVG(DATA.samples, DATA.pooled, state.mode, "SNP", "#0f766e")}
          </div>
          <div class="chart-box">
            <div class="chart-title">
              <span>INDEL — Per-Sample Precision vs. Recall</span>
              <span style="font-size:11.5px;color:var(--text-soft);font-weight:600">Crosshair = Pooled</span>
            </div>
            ${buildSamplePRScatterSVG(DATA.samples, DATA.pooled, state.mode, "INDEL", "#2563eb")}
          </div>
        </div>
        <div class="table-wrap"><table><thead><tr>
          ${cols.map(([k, lbl]) => `<th class="sortable" data-sort="${k}">${lbl}${sortArrow(k)}</th>`).join("")}
        </tr></thead><tbody>
          <tr class="row-global">
            <td><b>ALL (Pooled)</b></td>
            <td>${fmtPair(poolSnp.tp_a, poolSnp.tp_b)}</td><td>${fmtInt(poolSnp.fn)}</td><td>${fmtInt(poolSnp.fp)}</td>${mmCell(poolSnp.vaf_mm_a, poolSnp.vaf_mm_b)}
            ${rateCell(poolSnp.recall)}${rateCell(poolSnp.precision)}${rateCell(poolSnp.f1)}
            <td>${fmtPair(poolInd.tp_a, poolInd.tp_b)}</td><td>${fmtInt(poolInd.fn)}</td><td>${fmtInt(poolInd.fp)}</td>${mmCell(poolInd.vaf_mm_a, poolInd.vaf_mm_b)}
            ${rateCell(poolInd.recall)}${rateCell(poolInd.precision)}${rateCell(poolInd.f1)}
          </tr>
          ${indexedSamples.map(({ s, idx }) => {
            const snp = s.overall[state.mode].types.SNP.global;
            const ind = s.overall[state.mode].types.INDEL.global;
            return `<tr class="sample-row" data-sidx="${idx}">
              <td><span style="display:inline-flex;align-items:center;gap:6px"><span style="width:8px;height:8px;border-radius:50%;background:${regionColor(idx)};display:inline-block"></span><b>${esc(s.name)}</b></span></td>
              <td>${fmtPair(snp.tp_a, snp.tp_b)}</td><td>${fmtInt(snp.fn)}</td><td>${fmtInt(snp.fp)}</td>${mmCell(snp.vaf_mm_a, snp.vaf_mm_b)}
              ${rateCell(snp.recall)}${rateCell(snp.precision)}${rateCell(snp.f1)}
              <td>${fmtPair(ind.tp_a, ind.tp_b)}</td><td>${fmtInt(ind.fn)}</td><td>${fmtInt(ind.fp)}</td>${mmCell(ind.vaf_mm_a, ind.vaf_mm_b)}
              ${rateCell(ind.recall)}${rateCell(ind.precision)}${rateCell(ind.f1)}
            </tr>`;
          }).join("")}
        </tbody></table></div></section>`;
    }

    // Section 6: Methodology & Definitions
    html += `<section class="card">
      <div class="sec-head"><h2>Methodology &amp; Metric Definitions</h2></div>
      <div class="notes-grid">
        <div>
          <h3>Bin-Edge Wiggle Rule</h3>
          <p>Each VAF bin boundary <code>E</code> has wiggle <code>w(E) = min(${DATA.vaf_bins.wiggle_max}, ${DATA.vaf_bins.wiggle_frac} &times; E)</code>. A matched variant with truth VAF <code>a</code> in bin <code>B<sub>a</sub></code> and query VAF <code>b</code> in bin <code>B<sub>b</sub></code> is a <b>matched bin</b> if <code>B<sub>a</sub> = B<sub>b</sub></code> or if both VAFs lie within the other bin's expanded <code>&plusmn;w(E)</code> bounds (e.g., around <code>0.05</code>, wiggle is <code>0.0125</code> so <code>0.04</code> and <code>0.06</code> both match).</p>
        </div>
        <div>
          <h3>Global vs. Per-Bin VAF Mismatch Tracking</h3>
          <p>In <b>ALL (Global)</b> rows, VAF mismatches remain counted in global <code>TP</code> and are tracked separately in <code>VAF MM</code> (never inflating global <code>FN</code> or <code>FP</code>). In individual VAF bin rows, <code>Recall = TP_A / (TP_A + VAF_MM_A + FN)</code> and <code>Precision = TP_B / (TP_B + VAF_MM_B + FP)</code>, while <code>FN</code>/<code>FP</code> remain pure variant-level misses.</p>
        </div>
        <div>
          <h3>Allele-Level vs. Genotype-Level</h3>
          <p><b>Allele-level (Primary)</b> counts matching alleles regardless of zygosity differences (<code>gt_mismatch</code> / <code>hap_gt_mismatch</code> are TP; standard for somatic/low-VAF benchmarking). <b>Genotype-level</b> requires matching genotypes (<code>gt_mismatch</code> counts as FN and FP).</p>
        </div>
      </div>
    </section>`;

    const app = document.getElementById("app");
    app.innerHTML = html;

    // Bind controls
    app.querySelectorAll("[data-mode]").forEach(btn => {
      btn.addEventListener("click", () => { state.mode = btn.dataset.mode; render(); });
    });
    app.querySelectorAll("[data-ridx]").forEach(btn => {
      btn.addEventListener("click", () => {
        const idx = Number(btn.dataset.ridx);
        state.highlightRegion = state.highlightRegion === idx ? null : idx;
        render();
      });
    });
    app.querySelectorAll("[data-rclear]").forEach(btn => {
      btn.addEventListener("click", () => { state.highlightRegion = null; render(); });
    });
    app.querySelectorAll("[data-rvt]").forEach(btn => {
      btn.addEventListener("click", () => { state.regionVt = btn.dataset.rvt; render(); });
    });
    app.querySelectorAll("[data-rzoom]").forEach(btn => {
      btn.addEventListener("click", () => { state.regionAutoZoom = btn.dataset.rzoom === "true"; render(); });
    });
    app.querySelectorAll("[data-szoom]").forEach(btn => {
      btn.addEventListener("click", () => { state.sampleAutoZoom = btn.dataset.szoom === "true"; render(); });
    });
    app.querySelectorAll("[data-sort]").forEach(th => {
      th.addEventListener("click", () => {
        const k = th.dataset.sort;
        if (state.sampleSortKey === k) {
          state.sampleSortDir = state.sampleSortDir === "asc" ? "desc" : "asc";
        } else {
          state.sampleSortKey = k;
          state.sampleSortDir = k === "name" ? "asc" : "desc";
        }
        render();
      });
    });

    // Linked hover highlight between per-sample table rows and SNP/INDEL scatter dots
    const psCard = document.getElementById("perSampleCard");
    if (psCard) {
      const dots = psCard.querySelectorAll(".sample-dot");
      const lbls = psCard.querySelectorAll(".sample-lbl");
      const rows = psCard.querySelectorAll("tr.sample-row");
      const setHighlight = activeIdx => {
        dots.forEach(d => {
          const match = activeIdx != null && Number(d.dataset.sidx) === activeIdx;
          d.classList.toggle("hl-focus", match);
          d.classList.toggle("hl-dim", activeIdx != null && !match);
          d.setAttribute("r", match ? "8.2" : "5.6");
        });
        lbls.forEach(l => {
          const match = activeIdx != null && Number(l.dataset.sidx) === activeIdx;
          l.classList.toggle("hl-focus", match);
          l.classList.toggle("hl-dim", activeIdx != null && !match);
        });
        rows.forEach(r => {
          const match = activeIdx != null && Number(r.dataset.sidx) === activeIdx;
          r.classList.toggle("hl-row", match);
        });
      };
      rows.forEach(r => {
        const idx = Number(r.dataset.sidx);
        r.addEventListener("mouseenter", () => setHighlight(idx));
        r.addEventListener("mouseleave", () => setHighlight(null));
      });
      dots.forEach(d => {
        const idx = Number(d.dataset.sidx);
        d.addEventListener("mouseenter", () => setHighlight(idx));
        d.addEventListener("mouseleave", () => setHighlight(null));
      });
    }
    app.querySelectorAll("[data-zoom]").forEach(btn => {
      btn.addEventListener("click", () => { state.scatterZoom = btn.dataset.zoom === "true"; render(); });
    });
    app.querySelectorAll("[data-vaf-trace]").forEach(btn => {
      btn.addEventListener("click", () => {
        if (btn.dataset.vafTrace === "snp") state.vafShowSnp = !state.vafShowSnp;
        if (btn.dataset.vafTrace === "indel") state.vafShowIndel = !state.vafShowIndel;
        render();
      });
    });
    const sampleSel = document.getElementById("sampleSelect");
    if (sampleSel) {
      sampleSel.addEventListener("change", e => { state.entity = e.target.value; render(); });
    }

    // Bind SVG tooltips
    const tip = document.getElementById("tooltip");
    app.querySelectorAll("[data-tip]").forEach(el => {
      el.addEventListener("mouseenter", e => {
        tip.innerHTML = el.getAttribute("data-tip");
        tip.style.display = "block";
        moveTip(e);
      });
      el.addEventListener("mousemove", moveTip);
      el.addEventListener("mouseleave", () => { tip.style.display = "none"; });
    });
  }

  function moveTip(e) {
    const tip = document.getElementById("tooltip");
    const pad = 14;
    let x = e.clientX + pad, y = e.clientY + pad;
    if (x + 310 > window.innerWidth) x = Math.max(8, e.clientX - 310);
    if (y + 110 > window.innerHeight) y = Math.max(8, e.clientY - 110);
    tip.style.left = x + "px";
    tip.style.top = y + "px";
  }

  render();
})();
</script>
</body>
</html>
"##;
