//! `--write-vcfs`: write the original input records split by outcome, like `rtg vcfeval`'s
//! default (`--output-mode split`) output: `tp-baseline` / `fn` from A (baseline) and `tp` / `fp`
//! from B (calls), each a bgzipped VCF with a tabix index.

use std::cell::Cell;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rust_htslib::bcf::{self, Format, Header, Writer};

use crate::compare::ComparisonResult;
use crate::reader::VcfSource;
use crate::variant::VariantKey;

/// Output names (`<dir>/<name>.vcf.gz`), in the order [`write_split_vcfs`] counts them.
pub const NAMES: [&str; 4] = ["tp-baseline", "fn", "tp", "fp"];

/// Extra bgzf threads per output file, also used to index it.
const BGZF_THREADS: usize = 2;

/// Per (contig, variant): the kept record's GQ, and whether it is a TP (taken once written).
type OutcomeTable<'a> = HashMap<(&'a str, &'a VariantKey), (Option<i32>, Cell<Option<bool>>)>;

/// As in vcfeval (without `--all-records`), filtered records are left out of every file, so a
/// PASS call whose partner is filtered is unmatched; matching requires the genotype (vcfeval's
/// default without `--squash-ploidy`), so a genotype mismatch puts the baseline record in FN
/// and the call in FP.
fn outcome_table(result: &ComparisonResult, side_a: bool) -> OutcomeTable<'_> {
    result
        .discordant
        .iter()
        .filter_map(|row| {
            let side = if side_a { &row.a } else { &row.b };
            let call = side.as_ref().filter(|c| c.is_pass())?;
            Some((
                (row.chrom.as_ref(), &row.key),
                (call.gq, Cell::new(Some(row.category.is_tp()))),
            ))
        })
        .collect()
}

/// Read `src` (a replay of one input) and copy each record the comparison kept, unchanged, to
/// `paths[0]` (TP) or `paths[1]` (FN / FP), then index both. Returns the two record counts.
fn write_side(
    mut src: VcfSource,
    sample_idx: Option<usize>,
    result: &ComparisonResult,
    side_a: bool,
    paths: [PathBuf; 2],
) -> Result<[u64; 2]> {
    let table = outcome_table(result, side_a);
    let header = Header::from_template(src.header());
    let mut counts = [0u64; 2];
    let mut writers = paths
        .iter()
        .map(|path| {
            let mut w = Writer::from_path(path, &header, false, Format::Vcf)
                .with_context(|| format!("Failed to create {}", path.display()))?;
            w.set_threads(BGZF_THREADS)?;
            Ok(w)
        })
        .collect::<Result<Vec<_>>>()?;
    src.for_each_record(sample_idx, |chrom, record, var| {
        // Of several records for one variant, the comparison keeps the first with the best
        // (PASS, GQ) (see `insert_dedup`); write that one, once.
        // (Taking from a `Cell`: the map cannot be mutated with keys borrowed from `var`.)
        let is_tp = table
            .get(&(chrom, &var.key))
            .filter(|(gq, _)| var.is_pass() && var.gq == *gq)
            .and_then(|(_, is_tp)| is_tp.take());
        let Some(is_tp) = is_tp else {
            return Ok(());
        };
        let i = usize::from(!is_tp);
        writers[i]
            .write(record)
            .with_context(|| format!("Failed to write a record to {}", paths[i].display()))?;
        counts[i] += 1;
        Ok(())
    })?;
    drop(writers); // close before indexing
    for path in &paths {
        index(path);
    }
    Ok(counts)
}

/// Tabix-index `path`, warning (not failing) when the input was not position-sorted.
fn index(path: &Path) {
    if let Err(e) = bcf::index::build(path, None, BGZF_THREADS as u32, bcf::index::Type::Tbx) {
        eprintln!(
            "Warning: could not tabix-index {} ({e}); is the input sorted by position?",
            path.display()
        );
    }
}

/// Write the four vcfeval-style files into `dir` (which must exist) from replays of A and B,
/// one side per thread. Returns the record counts in [`NAMES`] order.
pub fn write_split_vcfs(
    dir: &Path,
    result: &ComparisonResult,
    a_src: VcfSource,
    a_sidx: Option<usize>,
    b_src: VcfSource,
    b_sidx: Option<usize>,
) -> Result<[u64; 4]> {
    let [tp_baseline, fn_, tp, fp] = NAMES.map(|name| dir.join(format!("{name}.vcf.gz")));
    let (a, b) = std::thread::scope(|s| {
        let a = s.spawn(|| write_side(a_src, a_sidx, result, true, [tp_baseline, fn_]));
        let b = write_side(b_src, b_sidx, result, false, [tp, fp]);
        (a.join().expect("VCF writer thread panicked"), b)
    });
    let ([n_tpb, n_fn], [n_tp, n_fp]) = (a?, b?);
    Ok([n_tpb, n_fn, n_tp, n_fp])
}
