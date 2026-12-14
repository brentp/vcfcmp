//! Annotate emitted variants from echtvar archives (e.g. gnomAD allele frequencies, dbSNP).
//!
//! Each `--echtvar` zip contributes one `variants.tsv` column per field alias it holds. A
//! lookup is an exact match on position and alleles, as `echtvar anno` does.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail};
use echtvar_lib::echtvar::{EchtVars, Value, Variant};
use echtvar_lib::fields::{Field, FieldType};

use crate::compare::DiscordantVariant;
use crate::report::{VARIANTS_TSV_COLUMNS, VARIANTS_TSV_REGION_COLUMN, VARIANTS_TSV_VEP_COLUMNS};
use crate::variant::is_symbolic;

/// Bit pattern echtvar uses for a missing float (a NaN payload).
const MISSING_FLOAT_BITS: i32 = 0x7F80_0001;

/// echtvar stores variants in chunks of 2^20 bp per contig.
const CHUNK_SHIFT: u32 = 20;

struct Archive {
    path: PathBuf,
    echt: EchtVars,
    /// `(rid, chunk)` currently decoded, so chunk loads go through [`EchtVars::set_position`],
    /// whose errors `update_expr_values` would otherwise discard.
    loaded: Option<(i32, u32)>,
    lookups: u64,
    hits: u64,
}

pub struct EchtvarAnnotator {
    archives: Vec<Archive>,
    columns: Vec<String>,
}

impl EchtvarAnnotator {
    /// Open every archive up front so a bad path fails before the VCFs are read.
    pub fn open(paths: &[PathBuf]) -> Result<Self> {
        let mut archives = Vec::with_capacity(paths.len());
        let mut columns: Vec<String> = Vec::new();
        for path in paths {
            let echt = open_archive(path)?;
            if echt.fields.is_empty() {
                bail!("--echtvar {} holds no fields", path.display());
            }
            for fld in &echt.fields {
                let alias = fld.alias.as_str();
                if VARIANTS_TSV_COLUMNS.contains(&alias)
                    || alias == VARIANTS_TSV_REGION_COLUMN
                    || VARIANTS_TSV_VEP_COLUMNS.contains(&alias)
                {
                    bail!(
                        "echtvar field alias '{alias}' in {} clashes with a built-in variants.tsv column",
                        path.display()
                    );
                }
                if alias.is_empty() || alias.contains(['\t', '\n', '\r']) {
                    bail!(
                        "echtvar field alias {alias:?} in {} is not a valid column name",
                        path.display()
                    );
                }
                if columns.iter().any(|c| c == alias) {
                    bail!(
                        "echtvar field alias '{alias}' appears in more than one --echtvar archive (again in {})",
                        path.display()
                    );
                }
                columns.push(fld.alias.clone());
            }
            archives.push(Archive {
                path: path.clone(),
                echt,
                loaded: None,
                lookups: 0,
                hits: 0,
            });
        }
        Ok(Self { archives, columns })
    }

    pub fn columns(&self) -> &[String] {
        &self.columns
    }

    /// Fill `echtvar` on every row `variants.tsv` will emit. Rows are grouped by contig and sorted
    /// by position within a contig, so each archive decodes each chunk once; any order is still
    /// answered correctly.
    pub fn annotate(
        &mut self,
        rows: &mut [DiscordantVariant],
        include_filtered: bool,
    ) -> Result<()> {
        let mut rid: i32 = -1;
        let mut last_chrom: Option<Arc<str>> = None;
        let mut scratch: Vec<f64> = Vec::new();
        for row in rows
            .iter_mut()
            .filter(|r| r.category.should_emit(include_filtered))
        {
            if last_chrom.as_deref() != Some(row.chrom.as_ref()) {
                rid += 1;
                last_chrom = Some(Arc::clone(&row.chrom));
            }
            row.echtvar.clear();
            row.echtvar.reserve(self.columns.len());
            let pos = u32::try_from(row.key.pos).ok();
            let lookupable = pos.is_some()
                && !is_symbolic(&row.key.alt_allele)
                && is_acgt(&row.key.ref_allele)
                && is_acgt(&row.key.alt_allele);
            for archive in &mut self.archives {
                let n = archive.echt.fields.len();
                let Some(pos) = pos.filter(|_| lookupable) else {
                    row.echtvar.extend(std::iter::repeat_n(".".to_string(), n));
                    continue;
                };
                let chunk = (rid, pos >> CHUNK_SHIFT);
                if archive.loaded != Some(chunk) {
                    archive.loaded = None;
                    archive
                        .echt
                        .set_position(rid, row.chrom.to_string(), pos)
                        .with_context(|| {
                            format!(
                                "Failed to read --echtvar {} at {}:{}",
                                archive.path.display(),
                                row.chrom,
                                pos + 1
                            )
                        })?;
                    archive.loaded = Some(chunk);
                }
                let mut query = Query {
                    chrom: &row.chrom,
                    rid,
                    pos,
                    alleles: [row.key.ref_allele.as_bytes(), row.key.alt_allele.as_bytes()],
                };
                scratch.resize(n, 0.0);
                archive.echt.update_expr_values(&mut query, &mut scratch);
                archive.lookups += 1;
                let start = row.echtvar.len();
                for (i, fld) in archive.echt.fields.iter().enumerate() {
                    row.echtvar.push(format_value(
                        fld,
                        archive.echt.evalues[i],
                        &archive.echt.strings[i],
                    ));
                }
                if row.echtvar[start..].iter().any(|v| v != ".") {
                    archive.hits += 1;
                }
            }
        }

        for archive in &self.archives {
            eprintln!(
                "echtvar: {} of {} looked-up variants have a value in {}",
                archive.hits,
                archive.lookups,
                archive.path.display()
            );
            if archive.lookups >= 20 && archive.hits == 0 {
                eprintln!(
                    "Warning: no variant was found in {}; check that it was built on the same genome build \
                     and that both use the same allele normalization (--normalize)",
                    archive.path.display()
                );
            }
        }
        Ok(())
    }
}

/// echtvar encodes alleles in 2 bits per base and maps anything other than `A/C/G/T` to `T`,
/// so an allele with e.g. `N` could match a different variant: never look such alleles up.
fn is_acgt(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn open_archive(path: &Path) -> Result<EchtVars> {
    // `EchtVars::open` panics on a missing or malformed file; check what we can first.
    let file = std::fs::File::open(path)
        .with_context(|| format!("Failed to open --echtvar archive {}", path.display()))?;
    let mut zip = zip::ZipArchive::new(file)
        .with_context(|| format!("--echtvar {} is not a zip archive", path.display()))?;
    if zip.by_name("echtvar/config.json").is_err() {
        bail!(
            "--echtvar {} has no echtvar/config.json; is it an echtvar archive?",
            path.display()
        );
    }
    let path_str = path
        .to_str()
        .with_context(|| format!("--echtvar path is not UTF-8: {}", path.display()))?
        .to_string();
    // A malformed config.json or strings file still panics inside echtvar: report it as an error.
    std::panic::catch_unwind(|| EchtVars::open(&path_str)).map_err(|_| {
        anyhow!(
            "--echtvar {} is not a valid echtvar archive",
            path.display()
        )
    })
}

fn format_value(fld: &Field, value: Value, strings: &[String]) -> String {
    match value {
        Value::Int(i) if i == fld.missing_value => ".".to_string(),
        Value::Int(i) if fld.ftype == FieldType::Categorical => strings
            .get(i as usize)
            .cloned()
            .unwrap_or_else(|| ".".to_string()),
        Value::Int(i) => i.to_string(),
        Value::Float(f) => {
            let missing = f.is_nan()
                || (fld.missing_value != MISSING_FLOAT_BITS && f == fld.missing_value as f32);
            if missing {
                ".".to_string()
            } else {
                format_float(f)
            }
        }
    }
}

/// `f32` `Display` prints the shortest string that round-trips (e.g. `0.0123`), but never uses
/// an exponent; switch to one for tiny values so columns stay short (e.g. `1.2345e-7`).
fn format_float(f: f32) -> String {
    let s = format!("{f}");
    if s.len() > 10 { format!("{f:e}") } else { s }
}

struct Query<'a> {
    chrom: &'a str,
    rid: i32,
    pos: u32,
    alleles: [&'a [u8]; 2],
}

impl Variant for Query<'_> {
    fn chrom(&self) -> String {
        self.chrom.to_string()
    }
    fn rid(&self) -> i32 {
        self.rid
    }
    fn position(&self) -> u32 {
        self.pos
    }
    fn alleles(&self) -> Vec<&[u8]> {
        self.alleles.to_vec()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn acgt_only() {
        assert!(is_acgt("ACGT"));
        assert!(!is_acgt("ANG"));
        assert!(!is_acgt("acgt"));
        assert!(!is_acgt(""));
        assert!(!is_acgt("*"));
    }

    #[test]
    fn float_formatting() {
        assert_eq!(format_float(0.25), "0.25");
        assert_eq!(format_float(0.001), "0.001");
        assert_eq!(format_float(1.2345e-7), "1.2345e-7");
    }
}
