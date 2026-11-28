use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::os::fd::AsRawFd;
use std::path::Path;
use std::process::{Child, Command, ExitStatus, Stdio};
use std::sync::Arc;
use std::thread::JoinHandle;

use anyhow::{Context, Result, bail};
use rust_htslib::bcf::record::{GenotypeAllele, Numeric};
use rust_htslib::bcf::{self, Read as BcfRead};

use crate::variant::{GenotypeClass, VariantKey, VariantRecord, trim_variant};

/// Metadata extracted from a VCF/BCF header.
#[derive(Debug, Clone)]
pub struct VcfMeta {
    pub contigs: Vec<String>,
    pub contig_set: HashSet<String>,
    /// Contig lengths declared in the header (`##contig=<...,length=N>`), where present.
    pub contig_lengths: HashMap<String, u64>,
    pub samples: Vec<String>,
}

/// Cumulative reading diagnostics for one VCF source.
#[derive(Debug, Clone, Default)]
pub struct ReadStats {
    pub duplicates: usize,
    pub missing_gt: usize,
}

/// Selected sample comparison mode across A and B.
#[derive(Debug, Clone)]
pub enum SampleMode {
    SiteOnly,
    Samples {
        a_idx: usize,
        b_idx: usize,
        a_name: String,
        b_name: String,
    },
}

/// Streaming contig-by-contig VCF/BCF source (either direct file or live `bcftools norm -Ou` pipe).
pub struct VcfSource {
    reader: Option<bcf::Reader>,
    header: bcf::header::HeaderView,
    child: Option<NormChild>,
    pub meta: VcfMeta,
    filter_interner: HashMap<String, Arc<str>>,
    pass_str: Arc<str>,
    pending: Option<(String, Vec<VariantRecord>)>,
    finished_contigs: HashSet<String>,
    pub stats: ReadStats,
    eof: bool,
    /// Input path, for error messages.
    label: String,
}

struct NormChild {
    child: Child,
    stderr_handle: Option<JoinHandle<String>>,
    label: String,
}

impl VcfSource {
    pub fn open(path: &Path, normalize: bool, fasta: &Path) -> Result<Self> {
        if !path.exists() {
            bail!("Input VCF/BCF file does not exist: {:?}", path);
        }

        let (reader, child) = if normalize {
            if !fasta.exists() {
                bail!("Reference FASTA file does not exist: {:?}", fasta);
            }
            Self::spawn_normalized(path, fasta)?
        } else {
            let reader = bcf::Reader::from_path(path)
                .with_context(|| format!("Failed to open VCF/BCF file {:?}", path))?;
            (reader, None)
        };

        let header = reader.header().clone();
        let meta = extract_meta(&header);
        let pass_str: Arc<str> = Arc::from("PASS");
        let mut filter_interner = HashMap::new();
        filter_interner.insert("PASS".to_string(), Arc::clone(&pass_str));

        Ok(Self {
            reader: Some(reader),
            header,
            child,
            meta,
            filter_interner,
            pass_str,
            pending: None,
            finished_contigs: HashSet::new(),
            stats: ReadStats::default(),
            eof: false,
            label: path.display().to_string(),
        })
    }

    fn spawn_normalized(path: &Path, fasta: &Path) -> Result<(bcf::Reader, Option<NormChild>)> {
        let mut child = Command::new("bcftools")
            .arg("norm")
            .arg("-m")
            .arg("-any")
            .arg("-f")
            .arg(fasta)
            .arg("-Ou")
            .arg(path)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .with_context(|| {
                format!(
                    "Failed to launch `bcftools norm` for {:?} (is bcftools installed and in PATH?)",
                    path
                )
            })?;

        let mut stderr = child.stderr.take().expect("piped stderr");
        let stderr_handle = std::thread::spawn(move || {
            let mut buf = String::new();
            let _ = stderr.read_to_string(&mut buf);
            buf
        });

        let stdout = child.stdout.take().expect("piped stdout");
        let fd_path = format!("/dev/fd/{}", stdout.as_raw_fd());
        let reader_res = bcf::Reader::from_path(&fd_path);
        // Drop our Rust handle to stdout now that htslib has duplicated the fd (or failed).
        drop(stdout);

        let reader = match reader_res {
            Ok(r) => r,
            Err(e) => {
                let status = child.wait().ok();
                let stderr_msg = stderr_handle.join().unwrap_or_default();
                bail!(
                    "Failed to read normalized BCF stream from `bcftools norm` for {:?}: {e}\nstatus: {:?}\nbcftools stderr:\n{}",
                    path,
                    status,
                    stderr_msg.trim()
                );
            }
        };

        Ok((
            reader,
            Some(NormChild {
                child,
                stderr_handle: Some(stderr_handle),
                label: path.display().to_string(),
            }),
        ))
    }

    fn intern_filter(&mut self, filter: String) -> Arc<str> {
        if filter == "PASS" {
            return Arc::clone(&self.pass_str);
        }
        if let Some(existing) = self.filter_interner.get(&filter) {
            return Arc::clone(existing);
        }
        let arc: Arc<str> = Arc::from(filter.as_str());
        self.filter_interner.insert(filter, Arc::clone(&arc));
        arc
    }

    /// Close the reader and reap `bcftools norm` (if normalizing), returning its label, exit
    /// status and trimmed stderr.
    fn reap_child(&mut self) -> Result<Option<(String, ExitStatus, String)>> {
        // Close reader before waiting so the pipe closes cleanly.
        self.reader = None;
        let Some(mut norm) = self.child.take() else {
            return Ok(None);
        };
        let status = norm
            .child
            .wait()
            .with_context(|| format!("Failed waiting for `bcftools norm` on {}", norm.label))?;
        let stderr = norm
            .stderr_handle
            .take()
            .and_then(|h| h.join().ok())
            .unwrap_or_default();
        Ok(Some((norm.label, status, stderr.trim().to_string())))
    }

    /// Finish after a clean EOF: fails if `bcftools norm` exited unsuccessfully.
    fn finish_clean(&mut self) -> Result<()> {
        if let Some((label, status, stderr)) = self.reap_child()?
            && !status.success()
        {
            bail!("`bcftools norm` failed on {label} with status {status}:\n{stderr}");
        }
        Ok(())
    }

    /// Finish after a read error, folding in `bcftools norm`'s status and stderr if normalizing.
    fn read_failure(&mut self, err: anyhow::Error) -> anyhow::Error {
        match self.reap_child() {
            Err(wait_err) => wait_err.context(err.to_string()),
            Ok(None) => err,
            Ok(Some((label, status, stderr))) if !status.success() => anyhow::anyhow!(
                "`bcftools norm` failed on {label} with status {status} ({err}):\n{stderr}"
            ),
            Ok(Some((label, _, stderr))) if !stderr.is_empty() => {
                anyhow::anyhow!("{err}\nbcftools stderr ({label}):\n{stderr}")
            }
            Ok(Some(_)) => err,
        }
    }

    /// Read the next contiguous contig block from this VCF/BCF source.
    /// Returns `Ok(None)` at EOF after verifying `bcftools norm` exited cleanly.
    /// Errors cleanly if records for an already-finished contig appear out of order.
    pub fn next_contig(
        &mut self,
        sample_idx: Option<usize>,
    ) -> Result<Option<(String, HashMap<VariantKey, VariantRecord>)>> {
        if self.eof && self.pending.is_none() {
            return Ok(None);
        }

        let mut current_chrom: Option<String> = None;
        let mut contig_map: HashMap<VariantKey, VariantRecord> = HashMap::new();

        if let Some((chrom, vars)) = self.pending.take() {
            current_chrom = Some(chrom);
            for var in vars {
                insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
            }
        }

        let mut record = match self.reader.as_ref() {
            Some(r) => r.empty_record(),
            None => {
                if let Some(chrom) = current_chrom {
                    self.finished_contigs.insert(chrom.clone());
                    return Ok(Some((chrom, contig_map)));
                }
                return Ok(None);
            }
        };

        loop {
            let next_res = {
                let reader = self.reader.as_mut().expect("active reader");
                reader.read(&mut record)
            };

            let Some(res) = next_res else {
                // Clean EOF
                self.eof = true;
                self.finish_clean()?;
                if let Some(chrom) = current_chrom {
                    self.finished_contigs.insert(chrom.clone());
                    return Ok(Some((chrom, contig_map)));
                }
                return Ok(None);
            };

            if let Err(e) = res {
                self.eof = true;
                let err = anyhow::Error::new(e).context("Failed to read VCF/BCF record");
                return Err(self.read_failure(err));
            }

            let Some(rid) = record.rid() else {
                continue;
            };
            let chrom = String::from_utf8_lossy(
                self.header
                    .rid2name(rid)
                    .with_context(|| format!("Unknown contig rid {rid}"))?,
            )
            .into_owned();

            let parsed = self.parse_record(&record, &chrom, sample_idx)?;
            if parsed.is_empty() {
                continue;
            }

            match &current_chrom {
                None => {
                    if self.finished_contigs.contains(&chrom) {
                        bail!(
                            "Input VCF/BCF is not grouped by contig: contig '{chrom}' appeared again after another contig (sort inputs first)"
                        );
                    }
                    current_chrom = Some(chrom);
                    for var in parsed {
                        insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
                    }
                }
                Some(cur) if cur == &chrom => {
                    for var in parsed {
                        insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
                    }
                }
                Some(_) => {
                    if self.finished_contigs.contains(&chrom) {
                        bail!(
                            "Input VCF/BCF is not grouped by contig: contig '{chrom}' appeared again after another contig (sort inputs first)"
                        );
                    }
                    self.pending = Some((chrom, parsed));
                    let finished = current_chrom.take().unwrap();
                    self.finished_contigs.insert(finished.clone());
                    return Ok(Some((finished, contig_map)));
                }
            }
        }
    }

    /// Parse one biallelic record (spanning-deletion `*` and gVCF `<NON_REF>` / `<*>`
    /// placeholder ALTs are ignored). Errors on a record with more than one real ALT allele:
    /// splitting a `1/2` call into two independent hets loses the fact that the alleles are on
    /// different haplotypes, which makes genotype and haplotype matching unreliable.
    fn parse_record(
        &mut self,
        record: &bcf::Record,
        chrom: &str,
        sample_idx: Option<usize>,
    ) -> Result<Vec<VariantRecord>> {
        let alleles = record.alleles();
        if alleles.len() < 2 {
            return Ok(Vec::new());
        }
        let pos = record.pos();
        if pos < 0 {
            return Ok(Vec::new());
        }
        let pos = pos as u64;
        let real_alts = alleles.iter().skip(1).filter(|a| !is_placeholder_alt(a)).count();
        if real_alts > 1 {
            let alts: Vec<String> = alleles[1..]
                .iter()
                .map(|a| String::from_utf8_lossy(a).into_owned())
                .collect();
            bail!(
                "Multiallelic record in {} at {chrom}:{} (ALT={}): split multiallelics first with \
                 `--normalize` or `bcftools norm -m -any`",
                self.label,
                pos + 1,
                alts.join(",")
            );
        }
        let ref_allele = alleles[0];

        // FILTER: empty (.) or PASS-only is treated as PASS.
        let mut filter_names: Vec<String> = Vec::new();
        for id in record.filters() {
            let name = String::from_utf8_lossy(&self.header.id_to_name(id)).into_owned();
            if name != "PASS" && name != "." {
                filter_names.push(name);
            }
        }
        let is_pass = filter_names.is_empty();
        let filter_arc = if is_pass {
            Arc::clone(&self.pass_str)
        } else {
            self.intern_filter(filter_names.join(";"))
        };

        // Parse sample GT / DP / GQ if in sample mode.
        // Records lacking FORMAT/GT (common in some SV/CNV callers) are skipped and counted.
        let (gt_alleles, dp, gq) = if let Some(sidx) = sample_idx {
            let gts = match record.genotypes() {
                Ok(g) => g,
                Err(_) => {
                    self.stats.missing_gt += 1;
                    return Ok(Vec::new());
                }
            };
            let gt = gts.get(sidx);
            let parsed: Vec<Option<usize>> = gt
                .iter()
                .map(|a| match *a {
                    GenotypeAllele::Unphased(i) | GenotypeAllele::Phased(i) => Some(i as usize),
                    GenotypeAllele::UnphasedMissing | GenotypeAllele::PhasedMissing => None,
                })
                .collect();
            let dp = extract_format_int(record, b"DP", sidx);
            let gq = extract_format_int(record, b"GQ", sidx);
            (Some(parsed), dp, gq)
        } else {
            let dp = extract_info_int(record, b"DP");
            (None, dp, None)
        };

        let mut out = Vec::new();
        for (alt_i, alt_bytes) in alleles.iter().enumerate().skip(1) {
            // Skip spanning deletions and gVCF <NON_REF> / <*> placeholders.
            if is_placeholder_alt(alt_bytes) {
                continue;
            }

            let gt_class = if let Some(ref parsed_gt) = gt_alleles {
                let ploidy = parsed_gt.len();
                let alt_count = parsed_gt.iter().filter(|a| **a == Some(alt_i)).count();
                let miss_count = parsed_gt.iter().filter(|a| a.is_none()).count();
                if alt_count == 0 {
                    // Sample does not carry this ALT allele (0/0, ./., or carrier of another ALT).
                    continue;
                }
                match (ploidy, alt_count, miss_count) {
                    (1, 1, _) => GenotypeClass::HaploidAlt,
                    (2, 2, _) => GenotypeClass::HomAlt,
                    (2, 1, 0) => GenotypeClass::Het,
                    (2, 1, 1) => GenotypeClass::HalfCall,
                    _ => GenotypeClass::Polyploid {
                        alt_count: alt_count as u8,
                        ploidy: ploidy as u8,
                    },
                }
            } else {
                GenotypeClass::SiteOnly
            };

            let key = trim_variant(pos, ref_allele, alt_bytes);
            out.push(VariantRecord {
                key,
                is_pass,
                filter: Arc::clone(&filter_arc),
                gt: gt_class,
                dp,
                gq,
            });
        }

        Ok(out)
    }
}

fn insert_dedup(
    contig_map: &mut HashMap<VariantKey, VariantRecord>,
    var: VariantRecord,
    duplicates: &mut usize,
) {
    match contig_map.get(&var.key) {
        None => {
            contig_map.insert(var.key.clone(), var);
        }
        Some(existing) => {
            *duplicates += 1;
            // Prefer PASS over filtered; if tied, keep higher GQ.
            let replace = (!existing.is_pass && var.is_pass)
                || (existing.is_pass == var.is_pass && var.gq > existing.gq);
            if replace {
                contig_map.insert(var.key.clone(), var);
            }
        }
    }
}

fn extract_meta(header: &bcf::header::HeaderView) -> VcfMeta {
    let mut contigs = Vec::with_capacity(header.contig_count() as usize);
    let mut contig_set = HashSet::with_capacity(header.contig_count() as usize);
    for rid in 0..header.contig_count() {
        if let Ok(name) = header.rid2name(rid) {
            let s = String::from_utf8_lossy(name).into_owned();
            if contig_set.insert(s.clone()) {
                contigs.push(s);
            }
        }
    }
    let mut contig_lengths = HashMap::new();
    for rec in header.header_records() {
        if let bcf::HeaderRecord::Contig { values, .. } = rec
            && let Some(id) = values.get("ID")
            && let Some(len) = values.get("length").and_then(|l| l.parse::<u64>().ok())
        {
            contig_lengths.insert(id.clone(), len);
        }
    }
    let samples = if header.sample_count() > 0 {
        header
            .samples()
            .into_iter()
            .map(|s| String::from_utf8_lossy(s).into_owned())
            .collect()
    } else {
        Vec::new()
    };
    VcfMeta {
        contigs,
        contig_set,
        contig_lengths,
        samples,
    }
}

/// Validate that both VCF headers use compatible contig naming (require same contigs; error on
/// chr-prefix mismatches or disjoint contig sets).
pub fn validate_contigs(
    a_meta: &VcfMeta,
    b_meta: &VcfMeta,
    region_contigs: Option<&[String]>,
) -> Result<()> {
    let shared: usize = a_meta
        .contig_set
        .iter()
        .filter(|c| b_meta.contig_set.contains(*c))
        .count();

    if !a_meta.contig_set.is_empty() && !b_meta.contig_set.is_empty() {
        if shared == 0 {
            bail!(
                "VCF headers share no contigs (require same contig names). A starts with {:?}, B starts with {:?}",
                a_meta.contigs.iter().take(5).collect::<Vec<_>>(),
                b_meta.contigs.iter().take(5).collect::<Vec<_>>()
            );
        }

        for c in &a_meta.contigs {
            if !b_meta.contig_set.contains(c) {
                let toggled = toggle_chr(c);
                if b_meta.contig_set.contains(&toggled) {
                    bail!(
                        "Contig naming mismatch between VCFs: A has '{c}' while B has '{toggled}' (require same contig names)"
                    );
                }
            }
        }
    }

    if let Some(reg_contigs) = region_contigs {
        for rc in reg_contigs {
            let in_a = a_meta.contig_set.is_empty() || a_meta.contig_set.contains(rc);
            let in_b = b_meta.contig_set.is_empty() || b_meta.contig_set.contains(rc);
            if !in_a && !in_b {
                let toggled = toggle_chr(rc);
                if a_meta.contig_set.contains(&toggled) || b_meta.contig_set.contains(&toggled) {
                    bail!(
                        "Contig naming mismatch with --region: region specifies '{rc}' but VCF header uses '{toggled}'"
                    );
                }
            }
        }
    }

    Ok(())
}

/// Contigs whose VCF header length differs from the reference FASTA's, as
/// `(contig, vcf_len, fasta_len)` (a sign that the VCF and FASTA are from different builds).
pub fn contig_length_mismatches(
    meta: &VcfMeta,
    fasta_len: impl Fn(&str) -> Option<u64>,
) -> Vec<(String, u64, u64)> {
    meta.contigs
        .iter()
        .filter_map(|c| {
            let vcf_len = *meta.contig_lengths.get(c)?;
            let fa_len = fasta_len(c)?;
            (vcf_len != fa_len).then(|| (c.clone(), vcf_len, fa_len))
        })
        .collect()
}

/// Contigs observed in A's and B's records, checked as each contig is read so naming
/// problems fail before the comparison runs to completion.
#[derive(Debug, Default)]
pub struct ObservedContigs {
    a: HashSet<String>,
    b: HashSet<String>,
}

impl ObservedContigs {
    /// Record that `chrom` has records in A (`side_a`) or B. Fails if it is missing from the
    /// other VCF's header (when that header declares contigs) or if the other VCF's records use
    /// the `chr`-toggled name.
    pub fn observe(
        &mut self,
        side_a: bool,
        chrom: &str,
        a_meta: &VcfMeta,
        b_meta: &VcfMeta,
    ) -> Result<()> {
        let toggled = toggle_chr(chrom);
        if side_a {
            if !b_meta.contig_set.is_empty() && !b_meta.contig_set.contains(chrom) {
                bail!(
                    "Contig '{chrom}' present in A records is missing from B's header (require same contigs)"
                );
            }
            if self.b.contains(&toggled) {
                bail!(
                    "Contig naming mismatch between VCF records: A has '{chrom}' while B has '{toggled}'"
                );
            }
            self.a.insert(chrom.to_string());
        } else {
            if !a_meta.contig_set.is_empty() && !a_meta.contig_set.contains(chrom) {
                bail!(
                    "Contig '{chrom}' present in B records is missing from A's header (require same contigs)"
                );
            }
            if self.a.contains(&toggled) {
                bail!(
                    "Contig naming mismatch between VCF records: A has '{toggled}' while B has '{chrom}'"
                );
            }
            self.b.insert(chrom.to_string());
        }
        Ok(())
    }

    /// After all records are read: fail if `--region` names a contig only ever seen in records
    /// under its `chr`-toggled name.
    pub fn validate_regions(&self, region_contigs: Option<&[String]>) -> Result<()> {
        let seen = |c: &str| self.a.contains(c) || self.b.contains(c);
        for rc in region_contigs.unwrap_or_default() {
            let toggled = toggle_chr(rc);
            if !seen(rc) && seen(&toggled) {
                bail!(
                    "Contig naming mismatch with --region: region specifies '{rc}' but VCF records use '{toggled}'"
                );
            }
        }
        Ok(())
    }
}

fn toggle_chr(contig: &str) -> String {
    if let Some(stripped) = contig.strip_prefix("chr") {
        stripped.to_string()
    } else {
        format!("chr{contig}")
    }
}

/// Resolve which sample index to compare in A and B.
pub fn resolve_sample_mode(
    a_meta: &VcfMeta,
    b_meta: &VcfMeta,
    sample: Option<&str>,
    sample_a: Option<&str>,
    sample_b: Option<&str>,
) -> Result<SampleMode> {
    if let Some(name) = sample {
        let a_idx = a_meta
            .samples
            .iter()
            .position(|s| s == name)
            .with_context(|| format!("Sample '{name}' not found in A (samples: {:?})", a_meta.samples))?;
        let b_idx = b_meta
            .samples
            .iter()
            .position(|s| s == name)
            .with_context(|| format!("Sample '{name}' not found in B (samples: {:?})", b_meta.samples))?;
        return Ok(SampleMode::Samples {
            a_idx,
            b_idx,
            a_name: name.to_string(),
            b_name: name.to_string(),
        });
    }

    if sample_a.is_some() || sample_b.is_some() {
        let (a_idx, a_name) = match sample_a {
            Some(name) => {
                let idx = a_meta
                    .samples
                    .iter()
                    .position(|s| s == name)
                    .with_context(|| {
                        format!("Sample '{name}' not found in A (samples: {:?})", a_meta.samples)
                    })?;
                (idx, name.to_string())
            }
            None if a_meta.samples.len() == 1 => (0, a_meta.samples[0].clone()),
            None => bail!(
                "VCF A has {} samples ({:?}); specify --sample-a <NAME>",
                a_meta.samples.len(),
                a_meta.samples
            ),
        };
        let (b_idx, b_name) = match sample_b {
            Some(name) => {
                let idx = b_meta
                    .samples
                    .iter()
                    .position(|s| s == name)
                    .with_context(|| {
                        format!("Sample '{name}' not found in B (samples: {:?})", b_meta.samples)
                    })?;
                (idx, name.to_string())
            }
            None if b_meta.samples.len() == 1 => (0, b_meta.samples[0].clone()),
            None => bail!(
                "VCF B has {} samples ({:?}); specify --sample-b <NAME>",
                b_meta.samples.len(),
                b_meta.samples
            ),
        };
        return Ok(SampleMode::Samples {
            a_idx,
            b_idx,
            a_name,
            b_name,
        });
    }

    match (a_meta.samples.len(), b_meta.samples.len()) {
        (0, 0) => Ok(SampleMode::SiteOnly),
        (1, 1) => {
            if a_meta.samples[0] != b_meta.samples[0] {
                eprintln!(
                    "Warning: comparing single-sample VCFs with different sample names ('{}' vs '{}')",
                    a_meta.samples[0], b_meta.samples[0]
                );
            }
            Ok(SampleMode::Samples {
                a_idx: 0,
                b_idx: 0,
                a_name: a_meta.samples[0].clone(),
                b_name: b_meta.samples[0].clone(),
            })
        }
        (0, _) | (_, 0) => {
            bail!(
                "Sample count mismatch: A has {} sample(s) and B has {} sample(s). Both must have samples or both must be site-only.",
                a_meta.samples.len(),
                b_meta.samples.len()
            );
        }
        _ => {
            let shared: Vec<&String> = a_meta
                .samples
                .iter()
                .filter(|s| b_meta.samples.contains(s))
                .collect();
            if shared.len() == 1 {
                let name = shared[0];
                let a_idx = a_meta.samples.iter().position(|s| s == name).unwrap();
                let b_idx = b_meta.samples.iter().position(|s| s == name).unwrap();
                Ok(SampleMode::Samples {
                    a_idx,
                    b_idx,
                    a_name: name.clone(),
                    b_name: name.clone(),
                })
            } else {
                bail!(
                    "Multi-sample VCFs require --sample <NAME> (or --sample-a / --sample-b). A has {:?}, B has {:?}",
                    a_meta.samples,
                    b_meta.samples
                );
            }
        }
    }
}

fn extract_format_int(record: &bcf::Record, tag: &[u8], sidx: usize) -> Option<i32> {
    if let Ok(vals) = record.format(tag).integer()
        && let Some(slice) = vals.get(sidx)
        && let Some(&v) = slice.first()
        && !v.is_missing()
    {
        return Some(v);
    }
    if let Ok(vals) = record.format(tag).float()
        && let Some(slice) = vals.get(sidx)
        && let Some(&v) = slice.first()
        && !v.is_missing()
        && v.is_finite()
    {
        return Some(v.round() as i32);
    }
    None
}

fn extract_info_int(record: &bcf::Record, tag: &[u8]) -> Option<i32> {
    if let Ok(Some(vals)) = record.info(tag).integer()
        && let Some(&v) = vals.first()
        && !v.is_missing()
    {
        return Some(v);
    }
    None
}

/// Spanning-deletion `*` and gVCF `<NON_REF>` / `<*>` ALTs, which are not real alleles here.
fn is_placeholder_alt(alt: &[u8]) -> bool {
    matches!(alt, b"*" | b"<NON_REF>" | b"<*>")
}
