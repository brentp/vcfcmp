use std::collections::{HashMap, HashSet};
use std::io::Read;
use std::os::fd::AsRawFd;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, ExitStatus, Stdio};
use std::sync::Arc;
use std::thread::JoinHandle;

use anyhow::{Context, Result, bail};
use rust_htslib::bcf::record::{Genotype, GenotypeAllele, Numeric};
use rust_htslib::bcf::{self, Read as BcfRead};

use crate::vaf::VafSpec;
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
    /// Sample records skipped for lacking FORMAT/GT (only without `--missing-gt vaf`).
    pub missing_gt: usize,
    /// Sample records without a genotype kept as `GenotypeClass::Missing` (`--missing-gt vaf`).
    pub kept_missing_gt: usize,
}

/// Selected sample comparison mode across A and B.
#[derive(Debug, Clone)]
pub enum SampleMode {
    SiteOnly,
    /// One VCF is site-only and the other has samples (only with `--missing-gt vaf`): exactly
    /// one of `a_idx` / `b_idx` is `Some`, naming the compared sample `sample_name`.
    Mixed {
        a_idx: Option<usize>,
        b_idx: Option<usize>,
        sample_name: String,
    },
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
    pending: Option<(String, VariantRecord)>,
    finished_contigs: HashSet<String>,
    pub stats: ReadStats,
    eof: bool,
    vaf_spec: VafSpec,
    /// Keep sample records without a genotype as `GenotypeClass::Missing` (`--missing-gt vaf`).
    keep_missing_gt: bool,
    /// Open arguments, for [`VcfSource::replay`]; `path` also names the input in errors.
    path: PathBuf,
    fasta: PathBuf,
    normalize: bool,
    /// With [`VcfSource::enable_replay`] when normalizing or reading a pipe: PASS records read
    /// are also written to [`tee_path`] in `replay` (closed at EOF).
    tee: Option<bcf::Writer>,
    /// Temporary directory holding the teed records; kept alive by the source
    /// [`VcfSource::replay`] returns.
    replay: Option<tempfile::TempDir>,
    /// Records written to `tee`.
    teed: u64,
    /// In a replay of teed records: how many must be read back, to catch a truncated file
    /// (closing `tee` on drop cannot report a failed final flush).
    replay_expected: Option<u64>,
}

struct NormChild {
    child: Child,
    stderr_handle: Option<JoinHandle<String>>,
    label: String,
}

impl VcfSource {
    pub fn open(
        path: &Path,
        normalize: bool,
        fasta: &Path,
        vaf_spec: VafSpec,
        keep_missing_gt: bool,
    ) -> Result<Self> {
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
            vaf_spec,
            keep_missing_gt,
            path: path.to_path_buf(),
            fasta: fasta.to_path_buf(),
            normalize,
            tee: None,
            replay: None,
            teed: 0,
            replay_expected: None,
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
        // Close reader before waiting so the pipe closes cleanly; closing the tee flushes it.
        self.reader = None;
        self.tee = None;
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

    /// Prepare [`VcfSource::replay`]. When normalizing, or when the input is not a regular file
    /// (a pipe or `<(...)` cannot be reopened), PASS records read from now on are also written,
    /// unchanged, to an uncompressed BCF in a temporary directory under `tmp_parent`, so the
    /// replay need not reread the input or run `bcftools norm` again. Call before the first read.
    pub fn enable_replay(&mut self, tmp_parent: &Path) -> Result<()> {
        if !self.normalize && self.path.is_file() {
            return Ok(());
        }
        let dir = tempfile::Builder::new()
            .prefix(".vcfcmp-replay-")
            .tempdir_in(tmp_parent)
            .with_context(|| {
                format!(
                    "Failed to create a temporary directory in {}",
                    tmp_parent.display()
                )
            })?;
        let path = tee_path(&dir);
        let header = bcf::Header::from_template(&self.header);
        self.tee = Some(
            bcf::Writer::from_path(&path, &header, true, bcf::Format::Bcf)
                .with_context(|| format!("Failed to create {}", path.display()))?,
        );
        self.replay = Some(dir);
        Ok(())
    }

    /// A fresh source over the same records, once this one is read to EOF: the PASS records
    /// teed by [`VcfSource::enable_replay`] when normalizing or when the input can't be
    /// reopened, otherwise the input reopened.
    pub fn replay(mut self) -> Result<VcfSource> {
        let replay = self.replay.take();
        let (path, normalize, expected) = match &replay {
            Some(dir) => (tee_path(dir), false, Some(self.teed)),
            None => (self.path, self.normalize, None),
        };
        let mut src = VcfSource::open(
            &path,
            normalize,
            &self.fasta,
            self.vaf_spec,
            self.keep_missing_gt,
        )?;
        src.replay_expected = expected;
        src.replay = replay;
        Ok(src)
    }

    /// Header of the stream being read (after `bcftools norm` when normalizing).
    pub fn header(&self) -> &bcf::header::HeaderView {
        &self.header
    }

    /// Stream every remaining record with the variant parsed from it, skipping the records
    /// [`VcfSource::next_contig`] skips (non-carrier GTs, placeholder ALTs, ...). Does not check
    /// contig grouping or deduplicate.
    pub fn for_each_record(
        &mut self,
        sample_idx: Option<usize>,
        mut f: impl FnMut(&str, &bcf::Record, &VariantRecord) -> Result<()>,
    ) -> Result<()> {
        let Some(reader) = self.reader.as_ref() else {
            return Ok(());
        };
        let mut record = reader.empty_record();
        let mut n = 0u64;
        while let Some((chrom, var)) = self.read_parsed(&mut record, sample_idx)? {
            f(&chrom, &record, &var)?;
            n += 1;
        }
        if let Some(expected) = self.replay_expected
            && n != expected
        {
            bail!(
                "Read {n} of the {expected} records written to temporary file {} (is the disk full?)",
                self.path.display()
            );
        }
        Ok(())
    }

    /// Read into `record` the next record that parses into a variant, returning its contig and
    /// variant, or `None` at EOF after verifying `bcftools norm` exited cleanly. Tees PASS
    /// records when replay is enabled.
    fn read_parsed(
        &mut self,
        record: &mut bcf::Record,
        sample_idx: Option<usize>,
    ) -> Result<Option<(String, VariantRecord)>> {
        loop {
            let Some(reader) = self.reader.as_mut() else {
                return Ok(None);
            };
            match reader.read(record) {
                None => {
                    self.eof = true;
                    self.finish_clean()?;
                    return Ok(None);
                }
                Some(Err(e)) => {
                    self.eof = true;
                    let err = anyhow::Error::new(e).context("Failed to read VCF/BCF record");
                    return Err(self.read_failure(err));
                }
                Some(Ok(())) => {}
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
            let Some(var) = self.parse_record(record, &chrom, sample_idx)? else {
                continue;
            };
            if var.is_pass()
                && let Some(writer) = self.tee.as_mut()
            {
                writer
                    .write(record)
                    .context("Failed to write a record to the temporary BCF")?;
                self.teed += 1;
            }
            return Ok(Some((chrom, var)));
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

        if let Some((chrom, var)) = self.pending.take() {
            current_chrom = Some(chrom);
            insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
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

        while let Some((chrom, var)) = self.read_parsed(&mut record, sample_idx)? {
            match &current_chrom {
                None => {
                    if self.finished_contigs.contains(&chrom) {
                        bail!(
                            "Input VCF/BCF is not grouped by contig: contig '{chrom}' appeared again after another contig (sort inputs first)"
                        );
                    }
                    current_chrom = Some(chrom);
                    insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
                }
                Some(cur) if cur == &chrom => {
                    insert_dedup(&mut contig_map, var, &mut self.stats.duplicates);
                }
                Some(_) => {
                    if self.finished_contigs.contains(&chrom) {
                        bail!(
                            "Input VCF/BCF is not grouped by contig: contig '{chrom}' appeared again after another contig (sort inputs first)"
                        );
                    }
                    self.pending = Some((chrom, var));
                    let finished = current_chrom.take().unwrap();
                    self.finished_contigs.insert(finished.clone());
                    return Ok(Some((finished, contig_map)));
                }
            }
        }

        // EOF
        if let Some(chrom) = current_chrom {
            self.finished_contigs.insert(chrom.clone());
            return Ok(Some((chrom, contig_map)));
        }
        Ok(None)
    }

    /// Parse one record (spanning-deletion `*` and gVCF `<NON_REF>` / `<*>` placeholder ALTs are
    /// ignored). In site-only mode, errors on any record with more than one real ALT allele; in
    /// sample mode, checks the selected sample's GT first and errors only when the sample carries
    /// more than one distinct real ALT (e.g. `1/2`), since splitting a `1/2` call into two
    /// independent hets loses that the alleles sit on different haplotypes.
    fn parse_record(
        &mut self,
        record: &bcf::Record,
        chrom: &str,
        sample_idx: Option<usize>,
    ) -> Result<Option<VariantRecord>> {
        let alleles = record.alleles();
        if alleles.len() < 2 {
            return Ok(None);
        }
        let pos = record.pos();
        if pos < 0 {
            return Ok(None);
        }
        let pos = pos as u64;
        let mut real_alts = alleles[1..]
            .iter()
            .enumerate()
            .filter(|(_, a)| !is_placeholder_alt(a));
        let Some((first_alt_offset, _)) = real_alts.next() else {
            return Ok(None);
        };
        let first_alt_idx = first_alt_offset + 1;

        let multiallelic_err = |sample_gt: Option<String>| {
            let alts: Vec<String> = alleles[1..]
                .iter()
                .map(|a| String::from_utf8_lossy(a).into_owned())
                .collect();
            let reason = match sample_gt {
                Some(gt) => format!("sample GT {gt} carries more than one ALT; "),
                None => String::new(),
            };
            anyhow::anyhow!(
                "Multiallelic record in {} at {chrom}:{} (ALT={}): {reason}split multiallelics \
                 first with `--normalize` or `bcftools norm -m -any`",
                self.path.display(),
                pos + 1,
                alts.join(",")
            )
        };

        // Parse sample GT / DP / GQ / VAF if in sample mode, selecting the single real ALT carried by
        // the sample (non-carrier sites such as `0/0` or `./.` at multiallelic records are skipped).
        // Records lacking FORMAT/GT (common in some SV/CNV callers) are skipped and counted.
        // Sample GT selects the single real ALT the sample carries (non-carrier sites such as
        // `0/0` or `./.` at multiallelic records are skipped). Without a genotype (no FORMAT/GT,
        // common in some SV/CNV callers, or every allele missing such as `./.`), the record is
        // skipped (no FORMAT/GT is counted), or with `keep_missing_gt` kept as
        // `GenotypeClass::Missing` on its single real ALT.
        let (alt_idx, gt_class, dp, gq) = if let Some(sidx) = sample_idx {
            let gt = record.genotypes().ok().map(|g| g.get(sidx));
            let called = match &gt {
                Some(g) => classify_sample_gt(g, &alleles, &multiallelic_err)?,
                None => None,
            };
            let (alt_i, gt_class) = match called {
                Some(c) => c,
                None if self.keep_missing_gt && gt.as_ref().is_none_or(all_missing) => {
                    if real_alts.next().is_some() {
                        return Err(multiallelic_err(gt.map(|g| g.to_string())));
                    }
                    self.stats.kept_missing_gt += 1;
                    (first_alt_idx, GenotypeClass::Missing)
                }
                None => {
                    if gt.is_none() {
                        self.stats.missing_gt += 1;
                    }
                    return Ok(None);
                }
            };
            (
                alt_i,
                gt_class,
                extract_format_int(record, b"DP", sidx),
                extract_format_int(record, b"GQ", sidx),
            )
        } else {
            if real_alts.next().is_some() {
                return Err(multiallelic_err(None));
            }
            (
                first_alt_idx,
                GenotypeClass::SiteOnly,
                extract_info_int(record, b"DP"),
                None,
            )
        };
        let alt_bytes = alleles[alt_idx];
        let vaf = self.vaf_spec.extract(record, sample_idx, alt_idx);

        // FILTER: empty (.) or PASS-only is treated as PASS.
        let mut filter_names: Vec<String> = Vec::new();
        for id in record.filters() {
            let name = String::from_utf8_lossy(&self.header.id_to_name(id)).into_owned();
            if name != "PASS" && name != "." {
                filter_names.push(name);
            }
        }
        let filter = if filter_names.is_empty() {
            Arc::clone(&self.pass_str)
        } else {
            self.intern_filter(filter_names.join(";"))
        };

        Ok(Some(VariantRecord {
            key: trim_variant(pos, alleles[0], alt_bytes),
            filter,
            gt: gt_class,
            dp,
            gq,
            vaf,
        }))
    }
}

/// The BCF in a replay directory that [`VcfSource::enable_replay`] tees records to.
fn tee_path(dir: &tempfile::TempDir) -> PathBuf {
    dir.path().join("records.bcf")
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
            // Prefer PASS over filtered; if tied, keep higher GQ. `split_vcf::write_side` picks
            // the same record on its second pass; keep the two in step.
            let replace = (!existing.is_pass() && var.is_pass())
                || (existing.is_pass() == var.is_pass() && var.gq > existing.gq);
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
        let (own_label, other_label, other_meta, own_set, other_set) = if side_a {
            ("A", "B", b_meta, &mut self.a, &self.b)
        } else {
            ("B", "A", a_meta, &mut self.b, &self.a)
        };
        if !other_meta.contig_set.is_empty() && !other_meta.contig_set.contains(chrom) {
            bail!(
                "Contig '{chrom}' present in {own_label} records is missing from {other_label}'s header (require same contigs)"
            );
        }
        if other_set.contains(&toggled) {
            let (a_name, b_name) = if side_a {
                (chrom, toggled.as_str())
            } else {
                (toggled.as_str(), chrom)
            };
            bail!(
                "Contig naming mismatch between VCF records: A has '{a_name}' while B has '{b_name}'"
            );
        }
        own_set.insert(chrom.to_string());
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

fn find_sample(meta: &VcfMeta, label: &str, name: &str) -> Result<usize> {
    meta.samples
        .iter()
        .position(|s| s == name)
        .with_context(|| {
            format!(
                "Sample '{name}' not found in {label} (samples: {:?})",
                meta.samples
            )
        })
}

fn resolve_side_sample(
    meta: &VcfMeta,
    label: &str,
    flag: &str,
    explicit: Option<&str>,
) -> Result<(usize, String)> {
    match explicit {
        Some(name) => Ok((find_sample(meta, label, name)?, name.to_string())),
        None if meta.samples.len() == 1 => Ok((0, meta.samples[0].clone())),
        None => bail!(
            "VCF {label} has {} samples ({:?}); specify {flag} <NAME>",
            meta.samples.len(),
            meta.samples
        ),
    }
}

/// Resolve which sample index to compare in A and B.
pub fn resolve_sample_mode(
    a_meta: &VcfMeta,
    b_meta: &VcfMeta,
    sample: Option<&str>,
    sample_a: Option<&str>,
    sample_b: Option<&str>,
    allow_mixed: bool,
) -> Result<SampleMode> {
    let (na, nb) = (a_meta.samples.len(), b_meta.samples.len());
    if allow_mixed && (na == 0) != (nb == 0) {
        let (idx, name) = if na == 0 {
            resolve_side_sample(b_meta, "B", "--sample or --sample-b", sample.or(sample_b))?
        } else {
            resolve_side_sample(a_meta, "A", "--sample or --sample-a", sample.or(sample_a))?
        };
        let (a_idx, b_idx) = if na == 0 {
            (None, Some(idx))
        } else {
            (Some(idx), None)
        };
        return Ok(SampleMode::Mixed {
            a_idx,
            b_idx,
            sample_name: name,
        });
    }
    if let Some(name) = sample {
        return Ok(SampleMode::Samples {
            a_idx: find_sample(a_meta, "A", name)?,
            b_idx: find_sample(b_meta, "B", name)?,
            a_name: name.to_string(),
            b_name: name.to_string(),
        });
    }

    if sample_a.is_some() || sample_b.is_some() {
        let (a_idx, a_name) = resolve_side_sample(a_meta, "A", "--sample-a", sample_a)?;
        let (b_idx, b_name) = resolve_side_sample(b_meta, "B", "--sample-b", sample_b)?;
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
                "Sample count mismatch: A has {} sample(s) and B has {} sample(s). Both must have samples or both must be site-only (or pass --missing-gt vaf to compare a site-only VCF by VAF).",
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
                Ok(SampleMode::Samples {
                    a_idx: find_sample(a_meta, "A", name)?,
                    b_idx: find_sample(b_meta, "B", name)?,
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

/// Classify one sample's GT against the record's alleles: the single real ALT it carries and its
/// zygosity, or `None` when it carries no real ALT (`0/0`, `./.`, or placeholder ALTs only).
/// Errors when the sample carries more than one distinct real ALT (e.g. `1/2`).
fn classify_sample_gt(
    gt: &Genotype,
    alleles: &[&[u8]],
    multiallelic_err: &dyn Fn(Option<String>) -> anyhow::Error,
) -> Result<Option<(usize, GenotypeClass)>> {
    let ploidy = gt.len();
    let mut chosen_alt: Option<usize> = None;
    let mut alt_count = 0usize;
    let mut miss_count = 0usize;
    for a in gt.iter() {
        match *a {
            GenotypeAllele::Unphased(i) | GenotypeAllele::Phased(i) if i > 0 => {
                let idx = i as usize;
                let Some(alt) = alleles.get(idx) else {
                    continue;
                };
                if is_placeholder_alt(alt) {
                    continue;
                }
                if let Some(prev) = chosen_alt
                    && prev != idx
                {
                    return Err(multiallelic_err(Some(gt.to_string())));
                }
                chosen_alt = Some(idx);
                alt_count += 1;
            }
            GenotypeAllele::UnphasedMissing | GenotypeAllele::PhasedMissing => {
                miss_count += 1;
            }
            _ => {}
        }
    }
    let Some(alt_i) = chosen_alt else {
        return Ok(None);
    };
    let gt_class = match (ploidy, alt_count, miss_count) {
        (1, 1, _) => GenotypeClass::HaploidAlt,
        (2, 2, _) => GenotypeClass::HomAlt,
        (2, 1, 0) => GenotypeClass::Het,
        (2, 1, 1) => GenotypeClass::HalfCall,
        _ => GenotypeClass::Polyploid {
            alt_count: alt_count as u8,
            ploidy: ploidy as u8,
        },
    };
    Ok(Some((alt_i, gt_class)))
}

/// Whether every allele of `gt` is missing (`.`, `./.`, ...).
fn all_missing(gt: &Genotype) -> bool {
    !gt.is_empty()
        && gt.iter().all(|a| {
            matches!(
                a,
                GenotypeAllele::UnphasedMissing | GenotypeAllele::PhasedMissing
            )
        })
}

/// Spanning-deletion `*` and gVCF `<NON_REF>` / `<*>` ALTs, which are not real alleles here.
fn is_placeholder_alt(alt: &[u8]) -> bool {
    matches!(alt, b"*" | b"<NON_REF>" | b"<*>")
}
