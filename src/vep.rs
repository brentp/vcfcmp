use std::collections::{HashMap, HashSet};
use std::env;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rust_htslib::bcf::{self, Read as BcfRead};
use tempfile::tempdir;
use tracing_subscriber::filter::filter_fn;
use tracing_subscriber::prelude::*;
use vep_cli::config::{self as vep_config, CliError, ParseFailure};
use vep_cli::runner::{Runner, Teardown};
use vep_cli::{args as vep_args, argv as vep_argv, status_colour, stderr as vep_stderr, warnings};

use crate::cli::VepSubcommandArgs;
use crate::compare::{DiscordantVariant, VepAnnotation};
use crate::variant::VariantKey;

#[derive(Debug, Clone)]
pub struct VepConfig {
    pub assembly: String,
    pub resolved_json_cache: PathBuf,
    pub fasta: PathBuf,
}

impl VepConfig {
    /// Parse `--vep-cfg` and fail fast if the VEP JSON transcript cache cannot be resolved.
    pub fn resolve(
        vep_cfg: &str,
        vep_release: u32,
        explicit_cache_dir: Option<&Path>,
        fasta: &Path,
    ) -> Result<Self> {
        let parts: Vec<&str> = vep_cfg.split_whitespace().collect();
        if parts.len() != 2 {
            bail!(
                "Invalid --vep-cfg '{vep_cfg}': expected \"<species> <assembly>\", e.g. \"homo_sapiens GRCh37\""
            );
        }
        let species = parts[0];
        let assembly = parts[1].to_string();
        let canonical_asm = match assembly.as_str() {
            "hg19" => "GRCh37",
            "hg38" => "GRCh38",
            other => other,
        };

        let cache_root = resolve_cache_dir(explicit_cache_dir)?;
        let release_assembly = format!("{vep_release}_{canonical_asm}");
        let candidates = [
            cache_root.clone(),
            cache_root
                .join("json_cache")
                .join(species)
                .join(&release_assembly),
            cache_root.join(species).join(&release_assembly),
        ];

        let found = candidates.iter().find(|dir| is_json_cache(dir)).cloned();
        let resolved_json_cache = match found {
            Some(dir) => dir,
            None => {
                let target = cache_root.join(species).join(&release_assembly);
                install_json_cache(species, canonical_asm, vep_release, &target).with_context(
                    || {
                        let checked: Vec<String> = candidates
                            .iter()
                            .map(|p| format!("  - {}", p.display()))
                            .collect();
                        format!(
                            "VEP JSON transcript cache not found for '{species} {assembly}' (release {vep_release}) \
                             and automatic installation failed. Checked:\n{}\n\
                             Pass --vep-cache-dir <DIR> or set $VEP_CACHE_DIR to use an existing cache.",
                            checked.join("\n")
                        )
                    },
                )?;
                target
            }
        };

        Ok(Self {
            assembly,
            resolved_json_cache,
            fasta: fasta.to_path_buf(),
        })
    }
}

fn is_json_cache(dir: &Path) -> bool {
    dir.join("info.json").is_file() && dir.join("transcripts").is_dir()
}

/// Find the `vep-cache-builder` executable: `$VEP_CACHE_BUILDER`, next to the running
/// `vcfcmp` binary, then `$PATH`.
fn find_cache_builder() -> Option<PathBuf> {
    if let Some(p) = env::var_os("VEP_CACHE_BUILDER").filter(|p| !p.is_empty()) {
        return Some(PathBuf::from(p));
    }
    let name = "vep-cache-builder";
    if let Ok(exe) = env::current_exe()
        && let Some(dir) = exe.parent()
    {
        let sibling = dir.join(name);
        if sibling.is_file() {
            return Some(sibling);
        }
    }
    env::var_os("PATH").and_then(|paths| {
        env::split_paths(&paths)
            .map(|d| d.join(name))
            .find(|p| p.is_file())
    })
}

/// Build a transcript-only JSON cache (GFF3 + protein FASTA downloaded from Ensembl) at
/// `target` by running `vep-cache-builder`. Builds into a sibling `.partial` directory and
/// renames it into place on success, so an interrupted build is never mistaken for a cache.
fn install_json_cache(species: &str, assembly: &str, release: u32, target: &Path) -> Result<()> {
    let builder = find_cache_builder().context(
        "vep-cache-builder not found (looked at $VEP_CACHE_BUILDER, next to vcfcmp, and $PATH). Build it with:\n  \
         cargo build --release --manifest-path third_party/vep-rs/Cargo.toml -p vep-cache-builder\n\
         then put third_party/vep-rs/target/release/vep-cache-builder on $PATH or set $VEP_CACHE_BUILDER",
    )?;

    let parent = target
        .parent()
        .context("cache target directory has no parent")?;
    std::fs::create_dir_all(parent)
        .with_context(|| format!("Failed to create {}", parent.display()))?;
    let mut partial = target.as_os_str().to_owned();
    partial.push(".partial");
    let partial = PathBuf::from(partial);

    eprintln!(
        "VEP cache for '{species} {assembly}' release {release} not found; building it at {} with {} \
         (downloads the Ensembl GFF3 and protein FASTA)...",
        target.display(),
        builder.display()
    );
    let status = std::process::Command::new(&builder)
        .arg("--species")
        .arg(species)
        .arg("--assembly")
        .arg(assembly)
        .arg("--release")
        .arg(release.to_string())
        .arg("--output-dir")
        .arg(&partial)
        // Without the core table dumps the builder needs the mitochondrion's codon table;
        // Ensembl vertebrates name it `MT` and use the vertebrate mitochondrial code (2).
        .arg("--codon-table")
        .arg("MT=2")
        .status()
        .with_context(|| format!("Failed to run {}", builder.display()))?;
    if !status.success() {
        bail!(
            "{} exited with {status}; partial output (reused by a retry) is in {}",
            builder.display(),
            partial.display()
        );
    }
    if !is_json_cache(&partial) {
        bail!(
            "{} finished but {} has no `info.json` and `transcripts/`",
            builder.display(),
            partial.display()
        );
    }
    std::fs::rename(&partial, target).with_context(|| {
        format!(
            "Failed to move {} to {}",
            partial.display(),
            target.display()
        )
    })?;
    eprintln!("VEP cache installed at {}", target.display());
    Ok(())
}

pub fn resolve_cache_dir(explicit: Option<&Path>) -> Result<PathBuf> {
    if let Some(dir) = explicit {
        return Ok(dir.to_path_buf());
    }
    if let Ok(env_dir) = env::var("VEP_CACHE_DIR")
        && !env_dir.trim().is_empty()
    {
        return Ok(PathBuf::from(env_dir));
    }
    if let Ok(home) = env::var("HOME") {
        return Ok(PathBuf::from(home).join(".vep"));
    }
    bail!("Could not determine VEP cache directory; specify --vep-cache-dir or set $VEP_CACHE_DIR");
}

/// Run the embedded `vep-rs` CLI directly as `vcfcmp vep <args...>`.
/// Mirrors `vep-cli`'s own `main.rs` entry point (including `filter`, `recode`, `--help`,
/// `--version`, `--config`, `vep.ini`, and `VEP_*` environment variables) with no external binary.
pub fn run_embedded_vep_cli(sub_args: &VepSubcommandArgs) -> Result<()> {
    vep_stderr::drop_refused_writes();

    let mut argv: Vec<OsString> = Vec::with_capacity(sub_args.args.len() + 1);
    argv.push(OsString::from("vep"));
    argv.extend(sub_args.args.iter().map(OsString::from));

    let code = run_vep_argv(argv);
    if code != 0 {
        std::process::exit(code);
    }
    Ok(())
}

fn run_vep_argv(argv: Vec<OsString>) -> i32 {
    if argv.len() < 2 {
        let mut command = vep_args::Args::command_with_error_table();
        if command.print_long_help().is_err() {
            return 1;
        }
        return 0;
    }
    if argv[1] == "filter" {
        return vep_cli::filter_cli::run(argv[2..].to_vec());
    }
    if argv[1] == "recode" {
        return vep_cli::recode_cli::run(argv[2..].to_vec());
    }

    let prepassed = match vep_argv::prepass_with_sources(argv, std::env::vars_os()) {
        Ok(prepassed) => prepassed,
        Err(error) => {
            vep_stderr::write(format_args!("{error}\n"));
            return 1;
        }
    };
    let parsed = match vep_config::parse_command_line(prepassed.argv) {
        Ok(parsed) => parsed.with_defined_off(
            prepassed
                .defined_off
                .iter()
                .map(|(flag, value)| (flag.as_str(), value.as_str())),
        ),
        Err(ParseFailure::Usage(error)) => error.exit(),
        Err(ParseFailure::Refused(error)) => {
            vep_stderr::write(format_args!("{error}\n"));
            return 1;
        }
        Err(failure) => {
            vep_stderr::write(format_args!("{failure}\n"));
            return 1;
        }
    };

    if let [_, .., last] = parsed.args.output_file.as_slice() {
        vep_stderr::write(format_args!(
            "WARNING: More than one output file command-line flag provided. Using the last value provided: '{last}' \n"
        ));
    }

    let status_level = if parsed.args.quiet {
        tracing::Level::ERROR
    } else if parsed.args.verbose {
        tracing::Level::DEBUG
    } else {
        tracing::Level::INFO
    };
    let quiet = parsed.args.quiet;
    let status = tracing_subscriber::fmt::layer()
        .with_ansi(status_colour::on_standard_error())
        .with_writer(|| vep_stderr::Stream)
        .with_filter(filter_fn(move |metadata| {
            *metadata.level() != tracing::Level::WARN && *metadata.level() <= status_level
        }));
    let warnings_layer = warnings::WarningLayer.with_filter(filter_fn(|metadata| {
        *metadata.level() == tracing::Level::WARN
    }));
    let _ = tracing_subscriber::registry()
        .with(status)
        .with(warnings_layer)
        .try_init();

    let warnings_target = warnings::target_for(&vep_config::warning_file_for_parsed(&parsed));
    warnings::global().configure(warnings_target, quiet, parsed.args.input_data.is_some());
    if vep_config::named_warning_file(&parsed.args).is_some() {
        warnings::global().test_file_before_first_record();
    }

    let config = match vep_config::Config::from_parsed(parsed) {
        Ok(config) => config,
        Err(error) => {
            vep_stderr::write(format_args!("{error}\n"));
            return 1;
        }
    };

    if config.resolved_config {
        let written =
            vep_cli::runner::write_resolved_config(&config, &mut std::io::stdout().lock());
        return vep_exit_status(written);
    }

    let _ = rayon::ThreadPoolBuilder::new()
        .thread_name(|i| format!("vep-parse-{i}"))
        .num_threads(config.parse_threads.unwrap_or(0))
        .build_global();

    if !quiet {
        vep_stderr::write(format_args!(
            "-------------------- -------------------- --------------------\n"
        ));
        vep_stderr::write(format_args!(
            "Ensembl VEP (Rust)   v{}.{}\n",
            vep_core::VEP_VERSION,
            vep_core::VEP_SUB_VERSION,
        ));
        vep_stderr::write(format_args!(
            "-------------------- -------------------- --------------------\n"
        ));
    }

    vep_exit_status(Runner::new(config).and_then(|runner| runner.run_with(Teardown::Release)))
}

fn vep_exit_status(result: anyhow::Result<()>) -> i32 {
    match result {
        Ok(()) => 0,
        Err(error) => {
            vep_stderr::write(format_args!("{}\n", CliError::from_run(&error)));
            1
        }
    }
}

/// Annotate discordant variants in-place using the embedded `vep-rs` engine.
/// Only discordant variants destined for `<prefix>.variants.tsv` are annotated, using
/// `--vcf --pick --symbol --no_stats --force_overwrite`.
pub fn annotate_discordant(
    variants: &mut [DiscordantVariant],
    cfg: &VepConfig,
    include_filtered: bool,
) -> Result<()> {
    let emit = |v: &DiscordantVariant| v.category.should_annotate_discordant(include_filtered);
    if !variants.iter().any(emit) {
        return Ok(());
    }

    let tmp = tempdir().context("Failed to create temporary directory for vep-rs")?;
    let in_vcf = tmp.path().join("discordant.vcf");
    let out_vcf = tmp.path().join("annotated.vcf");

    write_minimal_vcf(&in_vcf, variants, emit)?;

    let argv: Vec<String> = vec![
        "vep".to_string(),
        "-i".to_string(),
        in_vcf.to_string_lossy().into_owned(),
        "-o".to_string(),
        out_vcf.to_string_lossy().into_owned(),
        "--vcf".to_string(),
        "--pick".to_string(),
        "--symbol".to_string(),
        "--no_stats".to_string(),
        "--force_overwrite".to_string(),
        "--quiet".to_string(),
        "--assembly".to_string(),
        cfg.assembly.clone(),
        "--json_cache".to_string(),
        cfg.resolved_json_cache.to_string_lossy().into_owned(),
        "--fasta".to_string(),
        cfg.fasta.to_string_lossy().into_owned(),
    ];

    // Run embedded vep-rs engine directly in-process (lazy per-chromosome cache loading).
    let config = vep_config::Config::from_argv(argv)
        .map_err(|e| anyhow::anyhow!("Embedded vep-rs configuration error: {e}"))?;
    let runner = Runner::new(config)
        .context("Failed to initialize embedded vep-rs runner")?;
    runner
        .run_with(Teardown::Release)
        .context("Embedded vep-rs annotation failed")?;

    let annotations = parse_vep_vcf(&out_vcf)?;
    for v in variants.iter_mut().filter(|v| emit(v)) {
        let lookup = (v.chrom.to_string(), v.key.clone());
        if let Some(ann) = annotations.get(&lookup) {
            v.vep = Some(ann.clone());
        }
    }

    Ok(())
}

fn write_minimal_vcf(
    path: &Path,
    variants: &[DiscordantVariant],
    emit: impl Fn(&DiscordantVariant) -> bool,
) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("Failed to create temp VCF for VEP at {:?}", path))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "##fileformat=VCFv4.2")?;
    let mut seen_contigs = HashSet::new();
    for v in variants.iter().filter(|v| emit(v)) {
        if seen_contigs.insert(v.chrom.as_ref()) {
            writeln!(w, "##contig=<ID={}>", v.chrom)?;
        }
    }
    writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;

    let mut emitted: HashSet<(&str, &VariantKey)> = HashSet::new();
    for v in variants.iter().filter(|v| emit(v)) {
        if emitted.insert((v.chrom.as_ref(), &v.key)) {
            writeln!(
                w,
                "{}\t{}\t.\t{}\t{}\t.\tPASS\t.",
                v.chrom,
                v.key.pos_1based(),
                v.key.ref_allele,
                v.key.alt_allele
            )?;
        }
    }
    w.flush()?;
    Ok(())
}

fn parse_vep_vcf(path: &Path) -> Result<HashMap<(String, VariantKey), VepAnnotation>> {
    let mut reader = bcf::Reader::from_path(path)
        .with_context(|| format!("Failed to open vep-rs output VCF {:?}", path))?;
    let header = reader.header().clone();

    let csq_cols = parse_csq_format(&header)?;
    let mut out: HashMap<(String, VariantKey), VepAnnotation> = HashMap::new();
    let mut record = reader.empty_record();

    while let Some(res) = reader.read(&mut record) {
        res.context("Failed reading record from vep-rs output VCF")?;
        let Some(rid) = record.rid() else { continue };
        let chrom = String::from_utf8_lossy(header.rid2name(rid)?).into_owned();
        let pos = record.pos();
        if pos < 0 {
            continue;
        }
        let alleles = record.alleles();
        if alleles.len() < 2 {
            continue;
        }
        let key = VariantKey {
            pos: pos as u64,
            ref_allele: String::from_utf8_lossy(alleles[0]).to_ascii_uppercase(),
            alt_allele: String::from_utf8_lossy(alleles[1]).to_ascii_uppercase(),
        };

        let csq_entries = match record.info(b"CSQ").string() {
            Ok(Some(vals)) => vals,
            _ => continue,
        };

        let mut best: Option<(u8, VepAnnotation)> = None;
        fn csq_field<'a>(fields: &[&'a str], idx: Option<usize>) -> &'a str {
            idx.and_then(|i| fields.get(i)).copied().unwrap_or("")
        }
        let non_empty = |s: &str| if s.is_empty() { "." } else { s }.to_string();
        for raw in csq_entries.iter() {
            let s = String::from_utf8_lossy(raw);
            for item in s.split(',') {
                let fields: Vec<&str> = item.split('|').collect();
                let impact = csq_field(&fields, csq_cols.impact_idx);
                let rank = impact_rank(impact);
                if best.as_ref().is_none_or(|(best_rank, _)| rank > *best_rank) {
                    best = Some((
                        rank,
                        VepAnnotation {
                            impact: non_empty(impact),
                            consequence: non_empty(csq_field(&fields, csq_cols.consequence_idx)),
                            symbol: non_empty(csq_field(&fields, csq_cols.symbol_idx)),
                        },
                    ));
                }
            }
        }

        if let Some((_, ann)) = best {
            out.insert((chrom, key), ann);
        }
    }

    Ok(out)
}

#[derive(Debug)]
struct CsqColumns {
    consequence_idx: Option<usize>,
    impact_idx: Option<usize>,
    symbol_idx: Option<usize>,
}

fn parse_csq_format(header: &bcf::header::HeaderView) -> Result<CsqColumns> {
    for rec in header.header_records() {
        if let bcf::HeaderRecord::Info { values, .. } = rec
            && values.get("ID").map(String::as_str) == Some("CSQ")
            && let Some(desc) = values.get("Description")
            && let Some((_, fmt_part)) = desc.split_once("Format:")
        {
            let cleaned = fmt_part.trim().trim_matches('"').trim();
            let cols: Vec<&str> = cleaned.split('|').map(str::trim).collect();
            let consequence_idx = cols.iter().position(|c| *c == "Consequence");
            let impact_idx = cols.iter().position(|c| *c == "IMPACT");
            let symbol_idx = cols.iter().position(|c| *c == "SYMBOL");
            return Ok(CsqColumns {
                consequence_idx,
                impact_idx,
                symbol_idx,
            });
        }
    }
    // Fallback to standard VEP CSQ layout: Allele|Consequence|IMPACT|SYMBOL|...
    Ok(CsqColumns {
        consequence_idx: Some(1),
        impact_idx: Some(2),
        symbol_idx: Some(3),
    })
}

fn impact_rank(impact: &str) -> u8 {
    match impact {
        "HIGH" => 4,
        "MODERATE" => 3,
        "LOW" => 2,
        "MODIFIER" => 1,
        _ => 0,
    }
}
