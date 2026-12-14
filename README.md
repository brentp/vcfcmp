# vcfcmp

`vcfcmp` compares SNPs and indels between two VCF/VCF.GZ/BCF files using genotype-aware matching and local haplotype reconciliation against a reference FASTA. It reports recall/precision metrics and writes a table of discordant variants annotated with overlapping calls, homopolymer distance, optional region-boundary distance, and optional VEP consequences.

## Build

```bash
git clone --recursive <repo-url>
cd vcfcmp
cargo build --release
```

## Run

```bash
vcfcmp snpindel \
  --fasta reference.fa \
  --region regions.bed \
  --prefix out \
  a.vcf.gz \
  b.bcf
```

- `a.vcf.gz` is treated as truth (`A`) and `b.bcf` as query (`B`) for Recall/Precision.
- Add `--normalize` if inputs contain multiallelic `1/2` calls (runs `bcftools norm -m -any -f <fasta>`).
- Use `--sample <name>` (or `--sample-a` / `--sample-b`) for multi-sample VCFs.
- VAF is auto-detected by default (`FORMAT/VAF` → `FORMAT/AF` → `FORMAT/AD` → `FORMAT/AO+RO/DP` → `INFO/VAF`, plus `INFO/AF` for site-only VCFs) and written as `a_vaf`/`b_vaf`; override with `--vaf`, `--vaf-a`, or `--vaf-b` (e.g., `--vaf-a INFO:AF --vaf-b FORMAT:AD`).
- For somatic callers (or any input without genotypes), pass `--missing-gt vaf`: records with no `FORMAT/GT` or an all-missing GT (`./.`) are kept, and wherever either side lacks a genotype (site-only included) calls match when their VAFs agree under the same bin + wiggle rules as `vcfcmp report` (`--vaf-bins`, `--vaf-wiggle-frac`, `--vaf-wiggle-max`); disagreeing VAFs are reported as `gt_mismatch` / `hap_gt_mismatch`. This also allows a site-only VCF vs a sample VCF. Calls genotyped on both sides are still compared by GT. Note that all VAFs at or above the last bin edge agree, so add higher edges (e.g. `--vaf-bins 0.05,0.1,0.2,0.4,0.6`) for finer checks.
- Add `--vep --vep-cfg "homo_sapiens GRCh38" --vep-release 116` to annotate discordant variants in-process with the embedded `vep-rs` engine (defaults to `$VEP_CACHE_DIR` or `~/.vep`, override with `--vep-cache-dir`). You can also invoke `vcfcmp vep --help` directly.
- Add `--echtvar gnomad.echtvar.zip` (repeatable) to annotate every emitted variant from an [echtvar](https://github.com/brentp/echtvar) archive: each field alias in the archive (e.g. `gnomad_af`, `dbsnp_rs`) becomes a `variants.tsv` column, `.` where the variant is absent. Matching is exact on position and alleles after trimming them to their shortest form (as `bcftools norm` does, e.g. `CTT>CT` is looked up as `CT>C`), so the archive must be normalized too; normalize the inputs the way the archive's source was (`--normalize`). Build an archive with `echtvar encode out.zip fields.json source.vcf.gz`.

### Aggregated VAF & Region Report

Aggregate one or more `snpindel` `*.variants.tsv` files into a self-contained interactive HTML report (`<prefix>.report.html`), tidy stratified TSV (`<prefix>.report.tsv`), and VAF-mismatch TSV (`<prefix>.vaf_mismatches.tsv`) partitioned by variant type (SNP / INDEL), VAF bins (with bin-edge wiggle `min(0.2, 0.25 * edge)` and separate VAF-mismatch tracking), and in/out of one or more named region sets:

```bash
vcfcmp report \
  --prefix benchmark \
  --vaf-bins 0.05,0.1,0.2 \
  --regions high_conf=high_conf.bed.gz \
  --regions col4:stratifications.bed.gz \
  sample1.variants.tsv sample2.variants.tsv
```

Use `--regions col4:<bed>` (or any `col<N>:`, `N >= 4`) to partition a multi-label BED file by its 4th-column label (fails fast if >50 distinct labels unless `--max-region-labels` is raised).

## Using the Output

`vcfcmp snpindel` writes two outputs (plus printing the summary to `stdout`):

1. **`<prefix>.summary.md` — overall concordance and error patterns**
   - Compare **Genotype-level** metrics (matching alleles + genotype) against **Allele-level** metrics (ignores genotype mismatches, like `vcfeval --squash-ploidy`) to see how much discordance is due to zygosity calls (`0/1` vs `1/1`).
   - Check the **`A × B` matrix** and category counts (`A=PASS / B=Filt`, `A=Filt / B=PASS`) to spot filter-threshold differences vs. true unique calls.
   - Review the **Homopolymer Distance** and **Ti/Tv** tables (and **VEP IMPACT** when `--vep` is set) to see whether discrepancies are driven by repeat artifacts or high-impact variants.

2. **`<prefix>.variants.tsv` — per-variant table (all evaluated calls + VAF)**
   - Includes `shared_pass` true positives alongside discordant and haplotype-reconciled rows (`hap_*`, linked by `hap_group`) with `a_vaf` and `b_vaf`. Filter by `category` (`a_only_pass`, `b_only_pass`, `gt_mismatch`, `a_pass_b_filt`, `a_filt_b_pass`, and `hap_*`) to isolate discrepancies, or pass `--include-filtered` to also include filtered-only and both-filtered variants.
   - Use `overlapping_other` (widen with `--overlap-slop`) to inspect nearby or differently represented calls in the other VCF, and `a_dp`/`a_gq`/`a_vaf`/`b_dp`/`b_gq`/`b_vaf` to check depth, genotype quality, and allele-fraction support.
   - Use `dist_to_homopolymer` (`0` = inside/touching a homopolymer) and `dist_to_region_bound` (when `--region` is set) to separate repeat/edge artifacts from clean calls, and `vep_impact` / `vep_consequence` / `vep_symbol` (when `--vep` is set) to prioritize high-impact differences.

3. **`--write-vcfs`: `rtg vcfeval`-style split VCFs**
   - `<prefix>/tp-baseline.vcf.gz` and `<prefix>/fn.vcf.gz` hold A's (baseline) records; `<prefix>/tp.vcf.gz` and `<prefix>/fp.vcf.gz` hold B's (calls); the directory is created if needed. Each is bgzipped and tabix-indexed, and its records and header are copied unchanged from its input (after splitting, with `--normalize`).
   - The rules follow vcfeval's defaults: only PASS records are evaluated and written. A match needs the same genotype, so a `gt_mismatch` puts A's record in `fn` and B's in `fp`. A PASS record whose partner is filtered is unmatched (`a_pass_b_filt` → `fn`, `a_filt_b_pass` → `fp`). Haplotype matches (`hap_match`) count as TP on both sides, even when N records in A match M in B.
   - The files hold exactly the PASS records the summary counts. That includes a record just outside `--region` when it belongs to a haplotype match with an in-region record, and only one copy of duplicate records with the same alleles.
   - Not written: non-carrier genotypes, other out-of-`--region` records, and the extra placements of one indel inside a single VCF that are merged during comparison.
   - Inputs are read a second time to write the files. Normalized inputs (`--normalize`), and inputs that can't be reopened such as pipes or `<(...)`, have their PASS records kept in a temporary BCF under `<prefix>/` during the run.
