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
- Add `--vep --vep-cfg "homo_sapiens GRCh38" --vep-release 116` to annotate discordant variants in-process with the embedded `vep-rs` engine (defaults to `$VEP_CACHE_DIR` or `~/.vep`, override with `--vep-cache-dir`). You can also invoke `vcfcmp vep --help` directly.

## Using the Output

`vcfcmp` writes two outputs (plus printing the summary to `stdout`):

1. **`<prefix>.summary.md` — overall concordance and error patterns**
   - Compare **Genotype-level** metrics (matching alleles + genotype) against **Allele-level** metrics (ignores genotype mismatches, like `vcfeval --squash-ploidy`) to see how much discordance is due to zygosity calls (`0/1` vs `1/1`).
   - Check the **`A × B` matrix** and category counts (`A=PASS / B=Filt`, `A=Filt / B=PASS`) to spot filter-threshold differences vs. true unique calls.
   - Review the **Homopolymer Distance** and **Ti/Tv** tables (and **VEP IMPACT** when `--vep` is set) to see whether discrepancies are driven by repeat artifacts or high-impact variants.

2. **`<prefix>.variants.tsv` — per-variant triage**
   - Filter by `category` (`a_only_pass`, `b_only_pass`, `gt_mismatch`, `a_pass_b_filt`, `a_filt_b_pass`, and `hap_*` haplotype matches) to isolate the discrepancies you care about. Pass `--include-filtered` to also include filtered-only and both-filtered variants.
   - Use `overlapping_other` (widen with `--overlap-slop`) to inspect nearby or differently represented calls in the other VCF, and `a_dp`/`a_gq`/`b_dp`/`b_gq` to check depth and genotype quality support.
   - Use `dist_to_homopolymer` (`0` = inside/touching a homopolymer) and `dist_to_region_bound` (when `--region` is set) to separate repeat/edge artifacts from clean calls, and `vep_impact` / `vep_consequence` / `vep_symbol` (when `--vep` is set) to prioritize high-impact differences.
