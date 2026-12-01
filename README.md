# vcfcmp

Fast VCF/VCF.GZ/BCF comparison tool written in Rust using `rust-htslib`.

## Features

- **Format support:** Reads `.vcf`, `.vcf.gz`, and `.bcf` transparently via `rust-htslib`.
- **Genotype-aware comparison:** Compares genotypes (`0/1` vs `1/1`, phasing-agnostic) and reports GT mismatches as a dedicated column in the contingency table and as rows in `<prefix>.variants.tsv`. Supports single-sample, multi-sample (`--sample`, or `--sample-a` / `--sample-b` when sample names differ), and site-only VCFs.
- **FILTER / `PASS` stratification:** Distinguishes `PASS` vs. filtered variants (`A=PASS / B=Filt` and `A=Filt / B=PASS` reported separately in both the contingency table and `<prefix>.variants.tsv`). Missing FILTER (`.`) is treated as `PASS`.
- **Multiallelic handling:** A site-only record with more than one real ALT allele, or a sample call carrying more than one real ALT (e.g. `1/2`; spanning `*` and gVCF `<NON_REF>`/`<*>` ALTs are ignored), is an error because splitting a `1/2` call internally into two independent hets would silently lose that its alleles sit on different haplotypes. Non-carrier (`0/0`, `./.`) genotypes are skipped, single-ALT (`0/2`, `2/2`) calls at multiallelic sites in cohort VCFs are handled directly, and alleles are parsimoniously trimmed. Split `1/2` multiallelics beforehand, or pass `--normalize` to run `bcftools norm -m -any -f <fasta>` via a live uncompressed BCF pipe. Note that a split `1/2` call still becomes two independent het records, so compound-het calls are then compared allele by allele (a `1/2` vs `0/1` call can count one allele as a genotype-level TP).
- **Automatic local haplotype reconciliation (`--fasta`, required):** Nearby discordant variants are grouped into clusters and a joint left-to-right haplotype search (`src/haplotype.rs`, in the spirit of RTG `vcfeval`) finds the largest subsets of A and B variants that produce identical haplotypes. This equates alternate representations (2 SNPs vs. 1 MNV, SNP + indel vs. complex indel, compound-het `gt_mismatch`, and indels placed differently in a repeat; indels are clustered over the full range they can slide, so placements far apart in a long STR are still paired). Three passes run in order, each on what the previous left unmatched:
  1. genotype-aware PASS vs PASS → `hap_match` (genotype-level TP);
  2. allele-level PASS vs PASS (genotype ignored, like `vcfeval --squash-ploidy`) → `hap_gt_mismatch` (allele-level TP only);
  3. allele-level matching where one or both sides are filtered → `hap_a_pass_b_filt`, `hap_a_filt_b_pass`, `hap_shared_filt`.
  Each cluster is evaluated on the full haplotypes, not the bare reference: exact matches, and variants matched by an earlier pass, sit on both sides as context (applied wherever they fit). So an indel placed on either side of a shared SNP in a repeat is not called equivalent, while indels that only become equivalent once a shared SNP extends the repeat are. Matched rows are emitted in `<prefix>.variants.tsv` with their partners in `overlapping_other`, and the summary reports how many candidates sat in clusters that could not be evaluated.
- **Distance to reference homopolymer:** Computes `dist_to_homopolymer` on the fly from the required `--fasta` for every variant emitted in `<prefix>.variants.tsv` (using minimal edit coordinates so VCF anchor bases do not distort distances; `0` means overlapping or touching a canonical `A`/`C`/`G`/`T` homopolymer of length `>= --homopolymer-min-len`, default `5`), plus a homopolymer-distance breakdown table in `<prefix>.summary.md`.
- **Overlapping variant discovery:** For every unshared variant in `A`, lists all overlapping variants in `B` (and vice-versa), including variants that sit just across a `--region` boundary. Optional `--overlap-slop <bp>` widens the search window.
- **Region filtering & boundary distance:** `--region` accepts either a 0-based half-open BED file (`.bed` or `.bed.gz`; an existing file always wins) or 1-based inclusive region string(s) when containing `:` (e.g. `chr1:1000-2000,chr2:500-600`). Like `vcfeval --evaluation-regions`, matching runs on every variant that can share a haplotype cluster with an in-region variant, and the region is applied afterwards: a variant counts if it overlaps the region, and a haplotype match with any in-region member is counted whole (so an indel placed just across the bound in one VCF still pairs with the in-region copy in the other; the out-of-region partner is reported with `dist_to_region_bound` = `.`). Overlapping/bookended intervals are merged before reporting `dist_to_region_bound` (`0` if touching/crossing a boundary).
- **Embedded `vep-rs` annotation (`--vep` & `vcfcmp vep`):** Links [`natera-open-source/vep-rs`](https://github.com/natera-open-source/vep-rs) directly into the single `vcfcmp` binary via the `third_party/vep-rs` git submodule—no separate `vep` binary to build or discover on `PATH`. `--vep` annotates discordant variants in-process and populates `vep_impact`, `vep_consequence`, and `vep_symbol` in `<prefix>.variants.tsv` plus an `IMPACT` summary table in `<prefix>.summary.md`. `vcfcmp vep ...` exposes the full `vep-rs` CLI directly as a subcommand.

## Usage

```bash
vcfcmp snpindel \
  --prefix vcfcmp \
  --normalize \
  --fasta reference.fa \
  --region regions.bed \
  --vep \
  --vep-cfg "homo_sapiens GRCh37" \
  --vep-release 116 \
  a.vcf.gz \
  b.bcf
```

### Outputs

1. **Summary tables (`stdout` and `<prefix>.summary.md`)**, each stratified by `ALL`, `SNP`, `INDEL`, plus `MNV`/`OTHER` when present:
   - **Genotype-level metrics** (comparable to `vcfeval` default): `TP (A)`, `TP (B)`, `FN`, `FP`, `Recall`, `Precision`, `F1`. A TP needs matching alleles and genotype.
   - **Allele-level metrics** (comparable to `vcfeval --squash-ploidy`): the same columns, where `gt_mismatch` and `hap_gt_mismatch` also count as TP.
   - **Category breakdown**: `GT= (PASS)`, `GT Mismatch (PASS)`, `A-only (PASS)`, `B-only (PASS)`, `A=PASS / B=Filt`, `A=Filt / B=PASS`, `Both Filt`, `A-only (Filt)`, `B-only (Filt)`, `Jaccard`.
   - `TP (A)` and `TP (B)` follow `vcfeval` TP-baseline / TP-call accounting: they differ only when a haplotype match pairs N variants in A with M in B (e.g. 2 SNPs vs 1 MNV). Recall uses A's count and Precision B's. In the breakdown and the matrix such cells are shown as `a/b`.
   - Compact 2D `A × B` matrix (`PASS` / `Filtered` / `Absent`); rows count A's variants, columns count B's.
   - SNP Ti/Tv summary for `A PASS`, `B PASS`, `Shared PASS`, `A-only PASS`, and `B-only PASS`.
   - `Variants in TSV by Homopolymer Distance` breakdown (`0 bp`, `1-5 bp`, `6-20 bp`, `>20 bp`, plus `NA` when present).
   - When `--vep` is enabled, a `Variants in TSV by VEP IMPACT` breakdown (`HIGH`, `MODERATE`, `LOW`, `MODIFIER`, `OTHER/NA`).
2. **Discordant Variants (`<prefix>.variants.tsv`):**
   - Columns: `chrom`, `pos`, `ref`, `alt`, `var_type`, `category`, `a_filter`, `b_filter`, `a_gt`, `b_gt`, `a_dp`, `a_gq`, `b_dp`, `b_gq`, `overlapping_other`, `dist_to_homopolymer`, plus `dist_to_region_bound` (when `--region` is set) and `vep_impact`, `vep_consequence`, `vep_symbol` (when `--vep` is set).
   - By default emits all PASS-involved rows (`a_only_pass`, `b_only_pass`, `a_pass_b_filt`, `a_filt_b_pass`, `gt_mismatch`, and the `hap_*` equivalents other than `hap_shared_filt`). Pass `--include-filtered` to also include filtered-only and both-filtered rows.

## Design Choices & Semantics

- **Input ordering:** Inputs are streamed contig by contig, so each VCF must keep a contig's records together (sorted input satisfies this; unsorted-but-grouped is fine). Memory stays bounded to about one contig when A and B list contigs in the same order; otherwise B's out-of-order contigs are held until A reaches them.
- **Contig names:** Both VCFs (and `--region`) must use the same contig naming convention (e.g., both `chr1` or both `1`); mismatches fail fast with an error. Header contig lengths that differ from the FASTA produce a warning (likely a genome-build mismatch).
- **Reference access:** each contig's sequence is loaded into memory once while that contig is compared (about 250 MB for human chr1).
- **Coordinate conventions:** BED files use 0-based half-open `[start, end)`; CLI region strings (`chr1:start-end`) and VCF `POS` use 1-based coordinates.
- **Duplicate variants & alternate representations:** If a VCF contains duplicate `(chrom, pos, ref, alt)` entries (e.g. after normalization), `vcfcmp` keeps `PASS` over filtered (then highest `GQ`) and reports the count in the summary. If either VCF represents the same variant twice under different representations (e.g. a shifted indel in a repeat, an MNV alongside its constituent SNPs, or a complex indel alongside decomposed alleles), `vcfcmp` deduplicates the redundant representation against the reference FASTA so it is never counted as both a TP and an FP/FN, and reports the deduplicated count in the summary. Exactly two het calls of the same indel event (e.g. `CA>C 0/1` and a shifted `AA>A 0/1` in the same homopolymer) are merged into one hom-alt call, since that is the only diploid reading in which both are that event; other same-event combinations (hom + het, PASS + filtered) keep a single record. Placements are never merged when another variant of the same VCF breaks the repeat between them (e.g. a SNP inside the homopolymer), since on the haplotype they may then be different events.
- **VEP annotation strategy:** When `--vep` is enabled, `vcfcmp` runs the embedded `vep-rs` engine in-process (lazy per-chromosome cache loading, `--vcf --pick --symbol --no_stats --force_overwrite`) on discordant variants only. If multiple `CSQ` annotations remain, the highest `IMPACT` (`HIGH` > `MODERATE` > `LOW` > `MODIFIER`) is selected.

## Embedded `vep-rs` Submodule & Cache Setup

`vep-rs` is included as a git submodule at `third_party/vep-rs` and compiled directly into `vcfcmp`—no separate `vep` binary is required.

```bash
git clone --recursive <repo-url>
cd vcfcmp
cargo build --release
```

You can invoke the full embedded `vep-rs` CLI (including `filter` and `recode`) directly via:

```bash
vcfcmp vep --help
vcfcmp vep --version
```

VEP caches default to `$VEP_CACHE_DIR` or `~/.vep` (override with `--vep-cache-dir`). `vcfcmp` checks for a `vep-rs` JSON transcript cache (containing `info.json` and `transcripts/`) in three locations:
1. `<cache_dir>` directly
2. `<cache_dir>/json_cache/<species>/<release>_<assembly>`
3. `<cache_dir>/<species>/<release>_<assembly>`

(`hg19`/`hg38` aliases map to `GRCh37`/`GRCh38`; `_refseq` and `_merged` cache directories are not auto-discovered.)

## Building & Testing

```bash
cargo build --release
cargo test
```
