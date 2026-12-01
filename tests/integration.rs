use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::Command as StdCommand;

use assert_cmd::Command;
use flate2::Compression;
use flate2::write::GzEncoder;
use predicates::prelude::*;
use tempfile::tempdir;

fn write_file(path: &Path, content: &str) {
    fs::write(path, content).expect("write test fixture");
}

type ContigSpec<'a> = (&'a str, usize, &'a [(usize, &'a str)]);

/// Build a repeating `ACGT...` FASTA sequence of length `len` (no homopolymers) with optional
/// 1-based `(pos_1based, bases)` patches so VCF REF alleles match the FASTA.
fn write_fasta_with_patches(path: &Path, contigs: &[ContigSpec<'_>]) {
    let mut out = String::new();
    for (name, len, patches) in contigs {
        let mut seq: Vec<u8> = b"ACGT".iter().copied().cycle().take(*len).collect();
        for &(pos_1, bases) in *patches {
            let start = pos_1 - 1;
            seq[start..start + bases.len()].copy_from_slice(bases.as_bytes());
        }
        out.push('>');
        out.push_str(name);
        out.push('\n');
        out.push_str(std::str::from_utf8(&seq).unwrap());
        out.push('\n');
    }
    write_file(path, &out);
}

fn parse_tsv(path: &Path) -> (Vec<String>, Vec<HashMap<String, String>>) {
    let text = fs::read_to_string(path).expect("read tsv");
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()
        .expect("tsv header")
        .split('\t')
        .map(ToString::to_string)
        .collect();
    let mut rows = Vec::new();
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), header.len(), "column mismatch on line: {line}");
        let mut map = HashMap::new();
        for (k, v) in header.iter().zip(cols.iter()) {
            map.insert(k.clone(), (*v).to_string());
        }
        rows.push(map);
    }
    (header, rows)
}

#[test]
fn test_snpindel_core_gt_filter_overlaps_and_decomposition() {
    let dir = tempdir().unwrap();
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    let prefix = dir.path().join("out");

    // Variants tested:
    // 1. chr1:10 A>G: PASS 0/1 in A, PASS 0|1 in B -> SharedPass (phasing-agnostic)
    // 2. chr1:20 C>T: . (missing FILTER=PASS) 0/1 in A, PASS 1/1 in B -> GtMismatch
    // 3. chr1:30 G>A: PASS 0/1 in A, LowQual 0/1 in B -> APassBFilt
    // 4. chr1:40 T>C: LowQual 1/1 in A, PASS 1/1 in B -> AFiltBPass
    // 5. chr1:50 A>T: LowQual 0/1 in A, LowQual 0/1 in B -> SharedFilt (omitted from TSV by default)
    // 6. chr1:60 ATG>A (DEL spanning 60..62) PASS 0/1 in A only; B has overlapping SNP chr1:61 T>C PASS 0/1 -> AOnlyPass + BOnlyPass, each listing the other!
    // 7. chr1:80 two biallelic het deletions in A (80:ATG>A 0/1 and 80:AT>A 0/1, as `bcftools norm -m -any`
    //    would split a 1/2 record); B has the same two records -> both SharedPass!
    // 8. chr1:90 C>G 0/0 in A, absent in B -> ignored (non-carrier)
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr1\t20\t.\tC\tT\t50\t.\t.\tGT:DP:GQ\t0/1:25:80
chr1\t30\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:60
chr1\t40\t.\tT\tC\t50\tLowQual\t.\tGT:DP:GQ\t1/1:15:40
chr1\t50\t.\tA\tT\t50\tLowQual\t.\tGT:DP:GQ\t0/1:10:20
chr1\t60\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:35:90
chr1\t80\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:40:99
chr1\t80\t.\tAT\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:40:99
chr1\t90\t.\tC\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99
",
    );

    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0|1:28:95
chr1\t20\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t1/1:26:85
chr1\t30\t.\tG\tA\t50\tLowQual\t.\tGT:DP:GQ\t0/1:18:30
chr1\t40\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1/1:22:75
chr1\t50\t.\tA\tT\t50\tLowQual\t.\tGT:DP:GQ\t0/1:12:25
chr1\t61\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:33:88
chr1\t80\t.\tATG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:38:99
chr1\t80\t.\tAT\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:39:99
",
    );

    let fa = dir.path().join("ref.fa");
    write_fasta_with_patches(
        &fa,
        &[(
            "chr1",
            120,
            &[
                (10, "A"),
                (20, "C"),
                (30, "G"),
                (40, "T"),
                (50, "A"),
                (60, "ATG"),
                (80, "ATG"),
                (90, "C"),
            ],
        )],
    );

    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("| ALL | 3 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 |"))
        .stdout(predicate::str::contains("| SNP | 1 | 1 | 0 | 1 | 1 | 1 | 1 | 0 | 0 |"))
        .stdout(predicate::str::contains("| INDEL | 2 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |"));

    let summary_md = fs::read_to_string(dir.path().join("out.summary.md")).unwrap();
    assert!(summary_md.contains("GT Mismatch (PASS)"));
    assert!(summary_md.contains("| ALL | 3 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 |"));

    let (header, rows) = parse_tsv(&dir.path().join("out.variants.tsv"));
    assert!(header.contains(&"dist_to_homopolymer".to_string()));
    assert!(!header.contains(&"dist_to_region_bound".to_string()));
    assert!(!header.contains(&"vep_impact".to_string()));
    // 5 discordant rows: pos 20 (gt_mismatch), 30 (a_pass_b_filt), 40 (a_filt_b_pass), 60 (a_only_pass), 61 (b_only_pass)
    assert_eq!(rows.len(), 5);

    let by_pos = |p: &str| rows.iter().find(|r| r["pos"] == p).expect("row by pos");

    assert_eq!(by_pos("20")["category"], "gt_mismatch");
    assert_eq!(by_pos("20")["a_gt"], "0/1");
    assert_eq!(by_pos("20")["b_gt"], "1/1");

    assert_eq!(by_pos("30")["category"], "a_pass_b_filt");
    assert_eq!(by_pos("30")["a_filter"], "PASS");
    assert_eq!(by_pos("30")["b_filter"], "LowQual");

    assert_eq!(by_pos("40")["category"], "a_filt_b_pass");
    assert_eq!(by_pos("40")["a_filter"], "LowQual");
    assert_eq!(by_pos("40")["b_filter"], "PASS");

    assert_eq!(by_pos("60")["category"], "a_only_pass");
    assert_eq!(by_pos("60")["overlapping_other"], "61:T>C:PASS:0/1");

    assert_eq!(by_pos("61")["category"], "b_only_pass");
    assert_eq!(by_pos("61")["overlapping_other"], "60:ATG>A:PASS:0/1");
}

#[test]
fn test_bcf_vcfgz_and_normalize_with_fasta() {
    let dir = tempdir().unwrap();

    // Create a 100bp reference FASTA with a homopolymer run of A's at positions 11..20 (1-based)
    // Position 1..10:  CCCCCCCCCC
    // Position 11..20: AAAAAAAAAA
    // Position 21..40: GGGGGGGGGGGGGGGGGGGG
    let fa_path = dir.path().join("ref.fa");
    write_file(&fa_path, ">chr1\nCCCCCCCCCCAAAAAAAAAAGGGGGGGGGGGGGGGGGGGG\n");

    let a_plain = dir.path().join("a.vcf");
    let b_plain = dir.path().join("b.vcf");

    // Same 1bp A deletion represented left-aligned in A (pos 10: CA>C) and right-aligned in B (pos 19: AA>A).
    // Without --normalize they disagree; WITH --normalize --fasta they match!
    write_file(
        &a_plain,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=40>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_plain,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=40>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1
",
    );

    // Convert A to .vcf.gz and B to .bcf using bcftools to verify all three formats work.
    let a_gz = dir.path().join("a.vcf.gz");
    let b_bcf = dir.path().join("b.bcf");
    assert!(
        StdCommand::new("bcftools")
            .args(["view", "-Oz", "-o", a_gz.to_str().unwrap(), a_plain.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        StdCommand::new("bcftools")
            .args(["view", "-Ob", "-o", b_bcf.to_str().unwrap(), b_plain.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    // Without --normalize: haplotype reconciliation still matches them as `hap_match` (emitted in TSV,
    // both inside the AAAAAAAAAA homopolymer -> dist_to_homopolymer == 0).
    let p_raw = dir.path().join("raw");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p_raw.to_str().unwrap(),
            "--fasta",
            fa_path.to_str().unwrap(),
            a_gz.to_str().unwrap(),
            b_bcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("| INDEL | 1 | 0 | 0 | 0 |"));

    let (_, raw_rows) = parse_tsv(&dir.path().join("raw.variants.tsv"));
    assert_eq!(raw_rows.len(), 2);
    for r in &raw_rows {
        assert_eq!(r["category"], "hap_match");
        assert_eq!(r["dist_to_homopolymer"], "0");
    }

    // With --normalize --fasta: bcftools norm left-aligns both to the exact same key -> shared_pass (0 TSV rows)!
    let p_norm = dir.path().join("norm");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p_norm.to_str().unwrap(),
            "--normalize",
            "--fasta",
            fa_path.to_str().unwrap(),
            a_gz.to_str().unwrap(),
            b_bcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("| INDEL | 1 | 0 | 0 | 0 |"));

    let (_, rows) = parse_tsv(&dir.path().join("norm.variants.tsv"));
    assert_eq!(rows.len(), 0);
}

#[test]
fn test_region_bed_gz_and_string_with_boundary_overlaps() {
    let dir = tempdir().unwrap();
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");

    // Region will be 0-based [100, 200) (i.e. 1-based 101..=200).
    // - chr1:50 A>G in A -> outside region (filtered out)
    // - chr1:101 C>T in A (0-based [100, 101)) -> on left bound -> dist = 0
    // - chr1:115 G>A in A (0-based [114, 115)) -> dist = min(14, 85) = 14
    // - chr1:199 ATG>A in A (0-based [198, 201)) -> crosses right bound 200 -> dist = 0;
    //   AND B has a SNP at chr1:201 G>C (0-based [200, 201)), which is OUTSIDE the region
    //   but overlaps A's deletion [198, 201)! Must still be reported in overlapping_other!
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=500>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
chr1\t101\t.\tC\tT\t50\tPASS\t.\tGT\t0/1
chr1\t115\t.\tG\tA\t50\tPASS\t.\tGT\t0/1
chr1\t199\t.\tATG\tA\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=500>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t201\t.\tG\tC\t50\tPASS\t.\tGT\t0/1
",
    );

    let fa = dir.path().join("ref.fa");
    write_fasta_with_patches(
        &fa,
        &[(
            "chr1",
            300,
            &[(50, "A"), (101, "C"), (115, "G"), (199, "ATG")],
        )],
    );

    // 1) Test gzipped BED (0-based half-open [100, 200) split across two bookended intervals)
    let bed_gz = dir.path().join("regions.bed.gz");
    {
        let f = File::create(&bed_gz).unwrap();
        let mut enc = GzEncoder::new(f, Compression::default());
        writeln!(enc, "chr1\t100\t150").unwrap();
        writeln!(enc, "chr1\t150\t200").unwrap();
        enc.finish().unwrap();
    }

    let p_bed = dir.path().join("bed_out");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p_bed.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--region",
            bed_gz.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success();

    let (header, rows) = parse_tsv(&dir.path().join("bed_out.variants.tsv"));
    assert!(header.contains(&"dist_to_region_bound".to_string()));
    assert!(header.contains(&"dist_to_homopolymer".to_string()));
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0]["pos"], "101");
    assert_eq!(rows[0]["dist_to_region_bound"], "0");
    assert_eq!(rows[1]["pos"], "115");
    assert_eq!(rows[1]["dist_to_region_bound"], "14");
    assert_eq!(rows[2]["pos"], "199");
    assert_eq!(rows[2]["dist_to_region_bound"], "0");
    assert_eq!(rows[2]["overlapping_other"], "201:G>C:PASS:0/1");

    // 2) Test 1-based region string with ":" -> identical results!
    let p_str = dir.path().join("str_out");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p_str.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--region",
            "chr1:101-200",
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success();

    let (_, rows2) = parse_tsv(&dir.path().join("str_out.variants.tsv"));
    assert_eq!(rows, rows2);
}

#[test]
fn test_error_conditions() {
    let dir = tempdir().unwrap();
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");

    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\t.\tA\tG\t50\tPASS\t.
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t10\t.\tA\tG\t50\tPASS\t.
",
    );

    let fa = dir.path().join("ref.fa");
    write_fasta_with_patches(&fa, &[("chr1", 100, &[(10, "A")])]);

    // 1) Missing --fasta must error via clap
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args(["snpindel", a_vcf.to_str().unwrap(), a_vcf.to_str().unwrap()])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--fasta"));

    // 2) Mismatched contigs (`chr1` vs `1`) must error
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains("share no contigs"));

    // 3) Invalid --homopolymer-min-len (< 2) must error via clap
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--fasta",
            fa.to_str().unwrap(),
            "--homopolymer-min-len",
            "1",
            a_vcf.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--homopolymer-min-len"));

    // 4) --vep without --vep-cfg / --vep-release must error via clap
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--fasta",
            fa.to_str().unwrap(),
            "--vep",
            a_vcf.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--vep-cfg"));

    // 5) Site-only VCFs (0 samples) work cleanly without panicking
    let prefix = dir.path().join("site_only");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("site-only"))
        .stdout(predicate::str::contains("| SNP | 1 | 0 | 0 | 0 |"));
}

#[test]
fn test_nested_prefix_and_sample_a_sample_b() {
    let dir = tempdir().unwrap();
    let a_vcf = dir.path().join("a_multi.vcf");
    let b_vcf = dir.path().join("b_multi.vcf");

    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_A1\tS_A2
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0
chr1\t20\t.\tC\tT\t50\tPASS\t.\tGT\t1/1\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_B1\tS_B2
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/1
chr1\t20\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1
",
    );

    let fa = dir.path().join("ref.fa");
    write_fasta_with_patches(&fa, &[("chr1", 100, &[(10, "A"), (20, "C")])]);

    // Nested prefix directories that do not exist yet must be created automatically.
    let nested_prefix = dir.path().join("nested/run1/cmp");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            nested_prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--sample-a",
            "S_A1",
            "--sample-b",
            "S_B2",
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("A=`S_A1`, B=`S_B2`"))
        // pos 10: 0/1 vs 0/1 (SharedPass), pos 20: 1/1 vs 0/1 (GtMismatch)
        .stdout(predicate::str::contains("| SNP | 1 | 1 | 0 | 0 |"));

    assert!(dir.path().join("nested/run1/cmp.summary.md").is_file());
    let (_, rows) = parse_tsv(&dir.path().join("nested/run1/cmp.variants.tsv"));
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["pos"], "20");
    assert_eq!(rows[0]["category"], "gt_mismatch");
}

#[test]
fn test_real_vep_rs_embedded_end_to_end() {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let golden_dir = manifest_dir.join("third_party/vep-rs/tests/golden/116/GRCh37-hgvs");
    let golden_cache = golden_dir.join("json_cache");
    let golden_fasta = golden_dir.join("reference.fa.gz");
    assert!(
        golden_cache.join("info.json").is_file(),
        "expected vep-rs submodule golden cache at {:?}",
        golden_cache
    );
    assert!(
        golden_fasta.is_file(),
        "expected vep-rs submodule golden FASTA at {:?}",
        golden_fasta
    );

    let dir = tempdir().unwrap();
    let a_vcf = dir.path().join("a_grch37.vcf");
    let b_vcf = dir.path().join("b_grch37.vcf");

    // Real chr21 GRCh37 variants taken from third_party/vep-rs/tests/golden/116/GRCh37-hgvs/variants.vcf
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=21,length=48129895>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
21\t10906906\t.\tT\tC\t50\tPASS\t.\tGT\t0/1
21\t10910400\t.\tCTA\tC\t50\tPASS\t.\tGT\t0/1
21\t10970008\t.\tC\tT\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=21,length=48129895>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
21\t10906906\t.\tT\tC\t50\tPASS\t.\tGT\t0/1
21\t10970008\t.\tC\tT\t50\tPASS\t.\tGT\t1/1
",
    );

    // Runs completely in-process via embedded vep-cli (no external vep binary needed)
    let prefix = dir.path().join("real_vep/out");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            golden_fasta.to_str().unwrap(),
            "--vep",
            "--vep-cfg",
            "homo_sapiens GRCh37",
            "--vep-release",
            "116",
            "--vep-cache-dir",
            golden_cache.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("## Variants in TSV by VEP IMPACT"))
        .stdout(predicate::str::contains("## Variants in TSV by Homopolymer Distance"))
        .stdout(predicate::str::contains("| ALL | 1 | 1 | 1 | 0 |"));

    let (_, rows) = parse_tsv(&dir.path().join("real_vep/out.variants.tsv"));
    assert_eq!(rows.len(), 2);
    for r in &rows {
        assert_ne!(r["vep_impact"], ".", "expected real VEP impact for {r:?}");
        assert_ne!(r["vep_consequence"], ".", "expected real VEP consequence for {r:?}");
        assert_ne!(r["vep_symbol"], ".", "expected real VEP gene symbol for {r:?}");
        assert!(
            r["dist_to_homopolymer"].parse::<u64>().is_ok(),
            "expected numeric dist_to_homopolymer on real GRCh37 chr21 for {r:?}"
        );
    }

    // Verify embedded `vcfcmp vep --version` and `vcfcmp vep --help` with zero external binary
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args(["vep", "--version"])
        .assert()
        .success()
        .stdout(predicate::str::contains("vep 1.0.0"));

    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args(["vep", "--help"])
        .assert()
        .success()
        .stdout(predicate::str::contains("--json_cache"));
}

#[test]
fn test_haplotype_reconciliation_automatic_with_fasta() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based positions:
    //  1..10:  CCCCCCCCCC
    // 11..20:  AAAAAAAAAA   (homopolymer for shifted indel)
    // 21..30:  ACGTACGTAC   (2 SNPs at 22,23 == MNV at 22 + nearby FP SNP at 29)
    // 31..100: TTTTTTTTTT... (gap > 50bp)
    // 101..110: ACGTACGTAC  (compound gt_mismatch at 101+102 vs 101+101:AC>GT)
    // 181..190: ACGTACGTAC  (isolated true gt_mismatch at 181 that must NOT match)
    let mut seq = String::new();
    seq.push_str("CCCCCCCCCC");
    seq.push_str("AAAAAAAAAA");
    seq.push_str("ACGTACGTAC");
    seq.push_str(&"T".repeat(70));
    seq.push_str("ACGTACGTAC");
    seq.push_str(&"G".repeat(70));
    seq.push_str("ACGTACGTAC");
    write_file(&fa, &format!(">chr1\n{seq}\n"));

    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT\t0/1
chr1\t22\t.\tC\tT\t50\tPASS\t.\tGT\t0/1
chr1\t23\t.\tG\tA\t50\tPASS\t.\tGT\t0/1
chr1\t29\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
chr1\t101\t.\tA\tG\t50\tPASS\t.\tGT\t1/1
chr1\t102\t.\tC\tT\t50\tPASS\t.\tGT\t0/1
chr1\t181\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1
chr1\t22\t.\tCG\tTA\t50\tPASS\t.\tGT\t0/1
chr1\t101\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
chr1\t101\t.\tAC\tGT\t50\tPASS\t.\tGT\t0/1
chr1\t181\t.\tA\tG\t50\tPASS\t.\tGT\t1/1
",
    );

    // Passing ONLY --fasta (no --normalize, no extra haplotype flags) triggers Tier-2 reconciliation!
    // Expected after reconciliation:
    // - Cluster 1 (pos 10..29): A(10:CA>C, 22:C>T, 23:G>A) == B(19:AA>A, 22:CG>TA) -> 3 A TP; A(29:A>G) stays a_only_pass!
    // - Cluster 2 (pos 101..102): A(101:A>G 1/1, 102:C>T 0/1) == B(101:A>G 0/1, 101:AC>GT 0/1) -> 2 A TP!
    // - Cluster 3 (pos 181): isolated gt_mismatch (0/1 vs 1/1) -> stays gt_mismatch!
    // Totals in ALL:
    //   TP (A) = 5 (3 from cluster 1 + 2 from cluster 2)
    //   TP (B) = 4 (2 from cluster 1 + 2 from cluster 2)
    //   GT Mismatch = 1, A-only (PASS) = 1, B-only (PASS) = 0
    // Per type:
    //   SNP:   TP (A) = 4 (22, 23, 101, 102), TP (B) = 1 (101)
    //   INDEL: TP (A) = 1 (10:CA>C),          TP (B) = 1 (19:AA>A)
    //   MNV:   TP (A) = 0,                    TP (B) = 2 (22:CG>TA, 101:AC>GT)
    let prefix = dir.path().join("hap_out");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains("Haplotype reconciliation:"))
        .stdout(predicate::str::contains("| ALL | 5/4 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |"))
        .stdout(predicate::str::contains("| SNP | 4/1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |"))
        .stdout(predicate::str::contains("| INDEL | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |"))
        .stdout(predicate::str::contains("| MNV | 0/2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |"));

    // Verify `.variants.tsv` includes the `hap_match` rows along with the remaining discordant rows!
    let (_, rows) = parse_tsv(&dir.path().join("hap_out.variants.tsv"));
    let hap_rows: Vec<_> = rows.iter().filter(|r| r["category"] == "hap_match").collect();
    let a_only_rows: Vec<_> = rows.iter().filter(|r| r["category"] == "a_only_pass").collect();
    let gt_rows: Vec<_> = rows.iter().filter(|r| r["category"] == "gt_mismatch").collect();

    // Cluster 1: 3 A + 2 B = 5 rows; Cluster 2: 1 shared (101:A>G) + 1 A (102:C>T) + 1 B (101:AC>GT) = 3 rows -> 8 hap_match rows
    assert_eq!(hap_rows.len(), 8);
    assert_eq!(a_only_rows.len(), 1);
    assert_eq!(a_only_rows[0]["pos"], "29");
    assert_eq!(gt_rows.len(), 1);
    assert_eq!(gt_rows[0]["pos"], "181");

    // Check that 22:C>T lists its matched partner 22:CG>TA in overlapping_other
    let snp22 = hap_rows
        .iter()
        .find(|r| r["pos"] == "22" && r["ref"] == "C" && r["alt"] == "T")
        .expect("22:C>T hap_match row");
    assert!(snp22["overlapping_other"].contains("22:CG>TA:PASS:0/1"));
}

#[test]
fn test_haplotype_tp_call_precision_and_missing_contig_and_ref_mismatch() {
    let dir = tempdir().unwrap();

    // 1) A = 1 MNV, B = 2 SNPs + 1 FP SNP -> Precision must be 2/3 (0.6667), Recall 1/1 (1.0000),
    //    B = PASS Col Total = 3, SNP row shows TP (B) = 2 (not all zeros!).
    let fa = dir.path().join("ref.fa");
    write_file(&fa, ">chr1\nACGTACGTACGTACGTACGT\n");
    let a_vcf = dir.path().join("a_mnv.vcf");
    let b_vcf = dir.path().join("b_snps.vcf");
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t2\t.\tCG\tTA\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t2\t.\tC\tT\t50\tPASS\t.\tGT\t0/1
chr1\t3\t.\tG\tA\t50\tPASS\t.\tGT\t0/1
chr1\t15\t.\tG\tC\t50\tPASS\t.\tGT\t0/1
",
    );

    let p1 = dir.path().join("tp_call");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p1.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        // Genotype-level metrics: | Type | TP (A) | TP (B) | FN | FP | Recall | Precision | F1 |
        .stdout(predicate::str::contains(
            "| ALL | 1 | 2 | 0 | 1 | 1.0000 | 0.6667 | 0.8000 |",
        ))
        .stdout(predicate::str::contains(
            "| SNP | 0 | 2 | 0 | 1 | NA | 0.6667 | NA |",
        ))
        .stdout(predicate::str::contains(
            "| MNV | 1 | 0 | 0 | 0 | 1.0000 | NA | NA |",
        ))
        // Category breakdown (A/B pairs where N-to-M haplotype matches differ), ending in Jaccard.
        .stdout(predicate::str::contains(
            "| ALL | 1/2 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.6000 |",
        ))
        .stdout(predicate::str::contains(
            "| SNP | 0/2 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.5000 |",
        ))
        .stdout(predicate::str::contains(
            "| MNV | 1/0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.0000 |",
        ))
        .stdout(predicate::str::contains("| **Col Total** | 3 | 0 | 0 |"));

    // 2) Missing contig in FASTA (VCF on chr1, FASTA only has chrX) must not crash/UB!
    let fa_chrx = dir.path().join("chrx.fa");
    write_file(&fa_chrx, ">chrX\nACGTACGTACGTACGTACGT\n");
    let p2 = dir.path().join("missing_ctg");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p2.to_str().unwrap(),
            "--fasta",
            fa_chrx.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains("contig 'chr1' not found in FASTA"))
        .stdout(predicate::str::contains("1 contig(s) absent from FASTA (chr1)"));

    // 3) REF/FASTA mismatch surfaces a clear warning and summary count (not silent!)
    let fa_wrong = dir.path().join("wrong_ref.fa");
    write_file(&fa_wrong, ">chr1\nTTTTTTTTTTTTTTTTTTTT\n");
    let p3 = dir.path().join("wrong_ref");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p3.to_str().unwrap(),
            "--fasta",
            fa_wrong.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "4 VCF record(s) (A=1, B=3) had a REF allele that did not match the FASTA",
        ))
        .stdout(predicate::str::contains("REF/FASTA mismatches:** A=1, B=3 record(s)"))
        .stdout(predicate::str::contains("(1 cluster(s) with REF/FASTA mismatch)"));
}

#[test]
fn test_missing_gt_streaming_order_vep_fail_fast_and_bcftools_stderr() {
    let dir = tempdir().unwrap();

    // 1) Record lacking FORMAT/GT in sample mode + differing contig order (A: chr1, chr2; B: chr2, chr1, chr3)
    let a_vcf = dir.path().join("a_nogt.vcf");
    let b_vcf = dir.path().join("b_reordered.vcf");
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##contig=<ID=chr3,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30
chr1\t20\t.\tC\t<DEL>\t50\tPASS\t.\tDP\t25
chr2\t50\t.\tG\tT\t50\tPASS\t.\tGT:DP\t1/1:40
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##contig=<ID=chr3,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr2\t50\t.\tG\tT\t50\tPASS\t.\tGT:DP\t1/1:42
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:28
chr3\t75\t.\tT\tC\t50\tPASS\t.\tGT:DP\t0/1:20
",
    );

    let fa_stream = dir.path().join("stream.fa");
    write_fasta_with_patches(
        &fa_stream,
        &[
            ("chr1", 100, &[(10, "A"), (20, "C")]),
            ("chr2", 100, &[(50, "G")]),
            ("chr3", 100, &[(75, "T")]),
        ],
    );

    let p1 = dir.path().join("stream_nogt");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p1.to_str().unwrap(),
            "--fasta",
            fa_stream.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains("skipped records without FORMAT/GT (A=1, B=0)"))
        .stdout(predicate::str::contains("Skipped records without FORMAT/GT:** A=1, B=0"))
        // chr1:10 and chr2:50 match (TP=2), chr3:75 is B-only (1)
        .stdout(predicate::str::contains("| ALL | 2 | 0 | 0 | 1 |"));

    // 2) Fail-fast VEP cache check runs BEFORE opening nonexistent input VCFs
    let missing_cache = dir.path().join("no_such_cache");
    let nonexistent_vcf = dir.path().join("does_not_exist.vcf");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--fasta",
            fa_stream.to_str().unwrap(),
            "--vep",
            "--vep-cfg",
            "homo_sapiens GRCh37",
            "--vep-release",
            "116",
            "--vep-cache-dir",
            missing_cache.to_str().unwrap(),
            nonexistent_vcf.to_str().unwrap(),
            nonexistent_vcf.to_str().unwrap(),
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains("VEP JSON transcript cache not found"));

    // 3) Mid-stream bcftools norm failure (past initial pipe buffer) surfaces bcftools stderr (REF mismatch)
    let fa = dir.path().join("ref.fa");
    let seq = "A".repeat(10_000);
    write_file(&fa, &format!(">chr1\n{seq}\n"));
    let bad_norm_vcf = dir.path().join("bad_ref.vcf");
    let mut vcf_body = String::from(
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
",
    );
    for pos in 1..=5_000 {
        vcf_body.push_str(&format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"));
    }
    vcf_body.push_str("chr1\t5001\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n");
    write_file(&bad_norm_vcf, &vcf_body);

    let p_err = dir.path().join("norm_err");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p_err.to_str().unwrap(),
            "--normalize",
            "--fasta",
            fa.to_str().unwrap(),
            bad_norm_vcf.to_str().unwrap(),
            bad_norm_vcf.to_str().unwrap(),
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains("Reference allele mismatch at chr1:5001"));
}

#[test]
fn test_allele_level_and_filter_aware_haplotype_matching() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based: 21..30 = ACGTACGTAC (22=C, 23=G); 101..110 = ACGTACGTAC (102=C, 103=G)
    let mut seq = String::new();
    seq.push_str(&"C".repeat(10));
    seq.push_str(&"A".repeat(10));
    seq.push_str("ACGTACGTAC");
    seq.push_str(&"T".repeat(70));
    seq.push_str("ACGTACGTAC");
    seq.push_str(&"G".repeat(90));
    write_file(&fa, &format!(">chr1\n{seq}\n"));

    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    // Cluster 1: A has two het SNPs; B has the same change as one HOM MNV (genotype differs).
    // Cluster 2: A has two PASS het SNPs; B has the equivalent het MNV but it is filtered.
    write_file(
        &a_vcf,
        &format!(
            "{header}chr1\t22\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
chr1\t23\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n\
chr1\t102\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
chr1\t103\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n"
        ),
    );
    write_file(
        &b_vcf,
        &format!(
            "{header}chr1\t22\t.\tCG\tTA\t50\tPASS\t.\tGT\t1/1\n\
chr1\t102\t.\tCG\tTA\t50\tLowQual\t.\tGT\t0/1\n"
        ),
    );

    let prefix = dir.path().join("allele");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        // Genotype level: nothing matches (zygosity differs / B filtered).
        .stdout(predicate::str::contains(
            "| ALL | 0 | 0 | 4 | 1 | 0.0000 | 0.0000 | 0.0000 |",
        ))
        // Allele level: cluster 1 matches (2 A variants, 1 B variant); cluster 2 is still a FN.
        .stdout(predicate::str::contains(
            "| ALL | 2 | 1 | 2 | 0 | 0.5000 | 1.0000 | 0.6667 |",
        ))
        // Breakdown: GT mismatch 2/1 and A=PASS/B=Filt 2/1 (A's / B's variant counts).
        .stdout(predicate::str::contains(
            "| ALL | 0 | 2/1 | 0 | 0 | 2/1 | 0 | 0 | 0 | 0 | 0.0000 |",
        ))
        .stdout(predicate::str::contains(
            "| SNP | 0 | 2/0 | 0 | 0 | 2/0 | 0 | 0 | 0 | 0 |",
        ))
        .stdout(predicate::str::contains(
            "| MNV | 0 | 0/1 | 0 | 0 | 0/1 | 0 | 0 | 0 | 0 |",
        ));

    let (_, rows) = parse_tsv(&dir.path().join("allele.variants.tsv"));
    let count = |cat: &str| rows.iter().filter(|r| r["category"] == cat).count();
    assert_eq!(count("hap_gt_mismatch"), 3);
    assert_eq!(count("hap_a_pass_b_filt"), 3);
    assert_eq!(rows.len(), 6);
    let mnv = rows
        .iter()
        .find(|r| r["pos"] == "102" && r["category"] == "hap_a_pass_b_filt" && r["ref"] == "CG")
        .expect("filtered B MNV row");
    assert_eq!(mnv["b_filter"], "LowQual");
    assert!(mnv["overlapping_other"].contains("102:C>T:PASS:0/1"));
}

#[test]
fn test_homopolymer_distance_tsv_summary_and_min_len() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based layout:
    //  1..10:  ACGTACGTAC
    // 11..16:  AAAAAA      (6-bp A homopolymer, 0-based [10, 16))
    // 17..36:  CGTACGTACGTACGTACGTA (20 bp)
    // 37..40:  TTTT        (4-bp T run: homopolymer only when --homopolymer-min-len <= 4)
    // 41..80:  ACGT * 10   (40 bp)
    let mut seq = String::new();
    seq.push_str("ACGTACGTAC");
    seq.push_str("AAAAAA");
    seq.push_str("CGTACGTACGTACGTACGTA");
    seq.push_str("TTTT");
    seq.push_str(&"ACGT".repeat(10));
    write_file(&fa, &format!(">chr1\n{seq}\n"));

    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    write_file(
        &a_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=80>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tC\tCA\t50\tPASS\t.\tGT\t0/1
chr1\t12\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
chr1\t17\t.\tC\tG\t50\tPASS\t.\tGT\t0/1
chr1\t26\t.\tG\tT\t50\tPASS\t.\tGT\t0/1
chr1\t38\t.\tT\tC\t50\tPASS\t.\tGT\t0/1
chr1\t70\t.\tC\tG\t50\tPASS\t.\tGT\t0/1
",
    );
    write_file(
        &b_vcf,
        "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=80>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
",
    );

    // 1) Default --homopolymer-min-len 5: only [10, 16) (1-based 11..=16) is a homopolymer.
    //    - 10:C>CA (pure INS at 0-based cut 10, touching [10,16)) -> 0
    //    - 12:A>G  (0-based [11,12), inside [10,16))              -> 0
    //    - 17:C>G  (0-based [16,17), 1 bp right of [10,16))       -> 1
    //    - 26:G>T  (0-based [25,26), 10 bp right of [10,16))      -> 10
    //    - 38:T>C  (0-based [37,38), 22 bp right of [10,16))      -> 22
    //    - 70:C>G  (0-based [69,70), 54 bp right of [10,16))      -> 54
    let p5 = dir.path().join("hp5");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p5.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains(
            "## Variants in TSV by Homopolymer Distance (min length 5 bp)",
        ))
        .stdout(predicate::str::contains("| 0 bp | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 |"))
        .stdout(predicate::str::contains("| 1-5 bp | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |"))
        .stdout(predicate::str::contains("| 6-20 bp | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |"))
        .stdout(predicate::str::contains("| >20 bp | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 |"));

    let (_, rows5) = parse_tsv(&dir.path().join("hp5.variants.tsv"));
    let by_pos5 = |p: &str| rows5.iter().find(|r| r["pos"] == p).expect("row");
    assert_eq!(by_pos5("10")["dist_to_homopolymer"], "0");
    assert_eq!(by_pos5("12")["dist_to_homopolymer"], "0");
    assert_eq!(by_pos5("17")["dist_to_homopolymer"], "1");
    assert_eq!(by_pos5("26")["dist_to_homopolymer"], "10");
    assert_eq!(by_pos5("38")["dist_to_homopolymer"], "22");
    assert_eq!(by_pos5("70")["dist_to_homopolymer"], "54");

    // 2) With --homopolymer-min-len 4: TTTT at 1-based 37..=40 (0-based [36, 40)) now counts too!
    //    - 38:T>C -> 0 (inside TTTT)
    //    - 70:C>G (0-based [69,70)) -> 69 - 40 + 1 = 30
    let p4 = dir.path().join("hp4");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            p4.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--homopolymer-min-len",
            "4",
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains(
            "## Variants in TSV by Homopolymer Distance (min length 4 bp)",
        ))
        .stdout(predicate::str::contains("| 0 bp | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 |"));

    let (_, rows4) = parse_tsv(&dir.path().join("hp4.variants.tsv"));
    let by_pos4 = |p: &str| rows4.iter().find(|r| r["pos"] == p).expect("row");
    assert_eq!(by_pos4("38")["dist_to_homopolymer"], "0");
    assert_eq!(by_pos4("70")["dist_to_homopolymer"], "30");
}

#[test]
fn test_duplicate_variant_representations_do_not_count_as_both_tp_and_fp_or_fn() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based layout (each locus separated by >60bp so clusters are completely independent):
    //   1..20:   CCCCCCCCCCAAAAAAAAAA   (pos 10..20: CA..A homopolymer, 10 A's)
    //  21..100:  80bp spacer (ACGT * 20)
    // 101..120:  CCCCCCCCCCAAAAAAAAAA   (pos 110..120: homopolymer #2)
    // 121..200:  80bp spacer
    // 201..220:  ACGTACGTACGTACGTACGT   (pos 202..203: CG for MNV + SNPs test #1)
    // 221..300:  80bp spacer
    // 301..320:  ACGTACGTACGTACGTACGT   (pos 302..303: CG for MNV + SNPs test #2)
    // 321..400:  80bp spacer
    // 401..420:  ATGCTAGCATGCTAGCATGC   (pos 401..403: ATG for complex indel + SNP+DEL)
    // 421..500:  80bp spacer
    // 501..520:  CCCCCCCCCCAAAAAAAAAA   (pos 510..520: PASS + LowQual shifted dup in B)
    // 521..600:  80bp spacer
    // 601..620:  CCCCCCCCCCAAAAAAAAAA   (pos 610..620: shifted dup in B with differing GT)
    // 621..700:  80bp spacer
    // 701..720:  CCCCCCCCCCAAAAAAAAAA   (pos 710..720: shifted dup in A -> must not be TP + FN)
    // 721..800:  80bp spacer
    // 801..820:  CCCCCCCCCCAAAAAAAAAA   (pos 810..820: shifted dup in BOTH A & B at diff pos -> 1 TP, 0 FP/FN)
    // 821..900:  80bp spacer
    // 901..920:  ACGTACGTACGTACGTACGT   (pos 902..903: MNV + SNPs duplicated in A)
    let spacer = "ACGT".repeat(20);
    let hp = "CCCCCCCCCCAAAAAAAAAA";
    let acgt20 = "ACGT".repeat(5);
    let atgc20 = "ATGCTAGCATGCTAGCATGC";
    let seq = format!(
        "{hp}{spacer}{hp}{spacer}{acgt20}{spacer}{acgt20}{spacer}{atgc20}{spacer}{hp}{spacer}{hp}{spacer}{hp}{spacer}{hp}{spacer}{acgt20}"
    );
    write_file(&fa, &format!(">chr1\n{seq}\n"));

    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=920>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    // Two het calls of the same indel event in one VCF are merged into a single hom-alt call
    // (the only diploid reading in which both are that event), so cases 1, 2 and 8 become
    // genotype mismatches; hom + het (case 7) or PASS + filtered (case 6) copies are duplicates.
    // 1. pos 10:   A has 10:CA>C 0/1; B has 10:CA>C 0/1 AND 19:AA>A 0/1 (= hom del in B) -> gt_mismatch
    // 2. pos 115:  A has 115:AA>A 0/1; B has 110:CA>C 0/1 AND 119:AA>A 0/1 (= hom del in B) -> hap_gt_mismatch
    // 3. pos 202:  A has 202:CG>TA; B has 202:CG>TA AND 202:C>T + 203:G>A (MNV + SNPs dup in B) -> 1 TP, 0 FP
    // 4. pos 302:  A has 302:C>T + 303:G>A; B has 302:C>T + 303:G>A AND 302:CG>TA (SNPs + MNV dup in B) -> 2 TP, 0 FP
    // 5. pos 401:  A has 401:ATG>G; B has 401:ATG>G AND 401:A>G + 401:ATG>A (complex indel dup in B) -> 1 TP, 0 FP
    // 6. pos 510:  A has 510:CA>C PASS; B has 510:CA>C LowQual AND 519:AA>A PASS -> 1 TP, 0 FN, 0 FP
    // 7. pos 610:  A has 610:CA>C 0/1; B has 610:CA>C 1/1 AND 619:AA>A 0/1 -> 1 TP, 0 FN, 0 FP
    // 8. pos 710:  A has 710:CA>C 0/1 AND 719:AA>A 0/1 (= hom del in A); B has 710:CA>C 0/1 -> gt_mismatch
    // 9. pos 810:  A has 810:CA>C AND 819:AA>A; B has 810:CA>C AND 815:AA>A (hom del in BOTH) -> 1 TP, 0 FN, 0 FP
    // 10. pos 902: A has 902:CG>TA AND 902:C>T + 903:G>A; B has 902:CG>TA (dup in A) -> 1 TP, 0 FN
    // Total expected: genotype TP(A) = TP(B) = 8, FN = FP = 3 (cases 1, 2, 8); allele-level all 11 TP.
    // Deduplicated alternate representations: A = 4 (719, 819, 902:C>T, 903:G>A), B = 9 (19, 119, 202:C>T, 203:G>A, 302:CG>TA, 401:A>G, 401:ATG>A, 510 LowQual, 610 1/1, 815 -> 10 total).
    write_file(
        &a_vcf,
        &format!(
            "{header}\
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t115\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t202\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t302\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t303\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t401\t.\tATG\tG\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t510\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t610\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t710\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t719\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t810\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t819\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t902\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t902\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t903\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
"
        ),
    );
    write_file(
        &b_vcf,
        &format!(
            "{header}\
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t110\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t119\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t202\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t202\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t203\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t302\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t303\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t302\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t401\t.\tATG\tG\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t401\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t401\t.\tATG\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t510\t.\tCA\tC\t50\tLowQual\t.\tGT:GQ\t0/1:20
chr1\t519\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t610\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t1/1:50
chr1\t619\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t710\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t810\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t815\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80
chr1\t902\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:99
"
        ),
    );

    let prefix = dir.path().join("dup_reps");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--include-filtered",
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains(
            "Deduplicated alternate representations:** A=4, B=10",
        ))
        // Genotype-level
        .stdout(predicate::str::contains(
            "| ALL | 8 | 8 | 3 | 3 | 0.7273 | 0.7273 | 0.7273 |",
        ))
        // Allele-level
        .stdout(predicate::str::contains(
            "| ALL | 11 | 11 | 0 | 0 | 1.0000 | 1.0000 | 1.0000 |",
        ))
        .stdout(predicate::str::contains(
            "| ALL | 8 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.7273 |",
        ));

    // TSV: the genotype mismatches (cases 1, 2, 8) and the hap_match clusters 510/519 and
    // 610/619; zero a_only_pass, b_only_pass or b_only_filt rows.
    let (_, rows) = parse_tsv(&dir.path().join("dup_reps.variants.tsv"));
    let got: Vec<(&str, &str)> = rows
        .iter()
        .map(|r| (r["pos"].as_str(), r["category"].as_str()))
        .collect();
    assert_eq!(
        got,
        vec![
            ("10", "gt_mismatch"),
            ("110", "hap_gt_mismatch"),
            ("115", "hap_gt_mismatch"),
            ("510", "hap_match"),
            ("519", "hap_match"),
            ("610", "hap_match"),
            ("619", "hap_match"),
            ("710", "gt_mismatch"),
        ]
    );
}

#[test]
fn test_duplicate_representation_edge_cases_and_negative_controls() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    let spacer = "ACGT".repeat(20);
    let hp = "CCCCCCCCCCAAAAAAAAAA";
    let acgt20 = "ACGT".repeat(5);
    // 1-based blocks:
    //   1..20:   hp (pos 10..20)     -> gt_mismatch dup in B: A=0/1, B=1/1 at 10 AND 1/1 at 19
    // 101..120:  hp (pos 110..120)   -> 2bp del TP + duplicated 1bp del FP in B (must keep 1 FP, not match 2bp!)
    // 201..220:  acgt20 (pos 202..3) -> genuine overlapping FP: A=202:C>T, B=202:C>T + 202:CG>TA (must keep FP!)
    // 301..320:  hp (pos 310..320)   -> dipcall trans-het HomAlt: A=310:CA>C 1/1, B=310:CA>C 0/1 + 319:AA>A 0/1 (must match!)
    // 401..420:  hp (pos 410..420)   -> unmatched shifted dup in B only (A empty): must count as 1 FP (not 2)
    // 501..520:  acgt20 (pos 502..3) -> unmatched MNV + SNPs in B only (A empty): must deduplicate MNV -> 2 SNPs
    let seq = format!(
        "{hp}{spacer}{hp}{spacer}{acgt20}{spacer}{hp}{spacer}{hp}{spacer}{acgt20}"
    );
    write_file(&fa, &format!(">chr1\n{seq}\n"));

    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=520>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    write_file(
        &a_vcf,
        &format!(
            "{header}\
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t110\t.\tCAA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t202\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t310\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t1/1:99
"
        ),
    );
    write_file(
        &b_vcf,
        &format!(
            "{header}\
chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t1/1:99
chr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t1/1:80
chr1\t110\t.\tCAA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t110\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:90
chr1\t119\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:70
chr1\t202\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t202\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t310\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t319\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99
chr1\t410\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:95
chr1\t419\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:60
chr1\t502\t.\tCG\tTA\t50\tPASS\t.\tGT:GQ\t0/1:90
chr1\t502\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:90
chr1\t503\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:90
"
        ),
    );

    // Expected accounting:
    // - pos 10:   gt_mismatch (1 A, 1 B); 19:AA>A deduplicated -> allele TP=1, allele FP=0!
    // - pos 110:  110:CAA>C SharedPass (1 A, 1 B); 110:CA>C + 119:AA>A merge into one hom b_only_pass (1 FP)
    // - pos 202:  202:C>T SharedPass (1 A, 1 B); 202:CG>TA stays b_only_pass (1 FP)
    // - pos 310:  B's 310:CA>C (0/1) + 319:AA>A (0/1) merge into 310:CA>C 1/1 -> SharedPass (1 A, 1 B)
    // - pos 410:  410:CA>C + 419:AA>A merge into one hom b_only_pass at 410 (1 FP, higher GQ=95)
    // - pos 502:  502:C>T + 503:G>A stay b_only_pass (2 FP); 502:CG>TA deduplicated
    //
    // Totals:
    //   Genotype TP (A) = TP (B) = 3 (110, 202, 310)
    //   GtMismatch = 1 (pos 10)
    //   A-only PASS = 0, B-only PASS = 5 (110:CA>C, 202:CG>TA, 410:CA>C, 502:C>T, 503:G>A)
    //   Genotype FN = 1, FP = 6; Allele TP (A) = TP (B) = 4, FN = 0, FP = 5
    //   Deduplicated alternate representations: A=0, B=5 (19, 119, 319, 419, 502:CG>TA)
    let prefix = dir.path().join("edge_cases");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        .stdout(predicate::str::contains(
            "Deduplicated alternate representations:** A=0, B=5",
        ))
        // Genotype-level: TP(A)=TP(B)=3, FN=1, FP=6
        .stdout(predicate::str::contains("| ALL | 3 | 3 | 1 | 6 |"))
        // Allele-level: TP(A)=TP(B)=4, FN=0, FP=5
        .stdout(predicate::str::contains("| ALL | 4 | 4 | 0 | 5 |"))
        // Breakdown: GT= 3, GT Mismatch 1, A-only 0, B-only 5
        .stdout(predicate::str::contains(
            "| ALL | 3 | 1 | 0 | 5 | 0 | 0 | 0 | 0 | 0 |",
        ));

    let (_, rows) = parse_tsv(&dir.path().join("edge_cases.variants.tsv"));
    let b_only: Vec<(&str, &str, &str)> = rows
        .iter()
        .filter(|r| r["category"] == "b_only_pass")
        .map(|r| (r["pos"].as_str(), r["ref"].as_str(), r["alt"].as_str()))
        .collect();
    assert_eq!(
        b_only,
        vec![
            ("110", "CA", "C"),
            ("202", "CG", "TA"),
            ("410", "CA", "C"),
            ("502", "C", "T"),
            ("503", "G", "A"),
        ]
    );
}

#[test]
fn test_haploid_vs_het_representations_and_bed_path_with_colon() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based: 1..20 ACGT x5; MNV / SNPs at 2..3 ("CG").
    write_file(&fa, &format!(">chr1\n{}\n", "ACGT".repeat(5)));
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    write_file(&a_vcf, &format!("{header}chr1\t2\t.\tCG\tTA\t50\tPASS\t.\tGT\t1\n"));
    write_file(
        &b_vcf,
        &format!(
            "{header}chr1\t2\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\nchr1\t3\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n"
        ),
    );
    // A BED file whose path contains ':' must be read as a file, not as a region string.
    let bed = dir.path().join("panel:v1.bed");
    write_file(&bed, "chr1\t0\t20\n");

    let prefix = dir.path().join("haploid");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--region",
            bed.to_str().unwrap(),
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        // Genotype-level: no TP; allele-level: A's MNV matches B's two SNPs.
        .stdout(predicate::str::contains("| ALL | 0 | 0 | 1 | 2 |"))
        .stdout(predicate::str::contains("| ALL | 1 | 2 | 0 | 0 |"));

    let (_, rows) = parse_tsv(&dir.path().join("haploid.variants.tsv"));
    assert_eq!(rows.len(), 3);
    assert!(rows.iter().all(|r| r["category"] == "hap_gt_mismatch"));
}

#[test]
fn test_equivalent_indel_merge_respects_region_boundary() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based: 1..10 C's, 11..20 A's, then a spacer. --region chr1:1-12 cuts the A run.
    write_file(&fa, &format!(">chr1\nCCCCCCCCCCAAAAAAAAAA{}\n", "ACGT".repeat(20)));
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let a_vcf = dir.path().join("a.vcf");
    let b_vcf = dir.path().join("b.vcf");
    // A: the same 1bp deletion placed inside (10) and outside (19, higher GQ) the region.
    write_file(
        &a_vcf,
        &format!(
            "{header}chr1\t10\t.\tCA\tC\t50\tPASS\t.\tGT:GQ\t0/1:50\nchr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99\n"
        ),
    );
    // B: two placements of that deletion, both outside the region.
    write_file(
        &b_vcf,
        &format!(
            "{header}chr1\t15\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:99\nchr1\t19\t.\tAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:80\n"
        ),
    );

    let prefix = dir.path().join("boundary");
    Command::cargo_bin("vcfcmp")
        .unwrap()
        .args([
            "snpindel",
            "--prefix",
            prefix.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--region",
            "chr1:1-12",
            a_vcf.to_str().unwrap(),
            b_vcf.to_str().unwrap(),
        ])
        .assert()
        .success()
        // Out-of-region placements are merged (they are haplotype context) but not counted.
        .stdout(predicate::str::contains("Deduplicated alternate representations").not())
        // A's het+het merges into one hom call at the in-region placement and matches B's
        // merged hom call across the bound: TP(A) = TP(B) = 1.
        .stdout(predicate::str::contains("| ALL | 1 | 1 | 0 | 0 | 1.0000 | 1.0000 | 1.0000 |"));

    // The in-region placement must not be evicted in favour of the out-of-region one, and its
    // out-of-region partner is reported (with no distance to the region bound).
    let (_, rows) = parse_tsv(&dir.path().join("boundary.variants.tsv"));
    let got: Vec<(&str, &str, &str, &str, &str)> = rows
        .iter()
        .map(|r| {
            (
                r["pos"].as_str(),
                r["category"].as_str(),
                r["a_gt"].as_str(),
                r["b_gt"].as_str(),
                r["dist_to_region_bound"].as_str(),
            )
        })
        .collect();
    assert_eq!(
        got,
        vec![
            ("10", "hap_match", "1/1", ".", "1"),
            ("19", "hap_match", ".", "1/1", "."),
        ]
    );
}

#[test]
fn test_equivalent_indel_merge_is_symmetric_and_ignores_dropped_filtered_copies() {
    let dir = tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    // 1-based: 1..10 C's, 11..20 A's. 10:CA>C, 15:AA>A and 19:AA>A are the same 1bp deletion.
    write_file(&fa, &format!(">chr1\nCCCCCCCCCCAAAAAAAAAA{}\n", "ACGT".repeat(20)));
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let rec = |pos: u32, r: &str, a: &str, filt: &str, gt: &str, gq: u32| {
        format!("chr1\t{pos}\t.\t{r}\t{a}\t50\t{filt}\t.\tGT:GQ\t{gt}:{gq}\n")
    };
    let cases = [
        (
            // B's two hets merge to hom-alt, matching A's hom (not A's contradictory het copy).
            "upgrade",
            rec(10, "CA", "C", "PASS", "1/1", 50) + &rec(19, "AA", "A", "PASS", "0/1", 90),
            rec(15, "AA", "A", "PASS", "0/1", 99) + &rec(19, "AA", "A", "PASS", "0/1", 99),
            vec!["hap_match", "hap_match"],
        ),
        (
            // B's filtered 1/1 copy is dropped, so it must not steer A away from 10:CA>C 0/1.
            "filtered",
            rec(10, "CA", "C", "PASS", "0/1", 50) + &rec(19, "AA", "A", "PASS", "1/1", 90),
            rec(10, "CA", "C", "PASS", "0/1", 99) + &rec(19, "AA", "A", "LowQual", "1/1", 99),
            vec![],
        ),
    ];
    for (name, x, y, want_categories) in cases {
        let (x_vcf, y_vcf) = (dir.path().join(format!("{name}_x.vcf")), dir.path().join(format!("{name}_y.vcf")));
        write_file(&x_vcf, &format!("{header}{x}"));
        write_file(&y_vcf, &format!("{header}{y}"));
        for (a_vcf, b_vcf, order) in [(&x_vcf, &y_vcf, "xy"), (&y_vcf, &x_vcf, "yx")] {
            let prefix = dir.path().join(format!("{name}_{order}"));
            Command::cargo_bin("vcfcmp")
                .unwrap()
                .args([
                    "snpindel",
                    "--prefix",
                    prefix.to_str().unwrap(),
                    "--fasta",
                    fa.to_str().unwrap(),
                    a_vcf.to_str().unwrap(),
                    b_vcf.to_str().unwrap(),
                ])
                .assert()
                .success()
                // One genotype-level TP on each side, no FN/FP, whichever VCF is A.
                .stdout(predicate::str::contains("| ALL | 1 | 1 | 0 | 0 | 1.0000 | 1.0000 | 1.0000 |"));
            let (_, rows) = parse_tsv(&dir.path().join(format!("{name}_{order}.variants.tsv")));
            let got: Vec<&str> = rows.iter().map(|r| r["category"].as_str()).collect();
            assert_eq!(got, want_categories, "case {name}, order {order}");
        }
    }
}

const GT_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=600>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

/// Write `records` (`(pos, ref, alt, gt)`, all PASS) as a single-sample VCF.
fn write_gt_vcf(path: &Path, records: &[(u64, &str, &str, &str)]) {
    let mut s = GT_HEADER.to_string();
    for (pos, r, a, gt) in records {
        s.push_str(&format!("chr1\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT\t{gt}\n"));
    }
    write_file(path, &s);
}

fn run_snpindel(dir: &Path, prefix: &str, extra: &[&str]) -> assert_cmd::assert::Assert {
    let prefix = dir.join(prefix);
    let mut args = vec![
        "snpindel".to_string(),
        "--prefix".to_string(),
        prefix.to_str().unwrap().to_string(),
        "--fasta".to_string(),
        dir.join("ref.fa").to_str().unwrap().to_string(),
    ];
    args.extend(extra.iter().map(ToString::to_string));
    args.push(dir.join("a.vcf").to_str().unwrap().to_string());
    args.push(dir.join("b.vcf").to_str().unwrap().to_string());
    Command::cargo_bin("vcfcmp").unwrap().args(args).assert()
}

fn categories(path: &Path) -> Vec<(String, String, String, String)> {
    let (_, rows) = parse_tsv(path);
    rows.iter()
        .map(|r| {
            (
                r["pos"].clone(),
                r["ref"].clone(),
                r["alt"].clone(),
                r["category"].clone(),
            )
        })
        .collect()
}

fn owned(rows: &[(&str, &str, &str, &str)]) -> Vec<(String, String, String, String)> {
    rows.iter()
        .map(|(p, r, a, c)| (p.to_string(), r.to_string(), a.to_string(), c.to_string()))
        .collect()
}

#[test]
fn test_exact_matches_are_haplotype_context() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(
        &dir.path().join("ref.fa"),
        &[("chr1", 600, &[(101, "CAAAAG"), (201, "CAGA"), (301, "CAAAAG")])],
    );
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[
            // 101: a 1bp deletion of the A run *before* a shared hom SNP at 103 ...
            (101, "CA", "C", "0/1"),
            (103, "A", "T", "1/1"),
            // 201: CA>C is equivalent to B's GA>G only once the shared G>A at 203 makes `CAAA`.
            (201, "CA", "C", "1/1"),
            (203, "G", "A", "1/1"),
            // 301: two het placements of a 1bp deletion on either side of a hom SNP are two
            // different events, so they must not merge into one hom-alt deletion.
            (301, "CA", "C", "0/1"),
            (303, "A", "T", "1/1"),
            (304, "AA", "A", "0/1"),
        ],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[
            // ... versus one *after* it: `CTAAG` vs `CATAG`, different haplotypes.
            (103, "A", "T", "1/1"),
            (104, "AA", "A", "0/1"),
            (203, "G", "A", "1/1"),
            (203, "GA", "G", "1/1"),
            (301, "CA", "C", "1/1"),
            (303, "A", "T", "1/1"),
        ],
    );
    run_snpindel(dir.path(), "ctx", &[]).success();
    assert_eq!(
        categories(&dir.path().join("ctx.variants.tsv")),
        owned(&[
            ("101", "CA", "C", "a_only_pass"),
            ("104", "AA", "A", "b_only_pass"),
            ("201", "CA", "C", "hap_match"),
            ("203", "GA", "G", "hap_match"),
            ("301", "CA", "C", "gt_mismatch"),
            ("304", "AA", "A", "a_only_pass"),
        ])
    );
}

#[test]
fn test_region_applies_after_matching() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(&dir.path().join("ref.fa"), &[("chr1", 600, &[(401, "CAAAAAAG")])]);
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[(401, "CA", "C", "0/1"), (450, "C", "G", "0/1")],
    );
    // B places the deletion at the right end of the A run, outside --region. Its exact match
    // at 450 and its B-only SNP at 500 are outside --region too and must not be counted.
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[(406, "AA", "A", "0/1"), (450, "C", "G", "0/1"), (500, "T", "A", "0/1")],
    );
    run_snpindel(dir.path(), "reg", &["--region", "chr1:395-403"])
        .success()
        .stdout(predicate::str::contains("| ALL | 1 | 1 | 0 | 0 | 1.0000 | 1.0000 | 1.0000 |"));
    let (_, rows) = parse_tsv(&dir.path().join("reg.variants.tsv"));
    let got: Vec<(&str, &str, &str)> = rows
        .iter()
        .map(|r| {
            (
                r["pos"].as_str(),
                r["category"].as_str(),
                r["dist_to_region_bound"].as_str(),
            )
        })
        .collect();
    assert_eq!(got, vec![("401", "hap_match", "1"), ("406", "hap_match", ".")]);
}

#[test]
fn test_multiallelic_records_are_rejected() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(&dir.path().join("ref.fa"), &[("chr1", 600, &[(301, "C")])]);
    write_gt_vcf(&dir.path().join("a.vcf"), &[(301, "C", "A,T", "1/2")]);
    write_gt_vcf(&dir.path().join("b.vcf"), &[(301, "C", "A", "0/1")]);
    run_snpindel(dir.path(), "multi", &[])
        .failure()
        .stderr(predicate::str::contains("Multiallelic record"))
        .stderr(predicate::str::contains("chr1:301 (ALT=A,T)"))
        .stderr(predicate::str::contains("sample GT 1/2 carries more than one ALT"))
        .stderr(predicate::str::contains("--normalize"));

    // Spanning-deletion `*` and gVCF `<NON_REF>` placeholder ALTs are not real alleles.
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[(301, "C", "A,*", "1/2"), (310, "C", "T,<NON_REF>", "0/1")],
    );
    write_gt_vcf(&dir.path().join("b.vcf"), &[(301, "C", "A", "0/1")]);
    write_fasta_with_patches(
        &dir.path().join("ref.fa"),
        &[("chr1", 600, &[(301, "C"), (310, "C")])],
    );
    run_snpindel(dir.path(), "placeholder", &[]).success();
}

#[test]
fn test_prior_pass_context_and_phase3_unmatched_repeat_breaker() {
    let dir = tempdir().unwrap();
    // 1-based blocks (>60bp apart so clusters are independent):
    // 101..109: CCAAAAAAG -> Pass 1 hap_match (102:CA>C vs 107:AA>A) partially touched by
    //           Pass 2 hap_gt_mismatch (101:C>T + 102:C>T 0/1 vs 101:CC>TT 1/1).
    // 201..230: ACGT...   -> Diploid-only Pass 1 compound-het hap_match at 213..214 spanned by a
    //           Pass 2 cluster (201..225) containing a valid hap_gt_mismatch at 201..202.
    // 401..406: CAAAAG    -> SharedPass 401:CA>C + unmatched A-only SNP 403:A>T + unmatched
    //           404:AA>A; Phase 3 must NOT falsely deduplicate 404:AA>A across 403:A>T.
    // 501..508: CAAAAAAG  -> Unmatched A-only 501:CAA>C, 501:CA>C, 504:A>T, 506:AA>A; Phase 3
    //           self-dedup must NOT collapse 501:CAA>C into 501:CA>C + 506:AA>A across 504:A>T.
    write_fasta_with_patches(
        &dir.path().join("ref.fa"),
        &[(
            "chr1",
            600,
            &[(101, "CCAAAAAAG"), (401, "CAAAAG"), (501, "CAAAAAAG")],
        )],
    );
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[
            // Block 1: Pass 2 MNV/SNPs touching left end of Pass 1 shifted indel
            (101, "C", "T", "0/1"),
            (102, "C", "T", "0/1"),
            (102, "CA", "C", "0/1"),
            // Block 2: Pass 2 cluster spanning a Pass 1 diploid-only compound het
            (201, "A", "G", "0/1"),
            (202, "C", "T", "0/1"),
            (213, "A", "G", "1/1"),
            (214, "C", "T", "0/1"),
            (225, "A", "C", "0/1"),
            // Block 3: Phase 3 dedup_against_set with unmatched repeat-breaking SNP
            (401, "CA", "C", "0/1"),
            (403, "A", "T", "1/1"),
            (404, "AA", "A", "0/1"),
            // Block 4: Phase 3 dedup_multi_variant_self with unmatched repeat-breaking SNP
            (501, "CAA", "C", "0/1"),
            (501, "CA", "C", "0/1"),
            (504, "A", "T", "1/1"),
            (506, "AA", "A", "0/1"),
        ],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[
            // Block 1
            (101, "CC", "TT", "1/1"),
            (107, "AA", "A", "0/1"),
            // Block 2
            (201, "AC", "GT", "1/1"),
            (213, "A", "G", "0/1"),
            (213, "AC", "GT", "0/1"),
            // Block 3
            (401, "CA", "C", "0/1"),
        ],
    );

    run_snpindel(dir.path(), "ctx_dedup", &[])
        .success()
        .stdout(predicate::str::contains("Deduplicated alternate representations").not());

    assert_eq!(
        categories(&dir.path().join("ctx_dedup.variants.tsv")),
        owned(&[
            ("101", "C", "T", "hap_gt_mismatch"),
            ("101", "CC", "TT", "hap_gt_mismatch"),
            ("102", "C", "T", "hap_gt_mismatch"),
            ("102", "CA", "C", "hap_match"),
            ("107", "AA", "A", "hap_match"),
            ("201", "A", "G", "hap_gt_mismatch"),
            ("201", "AC", "GT", "hap_gt_mismatch"),
            ("202", "C", "T", "hap_gt_mismatch"),
            ("213", "A", "G", "hap_match"),
            ("213", "AC", "GT", "hap_match"),
            ("214", "C", "T", "hap_match"),
            ("225", "A", "C", "a_only_pass"),
            ("403", "A", "T", "a_only_pass"),
            ("404", "AA", "A", "a_only_pass"),
            ("501", "CA", "C", "a_only_pass"),
            ("501", "CAA", "C", "a_only_pass"),
            ("504", "A", "T", "a_only_pass"),
            ("506", "AA", "A", "a_only_pass"),
        ])
    );
}

#[test]
fn test_multiallelic_non_carrier_and_single_alt_in_sample_mode() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(
        &dir.path().join("ref.fa"),
        &[("chr1", 200, &[(10, "C"), (20, "C"), (30, "C")])],
    );
    // In sample mode, multiallelic sites where the target sample is 0/0, 0/2, or 2/2 are handled
    // cleanly without requiring --normalize; only 1/2 (or site-only multiallelics) fail.
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[
            (10, "C", "A,T", "0/0"),
            (20, "C", "A,T", "0/2"),
            (30, "C", "A,T", "2/2"),
        ],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[(20, "C", "T", "0/1"), (30, "C", "T", "1/1")],
    );
    run_snpindel(dir.path(), "cohort_ok", &[])
        .success()
        .stdout(predicate::str::contains("| ALL | 2 | 2 | 0 | 0 | 1.0000 | 1.0000 | 1.0000 |"));

    // Site-only multiallelic records are still rejected.
    let site_only = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\t.\tC\tA,T\t50\tPASS\t.
";
    write_file(&dir.path().join("a.vcf"), site_only);
    write_file(&dir.path().join("b.vcf"), site_only);
    run_snpindel(dir.path(), "site_multi", &[])
        .failure()
        .stderr(predicate::str::contains("Multiallelic record"));
}

#[test]
fn test_split_unmatched_side_keeps_sorted_order_and_clean_overlaps() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(&dir.path().join("ref.fa"), &[("chr1", 300, &[(20, "CG"), (200, "A")])]);
    // At 20..21: A's 20:C>T 0/1 + 21:G>A 0/1 match B's 20:CG>TA 0/1, splitting off B's
    // two-sided gt_mismatch 21:G>A 1/1 as b_only_pass. Pos 200 sits later on the same contig.
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[(20, "C", "T", "0/1"), (21, "G", "A", "0/1"), (200, "A", "G", "0/1")],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[(20, "CG", "TA", "0/1"), (21, "G", "A", "1/1")],
    );
    run_snpindel(dir.path(), "split_sort", &[]).success();

    let (_, rows) = parse_tsv(&dir.path().join("split_sort.variants.tsv"));
    let got: Vec<(&str, &str, &str)> = rows
        .iter()
        .map(|r| (r["pos"].as_str(), r["ref"].as_str(), r["category"].as_str()))
        .collect();
    assert_eq!(
        got,
        vec![
            ("20", "C", "hap_match"),
            ("20", "CG", "hap_match"),
            ("21", "G", "hap_match"),
            ("21", "G", "b_only_pass"),
            ("200", "A", "a_only_pass"),
        ]
    );
    // Kept A-side row has clean unprefixed, deduplicated overlapping_other entries.
    assert_eq!(
        rows[2]["overlapping_other"],
        "20:CG>TA:PASS:0/1;21:G>A:PASS:1/1"
    );
    // Detached B-side row still reports A's exact-site call at pos 21.
    assert_eq!(rows[3]["overlapping_other"], "21:G>A:PASS:0/1");
}

#[test]
fn test_event_groups_ignores_flanking_anchor_snps_but_blocks_internal_edits() {
    let dir = tempdir().unwrap();
    // 1-based blocks: 101..109, 201..209, 301..309 are each `GCAAAAAAT` (AAAAAA at +2..+8).
    // - Block 1: SNP on left anchor (102:C>G) must NOT block merging 102:CA>C + 107:AA>A -> 1/1.
    // - Block 2: SNP on right flank (209:T>G) must NOT block merging 202:CA>C + 207:AA>A -> 1/1.
    // - Block 3: foreign insertion inside the repeat (305:A>AG) MUST block merging 302 + 307.
    write_fasta_with_patches(
        &dir.path().join("ref.fa"),
        &[(
            "chr1",
            400,
            &[(101, "GCAAAAAAT"), (201, "GCAAAAAAT"), (301, "GCAAAAAAT")],
        )],
    );
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[
            (102, "C", "G", "0/1"),
            (102, "CA", "C", "0/1"),
            (107, "AA", "A", "0/1"),
            (202, "CA", "C", "0/1"),
            (207, "AA", "A", "0/1"),
            (209, "T", "G", "0/1"),
            (302, "CA", "C", "0/1"),
            (305, "A", "AG", "1/1"),
            (307, "AA", "A", "0/1"),
        ],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[
            (102, "C", "G", "0/1"),
            (102, "CA", "C", "1/1"),
            (202, "CA", "C", "1/1"),
            (209, "T", "G", "0/1"),
            (302, "CA", "C", "1/1"),
            (305, "A", "AG", "1/1"),
        ],
    );
    run_snpindel(dir.path(), "anchor_block", &[])
        .success()
        .stdout(predicate::str::contains(
            "Deduplicated alternate representations:** A=2, B=0",
        ));

    // Blocks 1 & 2 merge and match cleanly (0 discordant rows); Block 3 stays unmerged.
    assert_eq!(
        categories(&dir.path().join("anchor_block.variants.tsv")),
        owned(&[("302", "CA", "C", "gt_mismatch"), ("307", "AA", "A", "a_only_pass")])
    );
}

#[test]
fn test_two_sided_hap_match_prefixes_overlapping_other() {
    let dir = tempdir().unwrap();
    write_fasta_with_patches(&dir.path().join("ref.fa"), &[("chr1", 100, &[(10, "AC")])]);
    // 10:A>G is a two-sided gt_mismatch (A=1/1, B=0/1) matched on BOTH sides in Pass 1 alongside
    // A's 11:C>T 0/1 and B's 10:AC>GT 0/1, so it stays two-sided as hap_match.
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[(10, "A", "G", "1/1"), (11, "C", "T", "0/1")],
    );
    write_gt_vcf(
        &dir.path().join("b.vcf"),
        &[(10, "A", "G", "0/1"), (10, "AC", "GT", "0/1")],
    );
    run_snpindel(dir.path(), "two_sided_ov", &[]).success();

    let (_, rows) = parse_tsv(&dir.path().join("two_sided_ov.variants.tsv"));
    let shared = rows
        .iter()
        .find(|r| r["pos"] == "10" && r["ref"] == "A" && r["alt"] == "G")
        .expect("two-sided 10:A>G hap_match row");
    assert_eq!(shared["category"], "hap_match");
    let entries: Vec<&str> = shared["overlapping_other"].split(';').collect();
    assert!(
        entries
            .iter()
            .all(|e| e.starts_with("a:") || e.starts_with("b:")),
        "expected every entry on two-sided row to be prefixed with a:/b:, got: {:?}",
        entries
    );
    assert_eq!(entries, vec!["b:10:AC>GT:PASS:0/1", "a:11:C>T:PASS:0/1"]);

    // One-sided partner rows keep unprefixed labels.
    let one_sided = rows
        .iter()
        .find(|r| r["pos"] == "11" && r["ref"] == "C" && r["alt"] == "T")
        .expect("one-sided 11:C>T hap_match row");
    assert!(
        one_sided["overlapping_other"]
            .split(';')
            .all(|e| !e.starts_with("a:") && !e.starts_with("b:")),
        "expected unprefixed entries on one-sided row, got: {}",
        one_sided["overlapping_other"]
    );
}

#[test]
fn test_plan_merges_keeps_in_region_over_gt_matching_out_of_region() {
    let dir = tempdir().unwrap();
    // 1-based: 1..10 C's, 11..20 A's. --region chr1:1-12 cuts the A run.
    write_file(&dir.path().join("ref.fa"), &format!(">chr1\nCCCCCCCCCCAAAAAAAAAA{}\n", "ACGT".repeat(10)));
    // A has an in-region 1/1 placement (pos 10) and an out-of-region 0/1 placement (pos 19).
    // B has an out-of-region 0/1 placement (pos 15). Even though pos 19 agrees with B's 0/1 GT,
    // Phase 0 must NOT evict in-region pos 10 (which would drop the locus from the region).
    write_gt_vcf(
        &dir.path().join("a.vcf"),
        &[(10, "CA", "C", "1/1"), (19, "AA", "A", "0/1")],
    );
    write_gt_vcf(&dir.path().join("b.vcf"), &[(15, "AA", "A", "0/1")]);

    run_snpindel(dir.path(), "keep_in_reg", &["--region", "chr1:1-12"])
        .success()
        // Genotype-level: 0 TP, 1 FN, 1 FP (both sides of the hap_gt_mismatch group);
        // Allele-level: 1 TP on each side (10:CA>C 1/1 <-> 15:AA>A 0/1).
        .stdout(predicate::str::contains("| ALL | 0 | 0 | 1 | 1 |"))
        .stdout(predicate::str::contains("| ALL | 1 | 1 | 0 | 0 |"));

    assert_eq!(
        categories(&dir.path().join("keep_in_reg.variants.tsv")),
        owned(&[
            ("10", "CA", "C", "hap_gt_mismatch"),
            ("15", "AA", "A", "hap_gt_mismatch"),
        ])
    );
}

#[test]
fn test_filtered_pass_ref_mismatch_reported_in_summary_and_stderr() {
    let dir = tempdir().unwrap();
    // Wrong FASTA (all T's) with one bad A PASS record next to one B PASS and one B LowQual
    // record: both genotype/allele passes and the filter-aware pass encounter it, but the
    // record-level diagnostic reports exact counts (A=1, B=2) without double-counting passes.
    write_file(&dir.path().join("ref.fa"), ">chr1\nTTTTTTTTTTTTTTTTTTTT\n");
    let header = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    write_file(&dir.path().join("a.vcf"), &format!("{header}chr1\t2\t.\tCG\tTA\t50\tPASS\t.\tGT\t0/1\n"));
    write_file(
        &dir.path().join("b.vcf"),
        &format!(
            "{header}chr1\t2\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
chr1\t3\t.\tG\tA\t50\tLowQual\t.\tGT\t0/1\n"
        ),
    );

    run_snpindel(dir.path(), "filt_ref_err", &[])
        .success()
        .stderr(predicate::str::contains(
            "3 VCF record(s) (A=1, B=2) had a REF allele that did not match the FASTA",
        ))
        .stdout(predicate::str::contains("REF/FASTA mismatches:** A=1, B=2 record(s)"))
        .stdout(predicate::str::contains("filter-aware (PASS vs filtered, allele-level)"))
        .stdout(predicate::str::contains("(1 cluster(s) with REF/FASTA mismatch)"));
}
