#!/usr/bin/env bash
# Download gnomAD v2.1.1 exomes (GRCh37) and build an echtvar archive for `vcfcmp snpindel --echtvar`.
#
#   scripts/gnomad-grch37-exomes.sh OUTDIR
#
# Environment (all optional):
#   REF      GRCh37 fasta used by `bcftools norm -f` (contigs named 1..22,X,Y,MT)
#   JOBS     chromosomes downloaded/normalized at once (default 1)
#   KEEP_SRC set to 1 to keep each downloaded source VCF; by default it is deleted as soon as its
#            chromosome is normalized, so at most JOBS source files are on disk at once
#   ECHTVAR  echtvar binary (default: `echtvar` on PATH)
#   PREFIX   alias prefix for the archive's columns (default gnomad_exomes -> gnomad_exomes_af, ...)
#   CHROMS   space-separated chromosomes (default "1 .. 22 X Y"; gnomAD v2.1.1 exomes have no MT)
#
# Re-running resumes: downloads continue with `wget -c`, and finished chromosomes are skipped.
# The normalized per-chromosome BCFs (OUTDIR/norm) are kept; they hold only the 4 fields and are
# about 1% of the source size. Peak disk is roughly JOBS x the largest source (chr1, 6.2 GB).
set -euo pipefail

if [[ $# -ne 1 || $1 == -h || $1 == --help ]]; then
    sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

OUT=$(realpath -m "$1")
export REF=${REF:-/isilon/R_and_D/user_folders/qzha/GRCh37/GRCh37.fa.gz}
export JOBS=${JOBS:-1}
export KEEP_SRC=${KEEP_SRC:-0}
export ECHTVAR=${ECHTVAR:-echtvar}
export PREFIX=${PREFIX:-gnomad_exomes}
CHROMS=${CHROMS:-"$(seq -s ' ' 1 22) X Y"}

export VERSION=r2.1.1
export BASE_URL=https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/exomes
ARCHIVE=$OUT/gnomad.exomes.$VERSION.GRCh37.echtvar.zip

die() { echo "error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*" >&2; }
export -f log

for tool in bcftools wget curl openssl; do
    command -v "$tool" > /dev/null || die "$tool not found on PATH"
done
command -v "$ECHTVAR" > /dev/null || die "echtvar not found; build it with
    cargo build --release --manifest-path third_party/echtvar/Cargo.toml
and rerun with ECHTVAR=\$PWD/third_party/echtvar/target/release/echtvar"
[[ -s $REF ]] || die "reference not found: $REF"
[[ -s $REF.fai ]] || die "reference index not found: $REF.fai (run samtools faidx)"

export OUT
mkdir -p "$OUT/src" "$OUT/norm" "$OUT/logs"

# The md5 GCS stores for an object, base64 encoded, from the x-goog-hash header.
remote_md5() {
    curl -sfI "$1" | tr -d '\r' | sed -n 's/^x-goog-hash: md5=//Ip' | head -1
}
export -f remote_md5

# Download, verify and normalize one chromosome into OUTDIR/norm/$chrom.bcf.
process_chrom() {
    local chrom=$1
    local name=gnomad.exomes.$VERSION.sites.$chrom.vcf.bgz
    local src=$OUT/src/$name
    local norm=$OUT/norm/$chrom.bcf
    local logf=$OUT/logs/$chrom.log

    if [[ -s $norm && -s $norm.csi ]]; then
        log "chr$chrom: already normalized"
        return 0
    fi

    if [[ ! -s $src || ! -e $src.md5ok ]]; then
        rm -f "$src.md5ok"
        local want got
        want=$(remote_md5 "$BASE_URL/$name")
        [[ -n $want ]] || { log "chr$chrom: no md5 from $BASE_URL/$name"; return 1; }
        log "chr$chrom: downloading"
        wget -q -c -O "$src" "$BASE_URL/$name" || { log "chr$chrom: download failed"; return 1; }
        got=$(openssl dgst -md5 -binary "$src" | base64)
        if [[ $got != "$want" ]]; then
            log "chr$chrom: md5 mismatch (got $got, want $want); removing $src, rerun to fetch again"
            rm -f "$src"
            return 1
        fi
        touch "$src.md5ok"
    fi

    # Keep only the fields the archive needs (FILTER is kept by `annotate -x`), then split and
    # left-align against the reference. gnomAD v2.1.1 is already split; the split is a guard.
    log "chr$chrom: normalizing"
    if ! { bcftools annotate --no-version -x '^INFO/AF,INFO/AF_popmax,INFO/nhomalt' -Ou "$src" \
            | bcftools norm --no-version -m -any -f "$REF" -c w -Ob -o "$norm.tmp" \
            && bcftools index -f "$norm.tmp"; } 2> "$logf"; then
        log "chr$chrom: normalize failed, see $logf"
        return 1
    fi
    mv "$norm.tmp.csi" "$norm.csi"
    mv "$norm.tmp" "$norm"
    if [[ $KEEP_SRC != 1 ]]; then
        rm -f "$src" "$src.md5ok"
    fi
    log "chr$chrom: done ($(grep -c 'REF_MISMATCH\|does not match' "$logf" || true) reference mismatches)"
}
export -f process_chrom

cat > "$OUT/gnomad.exomes.$VERSION.json" <<EOF
// echtvar encode config for gnomAD v2.1.1 exomes (GRCh37); see build.sh and README.md.
[
    {"field": "AF", "alias": "${PREFIX}_af", "multiplier": 2000000},
    {"field": "AF_popmax", "alias": "${PREFIX}_popmax_af", "multiplier": 2000000},
    {"field": "nhomalt", "alias": "${PREFIX}_nhomalt"},
    {"field": "FILTER", "alias": "${PREFIX}_filter", "missing_string": "PASS"},
]
EOF

log "processing chromosomes: $CHROMS (JOBS=$JOBS)"
# shellcheck disable=SC2086
if ! printf '%s\n' $CHROMS | xargs -P "$JOBS" -I{} bash -c 'process_chrom "$1"' _ {}; then
    die "one or more chromosomes failed; fix the error above and rerun the same command"
fi

norms=()
for chrom in $CHROMS; do norms+=("$OUT/norm/$chrom.bcf"); done

log "encoding $ARCHIVE"
"$ECHTVAR" encode "$ARCHIVE.tmp.zip" "$OUT/gnomad.exomes.$VERSION.json" "${norms[@]}" \
    2> "$OUT/logs/encode.log" || die "echtvar encode failed, see $OUT/logs/encode.log"
mv "$ARCHIVE.tmp.zip" "$ARCHIVE"

# Record how the archive was made, next to it.
cp "$0" "$OUT/build.sh"
cat > "$OUT/README.md" <<EOF
# gnomAD v2.1.1 exomes, GRCh37, echtvar

- archive: \`$(basename "$ARCHIVE")\`
- config: \`gnomad.exomes.$VERSION.json\` (columns: ${PREFIX}_af, ${PREFIX}_popmax_af, ${PREFIX}_nhomalt, ${PREFIX}_filter)
- source: $BASE_URL/gnomad.exomes.$VERSION.sites.{$(echo $CHROMS | tr ' ' ',')}.vcf.bgz (md5 checked against GCS)
- reference: \`$REF\`
- built: $(date '+%F') by \`build.sh\` (a copy of the script that made it), with
  $(bcftools --version | head -1), $("$ECHTVAR" --version 2>&1 | head -1)

Per chromosome:

    bcftools annotate -x '^INFO/AF,INFO/AF_popmax,INFO/nhomalt' -Ou SRC \\
      | bcftools norm -m -any -f REF -c w -Ob -o norm/CHROM.bcf

then:

    echtvar encode $(basename "$ARCHIVE") gnomad.exomes.$VERSION.json norm/{1..22,X,Y}.bcf

Use with \`vcfcmp snpindel --normalize --echtvar $(basename "$ARCHIVE") ...\`.
EOF

log "wrote $ARCHIVE"
if [[ $KEEP_SRC == 1 ]]; then
    log "source VCFs ($(du -sh "$OUT/src" | cut -f1)) are in $OUT/src and can be deleted"
fi
