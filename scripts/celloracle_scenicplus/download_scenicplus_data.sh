#!/bin/bash
# Download SCENIC+ pilot data to a local staging directory.
# Total ~52GB: cisTarget v10 hg38 (47GB) + ATAC ENCODE (5GB).
# Output: $SCENICPLUS_DATA_DIR/{atac_encode,cistarget_db}/
# Usage: bash download_scenicplus_data.sh
# Resume: curl -C - is enabled, safe to re-run if interrupted.
set -uo pipefail

# Download destination: SCENICPLUS_DATA_DIR or, if unset, a subdirectory of the
# home directory. The data are transferred to the cluster from there.
STAGING="${SCENICPLUS_DATA_DIR:-$HOME/scenic_plus_data}"
ATAC_DIR="$STAGING/atac_encode"
DB_DIR="$STAGING/cistarget_db"
LOG="$STAGING/download.log"
MANIFEST="$STAGING/MANIFEST.md"

mkdir -p "$ATAC_DIR" "$DB_DIR"

log() { echo "[$(date -Iseconds)] $*" | tee -a "$LOG"; }

dl() {
    local url=$1
    local outdir=$2
    local fname=$(basename "$url")
    local out="$outdir/$fname"
    if [ -f "$out" ] && [ -s "$out" ]; then
        local size=$(stat -c%s "$out" 2>/dev/null || stat -f%z "$out")
        log "SKIP $fname (exists, size $size)"
        return 0
    fi
    log "GET $fname"
    curl -L -C - --retry 5 --retry-delay 10 --connect-timeout 30 \
        --max-time 14400 -o "$out" "$url" 2>>"$LOG"
    local rc=$?
    if [ $rc -eq 0 ]; then
        log "DONE $fname"
    else
        log "FAIL $fname (curl exit $rc)"
    fi
    return $rc
}

# ── ATAC ENCODE peaks and signals ──────────────────────────────────────
ENCODE_BASE="https://www.encodeproject.org/files"

# A549 ENCSR220ASC
A549_FILES=(
    "ENCFF795ASF.bed.gz"   # IDR pooled
    "ENCFF516KWQ.bed.gz"   # IDR Rep1vRep2
    "ENCFF172ZTK.bed.gz"   # IDR Rep1vRep3
    "ENCFF008FUL.bed.gz"   # IDR Rep2vRep3
)
log "=== A549 ATAC (ENCSR220ASC) ==="
for f in "${A549_FILES[@]}"; do
    acc=${f%.*.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# PANC-1 ENCSR591PIX
PANC1_FILES=(
    "ENCFF182SSP.bed.gz"   # IDR pooled
    "ENCFF481ELM.bed.gz"   # pseudo-rep pooled
    "ENCFF544MQW.bigWig"   # signal p-value
    "ENCFF112PVK.bigWig"   # fold change
)
log "=== PANC-1 ATAC (ENCSR591PIX) ==="
for f in "${PANC1_FILES[@]}"; do
    acc=${f%.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# HepG2 ENCSR042AWH
HEPG2_FILES=(
    "ENCFF080WLT.bed.gz"   # IDR pooled
    "ENCFF518WNZ.bed.gz"   # alt IDR
    "ENCFF942OXG.bed.gz"   # pseudo-rep pooled
    "ENCFF773ZFX.bigWig"   # signal p-value
    "ENCFF284TBS.bigWig"   # fold change
)
log "=== HepG2 ATAC (ENCSR042AWH) ==="
for f in "${HEPG2_FILES[@]}"; do
    acc=${f%.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# ── cisTarget v10 hg38 (region-based, the big ones) ───────────────────
DB_BASE_REG="https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/screen/mc_v10_clust/region_based"
log "=== cisTarget v10 hg38 region-based (~46GB) ==="
for f in \
    "hg38_screen_v10_clust.regions_vs_motifs.rankings.feather" \
    "hg38_screen_v10_clust.regions_vs_motifs.scores.feather"
do
    dl "$DB_BASE_REG/$f" "$DB_DIR"
done

# ── cisTarget v10 hg38 (gene-based, smaller) ──────────────────────────
DB_BASE_GENE="https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based"
log "=== cisTarget v10 hg38 gene-based (~1.2GB) ==="
for f in \
    "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" \
    "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather" \
    "hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather" \
    "hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather"
do
    dl "$DB_BASE_GENE/$f" "$DB_DIR"
done

# ── Manifest ──────────────────────────────────────────────────────────
log "=== Generating MANIFEST.md ==="
{
    echo "# SCENIC+ pilot data MANIFEST"
    echo
    echo "Downloaded: $(date -Iseconds)"
    echo
    echo "## ATAC ENCODE"
    echo
    echo "| File | Size (bytes) | MD5 |"
    echo "|---|---|---|"
    for f in "$ATAC_DIR"/*; do
        [ -f "$f" ] || continue
        size=$(stat -c%s "$f" 2>/dev/null || stat -f%z "$f")
        md5=$(md5sum "$f" 2>/dev/null | cut -d' ' -f1)
        echo "| $(basename "$f") | $size | $md5 |"
    done
    echo
    echo "## cisTarget v10 hg38"
    echo
    echo "| File | Size (bytes) | MD5 |"
    echo "|---|---|---|"
    for f in "$DB_DIR"/*; do
        [ -f "$f" ] || continue
        size=$(stat -c%s "$f" 2>/dev/null || stat -f%z "$f")
        md5=$(md5sum "$f" 2>/dev/null | cut -d' ' -f1)
        echo "| $(basename "$f") | $size | $md5 |"
    done
} > "$MANIFEST"

log "=== MANIFEST written to $MANIFEST ==="
log "=== Total downloaded ==="
du -sh "$ATAC_DIR" "$DB_DIR" 2>&1 | tee -a "$LOG"
log "=== ALL DONE ==="
