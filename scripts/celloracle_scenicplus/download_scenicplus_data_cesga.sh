#!/bin/bash
# Download the SCENIC+ inputs (ENCODE and aertslab cisTarget) directly on the
# cluster, which is faster than copying them there from a local machine.
# Run interactively on a login node: bash download_scenicplus_data_cesga.sh
set -uo pipefail

DATA_DIR="$LUSTRE/scenic-plus/data"
ATAC_DIR="$DATA_DIR/atac_encode"
DB_DIR="$DATA_DIR/cistarget_db"
LOG="$DATA_DIR/download.log"
MANIFEST="$DATA_DIR/MANIFEST.md"

mkdir -p "$ATAC_DIR" "$DB_DIR"

log() { echo "[$(date -Iseconds)] $*" | tee -a "$LOG"; }

dl() {
    local url=$1
    local outdir=$2
    local fname=$(basename "$url")
    local out="$outdir/$fname"
    if [ -f "$out" ] && [ -s "$out" ]; then
        local size=$(stat -c%s "$out")
        log "SKIP $fname (exists, size $size)"
        return 0
    fi
    log "GET $fname"
    wget -q --continue --tries=5 --timeout=60 -O "$out" "$url" 2>>"$LOG"
    local rc=$?
    if [ $rc -eq 0 ]; then
        local size=$(stat -c%s "$out")
        log "DONE $fname ($size bytes)"
    else
        log "FAIL $fname (wget exit $rc)"
    fi
    return $rc
}

ENCODE_BASE="https://www.encodeproject.org/files"

# A549 ENCSR220ASC
log "=== A549 ATAC (ENCSR220ASC) ==="
for f in ENCFF795ASF.bed.gz ENCFF516KWQ.bed.gz ENCFF172ZTK.bed.gz ENCFF008FUL.bed.gz; do
    acc=${f%.*.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# PANC-1 ENCSR591PIX
log "=== PANC-1 ATAC (ENCSR591PIX) ==="
for f in ENCFF182SSP.bed.gz ENCFF481ELM.bed.gz ENCFF544MQW.bigWig ENCFF112PVK.bigWig; do
    acc=${f%.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# HepG2 ENCSR042AWH
log "=== HepG2 ATAC (ENCSR042AWH) ==="
for f in ENCFF080WLT.bed.gz ENCFF518WNZ.bed.gz ENCFF942OXG.bed.gz ENCFF773ZFX.bigWig ENCFF284TBS.bigWig; do
    acc=${f%.*}
    dl "$ENCODE_BASE/$acc/@@download/$f" "$ATAC_DIR"
done

# cisTarget v10 hg38 region-based (big files)
DB_BASE_REG="https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/screen/mc_v10_clust/region_based"
log "=== cisTarget v10 hg38 region-based (~46GB) ==="
for f in \
    "hg38_screen_v10_clust.regions_vs_motifs.rankings.feather" \
    "hg38_screen_v10_clust.regions_vs_motifs.scores.feather"
do
    dl "$DB_BASE_REG/$f" "$DB_DIR"
done

# cisTarget v10 hg38 gene-based (smaller)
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

# Manifest with md5sums
log "=== generating MANIFEST.md ==="
{
    echo "# SCENIC+ pilot data MANIFEST (CESGA direct download)"
    echo
    echo "Downloaded: $(date -Iseconds)"
    echo
    echo "## ATAC ENCODE"
    echo
    echo "| File | Size (bytes) | MD5 |"
    echo "|---|---|---|"
    for f in "$ATAC_DIR"/*; do
        [ -f "$f" ] || continue
        size=$(stat -c%s "$f")
        md5=$(md5sum "$f" | cut -d' ' -f1)
        echo "| $(basename "$f") | $size | $md5 |"
    done
    echo
    echo "## cisTarget v10 hg38"
    echo
    echo "| File | Size (bytes) | MD5 |"
    echo "|---|---|---|"
    for f in "$DB_DIR"/*; do
        [ -f "$f" ] || continue
        size=$(stat -c%s "$f")
        md5=$(md5sum "$f" | cut -d' ' -f1)
        echo "| $(basename "$f") | $size | $md5 |"
    done
} > "$MANIFEST"

log "=== MANIFEST written to $MANIFEST ==="
log "=== total size ==="
du -sh "$ATAC_DIR" "$DB_DIR" 2>&1 | tee -a "$LOG"
log "=== ALL DONE ==="
