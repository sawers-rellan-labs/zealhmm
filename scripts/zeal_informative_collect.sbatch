#!/bin/bash
#SBATCH --job-name=zeal_informative_collect
#SBATCH --account=maize_cpu
#SBATCH --partition=compute_partners
#SBATCH --qos=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/share/maize/frodrig4/zealhmm_jobs/informative_cross/collect_%j.log
# Inputs of the ZEAL informative-grid cross (scripts/zeal_informative_cross.R), collected from the zealgt outputs:
#   informative_sites.tsv.gz  distinct chrom, pos, ref, alt of the informative set (Zx/Zv donors' own markers, run
#                             2026-11-16, plus the Zd/Zl/Zh taxon union markers)
#   segments.tsv.gz           every donor's RTIGER segments (Zx/Zv informative run, Zd/Zl/Zh union run)
#   pipeline_grid/            the pipeline's chr<N>.grid.tsv and each donor's chr10 rqtl.csv header, for the checks
#   contigs.txt               ##contig header lines, chr1 to chr10 with their B73 v5 lengths, for the output VCF
# Submit: ssh hazel 'sbatch' < scripts/zeal_informative_collect.sbatch
set -euo pipefail

Z=/rsstu/users/r/rrellan/BZea/ZEAL
SHEET=$Z/union_markers/samplesheets/samplesheet.counts.markers.csv
OWN=$Z/informative_markers/counts
UNI=$Z/union_markers/markers/counts
OUT=/share/maize/frodrig4/zealhmm_jobs/informative_cross
mkdir -p "$OUT/pipeline_grid"

log() { printf '%s INFO zeal_informative_collect: %s\n' "$(date '+%F %T')" "$*" >&2; }

DONORS=$(tail -n +2 "$SHEET" | cut -d, -f1 | tr -d '"' | sort -u)
log "donors: $(echo "$DONORS" | wc -l)"

# the marker files of the informative set: each Zx/Zv donor's own markers, one copy of each Zd/Zl/Zh taxon union
FILES=$OUT/marker_files.txt
: > "$FILES"
for t in Zd Zl Zh; do
    d=$(echo "$DONORS" | grep "^$t\." | head -1)
    for c in $(seq 1 10); do echo "$UNI/$d/chr$c/$t.chr$c.union_markers.vcf" >> "$FILES"; done
done
for d in $(echo "$DONORS" | grep -E '^Z[xv]\.'); do
    for c in $(seq 1 10); do echo "$OWN/$d/chr$c/$d.chr$c.own_markers.vcf" >> "$FILES"; done
done
log "marker files: $(wc -l < "$FILES")"

# distinct sites
xargs cat < "$FILES" | grep -v '^#' | cut -f1,2,4,5 | sort -u -k1,1V -k2,2n -k3,3 -k4,4 |
    { printf 'chrom\tpos\tref\talt\n'; cat; } | gzip > "$OUT/informative_sites.tsv.gz"
log "informative sites: $(($(zcat "$OUT/informative_sites.tsv.gz" | wc -l) - 1))"

# segments, one table with the donor
{
    printf 'donor\tchrom\tstart\tend\tline\tstate\n'
    for d in $DONORS; do
        case $d in Z[xv].*) A=$Z/informative_markers/ancestry ;; *) A=$Z/union_markers/ancestry ;; esac
        for c in $(seq 1 10); do
            grep -v '^#' "$A/$d.chr$c.segments.bed" | awk -v d="$d" 'BEGIN{OFS="\t"} {print d, $0}'
        done
    done
} | gzip > "$OUT/segments.tsv.gz"
log "segment rows: $(($(zcat "$OUT/segments.tsv.gz" | wc -l) - 1))"

# the pipeline's grids and each donor's chr10 R/qtl header (its lines), for the checks
cp "$Z"/informative_markers/ancestry/chr*.grid.tsv "$OUT/pipeline_grid/"
for d in $DONORS; do
    case $d in Z[xv].*) A=$Z/informative_markers/ancestry ;; *) A=$Z/union_markers/ancestry ;; esac
    head -1 "$A/$d.chr10.rqtl.csv" | awk -v d="$d" '{print d "," $0}'
done > "$OUT/pipeline_grid/chr10_rqtl_headers.csv"

# contig lines with the B73 v5 lengths, chr1 to chr10, from the reference index
awk '$1 ~ /^chr([1-9]|10)$/ {print "##contig=<ID=" $1 ",length=" $2 ",assembly=Zm-B73-REFERENCE-NAM-5.0>"}' \
    "$Z/reference/Zm-B73-REFERENCE-NAM-5.0.fa.fai" > "$OUT/contigs.txt"
log "contig lines: $(wc -l < "$OUT/contigs.txt")"
log "done"
