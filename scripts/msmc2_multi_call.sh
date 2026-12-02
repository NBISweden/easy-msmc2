#!/bin/bash
# =============================================================================
# Easy MSMC2 - multiple individuals, step 1: mapping + calling for ONE individual.
# Normally submitted by scripts/msmc2_multi_submit.sh as a SLURM array job;
# the array index picks the row of the samples table.
# =============================================================================

set -euo pipefail

: "${CONFIG:?CONFIG not set (run through msmc2_multi_submit.sh)}"
: "${EASY_MSMC2_DIR:?EASY_MSMC2_DIR not set (run through msmc2_multi_submit.sh)}"
source "$CONFIG"
source "$EASY_MSMC2_DIR/scripts/lib/multi_common.sh"
set_paths
setup_path

THREADS=${SLURM_CPUS_PER_TASK:-8}
IDX=${SAMPLE_INDEX:-${SLURM_ARRAY_TASK_ID:?no SAMPLE_INDEX or SLURM_ARRAY_TASK_ID}}

read_samples
i=$((IDX - 1))
[ "$i" -ge 0 ] && [ "$i" -lt ${#S_NAME[@]} ] || die "sample index $IDX out of range"
SAMPLE=${S_NAME[$i]}; TYPE=${S_TYPE[$i]}
REF=$(cat "$REF_USED_FILE")

SDIR=$OUTDIR/samples/$SAMPLE
mkdir -p "$SDIR/bam" "$SDIR/calls"
echo "== $SAMPLE ($TYPE, population ${S_POP[$i]}) =="

# ---- Mapping ---------------------------------------------------------------------
BAM=$SDIR/bam/$SAMPLE.bam
if [ -s "$BAM.csi" ]; then
    echo "== Mapping: $BAM exists, skipping =="
else
    if [ "$TYPE" = hifi ]; then
        PRESET=map-hifi; PL=PACBIO; READS=(${S_R1[$i]//,/ })
    else
        PRESET=sr; PL=ILLUMINA; READS=("${S_R1[$i]}" "${S_R2[$i]}")
    fi
    echo "== Mapping ($PRESET) =="
    minimap2 -t "$THREADS" -ax "$PRESET" \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:${PL}" \
        "$REF" "${READS[@]}" \
      | samtools sort -@ 4 -m "$SORT_MEM" -T "$SDIR/bam/tmp_$SAMPLE" -o "$BAM" -
    samtools index -c -@ 4 "$BAM"
fi

# ---- Variant calling + coverage mask, per scaffold --------------------------------
PRESET_OPT=()
[ "$TYPE" = hifi ] && PRESET_OPT=(-X pacbio-ccs)

echo "== Variant calling =="
while read -r scaffold; do
    DONE=$SDIR/calls/.$scaffold.done
    if [ -s "$DONE" ]; then echo "  $scaffold: done, skipping"; continue; fi

    MEANCOV=$(samtools depth -r "$scaffold" "$BAM" \
        | awk '{s+=$3} END {if (NR==0) print 0; else printf "%.2f", s/NR}')
    if awk -v c="$MEANCOV" 'BEGIN{exit !(c < 1)}'; then
        echo "  $scaffold: mean coverage $MEANCOV, skipping" >&2
        continue
    fi

    bcftools mpileup -Ou "${PRESET_OPT[@]}" -r "$scaffold" \
            -q "$MIN_MAPQ" -Q "$MIN_BASEQ" -a FORMAT/DP \
            -f "$REF" "$BAM" \
      | bcftools call -c -V indels \
      | bamCaller.py "$MEANCOV" "$SDIR/calls/$SAMPLE.$scaffold.mask.bed.gz" \
      | bgzip -c > "$SDIR/calls/$SAMPLE.$scaffold.vcf.gz"

    echo "$scaffold $MEANCOV" > "$DONE"
    echo "  $scaffold: mean coverage $MEANCOV"
done < "$SCAF_LIST"

cat "$SDIR"/calls/.*.done > "$SDIR/mean_coverage.txt" 2>/dev/null || true
echo "== $SAMPLE done =="
