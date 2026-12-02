#!/bin/bash
# =============================================================================
# Easy MSMC2 - multiple individuals, step 2: masks + MSMC2 per population.
# Normally submitted by scripts/msmc2_multi_submit.sh after all individuals
# have been mapped and called.
#
# For each population, MSMC2 is run on all its individuals together using
# the two haplotypes WITHIN each individual (-I 0-1,2-3,...). These pairs do
# not need phased data, so the unphased VCFs are used as they are
# (generate_multihetsep.py --as_phased; see README).
# =============================================================================

set -euo pipefail

: "${CONFIG:?CONFIG not set (run through msmc2_multi_submit.sh)}"
: "${EASY_MSMC2_DIR:?EASY_MSMC2_DIR not set (run through msmc2_multi_submit.sh)}"
source "$CONFIG"
source "$EASY_MSMC2_DIR/scripts/lib/multi_common.sh"
set_paths
setup_path

THREADS=${SLURM_CPUS_PER_TASK:-8}
REF=$(cat "$REF_USED_FILE")
read_samples

MAP_DIR=$OUTDIR/mappability
IN_DIR=$OUTDIR/msmc2_input
RES_DIR=$OUTDIR/msmc2_output
mkdir -p "$IN_DIR" "$RES_DIR"

# ---- Mappability mask (optional) ------------------------------------------------
if [ "$USE_MAPPABILITY_MASK" = true ]; then
    mkdir -p "$MAP_DIR"
    SUBSET=$MAP_DIR/subset.fa
    GM_IDX=$MAP_DIR/genmap_index
    GM_OUT=$MAP_DIR/genmap_k${K}_e${E}
    MAP_BED=$MAP_DIR/mappable_k${K}_e${E}.bed

    if [ ! -s "$MAP_BED" ]; then
        echo "== Mappability mask (k=$K, e=$E) =="
        [ -s "$SUBSET.fai" ] || {
            xargs samtools faidx "$REF" < "$SCAF_LIST" > "$SUBSET"
            samtools faidx "$SUBSET"
        }
        [ -d "$GM_IDX" ] || genmap index -F "$SUBSET" -I "$GM_IDX"
        genmap map -K "$K" -E "$E" -I "$GM_IDX" -O "$GM_OUT" -bg -T "$THREADS"
        awk -v k="$K" 'BEGIN{OFS="\t"} $4 >= 1.0 {print $1, $2, $3+k-1}' "$GM_OUT.bedgraph" \
          | sort -k1,1 -k2,2n | bedtools merge -i - > "$MAP_BED"
    fi
    while read -r scaffold; do
        M=$MAP_DIR/$scaffold.k${K}.mask.bed.gz
        [ -s "$M" ] || awk -v s="$scaffold" 'BEGIN{OFS="\t"} $1==s' "$MAP_BED" | bgzip -c > "$M"
    done < "$SCAF_LIST"
fi

# ---- Per population: input files + MSMC2 ----------------------------------------
POPS=$(printf '%s\n' "${S_POP[@]}" | awk '!seen[$0]++')

for pop in $POPS; do
    MEMBERS=()
    for i in "${!S_NAME[@]}"; do
        if [ "${S_POP[$i]}" = "$pop" ]; then MEMBERS+=("${S_NAME[$i]}"); fi
    done
    n=${#MEMBERS[@]}
    echo "== Population $pop: $n individuals (${MEMBERS[*]}) =="
    printf '%s\n' "${MEMBERS[@]}" > "$IN_DIR/${pop}.individuals.txt"

    INPUTS=()
    while read -r scaffold; do
        # Use a scaffold only if every individual of the population has calls for it
        ok=true
        for s in "${MEMBERS[@]}"; do
            [ -s "$OUTDIR/samples/$s/calls/.$scaffold.done" ] || ok=false
        done
        if [ "$ok" != true ]; then
            echo "  $scaffold: missing in at least one individual, excluded" >&2
            continue
        fi

        MASKS=(); VCFS=()
        for s in "${MEMBERS[@]}"; do
            MASKS+=(--mask "$OUTDIR/samples/$s/calls/$s.$scaffold.mask.bed.gz")
            VCFS+=("$OUTDIR/samples/$s/calls/$s.$scaffold.vcf.gz")
        done
        if [ "$USE_MAPPABILITY_MASK" = true ]; then
            MASKS+=(--mask "$MAP_DIR/$scaffold.k${K}.mask.bed.gz")
        fi

        OUT=$IN_DIR/${pop}_${RUN_TAG}.$scaffold.multihetsep.txt
        generate_multihetsep.py --as_phased --chr "$scaffold" "${MASKS[@]}" "${VCFS[@]}" \
            > "$OUT" 2> >(grep -v "considered as phased" >&2)

        if [ -s "$OUT" ]; then
            INPUTS+=("$OUT")
            echo "  $scaffold: $(wc -l < "$OUT") segregating sites"
        else
            echo "  $scaffold: no segregating sites, excluded" >&2
        fi
    done < "$SCAF_LIST"

    [ ${#INPUTS[@]} -gt 0 ] || { echo "  no usable input for $pop, skipping" >&2; continue; }

    # Haplotype pairs within each individual: 0-1,2-3,...
    PAIRS=$(for j in $(seq 0 $((n - 1))); do echo -n "$((2*j))-$((2*j+1)),"; done)
    PAIRS=${PAIRS%,}

    echo "  MSMC2 (-I $PAIRS) on ${#INPUTS[@]} scaffolds"
    "$MSMC2" -t "$THREADS" -I "$PAIRS" $MSMC2_EXTRA_ARGS \
        -o "$RES_DIR/${pop}_${RUN_TAG}" "${INPUTS[@]}" > "$RES_DIR/${pop}_${RUN_TAG}.stdout" 2>&1
    echo "  -> $RES_DIR/${pop}_${RUN_TAG}.final.txt"

    # Each individual alone, on the same sites, for comparison
    if [ "$RUN_PER_INDIVIDUAL" = true ] && [ "$n" -gt 1 ]; then
        mkdir -p "$RES_DIR/per_individual"
        for j in $(seq 0 $((n - 1))); do
            s=${MEMBERS[$j]}
            "$MSMC2" -t "$THREADS" -I "$((2*j))-$((2*j+1))" $MSMC2_EXTRA_ARGS \
                -o "$RES_DIR/per_individual/${pop}_${s}_${RUN_TAG}" "${INPUTS[@]}" \
                > "$RES_DIR/per_individual/${pop}_${s}_${RUN_TAG}.stdout" 2>&1
            echo "  -> per_individual/${pop}_${s}_${RUN_TAG}.final.txt"
        done
    fi
done

echo "== Done. Results in $RES_DIR =="
