#!/bin/bash
# =============================================================================
# Easy MSMC2 - multiple individuals (one or more populations)
#
# Checks the inputs, prepares the reference, then submits:
#   1. a SLURM array job: mapping + calling, one task per individual
#      (scripts/msmc2_multi_call.sh)
#   2. a job that starts when all of them finish: mappability mask +
#      MSMC2 per population (scripts/msmc2_multi_combine.sh)
#
# Usage (from anywhere):
#   bash scripts/msmc2_multi_submit.sh my_config.sh            # submit to SLURM
#   bash scripts/msmc2_multi_submit.sh my_config.sh --check    # only check
#   bash scripts/msmc2_multi_submit.sh my_config.sh --local    # run here, no SLURM
#
# See examples/multi_config.sh and examples/samples.tsv.
# =============================================================================

set -euo pipefail

CONFIG=$(readlink -f "${1:?usage: msmc2_multi_submit.sh CONFIG [--check|--local]}")
MODE=${2:-submit}
EASY_MSMC2_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
export CONFIG EASY_MSMC2_DIR

source "$CONFIG"
source "$EASY_MSMC2_DIR/scripts/lib/multi_common.sh"
set_paths


# ---- Tools ---------------------------------------------------------------------
setup_path
TOOLS=(minimap2 samtools bcftools bgzip tabix bamCaller.py generate_multihetsep.py)
[ "$USE_MAPPABILITY_MASK" = true ] && TOOLS+=(genmap bedtools)
[ -s "$SAMPLES" ] || die "samples table not found: $SAMPLES"
check_tools "${TOOLS[@]}"
echo "== Tools OK (msmc2: $MSMC2) =="

# ---- Samples table ---------------------------------------------------------------
read_samples
N=${#S_NAME[@]}
[ "$N" -gt 0 ] || die "no samples in $SAMPLES"
dups=$(printf '%s\n' "${S_NAME[@]}" | sort | uniq -d)
[ -z "$dups" ] || die "duplicated sample names: $dups"

errors=0
for i in "${!S_NAME[@]}"; do
    s=${S_NAME[$i]}
    [[ "$s" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "  $s: use only letters, digits, . _ - in names" >&2; errors=1; }
    [[ "${S_POP[$i]}" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "  $s: bad population name '${S_POP[$i]}'" >&2; errors=1; }
    case "${S_TYPE[$i]}" in
        hifi)     files=(${S_R1[$i]//,/ }) ;;
        illumina) files=("${S_R1[$i]}" "${S_R2[$i]}") ;;
        *) echo "  $s: read_type must be 'hifi' or 'illumina'" >&2; errors=1; continue ;;
    esac
    for f in "${files[@]}"; do
        [ -s "$f" ] || { echo "  $s: reads not found: $f" >&2; errors=1; }
    done
done
[ "$errors" = 0 ] || die "problems in $SAMPLES (see above)"

echo "== $N individuals =="
for p in $(printf '%s\n' "${S_POP[@]}" | awk '!seen[$0]++'); do
    members=$(for i in "${!S_NAME[@]}"; do if [ "${S_POP[$i]}" = "$p" ]; then echo -n "${S_NAME[$i]} "; fi; done)
    echo "  $p: $members"
done
if printf '%s\n' "${S_TYPE[@]}" | grep -q illumina && [ "$USE_MAPPABILITY_MASK" != true ]; then
    echo "WARNING: Illumina samples without a mappability mask (USE_MAPPABILITY_MASK=false)" >&2
fi

[ "$MODE" = "--check" ] && { echo "Check finished, nothing submitted."; exit 0; }

# ---- Reference and scaffold list (done once, before the array starts) ----------
mkdir -p "$OUTDIR" "$LOG_DIR"
[ -s "$REFERENCE" ] || die "reference not found: $REFERENCE"
REF=$(readlink -f "$REFERENCE")
if [ ! -s "$REF.fai" ]; then
    if [ ! -w "$(dirname "$REF")" ]; then
        mkdir -p "$OUTDIR/reference"
        ln -sf "$REF" "$OUTDIR/reference/$(basename "$REF")"
        REF=$OUTDIR/reference/$(basename "$REF")
    fi
    [ -s "$REF.fai" ] || samtools faidx "$REF"
fi
echo "$REF" > "$REF_USED_FILE"

awk -v min="$MIN_SCAF_LEN" '$2 > min {print $1}' "$REF.fai" > "$SCAF_LIST"
[ -s "$SCAF_LIST" ] || die "no scaffolds longer than $MIN_SCAF_LEN bp"
awk -v min="$MIN_SCAF_LEN" '$2 > min {n++; s+=$2} END {
    printf "== %d scaffolds > %d bp, total %.1f Mb ==\n", n, min, s/1e6}' "$REF.fai"

# ---- Run -------------------------------------------------------------------------
if [ "$MODE" = "--local" ]; then
    for i in $(seq 1 "$N"); do
        SAMPLE_INDEX=$i bash "$EASY_MSMC2_DIR/scripts/msmc2_multi_call.sh" \
            2>&1 | tee "$LOG_DIR/call_local_$i.log"
    done
    bash "$EASY_MSMC2_DIR/scripts/msmc2_multi_combine.sh" 2>&1 | tee "$LOG_DIR/combine_local.log"
    exit 0
fi

command -v sbatch >/dev/null || die "sbatch not found; use --local to run without SLURM"

CALL_JOB=$(sbatch --parsable --array="1-${N}%${MAX_PARALLEL}" $CALL_SBATCH \
    -J msmc2_call -o "$LOG_DIR/call_%A_%a.log" \
    --export=ALL,CONFIG="$CONFIG",EASY_MSMC2_DIR="$EASY_MSMC2_DIR" \
    "$EASY_MSMC2_DIR/scripts/msmc2_multi_call.sh")
COMBINE_JOB=$(sbatch --parsable --dependency=afterok:"$CALL_JOB" $COMBINE_SBATCH \
    -J msmc2_combine -o "$LOG_DIR/combine_%j.log" \
    --export=ALL,CONFIG="$CONFIG",EASY_MSMC2_DIR="$EASY_MSMC2_DIR" \
    "$EASY_MSMC2_DIR/scripts/msmc2_multi_combine.sh")

echo "== Submitted =="
echo "  mapping + calling: job $CALL_JOB (array of $N)"
echo "  masks + MSMC2:     job $COMBINE_JOB (starts when all of $CALL_JOB succeed)"
echo "  logs: $LOG_DIR"
