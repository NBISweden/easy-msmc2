#!/bin/bash
#SBATCH -J msmc2_hifi
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 36
#SBATCH -t 6-24:00:00
#SBATCH -o msmc2_hifi_%j.log

# =============================================================================
# Easy MSMC2 "pipeline" - PacBio HiFi reads, single diploid sample
#
#   HiFi reads + reference  ->  minimap2 (map-hifi)  ->  per-scaffold
#   bcftools calls + coverage mask  ->  [optional GenMap mask]  ->  MSMC2
#
# THIS WAS DESIGNED FOR SYSTEMS RUNNING SLURM
# BUT I AM SURE YOU CAN ADAPT IT TO YOUR OWN NON-SLURM SYSTEMS
#
# Usage:
#   1. Edit the CONFIG block below.
#   2. Check tools:   CHECK_ONLY=1 bash scripts/msmc2_hifi.sh
#   3. Submit:        sbatch scripts/msmc2_hifi.sh
#
# Finished steps are skipped on re-run (delete their outputs to redo them).
# =============================================================================

set -euo pipefail

# ------------------------------- EDIT THIS BLOCK -----------------------------
SAMPLE=my_sample                          # prefix for all output files
REFERENCE=/path/to/reference.fa           # reference genome (FASTA)
HIFI_READS=(/path/to/hifi_reads.fastq.gz) # one or more FASTQ(.gz) files, e.g.
                                          # (run1.fastq.gz run2.fastq.gz)
OUTDIR=/path/to/results/${SAMPLE}         # all outputs go here

MIN_SCAF_LEN=10000000    # analyse scaffolds longer than this (bp)
MIN_MAPQ=20              # minimum mapping quality
MIN_BASEQ=20             # minimum base quality

USE_MAPPABILITY_MASK=false   # optional for HiFi (see README)
K=150                        # GenMap k-mer length, if the mask is used
E=1                          # GenMap mismatches

THREADS=${SLURM_CPUS_PER_TASK:-8}
SORT_MEM=2G              # memory per samtools sort thread (4 threads)

# Software environment: activate it before running/submitting, or uncomment one:
# source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate msmc2
# eval "$(pixi shell-hook --manifest-path /path/to/msmc2-pipeline/pixi.toml)"

# Folder with msmc-tools (bamCaller.py, generate_multihetsep.py).
# If left empty, tools/msmc-tools in the repository is used when the script is
# run or submitted from the repository folder.
MSMC_TOOLS_DIR=
# -----------------------------------------------------------------------------



# ---- Environment checks -----------------------------------------------------
# Put the active conda/pixi env first on PATH so older copies of tools
# elsewhere (e.g. ~/bin, ~/.pixi/bin) are not picked up by mistake.
[ -n "${CONDA_PREFIX:-}" ] && export PATH="$CONDA_PREFIX/bin:$PATH"
for d in "$MSMC_TOOLS_DIR" \
         "$(dirname "${BASH_SOURCE[0]}")/../tools/msmc-tools" \
         "${SLURM_SUBMIT_DIR:-$PWD}/tools/msmc-tools"; do
    if [ -n "$d" ] && [ -f "$d/bamCaller.py" ]; then
        export PATH="$PATH:$(cd "$d" && pwd)"; break
    fi
done
hash -r

# The msmc2 binary is called msmc2 or msmc2_Linux depending on how it was installed
MSMC2=$(command -v msmc2 || command -v msmc2_Linux || true)

TOOLS=(minimap2 samtools bcftools bgzip tabix bamCaller.py generate_multihetsep.py)
[ "$USE_MAPPABILITY_MASK" = true ] && TOOLS+=(genmap bedtools)
missing=()
for t in "${TOOLS[@]}"; do command -v "$t" >/dev/null || missing+=("$t"); done
[ -z "$MSMC2" ] && missing+=(msmc2)
if [ ${#missing[@]} -gt 0 ]; then
    echo "ERROR: tools not found on PATH: ${missing[*]}" >&2
    echo "Activate the msmc2 environment and set MSMC_TOOLS_DIR (see README)." >&2
    exit 1
fi

version_ge() { [ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -1)" = "$2" ]; }
BCF_V=$(bcftools --version | head -1 | awk '{print $2}')
SAM_V=$(samtools --version | head -1 | awk '{print $2}')
version_ge "$BCF_V" 1.13 || { echo "ERROR: bcftools >= 1.13 needed (found $BCF_V)" >&2; exit 1; }
version_ge "$SAM_V" 1.10 || { echo "ERROR: samtools >= 1.10 needed (found $SAM_V)" >&2; exit 1; }

echo "== Tools =="
for t in minimap2 samtools bcftools; do echo "  $t: $(command -v $t)"; done
echo "  samtools $SAM_V, bcftools $BCF_V, minimap2 $(minimap2 --version)"
echo "  msmc2: $MSMC2"
echo "  msmc-tools: $(dirname "$(command -v bamCaller.py)")"

if [ "${CHECK_ONLY:-0}" = 1 ]; then echo "All tools found."; exit 0; fi

# ---- Input checks -----------------------------------------------------------
[ -s "$REFERENCE" ] || { echo "ERROR: reference not found: $REFERENCE" >&2; exit 1; }
for r in "${HIFI_READS[@]}"; do
    [ -s "$r" ] || { echo "ERROR: reads not found: $r" >&2; exit 1; }
done

BAM_DIR=$OUTDIR/bam
CALL_DIR=$OUTDIR/calls
MAP_DIR=$OUTDIR/mappability
IN_DIR=$OUTDIR/msmc2_input
RES_DIR=$OUTDIR/msmc2_output
mkdir -p "$BAM_DIR" "$CALL_DIR" "$IN_DIR" "$RES_DIR"

# ---- 1. Reference index and scaffold list -----------------------------------
# If the reference folder is not writable, index a symlink inside OUTDIR instead
if [ ! -s "${REFERENCE}.fai" ]; then
    if [ ! -w "$(dirname "$REFERENCE")" ]; then
        mkdir -p "$OUTDIR/reference"
        ln -sf "$(readlink -f "$REFERENCE")" "$OUTDIR/reference/$(basename "$REFERENCE")"
        REFERENCE=$OUTDIR/reference/$(basename "$REFERENCE")
    fi
    [ -s "${REFERENCE}.fai" ] || samtools faidx "$REFERENCE"
fi

SCAF_LIST=$OUTDIR/scaffolds_min${MIN_SCAF_LEN}.txt
awk -v min="$MIN_SCAF_LEN" '$2 > min {print $1}' "${REFERENCE}.fai" > "$SCAF_LIST"
N_SCAF=$(wc -l < "$SCAF_LIST")
[ "$N_SCAF" -gt 0 ] || { echo "ERROR: no scaffolds longer than $MIN_SCAF_LEN bp" >&2; exit 1; }
awk -v min="$MIN_SCAF_LEN" '$2 > min {n++; s+=$2} END {
    printf "== %d scaffolds > %d bp, total %.1f Mb ==\n", n, min, s/1e6}' "${REFERENCE}.fai"

# ---- 2. Mapping -------------------------------------------------------------
BAM=$BAM_DIR/$SAMPLE.bam
if [ -s "$BAM.csi" ]; then
    echo "== Mapping: $BAM exists, skipping =="
else
    echo "== Mapping HiFi reads =="
    minimap2 -t "$THREADS" -ax map-hifi \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:PACBIO" \
        "$REFERENCE" "${HIFI_READS[@]}" \
      | samtools sort -@ 4 -m "$SORT_MEM" -T "$BAM_DIR/tmp_$SAMPLE" -o "$BAM" -
    # CSI index: works for scaffolds > 512 Mb, unlike .bai
    samtools index -c -@ 4 "$BAM"
fi

# ---- 3. Variant calling + coverage mask, per scaffold ------------------------
echo "== Variant calling =="
while read -r scaffold; do
    DONE=$CALL_DIR/.$scaffold.done
    if [ -s "$DONE" ]; then echo "  $scaffold: done, skipping"; continue; fi

    MEANCOV=$(samtools depth -r "$scaffold" "$BAM" \
        | awk '{s+=$3} END {if (NR==0) print 0; else printf "%.2f", s/NR}')
    if awk -v c="$MEANCOV" 'BEGIN{exit !(c < 1)}'; then
        echo "  $scaffold: mean coverage $MEANCOV, skipping" >&2
        continue
    fi

    # -X pacbio-ccs: bcftools error model for HiFi; later options override it
    bcftools mpileup -Ou -X pacbio-ccs -r "$scaffold" \
            -q "$MIN_MAPQ" -Q "$MIN_BASEQ" -a FORMAT/DP \
            -f "$REFERENCE" "$BAM" \
      | bcftools call -c -V indels \
      | bamCaller.py "$MEANCOV" "$CALL_DIR/$SAMPLE.$scaffold.mask.bed.gz" \
      | bgzip -c > "$CALL_DIR/$SAMPLE.$scaffold.vcf.gz"

    echo "$scaffold $MEANCOV" > "$DONE"
    echo "  $scaffold: mean coverage $MEANCOV"
done < "$SCAF_LIST"

cat "$CALL_DIR"/.*.done > "$OUTDIR/mean_coverage.txt" 2>/dev/null || true

# ---- 4. Mappability mask (optional) ------------------------------------------
if [ "$USE_MAPPABILITY_MASK" = true ]; then
    mkdir -p "$MAP_DIR"
    SUBSET=$MAP_DIR/${SAMPLE}_subset.fa
    GM_IDX=$MAP_DIR/genmap_index
    GM_OUT=$MAP_DIR/genmap_k${K}_e${E}
    MAP_BED=$MAP_DIR/${SAMPLE}_mappable_k${K}_e${E}.bed

    if [ ! -s "$MAP_BED" ]; then
        echo "== Mappability mask (k=$K, e=$E) =="
        [ -s "$SUBSET.fai" ] || {
            xargs samtools faidx "$REFERENCE" < "$SCAF_LIST" > "$SUBSET"
            samtools faidx "$SUBSET"
        }
        [ -d "$GM_IDX" ] || genmap index -F "$SUBSET" -I "$GM_IDX"
        genmap map -K "$K" -E "$E" -I "$GM_IDX" -O "$GM_OUT" -bg -T "$THREADS"

        # keep uniquely mappable k-mers, extend each to cover all k bases
        awk -v k="$K" 'BEGIN{OFS="\t"} $4 >= 1.0 {print $1, $2, $3+k-1}' "$GM_OUT.bedgraph" \
          | sort -k1,1 -k2,2n | bedtools merge -i - > "$MAP_BED"
    fi

    while read -r scaffold; do
        awk -v s="$scaffold" 'BEGIN{OFS="\t"} $1==s' "$MAP_BED" \
          | bgzip -c > "$MAP_DIR/$SAMPLE.$scaffold.k${K}.mask.bed.gz"
    done < "$SCAF_LIST"
    RUN_TAG=map_k${K}
else
    RUN_TAG=nomask
fi

# ---- 5. MSMC2 input files ----------------------------------------------------
echo "== MSMC2 inputs ($RUN_TAG) =="
INPUTS=()
while read -r scaffold; do
    [ -s "$CALL_DIR/.$scaffold.done" ] || continue
    MASKS=(--mask "$CALL_DIR/$SAMPLE.$scaffold.mask.bed.gz")
    [ "$USE_MAPPABILITY_MASK" = true ] && \
        MASKS+=(--mask "$MAP_DIR/$SAMPLE.$scaffold.k${K}.mask.bed.gz")

    OUT=$IN_DIR/${SAMPLE}_${RUN_TAG}.$scaffold.multihetsep.txt
    generate_multihetsep.py --chr "$scaffold" "${MASKS[@]}" \
        "$CALL_DIR/$SAMPLE.$scaffold.vcf.gz" > "$OUT"

    if [ -s "$OUT" ]; then
        INPUTS+=("$OUT")
        echo "  $scaffold: $(wc -l < "$OUT") segregating sites"
    else
        echo "  $scaffold: no segregating sites, excluded" >&2
    fi
done < "$SCAF_LIST"

[ ${#INPUTS[@]} -gt 0 ] || { echo "ERROR: no usable MSMC2 input files" >&2; exit 1; }

# ---- 6. MSMC2 ----------------------------------------------------------------
echo "== Running MSMC2 on ${#INPUTS[@]} scaffolds =="
"$MSMC2" -t "$THREADS" -o "$RES_DIR/${SAMPLE}_${RUN_TAG}" "${INPUTS[@]}"

echo "== Done: $RES_DIR/${SAMPLE}_${RUN_TAG}.final.txt =="
