# Configuration for the multi-individual pipeline (scripts/msmc2_multi_submit.sh).
# Copy this file, edit it, and pass it to the submit script:
#   bash scripts/msmc2_multi_submit.sh my_config.sh

# ---- Input / output ----------------------------------------------------------
SAMPLES=/path/to/samples.tsv          # one row per individual, see examples/samples.tsv
REFERENCE=/path/to/reference.fa       # reference genome (FASTA)
OUTDIR=/path/to/results/my_project    # all outputs go here

# ---- Filters -----------------------------------------------------------------
MIN_SCAF_LEN=10000000    # analyse scaffolds longer than this (bp)
MIN_MAPQ=20              # minimum mapping quality
MIN_BASEQ=20             # minimum base quality

# ---- Mappability mask ----------------------------------------------------------
# Recommended when any sample is Illumina (k=35). Optional for HiFi-only data.
USE_MAPPABILITY_MASK=true
K=35
E=1

# ---- MSMC2 ---------------------------------------------------------------------
RUN_PER_INDIVIDUAL=true   # also run MSMC2 on each individual alone (good for QC)
MSMC2_EXTRA_ARGS=""       # extra msmc2 options, e.g. "-p 1*2+25*1+1*2+1*3"

# ---- Resources -----------------------------------------------------------------
SORT_MEM=2G               # memory per samtools sort thread (4 threads)
CALL_SBATCH="-N 1 -n 1 -c 16 -t 3-00:00:00"     # per-individual mapping + calling
COMBINE_SBATCH="-N 1 -n 1 -c 36 -t 4-00:00:00"  # mask + MSMC2 runs
MAX_PARALLEL=10           # max individuals processed at the same time

# ---- Software ------------------------------------------------------------------
# Command run at the start of every job to activate the environment.
# Leave empty if you activate it before submitting (sbatch passes it on).
ENV_ACTIVATE=""
# ENV_ACTIVATE='source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate msmc2'
# ENV_ACTIVATE='eval "$(pixi shell-hook --manifest-path /path/to/easy-msmc2/pixi.toml)"'

# Folder with msmc-tools. Empty = tools/msmc-tools inside this repository.
MSMC_TOOLS_DIR=
