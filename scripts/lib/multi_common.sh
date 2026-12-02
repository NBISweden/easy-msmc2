# Shared functions for the multi-individual scripts (sourced, not run).

die() { echo "ERROR: $*" >&2; exit 1; }

version_ge() { [ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -1)" = "$2" ]; }

# Put the active conda/pixi env first on PATH and add msmc-tools.
setup_path() {
    [ -n "${ENV_ACTIVATE:-}" ] && eval "$ENV_ACTIVATE"
    [ -n "${CONDA_PREFIX:-}" ] && export PATH="$CONDA_PREFIX/bin:$PATH"
    local d
    for d in "${MSMC_TOOLS_DIR:-}" "$EASY_MSMC2_DIR/tools/msmc-tools"; do
        if [ -n "$d" ] && [ -f "$d/bamCaller.py" ]; then
            export PATH="$PATH:$(cd "$d" && pwd)"; break
        fi
    done
    hash -r
    MSMC2=$(command -v msmc2 || command -v msmc2_Linux || true)
}

check_tools() {
    local t missing=()
    for t in "$@"; do command -v "$t" >/dev/null || missing+=("$t"); done
    [ -z "$MSMC2" ] && missing+=(msmc2)
    [ ${#missing[@]} -eq 0 ] || die "tools not found on PATH: ${missing[*]}
Activate the environment and set MSMC_TOOLS_DIR (see README)."
    local sv bv
    sv=$(samtools --version | head -1 | awk '{print $2}')
    bv=$(bcftools --version | head -1 | awk '{print $2}')
    version_ge "$sv" 1.10 || die "samtools >= 1.10 needed (found $sv)"
    version_ge "$bv" 1.10 || die "bcftools >= 1.10 needed (found $bv)"
    if grep -v '^#' "$SAMPLES" | awk -F'\t' '$3=="hifi"' | grep -q .; then
        version_ge "$bv" 1.13 || die "bcftools >= 1.13 needed for HiFi samples (found $bv)"
    fi
}

# Read the samples table into arrays: S_NAME S_POP S_TYPE S_R1 S_R2
read_samples() {
    S_NAME=(); S_POP=(); S_TYPE=(); S_R1=(); S_R2=()
    local name pop type r1 r2
    while IFS=$'\t' read -r name pop type r1 r2 || [ -n "$name" ]; do
        [ -z "$name" ] && continue
        case "$name" in \#*) continue ;; esac
        S_NAME+=("$name"); S_POP+=("$pop"); S_TYPE+=("$type")
        S_R1+=("$r1"); S_R2+=("${r2:--}")
    done < "$SAMPLES"
}

# Per-run paths, derived from the config
set_paths() {
    # Relative paths in the config are taken relative to the config file
    local cdir; cdir=$(dirname "$CONFIG")
    case "$SAMPLES"   in /*) ;; *) SAMPLES=$cdir/$SAMPLES ;; esac
    case "$REFERENCE" in /*) ;; *) REFERENCE=$cdir/$REFERENCE ;; esac
    case "$OUTDIR"    in /*) ;; *) OUTDIR=$cdir/$OUTDIR ;; esac
    REF_USED_FILE=$OUTDIR/reference_used.txt
    SCAF_LIST=$OUTDIR/scaffolds_min${MIN_SCAF_LEN}.txt
    LOG_DIR=$OUTDIR/logs
    if [ "${USE_MAPPABILITY_MASK}" = true ]; then RUN_TAG=map_k${K}; else RUN_TAG=nomask; fi
}
