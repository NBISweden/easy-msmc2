#!/bin/bash
# Install msmc-tools (bamCaller.py, generate_multihetsep.py, ...) into tools/msmc-tools.
# These helper scripts are not on conda, so they are cloned from GitHub.
#
# Usage (from the repository folder):  bash scripts/install_msmc_tools.sh

set -euo pipefail

REPO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DEST=$REPO_DIR/tools/msmc-tools

if [ -d "$DEST/.git" ]; then
    echo "Updating msmc-tools in $DEST"
    git -C "$DEST" pull --ff-only
else
    echo "Cloning msmc-tools into $DEST"
    mkdir -p "$REPO_DIR/tools"
    git clone https://github.com/stschiff/msmc-tools.git "$DEST"
fi

chmod +x "$DEST"/*.py

echo
echo "Done. In the pipeline scripts, set:"
echo "  MSMC_TOOLS_DIR=$DEST"
