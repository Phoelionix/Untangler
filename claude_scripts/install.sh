#!/usr/bin/env bash
# Installs the Python packages Untangler needs, plus PyMOL (used by compare_connectivity.py for images).
#
#   bash install.sh [python]        # python defaults to python3; it must be Python 3.12
#
# Packages go into a virtual environment, untangler_venv/, in the Untangler folder.
# Set UNTANGLER_VENV=/other/path to put it elsewhere, or UNTANGLER_VENV="" to install
# straight into the python you pass.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

PYTHON=${1:-python3}
VENV=${UNTANGLER_VENV-untangler_venv}

command -v "$PYTHON" >/dev/null || { echo "ERROR: $PYTHON not found"; exit 1; }
if ! "$PYTHON" -c 'import sys; sys.exit(sys.version_info[:2] != (3, 12))'; then
    echo "ERROR: these package versions need Python 3.12; $PYTHON is $("$PYTHON" --version 2>&1)."
    echo "       Pass a Python 3.12 interpreter, e.g.: bash install.sh python3.12"
    exit 1
fi

if [ -n "$VENV" ]; then
    [ -x "$VENV/bin/python" ] || { echo "Creating virtual environment $VENV"; "$PYTHON" -m venv "$VENV"; }
    PYTHON="$VENV/bin/python"
fi

"$PYTHON" -m pip install --upgrade pip
"$PYTHON" -m pip install -r requirements.txt
"$PYTHON" -c "import numpy, scipy, Bio, pulp, matplotlib, psutil"
echo "Python packages installed."

if ! "$PYTHON" -c "import pymol" 2>/dev/null; then
    echo -e "\033[1;31mPyMOL is not installed. It needs to be for compare_connectivity.py to draw images:\033[0m"
    echo -e "\033[1;31m  $PYTHON -m pip install pymol-open-source\033[0m"
fi

# Untangler also calls these programs, which pip cannot install.
missing=()
for tool in phenix.geometry_minimization phenix.molprobity tcsh gnuplot; do
    command -v "$tool" >/dev/null || missing+=("$tool")
done
if [ ${#missing[@]} -gt 0 ]; then
    echo
    echo "WARNING: not found on your PATH: ${missing[*]}"
    echo "  Install Phenix (https://phenix-online.org) and source its phenix_env.sh, and install tcsh and gnuplot."
fi

echo
echo "to test, run $PYTHON claude_scripts/compare_connectivity.py data/synthetic/longrangetraps.pdb data/synthetic/best.pdb"
