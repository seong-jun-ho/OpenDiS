#!/bin/bash
# The MOOSE app of the DDM (app/ sources, build_moose.sh) in its conda environment.   (12/23/2026)
#   moose_fe.sh <deck.i> [MOOSE command-line arguments]          (= DDM_MOOSE_CMD of ddm_std_moose, set by run_moose.py)
#   DDM_MOOSE_APP    the executable            [$HOME/moose_dev/ddm_fe/ddm_fe-opt]
#   DDM_MOOSE_CONDA  Miniforge                 [$HOME/miniforge];   DDM_MOOSE_ENV  conda environment  [moose]
# no "set -u": the conda activation scripts of moose-dev read unset variables
source "${DDM_MOOSE_CONDA:-$HOME/miniforge}/etc/profile.d/conda.sh" || { echo "no conda at ${DDM_MOOSE_CONDA:-$HOME/miniforge}"; exit 1; }
conda activate "${DDM_MOOSE_ENV:-moose}" || { echo "conda activate ${DDM_MOOSE_ENV:-moose} failed"; exit 1; }
D=$1; shift
exec "${DDM_MOOSE_APP:-$HOME/moose_dev/ddm_fe/ddm_fe-opt}" -i "$D" "$@"
