#!/bin/bash
#SBATCH -J moose_build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH -o moose_build.%j.out
#SBATCH -e moose_build.%j.out
#
# MOOSE for the DDM's FE backend "moose" (no root needed).   (12/23/2026)
# The steps of 규장 선배's fe_moose/build/get_moose_1.sh, get_moose_2.sh and build_app.sh:
#   1. Miniforge into $MINIFORGE, MOOSE source into $MOOSE_DEV/moose at the commit his app was written against
#   2. conda environment "moose" with the moose-dev package that this source asks for (conda/moose-dev/meta.yaml)
#   3. the app $MOOSE_DEV/ddm_fe/ddm_fe-opt: MOOSE's stork template + solid_mechanics + app/ of this folder
#      (DdmExchange, ExchangePrestressEigenstrain, DdmExchangeLoad, HourglassStiffnessHex8)
#   MOOSE_DEV=$HOME/moose_dev MINIFORGE=$HOME/miniforge JOBS=3 sbatch build_moose.sh     (or bash build_moose.sh)
# Measured on TGM (12/23, 3 cores): 51 min in all; Miniforge + env 9.0 GB, MOOSE source + build 1.6 GB.
# Point run_moose.py at the result with DDM_MOOSE_APP=$MOOSE_DEV/ddm_fe/ddm_fe-opt, DDM_MOOSE_CONDA=$MINIFORGE
# (the defaults are exactly these with the default MOOSE_DEV and MINIFORGE).
# Run again after a change in app/: steps 1-2 are skipped when done, step 3 copies the sources and rebuilds.
# no "set -u": the conda activation scripts of moose-dev read unset variables
H=$(cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}" && pwd)
[ -f "$H/build_moose.sh" ] || H=$(cd "$(dirname "$0")" && pwd)
MD=${MOOSE_DEV:-$HOME/moose_dev}
MF=${MINIFORGE:-$HOME/miniforge}
COMMIT=3904c64d                     # MOOSE master of 2026-11-18, moose-dev 2026.11.09
mkdir -p "$MD" && cd "$MD" || exit 1
echo "host $(hostname)  $(date)  MOOSE_DEV=$MD  MINIFORGE=$MF"

# ---- 1. Miniforge + source
if [ ! -x "$MF/bin/conda" ]; then
    curl -fsSL -o Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh || { echo "MINIFORGE DOWNLOAD FAILED"; exit 1; }
    bash Miniforge3.sh -b -p "$MF" || { echo "MINIFORGE INSTALL FAILED"; exit 1; }
fi
# channels in Miniforge's own .condarc: the user's ~/.condarc is left alone
"$MF/bin/conda" config --file "$MF/.condarc" --add channels https://conda.software.inl.gov/public
"$MF/bin/conda" config --file "$MF/.condarc" --set auto_activate false
if [ ! -d moose ]; then
    git clone --filter=blob:none --no-checkout https://github.com/idaholab/moose.git || { echo "CLONE FAILED"; exit 1; }
fi
(cd moose && git checkout -q $COMMIT && git log -1 --format='moose %H %cd') || { echo "CHECKOUT $COMMIT FAILED"; exit 1; }

# ---- 2. conda environment
V=$(sed -n 's/.*set version = "\(.*\)".*/\1/p' "$MD/moose/conda/moose-dev/meta.yaml" | head -1)
[ -n "$V" ] || { echo "cannot read the moose-dev version"; exit 1; }
if ! "$MF/bin/conda" env list | grep -q "^moose "; then
    "$MF/bin/conda" create -y -n moose "moose-dev=$V" > "$MD/env_create.log" 2>&1 || { tail -30 "$MD/env_create.log"; echo "ENV CREATE FAILED"; exit 1; }
fi
source "$MF/etc/profile.d/conda.sh"
conda activate moose || { echo "ACTIVATE FAILED"; exit 1; }

# ---- 3. the app
if [ ! -d ddm_fe ]; then
    ./moose/scripts/stork.sh DdmFe > stork.log 2>&1 || { tail -5 stork.log; echo "stork failed"; exit 1; }
    sed -i 's/^SOLID_MECHANICS *:= no/SOLID_MECHANICS             := yes/' ddm_fe/Makefile
fi
grep -q "^SOLID_MECHANICS *:= yes" ddm_fe/Makefile || { echo "SOLID_MECHANICS not enabled in ddm_fe/Makefile"; exit 1; }
cp -r "$H"/app/include/. ddm_fe/include/ && cp -r "$H"/app/src/. ddm_fe/src/ || exit 1
cd ddm_fe && MOOSE_DIR=$MD/moose make -j ${JOBS:-3} > build.log 2>&1 || { grep -m10 -B2 -A6 "error" build.log; echo "BUILD FAILED"; exit 1; }
ls -la ddm_fe-opt && echo "MOOSE APP BUILD OK $(date)"
