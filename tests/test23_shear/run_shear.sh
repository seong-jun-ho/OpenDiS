#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --job-name=t23_shear
#SBATCH --time=02:00:00
#SBATCH -o shear.%j.out
#SBATCH -e shear.%j.err
#
# Section 3.1, one run: one edge dislocation walked across a sheared box.
# A directory of its own, nothing to wait for.
#
#   SPIN=1 EFFSLIP=1.6 KEEP_STRESS=1 sbatch run_shear.sh spin1_r16
#
#   (11/26/2026, junho)
export LANG=en_US.UTF-8
source /etc/profile.d/modules.sh
module purge
module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024
export PATH=/TGM/local/bin:$PATH
export OMP_NUM_THREADS=1
unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE \
      SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE SLURM_NODELIST SLURM_JOB_NODELIST
export MPI_LOCALNRANKS=1

C=/home/wnswjswk1/Codes/OpenDiS_new/tests/test23_shear
TAG=${1:-spin1_r16}
SPIN=${SPIN:-1}
D=$C/_run_$TAG

echo "host=$(hostname)  abaqus=$(which abaqus || echo NONE)"
echo "tag=$TAG  SPIN=$SPIN  EFFSLIP=${EFFSLIP:-1.6}"

rm -rf "$D"
mkdir -p "$D/ABAQUS" || exit 1
cp "$C/test_shear_glide.py" "$D/" || exit 1
for f in shear_spin$SPIN.inp FEM_deltaU.txt surface_elements.txt \
         OriginalCoordNodes.txt; do
  cp "$C/ABAQUS/$f" "$D/ABAQUS/" || exit 1
done
echo "preflight ok  ($(ls -A $D/ABAQUS | tr '\n' ' '))"

cd "$D" || exit 1
start=$(date +%s)
timeout 7200 python3 -u test_shear_glide.py > run.log 2>&1
rc=$?
echo "### exit=$rc  wall=$(( $(date +%s) - start )) s"
echo "  steps     : $(grep -c 'step_integrate (prescribed)' run.log)"
echo "  last step : $(grep -E '^step = ' run.log | tail -1)"
echo "  stress    : $(ls stress_history 2>/dev/null | wc -l) cycles kept"
grep -iE 'Traceback|Error|FAILED|Abaqus Error' run.log | head -5
echo "DONE $(date +%H:%M:%S)   dir=$D"
