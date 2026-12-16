#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --job-name=t28_pu
#SBATCH --time=08:00:00
#SBATCH -o pu.%j.out
#SBATCH -e pu.%j.err
#
# Section 3.3, one run = one separation d.
#
#   D_PERP=800 KEEP_STRESS=1 sbatch run_pair.sh d0800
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

C=${SLURM_SUBMIT_DIR:-$(pwd)}   # (12/09 배포본) 원래 TGM 경로 tests/test28_pileup, 배포본에선 verify3_pileup_8_dislocations; sbatch 는 이 폴더에서
TAG=${1:-d0800}
D=$C/_run_$TAG

echo "host=$(hostname)  abaqus=$(which abaqus || echo NONE)"
echo "tag=$TAG  D_PERP=${D_PERP:-800}"

rm -rf "$D"
mkdir -p "$D/ABAQUS" || exit 1
# DRIVER picks the physics; the default is the original so anything
# already queued behaves exactly as before.
DRV=${DRIVER:-test_pileup_force.py}
cp "$C/$DRV" "$D/test_pileup_force.py" && cp "$C/${POS:-positions_pu8.txt}" "$D/positions.txt" || exit 1
echo "driver=$DRV"
for f in cyl_pair.inp FEM_deltaU.txt surface_elements.txt \
         OriginalCoordNodes.txt; do
  cp "$C/${ABQ_DIR:-ABAQUS}/$f" "$D/ABAQUS/" || exit 1
done
echo "preflight ok  ($(ls -A $D/ABAQUS | tr '\n' ' '))"

cd "$D" || exit 1
start=$(date +%s)
timeout 28000 python3 -u test_pileup_force.py > run.log 2>&1
rc=$?
echo "### exit=$rc  wall=$(( $(date +%s) - start )) s"
echo "  steps     : $(grep -c 'step_integrate (prescribed)' run.log)"
echo "  last force: $(grep '\[FORCE\]' run.log | tail -1)"
echo "  csv       : $(wc -l < output/pileup_force.csv 2>/dev/null) rows"
grep -iE 'Traceback|Abaqus Error|FAILED' run.log | head -5
echo "DONE $(date +%H:%M:%S)   dir=$D"
