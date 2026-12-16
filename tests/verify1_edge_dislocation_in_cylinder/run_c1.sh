#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --job-name=t27_c1
#SBATCH --time=04:00:00
#SBATCH -o c1.%j.out
#SBATCH -e c1.%j.err
#
# Section 3.2, one run: one dislocation walked from the surface to the
# axis of a cylinder.  A directory of its own, nothing to wait for.
#
#   CHARACTER=edge EFFSLIP=50 sbatch run_cyl.sh edge50
#
#   (11/18/2026, junho)
export LANG=en_US.UTF-8
source /etc/profile.d/modules.sh
module purge
module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024
export PATH=/TGM/local/bin:$PATH
export OMP_NUM_THREADS=1
unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE \
      SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE SLURM_NODELIST SLURM_JOB_NODELIST
export MPI_LOCALNRANKS=1

C=${SLURM_SUBMIT_DIR:-$(pwd)}   # (12/09 배포본) 원래 TGM 경로 tests/test27_case1, 배포본에선 verify1_edge_dislocation_in_cylinder; sbatch 는 이 폴더에서
TAG=${1:-edge50}
CHARACTER=${CHARACTER:-edge}
D=$C/_run_$TAG

echo "host=$(hostname)  abaqus=$(which abaqus || echo NONE)"
echo "tag=$TAG  CHARACTER=$CHARACTER  EFFSLIP=${EFFSLIP:-50}"

rm -rf "$D"
mkdir -p "$D/ABAQUS" || exit 1
cp "$C/test_cylinder_glide.py" "$D/" || exit 1
for f in cyl_$CHARACTER.inp FEM_deltaU.txt surface_elements.txt \
         OriginalCoordNodes.txt; do
  cp "$C/ABAQUS/$f" "$D/ABAQUS/" || exit 1
done
echo "preflight ok  ($(ls -A $D/ABAQUS | tr '\n' ' '))"

cd "$D" || exit 1
start=$(date +%s)
timeout 14000 python3 -u test_cylinder_glide.py > run.log 2>&1
echo "### exit=$?  wall=$(( $(date +%s) - start )) s"
echo "  steps     : $(grep -c '^step = ' run.log)"
echo "  last step : $(grep '^step = ' run.log | tail -1)"
echo "  glide     : $(grep -m1 'prescribed' run.log)  ...  $(grep 'prescribed' run.log | tail -1)"
grep -q Traceback run.log && { echo "  CRASHED:"; grep -A6 Traceback run.log | tail -8; }
echo "  snapshot  : $(ls -A sample_run 2>/dev/null | tr '\n' ' ')"
echo "DONE $(date +%H:%M:%S)   dir=$D"
