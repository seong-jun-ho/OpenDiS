#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --job-name=c1_std
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH -o c1std.%j.out
#SBATCH -e c1std.%j.err
#
# Case 1 with Abaqus/STANDARD (UMAT_DDM_standard.for) instead of Explicit: same driver, same settings as
# run_case.sh 1 before (original kernel), the deck turned into *Static by make_standard_deck.py.
#   sbatch run_c1_std.sh [tag]          (12/14/2026, junho)
#   KERNEL_RATIO=4 DDM_KERNEL_PBCZ=600 sbatch run_c1_std.sh c1_std_w3dp   (12/15: Cai / 3-D kernel in the UMAT)
export LANG=en_US.UTF-8
source /etc/profile.d/modules.sh
module purge
module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024
export PATH=/TGM/local/bin:$PATH
export OMP_NUM_THREADS=1
unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE \
      SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE SLURM_NODELIST SLURM_JOB_NODELIST
export MPI_LOCALNRANKS=1

C=${SLURM_SUBMIT_DIR:-$(pwd)}
TAG=${1:-c1_std}
D=$C/_run_$TAG
export CHARACTER=edge EFFSLIP=400 R_CYL=4000 L_CYL=600 N_STEP=16 N_SETTLE=16 KEEP_STRESS=1 KERNEL_RATIO=${KERNEL_RATIO:-0}
export VUMAT_NAME=UMAT_DDM_standard.for
K=${K:-10}
export DDM_STD_K=$K
if [ -e "$D" ]; then echo "$D exists, give another tag"; exit 1; fi
mkdir -p "$D/ABAQUS" || exit 1
cp "$C/test_cylinder_glide.py" "$D/" || exit 1
for f in FEM_deltaU.txt surface_elements.txt OriginalCoordNodes.txt; do cp "$C/ABAQUS/$f" "$D/ABAQUS/" || exit 1; done
python3 "$C/make_standard_deck.py" "$C/ABAQUS/cyl_edge.inp" "$D/ABAQUS/cyl_edge.inp" 1e-7 $K 1e-5 || exit 1
echo "host=$(hostname)  abaqus=$(which abaqus || echo NONE)  tag=$TAG  K=$K"
cd "$D" || exit 1
start=$(date +%s)
timeout 14000 python3 -u test_cylinder_glide.py > run.log 2>&1
echo "### exit=$?  wall=$(( $(date +%s) - start )) s"
echo "  steps     : $(grep -c '^step = ' run.log)"
grep -q Traceback run.log && { echo "  CRASHED:"; grep -A6 Traceback run.log | tail -8; }
