#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH -o vstd.%j.out
#SBATCH -e vstd.%j.err
#
# Cases 2-5 with Abaqus/STANDARD (UMAT_DDM_standard.for) instead of Explicit: the same driver and the same
# settings as the Explicit improved reference runs on the server (~/Codes/OpenDiS_new/tests/...), the deck
# turned into *Static by verify1_edge_dislocation_in_cylinder/make_standard_deck.py.  (12/15/2026, junho)
#   cd tests/verify2_opposite_dislocation_pair && sbatch ../run_verify_std.sh 2 [tag]
# The settings are those of the improved (w3d) lines of README_DDM_20261209.md, section 4:
#   case 2: axis_w3d_pre, case 3: pu8_w3dp, case 4: lp_w3d, case 5: st_w3d_ns (ABAQUS_nl0 deck; Standard has no spin)
# K (increments per window, default 10) and DDM_STD_CHECK pass through the environment.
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
CASE=$1
TAG=${2:-std_w3d}
D=$C/_run_$TAG
ABQ=ABAQUS
POS=
case $CASE in
  2) DRV=test_pair_axis.py;    INP=cyl_pair.inp; TO=36000
     export PRE_STEPS=1 DDM_KERNEL_2D=1 R_CYL=3900 L_CYL=100 N_NODE=2 ;;
  3) DRV=test_pileup_force.py; INP=cyl_pair.inp; TO=28000; POS=positions_pu8.txt
     export DDM_KERNEL_PBCZ=600 STEP_B=100 GAP=3 N_SETTLE=16 ;;
  4) DRV=test_loop_grow.py;    INP=cyl_loop.inp; TO=43000
     export R_CYL=3900 L_CYL=3800 KEEP_ONLY=19,20,21,22,41,42,43,44,63,64,65,66 ;;
  5) DRV=test_pileup_force.py; INP=cyl_pair.inp; TO=86000; POS=positions_pu100.txt; ABQ=ABAQUS_nl0
     export PRE_STEPS=1 X0_IN=1 DDM_KERNEL_2D=1 R_CYL=16000 L_CYL=100 N_NODE=2 STEP_B=200 GAP=1 N_SETTLE=64 ;;
  *) echo "case 2-5"; exit 1 ;;
esac
export KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400 EFFSLIP=400 A_CORE=0.1 KEEP_STRESS=1
export VUMAT_NAME=UMAT_DDM_standard.for
K=${K:-10}
export DDM_STD_K=$K
if [ -e "$D" ]; then echo "$D exists, give another tag"; exit 1; fi
mkdir -p "$D/ABAQUS" || exit 1
cp "$C/$DRV" "$D/" || exit 1
[ -n "$POS" ] && { cp "$C/$POS" "$D/positions.txt" || exit 1; }
for f in FEM_deltaU.txt surface_elements.txt OriginalCoordNodes.txt; do cp "$C/$ABQ/$f" "$D/ABAQUS/" || exit 1; done
python3 "$C/../verify1_edge_dislocation_in_cylinder/make_standard_deck.py" "$C/$ABQ/$INP" "$D/ABAQUS/$INP" 1e-7 $K 1e-4 || exit 1
echo "host=$(hostname)  case=$CASE  tag=$TAG  K=$K  deck=$ABQ/$INP  PRE_STEPS=${PRE_STEPS:-0}  X0_IN=${X0_IN:-0}  2D=${DDM_KERNEL_2D:-0}  PBCZ=${DDM_KERNEL_PBCZ:-0}"
echo "  R_CYL=${R_CYL:-default}  L_CYL=${L_CYL:-default}  N_NODE=${N_NODE:-default}  STEP_B=${STEP_B:-default}  GAP=${GAP:-default}  N_SETTLE=${N_SETTLE:-default}  A_CORE=$A_CORE  SEG_TOL=$SEG_TOL"
cd "$D" || exit 1
start=$(date +%s)
timeout $TO python3 -u $DRV > run.log 2>&1
echo "### exit=$?  wall=$(( $(date +%s) - start )) s"
echo "  steps     : $(grep -c 'step_integrate (prescribed)' run.log)"
grep -iE 'Traceback|Abaqus Error|FAILED' run.log | head -5
echo "DONE $(date +%H:%M:%S)   dir=$D"
