#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH -o ang.%j.out
#SBATCH -e ang.%j.err
# verify6: 세그먼트 하나를 각도만 바꿔 움직이고 하중 없는 시편이 늘어난 길이를 이론값과 비교 (12/16/2026, junho)
#   sbatch run_angles.sh std 1      Standard, 슬립 크기 = 쓸고 간 면적
#   sbatch run_angles.sh exp 0      Explicit, 슬립 크기 = 길이 x 거리 (예전 방식)
export LANG=en_US.UTF-8
source /etc/profile.d/modules.sh 2>/dev/null
module purge 2>/dev/null
module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024 2>/dev/null
export PATH=/TGM/local/bin:$PATH OMP_NUM_THREADS=1
unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE \
      SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE SLURM_NODELIST SLURM_JOB_NODELIST
export MPI_LOCALNRANKS=1
C=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
export MODE=${1:-std} NEW=${2:-1} DDM_KERNEL_RATIO=4 DDM_STD_K=10 DDM_STD_SPIN=0 DDM_STD_CHECK=1
D=$C/_run_${MODE}_area$NEW${3:+_$3}
[ -e "$D" ] && { echo "$D exists"; exit 1; }
R=$(cd "$C/../.." && pwd); S=$R/examples_ddm/01_uniaxial_tension_frank_read/ABAQUS
A=$R/extensions/eig_fem/eig_fem_dis/abaqus
mkdir -p "$D/ABAQUS"; cp "$C/angles_ddm.py" "$D/"; cp "$S/OriginalCoordNodes.txt" "$S/surface_elements.txt" "$D/ABAQUS/"
[ "$MODE" = std ] && export T_TOTAL=0.0026 USER_SUB=$A/${UMAT:-UMAT_DDM_standard.for} || export T_TOTAL=0.0055 USER_SUB=$A/VUMAT_DDM_multiple_DDcycle_w3d_nospin.for
python3 - "$S/box.inp" "$D/ABAQUS/free.inp" $T_TOTAL <<'EOF'
import sys
t = open(sys.argv[1]).read()
def r(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
r('*Boundary, amplitude=Amp-1\n_PickedSet6, 2, 2, 1.0\n', '')            # the pulled face is free
r('*Amplitude, name=Amp-1, definition=USER\n', '')
r('*Dynamic, Explicit\n, 1000.', '*Dynamic, Explicit\n, %s' % sys.argv[3])
r('*Output, field, time interval=1.0E-03', '*Output, field, time interval=2.5E-05')
r('*Restart, write, number interval=1, time marks=NO\n', '')
open(sys.argv[2], 'w').write(t)
EOF
if [ "$MODE" = std ]; then python3 "$R/tests/verify1_edge_dislocation_in_cylinder/make_standard_deck.py" "$D/ABAQUS/free.inp" "$D/ABAQUS/box.inp" 1e-4 10 $T_TOTAL; else cp "$D/ABAQUS/free.inp" "$D/ABAQUS/box.inp"; fi
export OLD_WAY=$((1-NEW)); cd "$D" && python3 -u angles_ddm.py > run.log 2>&1; echo "### exit=$?"; tail -2 run.log
[ "$MODE" = exp ] && abaqus python "$C/angles_sdv.py" ABAQUS/box.odb ep.csv && python3 "$C/angles_sdv_post.py" . | tee result_sdv.txt
abaqus python "$C/angles_odb.py" ABAQUS/box.odb u.csv && python3 "$C/angles_post.py" . | tee result.txt
echo "DONE $(date +%H:%M:%S) $D"
