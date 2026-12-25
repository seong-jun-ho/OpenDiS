#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH -o exstd.%j.out
#SBATCH -e exstd.%j.err
#
# 이 예제를 Abaqus/STANDARD (UMAT_DDM_standard_dualPhase.for = 기본 UMAT + dualPhase VUMAT 의 석출물 규칙, *Static) 로
# 돌립니다. run.sh 와 같은 드라이버·입력, 덱만 make_standard_deck.py 로 *Static 으로 바꿉니다.  (12/24/2026, 01 의 run_std.sh 에서)
# 석출물 요소(Set-Precip)는 PROPS(4) = 1 이라 Output_stress 9 열이 1, 그 안의 노드는 MOB_SCALE 배로 움직입니다.
#     N_STEP=300 sbatch run_std.sh std_quick
# 하중: UAMP 가 창마다 DDM_STD_DU_SCALE x FEM_Du 만큼 면을 움직입니다. 기본 1.0 = 공칭 erate (12/15 부터).
# 이 예제의 Explicit 런과 비교할 때만 0.7: Explicit 은 창당 1.75e-3 b = 0.7 x FEM_Du 만 움직였음
# (_run_quick_imp/ss.csv 실측; 0.01 x 창당 Explicit 증분 수라 덱마다 다름).
#     DDM_STD_DU_SCALE=0.7 N_STEP=300 sbatch run_std.sh std_vs_explicit
export LANG=en_US.UTF-8
source /etc/profile.d/modules.sh 2>/dev/null
module purge 2>/dev/null
module add compiler/2023.1.0 mpi/2021.12.1 mkl/2023.1.0 ABAQUS/2024 2>/dev/null
export PATH=/TGM/local/bin:$PATH
export OMP_NUM_THREADS=1
unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE \
      SLURM_JOB_CPUS_PER_NODE SLURM_CPUS_ON_NODE SLURM_NODELIST SLURM_JOB_NODELIST
export MPI_LOCALNRANKS=1

C=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
MODE=$(cat "$C/LOAD_MODE")
TAG=${1:-std}
D=$C/_run_$TAG
export N_STEP=${N_STEP:-3000}
export ERATE=${ERATE:-1e6}
export VUMAT_NAME=${VUMAT_NAME:-UMAT_DDM_standard_dualPhase.for}
export READ_MOBFLAG=${READ_MOBFLAG:-1}       # precipitate mobility flag (Output_stress column 9) on
export MOB_SCALE=${MOB_SCALE:-0.1}           # velocity factor inside the precipitate (her default 0.5)
export STRESS_BARRIER=${STRESS_BARRIER:-0}   # Pa
export DDM_STD_K=${K:-10}
export DDM_STD_DU_SCALE=${DDM_STD_DU_SCALE:-1.0}
# spin: 이 예제의 Explicit VUMAT 은 소성 spin 으로 결정을 회전시킴 -> 기본 1 (검증 케이스는 0, 12/15)
export DDM_STD_SPIN=${DDM_STD_SPIN:-1}
TOOL=$C/../../tests/verify1_edge_dislocation_in_cylinder/make_standard_deck.py
# (12/23/2026) FE: abaqus (기본) 또는 moose (run.sh 의 SOLVER=moose). moose 는 이 덱·이 UMAT 을 그대로 쓰고 평형만 MOOSE
export DDM_FE=${DDM_FE:-abaqus}

# (12/18/2026) 재개: 창 DDM_STD_SAVE 개(기본 10)마다 _run_<태그>/resume/ 에 FE 상태(umat_state.bin)와
# DD 상태(전위망·드라이버)를 같이 저장합니다.  죽은 런은 같은 태그·같은 설정으로
#     RESUME=1 sbatch run_std.sh <태그>
# 저장된 창 다음부터 새 ABAQUS 잡으로 이어갑니다 (ABAQUS 재시작 파일 불필요: nlgeom=NO 라 FE 가 선형).
# 죽은 잡의 ABAQUS 파일은 ABAQUS/before_resume_<시각>/ 으로, 새 odb 는 다시 ABAQUS/box.odb (시간 0 부터,
# 첫 창(K 증분)은 복원용).  (12/24/2026) SOLVER=moose 도 같은 방법: UMAT 이 같은 상태 파일을 쓰고 읽고, MOOSE 는 새로 뜸.
export DDM_STD_SAVE=${DDM_STD_SAVE:-10}
if [ "${RESUME:-0}" = 1 ]; then
  [ -s "$D/resume/commit.txt" ] || { echo "$D/resume/ 에 저장된 상태가 없어 이어갈 수 없습니다."; exit 1; }
  read KW KS < "$D/resume/commit.txt"
  T=$(date +%m%d_%H%M%S); OLD=$D/ABAQUS/before_resume_$T; mkdir -p "$OLD"
  for f in "$D"/ABAQUS/*; do
    case "$(basename "$f")" in
      box.inp|box_explicit.inp|OriginalCoordNodes.txt|surface_elements.txt|FEM_deltaU.txt|before_resume_*) ;;
      *) mv "$f" "$OLD/" ;;
    esac
  done
  cp -p "$D/resume/umat_state.bin" "$D/ABAQUS/umat_state_resume.bin"
  cp -p "$D"/resume/*0001.txt "$D/ABAQUS/"
  # (12/24/2026) 그 창의 DD 입력도 되돌림: Python rn_check(12/22)가 재개 첫 스텝에서 rn_check 를 이것들과 짝지어 읽음
  for f in Data_segs.txt rn_matrix.txt; do
    [ -f "$D/resume/$f" ] && cp -p "$D/resume/$f" "$D/ABAQUS/" || echo "경고: resume/$f 없음 (12/24 전 묶음) -> 재개 첫 스텝의 rn_check 가 실패합니다"
  done
  # (12/24/2026) MOOSE: 죽은 잡의 moose_ss.csv 는 저장된 창까지만 되돌려 놓고 새 잡이 거기에 이어 씀 (ddm_std_moose.log 는 통째로)
  if [ "$DDM_FE" = moose ]; then
    [ -f "$OLD/moose_ss.csv" ] && awk -F, -v k="$KW" 'NR == 1 || $1 + 0 <= k' "$OLD/moose_ss.csv" > "$D/ABAQUS/moose_ss.csv"
    [ -f "$OLD/ddm_std_moose.log" ] && cp -p "$OLD/ddm_std_moose.log" "$D/ABAQUS/"
    [ -f "$D/resume/moose_state.bin" ] && cp -p "$D/resume/moose_state.bin" "$D/ABAQUS/moose_state_resume.bin"   # 래퍼의 요소 변형률 (비트 그대로)
  fi
  [ -e "$D/run.log" ] && mv "$D/run.log" "$D/run_before_resume_$T.log"
  export DDM_STD_RESUME=1 DDM_RESUME=1
  echo "재개: 창 $KW (DD 스텝 $KS) 다음부터.  죽은 잡의 파일 -> $OLD"
else
if [ -e "$D" ]; then echo "$D 가 이미 있습니다. 다른 태그를 주세요."; exit 1; fi
mkdir -p "$D/ABAQUS"
cp "$C/frank_read_ddm.py" "$C/frank_read_sources.data" "$D/"
cp "$C/ABAQUS/"* "$D/ABAQUS/"
cp "$D/ABAQUS/box.inp" "$D/ABAQUS/box_explicit.inp"
python3 "$TOOL" "$D/ABAQUS/box_explicit.inp" "$D/ABAQUS/box.inp" 1e-4 $DDM_STD_K 1000. || exit 1
fi
echo "host=$(hostname)  fe=$DDM_FE  abaqus=$(which abaqus || echo NONE)"
echo "load=$MODE  cycles=$N_STEP  erate=$ERATE  K=$DDM_STD_K  du_scale=$DDM_STD_DU_SCALE  spin=$DDM_STD_SPIN  umat=$VUMAT_NAME  dir=$D"

cd "$D"
start=$(date +%s)
python3 -u frank_read_ddm.py > run.log 2>&1
echo "### exit=$?  wall=$(( $(date +%s) - start )) s"
grep -iE 'Traceback|Abaqus Error' run.log | head -3

if [ "$DDM_FE" = moose ]; then
  # 드라이버가 끝나면 ddm_std_moose 도 스스로 끝남 (ABAQUS_stop.flag). 남아 있으면 그 프로세스만 pid 로 끝냄
  sleep 5; P=$(cat ABAQUS/fe.pid 2>/dev/null)
  [ -n "$P" ] && kill -0 "$P" 2>/dev/null && { echo "ddm_std_moose ($P) 가 남아 있어 끝냄"; kill "$P"; }
  python3 "$C/../extract_ss_moose.py" ABAQUS ss.csv "$MODE" && python3 "$C/../plot_ss.py" . "$MODE"
else
cp ABAQUS/box.odb box_read.odb && abaqus python "$C/../extract_ss.py" box_read.odb ss.csv "$MODE" && mv box_read.odb /tmp/box_read_$$.odb && python3 "$C/../plot_ss.py" . "$MODE"
fi
echo "DONE $(date +%H:%M:%S)  dir=$D"
