#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --partition=g1
#SBATCH --mem=16G
#SBATCH --time=72:00:00
#SBATCH -o ex.%j.out
#SBATCH -e ex.%j.err
#
# 예제 실행: 이 폴더 안에서
#     sbatch run.sh [태그]                 # 전체 (3000 사이클, 바쁜 노드에서 하루 가까이, 추정)
#     N_STEP=300 sbatch run.sh quick       # 빠른 확인 (바쁜 노드에서 약 1.5–1.8 시간 실측)
#     bash run.sh [태그]                   # Slurm 없이 이 셸에서
# 결과: _run_<태그>/  (run.log, output/, ABAQUS/box.odb, ss.csv, ss.png)
#
# TGM 전용 두 줄(module, /TGM/local/bin)은 다른 서버에서 바꾸세요.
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
# 무엇으로 돌릴지 (12/17/2026): SOLVER=exp (기본, ABAQUS Explicit + VUMAT) 또는 SOLVER=std (ABAQUS Standard + UMAT)
# (12/24/2026) std 와 moose 도 됨: 석출물 UMAT UMAT_DDM_standard_dualPhase.for (abaqus/make_dualphase_umat.py), run_std.sh
case "${SOLVER:-exp}" in
  exp|vumat) ;;
  std|umat) exec bash "$C/run_std.sh" "$@" ;;
  moose) export DDM_FE=moose; exec bash "$C/run_std.sh" "$@" ;;
  *) echo "SOLVER 는 exp, std, moose 중 하나입니다 (지금: $SOLVER)"; exit 1 ;;
esac
MODE=$(cat "$C/LOAD_MODE")                 # tension, compression, shear
TAG=${1:-run}
D=$C/_run_$TAG
export N_STEP=${N_STEP:-3000}              # DD 사이클 수
export ERATE=${ERATE:-1e6}                 # 변형률 속도 (1/s)
export VUMAT_NAME=${VUMAT_NAME:-VUMAT_DDM_multiple_DDcycle_dualPhase_w3d_opendis.for}   # dualPhase + improved kernel
export READ_MOBFLAG=${READ_MOBFLAG:-1}       # precipitate mobility flag (Output_stress column 9) on
export MOB_SCALE=${MOB_SCALE:-0.1}           # velocity factor inside the precipitate (her default 0.5)
export STRESS_BARRIER=${STRESS_BARRIER:-0}   # Pa

# (12/18/2026) 재개 (Explicit): 창 DDM_VX_SAVE 개(기본 10)마다 ABAQUS 재시작 파일(덱의 *Restart, overlay), DD 는 최근
# DDM_VX_RING 개 창의 상태를 _run_<태그>/resume_x/ 에.  죽은 런은 같은 태그 · 같은 설정으로
#     RESUME=1 sbatch run.sh <태그>
# ABAQUS 는 recover 로 마지막 재시작 시점부터 (같은 odb 에 이어 씀), DD 는 그 시점이 든 창의 상태부터.
export DDM_VX_SAVE=${DDM_VX_SAVE:-10}
export DDM_VX_RING=${DDM_VX_RING:-$((3*DDM_VX_SAVE+5))}
if [ "${RESUME:-0}" = 1 ]; then
  grep -q "Restart Number" "$D/ABAQUS/box.sta" 2>/dev/null || { echo "$D/ABAQUS/box.sta 에 재시작 기록이 없어 이어갈 수 없습니다."; exit 1; }
  { [ -s "$D/ABAQUS/ddm_exchange_log.txt" ] && [ -d "$D/resume_x" ]; } || { echo "교환 기록(ddm_exchange_log.txt)이나 resume_x/ 가 없습니다."; exit 1; }
  T=$(date +%m%d_%H%M%S); mkdir -p "$D/ABAQUS/before_resume_$T"
  cp -p "$D"/ABAQUS/box.sta "$D"/ABAQUS/box.msg "$D"/ABAQUS/box.log "$D"/ABAQUS/ddm_exchange_log.txt "$D/ABAQUS/before_resume_$T/" 2>/dev/null
  rm -f "$D"/ABAQUS/*.flag "$D"/ABAQUS/box.lck "$D"/ABAQUS/vx_resume.txt
  for f in "$D"/ABAQUS/*0001.txt; do [ -e "$f" ] && : > "$f"; done
  [ -e "$D/run.log" ] && mv "$D/run.log" "$D/run_before_resume_$T.log"
  export DDM_VX_RESUME=1 DDM_RESUME=1
  echo "재개 (Explicit recover): $(grep 'Restart Number' "$D/ABAQUS/box.sta" | tail -1)"
else
if [ -e "$D" ]; then echo "$D 가 이미 있습니다. 다른 태그를 주세요."; exit 1; fi
mkdir -p "$D/ABAQUS"
cp "$C/frank_read_ddm.py" "$C/frank_read_sources.data" "$D/"
cp "$C/ABAQUS/"* "$D/ABAQUS/"
python3 - "$D/ABAQUS/box.inp" "$DDM_VX_SAVE" <<'PYEOF' || exit 1
import re, sys
p, n = sys.argv[1], int(sys.argv[2]); t = open(p).read()
period = float(re.search(r'\*Dynamic, Explicit\s*\n\s*,\s*([0-9.eE+-]+)', t).group(1))
k = max(1, int(round(period / (n * 1.0e-4))))          # one window = dt_FEM_each_step = 1e-4
t2, c = re.subn(r'(?im)^\*Restart, write.*$', '*Restart, write, number interval=%d, overlay, time marks=NO' % k, t)
assert c == 1, 'no *Restart card'
open(p, 'w').write(t2); print('ABAQUS restart every %d windows (number interval=%d)' % (n, k))
PYEOF
fi
echo "host=$(hostname)  abaqus=$(which abaqus || echo NONE)"
echo "load=$MODE  cycles=$N_STEP  erate=$ERATE  dir=$D"

cd "$D"
start=$(date +%s)
python3 -u frank_read_ddm.py > run.log 2>&1
echo "### exit=$?  wall=$(( $(date +%s) - start )) s"
grep -iE 'Traceback|Abaqus Error' run.log | head -3

# 응력-변형률: odb 에서 뽑아 그림까지
# 끝난 직후엔 odb 에 .lck 가 남아 있을 수 있어 사본에서 읽습니다
cp ABAQUS/box.odb box_read.odb && abaqus python "$C/../extract_ss.py" box_read.odb ss.csv "$MODE" && rm -f box_read.odb && python3 "$C/../plot_ss.py" . "$MODE"
echo "DONE $(date +%H:%M:%S)  dir=$D"
