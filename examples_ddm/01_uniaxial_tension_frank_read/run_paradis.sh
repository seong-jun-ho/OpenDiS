#!/bin/bash
# 이 예제를 ParaDiS DD 로 돌립니다: run.sh 의 DD=paradis.  (12/29/2026)
# FE 는 OpenDiS 쪽과 같은 SOLVER 로 고릅니다: std = Abaqus/Standard, moose = MOOSE.
#     DD=paradis SOLVER=moose N_STEP=150 sbatch -c 3 run.sh <태그>
#     DD=paradis SOLVER=std   N_STEP=150 sbatch -c 3 run.sh <태그>
#     RESUME=1 DD=paradis SOLVER=moose N_STEP=<새 끝 사이클> sbatch -c 3 run.sh <태그>   # resume/commit.txt 다음 사이클부터
#
# 같은 문제: 이 예제의 덱(ABAQUS/box.inp)과 초기 구조(frank_read_sources.data)는 ParaDiS cmp_frs 케이스의
# Job-cmp-frs.inp, cmp_frs.data 와 바이트까지 같습니다(케이스를 만든 뒤 cmp 로 확인, 다르면 멈춤).
# ParaDiS 쪽은 우리 v3 static 입니다: MATLAB 드라이버 DDM_Linux_v1_static + ParaDiS + Standard UMAT, FE 가 moose 면
# 이 레포의 eig_fem_dis/moose/ddm_std_moose.f90 를 -DDDM_PARADIS 로 묶은 것.  결합 설정은 이 예제와 같게
# (Cai a = 400 b, 4a 에서 자름, r_s = 6a, FE 응력 보간, 창당 K = 10 증분, ENHANCED hourglass, nlgeom NO).
# ParaDiS 트리와 케이스 스크립트는 이 레포 밖에 있습니다:
#     PARADIS_PLATFORM (기본 ~/platform_1225): ParaDiS/, mk_paradis_case.sh, run_paradis_case.sh, run_paradis_resume.sh
# 결과: ParaDiS 케이스 폴더 $PARADIS_PLATFORM/ParaDiS/tests/od01_<태그>_results, _run_<태그> 는 그 폴더로의 링크.
#   ss.csv / ss.png 는 OpenDiS 쪽과 같은 열, 같은 추출기(moose: ABAQUS/moose_ss.csv, abaqus: odb).
#   SOLVER=std 를 재개하면 새 odb 가 재개 지점부터라 ss.csv 도 거기부터입니다(moose 는 처음부터 이어짐).
# Explicit(SOLVER=exp)은 ParaDiS 쪽에 이 문제의 Explicit 케이스가 없어 안 됩니다.
set +u
C=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
MODE=$(cat "$C/LOAD_MODE")
TAG=${1:-run}
D=$C/_run_$TAG
PL=${PARADIS_PLATFORM:-$HOME/platform_1225}
NAME=od01_$TAG
CASE=$PL/ParaDiS/tests/${NAME}_results
case "$SOLVER" in
  std|umat) FE=abaqus ;;
  moose)    FE=moose ;;
  *) echo "DD=paradis 는 SOLVER=std 또는 SOLVER=moose 로 FE 를 골라 주세요 (지금: '${SOLVER}')"; exit 1 ;;
esac
for f in mk_paradis_case.sh run_paradis_case.sh run_paradis_resume.sh ParaDiS/DDM_Linux_v0/DDM_Linux_v1_static.m; do
  [ -e "$PL/$f" ] || { echo "$PL/$f 가 없습니다. PARADIS_PLATFORM 을 ParaDiS 플랫폼 폴더로 주세요."; exit 1; }
done

if [ "${RESUME:-0}" = 1 ]; then
  [ -L "$D" ] && [ -s "$CASE/resume/commit.txt" ] || { echo "$D (-> $CASE) 에 저장된 상태가 없어 이어갈 수 없습니다."; exit 1; }
  echo "재개 (ParaDiS, FE $FE): 사이클 $(cat "$CASE/resume/commit.txt") 다음부터, 끝 ${N_STEP:-그대로}"
  NEWMAX=$N_STEP bash "$PL/run_paradis_resume.sh" "$NAME"
else
  [ -e "$D" ] && { echo "$D 가 이미 있습니다. 다른 태그를 주세요."; exit 1; }
  export N_STEP=${N_STEP:-3000} ERATE=${ERATE:-1e6}
  ERATE=$ERATE K=${K:-10} bash "$PL/mk_paradis_case.sh" "$NAME" "$FE" "$N_STEP" || exit 1
  cmp -s "$C/ABAQUS/box.inp" "$CASE/ABAQUS/Job-cmp-frs.inp" && cmp -s "$C/frank_read_sources.data" "$CASE/$NAME.data" \
    || { echo "!! ParaDiS 케이스의 덱이나 초기 구조가 이 예제와 다릅니다 - 멈춤 ($CASE)"; exit 1; }
  ln -s "$CASE" "$D"
  echo "$NAME paradis $FE $N_STEP $ERATE ${SLURM_JOB_ID:-shell} $CASE" >> "$PL/runs.txt"
  echo "load=$MODE  dd=paradis  fe=$FE  cycles=$N_STEP  erate=$ERATE  dir=$D -> $CASE"
  bash "$PL/run_paradis_case.sh" "$NAME"
fi

# 응력-변형률: OpenDiS 쪽과 같은 열, 같은 추출기
cd "$CASE" || exit 1
if [ "$FE" = moose ]; then
  python3 "$C/../extract_ss_moose.py" ABAQUS ss.csv "$MODE" && python3 "$C/../plot_ss.py" . "$MODE"
else
  T=$(mktemp -d); cp ABAQUS/Job-cmp-frs.odb "$T/r.odb" \
    && (cd "$T" && abaqus python "$C/../extract_ss.py" r.odb "$CASE/ss.csv" "$MODE") && python3 "$C/../plot_ss.py" . "$MODE"
fi
echo "DONE $(date +%H:%M:%S)  dir=$D -> $CASE"
