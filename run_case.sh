#!/bin/bash
# 검증 케이스 실행 (README_DDM.md 6절의 명령을 그대로 부름).
#
#   bash run_case.sh <1-5> <before|after> [--local]
#
#   before = 원래 코드, after = 규장 선배 개선을 켠 것.
#   기본은 Slurm(sbatch --mem=16G)으로 제출합니다. --local 이면 이 셸에서 바로 돌립니다(끝날 때까지 기다림).
#   결과는 tests/verifyN_*/_run_<태그>/ 에 생기고, 끝나면  bash post_case.sh <같은 인자>  로 숫자를 봅니다.
#   환경 변수를 앞에 붙이면 그 값이 우선합니다 (예: N_SETTLE=4 bash run_case.sh 3 after).
set -e
TOP=$(cd "$(dirname "$0")" && pwd)
N=$1; V=$2; MODE=${3:-}
case "$V" in before|after) ;; *) echo "usage: bash run_case.sh <1-5> <before|after> [--local]"; exit 1;; esac

ORIG="KERNEL_RATIO=0 STRESS_INTERP=0 SEG_TOL=500"
W3D="KERNEL_RATIO=4 STRESS_INTERP=1 SEG_TOL=2400"
case "$N" in
  1) DIR=verify1_edge_dislocation_in_cylinder;     SH=run_c1.sh
     COMMON="CHARACTER=edge EFFSLIP=400 R_CYL=4000 L_CYL=600 N_STEP=16 N_SETTLE=16 KEEP_STRESS=1"
     if [ $V = before ]; then TAG=c1_orig;  ENV="$COMMON KERNEL_RATIO=0"
     else                     TAG=c1_w3dp;  ENV="$COMMON KERNEL_RATIO=4 DDM_KERNEL_PBCZ=600"; fi ;;
  2) DIR=verify2_opposite_dislocation_pair; SH=run_axis.sh
     COMMON="PRE_STEPS=1 EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=100 N_NODE=2 KEEP_STRESS=1"
     if [ $V = before ]; then TAG=axis_orig_pre; ENV="$COMMON $ORIG"
     else                     TAG=axis_w3d_pre;  ENV="$COMMON $W3D DDM_KERNEL_2D=1"; fi ;;
  3) DIR=verify3_pileup_8_dislocations;    SH=run_pu.sh
     COMMON="EFFSLIP=400 A_CORE=0.1 STEP_B=100 GAP=3 N_SETTLE=16 KEEP_STRESS=1"
     if [ $V = before ]; then TAG=pu8_orig;  ENV="$COMMON $ORIG"
     else                     TAG=pu8_w3dp;  ENV="$COMMON $W3D DDM_KERNEL_PBCZ=600"; fi ;;
  4) DIR=verify4_prismatic_loop_in_cylinder;      SH=run_loop.sh
     COMMON="PRE_STEPS=1 EFFSLIP=400 A_CORE=0.1 R_CYL=3900 L_CYL=3800 KEEP_STRESS=1 KEEP_ONLY=20,21,22,23,42,43,44,45,64,65,66,67"
     if [ $V = before ]; then TAG=lp_orig_pre; ENV="$COMMON $ORIG"
     else                     TAG=lp_w3d_pre;  ENV="$COMMON $W3D"; fi ;;
  5) DIR=verify5_stroh_pileup_100;     SH=run_st.sh
     COMMON="ABQ_DIR=ABAQUS_nl0 PRE_STEPS=1 X0_IN=1 EFFSLIP=400 A_CORE=0.1 R_CYL=16000 L_CYL=100 N_NODE=2 STEP_B=200 GAP=1 N_SETTLE=64 KEEP_STRESS=1"
     if [ $V = before ]; then TAG=st_orig_ns; ENV="$COMMON $ORIG VUMAT_NAME=VUMAT_DDM_multiple_DDcycle_nospin.for"
     else                     TAG=st_w3d_ns;  ENV="$COMMON $W3D DDM_KERNEL_2D=1 VUMAT_NAME=VUMAT_DDM_multiple_DDcycle_w3d_nospin.for"; fi ;;
  *) echo "case must be 1-5"; exit 1;;
esac

# SOLVER=std (12/17/2026): Abaqus/Standard + UMAT, same driver and settings (tests/run_verify_std.sh); run dir _run_<tag>_std
case "${SOLVER:-exp}" in
  exp|vumat) ;;
  std|umat)
    [ $V = after ] || { echo "SOLVER=std 는 after(개선판)만 됩니다"; exit 1; }
    TAG=${TAG}_std; cd "$TOP/tests/$DIR"; echo "case $N, Standard: run dir _run_$TAG"
    RUN="bash"; [ "$MODE" != "--local" ] && command -v sbatch >/dev/null && RUN="sbatch --job-name=c${N}_std"
    if [ $N = 1 ]; then KERNEL_RATIO=4 DDM_KERNEL_PBCZ=600 $RUN run_c1_std.sh $TAG; else $RUN ../run_verify_std.sh $N $TAG; fi
    exit $? ;;
  *) echo "SOLVER 는 exp 또는 std 입니다 (지금: $SOLVER)"; exit 1 ;;
esac

# values already in the environment win over the defaults above
SET=""
for kv in $ENV; do k=${kv%%=*}; if [ -n "${!k+x}" ]; then SET="$SET $k=${!k}"; else SET="$SET $kv"; fi; done
cd "$TOP/tests/$DIR"
echo "case $N $V: tests/$DIR, run dir _run_$TAG"
echo "  env:$SET"
if [ "$MODE" = "--local" ] || ! command -v sbatch >/dev/null; then
  echo "  running here (no sbatch, or --local) ..."
  env $SET bash "$SH" "$TAG"
else
  env $SET sbatch --mem=16G --job-name="c${N}_$V" "$SH" "$TAG"
fi
