#!/bin/bash
# 검증 케이스 후처리: 끝난 런에서 README 1절 표의 숫자를 냅니다.
#
#   bash post_case.sh <1-5> <before|after>
#
# 정지 구간 응력 파일을 평균한 뒤 각 케이스의 비교 스크립트(tests/shim_common/)를 부릅니다.
set -e
TOP=$(cd "$(dirname "$0")" && pwd)
TESTS=${TESTS:-$TOP/tests}
N=$1; V=$2
case "$V" in before|after) ;; *) echo "usage: bash post_case.sh <1-5> <before|after>"; exit 1;; esac
S=../shim_common
X=; case "${SOLVER:-exp}" in std|umat) X=_std ;; esac      # SOLVER=std: the _run_<tag>_std runs
if [ $V = before ]; then M=elem; T=500; else M=interp; T=2400; fi
case "$N" in
  1) cd "$TESTS/verify1_edge_dislocation_in_cylinder"; [ $V = before ] && R=_run_c1_orig || R=_run_c1_w3dp$X
     python3 $S/avg_hold.py $R 17 30
     python3 $S/case1_compare.py $R/stress_history/avg_hold.txt $R/ABAQUS/OriginalCoordNodes.txt 400 4000 $R
     python3 $S/case1_bands.py $R/stress_history/avg_hold_case1row.csv ;;
  2) cd "$TESTS/verify2_opposite_dislocation_pair"; [ $V = before ] && R=_run_axis_orig_pre || R=_run_axis_w3d_pre$X
     [ $V = before ] && C=$S/shim_csv/c2d_h100_a400_const_e400_t500.csv || C=$S/shim_csv/ic2_mid1_interp_e400_t2400.csv
     python3 $S/axis_post.py $R $M 400 $T 0.1 $C $R/case2_force.csv ;;
  3) cd "$TESTS/verify3_pileup_8_dislocations"; [ $V = before ] && R=_run_pu8_orig || R=_run_pu8_w3dp$X
     [ $V = before ] && C=$S/shim_csv/pucb8_h100_const_e400_t500.csv || C=$S/shim_csv/puc8_h100_interp_e400_t2400.csv
     python3 $S/pileup_post.py $R $M 400 $T 0.1 $C 49 62 ;;
  4) cd "$TESTS/verify4_prismatic_loop_in_cylinder"; [ $V = before ] && R=_run_lp_orig_pre || R=_run_lp_w3d_pre$X
     LOOP_AVG=1 python3 $S/loop_force.py $R $M 400 $T ;;
  5) cd "$TESTS/verify5_stroh_pileup_100"; [ $V = before ] && R=_run_st_orig_ns || R=_run_st_w3d_ns$X
     E=_eval_${R#_run_}
     python3 $S/avg_hold.py $R 155
     PD_L=7750 python3 $S/stroh_adapt.py $R $M 400 $T 0.1 160 16000 $E $R/stress_history/avg_hold.txt
     STROH_BOTH=1 python3 $S/stroh100_eval.py $E $E/eval.png 400 $T $E/force.csv 2>&1 | grep -v 'Glyph\|findfont\|UserWarning\|^ *fig\.\|^ *q\.'
     echo "  -> $E/ (force.csv, eval_points.npz: shim_figs/stroh_figs.py 의 입력)" ;;
  *) echo "case must be 1-5"; exit 1;;
esac
