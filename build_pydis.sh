#!/bin/bash
# pydis 만 빌드 (DDM 에는 ExaDiS 가 필요 없음).  저장소 맨 위에서:  bash build_pydis.sh
#   1) core/pydis/c  -> lib/libpydis.so      (gcc, make)
#   2) ctypesgen     -> lib/pydis_lib.py     (파이썬 바인딩)
# 둘이 없어도 pydis 는 파이썬 구현으로 돌지만 훨씬 느리다.
set -e
TOP=$(cd "$(dirname "$0")" && pwd)
cd "$TOP/core/pydis/c"
make
cd "$TOP/core/pydis/python"
C=../c
python3 ctypesgen/run.py --allow-gnu-c --cpp="gcc -E" \
  $C/calforce/SegSegForce.h $C/calforce/SegmentStress.h $C/calforce/StressDueToSeg.h \
  $C/calforce/SegSegForce_SBN1.h $C/calforce/SegSegForce_SBN1_SBA.h $C/calforce/SelfForce.h \
  $C/calforce/portable_math.h \
  $C/include/Home.h $C/include/Init.h $C/include/ParadisProto.h $C/include/Util.h \
  $C/include/Force.h $C/include/Timer.h $C/include/OpList.h \
  -l libpydis.so -o "$TOP/lib/pydis_lib.py"
ls -la "$TOP/lib/libpydis.so" "$TOP/lib/pydis_lib.py"
cd "$TOP"
PYTHONPATH="$TOP/lib:$TOP/core/pydis/python" python3 -c "import pydis_lib; print('pydis_lib OK:', hasattr(pydis_lib, 'SegSegForce'))"
