# -*- coding: utf-8 -*-
"""odb 에서 응력-변형률 곡선 뽑기 (ABAQUS 의 파이썬으로 실행).

    abaqus python extract_ss.py <job.odb> <out.csv> <tension|compression|shear>

상자는 -500..500 b 정육면체이고, 하중은 윗면(y = +500)에 변위로 줍니다.
    tension: 윗면을 y 로 당김.  sigma = sum(RF2) / (Lx Lz),  eps   = U2 / Ly
    compression: 윗면을 y 로 누름. 식은 tension 과 같고 값이 음수
    shear  : 윗면을 x 로 밈.    tau   = sum(RF1) / (Lx Lz),  gamma = U1 / Ly
힘은 덱 단위(MPa b^2)라 나누면 바로 MPa 입니다.  시간은 frame 번호가 아니라 frameValue 를 씁니다.
(tests/cmp_frs/extract_ss_cmp.py 를 바탕으로, 12/08/2026)
"""
from __future__ import print_function

import sys

from odbAccess import openOdb

LY = 1000.0
AREA = 1000.0 * 1000.0
Y_DRIVEN = 500.0
TOL = 1.0e-6


def main():
    odb_path, out_path, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    k = {'tension': 1, 'compression': 1, 'shear': 0}[mode]
    odb = openOdb(odb_path, readOnly=True)
    step = None
    for name, st in odb.steps.items():          # the step that holds frames
        if step is None or len(st.frames) > len(step.frames):
            step = st
    inst = odb.rootAssembly.instances['PART-1-1']
    labels = set(n.label for n in inst.nodes if abs(n.coordinates[1] - Y_DRIVEN) < TOL)
    out = open(out_path, 'w')
    out.write('frame,time,U_face_b,strain,sumRF_MPa_b2,stress_MPa\n')
    n = 0
    for i, fr in enumerate(step.frames):
        try:
            u_f, rf_f = fr.fieldOutputs['U'], fr.fieldOutputs['RF']
        except KeyError:
            continue
        u = [v.data[k] for v in u_f.values if v.nodeLabel in labels]
        rf = [v.data[k] for v in rf_f.values if v.nodeLabel in labels]
        if not u:
            continue
        uf, f = sum(u) / len(u), sum(rf)
        out.write('%d,%.9e,%.9e,%.9e,%.9e,%.9e\n' % (i, fr.frameValue, uf, uf / LY, f, f / AREA))
        n += 1
    out.close()
    odb.close()
    print('%s: %d frames, driven face %d nodes -> %s' % (mode, n, len(labels), out_path))


if __name__ == '__main__':
    main()
