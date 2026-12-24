# -*- coding: utf-8 -*-
"""응력-변형률 곡선, FE 가 MOOSE 일 때 (SOLVER=moose).  extract_ss.py 와 같은 열·같은 식.   (12/23/2026)

    python3 extract_ss_moose.py <ABAQUS 폴더> <out.csv> <tension|compression|shear>

odb 대신 ddm_std_moose 가 창마다 쓰는 ABAQUS/moose_ss.csv (윗면 변위 = UAMP 진폭, 요소 응력의 부피 평균)를 읽습니다.
상자는 -500..500 b 정육면체, 하중은 윗면(y = +500)의 변위.
    tension/compression: sigma = sum(RF2) / (Lx Lz) = <S22>,  eps   = U2 / Ly
    shear              : tau   = sum(RF1) / (Lx Lz) = <S12>,  gamma = U1 / Ly
면에만 힘이 걸리면 V <S_ij> = (경계에서 x_j t_i 의 합) 이라 부피 평균이 곧 반력 합 / 면적입니다
(1점 적분 HEX8 의 이산 문제에서도 정확히: hourglass 힘의 1차 모멘트는 0).
"""
import os
import sys

import numpy as np

LY = 1000.0
AREA = 1000.0 * 1000.0


def main():
    d, out_path, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    col = {'tension': 'S22', 'compression': 'S22', 'shear': 'S12'}[mode]
    a = np.atleast_1d(np.genfromtxt(os.path.join(d, 'moose_ss.csv'), delimiter=',', names=True))
    with open(out_path, 'w') as out:
        out.write('frame,time,U_face_b,strain,sumRF_MPa_b2,stress_MPa\n')
        for r in a:
            s = float(r[col])
            out.write('%d,%.9e,%.9e,%.9e,%.9e,%.9e\n' % (int(r['window']), r['time'], r['amplitude'], r['amplitude'] / LY,
                                                         s * AREA, s))
    print('%s: %d windows (moose_ss.csv, %s) -> %s' % (mode, len(a), col, out_path))


if __name__ == '__main__':
    main()
