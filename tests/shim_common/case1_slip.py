# -*- coding: utf-8 -*-
"""Case 1: slip the VUMAT laid down behind the dislocation, in units of b.

Port of Shim's code/fe_moose/cases/case1_slip.py (profile()):
    slip(band) = | sum 2 e^p_xy * V | / (band width * Lz)
    e^p_xy     = e_xy - s_xy / (2 mu)
bands of width max(h, 200) b from x = -R to 0 (the side the dislocation came
from is +x in our runs, so we also do 0 .. +R and report both).

e_xy per element: least-squares linear fit of the final nodal displacement
(u_last.txt, written by odb_u_last.py from the odb's last frame) over the 8
nodes = the element-average gradient for a parallelepiped.  s_xy: the last
stress_history file (element values, MPa).

usage: python3 case1_slip.py <run dir> [stress file|last] [R=4000] [Lz=600]
"""
import glob
import os
import sys

import numpy as np

MU = 128640.0 / (2 * 1.34)
run = sys.argv[1]
sfile = sys.argv[2] if len(sys.argv) > 2 else 'last'
R = float(sys.argv[3]) if len(sys.argv) > 3 else 4000.0
Lz = float(sys.argv[4]) if len(sys.argv) > 4 else 600.0
if sfile == 'last':
    sfile = sorted(glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt')))[-1]

u = np.loadtxt(os.path.join(run, 'u_last.txt'), comments='#')
from scipy.spatial import cKDTree
tree = cKDTree(u[:, 1:4])
Uall = u[:, 4:7]
c = np.loadtxt(os.path.join(run, 'ABAQUS', 'OriginalCoordNodes.txt'), ndmin=2)
s = np.loadtxt(sfile, ndmin=2)
sxy = {int(r[0]): r[6] for r in s}

xs, ep2V = [], []
for r in c:
    e = int(r[0])
    if e not in sxy:
        continue
    X = r[1:25].reshape(8, 3)
    dd, kk = tree.query(X)
    assert dd.max() < 0.05, dd.max()
    Uel = Uall[kk]
    A = np.column_stack([np.ones(8), X - X.mean(0)])
    G = np.linalg.lstsq(A, Uel, rcond=None)[0][1:]          # G[j, i] = d u_i / d x_j
    gxy = G[1, 0] + G[0, 1]                                  # engineering shear strain
    # hexahedron volume (two-triangle faces -> use tetra split)
    V = 0.0
    for t in ((0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)):
        a, b_, c_, d = X[list(t)]
        V += abs(np.dot(b_ - a, np.cross(c_ - a, d - a))) / 6.0
    ep2 = gxy - sxy[e] / MU                                  # 2 e^p_xy
    xs.append(X[:, 0].mean())
    ep2V.append(ep2 * V)
xs, ep2V = np.array(xs), np.array(ep2V)
print('%s (%s): %d elements, sum 2e^p V / (Lz) over all = %.1f b^2 (expected b * path 3750 = 3750)'
      % (run, os.path.basename(sfile), len(xs), ep2V.sum() / Lz))
w = 200.0
for lo in np.arange(-R, R - 1e-9, w):
    m = (xs >= lo) & (xs < lo + w)
    print('  x %+6.0f .. %+6.0f : slip %.4f b' % (lo, lo + w, abs(ep2V[m].sum()) / w / Lz))
