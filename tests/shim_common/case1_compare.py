# -*- coding: utf-8 -*-
"""Shim case 1 metric: sigma_xy on the element row just above the slip plane.

Reference (Shim, meeting 2026-12-01 p.2-3): what the FE should give when the
slip is spread with the Cai distribution of width a, so that the DD
correction (which assumes that form) cancels it --

    ref = C6 (Cai non-singular, core a)  +  image of the line dislocation
        = C6(a) + [C5(R) - C4]          (sigma_xy image = -k x / R^2)

The same reference is used for the original (uniform cylinder) and the w3d
(Cai weight) runs: the question is which one the FE matches.

usage: python case1_compare.py <stress_NNN.txt> <OriginalCoordNodes.txt> <a> <R> [label] [row_h]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analytic_fields import edge_infinite, edge_cylinder, edge_nonsingular  # noqa: E402

MU, NU, B = 128640.0 / (2 * 1.34), 0.34, 1.0

sf, cf, a, R = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
label = sys.argv[5] if len(sys.argv) > 5 else os.path.basename(os.path.dirname(os.path.dirname(sf)))

c = np.loadtxt(cf, ndmin=2)
cen = {int(r[0]): r[1:25].reshape(8, 3).mean(axis=0) for r in c}
hy = {int(r[0]): np.ptp(r[1:25].reshape(8, 3)[:, 1]) for r in c}
s = np.loadtxt(sf, ndmin=2)
ids = s[:, 0].astype(int)
X = np.array([cen[i] for i in ids])
H = np.array([hy[i] for i in ids])
sxy = s[:, 6]

# first row above y = 0: centroid y in (0, element height]
row_h = float(sys.argv[6]) if len(sys.argv) > 6 else np.median(H)
m = (X[:, 1] > 0) & (X[:, 1] < row_h)
x, y = X[m, 0], X[m, 1]
fe = sxy[m]
ref = (edge_nonsingular(x, y, MU, B, NU, a)[:, 5]
       + edge_cylinder(x, y, MU, B, NU, R)[:, 5] - edge_infinite(x, y, MU, B, NU)[:, 5])
sgn = np.sign(np.sum(fe * ref)) or 1.0
fe = sgn * fe

# average over z at the same x
key = np.round(x, 1)
ux = np.unique(key)
xa = np.array([x[key == k].mean() for k in ux])
ya = np.array([y[key == k].mean() for k in ux])
fa = np.array([fe[key == k].mean() for k in ux])
ra = np.array([ref[key == k].mean() for k in ux])
print('%s: a = %g b, R = %g b, row y in (0, %.1f), %d elements, %d x positions, sign %+d'
      % (label, a, R, row_h, m.sum(), len(ux), sgn))
for name, sel in (('x < 0 (not swept)', (xa < -0.5 * a) & (xa > -R)),
                  ('x > 0 (swept side)', (xa > 0.5 * a) & (xa < R)),
                  ('both |x| > 0.5a', np.abs(xa) > 0.5 * a)):
    q = fa[sel] / ra[sel]
    print('  %-20s FE/ref mean %.4f  min %.4f  max %.4f   rms(FE-ref) %.2f MPa  (n=%d)'
          % (name, q.mean(), q.min(), q.max(), np.sqrt(np.mean((fa[sel] - ra[sel]) ** 2)), sel.sum()))
out = os.path.splitext(sf)[0] + '_case1row.csv'
np.savetxt(out, np.column_stack([xa, ya, fa, ra]), delimiter=',', header='x,y,fe_sxy,ref_sxy', comments='')
print('  ->', out)
