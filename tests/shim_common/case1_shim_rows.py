# -*- coding: utf-8 -*-
"""Write our case 1 run in the input format of Shim's analysis/case1_fe_fig.py:
    <name>_row.csv : x, y, s   element rows just above and below the slip plane, averaged over z
    <name>_all.csv : x, y, s   every element of the layer nearest z = 0
s = sigma_xy in units of D b / 1000 b (D = mu / 2 pi (1 - nu)), as his U = 1000.
Our dislocation came in from +x, his from -x: mirror x -> -x (and s -> -s) so that "ahead / not swept" is +x as in his.
usage: python3 case1_shim_rows.py <run dir> <stress file> <out name> [row_h]
"""
import os
import sys

import numpy as np

MU, NU = 48000.0, 0.34
D = MU / (2 * np.pi * (1 - NU))
run, sfile, name = sys.argv[1], sys.argv[2], sys.argv[3]
c = np.loadtxt(os.path.join(run, 'ABAQUS', 'OriginalCoordNodes.txt'), ndmin=2)
X8 = c[:, 1:25].reshape(len(c), 8, 3)
cen = X8.mean(axis=1)
hy = np.ptp(X8[:, :, 1], axis=1)
ids = c[:, 0].astype(int)
s = np.loadtxt(sfile, ndmin=2)
st = {int(r[0]): r[6] for r in s}
have = np.array([i in st for i in ids])
cen, hy, ids = cen[have], hy[have], ids[have]
sxy = np.array([st[i] for i in ids]) * 1000.0 / D
row_h = float(sys.argv[4]) if len(sys.argv) > 4 else np.median(hy)
x, y = -cen[:, 0], cen[:, 1]
sv = -sxy
m = np.abs(y) < row_h
key = np.round(np.column_stack([x[m], y[m]]), 1)
u, inv = np.unique(key, axis=0, return_inverse=True)
rows = np.column_stack([u, np.bincount(inv, sv[m]) / np.bincount(inv)])
np.savetxt(name + '_row.csv', rows, delimiter=',', header='x,y,s', comments='')
zs = np.unique(np.round(cen[:, 2], 2))
z0 = zs[np.argmin(np.abs(zs))]
k = np.abs(cen[:, 2] - z0) < 1e-2
np.savetxt(name + '_all.csv', np.column_stack([x[k], y[k], sv[k]]), delimiter=',', header='x,y,s', comments='')
print('%s: %d row points (|y| < %.1f b), %d elements in layer z = %.1f' % (name, len(rows), row_h, k.sum(), z0))
