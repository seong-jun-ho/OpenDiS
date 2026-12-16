# -*- coding: utf-8 -*-
"""Put one of our pile-up runs into the shape Shim's stroh100_eval.py reads, then run his script unchanged.

His script wants a MOOSE work dir:
    case.json                    R, tau, h, n, mu, nu, xeq
    positions.csv                window, x0 .. x{n-1}
    out/moose_result_w0001.csv   x, y, s_xx, s_yy, s_xy  (element centres, MPa)
and, for the residual-force panels, the csv of his pileup_force.py:
    i, x, paradis_alone, pair_ref, image_ref, fe_part, correction, coupled, residual, dx

We have the last stress_history file of the run (element stress) and the target
positions; the force on every line comes from static_force.py (pydis
CalForce_DDM on long pinned lines, Shim's PD_L = 7750 for this case).

usage (server):
  PD_L=7750 python3 stroh_adapt.py <run dir> <elem|interp> <eff_h> <seg_tol> <rc> <tau> <R> <out dir> [stress file|last]
then
  STROH_BOTH=1 python3 stroh100_eval.py <out dir> <out dir>/eval.png <a> <r_s> <out dir>/force.csv
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import static_force as SF      # noqa: E402
import pileup_ref              # noqa: E402

run, mode = sys.argv[1], sys.argv[2]
eff_h, seg_tol, rc, tau, R = (float(v) for v in sys.argv[3:8])
out = sys.argv[8]
sfile = sys.argv[9] if len(sys.argv) > 9 else 'last'
if sfile == 'last':
    sfile = sorted(glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt')))[-1]
os.makedirs(os.path.join(out, 'out'), exist_ok=True)

xeq = np.loadtxt(os.path.join(run, 'positions.txt'), ndmin=1)
n = len(xeq)
mu, nu = SF.MU_MPA, SF.NU
D = mu / (2 * np.pi * (1 - nu))

# element centres and stress (one-layer slab: every centre is at z = 0)
c = np.loadtxt(os.path.join(run, 'ABAQUS', 'OriginalCoordNodes.txt'), ndmin=2)
cen = {int(r[0]): r[1:25].reshape(8, 3).mean(axis=0) for r in c}
s = np.loadtxt(sfile, ndmin=2)
P = np.array([cen[int(e)] for e in s[:, 0]])
zs = np.unique(np.round(P[:, 2], 3))
if len(zs) > 1:
    keep = np.abs(P[:, 2] - zs[np.argmin(np.abs(zs))]) < 1e-3     # the layer nearest z = 0
    P, s = P[keep], s[keep]
with open(os.path.join(out, 'out', 'moose_result_w0001.csv'), 'w') as f:
    f.write('x,y,z,s_xx,s_yy,s_zz,s_yz,s_zx,s_xy\n')
    for p, r in zip(P, s):
        f.write('%.6f,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n' % (p[0], p[1], p[2], r[1], r[2], r[3], r[4], r[5], r[6]))
with open(os.path.join(out, 'positions.csv'), 'w') as f:
    f.write('window,' + ','.join('x%d' % i for i in range(n)) + '\n')
    f.write('1,' + ','.join('%.10g' % v for v in xeq) + '\n')
json.dump(dict(R=R, tau=tau, h=100.0, n=n, mu=mu, nu=nu, xeq=[float(v) for v in xeq],
               source_run=os.path.abspath(run), stress_file=os.path.basename(sfile), mode=mode),
          open(os.path.join(out, 'case.json'), 'w'), indent=1)

# force on every line: coupled = FE part + DD correction (long lines), as pileup_force.py
BX = np.ones(n)
fe = SF.fe_sxy(run, sfile, mode, xeq) * BX
dd = SF.dd_part(xeq, BX, eff_h, seg_tol, rc)
coup = fe + dd
pair, img, tot = pileup_ref.forces(xeq, R, D, tau)
res = coup + tau
dx = np.concatenate([[0.0], -np.linalg.solve(pileup_ref.jacobian(xeq, R, D, tau), res[1:])])
np.savetxt(os.path.join(out, 'force.csv'),
           np.column_stack([np.arange(n), xeq, np.full(n, np.nan), pair, img, fe, dd, coup, res, dx]),
           delimiter=',', header='i,x,paradis_alone,pair_ref,image_ref,fe_part,correction,coupled,residual,dx', comments='')
fr = np.abs(res[1:]) / tau
print('%s (%s, %s): residual force on the %d free dislocations / tau: mean %.2f %%, max %.2f %% (dislocation %d); '
      'head: coupled %.1f, reference %.1f MPa b'
      % (run, os.path.basename(sfile), mode, n - 1, 100 * fr.mean(), 100 * fr.max(), 1 + fr.argmax(), coup[0], pair[0] + img[0]))
print('wrote', out)
