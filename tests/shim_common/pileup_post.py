# -*- coding: utf-8 -*-
"""Case 3 (pile-up 8): residual force on each line, Shim's pileup_force.py measure, from one of our runs.

    coupled_i  = bx * sigma_xy^FE(x_i) + DD correction (long pinned lines, static_force.dd_part)
    residual_i = coupled_i + tau            (tau = 80 MPa, + = towards the lock at x = 0)
    report |residual| / tau over the 7 free lines; the locked one (i = 0) against pair_ref + image_ref

The reference columns (pair_ref, image_ref) and Shim's numbers come from his csv for the same
positions (analysis/pileup_fe/*.csv): recomputing the image of the line on the axis takes the
cyl_image series and is slow.  The FE stress is averaged over the rest snapshots (explicit ringing,
COWORK section 8).

usage: python3 pileup_post.py <run> <elem|interp> <eff_h> <seg_tol> <rc> <shim csv> <first> <last> [tau=80]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import static_force as SF   # noqa: E402

run, mode = sys.argv[1], sys.argv[2]
eff_h, seg_tol, rc = (float(v) for v in sys.argv[3:6])
shim = np.genfromtxt(sys.argv[6], delimiter=',', names=True)
n0, n1 = int(sys.argv[7]), int(sys.argv[8])
tau = float(sys.argv[9]) if len(sys.argv) > 9 else 80.0

X = np.loadtxt(os.path.join(run, 'positions.txt'), ndmin=1)
assert np.allclose(X, shim['x'], atol=1e-3), 'positions differ from the Shim csv'
S = [np.loadtxt(os.path.join(run, 'stress_history', 'stress_%03d.txt' % k), ndmin=2) for k in range(n0, n1 + 1)]
avg = os.path.join(run, 'stress_history', 'avg_%03d_%03d.txt' % (n0, n1))
np.savetxt(avg, np.mean(S, axis=0), fmt='%.8e')

BX = np.ones(len(X))                       # b along +x in test_pileup_force.py
fe = SF.fe_sxy(run, avg, mode, X) * BX
dd = SF.dd_part(X, BX, eff_h, seg_tol, rc)
coup = fe + dd
res = coup + tau
ref0 = shim['pair_ref'][0] + shim['image_ref'][0]
print('%s  %s  e%g t%g rc%g  stress avg %03d-%03d   (MPa b, + = towards the lock)' % (run, mode, eff_h, seg_tol, rc, n0, n1))
print('  i        x |  FE part   DD corr  (Shim corr) |  coupled  | residual  /tau   | Shim residual /tau')
for i in range(len(X)):
    print('  %d %9.2f | %8.2f %9.2f (%9.2f) | %9.2f | %8.2f %6.1f%% | %8.2f %6.1f%%'
          % (i, X[i], fe[i], dd[i], shim['correction'][i], coup[i], res[i], 100 * res[i] / tau,
             shim['residual'][i], 100 * shim['residual'][i] / tau))
fr = np.abs(res[1:]) / tau
fs = np.abs(shim['residual'][1:]) / tau
print('  free lines |residual|/tau: ours mean %.1f %% max %.1f %% (i=%d);  Shim mean %.1f %% max %.1f %%'
      % (100 * fr.mean(), 100 * fr.max(), 1 + fr.argmax(), 100 * fs.mean(), 100 * fs.max()))
print('  locked line: ours %.1f, Shim %.1f, reference %.1f  (ours %+.1f %%)'
      % (coup[0], shim['coupled'][0], ref0, 100 * (coup[0] / ref0 - 1)))
out = os.path.join(run, 'pileup_post_%s_e%g_t%g.csv' % (mode, eff_h, seg_tol))
np.savetxt(out, np.column_stack([np.arange(len(X)), X, fe, dd, coup, res, shim['pair_ref'], shim['image_ref']]),
           delimiter=',', header='i,x,fe_part,correction,coupled,residual,pair_ref,image_ref', comments='')
print('  ->', out)
