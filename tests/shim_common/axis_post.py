# -*- coding: utf-8 -*-
"""Case 2, Shim's configuration (verify2_opposite_dislocation_pair): force on B (x = +d/2, b = -x) at every held separation.
For each d of output/hold_schedule.csv: average the kept stress files inside that hold (dropping the first
SKIP), then  coupled = bx * sigma_xy^FE(+d/2) + DD correction on long pinned lines (static_force.dd_part),
as for the other cases.  Reference = Shim's csv column 'reference' at the same d.
Writes <out csv> in the columns Shim's case2_fe_fig.py reads:  d, fe_stress_MPa, paradis_total, reference.

usage (server): python3 axis_post.py <run dir> <elem|interp> <eff_h> <seg_tol> <rc> <shim csv> <out csv> [SKIP=2]
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import static_force as SF  # noqa: E402

run, mode = sys.argv[1], sys.argv[2]
eff_h, seg_tol, rc = (float(v) for v in sys.argv[3:6])
shim = np.genfromtxt(sys.argv[6], delimiter=',', names=True)
out = sys.argv[7]
SKIP = int(sys.argv[8]) if len(sys.argv) > 8 else 2
sch = np.loadtxt(os.path.join(run, 'output', 'hold_schedule.csv'), delimiter=',', skiprows=1, ndmin=2)
files = {int(os.path.basename(f)[7:10]): f for f in glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt'))}
rows = []
print('%s  %s  eff_h %g  cut %g  rc %g   (MPa b, negative = towards the partner)' % (run, mode, eff_h, seg_tol, rc))
print('     d   files   FE        DD        total     reference   error')
for d in sorted(set(sch[sch[:, 2] == 1, 1])):
    st = sch[(sch[:, 2] == 1) & (np.abs(sch[:, 1] - d) < 1e-6), 0].astype(int)
    ks = [k for k in sorted(files) if st.min() + SKIP <= k <= st.max()]
    if not ks:
        print('  %6.0f  no files in the hold' % d)
        continue
    avg = os.path.join(run, 'stress_history', 'avg_d%04d.txt' % int(d))
    np.savetxt(avg, np.mean([np.loadtxt(files[k], ndmin=2) for k in ks], axis=0), fmt='%.8e')
    X = np.array([-0.5 * d, 0.5 * d]); BX = np.array([1.0, -1.0])
    fe = SF.fe_sxy(run, avg, mode, X) * BX
    dd = SF.dd_part(X, BX, eff_h, seg_tol, rc)
    i = np.argmin(np.abs(shim['d'] - d))
    ref = shim['reference'][i] if abs(shim['d'][i] - d) < 1e-6 else np.nan
    tot = fe[1] + dd[1]
    rows.append((d, fe[1], tot, ref))
    print('  %6.0f  %2d-%2d  %8.3f  %8.3f  %8.3f  %8.3f   %5.1f %%' % (d, ks[0], ks[-1], fe[1], dd[1], tot, ref, 100 * abs(tot / ref - 1)))
np.savetxt(out, np.array(rows), delimiter=',', header='d,fe_stress_MPa,paradis_total,reference', comments='')
e = [100 * abs(r[2] / r[3] - 1) for r in rows]
print('  mean %.1f %%, max %.1f %%  ->  %s' % (np.mean(e), np.max(e), out))
