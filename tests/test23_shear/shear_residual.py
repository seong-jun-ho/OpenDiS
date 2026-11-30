# -*- coding: utf-8 -*-
"""Section 3.1: is the body left unstressed after the dislocation crosses?

The deck shears the top by exactly one Burgers vector while one edge
dislocation sweeps the whole plane y = 0.  The plastic shear it leaves
behind is meant to be the applied shear, so a correct model ends with no
residual stress.  Whatever is left over is error, and this measures it.

Each cycle's element stress is in stress_history/stress_NNN.txt, written
by the KEEP_STRESS wrapper: element id, then xx yy zz yz xz xy, then
temperature and the activation flag.

    python shear_residual.py <run dir> [<run dir> ...]

Reported per run:

    peak     the largest rms(sigma_xy) over the sweep -- how big the field
             got while the dislocation was in the middle of the body
    final    rms(sigma_xy) in the last cycle, after it has left
    final/peak   the number that should be small

sigma_xy is the component the shear drives; the others are reported too
because a residual in them would mean something else is wrong.

    (11/26/2026, junho)
"""
import os
import sys

import numpy as np

COLS = {'xx': 0, 'yy': 1, 'zz': 2, 'yz': 3, 'xz': 4, 'xy': 5}


def cycle_rms(path):
    d = np.loadtxt(path, ndmin=2)
    if d.size == 0:
        return None
    s = d[:, 1:7]
    return np.sqrt((s ** 2).mean(axis=0))


def main():
    runs = sys.argv[1:]
    if not runs:
        sys.exit(__doc__)

    print('%-14s %7s  %10s %10s %9s   %s'
          % ('run', 'cycles', 'peak |xy|', 'final |xy|', 'final/pk',
             'final rms  xx / yy / zz / yz / xz'))
    for rd in runs:
        hist = os.path.join(rd, 'stress_history')
        files = sorted(f for f in os.listdir(hist) if f.endswith('.txt')) \
            if os.path.isdir(hist) else []
        if not files:
            print('%-14s  no stress_history' % os.path.basename(rd))
            continue

        rms = []
        for f in files:
            r = cycle_rms(os.path.join(hist, f))
            if r is not None:
                rms.append(r)
        rms = np.array(rms)

        xy = rms[:, COLS['xy']]
        peak = float(xy.max())
        final = float(xy[-1])
        other = ' / '.join('%.3g' % rms[-1, COLS[c]]
                           for c in ('xx', 'yy', 'zz', 'yz', 'xz'))
        print('%-14s %7d  %10.4g %10.4g %9.4f   %s'
              % (os.path.basename(rd), len(rms), peak, final,
                 final / peak if peak else np.nan, other))

    print('')
    print('units: MPa.  peak is over the whole sweep, final is the last cycle.')
    print('final/peak is the residual the cancellation failed to remove.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
