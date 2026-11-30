# -*- coding: utf-8 -*-
"""Section 3.1, Eq. (12), measured on the deposit rather than the response.

slip_step.py reads the displacement the body ended up with, which mixes what
the VUMAT painted with how the body relaxed.  This reads the painted strain
straight out of the state variables, so it answers only the first half: did
the eigenstrain that went in add up to one Burgers vector?

Eq. (4) spreads a dislocation's slip over a cylinder of radius r_tol, so after
the line has passed an element at height y the accumulated engineering shear
there should be

    gamma(y) = 2 b sqrt(r_tol^2 - y^2) / (pi r_tol^2)

whose integral across the band is b for any r_tol.  Both the profile and the
integral are checked here.

The state layout was read off the dump rather than assumed: SDV5 and SDV7 hold
the two off-diagonal halves of the painted shear (equal and opposite), SDV13 is
the ever-painted flag and SDV30 the equivalent plastic strain, gamma/sqrt(3).

    python deposit_check.py <run dir> [<run dir> ...]

needs ABAQUS/sdv_last.txt from dump_sdv_odb.py.

    (11/27/2026, junho)
"""
import os
import sys

import numpy as np

X_LO = float(os.environ.get('X_LO', '-14'))
X_HI = float(os.environ.get('X_HI', '6'))
I_SDV5, I_SDV7, I_SDV13 = 4, 6, 12


def read_effslip(rd):
    log = os.path.join(rd, 'run.log')
    if os.path.isfile(log):
        with open(log) as fh:
            for line in fh:
                if 'plastic volume radius' in line:
                    try:
                        return abs(float(line.split('radius')[-1].split()[0]))
                    except (ValueError, IndexError):
                        pass
    return 1.6


def analytic_gamma(y, R):
    """Eq. (4) spread over the cylinder, as engineering shear."""
    g = np.zeros_like(y, dtype=float)
    m = np.abs(y) < R
    g[m] = 2.0 * np.sqrt(R * R - y[m] * y[m]) / (np.pi * R * R)
    return g


def main():
    runs = sys.argv[1:]
    if not runs:
        sys.exit(__doc__)

    for rd in runs:
        f = os.path.join(rd, 'ABAQUS', 'sdv_last.txt')
        if not os.path.isfile(f):
            print('%s: no sdv_last.txt' % os.path.basename(rd))
            continue
        d = np.loadtxt(f, ndmin=2)
        xyz, s = d[:, :3], d[:, 3:]
        sel = (xyz[:, 0] > X_LO) & (xyz[:, 0] < X_HI)
        y, S = xyz[sel, 1], s[sel]

        R = read_effslip(rd)
        planes = np.unique(np.round(y, 4))
        h = float(planes[1] - planes[0])

        gam, flag = [], []
        for v in planes:
            m = np.abs(y - v) < 1e-6
            gam.append(S[m, I_SDV7].mean() - S[m, I_SDV5].mean())
            flag.append(S[m, I_SDV13].mean())
        gam = np.array(gam)
        flag = np.array(flag)

        ana = analytic_gamma(planes, R)
        band = flag > 0.5
        print('%s   r_tol = %.1f b, element %.2f b' %
              (os.path.basename(rd), R, h))
        print('  painted band %.2f b thick (%d planes), analytic 2 r_tol = %.2f b'
              % (band.sum() * h, band.sum(), 2 * R))
        print('  %8s %12s %12s %8s' % ('y [b]', 'painted', 'Eq. (4)', 'ratio'))
        for v, g, a, fl in zip(planes, gam, ana, flag):
            if fl <= 0.5 and a <= 0.0:
                continue
            print('  %8.2f %12.5f %12.5f %8.3f'
                  % (v, g, a, g / a if a else np.nan))
        print('  integral  %.4f b   (Eq. 12 says 1.0, any r_tol)'
              % (gam.sum() * h))
        print('')
    return 0


if __name__ == '__main__':
    sys.exit(main())
