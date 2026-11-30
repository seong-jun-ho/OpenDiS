# -*- coding: utf-8 -*-
"""Section 3.1: the displacement profile across the slip plane, drawn.

slip_step.py reduces u_x(y) to one number by fitting a line on each side of
the smeared band and reading off the gap.  That number came out below b and
moved with r_tol, which Eq. (12) says it should not, so this draws the profile
the number came from: u_x against y, averaged over the plateau behind the
dislocation, with the two fits and the band drawn on top.

Whatever the missing fraction is, it has to be visible here -- either the
profile leaves the fitted line before reaching the band (the fit is being
asked to extrapolate through curvature), or it does not, and the step really
is short.

    python slip_profile.py <out.png> <run dir> [<run dir> ...]

    (11/27/2026, junho)
"""
import os
import sys

import numpy as np

Y_CUT = float(os.environ.get('Y_CUT', '9'))
X_LO = float(os.environ.get('X_LO', '-14'))
X_HI = float(os.environ.get('X_HI', '6'))
NBIN = int(os.environ.get('NBIN', '0'))   # 0 = one bin per node plane


def read_u(path):
    d = np.loadtxt(path, ndmin=2)
    return d[:, :3], d[:, 3:6]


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


def profile(rd):
    """u_x averaged over the plateau window, one point per plane of nodes."""
    p, u = read_u(os.path.join(rd, 'ABAQUS', 'u_last.txt'))
    sel = (p[:, 0] > X_LO) & (p[:, 0] < X_HI)
    y, ux = p[sel, 1], u[sel, 0]
    planes = np.unique(np.round(y, 4))
    m = np.array([ux[np.abs(y - v) < 1e-4].mean() for v in planes])
    return planes, m


def fits(y, ux, hw):
    lo = (y < -hw) & (y > -Y_CUT)
    hi = (y > +hw) & (y < +Y_CUT)
    c_lo, a_lo = np.polyfit(y[lo], ux[lo], 1)
    c_hi, a_hi = np.polyfit(y[hi], ux[hi], 1)
    return (c_lo, a_lo), (c_hi, a_hi), a_hi - a_lo


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, runs = sys.argv[1], sys.argv[2:]

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, len(runs), figsize=(4.3 * len(runs), 4.4),
                           squeeze=False)
    ax = ax[0]

    for a, rd in zip(ax, runs):
        hw = read_effslip(rd)
        y, ux = profile(rd)
        (c_lo, a_lo), (c_hi, a_hi), step = fits(y, ux, hw)

        a.axhspan(-hw, hw, color='0.92', zorder=0)
        a.plot(ux, y, 'o', ms=3.5, color='k', zorder=3)
        yy = np.linspace(-Y_CUT, 0, 50)
        a.plot(a_lo + c_lo * yy, yy, '-', color='0.5', lw=1.4, zorder=2)
        yy = np.linspace(0, Y_CUT, 50)
        a.plot(a_hi + c_hi * yy, yy, '-', color='0.5', lw=1.4, zorder=2)
        a.plot([a_lo, a_hi], [0, 0], '-', color='k', lw=2.2, zorder=4)

        a.set_title(r'$r_{tol}$ = %.1f b    step = %.3f b' % (hw, step),
                    fontsize=10)
        a.set_xlabel(r'$u_x$  [b]')
        a.set_ylim(-Y_CUT - 0.5, Y_CUT + 0.5)
        a.grid(True, lw=0.4, color='0.88')
        a.set_axisbelow(True)
        print('%-22s r_tol %4.1f  step %.4f  slopes %.4e / %.4e'
              % (os.path.basename(rd), hw, step, c_lo, c_hi))
    ax[0].set_ylabel(r'$y$  [b]')

    fig.tight_layout()
    fig.savefig(out, dpi=170)
    print('wrote %s' % out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
