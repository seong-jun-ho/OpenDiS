# -*- coding: utf-8 -*-
"""Section 3.1 figures: Fig. 5(c) plastic spin, Fig. 5(d) the r_tol sweep.

Fig. 5(d) is the paper's quantitative claim, in two parts:

    "the shear strain within the discrete distribution volume decreases as
     the size of the distribution volume increases.  Meanwhile, the amount
     of the shear displacement is maintained with the same size as the
     Burgers vector regardless of the size of the distribution volume due
     to the consistency condition (Equ. 12)."

So the left panel draws the shear through the band for each r_tol against
Equ. (4)'s cylindrical spread, and the right panel is the area under each --
the shear displacement -- which is the thing that must not move.

Fig. 5(c) is the deformed body with and without the plastic spin.  The
difference lives in the shape of the swept region, so the mesh is drawn
deformed with the painted elements filled.

    python fig_shear_31.py <out-prefix>

run it from tests/test23_shear; needs ABAQUS/sdv_last.txt and
ABAQUS/u_last.txt in each run directory.

    (11/28/2026, junho)
"""
import os
import sys

import numpy as np

X_LO, X_HI = -14.0, 6.0
I_P12, I_P21, I_FLAG = 4, 6, 12      # SDV5, SDV7, SDV13
LX, LY = 40.0, 20.0

SWEEP = [('_run_spin1_r16_n80', 1.6),
         ('_run_spin1_r32_f', 3.2),
         ('_run_spin1_r64_n80', 6.4)]
SPIN = [('_run_spin1_r16_f', 'with plastic spin'),
        ('_run_spin0_r16_f', 'without plastic spin')]


def load(rd, name='sdv_last.txt'):
    return np.loadtxt(os.path.join(rd, 'ABAQUS', name), ndmin=2)


def band_profile(rd):
    """Accumulated shear through the band, and the painted flag, per y plane.

    The accumulated plastic shear is not stored -- SDV15..20 hold one
    increment and are empty once the dislocation has gone.  What does
    accumulate is the crystal rotation tensor P (SDV4..12), whose
    off-diagonal pair is the rotation the deposited slip drove; for a
    simple shear gamma that is gamma / 2 on each side, so P21 - P12 is
    gamma itself.  That tensor is also exactly what Section 3.1 exists to
    verify.
    """
    d = load(rd)
    xyz, s = d[:, :3], d[:, 3:]
    sel = (xyz[:, 0] > X_LO) & (xyz[:, 0] < X_HI)
    y, S = xyz[sel, 1], s[sel]
    planes = np.unique(np.round(y, 4))
    gam = np.array([S[np.abs(y - v) < 1e-6, I_P21].mean()
                    - S[np.abs(y - v) < 1e-6, I_P12].mean() for v in planes])
    flag = np.array([S[np.abs(y - v) < 1e-6, I_FLAG].mean() for v in planes])
    return planes, gam, flag, float(planes[1] - planes[0])


def analytic_gamma(y, R):
    g = np.zeros_like(y, dtype=float)
    m = np.abs(y) < R
    g[m] = 2.0 * np.sqrt(R * R - y[m] * y[m]) / (np.pi * R * R)
    return g


def fig_d(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4),
                           gridspec_kw={'width_ratios': [1.45, 1]})
    styles = ['o', 's', '^']
    greys = ['0.0', '0.35', '0.6']
    areas, labels = [], []

    yy = np.linspace(-9, 9, 1200)
    for (rd, R), mk, col in zip(SWEEP, styles, greys):
        y, gam, flag, h = band_profile(rd)
        m = np.abs(y) < 8.5
        ax[0].plot(gam[m], y[m], mk, ms=4.5, color=col, mfc='none',
                   label=r'$r_{tol}$ = %.1f b' % R)
        ax[0].plot(analytic_gamma(yy, R), yy, '-', color=col, lw=1.1)
        areas.append(float((gam * h).sum()))
        labels.append(R)

    ax[0].set_xlabel(r'shear  $\gamma$  through the band')
    ax[0].set_ylabel(r'$y$  [b]')
    ax[0].set_ylim(-8, 8)
    ax[0].grid(True, lw=0.4, color='0.88')
    ax[0].set_axisbelow(True)
    ax[0].legend(frameon=False, fontsize=9)

    ax[1].axhline(1.0, color='0.45', lw=1.5)
    ax[1].plot(labels, areas, 'o-', ms=7, color='k', lw=1.3)
    for R, a in zip(labels, areas):
        ax[1].annotate('%.3f' % a, (R, a), textcoords='offset points',
                       xytext=(0, 9), ha='center', fontsize=9)
    ax[1].set_xlabel(r'$r_{tol}$  [b]')
    ax[1].set_ylabel(r'$\int \gamma \, dy$   [b]')
    ax[1].set_ylim(0.0, 1.35)
    ax[1].set_xlim(0, 7.5)
    ax[1].grid(True, lw=0.4, color='0.88')
    ax[1].set_axisbelow(True)

    fig.tight_layout()
    fig.savefig(out, dpi=170)
    print('wrote %s' % out)
    for R, a in zip(labels, areas):
        print('   r_tol %4.1f b   peak %.4f   integral %.4f b'
              % (R, analytic_gamma(np.array([0.0]), R)[0], a))


def fig_c(out, mag=6.0):
    """The deformed body with and without the plastic spin.

    The mesh is a regular grid, so one z slice of it rebuilds as an
    (nx+1) x (ny+1) array of nodes and the painted elements index straight
    into the cells between them.  Drawing the painted cells as deformed
    quads, rather than as markers at their original centroids, is what makes
    the shape of the swept region visible at all.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection

    fig, ax = plt.subplots(2, 1, figsize=(9.0, 6.4))
    for a, (rd, title) in zip(ax, SPIN):
        u = load(rd, 'u_last.txt')
        p, du = u[:, :3], u[:, 3:6]
        d = load(rd)
        xyz, s = d[:, :3], d[:, 3:]

        zs = np.unique(np.round(p[:, 2], 4))
        zc = zs[len(zs) // 2]
        m = np.abs(p[:, 2] - zc) < 1e-4
        xs = np.unique(np.round(p[m, 0], 4))
        ys = np.unique(np.round(p[m, 1], 4))
        ix = np.searchsorted(xs, np.round(p[m, 0], 4))
        iy = np.searchsorted(ys, np.round(p[m, 1], 4))
        X = np.full((len(xs), len(ys)), np.nan)
        Y = np.full((len(xs), len(ys)), np.nan)
        X[ix, iy] = p[m, 0] + mag * du[m, 0]
        Y[ix, iy] = p[m, 1] + mag * du[m, 1]

        # element centroids sit half a cell in from the node grid
        ez = np.unique(np.round(xyz[:, 2], 4))
        em = np.abs(xyz[:, 2] - ez[len(ez) // 2]) < 1e-4
        cx = np.round(xyz[em, 0], 4)
        cy = np.round(xyz[em, 1], 4)
        jx = np.searchsorted(xs, cx) - 1
        jy = np.searchsorted(ys, cy) - 1
        painted = s[em, I_FLAG] > 0.5

        quads = []
        for i, j in zip(jx[painted], jy[painted]):
            quads.append([(X[i, j], Y[i, j]), (X[i + 1, j], Y[i + 1, j]),
                          (X[i + 1, j + 1], Y[i + 1, j + 1]),
                          (X[i, j + 1], Y[i, j + 1])])
        a.add_collection(PolyCollection(quads, facecolors='0.55',
                                        edgecolors='none', zorder=2))

        segs = []
        for j in range(0, len(ys), 4):
            segs.append(np.column_stack([X[:, j], Y[:, j]]))
        for i in range(0, len(xs), 4):
            segs.append(np.column_stack([X[i, :], Y[i, :]]))
        a.add_collection(LineCollection(segs, colors='0.75', lw=0.6, zorder=1))

        a.set_title('%s   (displacement x%.0f)' % (title, mag), fontsize=10)
        a.set_xlim(-0.62 * LX, 0.62 * LX)
        a.set_ylim(-0.62 * LY, 0.62 * LY)
        a.set_aspect('equal')
        a.set_ylabel(r'$y$  [b]')
    ax[-1].set_xlabel(r'$x$  [b]')

    fig.tight_layout()
    fig.savefig(out, dpi=170)
    print('wrote %s' % out)


def main():
    pre = sys.argv[1] if len(sys.argv) > 1 else 'fig_shear'
    fig_d(pre + '_rtol.png')
    fig_c(pre + '_spin.png')
    return 0


if __name__ == '__main__':
    sys.exit(main())
