# -*- coding: utf-8 -*-
"""Section 3.2 in the paper's own Fig. 6 format.

compare_case2.py draws one run per figure in black and grey, which suits
the deck but cannot be laid beside Fig. 6.  The paper puts all three
plastic-volume radii in a single panel per component, in colour, on fixed
axes, with a jet contour inset:

    red solid       infinite cylinder          (C1 / C4)
    blue solid      finite cylinder            (C2 / C5)
    dashed          non-singular, one colour per R_tol
    open circles    coupled,      the same colour as its own R_tol

    sigma_xx  +-250 MPa,  every other component  +-150 MPa,  x  +-1200 b

Same loaders and the same closed forms as compare_case2, so the numbers
printed by that script and the curves drawn here cannot drift apart.

    python fig6_panel.py --character edge --out fig6_edge.png

    (11/30/2026, junho)
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_case2 as cc                                   # noqa: E402

# the paper's colours, read off Fig. 6's legend
C_INF, C_CYL = '#e8000b', '#0033cc'
C_TOL = {50: '#00a000', 100: '#00c8dc', 200: '#e000c8'}
YLIM = {'xx': 250.0}            # every other component uses 150
YLIM_DEFAULT = 150.0


def load(run, snap):
    eids, c = cc.centroids(os.path.join(run, 'ABAQUS',
                                        'OriginalCoordNodes.txt'))
    sids, s = cc.element_stress(os.path.join(run, 'stress_history', snap))
    order = {e: i for i, e in enumerate(eids)}
    keep = np.array([order[e] for e in sids if e in order])
    return c[keep], s


def inset(ax, cen, s, comp, R):
    """The paper's contour inset: one disk, jet, x and y arrows."""
    z = cen[:, 2]
    slab = np.abs(z - np.median(z)) < 30.0
    x, y, v = cen[slab, 0], cen[slab, 1], s[slab, cc.COLS[comp]]
    ins = ax.inset_axes([0.035, 0.585, 0.35, 0.40], zorder=6)
    lim = np.percentile(np.abs(v), 99.0)
    ins.tricontourf(mtri.Triangulation(x, y), np.clip(v, -lim, lim),
                    levels=np.linspace(-lim, lim, 17), cmap='jet',
                    extend='both')
    ins.set_aspect('equal')
    ins.set_xticks([])
    ins.set_yticks([])
    for sp in ins.spines.values():
        sp.set_visible(False)
    ins.set_xlim(-1.08 * R, 1.08 * R)
    ins.set_ylim(-1.08 * R, 1.08 * R)
    arr = dict(arrowstyle='-|>', color='k', lw=1.3, shrinkA=0, shrinkB=0)
    ins.annotate('', xy=(0, 0.98 * R), xytext=(0, -0.25 * R),
                 arrowprops=arr)
    ins.annotate('', xy=(0.98 * R, 0), xytext=(-0.25 * R, 0),
                 arrowprops=arr)
    ins.text(0.09 * R, 0.72 * R, 'y', fontsize=11, weight='bold')
    ins.text(0.70 * R, 0.12 * R, 'x', fontsize=11, weight='bold')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--character', default='edge', choices=['edge', 'screw'])
    ap.add_argument('--tols', default='50,100,200')
    ap.add_argument('--R', type=float, default=1200.0)
    ap.add_argument('--half', type=float, default=40.0)
    ap.add_argument('--snap', default='stress_018.txt')
    ap.add_argument('--rundir', default='.')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    tols = [int(t) for t in a.tols.split(',')]
    runs = {}
    for t in tols:
        d = os.path.join(a.rundir, '_run_%s%d' % (a.character, t))
        runs[t] = load(d, a.snap)
        print('%-22s %d elements' % (os.path.basename(d), len(runs[t][1])))

    panels = cc.EDGE_PANELS if a.character == 'edge' else cc.SCREW_PANELS
    ref_i = 1 if a.character == 'edge' else 0

    n = len(panels)
    fig, axes = plt.subplots(1, n, figsize=(5.6 * n, 4.9), dpi=160)
    axes = np.atleast_1d(axes)

    qa = np.linspace(-a.R, a.R, 3001)
    qa = qa[np.abs(qa) > 1.0]

    for ax, (comp, along) in zip(axes, panels):
        inf, cyl, _ = cc.analytic(a.character, comp, qa, tols[-1], a.R)
        ax.plot(qa, inf, '-', color=C_INF, lw=1.8, label='Infinite cylinder')
        ax.plot(qa, cyl, '-', color=C_CYL, lw=1.8, label='Finite cylinder')

        for t in sorted(tols, reverse=True):
            ns = cc.analytic(a.character, comp, qa, float(t), a.R)[2]
            ax.plot(qa, ns, '--', color=C_TOL[t], lw=1.4,
                    label='Nonsingular (%db)' % t)
        for t in sorted(tols, reverse=True):
            cen, s = runs[t]
            m = cc.band(cen, along, a.half)
            q = cen[m, 1] if along == 'y' else cen[m, 0]
            v = s[m, cc.COLS[comp]]
            o = np.argsort(q)
            ax.plot(q[o], v[o], 'o', ms=4.4, mfc='none', mec=C_TOL[t],
                    mew=1.1, label='Coupled (%db)' % t)

        lim = YLIM.get(comp, YLIM_DEFAULT)
        ax.set_ylim(-lim, lim)
        ax.set_xlim(-a.R, a.R)
        ax.grid(True, lw=0.5, color='0.88')
        ax.set_axisbelow(True)
        ax.set_xlabel('%s-coordinate[b]' % along, fontsize=14)
        ax.set_ylabel(r'$\sigma_{%s}$[MPa]' % comp, fontsize=16)
        ax.tick_params(labelsize=12)
        ax.legend(fontsize=9, loc='lower right', framealpha=0.95)
        inset(ax, runs[tols[-1]][0], runs[tols[-1]][1], comp, a.R)

    fig.tight_layout()
    fig.savefig(a.out)
    print('wrote %s' % a.out)


if __name__ == '__main__':
    main()
