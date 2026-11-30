# -*- coding: utf-8 -*-
"""Put the coupled stress field next to Appendix C.

Reads what a Section 3.2 run left behind -- the element stresses the VUMAT
wrote, and the element corner coordinates -- and plots them against the
closed-form solutions along a line through the core, the way Fig. 6 does.

The core radius of the non-singular solution is the run's EffSlip: the
paper pairs "Coupled (50b)" with "Nonsingular (50b)".

    python compare_case2.py <run dir> [--effslip 50] [--character edge]

The run directory is the one run_cyl.sh made, holding ABAQUS/ and
sample_run/.

    (11/18/2026, junho)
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
from analytic_fields import (edge_infinite, edge_cylinder,       # noqa: E402
                             edge_nonsingular, screw_infinite,
                             screw_cylinder, screw_nonsingular)

E, NU = 128640.0, 0.3400         # copper, read off the paper's
MU = E / (2.0 * (1.0 + NU))      # own Fig. 6 curves (see to_copper.py)
B = -1.0                         # the paper's Burgers sign

# Output_stress columns after the element id, as read_element_stress reads
# them: xx yy zz yz zx xy (and then temperature)
COLS = {'xx': 0, 'yy': 1, 'zz': 2, 'yz': 3, 'xz': 4, 'xy': 5}
# which component is worth looking at, and along which axis Fig. 6 cuts
EDGE_PANELS = [('xx', 'y'), ('yy', 'y'), ('zz', 'y'), ('xy', 'x')]
SCREW_PANELS = [('xz', 'y'), ('yz', 'x')]


def centroids(path):
    d = np.loadtxt(path, ndmin=2)
    ids = d[:, 0].astype(int)
    xyz = d[:, 1:25].reshape(len(d), 8, 3)
    return ids, xyz.mean(axis=1)


def element_stress(path):
    d = np.loadtxt(path, ndmin=2)
    return d[:, 0].astype(int), d[:, 1:7]


def band(c, along, half):
    """Elements within half of the line through the core along `along`."""
    if along == 'y':
        return (np.abs(c[:, 0]) < half) & (np.abs(c[:, 2]) < half)
    return (np.abs(c[:, 1]) < half) & (np.abs(c[:, 2]) < half)


def analytic(character, comp, q, a, R):
    """The three closed forms sampled on the same line, in MPa."""
    if character == 'edge':
        x, y = (np.zeros_like(q), q) if comp != 'xy' else (q, np.zeros_like(q))
        f = (lambda: edge_infinite(x, y, MU, B, NU),
             lambda: edge_cylinder(x, y, MU, B, NU, R),
             lambda: edge_nonsingular(x, y, MU, B, NU, a))
    else:
        x, y = (np.zeros_like(q), q) if comp != 'yz' else (q, np.zeros_like(q))
        f = (lambda: screw_infinite(x, y, MU, B),
             lambda: screw_cylinder(x, y, MU, B, R),
             lambda: screw_nonsingular(x, y, MU, B, a))
    k = COLS[comp]
    return [g()[:, k] for g in f]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rundir')
    ap.add_argument('--effslip', type=float, default=50.0)
    ap.add_argument('--character', default='edge', choices=['edge', 'screw'])
    ap.add_argument('--R', type=float, default=1200.0)
    ap.add_argument('--half', type=float, default=40.0,
                    help='half width of the band of elements sampled [b]')
    ap.add_argument('--stress', default=None,
                    help='the element stress file; the default is the '
                         'snapshot, which keeps only the FIRST cycle and is '
                         'therefore all zeros -- use stress_history/')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()

    eids, c = centroids(os.path.join(a.rundir, 'ABAQUS',
                                     'OriginalCoordNodes.txt'))
    sp = a.stress or os.path.join(a.rundir, 'sample_run',
                                  'Output_stress0001.txt')
    sids, s = element_stress(sp)
    print('stress from %s' % sp)
    order = {e: i for i, e in enumerate(eids)}
    keep = np.array([order[e] for e in sids if e in order])
    sids = np.array([e for e in sids if e in order])
    cc = c[keep]
    print('%d elements with stress, %d located' % (len(s), len(cc)))

    panels = EDGE_PANELS if a.character == 'edge' else SCREW_PANELS
    n = len(panels)
    fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 4.6), dpi=160)
    axes = np.atleast_1d(axes)

    # which closed form this character is scored against, and so which
    # curve the eye should land on
    ref_i = 1 if a.character == 'edge' else 0
    ref_name = ('infinite', 'finite cylinder')[ref_i]

    for ax, (comp, along) in zip(axes, panels):
        m = band(cc, along, a.half)
        q = cc[m, 1] if along == 'y' else cc[m, 0]
        v = s[m, COLS[comp]]
        o = np.argsort(q)
        q, v = q[o], v[o]

        qa = np.linspace(-a.R, a.R, 3001)
        qa = qa[np.abs(qa) > 1.0]
        inf, cyl, ns = analytic(a.character, comp, qa, a.effslip, a.R)

        # Black and grey only, told apart by line style, so the panel
        # survives the deck's palette and a monochrome print.  The
        # reference is bold and drawn last so the markers cannot bury it.
        # same order analytic() returns them in, so ref_i indexes both
        curves = [(inf, 'infinite'), (cyl, 'finite cylinder')]
        other = curves[1 - ref_i]
        ax.plot(qa, other[0], ':', color='0.6', lw=1.6, label=other[1],
                zorder=2)
        ax.plot(qa, ns, '--', color='0.4', lw=1.7, zorder=2,
                label='non-singular, a = %.0f b' % a.effslip)
        ax.plot(q, v, 'o', ms=5.0, mfc='none', mec='0.0', mew=1.1,
                zorder=3, label='coupled (EffSlip %.0f b)' % a.effslip)
        ax.plot(qa, curves[ref_i][0], '-', color='0.0', lw=2.2, zorder=4,
                label='%s  (reference)' % curves[ref_i][1])

        lim = np.percentile(np.abs(ns), 99.5) * 1.6
        ax.set_ylim(-lim, lim)
        ax.set_xlim(-a.R, a.R)
        ax.axhline(0, color='#cccccc', lw=0.6)
        ax.axvline(0, color='#cccccc', lw=0.6)
        ax.set_xlabel('%s-coordinate [b]' % along, fontsize=14)
        ax.set_ylabel(r'$\sigma_{%s}$  [MPa]' % comp, fontsize=16)
        ax.tick_params(labelsize=12)
        ax.legend(fontsize=11, loc='lower right', framealpha=0.95)

        # Fig. 6 carries a contour of the same component inside the panel,
        # upper left, with x and y arrows drawn on it.  Same here, so the
        # two figures can be laid side by side and read the same way.
        zc = cc[:, 2]
        slab = np.abs(zc - np.median(zc)) < 30.0
        xi, yi, vi = cc[slab, 0], cc[slab, 1], s[slab, COLS[comp]]
        ins = ax.inset_axes([0.035, 0.585, 0.35, 0.40], zorder=6)
        cl = np.percentile(np.abs(vi), 99.0)
        ins.tricontourf(mtri.Triangulation(xi, yi), np.clip(vi, -cl, cl),
                        levels=np.linspace(-cl, cl, 17), cmap='jet',
                        extend='both')
        ins.set_aspect('equal')
        ins.set_xticks([]); ins.set_yticks([])
        for sp in ins.spines.values():
            sp.set_visible(False)
        ins.set_xlim(-1.08 * a.R, 1.08 * a.R)
        ins.set_ylim(-1.08 * a.R, 1.08 * a.R)
        arr = dict(arrowstyle='-|>', color='k', lw=1.3,
                   shrinkA=0, shrinkB=0)
        ins.annotate('', xy=(0, 0.98 * a.R), xytext=(0, -0.25 * a.R),
                     arrowprops=arr)
        ins.annotate('', xy=(0.98 * a.R, 0), xytext=(-0.25 * a.R, 0),
                     arrowprops=arr)
        ins.text(0.08 * a.R, 0.74 * a.R, 'y', fontsize=11, weight='bold')
        ins.text(0.72 * a.R, 0.10 * a.R, 'x', fontsize=11, weight='bold')

        # Which closed form is the reference depends on the character.
        # The edge sits on the axis of a finite cylinder and feels the image
        # traction, so C5.  The screw's only component is sigma_theta-z, so
        # the lateral traction vanishes identically and there is no image
        # term to correct -- Section 3.2 constrains the ends and says so in
        # as many words.  Scoring the screw against C2 is what once made it
        # look 56-88 % wrong.
        # The glide left a real slip step on y = 0, x > 0.  The cut taken
        # ALONG x lies inside it, so that panel is reported as trace, not
        # as an error.
        on_trace = (along == 'x')
        far = np.abs(q) > 3.0 * a.effslip
        if far.sum() > 3:
            at = analytic(a.character, comp, q[far], a.effslip, a.R)[ref_i]
            den = np.max(np.abs(at))
            err = np.max(np.abs(v[far] - at)) / den if den > 0 else np.nan
            print('  %s along %s vs %-15s: %d points, worst %.1f %% of peak '
                  'beyond 3 EffSlip%s'
                  % (comp, along, ref_name, m.sum(), 100 * err,
                     '   (slip trace -- not an error)' if on_trace else ''))

    # No suptitle: the deck puts the case in the slide title, and a figure
    # carries axes, legend and numbers only.
    fig.tight_layout()
    out = a.out or os.path.join(a.rundir, 'compare_%s_%.0f.png'
                                % (a.character, a.effslip))
    fig.savefig(out, facecolor='white')
    print('wrote %s' % out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
