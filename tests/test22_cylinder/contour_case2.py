# -*- coding: utf-8 -*-
"""Section 3.2 as contour maps: the coupled field beside Appendix C.

Fig. 6(c-f) of the paper shows, for each stress component, the spatial
distribution over the cylinder cross-section from the coupled model next
to the analytical one.  compare_case2.py does the line cuts through the
core; this does the maps, and adds the difference, which is the part that
can actually be read as a number.

The non-singular solution is evaluated with a = the run's EffSlip, because
that is the radius the eigenstrain was spread over -- the paper pairs
"Coupled (50b)" with "Nonsingular (50b)".

    python contour_case2.py <run dir> --effslip 50 --character edge \
        --stress <run dir>/stress_history/stress_020.txt

Agreement is reported over a ring, not the whole disc: inside a the two
cannot agree (the FEM has no sub-R_tol structure) and at the rim the
element layer is partly outside.  Default ring: a <= r <= 0.9 R.

    (11/26/2026, junho)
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

E, NU = 128640.0, 0.3400         # copper, see to_copper.py
MU = E / (2.0 * (1.0 + NU))
B = -1.0                         # the paper's Burgers sign

COLS = {'xx': 0, 'yy': 1, 'zz': 2, 'yz': 3, 'xz': 4, 'xy': 5}
EDGE_COMPS = ['xx', 'yy', 'zz', 'xy']
SCREW_COMPS = ['xz', 'yz']


def centroids(path):
    d = np.loadtxt(path, ndmin=2)
    ids = d[:, 0].astype(int)
    xyz = d[:, 1:25].reshape(len(d), 8, 3)
    return ids, xyz.mean(axis=1)


def element_stress(path):
    d = np.loadtxt(path, ndmin=2)
    return d[:, 0].astype(int), d[:, 1:7]


def analytic_xy(character, kind, x, y, a, R):
    """One closed form on scattered points, all six components, in MPa."""
    if character == 'edge':
        if kind == 'inf':
            return edge_infinite(x, y, MU, B, NU)
        if kind == 'cyl':
            return edge_cylinder(x, y, MU, B, NU, R)
        return edge_nonsingular(x, y, MU, B, NU, a)
    if kind == 'inf':
        return screw_infinite(x, y, MU, B)
    if kind == 'cyl':
        return screw_cylinder(x, y, MU, B, R)
    return screw_nonsingular(x, y, MU, B, a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rundir')
    ap.add_argument('--effslip', type=float, default=50.0)
    ap.add_argument('--character', default='edge', choices=['edge', 'screw'])
    ap.add_argument('--R', type=float, default=1200.0)
    ap.add_argument('--half', type=float, default=40.0,
                    help='half thickness in z of the slice shown [b]')
    ap.add_argument('--kind', default='ns', choices=['ns', 'cyl', 'inf'],
                    help='which closed form to compare against')
    ap.add_argument('--clip', type=float, default=98.0,
                    help='percentile of |coupled| that saturates the colour')
    ap.add_argument('--stress', default=None)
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
    mask_in = np.array([e in order for e in sids])
    cc, ss = c[keep], s[mask_in]
    print('%d elements with stress, %d located' % (len(s), len(cc)))

    sl = np.abs(cc[:, 2]) < a.half
    x, y, sv = cc[sl, 0], cc[sl, 1], ss[sl]
    r = np.hypot(x, y)
    print('slice |z| < %.0f b: %d elements, r %.1f .. %.1f b'
          % (a.half, sl.sum(), r.min(), r.max()))
    if sl.sum() < 50:
        sys.exit('too few elements in the slice; raise --half')

    ana = analytic_xy(a.character, a.kind, x, y, a.effslip, a.R)
    tri = mtri.Triangulation(x, y)
    # drop triangles whose centre falls outside the disc
    tc = np.column_stack([x[tri.triangles].mean(axis=1),
                          y[tri.triangles].mean(axis=1)])
    tri.set_mask(np.hypot(tc[:, 0], tc[:, 1]) > a.R)

    comps = EDGE_COMPS if a.character == 'edge' else SCREW_COMPS
    ring = (r >= a.effslip) & (r <= 0.9 * a.R)

    # The dislocation entered at +x and glided to the axis, so the
    # half-plane y = 0, x > 0 carries the slip step it left behind -- a
    # real displacement discontinuity that no infinite-medium or
    # axisymmetric closed form contains.  It is reported on its own
    # instead of being allowed to contaminate the field comparison.
    trace = (np.abs(y) < a.effslip) & (x > 0.0)
    field = ring & ~trace
    intrace = ring & trace

    fig, axes = plt.subplots(len(comps), 3,
                             figsize=(12.6, 3.9 * len(comps)), dpi=160)
    axes = np.atleast_2d(axes)

    print('')
    print('ring %.0f <= r <= %.0f b, split into field (%d elements) and the '
          'swept half-plane (%d)'
          % (a.effslip, 0.9 * a.R, int(field.sum()), int(intrace.sum())))
    print('')
    print('%-6s %11s %11s %11s %9s   %11s %9s' %
          ('comp', 'rms coupled', 'rms ana', 'rms diff', 'diff/ana',
           'trace diff', 'tr/ana'))
    for ir, comp in enumerate(comps):
        k = COLS[comp]
        fem = sv[:, k]
        ref = ana[:, k]
        dif = fem - ref

        rf = float(np.sqrt(np.mean(fem[field] ** 2)))
        ra = float(np.sqrt(np.mean(ref[field] ** 2)))
        rd = float(np.sqrt(np.mean(dif[field] ** 2)))
        rt = float(np.sqrt(np.mean(dif[intrace] ** 2))) if intrace.any() \
            else np.nan
        print('%-6s %11.4g %11.4g %11.4g %9.4f   %11.4g %9.4f'
              % (comp, rf, ra, rd, rd / ra if ra else np.nan,
                 rt, rt / ra if ra else np.nan))

        lim = float(np.percentile(np.abs(fem), a.clip))
        if not (lim > 0):
            lim = 1.0

        for ic, (panel, title) in enumerate(
                ((fem, 'Coupled'),
                 (ref, {'ns': 'Nonsingular', 'cyl': 'Finite cylinder',
                        'inf': 'Infinite'}[a.kind]),
                 (dif, 'Coupled - analytic'))):
            ax = axes[ir, ic]
            # The paper's Fig. 6 insets are a jet-family filled contour
            # (0 = green), so the deck can sit them side by side.  Set
            # CMAP=RdBu_r for the diverging version instead.
            cmap = os.environ.get('CMAP', 'jet')
            lv = np.linspace(-lim, lim, 17)
            m = ax.tricontourf(tri, np.clip(panel, -lim, lim), levels=lv,
                               cmap=cmap, vmin=-lim, vmax=lim, extend='both')
            th = np.linspace(0, 2 * np.pi, 361)
            ax.plot(a.R * np.cos(th), a.R * np.sin(th), '-',
                    color='0.25', lw=0.9)
            ax.plot(a.effslip * np.cos(th), a.effslip * np.sin(th), '--',
                    color='0.25', lw=0.9)
            ax.set_aspect('equal')
            ax.set_xlim(-1.03 * a.R, 1.03 * a.R)
            ax.set_ylim(-1.03 * a.R, 1.03 * a.R)
            ax.tick_params(labelsize=10)
            ax.set_xlabel('x [b]', fontsize=13)
            if ic == 0:
                ax.set_ylabel(r'$\sigma_{%s}$       y [b]' % comp,
                              fontsize=15)
            else:
                ax.set_yticklabels([])
            if ir == 0:
                ax.set_title(title, fontsize=14)
            cb = fig.colorbar(m, ax=ax, fraction=0.046, pad=0.03)
            cb.set_label('MPa', fontsize=11)
            cb.ax.tick_params(labelsize=9)

    # No suptitle: the deck puts the case in the slide title, and a figure
    # carries axes, legend and numbers only.
    fig.tight_layout()
    out = a.out or os.path.join(a.rundir, 'contour_%s_%.0f.png'
                                % (a.character, a.effslip))
    fig.savefig(out, facecolor='white')
    print('')
    print('wrote %s' % out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
