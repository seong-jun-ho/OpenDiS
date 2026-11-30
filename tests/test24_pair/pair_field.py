# -*- coding: utf-8 -*-
"""Section 3.3 as a field: the coupled stress of a dislocation PAIR.

pair_compare.py reduces a Section 3.3 run to one number per separation --
the interaction force.  This does for the pair what contour_case2.py and
compare_case2.py do for the single dislocation: the stress map and the
line cuts, beside the closed form.

The reference here is the superposition of two non-singular edge fields,

    sigma(x, y) = sigma_NS(x + d/2, y; +b, a) + sigma_NS(x - d/2, y; -b, a)

with a = the run's R_tol, because that is the radius the eigenstrain was
spread over.  No image term is included: edge_cylinder is the closed form
for a dislocation ON the axis, and these two sit off it.  At R = 3900 b
with d <= 800 b both lines are deep inside the body, and Section 3.3
already showed the free-surface term is below the explicit noise anyway.

Why this is worth drawing at all: inside d < 2 R_tol the two plastic
volumes overlap, so the coupled field is NOT the superposition -- the
difference panel is the double counting that Eq. (30) exists to remove.
The correction enters at the force, not at the field, so the map is the
same whether the correction is on or off; what it shows is the reason the
correction is needed.

    python pair_field.py <run dir> [--navg 8] [--view 2400]

A single explicit frame still rings, so the default is the mean of the
last --navg snapshots in stress_history/, which is the same settle window
pair_compare.py averages the force over.

    (11/29/2026, junho)
"""
import argparse
import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analytic_fields import edge_nonsingular                    # noqa: E402

E, NU = 128640.0, 0.3400         # copper, read off the paper's
MU = E / (2.0 * (1.0 + NU))      # own Fig. 6 curves (see to_copper.py)
B = -1.0                         # the paper's Burgers sign

COLS = {'xx': 0, 'yy': 1, 'zz': 2, 'yz': 3, 'xz': 4, 'xy': 5}
COMPS = ['xx', 'yy', 'zz', 'xy']
# which line each component is read along, and through what
PANELS = [('xx', 'y'), ('yy', 'y'), ('zz', 'y'), ('xy', 'x')]


def centroids(path):
    d = np.loadtxt(path, ndmin=2)
    ids = d[:, 0].astype(int)
    xyz = d[:, 1:25].reshape(len(d), 8, 3)
    return ids, xyz.mean(axis=1)


def element_stress(path):
    d = np.loadtxt(path, ndmin=2)
    return d[:, 0].astype(int), d[:, 1:7]


def mean_stress(rundir, navg):
    """Element stress averaged over the last navg snapshots.

    One explicit frame carries the ringing that made the d >= 1600 b force
    unusable; the settle window is what pair_compare.py reports the force
    from, so the field is read the same way.
    """
    files = sorted(glob.glob(os.path.join(rundir, 'stress_history',
                                          'stress_*.txt')))
    if not files:
        one = os.path.join(rundir, 'ABAQUS', 'Output_stress0001.txt')
        print('no stress_history, falling back to %s' % one)
        return element_stress(one)
    use = files[-navg:] if navg > 0 else files[-1:]
    ids0, acc = element_stress(use[0])
    for f in use[1:]:
        ids, s = element_stress(f)
        assert np.array_equal(ids, ids0), 'element order moved in %s' % f
        acc = acc + s
    print('stress = mean of %d snapshots, %s .. %s'
          % (len(use), os.path.basename(use[0]), os.path.basename(use[-1])))
    return ids0, acc / float(len(use))


def read_d(rundir):
    """The separation the driver printed, so the tag cannot drift from it."""
    log = os.path.join(rundir, 'run.log')
    if os.path.isfile(log):
        with open(log) as fh:
            for line in fh:
                if '(d =' in line:
                    try:
                        return float(line.split('(d =')[1].split('b')[0])
                    except (ValueError, IndexError):
                        pass
    tag = os.path.basename(rundir.rstrip('/\\'))
    return float(tag.split('_d')[-1]) if '_d' in tag else 800.0


def analytic_pair(x, y, d, a):
    """Two non-singular edge fields, opposite signs, at x = -+ d/2."""
    return (edge_nonsingular(x + 0.5 * d, y, MU, +B, NU, a)
            + edge_nonsingular(x - 0.5 * d, y, MU, -B, NU, a))


def masks(x, y, d, a, R, window):
    """Field, core and swept-trace masks.

    Dislocation 1 walked in from -R and stopped at -d/2, dislocation 2 from
    +R to +d/2, so the slip steps they left live on y = 0 OUTSIDE the pair,
    at |x| > d/2.  Between the two there is no trace -- that strip is clean
    field, and it is the strip the interaction force comes from.

    The field window is the plotted box, not the whole disc.  A pair is a
    dipole, so its stress falls as 1/r^2 where a single dislocation falls
    as 1/r: past a few d the closed form is already near zero and an rms
    ratio there divides the explicit ringing by nothing.  Section 3.3
    measured exactly that limit on the force.
    """
    r = np.hypot(x, y)
    r1 = np.hypot(x + 0.5 * d, y)
    r2 = np.hypot(x - 0.5 * d, y)
    core = (r1 < a) | (r2 < a)
    trace = (np.abs(y) < a) & (np.abs(x) > 0.5 * d)
    field = (r <= 0.9 * R) & ~core & ~trace &             (np.abs(x) < window) & (np.abs(y) < window)
    return field, core, trace


def fig_contour(x, y, sv, d, a, R, view, out):
    ana = analytic_pair(x, y, d, a)
    field, core, trace = masks(x, y, d, a, R, view)

    tri = mtri.Triangulation(x, y)
    tc = np.column_stack([x[tri.triangles].mean(axis=1),
                          y[tri.triangles].mean(axis=1)])
    tri.set_mask(np.hypot(tc[:, 0], tc[:, 1]) > R)

    fig, axes = plt.subplots(len(COMPS), 3, figsize=(13.0, 3.9 * len(COMPS)),
                             dpi=160)
    axes = np.atleast_2d(axes)

    print('')
    print('field %d elements (|x|,|y| < %.0f b, both cores and the swept '
          'strip removed), strip %d'
          % (int(field.sum()), view, int(trace.sum())))
    print('')
    print('%-6s %11s %11s %11s %9s' %
          ('comp', 'rms coupled', 'rms ana', 'rms diff', 'diff/ana'))
    rows = []
    for ir, comp in enumerate(COMPS):
        k = COLS[comp]
        fem, ref = sv[:, k], ana[:, k]
        dif = fem - ref
        rf = float(np.sqrt(np.mean(fem[field] ** 2)))
        ra = float(np.sqrt(np.mean(ref[field] ** 2)))
        rd = float(np.sqrt(np.mean(dif[field] ** 2)))
        print('%-6s %11.4g %11.4g %11.4g %9.4f'
              % (comp, rf, ra, rd, rd / ra if ra else np.nan))
        rows.append((comp, rf, ra, rd, rd / ra if ra else np.nan))

        # where the difference lives.  The map says it is confined to the
        # two plastic volumes; this is that statement as a number, read in
        # shells of distance from the pair centre.  What survives past the
        # overlap is the explicit ringing, so it stops falling.
        rr = np.hypot(x, y)
        zones = ((a, 2 * a), (2 * a, 4 * a), (4 * a, 1e9))
        parts = []
        for lo, hi in zones:
            z = field & (rr >= lo) & (rr < hi)
            if z.sum() < 20:
                parts.append('      -')
                continue
            za = float(np.sqrt(np.mean(ref[z] ** 2)))
            zd = float(np.sqrt(np.mean(dif[z] ** 2)))
            parts.append('%7.3f' % (zd / za) if za else '      -')
        print('       by shell r/R_tol  1-2 %s   2-4 %s   >4 %s'
              % tuple(parts))

        inview = (np.abs(x) < view) & (np.abs(y) < view)
        lim = float(np.percentile(np.abs(fem[inview & ~core]), 98.0))
        if not (lim > 0):
            lim = 1.0

        for ic, (panel, title) in enumerate(
                ((fem, 'Coupled'),
                 (ref, 'Nonsingular, superposed'),
                 (dif, 'Coupled - superposition'))):
            ax = axes[ir, ic]
            m = ax.tripcolor(tri, np.clip(panel, -lim, lim), cmap='RdBu_r',
                             vmin=-lim, vmax=lim, shading='gouraud')
            th = np.linspace(0, 2 * np.pi, 241)
            for xc in (-0.5 * d, +0.5 * d):
                ax.plot(xc + a * np.cos(th), a * np.sin(th), '--',
                        color='0.15', lw=1.0)
            ax.set_aspect('equal')
            ax.set_xlim(-view, view)
            ax.set_ylim(-view, view)
            ax.tick_params(labelsize=9)
            if ir == len(COMPS) - 1:
                ax.set_xlabel('x [b]', fontsize=11)
            else:
                ax.set_xticklabels([])
            if ic == 0:
                ax.set_ylabel(r'$\sigma_{%s}$        y [b]' % comp,
                              fontsize=12)
            else:
                ax.set_yticklabels([])
            if ir == 0:
                ax.set_title(title, fontsize=12)
            cb = fig.colorbar(m, ax=ax, fraction=0.046, pad=0.03)
            cb.set_label('MPa', fontsize=10)
            cb.ax.tick_params(labelsize=8)

    fig.tight_layout()
    fig.savefig(out, facecolor='white')
    print('')
    print('wrote %s' % out)
    return rows


def fig_cuts(c, s, d, a, R, view, half, out):
    fig, axes = plt.subplots(1, len(PANELS), figsize=(5.0 * len(PANELS), 4.4),
                             dpi=160)
    axes = np.atleast_1d(axes)
    xc1 = -0.5 * d

    for ax, (comp, along) in zip(axes, PANELS):
        if along == 'y':
            # through the core of dislocation 1; dislocation 2 is the mirror
            m = (np.abs(c[:, 0] - xc1) < half) & (np.abs(c[:, 2]) < half)
            q = c[m, 1]
            qa = np.linspace(-view, view, 2001)
            ref = analytic_pair(np.full_like(qa, xc1), qa, d, a)[:, COLS[comp]]
            lab = 'y through x = %+.0f b' % xc1
        else:
            # along the slip plane, so it passes through BOTH cores
            m = (np.abs(c[:, 1]) < half) & (np.abs(c[:, 2]) < half)
            q = c[m, 0]
            qa = np.linspace(-view, view, 2001)
            ref = analytic_pair(qa, np.zeros_like(qa), d, a)[:, COLS[comp]]
            lab = 'x along y = 0'
        v = s[m, COLS[comp]]
        o = np.argsort(q)
        q, v = q[o], v[o]

        ax.plot(qa, ref, '-', color='0.45', lw=1.8,
                label='nonsingular, superposed')
        ax.plot(q, v, 'o', ms=4.2, mfc='none', mec='k', mew=1.1,
                label='coupled')
        for xc in ((xc1,) if along == 'y' else (-0.5 * d, +0.5 * d)):
            ax.axvline(0.0 if along == 'y' else xc, color='0.8', lw=0.8)
        ax.axhline(0, color='0.8', lw=0.8)

        lim = float(np.percentile(np.abs(ref), 99.0)) * 1.7
        if lim > 0:
            ax.set_ylim(-lim, lim)
        ax.set_xlim(-view, view)
        ax.set_xlabel('%s [b]' % lab, fontsize=12)
        ax.set_ylabel(r'$\sigma_{%s}$  [MPa]' % comp, fontsize=13)
        ax.tick_params(labelsize=10)
        ax.legend(fontsize=10, loc='lower right', framealpha=0.95)

        if along == 'y':
            far = (np.abs(q) > 3.0 * a) & (np.abs(q) < view)
        else:
            far = (np.abs(q + 0.5 * d) > 3.0 * a) & \
                  (np.abs(q - 0.5 * d) > 3.0 * a) & (np.abs(q) < view)
        if far.sum() > 3:
            if along == 'y':
                ra = analytic_pair(np.full(far.sum(), xc1), q[far],
                                   d, a)[:, COLS[comp]]
            else:
                ra = analytic_pair(q[far], np.zeros(far.sum()),
                                   d, a)[:, COLS[comp]]
            den = np.max(np.abs(ra))
            err = np.max(np.abs(v[far] - ra)) / den if den > 0 else np.nan
            print('  %s along %s: %d points, worst %.1f %% of peak beyond '
                  '3 R_tol' % (comp, along, int(m.sum()), 100 * err))

    fig.tight_layout()
    fig.savefig(out, facecolor='white')
    print('wrote %s' % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rundir')
    ap.add_argument('--effslip', type=float, default=400.0)
    ap.add_argument('--R', type=float, default=3900.0)
    ap.add_argument('--half', type=float, default=60.0,
                    help='half width in z (and across) of the sampled band')
    ap.add_argument('--navg', type=int, default=8,
                    help='how many trailing snapshots to average')
    ap.add_argument('--view', type=float, default=2400.0,
                    help='half width of the plotted box [b]; keep it equal '
                         'across separations so the maps can be compared')
    ap.add_argument('--prefix', default=None)
    a = ap.parse_args()

    d = read_d(a.rundir)
    print('%s   d = %.0f b, R_tol = %.0f b, R = %.0f b'
          % (os.path.basename(a.rundir.rstrip('/\\')), d, a.effslip, a.R))

    eids, c = centroids(os.path.join(a.rundir, 'ABAQUS',
                                     'OriginalCoordNodes.txt'))
    sids, s = mean_stress(a.rundir, a.navg)
    order = {e: i for i, e in enumerate(eids)}
    inside = np.array([e in order for e in sids])
    keep = np.array([order[e] for e in sids[inside]])
    cc, ss = c[keep], s[inside]
    print('%d elements with stress, %d located' % (len(s), len(cc)))

    sl = np.abs(cc[:, 2]) < a.half
    print('slice |z| < %.0f b: %d elements' % (a.half, int(sl.sum())))
    if sl.sum() < 50:
        sys.exit('too few elements in the slice; raise --half')

    pre = a.prefix or os.path.join(a.rundir, 'pair_d%04.0f' % d)
    fig_contour(cc[sl, 0], cc[sl, 1], ss[sl], d, a.effslip, a.R,
                a.view, pre + '_contour.png')
    fig_cuts(cc, ss, d, a.effslip, a.R, a.view, a.half, pre + '_cuts.png')
    return 0


if __name__ == '__main__':
    sys.exit(main())
