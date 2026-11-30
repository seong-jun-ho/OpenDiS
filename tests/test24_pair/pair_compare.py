# -*- coding: utf-8 -*-
"""Section 3.3, Fig. 7(b): interaction force between two edge dislocations.

Two oppositely signed edge dislocations sit on the same glide plane a distance
d apart inside a cylinder.  The paper's Eq. (30) splits the force into

    f_total = f_FEM(R_tol) - f_NS(R_tol) + f_NS(a_C)

and the point of the figure is what happens when the correction is dropped:
with only the FEM term the force falls away once the plastic volumes overlap
(d < 2 R_tol), because the eigenstrain mapping cannot resolve the field inside
the volume it smeared the dislocation over.  With the correction it follows the
analytical Peach-Koehler force all the way in.

Two sets of runs feed this:

    _run_dNNNN   seg_tol = 2 R_tol, the correction is live for d < 2 R_tol
    _run_nNNNN   seg_tol = 0, no pair term at all -- the FEM-only curve

For d >= 2 R_tol the two are the same run by construction, which is the
paper's own statement that the correction is applied only inside 2 R_tol.

The force is read from the settle steps, after the dislocations stop moving.
Explicit dynamics leaves the body ringing, so a single step is not the answer;
the mean over the settle window is, and the spread is reported with it.

    python pair_compare.py [out.png]

    (11/27/2026, junho)
"""
import os
import sys

import numpy as np

# material and geometry, as the drivers set them
MU = 48.0e9                             # copper, see to_copper.py
NU = 0.340
A_CORE = 5.0                            # b, paper 3.3
R_TOL = 400.0                           # b
R_CYL = 3900.0                          # b
N_WALK = 12                             # steps before the settle window


def analytic_fx(d, length):
    """Peach-Koehler glide force between two opposite edge dislocations.

    Same glide plane, separation d, nonsingular core a_C (Cai et al.): the
    1/d of the classical result becomes d / (d^2 + a_C^2).  Attractive for
    opposite signs, so the magnitude is what is plotted.  `length` turns the
    force per unit length into the total on one line.
    """
    pref = MU / (2.0 * np.pi * (1.0 - NU))
    return pref * d / (d * d + A_CORE * A_CORE) * length


def read_run(rd):
    """Settle-window mean, spread and separation for one run."""
    f = os.path.join(rd, 'output', 'pair_force.csv')
    if not os.path.isfile(f):
        return None
    d = np.loadtxt(f, delimiter=',', skiprows=1, ndmin=2)
    settle = d[d[:, 0] > N_WALK]
    if settle.size == 0:
        return None
    return (float(settle[0, 1]), float(np.mean(settle[:, 2])),
            float(np.std(settle[:, 2])), len(settle))


def line_length(rd):
    """Dislocation line length in b, from the driver's own log."""
    log = os.path.join(rd, 'run.log')
    if os.path.isfile(log):
        with open(log) as fh:
            for line in fh:
                if 'L_CYL' in line or 'cylinder length' in line:
                    for tok in line.replace('=', ' ').split():
                        try:
                            return float(tok)
                        except ValueError:
                            pass
    return 600.0


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else 'pair_force.png'
    # Past d = 1200 b the force has fallen as 1/d while the explicit ringing
    # has not, so the spread swallows the signal (47 % at 1600 b, 197 % at
    # 3200 b).  Those points stay in the printed table, where the spread is
    # printed beside them, and off the figure, where a reader would take
    # them for a measurement.
    d_plot_max = float(os.environ.get('D_PLOT_MAX', '1200'))
    tags = [100, 200, 400, 600, 800, 1200, 1600, 2400, 3200]

    rows = []
    for t in tags:
        corr = read_run('_run_d%04d' % t)
        fem = read_run('_run_n%04d' % t)
        if corr is None:
            continue
        # Beyond 2 R_tol the pair is dropped from the correction, so the
        # two runs compute the same force -- the gold series had the two
        # columns agreeing to every printed digit at 800, 1200, 1600,
        # 2400 and 3200 b.  A FEM-only run there carries no information,
        # so it may be absent.  Keep the corrected point rather than
        # dropping the row, and print a dash instead of inventing one.
        rows.append((t, corr, fem))
    if not rows:
        sys.exit('no runs found -- run this from tests/test24_pair')

    length = line_length('_run_d%04d' % rows[0][0])
    print('line length %.0f b, a_C %.1f b, R_tol %.0f b, 2 R_tol = %.0f b'
          % (length, A_CORE, R_TOL, 2 * R_TOL))
    print('%7s %12s %9s %12s %9s %12s %7s %7s'
          % ('d [b]', 'corrected', 'spread', 'FEM only', 'spread',
             'analytic', 'c/an', 'f/an'))

    d_all, fc, sc, ff, sf, fa = [], [], [], [], [], []
    for t, c, f in rows:
        an = analytic_fx(float(t), length)
        if f is None:
            print('%7d %12.4e %8.1f%% %12s %9s %12.4e %7.3f %7s'
                  % (t, c[1], 100 * c[2] / abs(c[1]), '--', '--',
                     an, c[1] / an, '--'))
        else:
            print('%7d %12.4e %8.1f%% %12.4e %8.1f%% %12.4e %7.3f %7.3f'
                  % (t, c[1], 100 * c[2] / abs(c[1]), f[1],
                     100 * f[2] / abs(f[1]) if f[1] else np.nan,
                     an, c[1] / an, f[1] / an))
        d_all.append(t)
        fc.append(c[1]); sc.append(c[2])
        ff.append(np.nan if f is None else f[1])
        sf.append(np.nan if f is None else f[2])
        fa.append(an)

    print('')
    print('c/an and f/an are the two curves divided by the analytical force.')
    print('inside d = %.0f b the FEM-only curve is the one that should fall '
          'away.' % (2 * R_TOL))

    k = np.array(d_all, float) <= d_plot_max
    print('figure shows d <= %.0f b (%d of %d points)'
          % (d_plot_max, int(k.sum()), len(d_all)))
    plot(np.array(d_all, float)[k], np.array(fc)[k], np.array(sc)[k],
         np.array(ff)[k], np.array(sf)[k], np.array(fa)[k], length, out)
    return 0


def plot(d, fc, sc, ff, sf, fa, length, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    hi = 1.25 * float(d.max())
    dd = np.logspace(np.log10(60), np.log10(hi), 400)
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.8))

    for a in ax:
        a.axvspan(dd[0], 2 * R_TOL, color='0.92', zorder=0)
        a.set_xscale('log')
        a.set_xlim(dd[0], hi)
        a.set_xlabel(r'$d_\perp$  [b]', fontsize=14)
        a.tick_params(labelsize=12)
        a.grid(True, which='both', lw=0.4, color='0.85')
        a.set_axisbelow(True)

    ax[0].plot(dd, analytic_fx(dd, length) / 1e9, '-', color='0.45', lw=1.6,
               label='analytical (PK, $a_C$ = 5 b)')
    ax[0].errorbar(d, fc / 1e9, yerr=sc / 1e9, fmt='o', ms=6, color='k',
                   capsize=3, lw=1.2, label='coupled, with correction')
    ax[0].errorbar(d, ff / 1e9, yerr=sf / 1e9, fmt='s', ms=6, mfc='w',
                   color='k', capsize=3, lw=1.2, label='coupled, FEM only')
    ax[0].set_yscale('log')
    ax[0].set_ylabel(r'$F_x$ on dislocation (1)   [$\times 10^9$]',
                     fontsize=14)
    ax[0].legend(frameon=False, fontsize=12, loc='lower left')

    ax[1].axhline(1.0, color='0.45', lw=1.6)
    ax[1].errorbar(d, fc / fa, yerr=sc / fa, fmt='o', ms=6, color='k',
                   capsize=3, lw=1.2)
    ax[1].errorbar(d, ff / fa, yerr=sf / fa, fmt='s', ms=6, mfc='w',
                   color='k', capsize=3, lw=1.2)
    ax[1].set_ylabel(r'$F_x$ / analytical', fontsize=14)
    ax[1].set_ylim(0, 1.4)

    for a in ax:
        a.axvline(2 * R_TOL, color='k', lw=0.9, ls=':')

    fig.tight_layout()
    fig.savefig(out, dpi=170)
    print('wrote %s' % out)


if __name__ == '__main__':
    sys.exit(main())
