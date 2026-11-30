# -*- coding: utf-8 -*-
"""Section 3.3 drawn the way the paper's Fig. 7(b) draws it.

Same separations, same axes (0-7000 b, 0-0.03 N/m), same colours, same
legend wording, dashed connectors between markers, the 2 R_tol line.
Laid beside the paper it should read as the same plot.

FEM only is drawn at the three separations inside 2 R_tol, which is where
the paper draws it: outside that the correction is not applied at all, so
f_total and f_FEM are the same number and the paper plots one of them.

The paper also carries a "ParaDiS w/o image" curve that sits on the
analytical line.  We have no conventional-DD run of this case, so that
curve is absent rather than faked; `--paradis` draws the analytical form
under that name if a run ever supplies it.

Unit conversion.  pair_compare's numbers are mu/(2 pi (1-nu)) times
d/(d^2 + a^2) times the line length, every length in b, i.e. a force per
b^2.  Times b^2 gives newtons on the whole line; divided by the line
length in metres gives N/m.  So the factor is b[m] / length[b].

    python fig7_panel.py --out fig7b.png

    (11/30/2026, junho)
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pair_compare as pc                                    # noqa: E402

BURGER = 2.556e-10              # m, copper
# the paper's own colours, read off the Fig. 7(b) legend
C_ANA, C_PD, C_FEM, C_COR = '#ff0000', '#00e000', '#ff00ff', '#0000ff'
L_ANA = 'Analytical Solution w/o image'
L_FEM = r'Coupled [$f^{FEM}$]'
L_COR = (r'Coupled [$f^{FEM}(R_{tol})-f^{NS}(R_{tol})+f^{NS}(a_c)$]')


def series(prefix, tags):
    out = []
    for t in tags:
        r = pc.read_run('_run_%s%04d' % (prefix, t))
        if r is not None:
            out.append((t, r[1], r[2]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tags', default='100,200,500,1000,2000,3000,4000,'
                                      '5000,6000,7000')
    ap.add_argument('--corr-prefix', default='p')
    ap.add_argument('--fem-prefix', default='q')
    ap.add_argument('--dmax', type=float, default=7400.0)
    ap.add_argument('--ymax', type=float, default=0.03)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    tags = [int(v) for v in a.tags.split(',')]
    cor = series(a.corr_prefix, tags)
    fem = series(a.fem_prefix, tags)
    if not cor:
        sys.exit('no corrected runs found -- run from tests/test24_pair')

    length = pc.line_length('_run_%s%04d' % (a.corr_prefix, cor[0][0]))
    k = BURGER / length
    print('line length %.0f b, factor %.4e  (N/m per unit)' % (length, k))

    dc = np.array([r[0] for r in cor], float)
    vc = np.array([r[1] for r in cor]) * k
    ec = np.array([r[2] for r in cor]) * k
    df = np.array([r[0] for r in fem], float)
    vf = np.array([r[1] for r in fem]) * k
    ef = np.array([r[2] for r in fem]) * k

    dd = np.linspace(60.0, a.dmax, 1200)
    ana = pc.analytic_fx(dd, length) * k

    fig, ax = plt.subplots(figsize=(8.4, 4.6), dpi=160)
    ax.plot(dd, ana, '-', color=C_ANA, lw=2.0, label=L_ANA, zorder=3)
    # No error bars: the paper has none and the two are meant to be read
    # side by side.  The spread is printed in the table below instead, and
    # that is where the far-separation caveat belongs.
    if len(df):
        ax.plot(df, vf, '--', color=C_FEM, lw=1.2, zorder=4)
        ax.plot(df, vf, 'o', ms=8, mfc=C_FEM, mec='k', mew=1.0,
                label=L_FEM, zorder=5)
    ax.plot(dc, vc, '--', color=C_COR, lw=1.2, zorder=4)
    ax.plot(dc, vc, 'o', ms=8, mfc=C_COR, mec='k', mew=1.0,
            label=L_COR, zorder=6)

    ax.axvline(2 * pc.R_TOL, color='k', lw=1.4, ls='--', zorder=2)
    ax.text(2 * pc.R_TOL + 130, a.ymax * 0.56, r'2$R_{tol}$', fontsize=15)

    ax.set_xlim(0, a.dmax)
    ax.set_ylim(0, a.ymax)
    ax.set_xlabel('Distance [b]', fontsize=15)
    ax.set_ylabel('Force Per Unit Length [N/m]', fontsize=14)
    ax.tick_params(labelsize=12)
    ax.grid(True, lw=0.5, color='0.88')
    ax.set_axisbelow(True)
    ax.legend(fontsize=10.5, loc='upper right', framealpha=1.0)
    fig.tight_layout()
    fig.savefig(a.out)
    print('wrote %s' % a.out)

    femd = dict((int(r[0]), r[1] * k) for r in fem)
    print('%8s %10s %10s %9s %10s %8s'
          % ('d [b]', 'analytic', 'corrected', 'spread', 'FEM only', 'c/an'))
    for i in range(len(dc)):
        an = pc.analytic_fx(dc[i], length) * k
        f = femd.get(int(dc[i]))
        print('%8.0f %10.5f %10.5f %8.1f%% %10s %8.3f'
              % (dc[i], an, vc[i], 100 * ec[i] / abs(vc[i]),
                 '--' if f is None else '%.5f' % f, vc[i] / an))


if __name__ == '__main__':
    main()
