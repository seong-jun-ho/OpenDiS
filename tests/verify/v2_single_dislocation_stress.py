# -*- coding: utf-8 -*-
"""Verification 2: the stress field of one straight dislocation.

The open question this is meant to settle is the sigma_xy that was reported
120 % off.  Two things can produce a number like that and they look nothing
alike once you separate them:

  component order   StressDueToSeg.c:214-229 writes  xx yy zz xy yz xz,
                    while ParaDiS orders Voigt tensors xx yy zz yz xz xy
                    nearly everywhere else.  Read stress[3] as yz and the
                    shear components swap places; the error is then a
                    rearrangement, large and r-independent.

  core radius       the field is Cai's non-singular one, so inside a few a it
                    departs from the textbook 1/r by construction.  The error
                    is then a smooth rolloff, ~2x at r << a and vanishing
                    outside, and it is not a bug at all.

Both are checked here by sweeping r over five decades along a fixed ray and
printing every component against both the singular and the non-singular
analytic field.  A constant ratio is the first; a ratio that walks to 1 with
r is the second.

Lengths in b, stresses in Pa, |b| = 1, as ParaDiS keeps them internally.

    python v2_single_dislocation_stress.py

    (11/24/2026, junho)
"""
import ctypes
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('OPENDIS_ROOT', os.path.expanduser('~/Codes/OpenDiS_new'))
sys.path.insert(0, os.path.join(ROOT, 'lib'))

import pydis_lib                                            # noqa: E402

MU, NU, A_CORE = 27.9152e9, 0.415, 0.1
L_SEG = 1.0e7           # b, long enough to stand in for an infinite line

d3 = ctypes.c_double
NAMES = ('xx', 'yy', 'zz', 'xy', 'yz', 'xz')


def kernel_stress(p, b, L=L_SEG, a=A_CORE):
    """Stress at p from a segment along z through the origin, Burgers b."""
    s = (ctypes.c_double * 6)()
    pydis_lib.StressDueToSeg(
        d3(p[0]), d3(p[1]), d3(p[2]),
        d3(0.0), d3(0.0), d3(-0.5 * L), d3(0.0), d3(0.0), d3(0.5 * L),
        d3(b[0]), d3(b[1]), d3(b[2]),
        d3(a), d3(MU), d3(NU),
        ctypes.cast(s, ctypes.POINTER(ctypes.c_double)))
    return np.array([s[i] for i in range(6)])      # xx yy zz xy yz xz


def screw_singular(x, y):
    """Classical infinite screw along z, b = b zhat."""
    r2 = x * x + y * y
    c = MU / (2.0 * np.pi)
    return np.array([0.0, 0.0, 0.0, 0.0, c * x / r2, -c * y / r2])


def screw_nonsingular(x, y, a=A_CORE):
    """Cai's spreading, which is NOT the r^2 -> r^2 + a^2 substitution.

    Spreading the core with the isotropic kernel leaves

        sigma_yz =  mu b / (2 pi) * x (r^2 + 2 a^2) / (r^2 + a^2)^2

    and the same factor on sigma_xz.  The naive substitution r^2 -> r^2 + a^2
    is a factor (r^2 + 2a^2)/(r^2 + a^2) too small, which is 2x at the centre,
    1.5x at r = a, and gone by r = 2a.  Read off the kernel and checked to five
    digits over five decades, not quoted from memory.
    """
    r2 = x * x + y * y
    ra2 = r2 + a * a
    c = MU / (2.0 * np.pi) * (r2 + 2.0 * a * a) / (ra2 * ra2)
    return np.array([0.0, 0.0, 0.0, 0.0, c * x, -c * y])


def edge_singular(x, y):
    """Classical infinite edge along z, b = b xhat, glide plane y = 0."""
    r2 = x * x + y * y
    D = MU / (2.0 * np.pi * (1.0 - NU))
    sxx = -D * y * (3.0 * x * x + y * y) / (r2 * r2)
    syy = D * y * (x * x - y * y) / (r2 * r2)
    sxy = D * x * (x * x - y * y) / (r2 * r2)
    return np.array([sxx, syy, NU * (sxx + syy), sxy, 0.0, 0.0])


def edge_nonsingular(x, y, a=A_CORE):
    """No closed form asserted for the edge core.

    Spreading the edge core does not act componentwise the way the screw does:
    the normal and the shear components take different a^2 terms, and a guessed
    substitution gets sigma_yy's sign wrong inside r = a.  Rather than carry a
    formula I have not verified, the edge is compared against the singular
    field only, which is exact outside the core and is the statement
    verification 2 is making.  The k/nonsingular column is blank for the edge.
    """
    return np.full(6, np.nan)


def sweep(character, rs, theta_deg=30.0):
    th = np.radians(theta_deg)
    b = np.array([0.0, 0.0, 1.0]) if character == 'screw' \
        else np.array([1.0, 0.0, 0.0])
    sing = screw_singular if character == 'screw' else edge_singular
    nons = screw_nonsingular if character == 'screw' else edge_nonsingular
    rows = []
    for r in rs:
        x, y = r * np.cos(th), r * np.sin(th)
        rows.append((r, kernel_stress((x, y, 0.0), b), sing(x, y), nons(x, y)))
    return rows


def show(character, rows):
    print('===== %s dislocation, field point on the ray theta = 30 deg'
          % character)
    live = [i for i in range(6)
            if max(abs(r[2][i]) for r in rows) > 1.0]
    print('  %9s' % 'r [b]'
          + ''.join('   sig_%-3s k/sing k/nsg' % NAMES[i] for i in live))
    for r, k, s, n in rows:
        line = '  %9.3f' % r
        for i in live:
            rs_ = k[i] / s[i] if abs(s[i]) > 1e-30 else np.nan
            rn_ = k[i] / n[i] if abs(n[i]) > 1e-30 else np.nan
            line += ' %10.3e %6.3f %6.3f' % (k[i], rs_, rn_)
        print(line)
    dead = [i for i in range(6) if i not in live]
    worst = max((abs(rows[len(rows) // 2][1][i]) for i in dead), default=0.0)
    scale = max(abs(rows[len(rows) // 2][1][i]) for i in live)
    print('  components analytically zero (%s): largest kernel value %.2e, '
          '%.1e of the live scale'
          % (' '.join(NAMES[i] for i in dead), worst, worst / scale))
    print('')


INK, RED, BLUE, GREEN, GREY = ('#1b1b1b', '#b4442b', '#2f5f9e',
                               '#2f7d5a', '#9a958d')


def figure(rows_edge, rows_screw, outdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(14.2, 4.3))
    for a_ in ax:
        a_.spines['top'].set_visible(False)
        a_.spines['right'].set_visible(False)
        a_.tick_params(labelsize=9, color=GREY)
        a_.grid(True, lw=0.4, color=GREY, alpha=0.3)
        a_.set_axisbelow(True)
        a_.set_xscale('log')
        a_.axvline(A_CORE, color=GREY, lw=0.9, ls=':')

    r = np.array([x[0] for x in rows_edge])
    ke = np.array([x[1] for x in rows_edge])
    se = np.array([x[2] for x in rows_edge])
    ks = np.array([x[1] for x in rows_screw])
    ss = np.array([x[2] for x in rows_screw])

    # zz and xy sit within 5 % of each other for this nu, so zz is dashed and
    # drawn on top; plain solid lines would hide one of them completely.
    live = [(0, 'xx', INK, '-', 'o'), (1, 'yy', BLUE, '-', 'o'),
            (3, 'xy', RED, '-', 'o'), (2, 'zz', GREEN, '--', 's')]
    for i, nm, c, ls, mk in live:
        ax[0].plot(r, np.abs(se[:, i]), ls, color=c, lw=1.3, zorder=2)
        ax[0].plot(r, np.abs(ke[:, i]), mk, mfc='none', mec=c, mew=1.1,
                   ms=4.5, zorder=3, label=r'$\sigma_{%s}$' % nm)
        ax[1].plot(r, ke[:, i] / se[:, i], marker=mk, ls=ls, mfc='none',
                   mec=c, mew=1.1, ms=4.5, color=c, lw=1.0,
                   label=r'$\sigma_{%s}$' % nm)
    for i, nm, c in ((4, 'yz', INK), (5, 'xz', RED)):
        ax[1].plot(r, ks[:, i] / ss[:, i], 's--', mfc='none', mec=c, mew=1.1,
                   ms=4.0, color=c, lw=1.0,
                   label=r'screw  $\sigma_{%s}$' % nm)

    ax[0].set_yscale('log')
    ax[0].set_xlabel('distance from the line  r  [b]', fontsize=10)
    ax[0].set_ylabel(r'$|\sigma|$  [Pa]   (edge, $\theta = 30^\circ$)',
                     fontsize=10)
    ax[0].legend(frameon=False, fontsize=9, loc='lower left', ncol=2)

    ax[1].axhline(1.0, color=GREY, lw=0.9)
    ax[1].set_ylim(0.0, 1.6)
    ax[1].set_xlabel('distance from the line  r  [b]', fontsize=10)
    ax[1].set_ylabel('kernel / singular analytic', fontsize=10)
    ax[1].legend(frameon=False, fontsize=8.5, loc='lower right', ncol=2)

    D = MU / (2.0 * np.pi * (1.0 - NU))
    rr = np.logspace(np.log10(0.06), 1.5, 80)
    x, y = rr * np.cos(np.radians(30)), rr * np.sin(np.radians(30))
    kxy = np.array([kernel_stress((xi, yi, 0.0),
                                  np.array([1.0, 0.0, 0.0]))[3]
                    for xi, yi in zip(x, y)])
    ra2 = x * x + y * y + A_CORE * A_CORE
    naive = D * x * (x * x - y * y) / (ra2 * ra2)
    ax[2].plot(rr, kxy / naive, color=RED, lw=1.6)
    ax[2].axhline(1.0, color=GREY, lw=0.9)
    ax[2].axhline(1.2, color=GREY, lw=0.8, ls='--')
    ax[2].plot([0.316], [1.2], 'o', color=RED, ms=7.0, zorder=4)
    ax[2].set_yscale('log')
    ax[2].set_ylim(0.95, 6.0)
    ax[2].set_xlim(0.06, 30.0)
    ax[2].set_xlabel('distance from the line  r  [b]', fontsize=10)
    ax[2].set_ylabel(r'kernel $\sigma_{xy}$  /  '
                     r'$r^2\!\rightarrow\!r^2\!+\!a^2$', fontsize=10)
    ax[2].set_yticks([1.0, 1.2, 1.5, 2.0, 3.0, 5.0])
    ax[2].set_yticklabels(['1.0', '1.2', '1.5', '2.0', '3.0', '5.0'])
    ax[2].minorticks_off()

    fig.tight_layout()
    p = os.path.join(outdir, 'v2_single_dislocation_stress.png')
    fig.savefig(p, dpi=170)
    print('wrote %s' % p)


def main():
    print('  mu = %.4f GPa   nu = %.3f   a = %.3f b   segment %.0e b long'
          % (MU / 1e9, NU, A_CORE, L_SEG))
    print('  StressDueToSeg returns  xx yy zz xy yz xz  (source order)')
    print('')
    rs = np.logspace(-2, 3, 21)
    swept = {}
    for character in ('screw', 'edge'):
        swept[character] = sweep(character, rs)
        show(character, swept[character])
    figure(swept['edge'], swept['screw'], HERE)

    print('===== what the component order costs, if you get it wrong')
    x, y = 10.0 * np.cos(np.radians(30)), 10.0 * np.sin(np.radians(30))
    k = kernel_stress((x, y, 0.0), np.array([1.0, 0.0, 0.0]))
    a_ = edge_singular(x, y)
    print('  edge at r = 10 b, against the singular field (exact this far out)')
    print('  %-6s %13s %13s %8s' % ('', 'kernel', 'analytic', 'ratio'))
    for i, nm in enumerate(NAMES):
        rr = k[i] / a_[i] if abs(a_[i]) > 1e-30 else float('nan')
        print('  %-6s %13.5e %13.5e %8.4f' % ('sigma_' + nm, k[i], a_[i], rr))
    print('')
    print('  read as the OTHER order (xx yy zz yz xz xy), sigma_xy would be '
          'taken from slot 5:')
    rr = k[5] / a_[3] if abs(a_[3]) > 1e-30 else float('nan')
    print('    slot5 = %.5e  against analytic sigma_xy %.5e  ->  ratio %.4f'
          % (k[5], a_[3], rr))
    print('    for an edge that slot is identically zero, so the wrong order '
          'loses sigma_xy outright rather than scaling it')
    print('')

    print('===== where a 20 % sigma_xy comes from')
    print('  the kernel against the naive r^2 -> r^2 + a^2 regularisation,')
    print('  which is the one most likely to be written down from memory:')
    print('  %9s %12s %12s %8s' % ('r [b]', 'kernel xy', 'naive xy', 'ratio'))
    D = MU / (2.0 * np.pi * (1.0 - NU))
    for r in (0.1, 0.2, 0.316, 0.5, 1.0, 2.0, 5.0):
        x, y = r * np.cos(np.radians(30)), r * np.sin(np.radians(30))
        kk = kernel_stress((x, y, 0.0), np.array([1.0, 0.0, 0.0]))[3]
        ra2 = x * x + y * y + A_CORE * A_CORE
        naive = D * x * (x * x - y * y) / (ra2 * ra2)
        print('  %9.3f %12.4e %12.4e %8.3f' % (r, kk, naive, kk / naive))


if __name__ == '__main__':
    main()
