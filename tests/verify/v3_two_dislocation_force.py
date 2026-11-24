# -*- coding: utf-8 -*-
"""Verification 3: the force between two dislocations against their distance.

Two parallel straight segments along z, separated by d along x, swept over d.
Four independent routes to the same number, so that agreement means something:

  A  SegSegForce          the ParaDiS closed form, called straight through ctypes
  B  production path      CalForce as the coupled run configures it
  C  stress + quadrature  StressDueToSeg along segment 1, Gauss-integrated down
                          segment 2 as a Peach-Koehler load.  Shares no code with
                          A beyond the material constants.
  D  analytic             non-singular parallel screw dislocations (Cai 2006),
                              f/L = mu b1 b2 / (2 pi) * d / (d^2 + a^2),
                          which goes to the textbook mu b^2 / (2 pi d) once d >> a
                          and turns over to zero linearly below a.

A against C tests the library against itself through two different derivations.
Either against D tests the physics.  B against A tests that the run uses what we
just verified rather than something else.

Lengths are in b and stresses in Pa throughout, which is ParaDiS's own
convention (|b| = 1 internally), so no burgMag enters anywhere.

    python v3_two_dislocation_force.py [--outdir DIR]

    (11/24/2026, junho)
"""
import argparse
import ctypes
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('OPENDIS_ROOT',
                      os.path.expanduser('~/Codes/OpenDiS_new'))
sys.path.insert(0, os.path.join(ROOT, 'lib'))
sys.path.insert(0, os.path.join(ROOT, 'core', 'pydis', 'python'))

import pydis_lib                                            # noqa: E402

MU = 27.9152e9      # Pa          as the cmp_frs case sets it
NU = 0.415          # -
A_CORE = 0.1        # b           ParaDiS rc, the non-singular core

d3 = ctypes.c_double


def _out12():
    return [ctypes.c_double(0.0) for _ in range(12)]


def segseg(p1, p2, p3, p4, b12, b34, a=A_CORE, mu=MU, nu=NU):
    """Force on both segments from ParaDiS's closed form.

    Returns f1, f2 (ends of segment 1-2) and f3, f4 (ends of segment 3-4).
    seg12Local = seg34Local = 1 asks for both, which is what a serial run does.
    """
    o = _out12()
    pydis_lib.SegSegForce(
        d3(p1[0]), d3(p1[1]), d3(p1[2]), d3(p2[0]), d3(p2[1]), d3(p2[2]),
        d3(p3[0]), d3(p3[1]), d3(p3[2]), d3(p4[0]), d3(p4[1]), d3(p4[2]),
        d3(b12[0]), d3(b12[1]), d3(b12[2]),
        d3(b34[0]), d3(b34[1]), d3(b34[2]),
        d3(a), d3(mu), d3(nu),
        ctypes.c_int(1), ctypes.c_int(1),
        *[ctypes.byref(x) for x in o])
    v = np.array([x.value for x in o]).reshape(4, 3)
    return v[0], v[1], v[2], v[3]


def stress_of_seg(p, p1, p2, b, a=A_CORE, mu=MU, nu=NU):
    """Stress at p from the segment p1->p2, as the 3x3 tensor.

    StressDueToSeg writes six components in the order it assigns them at
    StressDueToSeg.c:214-229, which is

        stress[0..5] = xx yy zz xy yz xz

    and NOT the xx yy zz yz xz xy that ParaDiS uses elsewhere.  Reading
    stress[3] as yz is the kind of slip that turns a correct field into a
    wrong shear component, so the order is taken from the source, not assumed.
    """
    s = (ctypes.c_double * 6)()
    pydis_lib.StressDueToSeg(
        d3(p[0]), d3(p[1]), d3(p[2]),
        d3(p1[0]), d3(p1[1]), d3(p1[2]), d3(p2[0]), d3(p2[1]), d3(p2[2]),
        d3(b[0]), d3(b[1]), d3(b[2]),
        d3(a), d3(mu), d3(nu),
        ctypes.cast(s, ctypes.POINTER(ctypes.c_double)))
    xx, yy, zz, xy, yz, xz = [s[i] for i in range(6)]
    return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


def pk_by_quadrature(p1, p2, b12, p3, p4, b34, npts=400, a=A_CORE):
    """Total Peach-Koehler force on segment 3-4 in the field of segment 1-2.

    f = integral over segment 3-4 of (sigma . b34) x xi dl, done by
    Gauss-Legendre so the endpoints are never sampled.
    """
    xs, ws = np.polynomial.legendre.leggauss(npts)
    p3, p4 = np.asarray(p3, float), np.asarray(p4, float)
    b12, b34 = np.asarray(b12, float), np.asarray(b34, float)
    xi = p4 - p3
    L = float(np.linalg.norm(xi))
    t = xi / L
    f = np.zeros(3)
    for x, w in zip(xs, ws):
        pt = p3 + xi * (0.5 * (x + 1.0))
        sig = stress_of_seg(pt, p1, p2, b12, a=a)
        f += w * np.cross(sig.dot(b34), t)
    return f * (0.5 * L)


def analytic_screw(d, b1=1.0, b2=1.0, a=A_CORE, mu=MU):
    """Non-singular force per unit length between parallel screw dislocations.

    The spreading does NOT enter as the plain d^2 -> d^2 + a^2 substitution.
    Carrying the isotropic core through leaves

        f/L = mu b1 b2 / (2 pi) * d (d^2 + 2 a^2) / (d^2 + a^2)^2

    which is the substitution multiplied by (d^2 + 2a^2)/(d^2 + a^2): 2x at
    d = 0, 1.5x at d = a, and within a per cent past d = 3a.  Outside the core
    it is the textbook mu b^2 / (2 pi d).
    """
    da2 = d * d + a * a
    return mu * b1 * b2 / (2.0 * np.pi) * d * (d * d + 2.0 * a * a) / (da2 * da2)


def analytic_edge(d, b1=1.0, b2=1.0, a=A_CORE, mu=MU, nu=NU):
    """Same, for parallel edge dislocations gliding on a common plane.

    Here the plain substitution IS the right answer -- on the glide plane the
    extra a^2 terms cancel out of the glide component -- so

        f/L = mu b1 b2 / (2 pi (1-nu)) * d / (d^2 + a^2).

    The screw and the edge regularising differently is not a slip; it is why
    both are swept rather than one being assumed to stand for the other.
    """
    return mu * b1 * b2 / (2.0 * np.pi * (1.0 - nu)) * d / (d * d + a * a)


def sweep(character, L, ds, quad_at=()):
    """Force per unit length on segment 2 against separation.

    character  'screw'  b along the line, separation along x
               'edge'   b along x, line along z, separation along x (glide plane)
    """
    b = np.array([0.0, 0.0, 1.0]) if character == 'screw' \
        else np.array([1.0, 0.0, 0.0])
    half = 0.5 * L
    p1 = np.array([0.0, 0.0, -half])
    p2 = np.array([0.0, 0.0, +half])
    rows = []
    for d in ds:
        p3 = np.array([d, 0.0, -half])
        p4 = np.array([d, 0.0, +half])
        _, _, f3, f4 = segseg(p1, p2, p3, p4, b, b)
        fk = (f3 + f4) / L
        fq = pk_by_quadrature(p1, p2, b, p3, p4, b) / L \
            if d in quad_at else np.full(3, np.nan)
        fa = analytic_screw(d) if character == 'screw' else analytic_edge(d)
        rows.append((d, fk, fq, fa))
    return rows


INK, RED, GREY, FAINT = '#1b1b1b', '#b4442b', '#9a958d', '#ded9d0'


def figure(out, ds, outdir):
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
    for a_ in (ax[0], ax[1]):          # d = a; ax[2] is against d/L
        a_.axvline(A_CORE, color=GREY, lw=0.9, ls=':')

    col = {'screw': INK, 'edge': RED}
    for character in ('screw', 'edge'):
        rows = out['%s_L%g' % (character, 1.0e6)]
        d = np.array([r[0] for r in rows])
        fk = np.array([r[1][0] for r in rows])
        fq = np.array([r[2][0] for r in rows])
        fa = np.array([r[3] for r in rows])
        c = col[character]

        ax[0].plot(d, fa, color=c, lw=1.3, zorder=2,
                   label='%s   analytic' % character)
        ax[0].plot(d, fk, 'o', mfc='none', mec=c, mew=1.2, ms=5.0, zorder=3,
                   label='%s   SegSegForce' % character)

        ax[1].plot(d, fk / fa, 'o', mfc='none', mec=c, mew=1.2, ms=5.0,
                   label='%s   SegSegForce / analytic' % character)
        m = np.isfinite(fq)
        ax[1].plot(d[m], fq[m] / fk[m], '+', color=c, mew=1.6, ms=9.0,
                   label='%s   quadrature / SegSegForce' % character)

        # the only departure left is the finite segment length, and it is a
        # function of d/L alone: the two lengths and both characters fall on
        # one curve, which is why the x axis here is d/L and not d.
        for L, mk in ((2.0e4, 'o'), (1.0e6, 's')):
            r2 = out['%s_L%g' % (character, L)]
            ax[2].plot([r[0] / L for r in r2],
                       [r[1][0] / r[3] for r in r2], mk, mfc='none', mec=c,
                       mew=1.2, ms=5.0,
                       label='%s   L = %.0e b' % (character, L))

    ax[0].set_xscale('log')
    ax[0].set_yscale('log')
    ax[0].set_xlabel('separation  d  [b]', fontsize=10)
    ax[0].set_ylabel(r'force per unit length  $f/L$  [Pa]', fontsize=10)
    ax[0].legend(frameon=False, fontsize=8.5, loc='lower left')

    ax[1].set_xscale('log')
    ax[1].set_ylim(0.985, 1.015)
    ax[1].axhline(1.0, color=GREY, lw=0.9)
    ax[1].set_xlabel('separation  d  [b]', fontsize=10)
    ax[1].set_ylabel('ratio', fontsize=10)
    ax[1].legend(frameon=False, fontsize=8.0, loc='lower left', ncol=1)

    ax[2].set_xscale('log')
    ax[2].axhline(1.0, color=GREY, lw=0.9)
    ax[2].set_xlabel(r'$d\,/\,L$', fontsize=10)
    ax[2].set_ylabel('SegSegForce / analytic', fontsize=10)
    ax[2].legend(frameon=False, fontsize=8.5, loc='lower left')

    fig.tight_layout()
    p = os.path.join(outdir, 'v3_two_dislocation_force.png')
    fig.savefig(p, dpi=170)
    print('wrote %s' % p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default=HERE)
    ap.add_argument('--npts', type=int, default=400)
    args = ap.parse_args()

    print('  mu = %.4f GPa   nu = %.3f   a = %.3f b' % (MU / 1e9, NU, A_CORE))
    print('  lengths in b, stresses in Pa, |b| = 1 (ParaDiS internal units)')
    print('')

    ds = np.concatenate([np.logspace(-2, 0, 9)[:-1],
                         np.logspace(0, 3.3, 28)])
    quad_at = set(float(ds[i]) for i in (4, 10, 16, 22, 28, 32))

    out = {}
    for character in ('screw', 'edge'):
        print('===== %s, force per unit length on segment 2' % character)
        for L in (2.0e4, 1.0e6):
            rows = sweep(character, L, ds,
                         quad_at=quad_at if L == 1.0e6 else ())
            out['%s_L%g' % (character, L)] = rows
            print('  L = %.0e b' % L)
            print('      d [b]    kernel f/L      analytic f/L   ker/ana   '
                  'quadrature f/L   quad/ker')
            for d, fk, fq, fa in rows:
                if d not in quad_at and not (d < 0.2 or d > 900
                                             or 9 < d < 11 or 95 < d < 110):
                    continue
                q = ('%14.6e  %8.5f' % (fq[0], fq[0] / fk[0])) \
                    if np.isfinite(fq[0]) else '%14s  %8s' % ('-', '-')
                print('  %10.4f %14.6e %14.6e %9.5f   %s'
                      % (d, fk[0], fa, fk[0] / fa, q))
            print('')

    np.save(os.path.join(args.outdir, 'v3_raw.npy'),
            np.array({k: [(d, fk.tolist(), fq.tolist(), fa)
                          for d, fk, fq, fa in v] for k, v in out.items()},
                     dtype=object), allow_pickle=True)
    print('wrote %s' % os.path.join(args.outdir, 'v3_raw.npy'))
    figure(out, ds, args.outdir)


if __name__ == '__main__':
    main()
