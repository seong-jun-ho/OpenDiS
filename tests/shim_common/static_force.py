# -*- coding: utf-8 -*-
"""Force on straight edge dislocations from a finished FE run, Shim's way.

Shim's *_force.py (DD_MOOSE_test_cases_2026-12-02, fe_moose/cases/
pileup_force.py) takes the FE stress of the LAST window at the dislocation
positions and hands it to one force step of the DD code on very long straight
lines (60000 b, 250 b segments, all nodes pinned), so that the DD part --
f_NS(a_C) - f_NS(a_H) inside the cut-off -- is that of effectively infinite
lines, as in his 2-D FE.  Our coupled drivers use 600 b lines (the cylinder
length), which truncate the correction inside a 500-2400 b cut-off; this
script does what his does, with pydis' CalForce_DDM as the DD code.

For an edge line along z with b = (bx, 0, 0) on y = 0 the Peach-Koehler glide
force per length is f_x = sigma_xy * bx, so

    stress felt by line i  =  bx_i * sigma_xy^FE(x_i)  +  f_x^DD,i / L      [MPa b]

Positive = +x.  Element mode: the element whose centroid is nearest to
(x_i, +eps, +eps) (Shim: nearest centre to (x + 1e-6 h, 1e-6 h)).  Interp mode:
stress_interp at (x_i, 0, 0).

usage (server, repo python path):
  python3 static_force.py <run dir> <stress file|last> <elem|interp> <eff_h> <seg_tol> <rc> <x,x,...> <bx,bx,...>
prints one line per dislocation and writes <run dir>/static_force_<mode>_e<eff_h>_t<seg_tol>.csv
"""
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def repo_root():
    d = HERE
    for _ in range(6):
        if os.path.isdir(os.path.join(d, 'core', 'pydis')):
            return d
        d = os.path.dirname(d)
    sys.exit('cannot find the repository root above %s' % HERE)


ROOT = repo_root()
for _p in ('python', 'lib', 'core/pydis/python', 'extensions/eig_fem'):
    q = os.path.join(ROOT, *_p.split('/'))
    if q not in sys.path:
        sys.path.append(q)

MU_MPA, NU, BURGER = 48000.0, 0.34, 2.556e-10
L_LINE = float(os.environ.get('PD_L', '60000'))     # Shim's PD_L (7750 for the 100-line Stroh case)
SEG = float(os.environ.get('PD_SEG', '250'))


def fe_sxy(run, sfile, mode, X):
    c = np.loadtxt(os.path.join(run, 'ABAQUS', 'OriginalCoordNodes.txt'), ndmin=2)
    cen = c[:, 1:25].reshape(len(c), 8, 3).mean(axis=1)
    eid = c[:, 0].astype(int)
    s = np.loadtxt(sfile, ndmin=2)
    st = {int(r[0]): r[1:7] for r in s}
    have = np.array([int(e) in st for e in eid])
    cen, eid = cen[have], eid[have]
    val = np.array([st[int(e)] for e in eid])           # xx yy zz yz xz xy, MPa
    P = np.column_stack([X, np.zeros_like(X), np.zeros_like(X)])
    if mode == 'interp':
        from eig_fem_dis.stress_interp import interp_stress
        v, nout = interp_stress(P, cen, val)
        if np.isnan(v).any():
            raise RuntimeError('interpolation failed at %s' % X[np.isnan(v[:, 0])])
        return v[:, 5]
    eps = 1e-6 * 100.0
    out = []
    for x in X:
        k = np.argmin(np.sum((cen - np.array([x + eps, eps, eps])) ** 2, axis=1))
        out.append(val[k, 5])
    return np.array(out)


def dd_part(X, BX, eff_h, seg_tol, rc):
    """f_x per length [MPa b] on every line from CalForce_DDM, long pinned lines."""
    from framework.disnet_manager import DisNetManager
    from pydis import DisNode, DisNet, Cell
    from eig_fem_dis.calforce_ddm import CalForce_DDM
    n = int(round(L_LINE / SEG)) + 1
    zs = np.linspace(-0.5 * L_LINE, 0.5 * L_LINE, n)
    rn, links = [], []
    for k, (x0, bx) in enumerate(zip(X, BX)):
        base = k * n
        for z in zs:
            rn.append([x0, 0.0, z, DisNode.Constraints.PINNED_NODE])
        for i in range(n - 1):
            links.append([base + i, base + i + 1, bx, 0.0, 0.0, 0.0, 1.0, 0.0])
    big = 4.0 * L_LINE
    cell = Cell(h=np.diag([big, big, big]), origin=np.array([-0.5 * big] * 3),
                is_periodic=[False, False, False])
    DM = DisNetManager(DisNet(cell=cell, rn=np.array(rn), links=np.array(links)))
    state = {"burgmag": BURGER, "mu": MU_MPA * 1e6, "nu": NU, "a": rc,
             "maxseg": 1e9, "minseg": 0.0, "rann": 3.0, "mob": 1.0, "applied_stress": np.zeros(6)}
    cf = CalForce_DDM(seg_tol=seg_tol, eff_h=eff_h, force_mode='Elasticity_SBA',
                      use_self_force=False, state=state)
    state = cf.NodeForce(DM, state)
    F = np.asarray(state['nodeforces'], float)
    T = [tuple(int(v) for v in t) for t in np.asarray(state['nodeforcetags'])]
    row = {t: i for i, t in enumerate(T)}
    G = DM.get_disnet(DisNet)
    tags = sorted(G.all_nodes_tags(), key=lambda t: int(t[1]))
    out = np.zeros(len(X))
    for k in range(len(X)):
        t = tuple(int(v) for v in tags[k * n + n // 2])
        out[k] = F[row[t]][0]
    # pydis force units: Pa * b^2 per node (positions in b, mu in Pa) -> per length / spacing
    return out / SEG / 1e6


def calibrate():
    """Two opposite lines, no cut-off, eff_h huge: must give mu b/(2pi(1-nu)) d/(d^2+a^2)."""
    d, rc = 500.0, 0.1
    f = dd_part(np.array([-0.5 * d, 0.5 * d]), np.array([1.0, -1.0]), 1e7, -1.0, rc)
    D = MU_MPA / (2 * np.pi * (1 - NU))
    ref = D * d / (d * d + rc * rc)
    print('calibration: d = %g, CalForce %+.5f %+.5f MPa b, analytic magnitude %.5f (finite 60000 b line)'
          % (d, f[0], f[1], ref))
    return f, ref


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == 'calibrate':
        calibrate()
        sys.exit(0)
    run, sfile, mode = sys.argv[1], sys.argv[2], sys.argv[3]
    eff_h, seg_tol, rc = float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
    X = np.array([float(v) for v in sys.argv[7].split(',')])
    BX = np.array([float(v) for v in sys.argv[8].split(',')])
    if sfile == 'last':
        sfile = sorted(glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt')))[-1]
    fe = fe_sxy(run, sfile, mode, X) * BX
    dd = dd_part(X, BX, eff_h, seg_tol, rc)
    tot = fe + dd
    print('%s  %s  %s  eff_h %g  cut %g  rc %g' % (run, os.path.basename(sfile), mode, eff_h, seg_tol, rc))
    for k in range(len(X)):
        print('  %2d  x %+9.2f  bx %+.0f   FE %+10.4f   DD %+10.4f   total %+10.4f  MPa b'
              % (k, X[k], BX[k], fe[k], dd[k], tot[k]))
    out = os.path.join(run, 'static_force_%s_e%g_t%g.csv' % (mode, eff_h, seg_tol))
    np.savetxt(out, np.column_stack([X, BX, fe, dd, tot]), delimiter=',',
               header='x,bx,fe,dd,total  (MPa b, +x)', comments='')
    print('  ->', out)
