# -*- coding: utf-8 -*-
"""Radial force on the coaxial prismatic loop, Shim's paradis_fem_loop.py with pydis.

For every hold radius of a test_loop_grow.py run, the FE stress of the last
stress_history file of that hold is read at the NSEG segment midpoints
(element: nearest centre to mid + 1e-6 h (1,1,1), i.e. the +z side of the
z = 0 face; interp: stress_interp) and three force evaluations are made on
the same polygon with all nodes pinned, as Shim's (a) (b) (c):

  (a) no FE, no cut-off, eff_h 1e7     -> the polygon's own force with core rc
  (b) no FE, cut-off seg_tol, eff_h    -> the DD correction
  (c) FE part                          -> sum over segments of (sigma.b) x t, radial

  coupled   = (b) + FE part
  reference = (a) - b [stress of the other loops of the row + cylinder image]   (loop_ref.at_loop, rc)

Radial force per length, MPa b, + outward; node force / (2 rho sin(pi/N) cos(pi/N)) as Shim.

usage: python3 loop_force.py <run dir> <elem|interp> <eff_h> <seg_tol> [rc=0.1] [R=3900] [Lz=3800] [nseg=96]
"""
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import static_force as SF          # noqa: E402  (repo path set up there)
import loop_ref                    # noqa: E402

run, mode = sys.argv[1], sys.argv[2]
eff_h, seg_tol = float(sys.argv[3]), float(sys.argv[4])
rc = float(sys.argv[5]) if len(sys.argv) > 5 else 0.1
R = float(sys.argv[6]) if len(sys.argv) > 6 else 3900.0
Lz = float(sys.argv[7]) if len(sys.argv) > 7 else 3800.0
N = int(sys.argv[8]) if len(sys.argv) > 8 else 96
MU, NU = SF.MU_MPA, SF.NU
TH = 2 * np.pi * np.arange(N) / N


def polygon_dd(rho, st, eh, rcore):
    from framework.disnet_manager import DisNetManager
    from pydis import DisNode, DisNet, Cell
    from eig_fem_dis.calforce_ddm import CalForce_DDM
    rn = [[rho * np.cos(t), rho * np.sin(t), 0.0, DisNode.Constraints.PINNED_NODE] for t in TH]
    links = [[i, (i + 1) % N, 0.0, 0.0, 1.0, np.cos(TH[i] + np.pi / N), np.sin(TH[i] + np.pi / N), 0.0] for i in range(N)]
    big = 20000.0
    cell = Cell(h=np.diag([big] * 3), origin=np.array([-0.5 * big] * 3), is_periodic=[False] * 3)
    DM = DisNetManager(DisNet(cell=cell, rn=np.array(rn), links=np.array(links)))
    state = {"burgmag": SF.BURGER, "mu": MU * 1e6, "nu": NU, "a": rcore, "maxseg": 1e9, "minseg": 0.0,
             "rann": 3.0, "mob": 1.0, "applied_stress": np.zeros(6)}
    cf = CalForce_DDM(seg_tol=st, eff_h=eh, force_mode='Elasticity_SBA', use_self_force=False, state=state)
    state = cf.NodeForce(DM, state)
    F = np.asarray(state['nodeforces'], float)
    T = [int(t[1]) for t in np.asarray(state['nodeforcetags'])]
    Fn = np.zeros((N, 3))
    for k, i in enumerate(T):
        Fn[i] = F[k]
    fr = (Fn[:, 0] * np.cos(TH) + Fn[:, 1] * np.sin(TH)) / (2 * rho * np.sin(np.pi / N) * np.cos(np.pi / N)) / 1e6
    return fr.mean(), fr.std()


def fe_part(rho, sfile):
    c = np.loadtxt(os.path.join(run, 'ABAQUS', 'OriginalCoordNodes.txt'), ndmin=2)
    cen = c[:, 1:25].reshape(len(c), 8, 3).mean(axis=1)
    eid = c[:, 0].astype(int)
    s = np.loadtxt(sfile, ndmin=2)
    st = {int(r[0]): r[1:7] for r in s}
    keep = np.array([int(e) in st for e in eid]) & (np.abs(cen[:, 2]) < 260.0)
    cen, eid = cen[keep], eid[keep]
    val = np.array([st[int(e)] for e in eid])            # xx yy zz yz xz xy
    P0 = np.column_stack([rho * np.cos(TH), rho * np.sin(TH), np.zeros(N)])
    P1 = np.roll(P0, -1, axis=0)
    mid = 0.5 * (P0 + P1)
    if mode == 'interp':
        from eig_fem_dis.stress_interp import interp_stress
        S, _ = interp_stress(mid, cen, val)
    else:
        S = val[[int(np.argmin(np.sum((cen - (m + 1e-6 * 100.0)) ** 2, axis=1))) for m in mid]]
    b = np.array([0.0, 0.0, 1.0])
    fr = []
    for i in range(N):
        xx, yy, zz, yz, xz, xy = S[i]
        sig = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
        t = P1[i] - P0[i]
        t /= np.linalg.norm(t)
        f = np.cross(sig @ b, t)                           # per length, MPa b
        rhat = mid[i] / np.linalg.norm(mid[i])
        fr.append(f @ rhat)
    return np.mean(fr), np.std(fr)


if run == 'check':
    # pydis polygon own force (a) against the circle value of loop_ref (Shim's own_rc_paradis vs own_rc_circle)
    for rho in (400.0, 1200.0, 1800.0):
        fa, sd = polygon_dd(rho, -1.0, 1e7, rc)
        ql = loop_ref.at_loop(rho, rc, R, Lz, MU, NU)
        print('rho %5.0f  pydis polygon %+10.4f (scatter %.1e)   -own circle %+10.4f   row %+.4f  image %+.4f'
              % (rho, fa, sd, -ql['own'], ql['row'], ql['image']))
    sys.exit(0)
rad = np.loadtxt(os.path.join(run, 'output', 'loop_radius.csv'), delimiter=',', skiprows=1, ndmin=2)
files = {int(os.path.basename(f)[7:10]): f for f in glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt'))}
rows = []
print('%s  %s  eff_h %g  cut %g  rc %g   (radial force per length, MPa b, + outward)' % (run, mode, eff_h, seg_tol, rc))
print('   rho     own(rc)   FE part  correction   coupled  reference   ratio   (stress file)')
for rho in sorted(set(rad[rad[:, 2] == 1, 1])):
    last = int(rad[(rad[:, 2] == 1) & (rad[:, 1] == rho), 0].max())
    k = max(i for i in files if i <= last)
    if os.environ.get('LOOP_AVG', '0') == '1':
        first = int(rad[(rad[:, 2] == 1) & (rad[:, 1] == rho), 0].min())
        ks = sorted(i for i in files if first <= i <= last)
        avg = os.path.join(run, 'stress_history', 'avg_rho%04d.txt' % int(rho))
        np.savetxt(avg, np.mean([np.loadtxt(files[i], ndmin=2) for i in ks], axis=0), fmt='%.8e')
        files[k] = avg
        print('   rho %g: averaged %d files %s' % (rho, len(ks), ks))
    fa, _ = polygon_dd(rho, -1.0, 1e7, rc)
    fb, _ = polygon_dd(rho, seg_tol, eff_h, rc)
    fe, fe_sd = fe_part(rho, files[k])
    ql = loop_ref.at_loop(rho, rc, R, Lz, MU, NU)
    ref = fa - (ql['row'] + ql['image'])
    cpl = fb + fe
    rows.append((rho, fa, fe, fb, cpl, ref, cpl / ref, fe_sd, k))
    print(' %5.0f  %9.4f  %9.4f  %9.4f  %9.4f  %9.4f  %7.4f   (stress_%03d, FE scatter %.3f)'
          % (rho, fa, fe, fb, cpl, ref, cpl / ref, k, fe_sd))
out = os.path.join(run, 'loop_force_%s_e%g_t%g.csv' % (mode, eff_h, seg_tol))
np.savetxt(out, np.array(rows), delimiter=',', header='rho,own_rc,fe_part,correction,coupled,reference,ratio,fe_scatter,stress_file', comments='')
print('  ->', out)
