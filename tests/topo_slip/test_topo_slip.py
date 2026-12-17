# -*- coding: utf-8 -*-
"""topo_slip.py on small networks with known areas.  python3 test_topo_slip.py   (no ABAQUS)

Each case: nodes move (time integration), topology acts, and the rows that would go to the FEM are summed the
way the FEM counts them, dyad x mean L x |dc|.  They must give what PyDiS counted (plast_acc).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.abspath(os.path.join(HERE, '..', '..'))
for q in ('python', 'lib', 'core/pydis/python', 'extensions/eig_fem'):
    sys.path.insert(0, os.path.join(R, q))
import numpy as np
from framework.disnet_manager import DisNetManager
from pydis import DisNode, DisNet, Cell
from pydis import Remesh
from pydis.util.plastic_strain import plastic_strain_from_data, segment_positions, swept_area_vector
from eig_fem_dis import topo_slip as ts


def unit_dyad(r1, r2, r3, r4, b):
    """the dyad of before 12/16 (unit normal), for the "before" column"""
    Sn = swept_area_vector(r1, r2, r3, r4); m = np.linalg.norm(Sn, axis=1, keepdims=True)
    return np.divide(Sn, m, out=np.zeros_like(Sn), where=m > 0)[:, :, None] * b[:, None, :]


B = np.array([1.0, 0.0, 0.0]); N = np.array([0.0, 0.0, 1.0])


def net(xyz, con):
    cell = Cell(h=1e4*np.eye(3), is_periodic=[False]*3)
    rn = [[*x, c] for x, c in zip(xyz, con)]
    links = [[i, i+1, *B, *N] for i in range(len(xyz)-1)]
    G = DisNet(cell=cell, rn=np.array(rn, float), links=np.array(links, float))
    return DisNetManager(G)


def fem(r1, r2, r3, r4, dyad):
    w = ts.mean_length(r1, r2, r3, r4) * 0.5*np.linalg.norm(r1+r2-r3-r4, axis=1)
    T = (dyad * w[:, None, None]).sum(0)
    return 0.5*(T+T.T)


def final_block(DM, oldpos):
    t1, t2, r1, r2, b = segment_positions(DM.export_data())
    o = lambda t, now: np.array([oldpos.get(tuple(k), n) for k, n in zip(t, now)], float)
    return t1, t2, r1, r2, o(t1, r1), o(t2, r2), b


def run(name, xyz, con, moves, act, exact=None, rows=None):
    DM = net(xyz, con); G = DM.get_disnet(DisNet)
    tags = sorted(G.all_nodes_tags())
    old = {t: G.nodes(t).R.copy() for t in tags}
    rec = ts.SweepRecorder()
    for t, d in zip(tags, moves):
        G.nodes(t).R = G.nodes(t).R + np.array(d, float)
    rec.zero(); rec.add(*plastic_strain_from_data(DM.export_data(), DM.cell, old))
    snap = ts.snapshot(DM, old)
    act(DM, G, rec)
    V = DM.cell.volume()
    fb = final_block(DM, old)
    before = fem(*fb[2:6], unit_dyad(*fb[2:]))
    ex = ts.extra_rows(snap, rec, fb, set())
    after = fem(*fb[2:6], ts.area_dyad(*fb[2:])) if ex is None else fem(*ex[:5])
    want = rec.dEp * V
    k = (0, 2)
    ok = np.allclose(after, want, atol=1e-6*max(1.0, abs(want).max()))
    if exact is not None:
        ok = ok and abs(abs(2*want[k]) - exact) < 1e-6*exact
    if rows is not None:
        ok = ok and rows == (0 if ex is None else len(ex[0]))
    print('%-44s PyDiS %9.3f | FEM before %9.3f | FEM now %9.3f | rows in front %d  %s'
          % (name, 2*want[k], 2*before[k], 2*after[k], 0 if ex is None else len(ex[0]), 'OK' if ok else 'FAIL'))
    return ok


def remesh(**kw):
    def f(DM, G, rec):
        st = dict(maxseg=80.0, minseg=20.0, plast_acc=rec); st.update(kw)
        Remesh(remesh_rule='LengthBased', state=st).Remesh(DM, st)
    return f


nothing = lambda DM, G, rec: None
res = []
L3 = [[0, 0, 0], [60, 0, 0], [120, 0, 0]]
res.append(run('no topology', L3, [7, 0, 7], [[0, 0, 0], [0, 6, 0], [0, 0, 0]], nothing, 360.0, 0))
res.append(run('bisect: 2 segments of 100 b moved 10 b', [[0, 0, 0], [100, 0, 0], [200, 0, 0]], [7, 0, 7],
               [[0, 10, 0]]*3, remesh(), 2000.0, 2))
res.append(run('merge, straight line at rest (area 0)', [[0, 0, 0], [60, 0, 0], [70, 0, 0], [130, 0, 0]], [7, 0, 0, 7],
               [[0, 0, 0]]*4, remesh()))
res.append(run('merge, after a uniform 5 b move', [[0, 0, 0], [60, 0, 0], [70, 0, 0], [130, 0, 0]], [7, 0, 0, 7],
               [[0, 5, 0]]*4, remesh(), 650.0))
res.append(run('merge at a kink', [[0, 0, 0], [50, 20, 0], [60, 8, 0], [110, 0, 0]], [7, 0, 0, 7],
               [[0, 0, 0], [0, 4, 0], [0, 3, 0], [0, 0, 0]], remesh()))
res.append(run('node-centred merge (ParaDiS mode) at a kink', [[0, 0, 0], [50, 20, 0], [60, 8, 0], [110, 0, 0]], [7, 0, 0, 7],
               [[0, 0, 0], [0, 4, 0], [0, 3, 0], [0, 0, 0]], remesh(coarsen_mode=1)))


def several(DM, G, rec):
    remesh()(DM, G, rec)
    t = [x for x in G.all_nodes_tags() if G.out_degree(x) == 2][0]
    G.move_node(t, G.nodes(t).R + np.array([2.0, 7.0, 0.0]), plast_acc=rec)
    remesh(maxseg=30.0)(DM, G, rec)


res.append(run('merge, push a node, refine, one step', [[0, 0, 0], [50, 20, 0], [60, 8, 0], [110, 0, 0]], [7, 0, 0, 7],
               [[0, 0, 0], [0, 4, 0], [0, 3, 0], [0, 0, 0]], several))
# random chains
rng = np.random.default_rng(1)
bad = 0
for it in range(200):
    n = rng.integers(4, 12)
    x = np.cumsum(rng.uniform(8, 110, n)); y = rng.normal(0, 12, n)
    DM = net(np.c_[x, y, 0*x], [7] + [0]*(n-2) + [7]); G = DM.get_disnet(DisNet)
    old = {t: G.nodes(t).R.copy() for t in G.all_nodes_tags()}
    for t in list(G.all_nodes_tags()):
        G.nodes(t).R = G.nodes(t).R + np.array([*rng.normal(0, 4, 2), 0])
    rec = ts.SweepRecorder(); rec.zero(); rec.add(*plastic_strain_from_data(DM.export_data(), DM.cell, old))
    d0 = rec.dEp.copy(); snap = ts.snapshot(DM, old)
    remesh(coarsen_mode=int(it % 2))(DM, G, rec)
    ex = ts.extra_rows(snap, rec, final_block(DM, old), set())
    if ex is None:
        continue
    na = len(snap[0])
    a = fem(*[v[:na] for v in ex[:5]])
    m = fem(*[v[na:] for v in ex[:5]]) if len(ex[0]) > na else np.zeros((3, 3))
    top = (rec.dEp - d0)*DM.cell.volume()
    bad += not (np.allclose(a, d0*DM.cell.volume(), atol=1e-6) and np.allclose(m, top, atol=1e-6))
print('random chains, both parts = PyDiS: %d bad of 200' % bad)
res.append(bad == 0)
print('ALL OK' if all(res) else 'FAILED')
sys.exit(0 if all(res) else 1)
