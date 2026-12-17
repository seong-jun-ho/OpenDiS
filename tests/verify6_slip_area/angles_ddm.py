# -*- coding: utf-8 -*-
"""verify6: one segment moved at different angles to its own line; how much does the specimen stretch?

No load, rollers on three faces of the 1000 b box, so the mean stress is zero and the stretch is exact:
        dU_y / H = S b_y n_y / V ,     S = the swept area = L d sin(angle)
whatever the kernel does.  Same length L and travel d for every angle, so length x travel is the same for all.
The rows go out through SimulationDriver.write_Dis_Segs, as in a real run.      (12/16/2026, junho)

    OLD_WAY=0|1   MODE=std|exp   python3 angles_ddm.py      (1: the unit normal of before 12/16, for the comparison)
"""
import os, sys, json, time, subprocess, glob
HERE = os.path.dirname(os.path.abspath(__file__))
d = HERE
while not os.path.isdir(os.path.join(d, 'core', 'pydis')):
    d = os.path.dirname(d)
ROOT = d
for q in ('python', 'lib', 'core/pydis/python', 'extensions/eig_fem'):
    sys.path.append(os.path.join(ROOT, q))
import numpy as np
from framework.disnet_manager import DisNetManager
from pydis import DisNet, Cell
from eig_fem_dis import SimulationDriver
from eig_fem_dis import topo_slip
from eig_fem_dis.prod_protocol import ProdProtocol

MODE = os.environ.get('MODE', 'std')
REST = int(os.environ.get('REST', '2' if MODE == 'std' else '5'))
L, D, BOX, T_WIN = 200.0, 100.0, 1000.0, 1.0e-4
CUT = float(os.environ.get('CUT', '1600'))
n = np.ones(3)/np.sqrt(3); b = np.array([0., 1., -1.])/np.sqrt(2)          # FCC slip system, |b| = 1
PHI = np.radians(float(os.environ.get('LINE', '37')))                      # line direction in the plane, from b
e1 = np.cos(PHI)*b + np.sin(PHI)*np.cross(n, b); e2 = np.cross(n, e1)
ANG = [90, 60, 45, 30, 20, 10, 5]
centre = np.fromstring(os.environ.get('CENTRE', '0 0 0'), sep=' ')


def network(r1, r2):
    G = DisNet(cell=Cell(h=1e5*np.eye(3), is_periodic=[False]*3),
               rn=np.array([[*r1, 7], [*r2, 7]], float), links=np.array([[0, 1, *b, *n]], float))
    return DisNetManager(G)


# every case: (name, r1_old, r2_old, r1_new, r2_new, swept area)
cases = []
for a in ANG:
    t = np.radians(a); m = D*(np.cos(t)*e1 + np.sin(t)*e2); h = 0.5*L*e1; c = centre - 0.5*m
    cases.append(('%d deg' % a, c-h, c+h, c-h+m, c+h+m, L*D*np.sin(t)))
t = np.radians(30); m = D*(np.cos(t)*e1 + np.sin(t)*e2); h = 0.5*L*e1
cases.append(('one end fixed, other 30 deg', centre-h, centre+h, centre-h, centre+h+m, 0.5*L*D*np.sin(t)))


def area_in_box(poly):
    """area of a flat polygon inside the box, clipped plane by plane (nothing to do with inside_mesh.py)"""
    p = [np.array(q, float) for q in poly]
    for k in range(3):
        for s in (1, -1):
            out = []
            for i in range(len(p)):
                a, c = p[i], p[(i+1) % len(p)]; da, dc = 0.5*BOX - s*a[k], 0.5*BOX - s*c[k]
                if da >= 0: out.append(a)
                if da*dc < 0: out.append(a + (c-a)*da/(da-dc))
            p = out
            if len(p) < 3: return 0.0
    return 0.5*np.linalg.norm(sum(np.cross(p[i]-p[0], p[(i+1) % len(p)]-p[0]) for i in range(1, len(p)-1)))


whole = [c[5] for c in cases]                         # CENTRE='500 0 0' puts every case across a face
cases = [(*c[:5], area_in_box((c[1], c[2], c[4], c[3]))) for c in cases]
print('inside / whole area:', ' '.join('%.4f' % (c[5]/w) for c, w in zip(cases, whole)))

drv = object.__new__(SimulationDriver)
state = {'dt_FEM_each_step': T_WIN, 'EffSlip': CUT}
drv._seg_snap = None; drv._nuc_tags = set(); drv._win_rows = []
OLD = os.environ.get('OLD_WAY', '0') == '1'
if OLD:                                              # only here: the code itself has no such option any more
    def unit_dyad(r1, r2, r3, r4, b):
        Sn = topo_slip.swept_area_vector(r1, r2, r3, r4); m = np.linalg.norm(Sn, axis=1, keepdims=True)
        return np.divide(Sn, m, out=np.zeros_like(Sn), where=m > 0)[:, :, None] * b[:, None, :]
    topo_slip.area_dyad = unit_dyad
pp = ProdProtocol('ABAQUS', num_cpus=1, verbose=False)
drv.prod_protocol = pp                                # so that the part outside the specimen is cut, as in a run
pp.init_flags()
open('ABAQUS/FEM_deltaU.txt', 'w').write('2 0.0\n')
log = open('abaqus.out', 'w')
job = subprocess.Popen(['abaqus', 'job=box', 'user=' + os.environ['USER_SUB'], 'cpus=1', 'double=both', 'interactive',
                        'ask_delete=OFF'], cwd='ABAQUS', stdout=log, stderr=log)
plan = [None]*int(os.environ.get('LEAD', '2'))            # 0: slip in the very first window
for k in range(len(cases)):
    plan += [k] + [None]*REST
rows, win = [], 0
rest = (centre-0.5*L*e1, centre+0.5*L*e1)
while True:
    while os.path.exists('ABAQUS/ABAQUSworking0001.flag') and job.poll() is None:
        time.sleep(0.05)
    if job.poll() is not None:
        break
    for f in glob.glob('ABAQUS/Output_*0001.txt') + glob.glob('ABAQUS/*_stress0001.txt') + glob.glob('ABAQUS/rn_check0001.txt'):
        open(f, 'w').close()
    k = plan[win] if win < len(plan) else None
    r1o, r2o, r1, r2 = cases[k][1:5] if k is not None else (*rest, *rest)
    DM = network(r1, r2); tags = sorted(DM.get_disnet(DisNet).all_nodes_tags())
    state['oldpos_dict'] = {tags[0]: np.array(r1o), tags[1]: np.array(r2o)}
    so = sys.stdout; sys.stdout = open(os.devnull, 'w')
    try:
        drv.write_Dis_Segs(DM, 'ABAQUS/Data_segs.txt', state); pp.write_rn_matrix(DM)
    finally:
        sys.stdout = so
    if k is not None:
        rows.append(dict(window=win, name=cases[k][0], area=cases[k][5]))
        print('window %d: %s' % (win, cases[k][0]), flush=True)
    win += 1
    pp.release_to_abaqus()
print('ABAQUS exit code', job.returncode, ' windows served', win)
json.dump(dict(rows=rows, windows=win, plan=len(plan), rest=REST, mode=MODE, area_slip=not OLD, L=L, D=D, BOX=BOX,
               n=list(n), b=list(b), T=float(os.environ['T_TOTAL'])), open('cases.json', 'w'))
