# -*- coding: utf-8 -*-
"""Section 3.3: interaction force between two edge dislocations.

    P. Cuong Nguyen, N. Aragon, I. Ryu, Int. J. Solids Struct. 307 (2025)
    113132, Section 3.3 / Fig. 7.

Fig. 7(a): two straight edge dislocations, both lines along z, both on the
same plane y = 0, opposite signs, separated along x.  Dislocation (1) sits
at negative x, (2) at positive x.  The x-force on (1) is plotted against
the separation.

Each run is ONE separation.  Both lines are walked in from the free
surface to +-d/2 and then held while the body settles, exactly as the
Section 3.2 case walks its single dislocation to the axis -- the swept
half-planes are the cuts that define the pair.  They do not overlap:
(1) sweeps x in [-R, -d/2] and (2) sweeps [+d/2, +R], leaving the strip
between them uncut, which is what two opposite dislocations a distance d
apart actually look like.

Paper values for this case, used as defaults here:

    R      3900 b        element 100 b
    R_tol   400 b        a_C = rc = 5 b      cutoff 2 R_tol = 800 b

The cutoff is the paper's rule -- "the correction terms are accounted for
only when the distance between dislocation segments is less than core's
diameter (2 R_tol)".  Our production decks cut at R_tol instead; this run
follows the paper.

    D_PERP=800 python3 test_pair_force.py

    (11/26/2026, junho)
"""
import os
import sys
import time

import numpy as np

t0 = time.time()


def repo_root():
    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(6):
        if os.path.isdir(os.path.join(d, 'core', 'pydis')):
            return d
        d = os.path.dirname(d)
    sys.exit('cannot find the repository root above %s' % __file__)


ROOT = repo_root()
for _p in ('python', 'lib', 'core/pydis/python', 'extensions/eig_fem'):
    _q = os.path.join(ROOT, *_p.split('/'))
    if _q not in sys.path:
        sys.path.append(_q)
np.set_printoptions(threshold=20, edgeitems=5)

from framework.disnet_manager import DisNetManager              # noqa: E402
from pydis import DisNode, DisNet, Cell                         # noqa: E402
from pydis import MobilityLaw as MobilityLaw_Bulk               # noqa: E402
from pydis import TimeIntegration, VisualizeNetwork             # noqa: E402

from eig_fem_dis import SimulationDriver                        # noqa: E402
from eig_fem_dis.calforce_ddm import CalForce_DDM               # noqa: E402
from eig_fem_dis.prod_protocol import ProdProtocol              # noqa: E402
from eig_fem_dis import CalForce as CalForce_withSurface        # noqa: E402
from eig_fem_dis import MobilityLaw as MobilityLaw_withSurface  # noqa: E402
from eig_fem_dis import run_abaqus, DDM_codes                   # noqa: E402
from eig_fem_dis.abaqus.modules.set_params import set_params    # noqa: E402

D_PERP = float(os.environ.get('D_PERP', '800'))     # separation, b
R_CYL = float(os.environ.get('R_CYL', '3900'))
L_CYL = float(os.environ.get('L_CYL', '600'))
EFFSLIP = float(os.environ.get('EFFSLIP', '400'))   # R_tol
A_CORE = float(os.environ.get('A_CORE', '5'))       # a_C, paper 3.3
SEG_TOL = float(os.environ.get('SEG_TOL', str(6.0 * EFFSLIP)))   # (12/09 배포본) r_s = 6a 가 기본 (원래 방식은 500)
N_STEP = int(os.environ.get('N_STEP', '12'))
# The body is 3.25x the Section 3.2 cylinder, so a wave needs that many
# more increments to cross it.  Section 3.2 needed ~440 increments for one
# crossing at R = 1200 and 8 DD steps were enough; this scales that up.
N_SETTLE = int(os.environ.get('N_SETTLE', '16'))
DT = float(os.environ.get('DT', '1e-7'))
N_NODE = int(os.environ.get('N_NODE', '4'))
BURGER = 2.556e-10
# Shim's improvements (2026-12-07), all off by default.
KERNEL_RATIO = float(os.environ.get('KERNEL_RATIO', '4'))   # (12/09 배포본) 개선판이 기본, 0 = 원래 방식
if KERNEL_RATIO > 0:
    os.environ['DDM_KERNEL_RATIO'] = repr(KERNEL_RATIO)
VUMAT_CUT = EFFSLIP * KERNEL_RATIO if KERNEL_RATIO > 0 else EFFSLIP
STRESS_INTERP = os.environ.get('STRESS_INTERP', '1') == '1'   # (12/09 배포본) 기본 켬
VUMAT_NAME = os.environ.get('VUMAT_NAME', 'VUMAT_DDM_multiple_DDcycle_w3d.for'
                            if KERNEL_RATIO > 0 else 'VUMAT_DDM_multiple_DDcycle.for')

force_log = []
# Shim's case-2 configuration (2026-12-07): created on the axis, moving apart.
STEP_D = float(os.environ.get('STEP_D', '25'))
HOLD_D = [float(v) for v in os.environ.get('HOLD_D', '100,200,400,800,1200,2000').split(',')]
N_HOLD = int(os.environ.get('N_HOLD', '16'))
X0 = float(os.environ.get('X0', '0.5'))
# PRE_STEPS > 0: that many steps with NO motion first, so the VUMAT has placed the segments before the
# first move (the first window of the exchange does not place them: its slip is lost).  Default 0.
PRE_STEPS = int(os.environ.get('PRE_STEPS', '0'))


def axis_paths():
    """x of line (2) per step (line (1) = -x): +STEP_D per step from X0, N_HOLD more steps at each HOLD_D/2"""
    xs, hold = [X0] * PRE_STEPS, [0] * PRE_STEPS
    targets = sorted(0.5 * d for d in HOLD_D)
    x, k = X0, 0
    while k < len(targets):
        x = min(x + STEP_D, targets[k]) if x < targets[k] else x
        xs.append(x); hold.append(0)
        if abs(x - targets[k]) < 1e-9:
            hold[-1] = 1
            for _ in range(N_HOLD):
                xs.append(x); hold.append(1)
            k += 1
    return xs, hold


class PairDriver(SimulationDriver):
    """Both lines go where they are told; the force on (1) is recorded."""

    def __init__(self, *a, **kw):
        self.path1 = kw.pop('path1')
        self.path2 = kw.pop('path2')
        super().__init__(*a, **kw)

    def step_integrate(self, DM, state):
        self.save_old_nodes(DM, state)
        istep = int(state.get('istep', 0))
        G = DM.get_disnet(DisNet)

        # (11/26/2026, junho) The parent's step_integrate is where
        # NodeForce is called (sim_eig_fem_dis.py:411).  Overriding this
        # method drops that call, so the force has to be asked for here --
        # a first attempt read a state key that nothing had filled and
        # logged zeros for every step.
        state = self.calforce.NodeForce(DM, state)

        # The force belongs to the CURRENT positions, from the stress this
        # cycle read back, so it is recorded before anything moves.
        F = state.get('nodeforces')
        T = state.get('nodeforcetags')
        f1 = np.zeros(3)
        f2 = np.zeros(3)
        n1 = n2 = 0
        if F is not None and T is not None:
            F = np.asarray(F, dtype=float)
            row = {tuple(int(v) for v in t): i
                   for i, t in enumerate(np.asarray(T))}
            for tag in G.all_nodes_tags():
                i = row.get(tuple(int(v) for v in tag))
                if i is None:
                    continue
                x = float(np.asarray(G.nodes(tag).R)[0])
                if x < 0.0:
                    f1 += F[i]; n1 += 1
                else:
                    f2 += F[i]; n2 += 1
        xs = [float(np.asarray(G.nodes(t).R)[0]) for t in G.all_nodes_tags()]
        d_now = (max(xs) - min(xs)) if xs else 0.0
        force_log.append((istep, d_now, f1[0], f2[0], n1, n2))
        print('[FORCE] step %2d  d = %8.1f b   Fx(1) = %+.6e   '
              'Fx(2) = %+.6e   (n = %d, %d)'
              % (istep, d_now, f1[0], f2[0], n1, n2))

        x1 = self.path1[min(istep, len(self.path1) - 1)]
        x2 = self.path2[min(istep, len(self.path2) - 1)]
        for tag in list(G.all_nodes_tags()):
            R = np.asarray(G.nodes(tag).R, dtype=float)
            R[0] = x1 if R[0] < 0.0 else x2
            G.nodes(tag).R = R

        state['dt'] = float(self.timeint.dt)
        state['time'] = float(state.get('time', 0.0)) + state['dt']
        print('------step_integrate (prescribed)-------  x1 = %+.1f  '
              'x2 = %+.1f  b, dt = %.3e' % (x1, x2, state['dt']))
        self.plastic_strain(DM, state)


def pair(x1, x2, lz, n_node):
    """Two straight edge dislocations along z on y = 0, opposite signs."""
    z = np.linspace(-0.5 * lz, 0.5 * lz, n_node)
    rn, links = [], []
    for k, (x0, sgn) in enumerate(((x1, +1.0), (x2, -1.0))):
        base = k * n_node
        for i, zz in enumerate(z):
            rn.append([x0, 0.0, zz,
                       DisNode.Constraints.PINNED_NODE
                       if i in (0, n_node - 1)
                       else DisNode.Constraints.UNCONSTRAINED])
        for i in range(n_node - 1):
            links.append([base + i, base + i + 1,
                          sgn, 0.0, 0.0,     # b along +-x
                          0.0, 1.0, 0.0])    # slip plane y = 0
    big = 8.0 * R_CYL
    # (12/01/2026, junho) PBC_L > 0 makes x periodic with that period, to test
    # whether a periodic DD cell is what lifts the far field in the paper's
    # Fig. 7(b).  The nearest image of the partner then sits at PBC_L - d on
    # the other side.  Note this is DD-side only: the FEM body is still the
    # finite cylinder, so the image is a dislocation the FEM does not know
    # about.  Diagnostic, not a physical model.  Default off.
    _pbcL = float(os.environ.get('PBC_L', '0'))
    if _pbcL > 0.0:
        print('    + PBC in x, period %.0f b (DIAGNOSTIC; FEM body unchanged)'
              % _pbcL)
        cell = Cell(h=np.diag([_pbcL, big, big]),
                    origin=np.array([-0.5 * _pbcL, -0.5 * big, -0.5 * big]),
                    is_periodic=[True, False, False])
    else:
        cell = Cell(h=np.diag([big, big, big]),
                origin=np.array([-0.5 * big] * 3),
                is_periodic=[False, False, False])
    return DisNetManager(DisNet(cell=cell, rn=np.array(rn),
                                links=np.array(links)))


def main():
    global net, sim, state

    xs, hold = axis_paths()
    p2 = np.array(xs)
    p1 = -p2
    os.makedirs('output', exist_ok=True)
    np.savetxt('output/hold_schedule.csv', np.column_stack([np.arange(len(xs)), 2 * p2, hold]),
               header='step,d,hold', delimiter=',', comments='')
    net = pair(-X0, +X0, L_CYL, N_NODE)
    print('    + CREATED ON THE AXIS (Shim case2c): start at -/+%.2f b, %.1f b per step each, '
          'holding %d steps at d = %s;  %d steps in all'
          % (X0, STEP_D, N_HOLD, HOLD_D, len(xs)))

    print('    + two edge dislocations, lines along z, slip plane y = 0')
    print('    + b = +x on (1) at negative x, -x on (2): opposite signs')
    print('    + R = %.0f b, R_tol = %.0f b, a_C = %.1f b, cutoff = %.0f b'
          % (R_CYL, EFFSLIP, A_CORE, SEG_TOL))

    state.update({"burgmag": BURGER, "mu": 48.0e9, "nu": 0.340,
                  "a": A_CORE,
                  "maxseg": 1.0e9, "minseg": 0.0, "rann": 3.0, "mob": 1.0})

    # Eq.(30) lives here: f_NS(a_C) - f_NS(a_H) per pair, cut beyond
    # seg_tol.  use_self_force False matches the -D_FEM_DD_FORCE build,
    # where the SelfForce call is commented out; the lines are straight and
    # pinned here, so it is a constant offset either way.
    calforce_bulk = CalForce_DDM(seg_tol=SEG_TOL, eff_h=EFFSLIP,
                                 force_mode='Elasticity_SBA',
                                 use_self_force=False, state=state)
    mobility_bulk = MobilityLaw_Bulk(mobility_law='SimpleGlide', state=state)
    timeint = TimeIntegration(integrator='EulerForward', dt=DT, state=state)
    remote_stress = DDM_codes(state=state)
    calforce = CalForce_withSurface(state=state, calforce_bulk=calforce_bulk)
    mobility = MobilityLaw_withSurface(state=state,
                                       mobility_bulk=mobility_bulk)

    sim = PairDriver(
        calforce=calforce, mobility=mobility, timeint=timeint,
        topology=None, collision=None, remesh=None,
        vis=VisualizeNetwork(), remote_stress=remote_stress,
        surface_topology=None, nucleation=None,
        fem_node_feedback=False,
        prod_protocol=state["_prod_protocol"],
        path1=p1, path2=p2,
        state=state, max_step=len(p2), loading_mode="stress",
        applied_stress=np.zeros(6),
        print_freq=1, plot_freq=None, write_freq=1, write_dir='output',
        save_state=False)
    sim.run(net, state)
    return net.is_sane()


if __name__ == "__main__":
    state = {
        "jobname_head": '',
        "ABAQUS_input_filename": 'cyl_pair',
        "num_cpus": 1,
        "umatname": '',
        "foldername_ABAQUS": 'ABAQUS',
        "burger": BURGER,
        "L_elem": BURGER * (VUMAT_CUT / 2.0),
        "density": 8960,
        "E": 79e9,
        "rmax_DD": 50 * BURGER,
        "sync_dd_fem_dt": 0,
        "LoadType": 1,
        "num_max_cycle": 100000,
        "DD_Coupling_All_Element": 1,
        "enabled_temp_disp": 1,
        "plot_freq": 1,
        "critical_eps_rate": 3.0e5,
        "FEM_Volume": np.pi * R_CYL ** 2 * L_CYL * BURGER ** 3,
        "dd_size": 2.0 * R_CYL,
        "DD_Volume": (2.0 * R_CYL) ** 3,
        "Vol_dd_fem_ratio": 1.0,
        "def_ParaDis_DEBUG": 1,
        "def_ABAQUS_DEBUG": 0,
        "foldername_DDM": "DDM_Linux_v0",
        "Element_type": 'C3D8R',
    }
    state["Jobname_fullpath"] = os.path.abspath(__file__)
    state["Jobname"] = os.path.splitext(os.path.basename(__file__))[0]
    set_params(state)

    # set_params hardcodes dt_FEM_each_step to 1e-4 and write_Dis_Segs
    # prefers it over state["dt"]; the VUMAT takes that as the handshake
    # period, so anything past the deck's step time hangs the run silently.
    state["dt_FEM_each_step"] = DT
    print("    + dt_FEM_each_step = %.1e s (handshake period)"
          % state["dt_FEM_each_step"])

    state["umatname"] = os.path.join(
        ROOT, "extensions", "eig_fem", "eig_fem_dis", "abaqus",
        VUMAT_NAME)
    print('    + user subroutine: %s' % state["umatname"])

    state["_prod_protocol"] = ProdProtocol(
        state["foldername_ABAQUS"], num_cpus=state.get("num_cpus", 1),
        stress_scale=1.0e6, snapshot_dir="sample_run",
        interp=STRESS_INTERP)
    print('    + KERNEL_RATIO = %g (VUMAT cut %.0f b, core a = eff_h = %.0f b), '
          'STRESS_INTERP = %s' % (KERNEL_RATIO, VUMAT_CUT, EFFSLIP, STRESS_INTERP))
    state["_prod_protocol"].init_flags()

    if os.environ.get('KEEP_STRESS', '0') == '1':
        import shutil as _sh
        _pp = state["_prod_protocol"]
        _orig_read = _pp.read_element_stress

        def _keep_then_read(*args, **kwargs):
            src = _pp._p('Output_stress0001.txt')
            if os.path.exists(src) and os.path.getsize(src) > 0:
                if not os.path.isdir('stress_history'):
                    os.makedirs('stress_history')
                _sh.copy2(src, os.path.join(
                    'stress_history',
                    'stress_%03d.txt' % _keep_then_read.n))
            _keep_then_read.n += 1
            return _orig_read(*args, **kwargs)

        _keep_then_read.n = 0
        _pp.read_element_stress = _keep_then_read

    run_abaqus(state)
    ok = main()

    os.makedirs('output', exist_ok=True)
    np.savetxt('output/pair_force.csv',
               np.array(force_log),
               header='step,d_b,Fx1,Fx2,n1,n2', delimiter=',', comments='')
    print('wrote output/pair_force.csv  (%d rows)' % len(force_log))
    print('sane: %s   wall %.1f s' % (ok, time.time() - t0))
