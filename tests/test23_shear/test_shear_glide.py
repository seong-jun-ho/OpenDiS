# -*- coding: utf-8 -*-
"""Section 3.1: simple shear carried by one edge dislocation.

    P. Cuong Nguyen, N. Aragon, I. Ryu, Int. J. Solids Struct. 307 (2025)
    113132, Section 3.1 / Fig. 5.

The top of a rectangular body is sheared by exactly one Burgers vector
while a single edge dislocation is walked across the plane y = 0.  The two
are meant to cancel: once the dislocation has swept the whole plane the
plastic shear it leaves behind is the applied shear, so a correct model
ends with no residual stress.  Whatever is left over is error.

Walked, not pushed -- same reason as Section 3.2.  Letting the mobility
move it would test the forces and the kinematics at once, and the
comparison needs the line at a known place at a known time.

Two things Fig. 5 reads off this case:

    (c)  with and without plastic spin.  SPIN picks the deck, which
         carries the switch in PROPS(3); the VUMAT is the same binary
         either way, so the pair differs by one number.
    (d)  r_tol swept.  The shear strain inside the plastic volume falls
         as r_tol grows, but the shear DISPLACEMENT stays b -- Equ. (12).

    SPIN=1 EFFSLIP=1.6 python3 test_shear_glide.py

SPIN     1 or 0; selects ABAQUS/shear_spin{1,0}.inp
EFFSLIP  radius of the cylindrical plastic volume, in b (paper: 1.6)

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
from pydis import CalForce as CalForce_Bulk                     # noqa: E402
from pydis import MobilityLaw as MobilityLaw_Bulk               # noqa: E402
from pydis import TimeIntegration, VisualizeNetwork             # noqa: E402

from eig_fem_dis import SimulationDriver                        # noqa: E402
from eig_fem_dis.prod_protocol import ProdProtocol              # noqa: E402
from eig_fem_dis import CalForce as CalForce_withSurface        # noqa: E402
from eig_fem_dis import MobilityLaw as MobilityLaw_withSurface  # noqa: E402
from eig_fem_dis import run_abaqus, DDM_codes                   # noqa: E402
from eig_fem_dis.abaqus.modules.set_params import set_params    # noqa: E402

SPIN = int(os.environ.get('SPIN', '1'))
EFFSLIP = float(os.environ.get('EFFSLIP', '1.6'))
LX = float(os.environ.get('LX', '40'))
LY = float(os.environ.get('LY', '20'))
LZ = float(os.environ.get('LZ', '4'))
# The deck ramps the shear to one Burgers vector over RAMP seconds; the
# line has to finish its crossing at the same moment, or the two do not
# cancel.  N_STEP * DT must equal the deck's --ramp.
N_STEP = int(os.environ.get('N_STEP', '20'))
N_SETTLE = int(os.environ.get('N_SETTLE', '8'))
DT = float(os.environ.get('DT', '1e-7'))
N_NODE = int(os.environ.get('N_NODE', '4'))
# b opposite the glide direction, as the paper has it: the line walks
# towards +x, so the slip it leaves behind is -x on the plane above it,
# which is what cancels the +x shear imposed on the top.
BURG_SIGN = float(os.environ.get('BURG_SIGN', '-1'))
BURGER = 2.86e-10


class GlideDriver(SimulationDriver):
    """The dislocation goes where it is told."""

    def __init__(self, *a, **kw):
        self.glide_path = kw.pop('glide_path')
        super().__init__(*a, **kw)

    def step_integrate(self, DM, state):
        self.save_old_nodes(DM, state)
        istep = int(state.get('istep', 0))
        x = self.glide_path[min(istep, len(self.glide_path) - 1)]
        G = DM.get_disnet(DisNet)
        for tag in list(G.all_nodes_tags()):
            R = np.asarray(G.nodes(tag).R, dtype=float)
            R[0] = x
            G.nodes(tag).R = R
        # write_Dis_Segs sends dt on to the VUMAT as t_step; leaving it
        # unset makes common_omega zero and the deposit is skipped whole.
        state['dt'] = float(self.timeint.dt)
        state['time'] = float(state.get('time', 0.0)) + state['dt']
        print('------step_integrate (prescribed)-------  x = %+.2f b, '
              'dt = %.3e' % (x, state['dt']))
        self.plastic_strain(DM, state)


def straight_line(x0, lz, n_node):
    """A straight edge dislocation along z at (x0, 0), both ends pinned."""
    burg = np.array([BURG_SIGN, 0.0, 0.0])
    normal = np.array([0.0, 1.0, 0.0])          # slip plane y = 0

    z = np.linspace(-0.5 * lz, 0.5 * lz, n_node)
    rn = np.array([[x0, 0.0, zz,
                    DisNode.Constraints.PINNED_NODE if i in (0, n_node - 1)
                    else DisNode.Constraints.UNCONSTRAINED]
                   for i, zz in enumerate(z)])

    links = np.array([[i, i + 1, burg[0], burg[1], burg[2],
                       normal[0], normal[1], normal[2]]
                      for i in range(n_node - 1)])

    big = 4.0 * max(LX, LY, LZ)
    h = np.diag([big, big, big])
    cell = Cell(h=h, origin=np.array([-0.5 * big] * 3),
                is_periodic=[False, False, False])
    return DisNetManager(DisNet(cell=cell, rn=rn, links=links)), burg


def main():
    global net, sim, state

    # all the way across, then held while the body settles
    path = np.concatenate([np.linspace(-0.5 * LX, 0.5 * LX, N_STEP + 1)[1:],
                           np.full(N_SETTLE, 0.5 * LX)])
    net, burg = straight_line(-0.5 * LX, LZ, N_NODE)
    print('    + edge dislocation, b = %s, line along z, %d nodes'
          % (burg.tolist(), N_NODE))
    print('    + glide %+.1f -> %+.1f b in %d steps of %.2f b, then %d at rest'
          % (-0.5 * LX, 0.5 * LX, N_STEP, LX / N_STEP, N_SETTLE))
    print('    + box %g x %g x %g b, plastic volume radius %.2f b'
          % (LX, LY, LZ, EFFSLIP))
    print('    + shear ramp must be %.3e s; deck --ramp has to match'
          % (N_STEP * DT))
    print('    + plastic spin: %s  (deck shear_spin%d.inp, PROPS(3))'
          % ('ON' if SPIN else 'OFF', SPIN))

    state.update({"burgmag": BURGER, "mu": 27.9152e9, "nu": 0.415, "a": 1.0,
                  "maxseg": 1.0e9, "minseg": 0.0, "rann": 3.0, "mob": 1.0})

    calforce_bulk = CalForce_Bulk(force_mode='LineTension', state=state)
    mobility_bulk = MobilityLaw_Bulk(mobility_law='SimpleGlide', state=state)
    timeint = TimeIntegration(integrator='EulerForward', dt=DT, state=state)
    remote_stress = DDM_codes(state=state)
    calforce = CalForce_withSurface(state=state, calforce_bulk=calforce_bulk)
    mobility = MobilityLaw_withSurface(state=state,
                                       mobility_bulk=mobility_bulk)

    sim = GlideDriver(
        calforce=calforce, mobility=mobility, timeint=timeint,
        # the line must stay the clean cut across the plane: nothing may
        # split, merge or remesh it
        topology=None, collision=None, remesh=None,
        vis=VisualizeNetwork(), remote_stress=remote_stress,
        surface_topology=None, nucleation=None,
        fem_node_feedback=False,
        prod_protocol=state["_prod_protocol"],
        glide_path=path,
        state=state, max_step=N_STEP + N_SETTLE, loading_mode="stress",
        applied_stress=np.zeros(6),
        print_freq=1, plot_freq=None, write_freq=1, write_dir='output',
        save_state=False)
    sim.run(net, state)
    return net.is_sane()


if __name__ == "__main__":
    state = {
        "jobname_head": '',
        "ABAQUS_input_filename": 'shear_spin%d' % SPIN,
        "num_cpus": 1,
        "umatname": '',
        "foldername_ABAQUS": 'ABAQUS',
        "burger": BURGER,
        # set_params: EffSlip = (L_elem / burger) * 2
        "L_elem": BURGER * (EFFSLIP / 2.0),
        "density": 19300,
        "E": 79e9,
        "rmax_DD": 50 * BURGER,
        "sync_dd_fem_dt": 0,
        "LoadType": 1,
        "num_max_cycle": 100000,
        "DD_Coupling_All_Element": 1,
        "enabled_temp_disp": 1,
        "plot_freq": 1,
        "critical_eps_rate": 3.0e5,
        "FEM_Volume": LX * LY * LZ * BURGER ** 3,
        "dd_size": max(LX, LY, LZ),
        "DD_Volume": (max(LX, LY, LZ)) ** 3,
        "Vol_dd_fem_ratio": 1.0,
        "def_ParaDis_DEBUG": 1,
        "def_ABAQUS_DEBUG": 0,
        "foldername_DDM": "DDM_Linux_v0",
        "Element_type": 'C3D8R',
    }
    state["Jobname_fullpath"] = os.path.abspath(__file__)
    state["Jobname"] = os.path.splitext(os.path.basename(__file__))[0]
    set_params(state)

    # (11/26/2026, junho) set_params hardcodes dt_FEM_each_step to 1e-4 for
    # quasi-static runs and write_Dis_Segs now prefers it over state["dt"].
    # The VUMAT takes that number as the handshake period (VUMAT:1803,1902),
    # so anything past the deck's step time means one exchange and then a
    # silent hang with a finished ABAQUS beside it.  One DD step is one FEM
    # window here by construction.
    state["dt_FEM_each_step"] = DT
    print("    + dt_FEM_each_step = %.1e s (handshake period)"
          % state["dt_FEM_each_step"])

    # the spin-switchable copy; PROPS(3)=1 reproduces the production
    # routine line for line, so Fig. 5(c) differs by one number only
    state["umatname"] = os.path.join(
        ROOT, "extensions", "eig_fem", "eig_fem_dis", "abaqus",
        "VUMAT_DDM_multiple_DDcycle_spinsw.for")
    print('    + user subroutine: %s' % state["umatname"])

    state["_prod_protocol"] = ProdProtocol(
        state["foldername_ABAQUS"], num_cpus=state.get("num_cpus", 1),
        stress_scale=1.0e6, snapshot_dir="sample_run")
    state["_prod_protocol"].init_flags()

    # Keep every exchange's element stress: read_element_stress empties the
    # file after reading, so zeros at the end say nothing about the cycles
    # before.  Same wrapper as the Section 3.2 driver.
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
    net.write_json('output/shear_final.json')
    print('sane: %s   wall %.1f s' % (ok, time.time() - t0))
