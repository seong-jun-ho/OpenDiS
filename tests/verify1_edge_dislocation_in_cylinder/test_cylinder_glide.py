# -*- coding: utf-8 -*-
"""Section 3.2: the stress field of one straight dislocation.

One dislocation lies along the axis of a cylinder and is walked from the
free surface in to the axis.  The plane it sweeps is the cut that defines
a Volterra dislocation, so the stress the FEM returns can be put next to
the closed-form answer in Appendix C.

It is walked, not pushed.  Letting the mobility move it would test the
forces and the stress at once, and the comparison needs the dislocation
to be at a known place -- the paper does the same, "the plastic strain is
imposed by the prescribed glide motion of a dislocation".  So this file
replaces step_integrate with "put the line where I say" and leaves
everything else, including how the swept area becomes plastic strain,
exactly as a production run has it.  Nothing is loaded either: the
dislocation is the only thing that deforms the body.

    CHARACTER=edge EFFSLIP=50 python3 test_cylinder_glide.py

CHARACTER  edge (b along x) or screw (b along z); the line is along z and
           the slip plane is y = 0 either way
EFFSLIP    the radius of the plastic volume, in b.  It is also the core
           radius `a` of the non-singular solution this run is compared
           against -- Fig. 6 pairs "Coupled (50b)" with
           "Nonsingular (50b)" -- so 50, 100 and 200 are three runs.

    (11/18/2026, junho)
"""
import os
import sys
import time

import numpy as np

t0 = time.time()


def repo_root():
    """Walk up from this file until the one that holds core/pydis.

    (11/18/2026, junho) The usual '../../python' is relative to the
    working directory, which only works when the case sits exactly two
    levels down.  A run directory is one deeper than that.
    """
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
from pydis import DisNode, DisNet, Cell, CellList               # noqa: E402
from pydis import CalForce as CalForce_Bulk                     # noqa: E402
from pydis import MobilityLaw as MobilityLaw_Bulk               # noqa: E402
from pydis import TimeIntegration, VisualizeNetwork             # noqa: E402

from eig_fem_dis import SimulationDriver, Surface_Topology      # noqa: E402
from eig_fem_dis.prod_protocol import ProdProtocol              # noqa: E402
from eig_fem_dis import CalForce as CalForce_withSurface        # noqa: E402
from eig_fem_dis import MobilityLaw as MobilityLaw_withSurface  # noqa: E402
from eig_fem_dis import run_abaqus, DDM_codes                   # noqa: E402
from eig_fem_dis.abaqus.modules.set_params import set_params    # noqa: E402

CHARACTER = os.environ.get('CHARACTER', 'edge')
EFFSLIP = float(os.environ.get('EFFSLIP', '400'))   # (12/09 배포본) 원래 기본 50
R_CYL = float(os.environ.get('R_CYL', '1200'))
L_CYL = float(os.environ.get('L_CYL', '300'))
N_STEP = int(os.environ.get('N_STEP', '12'))
# Enough steps at x = 0 for the body to settle.  Mass scaling slows
# the waves down, and what matters is increments, not seconds: a
# wave crosses this body in about L / (c dt_natural) increments
# whatever the scaling, and the first attempt gave it 250 when it
# needs ~440 for one crossing.  The field then only existed near the
# surface, where the early deposits had had time to spread.
N_SETTLE = int(os.environ.get('N_SETTLE', '8'))
DT = float(os.environ.get('DT', '1e-7'))
N_NODE = int(os.environ.get('N_NODE', '4'))
# Where the glide starts.  The paper starts at the free surface; setting
# this smaller starts it inside the body, which moves where the swept
# half-plane terminates.  Default unchanged.
X_START = float(os.environ.get('X_START', str(R_CYL)))
# Shim w3d (2026-12-07): KERNEL_RATIO > 0 runs the Cai-weight VUMAT with
# its cut at KERNEL_RATIO x EFFSLIP; EFFSLIP stays the core a.  0 = original.
KERNEL_RATIO = float(os.environ.get('KERNEL_RATIO', '4'))   # (12/09 배포본) 개선판이 기본, 0 = 원래 방식
if KERNEL_RATIO > 0:
    os.environ['DDM_KERNEL_RATIO'] = repr(KERNEL_RATIO)
VUMAT_CUT = EFFSLIP * KERNEL_RATIO if KERNEL_RATIO > 0 else EFFSLIP
BURGER = 2.556e-10


class GlideDriver(SimulationDriver):
    """The dislocation goes where it is told."""

    def __init__(self, *a, **kw):
        self.glide_path = kw.pop('glide_path')
        super().__init__(*a, **kw)

    def step_integrate(self, DM, state):
        # save_old_nodes and plastic_strain are the production ones; only
        # the middle -- force, mobility, integrate -- is replaced.
        self.save_old_nodes(DM, state)
        istep = int(state.get('istep', 0))
        x = self.glide_path[min(istep, len(self.glide_path) - 1)]
        G = DM.get_disnet(DisNet)
        for tag in list(G.all_nodes_tags()):
            R = np.asarray(G.nodes(tag).R, dtype=float)
            R[0] = x
            G.nodes(tag).R = R
        # TimeIntegration.Update is what normally puts dt and time into
        # state, and write_Dis_Segs sends dt on to the VUMAT as t_step.
        # The VUMAT normalises by common_omega = t_step * pi * EffSlip^2 /
        # b and then skips the whole deposit when that is zero, so leaving
        # dt unset gives a run that finishes with an everywhere-zero
        # stress field.  (11/18/2026, junho)
        state['dt'] = float(self.timeint.dt)
        state['time'] = float(state.get('time', 0.0)) + state['dt']
        print('------step_integrate (prescribed)-------  x = %.1f b, '
              'dt = %.3e' % (x, state['dt']))
        self.plastic_strain(DM, state)


def straight_line(character, x0, R_cyl, L_cyl, n_node):
    """A straight dislocation along z at (x0, 0), both ends pinned."""
    # The paper's sign: its sigma_xx is positive above the slip
    # plane, which is b = -x for an edge (and -z for a screw).
    burg = np.array([-1.0, 0.0, 0.0]) if character == 'edge' \
        else np.array([0.0, 0.0, -1.0])
    normal = np.array([0.0, 1.0, 0.0])          # the slip plane is y = 0

    z = np.linspace(-0.5 * L_cyl, 0.5 * L_cyl, n_node)
    rn = np.array([[x0, 0.0, zz,
                    DisNode.Constraints.PINNED_NODE if i in (0, n_node - 1)
                    else DisNode.Constraints.UNCONSTRAINED]
                   for i, zz in enumerate(z)])

    links = np.array([[i, i + 1, burg[0], burg[1], burg[2],
                       normal[0], normal[1], normal[2]]
                      for i in range(n_node - 1)])

    # Big enough to hold the cylinder, and not periodic: a free surface is
    # the whole point here.
    h = np.diag([4.0 * R_cyl, 4.0 * R_cyl, 4.0 * L_cyl])
    cell = Cell(h=h, origin=np.array([-2.0 * R_cyl, -2.0 * R_cyl,
                                      -2.0 * L_cyl]),
                is_periodic=[False, False, False])
    return DisNetManager(DisNet(cell=cell, rn=rn, links=links)), burg


def main():
    global net, sim, state

    # surface -> axis, then one step that does not move.  step_begin
    # reads the stress ABAQUS made from the PREVIOUS step, so without
    # the extra step the last field read back is the one for x = 50 b,
    # and Appendix C is written for a dislocation on the axis.
    path = np.concatenate([np.linspace(X_START, 0.0, N_STEP + 1)[1:],
                           np.zeros(N_SETTLE)])
    net, burg = straight_line(CHARACTER, X_START, R_CYL, L_CYL, N_NODE)
    print('    + %s dislocation, b = %s, line along z, %d nodes'
          % (CHARACTER, burg.tolist(), N_NODE))
    print('    + glide %.0f b -> 0 in %d steps of %.1f b, then %d at rest'
          % (X_START, N_STEP, X_START / N_STEP, N_SETTLE))
    print('    + dt = %.1e s per step, %.1e s in all (%d increments at '
          '1e-9)' % (DT, DT * (N_STEP + N_SETTLE),
                     int(DT * (N_STEP + N_SETTLE) / 1e-9)))
    print('    + EffSlip = %.0f b' % state['EffSlip'])

    state.update({"burgmag": BURGER, "mu": 48.0e9, "nu": 0.340, "a": 1.0,
                  "maxseg": 1.0e9, "minseg": 0.0, "rann": 3.0, "mob": 1.0})

    calforce_bulk = CalForce_Bulk(force_mode='LineTension', state=state)
    mobility_bulk = MobilityLaw_Bulk(mobility_law='SimpleGlide', state=state)
    timeint = TimeIntegration(integrator='EulerForward', dt=DT,
                              state=state)
    remote_stress = DDM_codes(state=state)
    calforce = CalForce_withSurface(state=state, calforce_bulk=calforce_bulk)
    mobility = MobilityLaw_withSurface(state=state,
                                       mobility_bulk=mobility_bulk)

    sim = GlideDriver(
        calforce=calforce, mobility=mobility, timeint=timeint,
        # No topology, collision or remesh: the line must stay the clean
        # cut from the surface to the axis, nothing may split or merge it.
        topology=None, collision=None, remesh=None,
        vis=VisualizeNetwork(), remote_stress=remote_stress,
        surface_topology=None, nucleation=None,
        # and no FEM feedback either -- a node is meant to sit on the
        # surface at the start, and nothing should pull it off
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
        "ABAQUS_input_filename": 'cyl_%s' % CHARACTER,
        "num_cpus": 1,
        "umatname": '',
        "foldername_ABAQUS": 'ABAQUS',
        "burger": BURGER,
        # set_params: EffSlip = (L_elem / burger) * 2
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

    # (11/26/2026, junho) set_params hardcodes dt_FEM_each_step to
    # 1e-4 for quasi-static runs, and write_Dis_Segs now prefers it
    # over state["dt"].  The VUMAT takes that number as the handshake
    # period (VUMAT:1803,1902), so anything larger than the deck's
    # step time means exactly one exchange and then a silent hang.
    # Here one DD step is one FEM window by construction.
    state["dt_FEM_each_step"] = DT
    print("    + dt_FEM_each_step = %.1e s (handshake period)"
          % state["dt_FEM_each_step"])

    state["umatname"] = os.path.join(
        ROOT, "extensions", "eig_fem", "eig_fem_dis", "abaqus",
        os.environ.get("VUMAT_NAME", "VUMAT_DDM_multiple_DDcycle_w3d.for" if KERNEL_RATIO > 0 else "VUMAT_DDM_multiple_DDcycle.for"))
    print('    + user subroutine: %s' % state["umatname"])

    if os.environ.get("VOLNORM", "0") == "1":
        from eig_fem_dis.volnorm import VolNorm
        state["_volnorm"] = VolNorm(os.path.join(
            state["foldername_ABAQUS"], "OriginalCoordNodes.txt"))
        print("    + volnorm ON (act-volume renormalisation)")

    state["_prod_protocol"] = ProdProtocol(
        state["foldername_ABAQUS"], num_cpus=state.get("num_cpus", 1),
        stress_scale=1.0e6, snapshot_dir="sample_run")
    state["_prod_protocol"].init_flags()

    # (11/18/2026, junho) Diagnostic: keep every exchange's element stress.
    # read_element_stress empties the file after reading and the snapshot
    # keeps only the last cycle, so zeros at the end say nothing about the
    # cycles before.  This wraps the read, which happens after the wait for
    # ABAQUS and before the truncation.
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
    main()

    os.makedirs('output', exist_ok=True)
    net.write_json('output/cylinder_final.json')
    print('Total computing time is %e [sec]\n' % (time.time() - t0))
