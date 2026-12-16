# -*- coding: utf-8 -*-
"""OpenDiS DDM, the other half of the comparison.

Reads the SAME tests/cmp_frs_results/cmp_frs.data that ParaDiS reads, runs
the SAME deck through the SAME VUMAT, pulled at the same nominal erate.
Nucleation off -- it reseeds every cycle, so with it on the two runs could
not be expected to agree.  pbc off, so the free surfaces are real and the
surface handling means something.

What comes out, to be put next to the production run:

    stress-strain   from the odb: sigma = sum(RF1)/(Ly Lz), eps = 2 U1 / Lx
    density         output/stress_strain_dens.dat
    the network     output/Dis_Segs_* per cycle

Note on the loading: both sides are given the same erate, but how far the
face actually moves in a cycle goes as erate * L * dt_DD^2 / dt_ABAQUS,
and ParaDiS adapts its DD timestep while this side holds it fixed.  So
the strain is measured from the odb rather than assumed, and the two dt
histories are worth putting side by side when the curves differ.

    (11/19/2026, junho)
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
from pydis import DisNet, CellList                              # noqa: E402
from pydis import CalForce as CalForce_Bulk                     # noqa: E402
from eig_fem_dis.calforce_ddm import CalForce_DDM          # noqa: E402
from pydis import MobilityLaw as MobilityLaw_Bulk               # noqa: E402
from pydis import TimeIntegration, Topology, Collision          # noqa: E402
from pydis import Remesh, VisualizeNetwork                      # noqa: E402

from eig_fem_dis import SimulationDriver, Surface_Topology      # noqa: E402
from eig_fem_dis.prod_protocol import ProdProtocol              # noqa: E402
from eig_fem_dis import CalForce as CalForce_withSurface        # noqa: E402
from eig_fem_dis import TimeIntegration_rmax             # noqa: E402
from eig_fem_dis import MobilityLaw as MobilityLaw_withSurface  # noqa: E402
from eig_fem_dis import run_abaqus, DDM_codes                   # noqa: E402
from eig_fem_dis.abaqus.modules.set_params import set_params    # noqa: E402

SHARED_DATA = os.environ.get('SHARED_DATA', 'frank_read_sources.data')
N_STEP = int(os.environ.get('N_STEP', '8000'))
ERATE = float(os.environ.get('ERATE', '1e6'))
BOX = float(os.environ.get('BOX', '1000'))
BURGER = 2.864e-10
DT = float(os.environ.get('DT', '1e-12'))
# The ctrl's rTol = 3.4 belongs to ParaDiS' trapezoid integrator, which this
# run never used: timestepIntegrator = "forward-euler" means dt is set by
# the rmax = 20 b displacement cap instead.  Holding this side to 3.4 b of
# error was six times stricter than anything ParaDiS was doing, and after
# the hard spot at 3.59e-9 s it left dt at 4.5e-15 against ParaDiS' 7.8e-13,
# so the run stopped advancing in DD time.
RTOL = float(os.environ.get('RTOL', '20.0'))
RMAX = float(os.environ.get('RMAX', '20.0'))   # ctrl rmax
SEG_TOL = float(os.environ.get('SEG_TOL', '200.0'))  # ForceSegTol

# Remesh mode flags. pydis defaults to its own historical choices; the
# ParaDiS values are coarsen_mode 1, interleave False, fresh scan True.
# Defaults below reproduce the unmatched baseline, so only an explicit
# environment setting changes the run.
COARSEN_MODE = int(os.environ.get('COARSEN_MODE', '0'))
INTERLEAVE = os.environ.get('INTERLEAVE', '1') not in ('0', 'false', 'False')
FRESH_SCAN = os.environ.get('FRESH_SCAN', '0') not in ('0', 'false', 'False')
EFF_H = float(os.environ.get('EFF_H', '200.0'))      # EffectiveHeight

# ---- (12/08/2026) 규장 선배 개선, 기본 켬 ------------------------------------------------------------
#   IMPROVED=1 (기본): Cai 분포 + 3차원 끝 거리(_w3d VUMAT, 컷 4a), 요소 중심 선형 보간, r_s = 6a, a = 400 b
#                      (요소 100 b 에 a = 4h: 검증 케이스 1-5 와 같은 비율)
#   IMPROVED=0       : 원래 방식 (균일 원판 a = EFF_H = 200 b, 요소 값, r_s = SEG_TOL = 200 b) 그대로
#   KERNEL_RATIO / STRESS_INTERP / EFF_H / SEG_TOL / VUMAT_NAME 을 따로 주면 그 값이 우선
IMPROVED = os.environ.get('IMPROVED', '1') not in ('0', 'false', 'False')
if IMPROVED:
    EFF_H = float(os.environ.get('EFF_H', '400.0'))
    SEG_TOL = float(os.environ.get('SEG_TOL', str(6.0 * EFF_H)))
KERNEL_RATIO = float(os.environ.get('KERNEL_RATIO', '4' if IMPROVED else '0'))
STRESS_INTERP = os.environ.get('STRESS_INTERP', '1' if IMPROVED else '0') == '1'
if KERNEL_RATIO > 0:
    os.environ['DDM_KERNEL_RATIO'] = repr(KERNEL_RATIO)     # read by the _w3d VUMAT
VUMAT_CUT = EFF_H * KERNEL_RATIO if KERNEL_RATIO > 0 else EFF_H
VUMAT_NAME = os.environ.get('VUMAT_NAME', 'VUMAT_DDM_multiple_DDcycle_w3d.for' if KERNEL_RATIO > 0
                            else 'VUMAT_DDM_multiple_DDcycle.for')
# ParaDiS: rann = 2 * rTol (Initialize.cc:560), 6.8 b for this deck
RANN = float(os.environ.get('RANN', '6.8'))
# 'Proximity' to go back to what the earlier runs used
COLL = os.environ.get('COLL', 'Retroactive')
# (12/14/2026, junho) shearable precipitates (Kyeongmi Yeon's rule): the dualPhase VUMAT writes the element's
# PROPS(4) as the 9th column of Output_stress; READ_MOBFLAG=1 reads it, a node inside such an element moves at
# MOB_SCALE times the bulk velocity and then sees the stress barrier STRESS_BARRIER (Pa).  Her defaults: 0.5, 0.
READ_MOBFLAG = os.environ.get('READ_MOBFLAG', '0') not in ('0', 'false', 'False')
MOB_SCALE = float(os.environ.get('MOB_SCALE', '0.5'))
STRESS_BARRIER = float(os.environ.get('STRESS_BARRIER', '0'))

# xBoundType = yBoundType = zBoundType = 0 in the ctrl, and ParaDiS reads
# 0 as Periodic (Typedefs.h:55).  Default below keeps the free cell this
# case has always used; PERIODIC=1 runs what the production deck asks for.
PERIODIC = os.environ.get('PERIODIC', '0') not in ('0', 'false', 'False')

# ParaDiS' DDM build drops the self force (LocalSegForces.cc:1124, under
# -D_FEM_DD_FORCE).  Default on, as this case has always run;
# SELF_FORCE=0 matches the production build.
SELF_FORCE = os.environ.get('SELF_FORCE', '1') not in ('0', 'false', 'False')
# ParaDiS' area clause in MeshCoarsen (Remesh.cc:731), which exadis and so
# pydis lack: remove a flat, shrinking 2-arm node even when both arms are
# longer than minseg.  Off by default so the baseline runs are unchanged.
COARSEN_AREA = os.environ.get('COARSEN_AREA', '0') not in ('0', 'false', 'False')


def main():
    global net, sim, state

    G = DisNet()
    G.read_paradis(SHARED_DATA)
    # read_paradis always builds a periodic cell; this comparison runs with
    # free surfaces, and leaving it periodic would wrap a node that left the
    # body back inside, where the surface handling would never see it.
    G.cell.is_periodic = [PERIODIC, PERIODIC, PERIODIC]
    net = DisNetManager(G)
    nbrlist = CellList(cell=net.cell, n_div=[8, 8, 8])
    print('    + read %s: %d nodes, %d segments, periodic %s'
          % (SHARED_DATA, G.num_nodes(), G.num_segments(),
             net.cell.is_periodic))

    # a = rc, maxseg/minseg = maxSeg/minSeg, mu/nu = shearModulus/pois,
    # all as cmp_frs.ctrl sets them on the production side.
    state.update({"burgmag": BURGER, "mu": 27.9152e9, "nu": 0.415, "a": 0.1,
                  "maxseg": 125.0, "minseg": 25.0, "rann": RANN,
                  "crystal": "fcc",
                  # maxDT and rTol, as cmp_frs.ctrl sets them
                  "maxdt": 2.0e-12, "rtol": RTOL, "nextdt": DT,
                  # rmax = 20 in the ctrl: no node flies further
                  # than this in one step
                  "rmax": RMAX,
                  "coarsen_mode": COARSEN_MODE,
                  "interleave_coarsen_refine": INTERLEAVE,
                  "refine_from_fresh_scan": FRESH_SCAN,
                  "coarsen_area": COARSEN_AREA})

    # elasticinteraction = 1 in the ctrl: the full segment-segment
    # interaction, not line tension on its own.
    # ParaDiS subtracts the field the FEM already carries; see
    # eig_fem_dis/calforce_ddm.py.  SEG_TOL/EFF_H default to the
    # ctrl's FEM_DD_ForceSegTol and FEM_DD_EffectiveHeight.
    print("    + remesh modes: coarsen_mode=%d interleave=%s "
          "fresh_scan=%s   (ParaDiS: 1 False True)"
          % (COARSEN_MODE, INTERLEAVE, FRESH_SCAN))
    print('    + self force: %s   area coarsening: %s'
          % (SELF_FORCE, COARSEN_AREA))
    calforce_bulk = CalForce_DDM(seg_tol=SEG_TOL, eff_h=EFF_H,
                                 force_mode='Elasticity_SBA',
                                 use_self_force=SELF_FORCE,
                                  state=state)
    # mobilityLaw "FCC_0", MobScrew = MobEdge = 1.0e+05 in the ctrl.
    mobility_bulk = MobilityLaw_Bulk(mobility_law='FCC_0',
                                     Medge=1.0e5, Mscrew=1.0e5,
                                     state=state)
    # collisionMethod defaults to 2 (Predictive) in ParaDiS; pydis has no
    # Predictive, and Retroactive is the one that also tests the swept path.
    # purge_at_end False matches ParaDiS deleting at the merge.
    collision = Collision(collision_mode=COLL, state=state,
                          nbrlist=nbrlist, purge_at_end=False)
    remesh = Remesh(remesh_rule='LengthBased', state=state)
    remote_stress = DDM_codes(state=state)
    calforce = CalForce_withSurface(state=state, calforce_bulk=calforce_bulk)
    mobility = MobilityLaw_withSurface(state=state,
                                       mobility_bulk=mobility_bulk,
                                       mob_scale=MOB_SCALE if READ_MOBFLAG else None,
                                       stress_barrier=STRESS_BARRIER)
    print('    + precipitate mobility: READ_MOBFLAG = %s, MOB_SCALE = %g, STRESS_BARRIER = %g Pa'
          % (READ_MOBFLAG, MOB_SCALE, STRESS_BARRIER))
    # ParaDiS' own forward-euler, ported: a flight-distance cap rather
    # than an error criterion.  See eig_fem_dis/timeint_rmax.py for what
    # the two other integrators did on this case.
    timeint = TimeIntegration_rmax(state=state, dt=DT, rmax=RMAX,
                                   maxdt=2.0e-12)
    topology = Topology(split_mode='MaxDiss', state=state,
                        force=calforce_bulk, mobility=mobility_bulk)
    surface_topology = Surface_Topology(state=state, force=calforce,
                                        mobility=mobility)

    sim = SimulationDriver(
        calforce=calforce, mobility=mobility, timeint=timeint,
        topology=topology, collision=collision, remesh=remesh,
        vis=VisualizeNetwork(), remote_stress=remote_stress,
        surface_topology=surface_topology,
        nucleation=None,               # off, as on the production side
        prod_protocol=state["_prod_protocol"],
        erate=ERATE, specimen_length=BOX, load_type=2,
        state=state, max_step=N_STEP, loading_mode="stress",
        applied_stress=np.zeros(6),    # the load comes through VUAMP
        print_freq=1, plot_freq=None,
        write_freq=1, write_dir='output', save_state=False)
    sim.run(net, state)
    return net.is_sane()


if __name__ == "__main__":
    state = {
        "jobname_head": '',
        "ABAQUS_input_filename": 'box',
        "num_cpus": 1,
        "umatname": '',
        "foldername_ABAQUS": 'ABAQUS',
        "burger": BURGER,
        "L_elem": BURGER * (VUMAT_CUT / 2.0),   # EffSlip = (L_elem/burger)*2 = VUMAT_CUT (원래 방식 200)
        "density": 19300,
        "E": 79e9,
        "rmax_DD": 50 * BURGER,
        "sync_dd_fem_dt": 0,
        # FEM time per coupling cycle, as param.m sets it on the
        # production side; with the deck's 1e-6 mass-scaled increment
        # that is the 100 increments the VUAMP 0.01 ramp needs.
        "dt_FEM_each_step": 1.0e-4,
        "LoadType": 2,
        "num_max_cycle": 100000,
        "DD_Coupling_All_Element": 1,
        "enabled_temp_disp": 1,
        "plot_freq": 1,
        "critical_eps_rate": 3.0e5,
        "FEM_Volume": BOX ** 3,
        "dd_size": BOX,
        "DD_Volume": BOX ** 3,
        "Vol_dd_fem_ratio": 1.0,
        "def_ParaDis_DEBUG": 1,
        "def_ABAQUS_DEBUG": 0,
        "foldername_DDM": "DDM_Linux_v0",
        "Element_type": 'C3D8R',
    }
    state["Jobname_fullpath"] = os.path.abspath(__file__)
    state["Jobname"] = os.path.splitext(os.path.basename(__file__))[0]
    set_params(state)

    state["umatname"] = os.path.join(
        ROOT, "extensions", "eig_fem", "eig_fem_dis", "abaqus",
        VUMAT_NAME)
    print('    + user subroutine: %s' % state["umatname"])
    print('    + IMPROVED = %s: KERNEL_RATIO = %g (VUMAT cut %.0f b, a = %.0f b), STRESS_INTERP = %s, r_s = %.0f b'
          % (IMPROVED, KERNEL_RATIO, VUMAT_CUT, EFF_H, STRESS_INTERP, SEG_TOL))
    print('    + EffSlip = %.1f b, erate = %.3e /s, %d cycles'
          % (state["EffSlip"], ERATE, N_STEP))

    state["_prod_protocol"] = ProdProtocol(
        state["foldername_ABAQUS"], num_cpus=state.get("num_cpus", 1),
        stress_scale=1.0e6, snapshot_dir="sample_run", interp=STRESS_INTERP,
        read_mobflag=READ_MOBFLAG)
    state["_prod_protocol"].init_flags()

    run_abaqus(state)
    main()

    os.makedirs('output', exist_ok=True)
    net.write_json('output/final_network.json')
    print('Total computing time is %e [sec]\n' % (time.time() - t0))
