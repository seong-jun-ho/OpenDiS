# -*- coding: utf-8 -*-
"""예제 03: 핵생성을 켠 단축 인장.

예제 01 드라이버(frank_read_ddm.py)에서 바꾼 것만:
  - 초기 전위: 고정된 전위 하나(노드 3 개, one_pinned_dislocation.data).  움직이지 않고,
    네트워크가 비어 있지 않게 하는 용도.  움직이는 전위가 있으면 응력이 GPa 에
    가기 전에 dt 가 rmax 제한으로 줄어 하중(erate * dt_DD * L)이 멈춥니다.
  - 핵생성 켬: eig_fem_dis.simulate.sim_eig_fem_dis.Nucleation (ParaDiS LoopGenerate 이식).
    표면 요소마다 P = dt * v0 * exp(-Q(RSS*SCF)/kT), 그 합 totalR 로 kMC.
    dt 는 ParaDiS 처럼 DD 시간 간격(maxdt 2e-12 s)을 씁니다(NUC_DT).
    Nucleation 클래스 기본값 1e-8 s 를 그대로 두면 문턱 응력이 낮아집니다.
  - 핵생성 판정식으로는 RSS*SCF 가 약 2.6 GPa 는 돼야 발화하므로(추정),
    ERATE 기본 1.5e8 로 300 사이클 안에 거기까지 당깁니다.  재료 시험 속도가 아니라
    예제를 짧게 돌리려는 값입니다.
  - 핵생성 루프 수 상한 NUC_MAX(기본 20).  루프가 늘면 사이클이 느려지기 때문.
  - run.sh 가 IMPROVED=0(원래 방식)을 기본으로 줍니다.  개선판은 SDV14(핵생성 금지 요소)가
    컷 4a = 1600 b 안 전부라 이 상자에선 핵생성이 안 일어납니다.

    (12/08/2026, junho)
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
from eig_fem_dis.simulate.sim_eig_fem_dis import Nucleation     # noqa: E402

SHARED_DATA = os.environ.get('SHARED_DATA', 'one_pinned_dislocation.data')
N_STEP = int(os.environ.get('N_STEP', '500'))
ERATE = float(os.environ.get('ERATE', '1.5e8'))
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

# ---- (12/08/2026) 핵생성 ----------------------------------------------------------------------------
NUC_DT = float(os.environ.get('NUC_DT', '2e-12'))     # P = NUC_DT * v0 * exp(-Q/kT); ParaDiS 는 DD dt(deltaTT)
NUC_MAX = int(os.environ.get('NUC_MAX', '20'))        # 핵생성 루프 수 상한 (0 이면 무제한)
NUC_SEED = int(os.environ.get('NUC_SEED', '8917346'))  # SCF 와 kMC 난수 시드 (같으면 같은 결과)
LOOP_R = float(os.environ.get('LOOP_R', '50'))        # 핵생성 루프 반지름 (b), ParaDiS LoopRadius 기본값
TEMP_K = float(os.environ.get('TEMP_K', '298.15'))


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
                                       mobility_bulk=mobility_bulk)
    # ParaDiS' own forward-euler, ported: a flight-distance cap rather
    # than an error criterion.  See eig_fem_dis/timeint_rmax.py for what
    # the two other integrators did on this case.
    timeint = TimeIntegration_rmax(state=state, dt=DT, rmax=RMAX,
                                   maxdt=2.0e-12)
    topology = Topology(split_mode='MaxDiss', state=state,
                        force=calforce_bulk, mobility=mobility_bulk)
    surface_topology = Surface_Topology(state=state, force=calforce,
                                        mobility=mobility)

    nucleation = Nucleation(workdir=os.path.dirname(os.path.abspath(__file__)),
                            dir_femstress='', stress_filename='SurfaceStress',
                            material_type=Nucleation.MAT_TYPE_FCC,
                            temperature_K=TEMP_K, dt=NUC_DT, rng_seed=NUC_SEED)
    state['loopR'] = LOOP_R
    print('    + nucleation ON: dt %.1e s, T %.1f K, loop R %.0f b, cap %s loops, seed %d'
          % (NUC_DT, TEMP_K, LOOP_R, NUC_MAX or 'no', NUC_SEED))

    sim = SimulationDriver(
        calforce=calforce, mobility=mobility, timeint=timeint,
        topology=topology, collision=collision, remesh=remesh,
        vis=VisualizeNetwork(), remote_stress=remote_stress,
        surface_topology=surface_topology,
        nucleation=nucleation, max_nuc_events=(NUC_MAX or None),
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
        stress_scale=1.0e6, snapshot_dir="sample_run", interp=STRESS_INTERP)
    state["_prod_protocol"].init_flags()

    run_abaqus(state)
    main()

    os.makedirs('output', exist_ok=True)
    net.write_json('output/final_network.json')
    print('Total computing time is %e [sec]\n' % (time.time() - t0))
