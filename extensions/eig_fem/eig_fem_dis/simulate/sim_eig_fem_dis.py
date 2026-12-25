"""@package docstring
SimulationDriver: class for simulating dislocation network with boundary value problem (BVP)

Provide simulation functions based on other utlitity classes
"""
import sys, os
import subprocess
pydis_paths = ['../../../../python', '../../../../lib', '../../../../core/pydis/python']
[sys.path.append(os.path.abspath(path)) for path in pydis_paths if not path in sys.path]

import numpy as np
import pickle
import random
import shutil
import time
from pydis.disnet import DisNet
from pydis.calforce.calforce_disnet import CalForce
from pydis.mobility.mobility_disnet import MobilityLaw
from pydis.simulate.sim_disnet import SimulateNetwork
from pydis.timeint.timeint_disnet import TimeIntegration
from pydis.visualize.vis_disnet import VisualizeNetwork
from framework.disnet_manager import DisNetManager
from pydis.util.plastic_strain import (segment_positions, old_positions_for,
                                       swept_area_vector)
from eig_fem_dis import topo_slip as _topo
from eig_fem_dis import rn_check_py as _rnpy

try:
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d import Axes3D
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
except ImportError:
    print('-----------------------------------------')
    print(' cannot import matplotlib or mpl_toolkits')
    print('-----------------------------------------')

class SimulationDriver(SimulateNetwork):
    """SimulationDriver: class for simulating dislocation network with boundary value problem (BVP)
           extends SimulateNetwork from PyDiS
    """
# (08/14/2025, kyeongmi) Add arguments remote_stress, remote_force
    def __init__(self, state: dict,
                 remote_stress=None, remote_force=None,
                 surface_mobility=None, surface_topology=None,
                 nucleation=None,
                 max_nuc_events=None,
                 surface_pin=False,
                 fem_node_feedback=True,
                 erate=None,
                 specimen_length=None,
                 load_type=2,
                 prod_protocol=None,
                 n_dd=None,
                 **kwargs) -> None:
        super().__init__(state, **kwargs)

        self.remote_stress = remote_stress
        self.remote_force = remote_force
        self.surface_mobility = surface_mobility
        self.surface_topology = surface_topology
        self.nucleation = nucleation
        # (11/18/2026, junho) Stop nucleating after this many loops.  None is
        # unlimited, which is what a production run wants; a validation run
        # sets 1 so the plastic strain of a single loop can be read on its own.
        self.max_nuc_events = max_nuc_events
        self.nuc_events = 0
        # (11/18/2026, junho) Pin every node that reaches the free surface,
        # instead of modelling a coating.  Off by default; see apply_rn_check.
        self.surface_pin = surface_pin
        # (11/18/2026, junho) Take rn_check back from the FEM.  On is the only
        # correct setting for a real run; off is for showing what it does.
        self.fem_node_feedback = fem_node_feedback
        # (11/18/2026, junho) Constant strain rate, the way production
        # loads a deck.  erate is 1/s and specimen_length is in b;
        # together they set how far the loaded face moves each cycle.
        # See ProdProtocol.write_FEM_deltaU, and note the factor of
        # 0.01 VUAMP applies.  Leaving erate None keeps the file at
        # zero, which is what every run so far has used.
        self.erate = erate
        self.specimen_length = specimen_length
        self.load_type = load_type
        # (11/17/2026, junho) Set this to drive the *production* ParaDiS VUMAT
        # (eig_fem_dis.prod_protocol.ProdProtocol).  None keeps the
        # original ABAQUS_pause/running flag path untouched.
        self.prod_protocol = prod_protocol
        # (12/16/2026, junho) keep every topological move as a row, so its slip reaches the FEM; see
        # eig_fem_dis/topo_slip.py (what Data_segs.txt holds, and why the dyads carry area / (L |dc|)).
        self._seg_snap = None
        self._nuc_tags = set()
        state["plast_acc"] = _topo.SweepRecorder()
        # (12/17/2026, junho) N_DD of ParaDiS DDM: DD steps per ABAQUS window, default 1 (argument, or the
        # environment variable N_DD).  The first window is always one step, as DDM_Linux_v1.m: no FEM stress yet.
        # Inside a window the FEM stress FIELD is frozen but read again where the segments are now; the slip of
        # every step is kept as rows and the load as time, and both go to ABAQUS at the window's last step.
        # max_step counts DD steps.
        # 'auto' is ParaDiS's rule, N_DD = round(L_elem / (2 rmax)): no node goes further than L_elem / 2 in a window.
        # There EffSlip = 2 L_elem is the width the slip is spread over, so L_elem / 2 = width / 4; with the improved
        # kernel that width is a, not the cut 4a that EffSlip holds.
        n_dd = os.environ.get('N_DD', '1') if n_dd is None else n_dd
        if str(n_dd).lower() == 'auto':
            width, rmax = float(state['EffSlip']), float(state['rmax'])
            ratio = float(os.environ.get('DDM_KERNEL_RATIO', '0') or 0)
            width = width/ratio if ratio > 0 else width
            n_dd = int(width/(4.0*rmax) + 0.5)
            print("    + N_DD = auto: width %.0f b / (4 x rmax %.0f b) -> %d" % (width, rmax, max(1, n_dd)))
        self.n_dd = max(1, int(n_dd))
        self._win_rows = []
        self._win_dt = 0.0
        self._win_nuc = False
        self._elem_stress = {}
        if self.n_dd > 1:
            print("    + N_DD = %d DD steps per ABAQUS window" % self.n_dd)
        # (12/18/2026, junho) resume (Abaqus/Standard + UMAT_DDM_standard.for only): see _resume_save, _resume_load.
        # _n_turn counts the turns ABAQUS has handed over; turn n (n >= 2) means window n-1 is finished.
        self._n_turn = 0
        self.resume_dir = os.environ.get('DDM_RESUME_DIR', 'resume')
        # (12/18/2026, junho) Explicit resume (VUMAT + abaqus recover): the DD state of the last DDM_VX_RING windows,
        # see _vx_save.  0 = off.
        self.vx_ring = int(os.environ.get('DDM_VX_RING', '0') or 0)

        # Launch abaqus
        # or put at the beginning of test case

    def window_first(self, istep):
        """does this DD step open an ABAQUS window"""
        return self.n_dd == 1 or istep == 0 or (istep - 1) % self.n_dd == 0

    def window_last(self, istep):
        """does this DD step close it"""
        return (self.n_dd == 1 or istep % self.n_dd == 0 or istep == self.max_step - 1)

    def step_begin(self, DM: DisNetManager, state: dict):
        """step_begin: invoked at the begining of each time step
           (08/14/2025, kyeongmi) skip the first step and call FEMRemoteStress,
                                  which gets eigenstrain field from OpenDiS and
                                  runs ABAQUS to calculate stress field. 
        """
        print("------step_begin-------")
        if self.prod_protocol is not None:
            # Production VUMAT path: Data_segs.txt and rn_matrix.txt were written
            # and the turn handed over at the end of the previous step, so here we
            # only wait for ABAQUS and turn its ELEMENT stress into the SEGMENT
            # stress that calforce reads.
            istep = state['istep']
            # (12/17/2026, junho) ABAQUS hands over once at its very first increment, before it has computed
            # anything, and waits for the first Data_segs.txt.  Take that turn here, as DDM_Linux_v0.m does
            # before its loop.  Without it step 1 took this hand-over for "window 1 is finished": it ran
            # without stress and overwrote Data_segs.txt, so ABAQUS never read the slip (and load) of step 0.
            if istep == 0:
                if not self.prod_protocol.wait_for_dd_turn():
                    raise RuntimeError("prod_protocol: ABAQUS never asked for the first step")
                self._n_turn += 1
                self.prod_protocol.clear_outputs()
            if not self.window_first(istep):
                # (12/17) inside a window: the same field, at the midpoints of the segments as they are now
                pp = self.prod_protocol
                pp.write_FEMSTRESS(DM, self._elem_stress, link=pp.link_from_mesh(DM))
                if getattr(pp, 'read_mobflag', False):
                    self.assign_mobflags(DM, state)
                return
            if istep > 0:
                pp = self.prod_protocol
                if not pp.wait_for_dd_turn():
                    raise RuntimeError("prod_protocol: ABAQUS did not hand back")
                self._n_turn += 1
                # (12/18) the UMAT has just saved this window's state: keep ours with it, before anything is read
                self._resume_save(DM, state)
                self._elem_stress = pp.read_element_stress()
                pp.write_FEMSTRESS(DM, self._elem_stress)
                pp.write_SurfaceStress()
                # (11/18/2026, junho) and take back what the FEM says about the nodes
                self.apply_rn_check(DM, state)
                # (11/18/2026, junho) and then throw away what has left
                self.surface_cleanup(DM, state)
                # (12/14/2026, junho) shearable precipitates: mobility flag onto the nodes
                if getattr(pp, 'read_mobflag', False):
                    self.assign_mobflags(DM, state)
            return
        if self.remote_stress != None:
            istep = state['istep']
            if istep == 0: # skip the first step
                pass
            else: # starting from second step
            # should call FEMRemotStress(DM, state)
            # export eig strain increment (from previous step)
            # remove ABAQUS_pause.flag
            # call function in the remote_stress module
                self.calforce.FEMRemoteStress(DM, state)
                
        pass
    def assign_mobflags(self, DM: DisNetManager, state: dict):
        """Put the precipitate mobility flag (element PROPS(4), per segment) on the nodes.

        Port of Kyeongmi Yeon's FEM_DD_Update_Node_Variables (ParadisStep.cc, her "#if 1" flag branch), the
        order kept as it is:
          1. every node starts at 0
          2. for each FEMSTRESS row, in order, BOTH end nodes take the segment's flag -- a node on two
             segments in different elements keeps the LAST one (order dependent, as hers)
          3. in node order, a surface node (constraint 6) or a node still at 0 takes the mean of its
             neighbours' values, updated in place, so later nodes see earlier results (as hers)
        The result goes to state["node_mobflag"]; eig_fem_dis.MobilityLaw reads it.  (12/14/2026, junho)
        """
        pp = self.prod_protocol
        G = DM.get_disnet(DisNet)
        tags = [tuple(t) for t in G.all_nodes_tags()]
        flag = {t: 0.0 for t in tags}
        for (t1, t2), v in pp.seg_mobflag:
            if t1 in flag:
                flag[t1] = v
            if t2 in flag:
                flag[t2] = v
        for t in tags:
            node = G.nodes(t)
            if int(node.constraint) == 6 or flag[t] == 0:
                nbrs = [tuple(n) for n in G.neighbors_tags(t)]
                flag[t] = (sum(flag.get(n, 0.0) for n in nbrs) / len(nbrs)) if nbrs else 0.0
        state["node_mobflag"] = flag
        on = [t for t in tags if abs(flag[t]) > 0.99]
        xs = [float(G.nodes(t).R[0]) for t in on]
        print("[MOB] %d segment flag(s) read, %d of %d node(s) flagged (> 0.99)%s"
              % (len(pp.seg_mobflag), len(on), len(tags),
                 (", flagged x in [%.1f, %.1f]" % (min(xs), max(xs))) if xs else ""))

    def apply_rn_check(self, DM: DisNetManager, state: dict):
        """Take back what the FEM says about each node.

        This is the other half of the handshake: write_rn_matrix sends the
        nodes out, the VUMAT looks for each one in the mesh, and rn_check
        comes back.  Four things follow from it, and they are the four the
        MATLAB driver does
        (generate_postprocessing_data12_cleanup_vec.m:206-221):

          free node the FEM could not place      -> it left the body: flag 6
          free node the FEM placed, echoing 7    -> inside a second phase: pin it
          surface node with a projection point   -> move it onto the surface
          pinned node the FEM could not place    -> flag 6

        Nothing is deleted here, in either code.  A node that leaves the
        body becomes a surface node and the surface topology deals with it.

        The projection moves a node without that move sweeping any area.
        That is deliberate and it is what MATLAB does too: the projected
        position is what restart.data hands ParaDiS, so it is the start of
        the next step, not the end of this one.  Here the same holds
        because save_old_nodes runs later, in step_integrate.

        (11/18/2026, junho)
        """
        pp = self.prod_protocol
        if pp is None:
            return
        if not self.fem_node_feedback:
            pp.read_rn_check()          # still empty it, or it grows without bound
            print("[RN] fem_node_feedback is off; the FEM is not listened to")
            return

        seen = pp.read_rn_check()          # the kernel's rows: read (and emptied) always; kept only for the kernels below
        seen = self._rn_python(pp, seen, state)
        G = DM.get_disnet(DisNet)
        tags = np.asarray(DM.export_data()['nodes']['tags'], dtype=int)
        if not seen:
            print("[RN] rn_check is empty - the FEM said nothing about %d nodes"
                  % len(tags))
            return

        FREE, SURF, PIN = 0, 6, 7
        left = pinned = projected = unpinned = 0
        for i, tag in enumerate(tags):
            node = G.nodes(tuple(tag))
            flag = int(node.constraint)
            hit = seen.get(i)

            if flag == FREE:
                # A free node keeps its flag only if the FEM placed it AND
                # echoed 0 back.  Anything else means it is on, or past, a
                # boundary of some kind.
                if hit is not None and hit[0] == FREE:
                    pass
                elif hit is not None and hit[0] == PIN:
                    node.constraint = PIN
                    pinned += 1
                else:
                    node.constraint = SURF
                    left += 1
            elif flag == SURF:
                if hit is not None and np.any(np.abs(hit[1]) > 0.0):
                    node.R = np.asarray(hit[1], dtype=float).copy()
                    projected += 1
            elif flag == PIN:
                if hit is None:
                    node.constraint = SURF
                    unpinned += 1

        if self.surface_pin:
            # (2026-09-11) Pin at the free surface instead of building
            # coating elements, as the MATLAB driver does at
            # generate_postprocessing_data12_cleanup_vec.m:228-240.  flag 7
            # is the same value the dualPhase VUMAT gave nodes inside the
            # coating, so everything downstream is unchanged.
            n = sum(1 for t in tags
                    if int(G.nodes(tuple(t)).constraint) == SURF)
            for t in tags:
                nd = G.nodes(tuple(t))
                if int(nd.constraint) == SURF:
                    nd.constraint = PIN
            print("[RN] surface_pin: flag 6 -> flag 7 on %d nodes" % n)

        print("[RN] %d nodes: %d left the body, %d pinned by the FEM, "
              "%d projected onto the surface, %d unpinned"
              % (len(tags), left, pinned, projected, unpinned))

    def _rn_python(self, pp, kernel_rows, state):
        """rn_check worked out here (rn_check_py.py), from the files the kernel read in this exchange
        (rn_matrix.txt, Data_segs.txt) and the mesh it reads (OriginalCoordNodes.txt).  The kernel's rules, except
        rule 4: a one-arm surface node outside the mesh is put where its arm really leaves the mesh (whole mesh, true
        C3D8 shapes) instead of on a face plane of the neighbour's element, and with no 80 b minimum -- an arm left
        shorter than minseg is merged by remesh at the next step.

        The dualPhase kernel keeps its own rows for now: the Python side does not know which elements are the second
        phase (flag 7).  The damage kernels write the elements they deleted (Deleted_elements0001.txt); those are
        left out of the element search, the inside test and the surface (RnCheck.set_deleted).  (12/23/2026)

        Surface nodes glide on the surface (mobility_with_surface), so a surface node found inside the mesh, or one
        with several arms, is put on the nearest surface point instead of back where the step began.  (12/23/2026)

        Checked in a copy (~/rncheck_1222): the kernel's rules reproduced row for row in 1277 exchanges of three
        runs (03 Standard / Explicit, 01 Standard), stress-strain byte-identical with the runs before; with this rule
        the nodes left outside the mesh, summed over a run, went 314 -> 5, 110 -> 2, 1818 -> 4.  (12/22/2026, junho)
        """
        name = os.path.basename(str(state.get('umatname', '')))
        dfile = pp._p('Deleted_elements0001.txt')
        # (12/23) the damage kernels write their deleted elements; the dualPhase kernel (flag 7) keeps its own rows
        if 'dualPhase' in name:
            if not getattr(self, '_rn_kernel_said', False):
                print('[RN] %s: rn_check rows from the kernel (deleted / second-phase elements are not known here)' % name)
                self._rn_kernel_said = True
            return kernel_rows
        if getattr(self, '_rnpy', None) is None:
            self._rnpy = _rnpy.RnCheck(pp._p(''), min_arm_new=0.0, glide=True)
        if os.path.exists(dfile):
            # one element number per line: the UMAT writes them all, the VUMAT block by block (appended) -> emptied here
            with open(dfile) as f:
                dead = np.unique(np.array([int(x) for x in f.read().split()], dtype=int))
            open(dfile, 'w').close()
            if self._rnpy.set_deleted(dead):
                print('[RN] %d deleted element(s): left out of rn_check and of the surface' % len(dead))
            state['ddm_deleted'] = tuple(int(x) for x in np.sort(dead))
        rows, why = self._rnpy.rows(pp._p('rn_matrix.txt'), pp._p('Data_segs.txt'))
        cnt = {}
        for w in why.values():
            cnt[w] = cnt.get(w, 0) + 1
        print('[RN] rn_check (python): ' + ' '.join('%s=%d' % kv for kv in sorted(cnt.items())))
        return rows

    def surface_cleanup(self, DM: DisNetManager, state: dict):
        """Throw away what has left the body, as the MATLAB driver does.

        apply_rn_check only decides which nodes are surface nodes.  What
        happens to them is a second block in the same MATLAB function,
        generate_postprocessing_data12_cleanup_vec.m:341-470, and it is
        where things actually get deleted.  Six rules, in this order:

          1  a two-armed node whose BOTH neighbours are surface nodes
             becomes a surface node too (the flag walks along a chain)
          2  a segment with surface nodes at BOTH ends is deleted
             -- "is outside of the domain: deleted"
          3  a segment whose midpoint is in no element at all, with one
             arm or fewer at each end, is deleted as debris
          4  a surface node with a single arm whose midpoint is outside
             is moved to that midpoint
          5  a node with more than six arms, and its neighbours, are pinned
          6  a node left with no arms is deleted

        Rule 3 needs to know which element holds each segment midpoint.
        That is not searched for geometrically: the VUMAT writes the pair
        it used into Output_link%04d.txt and MATLAB looks it up there
        (:298-336).  read_link_table already reads that file.

        Rule 1 reads flags while it sets them, so its result depends on
        the order segments come in -- that is true of the MATLAB too, and
        the order is kept rather than "improved" to a fixed point, which
        would flag whole chains the MATLAB would not.

        (11/18/2026, junho)
        """
        pp = self.prod_protocol
        if pp is None or not self.fem_node_feedback:
            return

        SURF, PIN = 6, 7
        G = DM.get_disnet(DisNet)
        # the assignment write_FEMSTRESS already made this exchange, not a
        # second read of a file it has emptied (see patch_share_assign.py)
        tbl = pp.seg_element

        # tag -> rn_matrix row, the numbering write_rn_matrix sent out.  The
        # network has not changed since, so the rows still line up.
        rows = {tuple(t): i for i, t in
                enumerate(np.asarray(DM.export_data()['nodes']['tags'], int))}

        def element_of(t1, t2):
            a, b = rows.get(t1), rows.get(t2)
            if a is None or b is None:
                return 0
            e = tbl.get((a, b))
            if e is None:
                e = tbl.get((b, a), 0)
            return int(e)

        def flag(t):
            return int(G.nodes(t).constraint)

        def segs():
            return [(tuple(a), tuple(b))
                    for (a, b), _ in G.all_segments_mapping()]

        n_flag = n_out = n_debris = n_moved = n_pin = n_node = 0

        # 1 -------------------------------------------------- flag walks on
        if state.get('istep', 0) > 2:
            for t1, t2 in segs():
                for a, b in ((t1, t2), (t2, t1)):
                    if flag(a) == SURF and flag(b) != SURF \
                            and G.out_degree(b) == 2:
                        if all(flag(tuple(n)) == SURF
                               for n in G.neighbors_tags(b)):
                            G.nodes(b).constraint = SURF
                            n_flag += 1

        # 2 ------------------------------- both ends outside: drop the arm
        for t1, t2 in segs():
            if flag(t1) == SURF and flag(t2) == SURF:
                G._remove_edge(t1, t2)
                n_out += 1

        # 3 ------------------------------------------ debris on the surface
        for t1, t2 in segs():
            if element_of(t1, t2) == 0 \
                    and G.out_degree(t1) <= 1 and G.out_degree(t2) <= 1:
                G._remove_edge(t1, t2)
                n_debris += 1

        # 4 ---------------------- a lone surface node follows its arm inward
        for t1, t2 in segs():
            if element_of(t1, t2) != 0:
                continue
            for a, b in ((t1, t2), (t2, t1)):
                if flag(a) == SURF and G.out_degree(a) == 1:
                    G.nodes(a).R = 0.5 * (np.asarray(G.nodes(a).R, float)
                                          + np.asarray(G.nodes(b).R, float))
                    n_moved += 1

        # 5 ------------------------------------------- too many arms: pin it
        for t in list(G.all_nodes_tags()):
            if G.out_degree(t) > 6:
                G.nodes(t).constraint = PIN
                for nb in G.neighbors_tags(t):
                    G.nodes(tuple(nb)).constraint = PIN
                n_pin += 1

        # 6 --------------------------------------------- nothing left to do
        for t in list(G.all_nodes_tags()):
            if G.out_degree(t) == 0:
                G._remove_node(t)
                n_node += 1

        if n_flag or n_out or n_debris or n_moved or n_pin or n_node:
            print("[CLEAN] flag walked %d, outside %d, debris %d, "
                  "moved %d, pinned %d, nodes dropped %d"
                  % (n_flag, n_out, n_debris, n_moved, n_pin, n_node))

    def step_nucleate(self, DM: DisNetManager, state: dict):
        """
        3 Def is called here 
        1) make_nuc_sites 
        2) compute_nucleation
        3) loopgenerate

        """
        # 0) nucleation import
        nu = self.nucleation
        if nu is None:
            print("[NUC] no nucleator attached; skip")
            return

        # (12/17) as ParaDiS, every DD step draws from the window's surface stress; but once a loop is born that
        # stress, and the block around dislocations, no longer hold, so the rest of the window does not nucleate.
        if self.window_first(state.get('istep', 0)):
            self._win_nuc = False
        if self._win_nuc:
            print("[NUC] a loop was born in this ABAQUS window; skip until the stress is updated")
            return
        if (self.max_nuc_events is not None
                and self.nuc_events >= self.max_nuc_events):
            print("[NUC] %d loop(s) nucleated, cap is %d; skip"
                  % (self.nuc_events, self.max_nuc_events))
            return

        # (11/17/2026, junho) nothing has run on the FEM side yet on the first
        # step, so there is no stress to decide nucleation from.  Skip rather
        # than fail - production has the same gap on its first cycle.
        import os as _os
        _sf = _os.path.join(getattr(nu, "workdir", "."),
                            getattr(nu, "dir_femstress", "") or "",
                            getattr(nu, "stress_filename", "SurfaceStress"))
        if not _os.path.exists(_sf):
            print("[NUC] no %s yet (first step); skip"
                  % _os.path.basename(_sf))
            return

        # 1) call make_nuc_sites
        nu.make_nuc_sites()
        N = 0 if nu.ids is None else nu.ids.size
        # Check whether SurfaceStress is loaded or not 
        print(f"[NUC] sites loaded: N={N}") 

        # 2) call compute_nucleation
        nu.compute_nucleation(time_now=state.get("time", 0.0))
        totalR = 0.0 if nu.R is None or nu.R.size == 0 else float(nu.R[-1])
        maxP   = 0.0 if nu.P is None or nu.P.size == 0 else float(nu.P.max())
        maxRSS = 0.0 if nu.RSSmax is None or nu.RSSmax.size == 0 else float(np.max(np.abs(nu.RSSmax)))
        print(f"[NUC] totals: totalR={totalR:.3e}, maxP={maxP:.3e}, max|RSS|={maxRSS:.3e} Pa" )

        # 3) call compute_nucleation
        sel = np.where(nu.F == 1)[0]  
        if sel.size == 0:
            print("[NUC] no sites flagged by KMC; skip")
            return

        # 4) call loopgenerate
        for k in sel:
            # (11/17/2026, junho) Give the new loop nodes an old position.
            # save_old_nodes already ran in step_integrate, so a node born here
            # has no start-of-step position.  ParaDiS puts it at the centre of
            # the loop (src/LoopGenerate_FCC.cc:131-133), which makes the
            # per-segment swept triangles add up to the area of the loop: a
            # freshly nucleated loop contributes its own area to the plastic
            # strain of that step, once.
            G = DM.get_disnet(DisNet)
            before = set(tuple(t) for t in G.all_nodes_tags())

            nu.loopgenerate(DM, site_index=int(k), state=state)
            self.nuc_events += 1
            self._win_nuc = True

            G = DM.get_disnet(DisNet)
            fresh = [t for t in (tuple(x) for x in G.all_nodes_tags())
                     if t not in before]
            oldpos = state.get('oldpos_dict')
            if oldpos is None:
                print("[NUC] no oldpos_dict - skipping the old position")
            elif fresh:
                c = np.array([float(nu.x[k]), float(nu.y[k]), float(nu.z[k])])
                for t in fresh:
                    oldpos[t] = c.copy()
                self._nuc_tags.update(fresh)
                print("[NUC] %d new nodes: old position set to the loop centre %s"
                      % (len(fresh), np.array2string(c, precision=1)))
        

    def step_integrate(self, DM: DisNetManager, state: dict):
        """step_integrate: invoked for time-integration at each time step
        """
        # (11/17/2026, junho) uncommented save_old_nodes / plastic_strain
        self.save_old_nodes(DM, state)

        print("------step_integrate-------")
        state = self.calforce.NodeForce(DM, state)
        state = self.mobility.Mobility(DM, state)
        state = self.timeint.Update(DM, state)
        self.plastic_strain(DM, state)
        self._seg_snap = _topo.snapshot(DM, state['oldpos_dict'])
        self._nuc_tags = set()
        # calculate eigstrain field
        # call function in the remote_stress module

    def step_topological_operations(self, DM: DisNetManager, state: dict):
        """step_topological_operations: invoked for handling topological events at each time step
        """
        print("------step_topological_operations-------")
        if self.cross_slip is not None:
            self.cross_slip.Handle(DM, state)

        # The order of topology vs collision is opposite to ExaDiS
        if self.topology is not None:
            self.topology.Handle(DM, state)

        #ToDo: may need to write a combined Topology class for both bulk and surface nodes
        if self.surface_topology is not None:
            self.surface_topology.Handle(DM, state)

        if self.collision is not None:
            self.collision.HandleCol(DM, state)

        if self.remesh is not None:
            self.remesh.Remesh(DM, state)

    # (2025/08/07, Ill Ryu)
    # For data communication, we need to keep the same dislocation network in plastic strain and rn_links
    # It requires to write a files(Dis_Segs) after topology operations.
    # We are waiting for the update which could export old_position of nodes.
    def write_Dis_Segs(self, DM: DisNetManager, filename_Dis_Segs: str,
                       state: dict = None, keep_only: bool = False):
        """Write the segments in the format the VUMAT reads
        (VUMAT_DDM_multiple_DDcycle.for:1826-1829).

          line 1 : n_segment  n_segment_final  t_step  EffSlip
          rows   : id1 id2 | r1_old(3) r2_old(3) | r1_new(3) r2_new(3) | dyad(9)

        dyad = outer(nhat, b) x area / (length x travel), nhat the unit
        normal of the swept quadrilateral, so that the FEM side's dyad x
        length x travel is the swept area (12/16/2026; ParaDiS
        src/WriteArms.cc writes outer(nhat, b) alone).

        (11/17/2026, junho) old positions come from save_old_nodes.
        """
        cell = DM.cell
        data = DM.export_data()
        tags1, tags2, r1, r2, burgers = segment_positions(data)
        Nseg = len(burgers)

        oldpos = None if state is None else state.get('oldpos_dict')
        if oldpos is None:
            raise ValueError("write_Dis_Segs: no state['oldpos_dict'] - "
                             "is step_integrate calling save_old_nodes?")

        # (11/17/2026, junho) a node made by topology after save_old_nodes has
        # no start-of-step position; it swept nothing, so old = current.
        # Count them out loud - this is an approximation, not a detail.
        def _old_or_current(tags, now):
            out = np.empty((len(tags), 3), dtype=float)
            missing = 0
            for i, t in enumerate(tags):
                key = tuple(t)
                if key in oldpos:
                    out[i] = oldpos[key]
                else:
                    out[i] = now[i]
                    missing += 1
            return out, missing

        r1_old, m1 = _old_or_current(tags1, r1)
        r2_old, m2 = _old_or_current(tags2, r2)
        if m1 + m2:
            print("write_Dis_Segs: %d node slots had no start-of-step position "
                  "(created by topology after save_old_nodes); "
                  "treated as not having swept" % (m1 + m2))

        # same minimum-image order as segment_dyads
        r2 = np.asarray(cell.closest_image(Rref=r1, R=r2))
        r3 = np.asarray(cell.closest_image(Rref=r1, R=r1_old))
        r4 = np.asarray(cell.closest_image(Rref=r3, R=r2_old))

        Sn = swept_area_vector(r1, r2, r3, r4)
        nrm = np.linalg.norm(Sn, axis=1, keepdims=True)
        dyad = _topo.area_dyad(r1, r2, r3, r4, burgers)

        # (12/01/2026, junho) optional act-volume renormalisation, so a
        # smearing cylinder clipped by a free surface still deposits its
        # full Burgers content.  See eig_fem_dis/volnorm.py.  Off unless
        # the driver put a VolNorm in state["_volnorm"].
        _vn = None if state is None else state.get("_volnorm")
        if _vn is not None:
            dyad, _vn_info = _vn.rescale(
                dyad, r1, r2, r3, r4, float(state.get("EffSlip", 0.0)))
            print("volnorm: " + _vn_info)

        # (12/16/2026, junho) when topology did something: rows in front carry the step's slip, this block
        # then none (positions kept, rn_check needs them).  None = topology did nothing.
        extra = None
        if self._seg_snap is not None:
            extra = _topo.extra_rows(self._seg_snap, state["plast_acc"],
                                     (tags1, tags2, r1, r2, r3, r4, burgers), self._nuc_tags)
        if extra is not None:
            e1, e2, e3, e4, edyad, einfo = extra
            if _vn is not None:
                edyad, _vn_info = _vn.rescale(
                    edyad, e1, e2, e3, e4, float(state.get("EffSlip", 0.0)))
            dyad = np.zeros_like(dyad)
            print(einfo)
        # (12/17/2026, junho) only the area swept inside the specimen is slip of the specimen: a node can pass the
        # surface within a step, and that part used to be put into the elements inside as well.  inside_mesh.py
        pp = getattr(self, 'prod_protocol', None)
        if pp is not None:
            q = (r1, r2, r3, r4, dyad) if extra is None else (e1, e2, e3, e4, edyad)
            f = pp.inside_mesh().fraction(*q[:4])
            if (f < 1.0).any():
                A = np.linalg.norm(swept_area_vector(*q[:4]), axis=1)
                print("inside_mesh: %d of %d rows leave the specimen; %.2f %% of the swept area is outside, not sent"
                      % ((f < 1.0).sum(), len(f), 100.0*(A*(1.0 - f)).sum()/max(A.sum(), 1e-300)))
                if extra is None:
                    dyad = dyad * f[:, None, None]
                else:
                    edyad = edyad * f[:, None, None]

        if keep_only:
            # (12/17) N_DD: not the window's last step.  Keep this step's slip as rows; nothing is written.
            m = (e1, e2, e3, e4, edyad) if extra is not None else (r1, r2, r3, r4, dyad)
            k = np.abs(m[4]).max(axis=(1, 2)) > 0.0
            self._win_rows.append(tuple(np.array(x[k]) for x in m))
            return
        if self._win_rows:
            m = self._win_rows + ([(e1, e2, e3, e4, edyad)] if extra is not None else [])
            e1, e2, e3, e4, edyad = (np.concatenate([x[i] for x in m]) for i in range(5))
            print("N_DD: %d rows from %d earlier steps of this window" % (
                sum(len(x[0]) for x in self._win_rows), len(self._win_rows)))
            extra = True
        n_extra = 0 if extra is None else len(e1)

        n_moved = int((nrm > 0.0).sum())
        print("write_Dis_Segs: %d segments, %d swept a non-zero area"
              % (Nseg, n_moved))

        # The FEM time window this sweep is spread over, not the DD
        # timestep: see the module docstring of patch_tstep.py and
        # param.m's dt_FEM_each_step on the production side.
        t_step = float(state.get('dt_FEM_each_step',
                                 state.get('dt', 0.0)))
        eff_slip = float(state.get('EffSlip', 0.0))

        # Row positions in the node array, the same numbering
        # write_rn_matrix sends and write_FEMSTRESS looks up with.  Not the
        # tag: the VUMAT echoes whatever is written here into Output_link,
        # and a tag stops matching its row the moment topology hands out a
        # new one.
        nodeids = np.asarray(data['segs']['nodeids'], dtype=int).reshape(-1, 2)
        nid1, nid2 = nodeids[:, 0], nodeids[:, 1]

        with open(filename_Dis_Segs, "w") as file:
            # the final block is the network now; in front, topo_slip's rows and the window's earlier steps (N_DD)
            file.write("%d %d %.8e %.8e\n" % (n_extra + Nseg, Nseg, t_step, eff_slip))
            for i in range(n_extra):
                # ids are read and never used for these rows
                file.write("0 0 " + " ".join("%.6e" % v for v in np.concatenate(
                    (e3[i], e4[i], e1[i], e2[i], edyad[i].ravel()))) + "\n")
            for i in range(Nseg):
                vals = list(r3[i]) + list(r4[i]) + list(r1[i]) + list(r2[i]) \
                       + list(dyad[i].ravel())
                file.write("%d %d " % (nid1[i], nid2[i])
                           + " ".join("%.6e" % v for v in vals) + "\n")
        print("Dis_Segs file has been written")

    def read_Dis_Segs(self, filename_Dis_Segs: str):
        """read from 'Dis_Segs' file
        """
        # This is copied from disnet.py (get_segs_data_with_positions)
        data = np.loadtxt(filename_Dis_Segs, delimiter=' ', dtype=float)

        return data

    def change_surface_node_flag(self, DM: DisNetManager, state: dict):
        """ Change the flag of node outside the FEM domain
        """
        G = DM.get_disnet(DisNet)
        node1 = G.nodes((0,0))
        node1.constraint = 6 
        return state

    def step_write_files(self, DM: DisNetManager, state: dict):
        print("------step_write_files-------")
        self._win_dt += float(state.get('dt', 0.0))
        if self.prod_protocol is not None and not self.window_last(state['istep']):
            self.write_Dis_Segs(DM, None, state, keep_only=True)
            self.log_dEp(state)
            return
        if self.write_freq != None:
            istep = state['istep']
            if istep % self.write_freq == 0:
                DM.write_json(os.path.join(self.write_dir, f'disnet_{istep}.json'))
                if self.save_state:
                    with open(os.path.join(self.write_dir, f'state_{istep}.pickle'), 'wb') as file:
                        pickle.dump(state, file)
            # Here we call a new function to print out the data to Dis_Segs
            self.write_Dis_Segs(DM, os.path.join(self.write_dir,
                                f'Dis_Segs_{istep}'), state)
            # (11/17/2026, junho) Put the same thing where ABAQUS reads it: the
            # VUMAT reads Data_segs.txt in vexternaldb(StartIncrement) and takes
            # the eigenstrain out there.
            aba = state.get('foldername_ABAQUS', None)
            if aba:
                self.write_Dis_Segs(DM, os.path.join(aba, 'Data_segs.txt'), state)
                # (11/17/2026, junho) Production VUMAT also wants the node list, and
                # the turn is handed back by renaming the flag (MATLAB does the
                # same at DDM_Linux_v0.m:379).
                if self.prod_protocol is not None:
                    self.prod_protocol.write_rn_matrix(DM, state)
                    # (11/18/2026, junho) and how far to pull this cycle
                    if (self.erate is not None
                            and self.specimen_length is not None):
                        du = (float(self.erate)
                              * self._win_dt
                              * float(self.specimen_length))
                        self.prod_protocol.write_FEM_deltaU(
                            self.load_type, du)
                    # (12/18) Explicit resume: this window's DD state and inputs, before ABAQUS gets them
                    if self.vx_ring > 0:
                        self._vx_save(DM, state)
                    self.prod_protocol.release_to_abaqus()
            self._win_rows = []
            self._win_dt = 0.0

            self.log_dEp(state)

    # ------------------------------------------------------------------------------------------------ resume
    # (12/18/2026, junho) Resume for Abaqus/Standard (UMAT_DDM_standard.for), the OpenDiS side of ParaDiS'
    # static resume (DDM_Linux_v1_static.m, static_save).  The UMAT writes ABAQUS/umat_state.bin at the end of
    # every DDM_STD_SAVE-th window, before it hands the turn over.  When the turn comes here and that file is of
    # the window just finished, the DD side is exactly where it was when it released that window, so both halves
    # are put together in resume/:
    #     umat_state.bin                    the FE state (stress, strain, state variables, face displacement)
    #     Output_stress0001.txt ... FEM_Dt  what ABAQUS wrote for that window and this step is about to read
    #                                       (read and emptied, so they cannot be taken from the folder later)
    #     dd_state.pickle                   the network, the state dict and the driver's own counters, in ONE
    #                                       pickle so that objects shared between them stay shared
    #     commit.txt                        "window step", written last: its presence means the set is whole
    # staged in resume_new/ and swapped in, the old one kept as resume_prev/ until the new one is in place.
    # run_std.sh RESUME=1 puts the FE half back into ABAQUS/ and starts a new Abaqus job with DDM_STD_RESUME=1;
    # DDM_RESUME=1 makes run() load the DD half and start at the saved step.
    _RESUME_FILES = ('Output_stress', 'Surface_stress', 'Output_link', 'rn_check', 'FEM_Dt')
    # (12/24/2026) and that window's inputs from this side: apply_rn_check (Python rn_check, 12/22) reads rn_check
    # together with the rn_matrix.txt / Data_segs.txt it was made from, at the first step after the resume
    _RESUME_INPUTS = ('Data_segs.txt', 'rn_matrix.txt')
    # (12/24/2026) FE backend moose: the wrapper's own element strains of the same window (ddm_std_moose.f90)
    _RESUME_FE_EXTRA = ('moose_state.bin',)

    def _dd_dump(self, DM, state, window, istep):
        """everything the DD side needs to go on from step istep, in one dict (pickled in one go: shared objects stay shared)"""
        keep, skipped = {}, []
        for key, v in state.items():
            if key.startswith('_prod'):
                skipped.append(key)
                continue
            try:
                pickle.dumps(v)
                keep[key] = v
            except Exception:
                skipped.append(key)

        def attrs(obj):
            d = {}
            if obj is not None:
                for a, v in vars(obj).items():
                    try:
                        pickle.dumps(v)
                        d[a] = v
                    except Exception:
                        pass
            return d
        sim = {a: getattr(self, a) for a in ('nuc_events', '_seg_snap', '_nuc_tags', '_win_rows', '_win_dt',
                                              '_win_nuc', '_n_turn', 'results') if hasattr(self, a)}
        dd = {'window': window, 'istep': istep, 'G': DM.get_disnet(DisNet), 'state': keep, 'sim': sim,
              'timeint': attrs(self.timeint), 'nucleation': attrs(self.nucleation),
              'np_random': np.random.get_state(), 'py_random': random.getstate()}
        return dd, skipped

    # (12/18/2026, junho) Explicit resume.  ABAQUS/Explicit keeps its own state (restart files, *Restart with overlay) and
    # is continued with "abaqus ... recover" from its last restart point, which falls anywhere inside a window.  So the DD
    # side keeps the state it had when it handed over each of the last DDM_VX_RING windows, with that window's inputs
    # (Data_segs, rn_matrix, FEM_deltaU): resume_x/w_<window>/.  The resumed VUMAT (mk_vumat_resume_vx.py) finds the
    # window of its restart increment in ddm_exchange_log.txt, reads that window's inputs back, and writes the window
    # number to ABAQUS/vx_resume.txt; _resume_load then takes the DD state of the same window.
    def _vx_save(self, DM, state):
        pp = self.prod_protocol
        w, istep = int(self._n_turn), int(state['istep'])
        root = 'resume_x'
        os.makedirs(root, exist_ok=True)
        tmp, fin = os.path.join(root, 'w_tmp'), os.path.join(root, 'w_%06d' % w)
        shutil.rmtree(tmp, ignore_errors=True)
        os.makedirs(tmp)
        for name in ('Data_segs.txt', 'rn_matrix.txt', 'FEM_deltaU.txt'):
            shutil.copy2(pp._p(name), tmp)
        dd, _ = self._dd_dump(DM, state, w, istep + 1)       # the next step opens window w + 1
        dd['sim']['_win_rows'], dd['sim']['_win_dt'] = [], 0.0   # what step_write_files clears right after the hand-over
        with open(os.path.join(tmp, 'dd_state.pickle'), 'wb') as f:
            pickle.dump(dd, f, protocol=pickle.HIGHEST_PROTOCOL)
        shutil.rmtree(fin, ignore_errors=True)
        os.rename(tmp, fin)
        shutil.rmtree(os.path.join(root, 'w_%06d' % (w - self.vx_ring)), ignore_errors=True)

    def _resume_save(self, DM, state):
        pp = self.prod_protocol
        st = pp._p('umat_state.bin')
        try:
            with open(st, 'rb') as f:
                hd = np.frombuffer(f.read(16), dtype=np.int32)
        except OSError:
            return
        if len(hd) < 4 or int(hd[3]) != self._n_turn - 1:
            return
        k, istep = int(hd[3]), int(state['istep'])
        t0 = time.time()
        cur = self.resume_dir
        new, prev = cur + '_new', cur + '_prev'
        shutil.rmtree(new, ignore_errors=True)
        os.makedirs(new)
        shutil.copy2(st, new)
        for r in range(pp.num_cpus):
            for head in self._RESUME_FILES:
                p = pp._p('%s%04d.txt' % (head, r + 1))
                if os.path.exists(p):
                    shutil.copy2(p, new)
        for name in self._RESUME_INPUTS + self._RESUME_FE_EXTRA:
            if os.path.exists(pp._p(name)):
                shutil.copy2(pp._p(name), new)
        dd, skipped = self._dd_dump(DM, state, k, istep)
        with open(os.path.join(new, 'dd_state.pickle'), 'wb') as f:
            pickle.dump(dd, f, protocol=pickle.HIGHEST_PROTOCOL)
        with open(os.path.join(new, 'commit.txt'), 'w') as f:
            f.write('%d %d\n' % (k, istep))
        shutil.rmtree(prev, ignore_errors=True)
        if os.path.isdir(cur):
            os.rename(cur, prev)
        os.rename(new, cur)
        shutil.rmtree(prev, ignore_errors=True)
        if os.environ.get('DDM_RESUME_KEEP', '0') == '1':        # tests: every snapshot, not only the last
            shutil.copytree(cur, '%s_%06d' % (cur, k))
        print("[RESUME] saved window %d / step %d in %s/ (%.1f s)%s"
              % (k, istep, cur, time.time() - t0,
                 ('; not kept: ' + ' '.join(skipped)) if skipped else ''))

    def _resume_load(self, DM, state):
        if os.environ.get('DDM_VX_RESUME', '0') == '1':
            # Explicit: the window comes from the recovered VUMAT (its restart increment), see _vx_save
            f_k = self.prod_protocol._p('vx_resume.txt')
            t0 = time.time()
            while not os.path.exists(f_k):
                dead = self.prod_protocol._abaqus_died()
                if dead:
                    raise RuntimeError('resume: ABAQUS stopped before naming its window: %s' % dead)
                if time.time() - t0 > 3600:
                    raise RuntimeError('resume: no vx_resume.txt from the VUMAT after an hour')
                time.sleep(1.0)
            time.sleep(0.5)
            with open(f_k) as f:
                k = int(f.read().split()[0])
            cur = os.path.join('resume_x', 'w_%06d' % k)
            with open(os.path.join(cur, 'dd_state.pickle'), 'rb') as f:
                dd = pickle.load(f)
            istep = int(dd['istep'])
            if dd['window'] != k:
                raise RuntimeError('resume: %s holds window %d' % (cur, dd['window']))
        else:
            cur = self.resume_dir
            with open(os.path.join(cur, 'commit.txt')) as f:
                k, istep = (int(x) for x in f.read().split()[:2])
            with open(os.path.join(cur, 'dd_state.pickle'), 'rb') as f:
                dd = pickle.load(f)
            if dd['window'] != k or dd['istep'] != istep:
                raise RuntimeError('resume: commit.txt says window %d step %d, the pickle %d %d'
                                   % (k, istep, dd['window'], dd['istep']))
        DM.disnet_dict = {DisNet: dd['G']}
        DM._last_active_type = DisNet
        DM._active_type = None
        state.update(dd['state'])
        for a, v in dd['sim'].items():
            setattr(self, a, v)
        if self.timeint is not None:
            vars(self.timeint).update(dd['timeint'])
        if self.nucleation is not None:
            vars(self.nucleation).update(dd['nucleation'])
        np.random.set_state(dd['np_random'])
        random.setstate(dd['py_random'])
        # what this driver appends to, from the steps the dead run did after the snapshot
        p = os.path.join(self.write_dir or '.', 'dEp_pydis.csv')
        if os.path.exists(p):
            with open(p) as f:
                rows = f.readlines()
            kept = rows[:1] + [r for r in rows[1:] if int(r.split(',', 1)[0]) < istep]
            with open(p, 'w') as f:
                f.writelines(kept)
        G = DM.get_disnet(DisNet)
        print("[RESUME] loaded window %d / step %d from %s/: %d nodes, %d segments"
              % (k, istep, cur, G.num_nodes(), G.num_segments()))
        return istep

    def run(self, DM: DisNetManager, state: dict):
        """SimulateNetwork.run, but able to start at a saved step (DDM_RESUME=1)."""
        if os.environ.get('DDM_RESUME', '0') != '1':
            return super().run(DM, state)
        self.t0 = time.perf_counter()
        if self.write_freq is not None:
            os.makedirs(self.write_dir, exist_ok=True)
        istep = self._resume_load(DM, state)
        while self.iterate(istep, state):
            state['istep'] = istep
            self.step(DM, state)
            istep += 1
        if self.print_freq is not None:
            self.write_results()
        return state

    def log_dEp(self, state):
        # (11/17/2026, junho) For checking: keep the dEp that PyDiS worked out
        # itself.  Against the value computed by hand from Dis_Segs it gives
        # two independent paths to the same plastic strain.
        dep = state.get('dEp', None)
        if dep is not None:
            p = os.path.join(self.write_dir, 'dEp_pydis.csv')
            if not os.path.exists(p):
                with open(p, 'w') as f:
                    f.write('step,dEp_xx,dEp_yy,dEp_zz,dEp_yz,dEp_xz,dEp_xy\n')
            with open(p, 'a') as f:
                f.write('%d,' % state['istep']
                        + ','.join('%.10e' % v for v in np.asarray(dep).ravel())
                        + '\n')  # create with the step number

    #def my_function(self, DM: DisNetManager, state: dict):
    #    print("my_new_function is called")
    #    pass


    def step_end(self, DM: DisNetManager, state: dict):
        """(09/09/2025, kyeongmi) ABAQUS should be terminated at the end of the simulation.
        """
        foldername_ABAQUS = state.get("foldername_ABAQUS", None)
        jobname_head = state.get("jobname_head", None)
        ABAQUS_input_filename = state.get("ABAQUS_input_filename", None)
        num_cpus = state.get("num_cpus")
        ABAQUS_jobname = jobname_head + ABAQUS_input_filename
        istep = state.get("istep")
        #print(f"DEBUG: istep = {istep}, max_step = {self.max_step}, type(istep) = {type(istep)}")
        if istep == self.max_step -1:
            # (09/09/2025, kyeongmi) Creates ABAQUS_stop.flag
            ABAQUS_stop = f"{foldername_ABAQUS}/ABAQUS_stop.flag"
            with open(ABAQUS_stop, "w") as f:
                f.write("")
            print(f"[istep = {istep}] created {ABAQUS_stop} file, vexternaldb forces ABAQUS to quit ..")
            ABAQUS_pause = f"{foldername_ABAQUS}/ABAQUS_pause.flag"
            if os.path.exists(ABAQUS_pause):
                os.remove(ABAQUS_pause)
                print(f"    remove {ABAQUS_pause} file")
            else:
                print(f"    {ABAQUS_pause} does not exist.")
            ABAQUS_running = f"{foldername_ABAQUS}/ABAQUS_running.flag"
            if os.path.exists(ABAQUS_running):
                os.remove(ABAQUS_running)
                print(f"    remove {ABAQUS_running} file")
            else:
                print(f"    {ABAQUS_running} does not exist.")
        else:
            pass


    def step(self, DM: DisNetManager, state: dict):
        istep = state.get("istep", -1)


        self.step_begin(DM, state)


        self.step_integrate(DM, state)
        
        self.step_post_integrate(DM, state)
        

        self.step_topological_operations(DM, state)
        

        self.step_update_response(DM, state)
        self.step_nucleate(DM, state)   #  Apply nucleation-induced plastic strain just before writing files  
                                        # to ensure it is fully reflected in the output
        self.step_write_files(DM, state)
        self.step_print_info(DM, state)
        self.step_visualize(DM, state)

        self.step_end(DM, state)
        print(f"[DEBUG] step {istep} at END: #nodes = {DM.get_disnet(DisNet).num_nodes()}")

        return state
    


class Nucleation:
    MAT_TYPE_FCC = 1
    MAT_TYPE_BCC = 2
    # def __init__ replaces "param.cc" in C code 
    def __init__(self, 
                 workdir=None,
                 dir_femstress="",
                 stress_filename='SurfaceStress',
                 material_type=MAT_TYPE_FCC,
                 # thermal / physical
                 temperature_K: float = 298.15, 
                 v0: float = 1.0e13,                     # attempt frequency [1/s]
                 # activation constants
                 act_a=4.811799e+00,
                 act_b=-2.359345e+00,
                 act_c=4.742173e-03,
                 act_d=-2.457447e+00,
                 act_e=-1.330434e-01,
                 # thresholds / time
                 nuc_stress_min: float = 0.0,     
                 dt: float = 1e-8,
                 # SCF params
                 rng_seed: int = 8917346,
                 scf_mu: float = 1.0,
                 scf_sd: float = 0.05,
                 scf_min: float = 0.0,
                 scf_max: float = 9.0,
                 overrides: dict | None = None):
        o = overrides or {}

        # workdir or directory
        self.workdir = workdir or os.getcwd()
        self.dir_femstress = dir_femstress
        self.stress_filename = stress_filename

        self.material_type = material_type
        self.T = float(temperature_K)
        self.kB_eV = 8.6173324e-5 * self.T    # [eV]  
        self.v0 = float(v0)                   # [1/s]

        self.a, self.b, self.c, self.d, self.e = act_a, act_b, act_c, act_d, act_e
        self.nuc_stress_min = float(nuc_stress_min)
        self.dt = float(dt)

        # random 
        self.rng = np.random.default_rng(int(rng_seed))

        # SCF params 
        self.scf_mu  = float(scf_mu)
        self.scf_sd  = float(scf_sd)
        self.scf_min = float(scf_min)
        self.scf_max = float(scf_max)

        # empty data
        self.ids = None          # (N,) int
        self.x = self.y = self.z = None
        self.S11 = self.S22 = self.S33 = None
        self.S23 = self.S13 = self.S12 = None
        self.SCF = None          # (N,)

        # Initialize kMC buffer
        self.RSSmax = None       # (N,)
        self.SlipID = None       # (N,)
        self.P = None            # (N,)
        self.R = None            # (N,)
        self.F = None            # (N,)

        self.time_now = 0.0
        # self.nuc_freq = 1.0e-12
 
        


    def make_nuc_sites(self):
        """
        Read SurfaceStress , Generate SCF ~ N (1, 0.05^2)  in 0<SCF<9
        """
        path = os.path.join(self.workdir, self.dir_femstress, self.stress_filename)
        data = np.loadtxt(path, ndmin=2)  # N, 10 

        if data.shape[1] != 10:
            raise ValueError(f"SurfaceStress must have 10 columns, got {data.shape[1]}")

        # initialization(Element id, center xyz, stress tensor 6)
        self.ids = data[:, 0].astype(int)
        self.x, self.y, self.z = data[:, 1], data[:, 2], data[:, 3]
        self.S11, self.S22, self.S33 = data[:, 4], data[:, 5], data[:, 6]
        self.S23, self.S13, self.S12 = data[:, 7], data[:, 8], data[:, 9]

        N = data.shape[0]


        # Generate SCF : N(1.0 , 0.05^2) & 0<scf < 9
        mu, sd = self.scf_mu, self.scf_sd                    
        lo, hi = self.scf_min, self.scf_max                 
        scf = np.abs(self.rng.normal(mu, sd, size=N))             
        bad = (scf <= lo) | (scf >= hi)                          
        while np.any(bad):                                         
            scf[bad] = np.abs(self.rng.normal(mu, sd, size=bad.sum()))
            bad = (scf <= lo) | (scf >= hi)
        self.SCF = scf

        # Initialize buffer
        self.RSSmax = np.zeros(N, dtype=float)
        self.SlipID = np.zeros(N, dtype=int)
        self.P = np.zeros(N, dtype=float)
        self.R = np.zeros(N, dtype=float)
        self.F = np.zeros(N, dtype=int)
        
        


    def compute_nucleation(self, max_nuc_count=1, time_now = None, debug_test=False):
        "Same as calculate_nucleation_cc"
        "1) Calculate RSSmax /probability(p)/cumulative probability(r)"    
        "2) Initialize F"
        "3) Set F[idx]=1 for the site selected by KMC "
        

        # 0) 
        if time_now is not None:
            self.time_now = float(time_now)


        # 1) call compute_RSS_and_probability 
        self.compute_RSS_and_probability()
        if self.F is None:
            raise RuntimeError("must be called after make_nuc_sites().")

        # 2) Initialize F
        self.F[:] = 0
        # 3) determine site for nucleation, total R is obtained by compute_RSS_and_probaiblity
        totalR = float(self.R[-1]) if self.R.size else 0.0
        if totalR <= 0.0:
            print(f"[NUC] totalR=0 → no event this step") 
            return
        if totalR < 1.0:
            # if random number is outside of  totalR, No nucleation is generated in this step.
            if self.rng.random() >= totalR:
                return
        # determine site
        u = self.rng.random() * totalR
        u = min(u, np.nextafter(totalR, 0.0))  
        # This line is consistent with algorithm i[0]< u < i[1] 
        i = int(np.searchsorted(self.R, u, side="right"))   
        if 0 <= i < self.R.size:
            self.F[i] = 1               

    def compute_RSS_and_probability(self):
        """
        1) Construct the stress tensor for each site
        2) Calculate RSS for all slip systems, then select RSSmax and Slip ID
        3) Multiple SCF 
        4) Calculate Q and P -->  P = Δt * v0 * exp(-Q/kBT)
        5) R = cumsum(p)
        """
        # check the number of Stress tensor (if it is 6 or not)
        if any(v is None for v in [self.S11, self.S22, self.S33, self.S23, self.S13, self.S12, self.SCF]):
            raise RuntimeError("Call after make_nuc_sites().")
        N = self.S11.size
        if any(x.size != N for x in [self.S22, self.S33, self.S23, self.S13, self.S12, self.SCF]):
            raise ValueError("Stress/SCF array lengths do not match.")

        # Buffer
        if self.RSSmax is None or self.RSSmax.size != N:
            self.RSSmax = np.zeros(N, dtype=float)
            self.SlipID = np.zeros(N, dtype=int)
            self.P      = np.zeros(N, dtype=float)
            self.R      = np.zeros(N, dtype=float)
              


        slip_nb = self._slip_nb()  # [(n,b), ...]
        stress_min = float(self.nuc_stress_min)  # [Pa]
        

        # call data from make_nuc_site

        for k in range(N):
            # make SS symmetric stress tensor
            SS = np.array([[self.S11[k], self.S12[k], self.S13[k]],
                          [self.S12[k], self.S22[k], self.S23[k]],
                        [self.S13[k], self.S23[k], self.S33[k]]], dtype=float)
        
            # RSS_all = b · (SS · n) for all slip system(FCC or BCC) 
            RSS_all = np.fromiter((float(np.dot(b, SS.dot(n))) for (n, b) in slip_nb), dtype=float, count=len(slip_nb))
            idx = int(np.argmax(np.abs(RSS_all)))       # Returns the index of the maximum absolute value      
            RSSmax=RSS_all[idx] * self.SCF[k]  
            self.RSSmax[k] = RSSmax
            self.SlipID[k] = idx


            # if Rssmax is below stress_min , P = 0 during this step
            if abs(RSSmax) <= stress_min:
                self.P[k] = 0.0
                continue

            RSS_GPa = max(abs(RSSmax) / 1e9, 0.5)


            #Calculate Activation energy Q (BCC, FCC)
            if self.material_type == Nucleation.MAT_TYPE_BCC:
                Qk = self.a * ((1.0 - (SS1 / self.b)) ** self.c) * (1.0 - (self.T / self.d))
            else:  # FCC
                Qk = self.a * (RSS_GPa ** self.b) - self.c * self.T * (RSS_GPa ** self.d) + self.e

        
            # Calculatre probability P 
            self.P[k] = self.dt * self.v0 * np.exp(-Qk / self.kB_eV)

        # For example, the cumulative sum of (1,2,3,4,5,6) is (1,3,6,10,15,21), and then, the last term gives the total R
        self.R = np.cumsum(self.P)
            
                                 

    def loopgenerate(self, DM,  site_index: int, state: dict, generator_fn=None):
        """
        Create the actual loop for the selected site_index
        """
        k = int(site_index)

        # check F flag
        if self.F is None or k < 0 or k >= self.F.size:
            raise IndexError(f"[NUC] invalid site_index={k}")
        if self.F[k] != 1:
            print(f"[NUC] skip site {k}: F[{k}]={self.F[k]} != 1")
            return None     

        #st copy
        st = dict(state or {})  # copy
        return self.FullLoop(DM, st, site_index=k)

    def FullLoop(self, DM: DisNetManager, state: dict, site_index: int):    
        """
        center/loop R/maxseg --> generate circle loop
        state
        - 'center': (cx, cy, cz)  # element center
        - 'loopR': float          # loop radius
        - 'mexseg': float         # maximum segment length 
        - 'normal': (nx, ny, nz)  # slip plane normal (
       
        """
        # n,b from selected slip system
        k = int(site_index)
        slip_id = int(self.SlipID[k])
        n, b = self._slip_nb()[slip_id]          
        print(f"[NUC] site {k}: slip_id={slip_id}")
        print(f"[NUC] RSSmax={self.RSSmax[k]:.3e} Pa")
        print(f"[NUC] normal (n) = {n}")
        print(f"[NUC] burgers(b) = {b}")

        # copy state as st
        st = dict(state)
        st.setdefault("center", (float(self.x[k]), float(self.y[k]), float(self.z[k])))
        # (11/18/2026, junho) ParaDiS reads this from the control file as
        # LoopRadius and defaults it to 50 b (src/Param.cc:575).  None of the
        # 125 control files in the production tree sets it, so every
        # production run has used 50.
        st.setdefault("loopR", 50.0)
        st.setdefault("normal", n)
        st.setdefault("burgers", b)

        # call 
        c = np.asarray(st["center"], float)
        R = float(st["loopR"])
        nrm = np.asarray(st["normal"], float)
        bvec = np.asarray(st["burgers"], float)

        # Num node: int(2πR/mexseg), 5~10
        num_min = int(st.get("num_min", 5))
        num_max = int(st.get("num_max", 10))
        # (11/18/2026, junho) ParaDiS: NumNode = 2 pi R / maxSeg, clamped to
        # 5..10 (src/LoopGenerate_FCC.cc:63-98).  "mexseg" was a typo for the
        # state key "maxseg", so this read the 15.0 default instead of the
        # deck's maximum segment length, and the count was overridden by 6
        # regardless.
        seg_len = float(st.get("seg_len", st.get("maxseg", 15.0)))
        est = int(2.0 * np.pi * R / max(seg_len, 1e-9))
        nnode = max(num_min, min(num_max, est))

        # lower bound
        if nnode < num_min:
            nnode = num_min

        # upper bound
        if nnode > num_max:
            nnode = num_max
    
        # plane basis
        def _unit(v):
            v = np.asarray(v, float); nrmv = np.linalg.norm(v)
            return v / (np.linalg.norm(v) or 1.0)
        def _plane_basis_from_normal(n):
            n = _unit(n)
            seed = np.array([1.0,0,0]) if abs(n[0]) < 0.9 else np.array([0,1.0,0])
            e1 = _unit(seed - np.dot(seed,n)*n)
            e2 = np.cross(n,e1)
            return e1,e2
        e1,e2 = _plane_basis_from_normal(nrm)

        # graph tag
        G = DM.get_disnet(DisNet)
        gid0, lid0 = G.get_new_tag(recycle=False)
        # node coordinate
        thetas = np.linspace(0.0, 2.0 * np.pi, nnode, endpoint=False)
        xyz = np.array([c + R * (np.cos(t) * e1 + np.sin(t) * e2) for t in thetas])
        # (11/18/2026, junho) Every node of a nucleated loop is
        # unconstrained in ParaDiS (src/LoopGenerate_FCC.cc:126 is the only
        # place the file sets a constraint).  Pinning two of them left those
        # two stuck wherever the loop was born, outside the mesh included.
        constraints = np.zeros((nnode, 1), dtype=int)

        # rn : [gid, lid, x, y, z, constraint]
        tags = np.array([[gid0, lid0 + i] for i in range(nnode)], dtype=int)
        rn = np.hstack([tags, xyz, constraints])

        
        # links: [src_idx, dst_idx, bx, by, bz, nx, ny, nz]
        links_rows = []
        for i in range(nnode):
            j = (i + 1) % nnode
            links_rows.append([i, j, bvec[0], bvec[1], bvec[2], nrm[0], nrm[1], nrm[2]])
        links = np.array(links_rows, dtype=float)

        # insert in network
        G.add_nodes_segments_from_list(rn, links)
        print(f">>> Nucleation loop inserted! center={c}, R={R}, nnode={nnode}")

        
        return {"created_nodes": nnode, "center": c.tolist(), "radius": R}


    def _slip_nb(self):
        """Constructs the nbmatrix from the C code (each row is [n(3), b(3)])
        useLabfram= true --> rotate n and b with rotatematrix
        return: list of (n(3,), b(3,))"""
        if self.material_type== Nucleation.MAT_TYPE_BCC:
            # --- normals ---
            n1  = np.array([ 1/np.sqrt(2), 0.0,  1/np.sqrt(2)])
            n2  = np.array([ 0.0,  1/np.sqrt(2),  1/np.sqrt(2)])
            n3  = np.array([-1/np.sqrt(2), 0.0,  1/np.sqrt(2)])
            n4  = np.array([ 0.0, -1/np.sqrt(2),  1/np.sqrt(2)])
            n5  = np.array([ 1/np.sqrt(2), -1/np.sqrt(2), 0.0])
            n6  = np.array([ 1/np.sqrt(2),  1/np.sqrt(2), 0.0])
            n71 = np.array([ 1/np.sqrt(6),  1/np.sqrt(6), -2/np.sqrt(6)])
            n72 = np.array([ 1/np.sqrt(6), -2/np.sqrt(6),  1/np.sqrt(6)])
            n73 = np.array([-2/np.sqrt(6),  1/np.sqrt(6),  1/np.sqrt(6)])
            n81 = np.array([ 1/np.sqrt(6), -1/np.sqrt(6),  2/np.sqrt(6)])
            n82 = np.array([ 1/np.sqrt(6),  2/np.sqrt(6), -1/np.sqrt(6)])
            n83 = np.array([ 2/np.sqrt(6),  1/np.sqrt(6),  1/np.sqrt(6)])
            n91 = np.array([-1/np.sqrt(6),  1/np.sqrt(6),  2/np.sqrt(6)])
            n92 = np.array([ 1/np.sqrt(6),  2/np.sqrt(6),  1/np.sqrt(6)])
            n93 = np.array([ 2/np.sqrt(6),  1/np.sqrt(6), -1/np.sqrt(6)])
            n101= np.array([ 1/np.sqrt(6),  1/np.sqrt(6),  2/np.sqrt(6)])
            n102= np.array([-1/np.sqrt(6),  2/np.sqrt(6),  1/np.sqrt(6)])
            n103= np.array([ 2/np.sqrt(6), -1/np.sqrt(6),  1/np.sqrt(6)])
            # --- burgers ---
            b11 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])
            b12 = np.array([-1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b21 = np.array([ 1/np.sqrt(3), -1/np.sqrt(3),  1/np.sqrt(3)])
            b22 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])
            b31 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b32 = np.array([ 1/np.sqrt(3), -1/np.sqrt(3),  1/np.sqrt(3)])
            b41 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b42 = np.array([-1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b51 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b52 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])
            b61 = np.array([ 1/np.sqrt(3), -1/np.sqrt(3),  1/np.sqrt(3)])
            b62 = np.array([-1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b7  = np.array([-1/np.sqrt(3), -1/np.sqrt(3), -1/np.sqrt(3)])
            b8  = np.array([-1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            b9  = np.array([-1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])
            b10 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])

            normals = [
                n1,n1,n2,n2,n3,n3,n4,n4,n5,n5,n6,n6,
                n71,n72,n73,n81,n82,n83,n91,n92,n93,n101,n102,n103
            ]
            burgers = [
                b11,b12,b21,b22,b31,b32,b41,b42,b51,b52,b61,b62,
                b7, b7, b7, b8, b8, b8, b9, b9, b9, b10, b10, b10
            ]

        elif self.material_type == Nucleation.MAT_TYPE_FCC:
            # FCC: 12
            n1 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            n2 = np.array([-1/np.sqrt(3),  1/np.sqrt(3),  1/np.sqrt(3)])
            n3 = np.array([ 1/np.sqrt(3), -1/np.sqrt(3),  1/np.sqrt(3)])
            n4 = np.array([ 1/np.sqrt(3),  1/np.sqrt(3), -1/np.sqrt(3)])
            b11= np.array([ 1/np.sqrt(2), -1/np.sqrt(2),  0.0])
            b12= np.array([ 1/np.sqrt(2),  0.0,         -1/np.sqrt(2)])
            b13= np.array([ 0.0,          1/np.sqrt(2), -1/np.sqrt(2)])
            b21= np.array([ 1/np.sqrt(2),  0.0,          1/np.sqrt(2)])
            b22= np.array([ 1/np.sqrt(2),  1/np.sqrt(2),  0.0])
            b23= np.array([ 0.0,         -1/np.sqrt(2),  1/np.sqrt(2)])
            b31= np.array([-1/np.sqrt(2), 0.0,           1/np.sqrt(2)])
            b32= np.array([ 0.0,          1/np.sqrt(2),  1/np.sqrt(2)])
            b33= np.array([ 1/np.sqrt(2),  1/np.sqrt(2),  0.0])
            b41= np.array([ 1/np.sqrt(2),  0.0,           1/np.sqrt(2)])
            b42= np.array([ 0.0,          1/np.sqrt(2),  1/np.sqrt(2)])
            b43= np.array([-1/np.sqrt(2),  1/np.sqrt(2),  0.0])

            normals = [n1,n1,n1, n2,n2,n2, n3,n3,n3, n4,n4,n4]
            burgers = [b11,b12,b13, b21,b22,b23, b31,b32,b33, b41,b42,b43]
        else:
            raise ValueError("Unknown materialType")
              
        if getattr(self, "use_lab_frame", False):
            R = np.asarray(getattr(self, "rot_matrix", np.eye(3)), dtype=float).reshape(3,3)
            normals = [R.dot(n) for n in normals]
            burgers = [R.dot(b) for b in burgers]

        return list(zip(normals, burgers))
   

