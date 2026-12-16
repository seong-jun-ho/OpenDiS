"""@package docstring
Remesh_DisNet: class for defining Remesh functions

Provide remesh functions given a DisNet object. Each rule lives in its own
module and is a plain function of (network, params), so a rule can be called
and tested without constructing a Remesh.
"""

import numpy as np

from ..disnet import DisNet
from framework.disnet_manager import DisNetManager
from .remesh_lengthbased import Remesh_LengthBased


class RemeshParams:
    """RemeshParams: the lengths the remesh rules work to, and one rule flag"""

    def __init__(self, state: dict) -> None:
        self.maxseg = state.get("maxseg", None)
        self.minseg = state.get("minseg", None)
        # Which coarsening algorithm, matching exadis RemeshSerial::Params.
        #   0 (default here): segment-centric. Walk segments; merge the two
        #     endpoints of one shorter than minseg, survivor at the mid-point.
        #   1 (default in exadis' python wrapper and in ParaDiS): node-centric.
        #     Walk 2-arm unconstrained nodes; merge one whose shorter arm is
        #     under minseg into its nearer neighbour, which does not move.
        # The two are different algorithms, not settings of one, and they
        # coarsen different configurations. See Remesh_LengthBased.
        #
        # 0 is the default here only because it is what pydis implemented
        # first, so every existing caller already expects it; exadis' own
        # python default is 1.
        self.coarsen_mode = state.get("coarsen_mode", 0)
        if self.coarsen_mode not in (0, 1):
            raise ValueError("RemeshParams: coarsen_mode must be 0 or 1, got %r"
                             % (self.coarsen_mode,))
        # One interleaved pass over the segments (True, matches exadis) or
        # coarsening and then refinement as two passes (False, matches ParaDiS).
        # See Remesh_LengthBased: this is the pass structure, and it decides
        # whether a segment an earlier merge lengthened is bisected in the same
        # pass. Measured to matter on tests/full_runs/02_frank_read_src.
        self.interleave_coarsen_refine = state.get("interleave_coarsen_refine",
                                                   True)
        # Only consulted when interleave_coarsen_refine is False.
        # Where refinement takes its candidate segments from. Refinement runs
        # after coarsening either way, and reads every length live; the flag
        # only decides which segments it looks at.
        #   False (default, matches exadis): the snapshot taken before
        #     coarsening, so a segment coarsening created by merging a node
        #     away is not a candidate until the next remesh call.
        #   True (matches ParaDiS): a fresh scan of the coarsened network, so
        #     such a segment is refined in the same call.
        # See Remesh_LengthBased for which cases each agrees with.
        self.refine_from_fresh_scan = state.get("refine_from_fresh_scan", False)
        # ParaDiS' second coarsening clause, which exadis and therefore pydis
        # do not have: remove a 2-arm node whose triangle with its two
        # neighbours is flatter than an equilateral triangle on minseg AND
        # shrinking (Remesh.cc:731, areaMin from Initialize.cc:567-572).
        # Needs node velocities, which Remesh() now forwards from state.
        # Default False: every existing caller keeps length-only coarsening.
        # See _coarsen_area in remesh_lengthbased.py for what it does and does
        # not reproduce.
        self.coarsen_area = state.get("coarsen_area", False)
        # Only read by the area clause: rtol for areaMin's first branch, rann
        # for one of ParaDiS' glide-plane exceptions.
        self.rtol = state.get("rtol", None)
        self.rann = state.get("rann", 0.0)


def _velocity_map(state: dict):
    """_velocity_map: node tag -> velocity, or None when there is none yet

    The mobility law leaves velocities in state["nodevels"] keyed by
    state["nodeveltags"] (mobility_disnet.py). Only the area-based coarsening
    reads them; it is skipped when they are absent, on the first step or with
    a mobility that does not publish them, rather than assuming zero.
    """
    v = state.get("nodevels")
    t = state.get("nodeveltags")
    if v is None or t is None or len(v) != len(t):
        return None
    return {tuple(int(x) for x in tag): np.asarray(vel, float)
            for tag, vel in zip(t, v)}


class Remesh:
    """Remesh: class for remeshing dislocation network

    """
    def __init__(self, state: dict={}, remesh_rule: str='LengthBased') -> None:
        self.remesh_rule = remesh_rule
        self.params = RemeshParams(state)

        self.Remesh_Functions = {
            'LengthBased': Remesh_LengthBased }

        if remesh_rule not in self.Remesh_Functions:
            raise ValueError("Remesh: unknown remesh_rule '%s', expected one of %s"
                             % (remesh_rule, sorted(self.Remesh_Functions)))

    # kept so callers that read them still work
    @property
    def maxseg(self):
        return self.params.maxseg

    @property
    def minseg(self):
        return self.params.minseg

    def Remesh(self, DM: DisNetManager, state: dict) -> None:
        """Remesh: remesh dislocation network according to remesh_rule
        """
        G = DM.get_disnet(DisNet)
        self.Remesh_Functions[self.remesh_rule](
            G, self.params, plast_acc=state.get("plast_acc"),
            vel=_velocity_map(state))
        return state
