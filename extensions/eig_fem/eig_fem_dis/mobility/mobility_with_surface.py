"""@package docstring
MobilityLaw: class for defining Mobility Laws with special treatment for surface nodes

Provide mobility law functions for all nodes including surface nodes
"""
import sys, os
pydis_paths = ['../../../../python', '../../../../lib', '../../../../core/pydis/python']
[sys.path.append(os.path.abspath(path)) for path in pydis_paths if not path in sys.path]

import numpy as np
from pydis.disnet import DisNet, DisNode, Tag
from framework.disnet_manager import DisNetManager
from framework.mobility_base import MobilityLaw_Base

from typing import Tuple

# (11/18/2026, junho) ParaDiS tests a node with
#     HAS_ANY_OF_CONSTRAINTS(constraint, FEM_DD_SURFACE_NODE)
# which is ((constraint & 6) != 0) -- include/Node.h:62,90.  Keep the same
# bit test, so the two codes call the same nodes surface nodes.  It is true
# for 6 and also for 7, the pinned nodes, which the bulk mobility already
# holds still, so including them changes nothing.
SURFACE_BITS = 6


class MobilityLaw(MobilityLaw_Base):
    """MobilityLaw: class for mobility laws of surface nodes
    """
    def __init__(self, state: dict={}, mobility_bulk=None,
                 surface_mobility: bool=True, mob_scale=None,
                 stress_barrier: float=0.0, surface_mode: str='glide',
                 surface_normal_fn=None) -> None:
        self.mobility_bulk = mobility_bulk
        # (11/18/2026, junho) Hold surface nodes still, as ParaDiS does.
        # On is the only setting that matches ParaDiS; off is for showing
        # what the rule does.
        self.surface_mobility = surface_mobility
        # (12/14/2026, junho) surface_mode 'glide': a surface node (constraint 6) is not held still but slides
        # ON the free surface, along the line where its glide plane meets the surface's tangent plane:
        #     d = n x m / |n x m|,   v <- (v . d) d
        # n = outward surface normal at the node, m = the glide-plane normal of its arm(s).  If the node's arms
        # lie on more than one plane it stays fixed; if the glide plane is the tangent plane itself (n x m = 0)
        # the normal component is removed.  Pinned nodes (7) stay fixed.  'fixed' is the ParaDiS behaviour.
        # surface_normal_fn(R) -> n gives the normal (e.g. a cylinder); without it the normal comes from the FE
        # mesh (surface_mesh.SurfaceMesh, None on an edge or a corner, where the node is held).
        # (12/23/2026, junho) 'glide' is the default.  It applies where rn_check is worked out on the DD side
        # (surface_mesh.surface_glides: not with the dualPhase kernel, whose own rows would undo it); elsewhere the
        # surface nodes are held as in ParaDiS.
        if surface_mode not in ('fixed', 'glide'):
            raise ValueError("surface_mode must be 'fixed' or 'glide'")
        self.surface_mode = surface_mode
        self.surface_normal_fn = surface_normal_fn
        # (12/14/2026, junho) shearable precipitates, Kyeongmi Yeon's _SDV_MOB + _STRESS_BARRIER block of
        # MobilityLaw_FCC_0.cc: a node whose flag (state["node_mobflag"], from assign_mobflags) exceeds 0.99
        # moves at MobScale times the bulk velocity, then the stress barrier.  mob_scale None = off.
        # stress_barrier in Pa (her ctrl StressBarrier, default 0).
        self.mob_scale = None if mob_scale is None else float(mob_scale)
        self.stress_barrier = float(stress_barrier)

    def _precipitate(self, DM: DisNetManager, state: dict, vel_dict: dict) -> None:
        """MobScale, then the stress barrier, on the flagged nodes -- in the order and with the
        quantities of her code:
            v <- MobScale * v
            tau = (f . v/|v|) / Leff,  Leff = (sum of arm lengths) / 2   (her totalLength / 2)
            |tau| > barrier: v <- v (|tau| - barrier) / |tau|;  otherwise v <- 0
        Lengths in b and the force as calforce leaves it, so tau is in Pa as in ParaDiS (|b| = 1)."""
        flags = state.get("node_mobflag")
        if self.mob_scale is None or not flags:
            return
        if "nodeforces" in state and "nodeforcetags" in state:
            DisNet.convert_nodeforce_array_to_dict(state)
        fdict = state.get("nodeforce_dict", {})
        G = DM.get_disnet(DisNet)
        n_scaled = n_stopped = 0
        for tag in vel_dict:
            if abs(flags.get(tuple(tag), 0.0)) <= 0.99:
                continue
            v = self.mob_scale * np.asarray(vel_dict[tag], dtype=float)
            n_scaled += 1
            vm = float(np.linalg.norm(v))
            if vm > 0.0:
                R = np.asarray(G.nodes(tag).R, dtype=float)
                L = 0.0
                for nb in G.neighbors_tags(tag):
                    Rn = G.cell.closest_image(Rref=R, R=np.asarray(G.nodes(tuple(nb)).R, dtype=float))
                    L += float(np.linalg.norm(Rn - R))
                Leff = max(0.5 * L, 1.0e-30)
                f = np.asarray(fdict.get(tag, np.zeros(3)), dtype=float)
                tau = abs(float(f @ (v / vm)) / Leff)
                scale = (tau - self.stress_barrier) / tau if tau > self.stress_barrier else 0.0
                if scale == 0.0:
                    n_stopped += 1
                v = v * scale
            vel_dict[tag] = v
        print("Mobility: %d precipitate node(s) at MobScale %g, %d stopped by the barrier %g Pa"
              % (n_scaled, self.mob_scale, n_stopped, self.stress_barrier))

    def OneNodeMobility_Project(self, DM: DisNetManager, state: dict, tag: Tag,
                                f: np.array, update_state: bool=True) -> np.array:
        """A surface node does not move.

        ParaDiS means to give a surface node the average velocity of its
        unconstrained neighbours (src/MobilityLaw_FCC_0.cc:495-537), but
        that branch cannot run.  It counts neighbours with

            HAS_ANY_OF_CONSTRAINTS(nbr->constraint, UNCONSTRAINED)

        and UNCONSTRAINED is 0, so the test is ((c & 0) != 0), false for
        every node.  The count is always zero, the code falls into its
        "num <= 1" case, and the velocity is set to zero.  The Lr_max >=
        100 rule just below it can then never change anything either.

        So what every binary actually does is hold surface nodes still,
        and that is what is reproduced here.  Writing the averaging rule
        instead would NOT reproduce ParaDiS.

        (11/18/2026, junho)
        """
        return np.zeros(3)

    def Mobility(self, DM: DisNetManager, state: dict) -> dict:
        """Mobility: bulk velocities, then hold the surface nodes still."""
        state = self.mobility_bulk.Mobility(DM, state)
        if not self.surface_mobility and self.mob_scale is None:
            return state

        vel_dict = state.get("vel_dict")
        if vel_dict is None:
            print("Mobility: no vel_dict to correct")
            return state

        # (12/14/2026, junho) precipitates first, then the constraints, as in her FCC_0
        # (the block sits before ApplyNodeConstraintsToVelocity)
        self._precipitate(DM, state, vel_dict)
        if not self.surface_mobility:
            state["vel_dict"] = vel_dict
            return DisNet.convert_nodevel_dict_to_array(state)

        from eig_fem_dis.surface_mesh import surface_glides
        glide = self.surface_mode == 'glide' and surface_glides(state)
        if glide and (self.surface_normal_fn is None
                      or state.get('ddm_deleted') != getattr(self, '_sm_dead', None)):
            self._mesh_normal(state)                      # (12/23) again when damage deleted elements
        G = DM.get_disnet(DisNet)
        held = glided = 0
        for tag in vel_dict:
            c = int(G.nodes(tag).constraint)
            if c & SURFACE_BITS:
                if glide and c == 6:
                    v = self._surface_glide(G, tag, vel_dict[tag])
                    if v is not None:
                        vel_dict[tag] = v
                        glided += 1
                        continue
                vel_dict[tag] = self.OneNodeMobility_Project(
                    DM, state, tag, vel_dict[tag])
                held += 1
        state["vel_dict"] = vel_dict
        state = DisNet.convert_nodevel_dict_to_array(state)
        print("Mobility: %d surface/pinned node(s) held still%s"
              % (held, (", %d surface node(s) gliding on the surface" % glided) if glide else ""))
        return state

    def _mesh_normal(self, state):
        """(12/22/2026, junho) the outward normal from the FE mesh itself (surface_mesh.SurfaceMesh): the boundary faces
        of OriginalCoordNodes.txt; None on an edge or a corner, where the node is held"""
        pp = state.get('_prod_protocol')
        if pp is None:
            return
        from eig_fem_dis.surface_mesh import SurfaceMesh
        d = np.loadtxt(pp._p('OriginalCoordNodes.txt'), ndmin=2)
        X = d[:, 1:25].reshape(len(d), 8, 3)
        self._sm_dead = state.get('ddm_deleted')
        if self._sm_dead:
            keep = np.ones(len(X), bool)
            keep[np.asarray(self._sm_dead, int) - 1] = False
            X = X[keep]
        self._sm = SurfaceMesh(X)
        self.surface_normal_fn = self._sm.normal
        print('Mobility: surface glide with the mesh normals (%d boundary faces)' % len(self._sm.Q))

    def _surface_glide(self, G, tag, v):
        """Velocity of a surface node sliding on the surface within its glide plane, or None to hold it."""
        if self.surface_normal_fn is None:
            return None
        R = np.asarray(G.nodes(tag).R, dtype=float)
        n = self.surface_normal_fn(R)
        if n is None:
            return None                                  # edge or corner of the surface: hold it
        n = np.asarray(n, dtype=float)
        nn = np.linalg.norm(n)
        if nn == 0.0:
            return None
        n = n / nn
        planes = []
        for nb in G.neighbors_tags(tag):
            pn = getattr(G.segments((tag, tuple(nb))), 'plane_normal', None)
            if pn is None:
                continue
            pn = np.asarray(pn, dtype=float)
            if np.linalg.norm(pn) == 0.0:
                continue
            pn = pn / np.linalg.norm(pn)
            if not any(abs(abs(float(pn @ q)) - 1.0) < 1e-6 for q in planes):
                planes.append(pn)
        if len(planes) != 1:
            return None                                  # junction (or no plane) on the surface: hold it
        v = np.asarray(v, dtype=float)
        d = np.cross(n, planes[0])
        dn = np.linalg.norm(d)
        if dn < 1e-8:
            return v - (v @ n) * n                       # glide plane = tangent plane
        d = d / dn
        return (v @ d) * d

    def OneNodeMobility(self, DM: DisNetManager, state: dict, tag: Tag, f: np.array, update_state: bool=True) -> np.array:
        """OneNodeMobility: compute and return the mobility of one node specified by its tag
        """
        v = mobility_bulk.OneNodeMobility(DM, state, tag, f, update_state)
        #v = self.OneNodeMobility_Project(DM, state, tag, f, update_state)
        # update velocity dictionary if needed
        #if update_state:
        #    if "nodevels" in state and "nodeveltags" in state:
        #        nodeveltags = state["nodeveltags"]
        #        ind = np.where((nodeveltags[:,0]==tag[0])&(nodeveltags[:,1]==tag[1]))[0]
        #        if ind.size == 1:
        #            state["nodevels"][ind[0]] = v
        #        else:
        #            state["nodevels"] = np.vstack((state["nodevels"], v))
        #            state["nodeveltags"] = np.vstack((state["nodeveltags"], tag))
        #    else:
        #        state["nodevels"] = np.array([v])
        #        state["nodeveltags"] = np.array([tag])
        return v
    
        
