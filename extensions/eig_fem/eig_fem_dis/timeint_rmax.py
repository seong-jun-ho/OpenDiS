# -*- coding: utf-8 -*-
"""ParaDiS' ForwardEulerIntegrator, which pydis does not have.

pydis offers two integrators and the one this code needs is neither:

    EulerForward   marches at whatever dt it is handed, no control at all.
                   Run that way, cmp_frs went 85 -> 236 -> 377 -> 714 nodes,
                   roughly doubling per step, and died in the collision
                   sanity check.
    Trapezoid      halves dt until the predictor and corrector agree inside
                   rtol.  That is an error criterion, so dt falls as
                   sqrt(rtol/acceleration): when a 0.30 b segment appeared
                   at step 2200 the force gradient went up by ~1e5 and dt
                   collapsed 2e-12 -> 1e-13 -> 1e-15 and never recovered.
                   The DD clock stopped at 4.28e-9 s and 1300 further steps
                   bought 0.1 % of progress.

ParaDiS' own forward-euler (ForwardEulerIntegrator.cc) is a displacement
criterion with a rate limiter, which is a different animal:

    deltaTT = rmax / vmax               dt falls linearly in velocity, not
                                        as the square root of a gradient
    newDT  >= 0.1 * oldDT               never more than a tenfold cut in
                                        one step
    newDT   = oldDT * 1.25 each step    recovery is built in
    MIN_DELTA_T = 1e-12                 a floor for the velocity-change
                                        tests (the rmax cap may still go
                                        below it)

and it skips FEM_DD surface nodes when deciding to cut, because -- as the
comment there says -- they routinely carry very high velocities.

This lives in the eig_fem extension rather than in pydis so that upstream
stays untouched; it presents the same Update(DM, state) interface that
pydis' TimeIntegration does, so the driver cannot tell the difference.

One deliberate departure: ParaDiS' AdvanceAllNodes moves from the old
position with the OLD velocity, a one-step lag that pydis' EulerForward
does not have.  This advances with the current velocity, as pydis does, so
that swapping integrators changes the timestep control and nothing else.

    (11/20/2026, junho)
"""

import numpy as np

from pydis.disnet import DisNet
from framework.disnet_manager import DisNetManager

MIN_DELTA_T = 1.0e-12
SURFACE_BITS = 6          # FEM_DD_SURFACE_NODE | SURFACE_NODE
DELTA_V_LIMIT = 0.15
DELTA_ADJ_FACT = 0.25 / DELTA_V_LIMIT


class TimeIntegration_rmax:
    """Forward Euler with ParaDiS' rmax timestep control."""

    def __init__(self, state: dict = None, dt: float = 1.0e-12,
                 rmax: float = None, maxdt: float = None,
                 include_surface: bool = False) -> None:
        state = state or {}
        self.integrator = 'EulerForward_rmax'
        self.dt = float(dt)
        self.rmax = float(rmax if rmax is not None else state.get('rmax', 20.0))
        self.maxdt = float(maxdt if maxdt is not None
                           else state.get('maxdt', 1.0e-11))
        self.rmax_fact = 0.20 * self.rmax
        self._oldvel = {}
        # production restarts ParaDiS every coupling cycle; see Update
        self.per_cycle_reset = bool(state.get('per_cycle_reset', True))
        # (12/14/2026, junho) ParaDiS leaves surface nodes (constraint & 6) out of vmax and of the cut decision;
        # they never move there.  With the mobility's surface_mode='glide' they do move, and then a surface node
        # faster than every bulk node could travel more than rmax in one step.  include_surface=True counts the
        # gliding surface nodes (constraint 6, not the pinned 7) like any other node.  (12/23/2026) It is also on
        # wherever the surface nodes glide (surface_mesh.surface_glides).
        self.include_surface = bool(include_surface)

    def Update(self, DM: DisNetManager, state: dict) -> dict:
        G = DM.get_disnet(DisNet)
        if "nodevels" in state and "nodeveltags" in state:
            DisNet.convert_nodevel_array_to_dict(state)
        vel = state["vel_dict"]

        # One coupling cycle is one ParaDiS process on the production side,
        # so nothing carries over: deltaTT starts at maxDT
        # (Initialize.cc:549-552, with nextDT = 0 in the restarts) and the
        # velocities start at zero.  With N_DD = 1 that is every Update.
        # When N_DD > 1 arrives, reset only on the cycle's first step.
        if self.per_cycle_reset:
            self.dt = self.maxdt
            self._oldvel = {}

        from .surface_mesh import surface_glides
        inc_surf = self.include_surface or surface_glides(state)
        old_dt = self.dt
        new_dt = old_dt * 1.25
        vmax2 = 0.0

        for tag, v in vel.items():
            # surface nodes carry very high velocities by construction and
            # ParaDiS excludes them from the cut decision (the _FEM_DD block
            # in ForwardEulerIntegrator.cc)
            c = int(G.nodes(tag).constraint)
            if c & SURFACE_BITS and not (inc_surf and c == 6):
                continue

            v = np.asarray(v, dtype=float)
            v2 = float(v @ v)
            if v2 > vmax2:
                vmax2 = v2

            ov = self._oldvel.get(tag)
            if ov is None:
                continue
            mag_v = float(np.sqrt(v2))
            mag_ov = float(np.linalg.norm(ov))
            if not (mag_v > 0.1 and mag_ov > 0.1):
                continue

            if np.any(ov * v < 0.0):            # reversed direction
                mag_dv = float(np.linalg.norm(v - ov))
                if mag_dv * new_dt > self.rmax_fact:
                    cand = 0.40 * old_dt
                    if cand < new_dt:
                        new_dt = cand
            else:
                ratio = (mag_v / mag_ov if mag_v > mag_ov
                         else mag_ov / mag_v) - 1.0
                if ratio < DELTA_V_LIMIT:
                    cand = old_dt * (1.25 - ratio * DELTA_ADJ_FACT)
                else:
                    cand = old_dt / (1.0 + ratio)
                if cand < new_dt and mag_v * new_dt > self.rmax_fact:
                    new_dt = cand

            if new_dt < MIN_DELTA_T:
                new_dt = MIN_DELTA_T

        # a tenfold cut per step is the most ParaDiS allows
        if new_dt < 0.1 * old_dt:
            new_dt = 0.1 * old_dt

        vmax = float(np.sqrt(vmax2))
        dt = self.rmax / vmax if vmax > 0.0 else self.maxdt
        if new_dt < dt:
            dt = new_dt
        # No maxdt clamp here.  ForwardEulerIntegrator.cc:316-327 uses maxDT
        # only when vmax is zero; once anything is moving the step is bounded
        # by rmax/vmax and by newDT alone, and ParaDiS duly runs this deck at
        # 2.5e-12 with maxDT = 2e-12 in the ctrl.  Clamping here made every
        # cycle 0.80 times as long, and since the VUAMP increment is
        # erate * dt_DD * L that made the applied strain rate 0.82 of the
        # production one -- a constant offset visible at every FEM time.

        for tag, v in vel.items():
            G.nodes(tag).R = G.cell.fold(
                np.asarray(G.nodes(tag).R, dtype=float)
                + np.asarray(v, dtype=float) * dt)

        self._oldvel = {t: np.asarray(v, dtype=float).copy()
                        for t, v in vel.items()}
        self.dt = dt
        state["dt"] = dt
        state["time"] = state.get('time', 0.0) + dt
        return state
