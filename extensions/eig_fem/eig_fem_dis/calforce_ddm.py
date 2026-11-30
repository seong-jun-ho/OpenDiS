# -*- coding: utf-8 -*-
"""ParaDiS' DDM correction to the segment-segment force, which pydis lacks.

In DDM the FEM already carries the long-range elastic field: the VUMAT
smears each segment's eigenstrain over a tube of radius EffSlip.  If the DD
then also computes the full segment-segment interaction, everything outside
that tube is counted twice.  ParaDiS corrects for this in two places, and
the comment at LocalSegForces.cc:1000 says so in as many words:

    "For DDM, when seg-seg interaction is accounted by ParaDiS, the ParaDiS
     solution need correcting to prevent double-counting.  The seg-seg force
     computed using small core radius 'a' is subtracted by seg-seg force
     computed using core radius same as radius of the activation volume."

  LocalSegForces.cc:1201   pairs whose segment midpoints are FEM_DD_ForceSegTol
                           or further apart contribute nothing at all.
  LocalSegForces.cc:823-845  for the pairs that remain, the force is evaluated
                           twice -- once with the core radius a, once with the
                           core radius FEM_DD_EffectiveHeight -- and the second
                           is subtracted.  ParaDiS does this by negating b12 on
                           the second call; the kernel is bilinear in the two
                           Burgers vectors, so subtracting the result is the
                           same thing and leaves no sign to get wrong.

Both default to 200 b in this deck, matching EffSlip = 200 in the Data_segs
header, so the DD supplies what is inside the activation volume and the FEM
supplies the rest.

The self and core force is left alone: ParaDiS' correction sits in
ComputeForces, which handles pairs only.

    (11/20/2026, junho)
"""

import numpy as np

from pydis import CalForce as CalForce_Bulk


class CalForce_DDM(CalForce_Bulk):
    """CalForce_Bulk with ParaDiS' two DDM double-counting corrections."""

    def __init__(self, *args, seg_tol: float = 200.0, eff_h: float = 200.0,
                 use_self_force: bool = True, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        self.seg_tol = float(seg_tol)
        self.eff_h = float(eff_h)
        self.use_self_force = bool(use_self_force)
        self._reported = False

    def self_and_core_force(self, G, R1, R2, burg_vecs, segs_data, rows):
        """The self term, unless matching ParaDiS' DDM build.

        ParaDiS compiles -D_FEM_DD_FORCE (src/makefile:19), which selects
        LocalSegForces.cc:1009, and there the SelfForce call is commented
        out (:1120-1131) with the note that the FEM already carries a
        segment's own field -- the same double-counting argument as the
        f(a) - f(H) pair correction, applied to the self term.

        Default keeps the self force, which is what every run before
        2026-11-24 did, so the baseline does not move.
        """
        if self.use_self_force:
            return CalForce_Bulk.self_and_core_force(
                self, G, R1, R2, burg_vecs, segs_data, rows)
        n = burg_vecs.shape[0]
        return np.zeros((n, 3)), np.zeros((n, 3))

    def select_pairs(self, G, R1, R2, source_tags, target_tags, Nseg):
        """The parent's candidate pairs, minus the ones too far apart.

        Distance is between segment midpoints, as LocalSegForces.cc:1196
        measures it, not between the nearest endpoints.
        """
        idx_i, idx_j, P1, P2, P3, P4 = super().select_pairs(
            G, R1, R2, source_tags, target_tags, Nseg)

        # seg_tol < 0 (or inf) turns the cutoff off and keeps every pair.
        # seg_tol >= 0 is production's own test, strict <, so seg_tol = 0
        # keeps nothing -- which is what FEM_DD_ForceSegTol = 0 does there
        # (LocalSegForces.cc:1201, distanceSeg >= tol -> continue).
        if idx_i.size == 0 or self.seg_tol < 0.0 or not np.isfinite(self.seg_tol):
            return idx_i, idx_j, P1, P2, P3, P4

        d = 0.5 * (P1 + P2) - 0.5 * (P3 + P4)
        keep = np.einsum('ij,ij->i', d, d) < self.seg_tol * self.seg_tol

        if not self._reported:
            print("CalForce_DDM: seg_tol %.1f b, eff_h %.1f b; "
                  "%d of %d candidate pairs kept on the first call"
                  % (self.seg_tol, self.eff_h, int(keep.sum()), keep.size))
            self._reported = True

        return (idx_i[keep], idx_j[keep], P1[keep], P2[keep],
                P3[keep], P4[keep])

    def _pair_forces(self, P1, P2, P3, P4, B12, B34):
        """f(a) - f(eff_h), batch by batch.

        Each list() runs the parent generator to completion under one value
        of self.a, so the lazy generator cannot pick up the other one.  The
        batching is a function of the pair count alone, so the two runs split
        at the same places and zip aligns.
        """
        a_save = self.a
        try:
            near = list(CalForce_Bulk._pair_forces(
                self, P1, P2, P3, P4, B12, B34))
            self.a = self.eff_h
            far = list(CalForce_Bulk._pair_forces(
                self, P1, P2, P3, P4, B12, B34))
        finally:
            self.a = a_save

        if len(near) != len(far):
            raise RuntimeError("CalForce_DDM: %d near batches but %d far"
                               % (len(near), len(far)))

        for (s, e, f1, f2, f3, f4), (s2, e2, g1, g2, g3, g4) in zip(near, far):
            if (s, e) != (s2, e2):
                raise RuntimeError("CalForce_DDM: batch %r != %r"
                                   % ((s, e), (s2, e2)))
            yield s, e, f1 - g1, f2 - g2, f3 - g3, f4 - g4


# pydis' Topology checks that the force module it is handed belongs to pydis,
# and offers `calforce_base` as the hook for a wrapper to name what it wraps
# (topology_disnet.py:41).  This is a subclass of pydis' own CalForce rather
# than a foreign module, so the hook points at the class it inherits from.
# That attribute is read nowhere else in pydis.
CalForce_DDM.calforce_base = CalForce_Bulk
