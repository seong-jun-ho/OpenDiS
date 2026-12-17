# -*- coding: utf-8 -*-
"""The slip of a DD step, as rows of Data_segs.txt that the FEM side turns into the swept area.  (12/16/2026, junho)

Two errors of the old rows (one per final segment, unit normal x b, as ParaDiS WriteSegs), both corrected here.
There is no switch: the old rows were wrong, not a choice.

1  Slip hidden by topology.  The old rows described the step by the segments that exist AFTER collision, split
   and remesh.  Missing were: half of what a segment swept when remesh bisected it after it had moved (the new
   node has no start-of-step position), all of what a segment swept that then disappeared, and the area of the
   topological moves themselves.  PyDiS counts all of it (state["plast_acc"]), but as one tensor without a place.
   Now, for a step in which topology did something:

       n_segment  n_segment_final  t_step  EffSlip
       a  the segments as the time integration left them, old -> new
       b  one row per segment per topological move, its ends before -> after
       c  the segments of a loop nucleated in this step, loop centre -> loop
       d  the final segments, positions as before, dyad = 0              (n_segment_final rows)

   The VUMAT and the UMAT deposit the slip of all n_segment rows and use only the last n_segment_final for
   Output_link and rn_check; a zero dyad deposits nothing.  A step without topology is the d rows with their slip.

2  Size of the slip.  The FEM side takes  dyad x L x |dc|  (length x travel of the centre).  The swept area is
   |m x dc|, m the mean line vector: equal only when the segment moves perpendicular to its line, and 1/sin(t) times
   smaller at an angle t.  Every dyad is therefore scaled by  area / (L |dc|), so that what the FEM puts in is the area.

Checks: tests/topo_slip/test_topo_slip.py (areas), tests/verify6_slip_area (stretch of an unloaded box).
"""
import numpy as np

from pydis.util.plastic_strain import (PlasticStrainAccum, segment_dyads,
                                       segment_positions, swept_area_vector)


def mean_length(r1, r2, r3, r4, n=10):
    """mean length of a segment going (r3, r4) -> (r1, r2), at the middles of n equal increments (the UMAT's K)"""
    s = (np.arange(n) + 0.5) / n
    l0, l1 = np.atleast_2d(r4 - r3), np.atleast_2d(r2 - r1)
    return np.mean([np.linalg.norm((1 - t)*l0 + t*l1, axis=1) for t in s], axis=0)


class SweepRecorder(PlasticStrainAccum):
    """PlasticStrainAccum that also keeps every topological move as rows (r1, r2, r3, r4, b), 1 -> 2

    The sum is the base class's, bit for bit; the rows are built with the same loop as
    pydis.util.plastic_strain.nodes_move_dyad.  plastic_strain() calls zero() once a step.
    """

    def __init__(self):
        super().__init__()
        self.rows = []

    def zero(self):
        super().zero()
        self.rows = []

    def add_moves(self, G, moves):
        super().add_moves(G, moves)
        seen = set()
        for tag in moves:
            for nbr, attr, tag_first in G._arms_with_direction(tag):
                first, second = (tag, nbr) if tag_first else (nbr, tag)
                if (first, second) in seen:
                    continue
                seen.add((first, second))
                old1, new1 = moves.get(first, (G.nodes(first).R,) * 2)
                old2, new2 = moves.get(second, (G.nodes(second).R,) * 2)
                r1 = np.array(new1, dtype=float)
                r2 = np.asarray(G.cell.closest_image(Rref=r1, R=np.array(new2, dtype=float)))
                r3 = np.asarray(G.cell.closest_image(Rref=r1, R=np.array(old1, dtype=float)))
                r4 = np.asarray(G.cell.closest_image(Rref=r3, R=np.array(old2, dtype=float)))
                self.rows.append((r1.ravel(), r2.ravel(), r3.ravel(), r4.ravel(),
                                  np.array(attr.burg_vec_from(first), dtype=float).ravel()))


def snapshot(DM, oldpos):
    """the segments right after the time integration: (tags1, tags2, r1, r2, r3, r4, b)"""
    tags1, tags2, r1, r2, b = segment_positions(DM.export_data())
    if len(b) == 0:
        z = np.zeros((0, 3))
        return tags1, tags2, z, z, z, z, z
    o1 = np.array([oldpos[tuple(t)] for t in tags1], dtype=float)
    o2 = np.array([oldpos[tuple(t)] for t in tags2], dtype=float)
    cell = DM.cell
    r2 = np.asarray(cell.closest_image(Rref=r1, R=r2))
    r3 = np.asarray(cell.closest_image(Rref=r1, R=o1))
    r4 = np.asarray(cell.closest_image(Rref=r3, R=o2))
    return tags1, tags2, r1.copy(), r2, r3, r4, b.copy()


def area_dyad(r1, r2, r3, r4, b):
    """dyad scaled so that  dyad x L x |dc|  is the swept area, not length x travel"""
    Sn = swept_area_vector(r1, r2, r3, r4)
    w = mean_length(r1, r2, r3, r4) * 0.5*np.linalg.norm(r1 + r2 - r3 - r4, axis=1)
    S = np.divide(Sn, w[:, None], out=np.zeros_like(Sn), where=(w[:, None] > 0.0))
    return S[:, :, None] * b[:, None, :]


def extra_rows(snap, recorder, final, nuc_tags):
    """(r1, r2, r3, r4, dyad, info) of rows a, b, c; None when topology and nucleation did nothing

    final = (tags1, tags2, r1, r2, r3, r4, b) as write_Dis_Segs has them.
    """
    t1, t2, a1, a2, a3, a4, ab = snap
    f1, f2, r1, r2, r3, r4, fb = final
    isnuc = np.array([tuple(p) in nuc_tags and tuple(q) in nuc_tags for p, q in zip(f1, f2)], dtype=bool)
    same = (len(f1) == len(t1) and np.array_equal(f1, t1) and np.array_equal(f2, t2)
            and np.array_equal(r1, a1) and np.array_equal(r2, a2) and np.array_equal(fb, ab))
    if same and not recorder.rows and not isnuc.any():
        return None
    parts = [(a1, a2, a3, a4, area_dyad(a1, a2, a3, a4, ab))]
    area = 0.0
    if recorder.rows:
        m = [np.array([row[k] for row in recorder.rows]) for k in range(5)]
        keep = np.linalg.norm(swept_area_vector(*m[:4]), axis=1) > 1e-9
        m = [x[keep] for x in m]
        area = float(np.linalg.norm(swept_area_vector(*m[:4]), axis=1).sum()) if keep.any() else 0.0
        if keep.any():
            parts.append((m[0], m[1], m[2], m[3], area_dyad(*m)))
    if isnuc.any():
        k = isnuc
        parts.append((r1[k], r2[k], r3[k], r4[k], area_dyad(r1[k], r2[k], r3[k], r4[k], fb[k])))
    out = [np.concatenate([p[i] for p in parts]) for i in range(5)]
    info = ("topo_slip: %d integration rows, %d of %d topological moves sweep area (%.4g b^2), %d nucleated rows"
            % (len(ab), len(parts[1][0]) if len(parts) > 1 and area > 0.0 else 0, len(recorder.rows), area,
               int(isnuc.sum())))
    return (*out, info)
