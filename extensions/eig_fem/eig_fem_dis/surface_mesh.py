# -*- coding: utf-8 -*-
"""The free surface of the FE mesh, for the DD side.  (12/22/2026, junho)

Boundary faces = element faces no other element shares (C3D8, original coordinates, deleted elements still count,
as inside_mesh.py).  Each face is split into two triangles for distances; its outward normal points away from the
centre of the element that owns it.

  SurfaceMesh(X).closest(p)      closest point on the surface, its distance, the faces at that distance
  SurfaceMesh(X).normal(p)       outward unit normal at the surface point nearest p; None on an edge or a corner
                                 (faces meeting there differ by more than edge_deg) -- a node there is held
  SurfaceMesh(X).project(p)      the closest surface point (what rn_check puts a surface node on), refined along the
                                 normal onto the true (trilinear) element shapes and taken `inward` b inside

Used by mobility_with_surface (surface_mode 'glide': a surface node slides along n x m) and by rn_check_py.
"""
import os

import numpy as np

_F = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (0, 3, 7, 4), (1, 2, 6, 5))   # C3D8 faces


def _closest_on_triangle(p, a, b, c):
    """closest point to p on triangle abc (Ericson, Real-Time Collision Detection 5.1.5)"""
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = ab @ ap, ac @ ap
    if d1 <= 0 and d2 <= 0:
        return a
    bp = p - b
    d3, d4 = ab @ bp, ac @ bp
    if d3 >= 0 and d4 <= d3:
        return b
    vc = d1*d4 - d3*d2
    if vc <= 0 and d1 >= 0 and d3 <= 0:
        return a + d1/(d1 - d3)*ab
    cp = p - c
    d5, d6 = ab @ cp, ac @ cp
    if d6 >= 0 and d5 <= d6:
        return c
    vb = d5*d2 - d1*d6
    if vb <= 0 and d2 >= 0 and d6 <= 0:
        return a + d2/(d2 - d6)*ac
    va = d3*d6 - d5*d4
    if va <= 0 and (d4 - d3) >= 0 and (d5 - d6) >= 0:
        return b + (d4 - d3)/((d4 - d3) + (d5 - d6))*(c - b)
    den = 1.0/(va + vb + vc)
    return a + ab*(vb*den) + ac*(vc*den)


class SurfaceMesh:
    def __init__(self, X, edge_deg=20.0):
        from scipy.spatial import cKDTree
        X = np.asarray(X, float).reshape(-1, 8, 3)
        own = {}
        for e in range(len(X)):
            for f in _F:
                k = tuple(sorted(tuple(np.round(X[e, i], 4)) for i in f))
                own.setdefault(k, []).append((e, f))
        quads, nrm = [], []
        for v in own.values():
            if len(v) != 1:
                continue
            e, f = v[0]
            q = X[e, list(f)]
            n = np.cross(q[2] - q[0], q[3] - q[1])
            n /= np.linalg.norm(n)
            if n @ (q.mean(axis=0) - X[e].mean(axis=0)) < 0:
                n = -n
            quads.append(q)
            nrm.append(n)
        self.Q = np.array(quads)
        self.N = np.array(nrm)
        self.C = self.Q.mean(axis=1)
        self.reach = float(np.linalg.norm(self.Q - self.C[:, None], axis=2).max())
        self.tree = cKDTree(self.C)
        self.cos_edge = np.cos(np.radians(edge_deg))
        self.size = float(np.median(np.linalg.norm(self.Q[:, 2] - self.Q[:, 0], axis=1)))
        from .inside_mesh import InsideMesh
        self.inside = InsideMesh(X)

    def _face_closest(self, p, j):
        q = self.Q[j]
        a = _closest_on_triangle(p, q[0], q[1], q[2])
        b = _closest_on_triangle(p, q[0], q[2], q[3])
        return a if np.linalg.norm(a - p) <= np.linalg.norm(b - p) else b

    def closest(self, p, tol=None):
        """(closest point, distance, indices of the faces within tol of that distance)"""
        p = np.asarray(p, float)
        tol = 1e-3*self.size if tol is None else tol
        d0, i0 = self.tree.query(p)
        r = d0 + 2.0*self.reach
        cand = self.tree.query_ball_point(p, r)
        best, dmin, ds = None, np.inf, []
        for j in cand:
            c = self._face_closest(p, j)
            d = float(np.linalg.norm(c - p))
            ds.append((d, j, c))
            if d < dmin:
                best, dmin = c, d
        near = [j for d, j, c in ds if d <= dmin + tol]
        return best, dmin, near

    def project(self, p, inward=1.0e-3):
        """closest surface point: the two-triangle face gives it to within the face's warp; then along the normal
        onto the true element shape (inside -> outside by bisection), `inward` b inside"""
        c, d, near = self.closest(p)
        n = self.N[near].sum(axis=0)
        n /= np.linalg.norm(n)
        h = 0.05*self.size
        lo, hi = -h, h                                    # c + t n: inside at lo, outside at hi
        ins = lambda t: self.inside.contains((c + t*n)[None], tol=1e-9)[0]
        if not ins(lo) or ins(hi):
            return c
        for _ in range(60):
            mid = 0.5*(lo + hi)
            if ins(mid):
                lo = mid
            else:
                hi = mid
            if hi - lo < 0.1*inward:
                break
        return c + (lo - inward)*n

    def normal(self, p):
        """outward normal at the surface point nearest p, or None on an edge / corner"""
        c, d, near = self.closest(p)
        n = self.N[near]
        if len(n) > 1 and np.min(n @ n[0]) < self.cos_edge:
            return None
        m = n.sum(axis=0)
        return m/np.linalg.norm(m)


def surface_glides(state):
    """(12/23/2026, junho) True when surface nodes (flag 6) glide on the surface: rn_check is worked out on the
    DD side (rn_check_py.py), which puts a surface node on the nearest surface point instead of back at the start
    of the step.  The dualPhase kernel still sends its own rn_check rows (flag 7 elements), whose rule 3 would undo
    every glide step, so there the surface nodes are held as in ParaDiS."""
    name = os.path.basename(str(state.get('umatname', '')))
    return bool(name) and 'dualPhase' not in name
