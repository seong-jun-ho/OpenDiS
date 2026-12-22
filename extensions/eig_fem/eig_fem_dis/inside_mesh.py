# -*- coding: utf-8 -*-
"""How much of the area a segment sweeps lies inside the FE mesh.  (12/17/2026, junho)

The DD side moves a node past the free surface and only learns at the next exchange that it has left.  The slip of
such a step was sent whole, and the FEM spread all of it over elements inside: too much plastic strain, by the area
swept where there is no material.  write_Dis_Segs now multiplies the dyad of every row by  inside area / whole area.

A point is inside when some hexahedron of the mesh holds it (inverse shape functions), so cylinders, pores and
notches work as a box does.  Rows whose coarse sample is all in (or all out) are done; only rows that cross the
surface are sampled finely.  Elements deleted by damage still count as mesh.
Check: tests/topo_slip/test_inside.py
"""
import numpy as np

_S = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
               [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)      # C3D8 node order


class InsideMesh:
    def __init__(self, corners):
        """corners: (number of elements, 8, 3), as OriginalCoordNodes.txt gives them"""
        from scipy.spatial import cKDTree
        self.X = np.asarray(corners, float).reshape(-1, 8, 3)
        self.C = self.X.mean(axis=1)
        self.lo, self.hi = self.X.min(axis=1), self.X.max(axis=1)
        self.tree = cKDTree(self.C)
        self.reach = np.linalg.norm(self.X - self.C[:, None], axis=2).max()   # no element reaches further than this
        self.k = min(16, len(self.C))

    def contains(self, P, tol=1.0e-6):
        """bool per point; a point on a face is inside"""
        P = np.asarray(P, float).reshape(-1, 3)
        ok = np.zeros(len(P), bool)
        if not len(P):
            return ok
        todo, k = np.arange(len(P)), self.k
        while len(todo):
            dist, near = self.tree.query(P[todo], k=k)
            dist, near = dist.reshape(len(todo), -1), near.reshape(len(todo), -1)
            for j in range(near.shape[1]):
                m = np.where(~ok[todo] & (dist[:, j] <= self.reach*(1 + tol)))[0]
                if not len(m):
                    break
                ok[todo[m]] = self._holds(P[todo[m]], near[m, j], tol)
            # strongly graded mesh: an element further down the list may still reach the point -> look further
            todo = todo[~ok[todo] & (dist[:, -1] <= self.reach*(1 + tol))]
            if k >= len(self.C):
                break
            k = min(4*k, len(self.C))
        return ok

    def _holds(self, P, e, tol):
        """does element e[i] hold point P[i]"""
        ok = np.zeros(len(P), bool)
        pad = tol*self.reach
        t = np.where(np.all((P >= self.lo[e] - pad) & (P <= self.hi[e] + pad), axis=1))[0]
        if not len(t):
            return ok
        E = self.X[e[t]]
        x = np.zeros((len(t), 3))
        for _ in range(50):          # (12/22/2026) was 8: a distorted (curved) element did not converge -> called outside
            f = 1.0 + x[:, None, :]*_S[None]
            r = np.einsum('ni,nij->nj', 0.125*f.prod(axis=2), E) - P[t]
            d = np.stack([0.125*_S[None, :, 0]*f[:, :, 1]*f[:, :, 2], 0.125*_S[None, :, 1]*f[:, :, 0]*f[:, :, 2],
                          0.125*_S[None, :, 2]*f[:, :, 0]*f[:, :, 1]], axis=2)
            J = np.einsum('nia,nij->nja', d, E)
            x = np.clip(x - np.linalg.solve(J, r[..., None])[..., 0], -4.0, 4.0)
            if np.abs(r).max() < 1.0e-10*self.reach:
                break
        ok[t] = np.all(np.abs(x) <= 1.0 + tol, axis=1)
        return ok

    def _sample(self, r1, r2, r3, r4, n, ends):
        s = np.linspace(0.0, 1.0, n) if ends else (np.arange(n) + 0.5)/n
        u, w = [q.ravel() for q in np.meshgrid(s, s)]
        # u along the segment, w from old (r3, r4) to new (r1, r2)
        p = (((1-u)*(1-w))[None, :, None]*r3[:, None] + (u*(1-w))[None, :, None]*r4[:, None]
             + ((1-u)*w)[None, :, None]*r1[:, None] + (u*w)[None, :, None]*r2[:, None])
        # area of the surface at each sample: a moving segment changes length, and one end may be fixed
        a = (1-u)[None, :, None]*(r1 - r3)[:, None] + u[None, :, None]*(r2 - r4)[:, None]
        b = (1-w)[None, :, None]*(r4 - r3)[:, None] + w[None, :, None]*(r2 - r1)[:, None]
        return p, np.linalg.norm(np.cross(a, b), axis=2)

    def fraction(self, r1, r2, r3, r4, fine=16):
        """inside area / swept area of segments going (r3, r4) -> (r1, r2); 1 where nothing is swept"""
        r1, r2, r3, r4 = (np.asarray(q, float).reshape(-1, 3) for q in (r1, r2, r3, r4))
        f = np.ones(len(r1))
        if not len(f):
            return f
        p, a = self._sample(r1, r2, r3, r4, 5, True)
        c = self.contains(p.reshape(-1, 3)).reshape(len(f), -1)
        f[~c.any(axis=1)] = 0.0
        cut = np.where(c.any(axis=1) & ~c.all(axis=1))[0]
        for q in np.array_split(cut, max(1, len(cut)//200)):
            if not len(q):
                continue
            p, a = self._sample(r1[q], r2[q], r3[q], r4[q], fine, False)
            c = self.contains(p.reshape(-1, 3)).reshape(len(q), -1)
            s = a.sum(axis=1)
            f[q] = np.where(s > 0.0, (a*c).sum(axis=1)/np.where(s > 0.0, s, 1.0), 1.0)
        return f
