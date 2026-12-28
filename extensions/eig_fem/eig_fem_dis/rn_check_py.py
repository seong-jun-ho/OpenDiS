# -*- coding: utf-8 -*-
"""rn_check on the Python side.  (12/22/2026, junho)

Until now the FEM kernel (VUMAT / UMAT) decided, at every exchange, what happens to each dislocation node and wrote
it to rn_check%04d.txt; apply_rn_check only applied it.  The kernel's rules (UMAT_DDM_standard.for
ddm_write_outputs, the same as the VUMAT's vucharlength block):

  1  each node of rn_matrix.txt is looked up in the mesh: the first element whose box holds it and whose linearised
     natural coordinates (CAL_shapefunc8, about the element centre) are all within shape_fn_tol_rn (1.15)
  2  found, not flag 6          -> row  id flag 0 0 0
  3  found, flag 6              -> row  id 6 <old position>     (the start of the step: frozen, cannot come back in)
  4  not found, flag 6, one arm -> pulled along its arm: the line neighbour -> node, cut with the 24 face planes of
                                   the NEIGHBOUR's element (only if that element is a surface element); the cut
                                   nearest the arm's middle; dropped if it flips, lengthens or shortens the arm
                                   below 80 b
  5  not found, flag 6, 2+ arms -> row  id 6 <old position>
  6  not found, not flag 6      -> no row (the absence is the signal: apply_rn_check makes it flag 6)
  7  4 found nothing            -> no row (the node stays where it is)

Rule 4 only sees one element: the neighbour's.  The VUMAT also only sees the elements of the block it is called
for.  When the arm leaves the body through another element, or the surface is curved, the cut is on the wrong
plane.  Here the whole mesh is at hand, so rule 4 can follow the arm to where it really leaves the mesh.

  RnCheck(folder).legacy(...)  the kernel's rules, as they are (to check this file against the kernel, row by row)
  RnCheck(folder).rows(...)    the same, with rule 4 replaced by the exit point of the arm (what is applied);
                               min_arm_new sets its minimum new arm (the driver passes 0: no 80 b rule, 12/22 --
                               an arm shorter than minseg is merged by remesh at the next step)

Both return {row id: (flag, xyz)} in the form ProdProtocol.read_rn_check returns.  Inputs are the very files the
kernel read in that exchange (rn_matrix.txt, Data_segs.txt) and the mesh files it reads (OriginalCoordNodes.txt,
surface_elements.txt).  Damage (12/23): set_deleted() takes the elements the damage UMAT deleted
(Deleted_elements0001.txt); they are not searched (as the kernel's find_element), not inside, and the free surface
is that of the elements left.  Not yet: the dualPhase kernel's flag 7 inside a second phase -- the driver keeps the
kernel's rows for it.
"""
import os

import numpy as np

from .inside_mesh import InsideMesh

# face corner lists of a C3D8, in the order Find_Projection tries them (1-based in the Fortran)
_FACES = ((0, 1, 2, 3), (0, 3, 7, 4), (0, 1, 5, 4), (2, 3, 7, 6), (1, 2, 6, 5), (4, 5, 6, 7))
# the four planes Find_Intersection_Surface tries per face: corners (1,2,3) (1,2,4) (1,3,4) (2,3,4)
_TRI = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))


def _linear_inverse(X):
    """CAL_shapefunc8 for every element: the inverse of the 3x3 basis xv (columns = the three half-axis vectors)"""
    xv = np.empty((len(X), 3, 3))
    xv[:, :, 0] = 0.125*(X[:, 1] + X[:, 2] + X[:, 5] + X[:, 6] - X[:, 0] - X[:, 3] - X[:, 4] - X[:, 7])
    xv[:, :, 1] = 0.125*(X[:, 2] + X[:, 3] + X[:, 6] + X[:, 7] - X[:, 0] - X[:, 1] - X[:, 4] - X[:, 5])
    xv[:, :, 2] = 0.125*(X[:, 4] + X[:, 5] + X[:, 6] + X[:, 7] - X[:, 0] - X[:, 1] - X[:, 2] - X[:, 3])
    return np.linalg.inv(xv)


def read_rn_matrix(path):
    with open(path) as f:
        n = int(f.readline().split()[0])
        d = np.loadtxt(f, ndmin=2) if n else np.empty((0, 6))
    d = d.reshape(-1, 6)[:n]
    return d[:, 0].astype(int), d[:, 1].astype(int), d[:, 2].astype(int), d[:, 3:6].copy()


def read_final_segs(path):
    """(ids (m,2), old1, old2, new1, new2) of the last n_segment_final rows of Data_segs.txt, as the kernel slices them"""
    with open(path) as f:
        h = f.readline().split()
        n, nf = int(float(h[0])), int(float(h[1]))
        d = np.loadtxt(f, ndmin=2) if n else np.empty((0, 23))
    d = d.reshape(-1, 23)[:n]
    d = d[n - nf:] if nf > 0 else d[:0]
    return d[:, 0:2].astype(int), d[:, 2:5], d[:, 5:8], d[:, 8:11], d[:, 11:14]


class RnCheck:
    def __init__(self, folder=None, tol_rn=1.15, min_arm=80.0, X=None, surf=None, min_arm_new=None, glide=False):
        """folder holding OriginalCoordNodes.txt and surface_elements.txt, or the arrays X (n, 8, 3) and surf (n,)"""
        self.folder = folder
        if X is None:
            d = np.loadtxt(os.path.join(folder, 'OriginalCoordNodes.txt'), ndmin=2)
            X = d[:, 1:25].reshape(len(d), 8, 3)
            surf = np.loadtxt(os.path.join(folder, 'surface_elements.txt'), ndmin=2)[:, 1]
        self.X = np.asarray(X, float).reshape(-1, 8, 3)
        self.surf = np.asarray(surf).astype(int)
        assert len(self.surf) == len(self.X), 'surface_elements.txt and OriginalCoordNodes.txt differ in length'
        self.C = self.X.mean(axis=1)
        self.lo, self.hi = self.X.min(axis=1), self.X.max(axis=1)
        self.inv = _linear_inverse(self.X)
        self.tol_rn, self.min_arm = float(tol_rn), float(min_arm)
        # (12/22) the kernel's 80 b stays for legacy(); the new rule may use another (DDM_RN_MINARM)
        self.min_arm_new = self.min_arm if min_arm_new is None else float(min_arm_new)
        # (12/22) surface glide: surface nodes move along the surface between exchanges, so rules 3 and 5 put them on
        # the nearest surface point instead of back at the start of the step (which would undo the glide)
        self.glide = bool(glide)
        self.surface = None
        self.pulled_info = {}                       # rows(): id -> (neighbour id, new arm length)
        self.mesh = InsideMesh(self.X)            # true (trilinear) inside test, for the exit point
        self.dead = np.zeros(len(self.X), bool)    # (12/23) elements deleted by damage
        ext = (self.hi - self.lo)
        self.h = min(0.05*float(np.median(ext[ext > 0])), 0.5) if np.any(ext > 0) else 0.5   # march step: 1/20 element, at most 0.5 b
        from scipy.spatial import cKDTree
        self.tree = cKDTree(self.C)
        self.reach = float(np.linalg.norm(self.X - self.C[:, None], axis=2).max())

    # ------------------------------------------------------------------ rule 1
    def find_element(self, P, tol=None):
        """index+1 of the first element (file order) holding each point, the kernel's find_element; 0 if none"""
        tol = self.tol_rn if tol is None else tol
        P = np.asarray(P, float).reshape(-1, 3)
        out = np.zeros(len(P), int)
        for i, p in enumerate(P):
            c = np.sort(np.asarray(self.tree.query_ball_point(p, self.reach*(1 + 1e-9)), int))
            if not len(c):
                continue
            c = c[~(np.any(self.hi[c] < p, axis=1) | np.any(self.lo[c] > p, axis=1))]
            c = c[~self.dead[c]]                                     # the kernel: IF (alive(k) == 0) CYCLE
            if not len(c):
                continue
            eta = np.einsum('kij,kj->ki', self.inv[c], p - self.C[c])
            ok = np.all(np.abs(eta) <= tol, axis=1)
            if ok.any():
                out[i] = c[np.argmax(ok)] + 1
        return out

    # ------------------------------------------------------------------ rule 4, as the kernel does it
    @staticmethod
    def find_projection(xx, a, b):
        """Find_Projection: the line a -> b cut with 24 planes (6 faces x 4 corner triples) of element xx (8, 3);
        the cut nearest the middle of a, b.  The first plane wins a tie, as the Fortran's strict '>'."""
        best, dmin, first = np.zeros(3), None, True
        v, m = b - a, 0.5*(a + b)
        for f in _FACES:
            for t in _TRI:
                p1, p2, p3 = xx[f[t[0]]], xx[f[t[1]]], xx[f[t[2]]]
                nrm = np.cross(p2 - p1, p3 - p1)
                rn = float(v @ nrm)
                if abs(rn) > 0.0:
                    q = a + (float((p1 - a) @ nrm)/rn)*v
                    dist = float(np.linalg.norm(q - m))
                else:
                    q, dist = np.zeros(3), 1.0e9
                if first or dmin > dist:
                    best, dmin, first = q, dist, False
        return best

    def _accept(self, proj, a, b, min_arm=None):
        dot = float((proj - a) @ (b - a))
        sl, nl = float(np.linalg.norm(b - a)), float(np.linalg.norm(proj - a))
        return not (dot <= 0.0 or nl > sl or nl < (self.min_arm if min_arm is None else min_arm))

    # ------------------------------------------------------------------ rule 4, new
    def exit_point(self, a, b, inward=1.0e-3):
        """the first point where the line a -> b leaves the mesh (true element shapes, whole mesh), taken
        `inward` b inside; None when a itself is not inside, or when the true shapes hold the whole line (the
        kernel's linearised test called b outside, a distorted element does not)"""
        L = float(np.linalg.norm(b - a))
        if L <= 0.0:
            return None
        n = max(2, int(np.ceil(L/self.h)) + 1)
        t = np.linspace(0.0, 1.0, n)
        inside = self.mesh.contains(a[None] + t[:, None]*(b - a)[None], tol=1.0e-9)
        if not inside[0]:
            return None
        if inside.all():
            return None                                  # never leaves: nothing to pull back to
        k = int(np.argmin(inside))                       # first sample outside
        lo, hi = t[k - 1], t[k]
        for _ in range(60):
            mid = 0.5*(lo + hi)
            if self.mesh.contains((a + mid*(b - a))[None], tol=1.0e-9)[0]:
                lo = mid
            else:
                hi = mid
            if (hi - lo)*L < 0.1*inward:
                break
        return a + max(lo - inward/L, 0.0)*(b - a)

    # ------------------------------------------------------------------ all rules
    def _rules(self, rn_path, segs_path, new_rule4):
        ids, flags, nnbr, R = read_rn_matrix(rn_path)
        sid, o1, o2, n1, n2 = read_final_segs(segs_path)
        el = self.find_element(R)
        el_of = {}
        for i, e in zip(ids, el):
            el_of.setdefault(int(i), int(e))             # node_el: the first rn_matrix row with that id
        first = {}                                       # first final segment holding each node id
        for s, (p, q) in enumerate(sid):
            first.setdefault(int(p), (s, 0))
            first.setdefault(int(q), (s, 1))
        out, why = {}, {}
        if new_rule4:
            self.pulled_info = {}
        for k in range(len(ids)):
            i, fl = int(ids[k]), int(flags[k])
            old = np.zeros(3)
            if fl == 6 and i in first:
                s, end = first[i]
                old = (o1 if end == 0 else o2)[s].copy()
            if el[k] > 0:
                if new_rule4 and self.glide and fl == 6:
                    q = self._snap(R[k])
                    if q is not None:
                        out.setdefault(i, (6, q))
                        why.setdefault(i, 'found_snap')
                        continue
                out.setdefault(i, (fl, old))
                why.setdefault(i, 'found_old' if fl == 6 else 'found')
                continue
            if fl != 6:
                why.setdefault(i, 'left')
                continue
            proj = np.zeros(3)
            if nnbr[k] <= 1:
                if i in first:
                    s, end = first[i]
                    if end == 0:
                        nid, nb, a, b = int(sid[s, 1]), el_of.get(int(sid[s, 1]), 0), n2[s], n1[s]
                    else:
                        nid, nb, a, b = int(sid[s, 0]), el_of.get(int(sid[s, 0]), 0), n1[s], n2[s]
                    if nb > 0:
                        if new_rule4:
                            q = self.exit_point(a, b)
                            if q is not None and self._accept(q, a, b, self.min_arm_new):
                                proj = q
                                self.pulled_info.setdefault(i, (nid, float(np.linalg.norm(q - a))))
                        elif self.surf[nb - 1] >= 1:
                            q = self.find_projection(self.X[nb - 1], a, b)
                            if self._accept(q, a, b):
                                proj = q
                tag = 'pulled'
            else:
                proj, tag = old, 'multi_old'
                if new_rule4 and self.glide:
                    q = self._snap(R[k])
                    if q is not None:
                        proj, tag = q, 'multi_snap'
            if np.any(np.abs(proj) > 0.0):
                out.setdefault(i, (6, proj))
                why.setdefault(i, tag)
            else:
                why.setdefault(i, 'stays')
        return out, why

    def set_deleted(self, ids):
        """(12/23/2026) elements deleted by damage, 1-based numbers (Deleted_elements0001.txt of the damage UMAT):
        not searched, not inside, and the surface is that of the elements left.  True when the set changed."""
        dead = np.zeros(len(self.X), bool)
        ids = np.asarray(ids, int).ravel()
        dead[ids[(ids >= 1) & (ids <= len(dead))] - 1] = True
        if np.array_equal(dead, self.dead) or dead.all():
            return False
        self.dead = dead
        self.mesh = InsideMesh(self.X[~dead])
        self.surface = None
        return True

    def _snap(self, p):
        """nearest surface point for a surface node (glide), or None if it is more than half an element away"""
        if self.surface is None:
            from .surface_mesh import SurfaceMesh
            self.surface = SurfaceMesh(self.X[~self.dead])
        q = self.surface.project(np.asarray(p, float))
        return q if np.linalg.norm(q - p) <= 0.5*self.surface.size else None

    def legacy(self, rn_path=None, segs_path=None):
        return self._rules(rn_path or os.path.join(self.folder, 'rn_matrix.txt'),
                           segs_path or os.path.join(self.folder, 'Data_segs.txt'), False)

    def rows(self, rn_path=None, segs_path=None):
        return self._rules(rn_path or os.path.join(self.folder, 'rn_matrix.txt'),
                           segs_path or os.path.join(self.folder, 'Data_segs.txt'), True)


def compare(a, b, atol=1.0e-4, rtol=1.0e-7):
    """rows that differ between two {id: (flag, xyz)}: (id, what, a, b).  The kernel writes E16.8 (9 digits)."""
    d = []
    for i in sorted(set(a) | set(b)):
        if i not in a or i not in b:
            d.append((i, 'only_' + ('a' if i in a else 'b'), a.get(i), b.get(i)))
        elif a[i][0] != b[i][0]:
            d.append((i, 'flag', a[i], b[i]))
        else:
            x, y = np.asarray(a[i][1], float), np.asarray(b[i][1], float)
            if np.any(np.abs(x - y) > atol + rtol*np.abs(x)):
                d.append((i, 'xyz', a[i], b[i]))
    return d
