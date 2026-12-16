# -*- coding: utf-8 -*-
"""Linear interpolation of element stress at arbitrary points (segment midpoints).

Port of Shim's _interp_element_stress / _closest_on_triangle
(DD_MOOSE_test_cases_2026-12-02, code/scripts/run/labmgr.py:533-631), kept line
for line in what it computes:

  * Delaunay tetrahedra of the element centres, built once and cached
  * a point inside the hull: barycentric (linear) interpolation of the six
    components over its tetrahedron
  * a point outside the hull (the outer half-element layer, nearer the free
    surface than the outermost centres): no extrapolation -- moved to the
    nearest point of the hull surface (over the hull triangles touching the
    nearest centre), a hair inside, and interpolated there
  * degenerate tetrahedra / non-finite results -> NaN row; the caller keeps
    the element value for that point

Used by ProdProtocol.write_FEMSTRESS when interp=True (default off).

One-layer slabs (12/07): all centres in one plane -> the 3-D triangulation fails (QHull "initial simplex
is flat").  Shim's labmgr then keeps the element values; his verification scripts (fe_moose/cases/
*_force.py) interpolate in 2-D with LinearNDInterpolator.  Here: if the centres span (almost) nothing
along one axis, that axis is dropped and the same construction is done in 2-D (triangles; outside the
hull -> nearest point on the hull edges).  3-D meshes are unchanged.
"""
import numpy as np

_CACHE = {}


def _closest_on_triangle(p, a, b, c):
    """closest point to p on the triangle a b c (Ericson, Real-Time Collision Detection 5.1.5)"""
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = ab.dot(ap), ac.dot(ap)
    if d1 <= 0 and d2 <= 0:
        return a
    bp = p - b
    d3, d4 = ab.dot(bp), ac.dot(bp)
    if d3 >= 0 and d4 <= d3:
        return b
    vc = d1 * d4 - d3 * d2
    if vc <= 0 and d1 >= 0 and d3 <= 0:
        return a + ab * (d1 / (d1 - d3))
    cp = p - c
    d5, d6 = ab.dot(cp), ac.dot(cp)
    if d6 >= 0 and d5 <= d6:
        return c
    vb = d5 * d2 - d1 * d6
    if vb <= 0 and d2 >= 0 and d6 <= 0:
        return a + ac * (d2 / (d2 - d6))
    va = d3 * d6 - d5 * d4
    if va <= 0 and (d4 - d3) >= 0 and (d5 - d6) >= 0:
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)))
    den = 1.0 / (va + vb + vc)
    return a + ab * (vb * den) + ac * (vc * den)


def _closest_on_segment(p, a, b):
    ab = b - a
    t = np.clip((p - a).dot(ab) / max(ab.dot(ab), 1e-300), 0.0, 1.0)
    return a + t * ab


def interp_stress(points, centres, values):
    """points (M,3), centres (N,3), values (N,k) -> (M,k), NaN where not interpolable.

    Also returns the number of points that were outside the hull.
    """
    from scipy.spatial import Delaunay, cKDTree
    P = np.asarray(centres, dtype=float)
    V = np.asarray(values, dtype=float)
    X = np.array(points, dtype=float, ndmin=2)
    span = np.ptp(P, axis=0)
    flat = np.where(span < 1e-6 * span.max())[0]
    if len(flat) == 1:                                 # one-layer slab: interpolate in the plane of the centres
        keep = [k for k in range(3) if k != flat[0]]
        P, X = P[:, keep], X[:, keep]
    key = (P.shape, P.tobytes())
    if _CACHE.get('key') != key:
        _CACHE.clear()
        _CACHE['tri'] = Delaunay(P)
        _CACHE['key'] = key
    tri = _CACHE['tri']
    s = tri.find_simplex(X)
    out_ = np.where(s < 0)[0]
    if len(out_):
        if 'hull_of' not in _CACHE:
            hv = {}
            for f in tri.convex_hull:
                for v in f:
                    hv.setdefault(int(v), []).append(f)
            _CACHE['hull_of'] = hv
            _CACHE['kd'] = cKDTree(P)
        hv = _CACHE['hull_of']
        near = _CACHE['kd'].query(X[out_])[1]
        ctr = P.mean(axis=0)
        for q, iv in zip(out_, near):
            best, bd = P[iv], None
            for f in hv.get(int(iv), ()):
                c = (_closest_on_triangle(X[q], P[f[0]], P[f[1]], P[f[2]]) if len(f) == 3
                     else _closest_on_segment(X[q], P[f[0]], P[f[1]]))
                d = float(((c - X[q]) ** 2).sum())
                if bd is None or d < bd:
                    best, bd = c, d
            X[q] = best + 1e-9 * (ctr - best)        # a hair inside, so find_simplex accepts it
        s = tri.find_simplex(X)
    T = tri.transform[s]
    nd = P.shape[1]
    b3 = np.einsum('nij,nj->ni', T[:, :nd, :], X - T[:, nd, :])
    w = np.concatenate([b3, 1.0 - b3.sum(axis=1, keepdims=True)], axis=1)
    val = np.einsum('nk,nkc->nc', w, V[tri.simplices[s]])
    ok = (s >= 0) & np.isfinite(val).all(axis=1) & (w > -1e-6).all(axis=1)
    val[~ok] = np.nan
    return val, len(out_)


if __name__ == '__main__':
    # self-test: a linear field is reproduced exactly, inside and (on the hull) outside
    rng = np.random.default_rng(0)
    g = np.stack(np.meshgrid(*[np.arange(5.0)] * 3, indexing='ij'), -1).reshape(-1, 3) * 100 + 50
    A = rng.normal(size=(3, 6))
    f = lambda x: x @ A + 7.0
    pin = rng.uniform(60, 440, size=(200, 3))
    v, nout = interp_stress(pin, g, f(g))
    print('inside : max |err| = %.3e, outside = %d' % (np.abs(v - f(pin)).max(), nout))
    pout = np.array([[10.0, 200, 200], [490, 490, 490]])
    v, nout = interp_stress(pout, g, f(g))
    proj = np.clip(pout, 50, 450)
    print('outside: max |err vs value at hull| = %.3e, outside = %d' % (np.abs(v - f(proj)).max(), nout))
    # one layer (all z equal): 2-D path
    _CACHE.clear()
    g2 = g[g[:, 2] == 50.0]
    p2 = np.column_stack([rng.uniform(60, 440, size=(200, 2)), np.full(200, 50.0)])
    v, nout = interp_stress(p2, g2, f(g2))
    print('flat   : max |err| = %.3e, outside = %d' % (np.abs(v - f(p2)).max(), nout))
    po2 = np.array([[10.0, 200, 50], [490, 490, 50]])
    v, nout = interp_stress(po2, g2, f(g2))
    print('flat out: max |err vs value at hull| = %.3e, outside = %d' % (np.abs(v - f(np.clip(po2, 50, 450))).max(), nout))
