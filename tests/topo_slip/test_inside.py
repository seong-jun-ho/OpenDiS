# -*- coding: utf-8 -*-
"""inside_mesh.py on shapes with known answers.  python3 test_inside.py   (no ABAQUS)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'extensions', 'eig_fem', 'eig_fem_dis'))
from inside_mesh import InsideMesh, _S

def grid(xs, ys, zs, skip=lambda c: False, warp=lambda q: q):
    out = []
    for i in range(len(xs)-1):
        for j in range(len(ys)-1):
            for k in range(len(zs)-1):
                lo, hi = np.array([xs[i], ys[j], zs[k]]), np.array([xs[i+1], ys[j+1], zs[k+1]])
                if not skip(.5*(lo+hi)):
                    out.append(warp(.5*(lo+hi) + .5*(hi-lo)*_S))
    return np.array(out, float)

g = np.linspace(-500, 500, 11)
box = InsideMesh(grid(g, g, g)); ok = True
hole = InsideMesh(grid(g, g, g, skip=lambda c: np.all(np.abs(c) < 100)))               # cube of 200 b cut out
def polar(q):                                                                          # r, angle, z -> a 24-sided prism
    return np.c_[q[:, 0]*np.cos(q[:, 1]), q[:, 0]*np.sin(q[:, 1]), q[:, 2]]
tube = InsideMesh(grid(np.linspace(100, 1000, 10), np.linspace(0, 2*np.pi, 25), np.linspace(-300, 300, 7), warp=polar))

def case(name, M, old, new, want, tol):
    global ok
    r3, r4, r1, r2 = [np.array([q], float) for q in (*old, *new)]
    f = M.fraction(r1, r2, r3, r4)[0]; good = abs(f-want) <= tol; ok &= bool(good)
    print('%-52s %.4f   exact %.4f   %s' % (name, f, want, 'OK' if good else 'FAIL'))

case('box: well inside', box, ([0, -50, 0], [0, 50, 0]), ([20, -50, 0], [20, 50, 0]), 1, 0)
case('box: along a face between elements', box, ([0, -50, 100], [0, 50, 100]), ([20, -50, 100], [20, 50, 100]), 1, 0)
case('box: on the surface itself', box, ([0, -50, 500], [0, 50, 500]), ([20, -50, 500], [20, 50, 500]), 1, 0)
case('box: crosses x = 500, a quarter inside', box, ([495, -50, 10], [495, 50, 10]), ([515, -50, 10], [515, 50, 10]), .25, .02)
case('box: all outside', box, ([505, -50, 10], [505, 50, 10]), ([525, -50, 10], [525, 50, 10]), 0, 0)
case('box: segment sticks out, moves along', box, ([470, 0, 10], [570, 0, 10]), ([470, 20, 10], [570, 20, 10]), .3, .02)
# triangle: fixed (400,0), moving end (500,0) -> (500,40) stays in; (500,0)->(540,40): the part beyond x = 500
case('box: one end fixed, the other leaves', box, ([500, 0, 10], [400, 0, 10]), ([540, 40, 10], [400, 0, 10]),
     1 - (40*40/2/1.4)/(100*40/2), .02)
case('pore: half the way into a 200 b hole', hole, ([-110, -30, 5], [-110, 30, 5]), ([-90, -30, 5], [-90, 30, 5]), .5, .02)
case('pore: passes right across it', hole, ([-150, -30, 5], [-150, 30, 5]), ([150, -30, 5], [150, 30, 5]), 100/300., 1/16.)      # 300 b in one step, 16 samples
R = 1000*np.cos(np.pi/24)                                                              # the flat of the 24-sided prism
a = np.pi/24; e, t = np.array([np.cos(a), np.sin(a), 0]), np.array([0, 0, 1.])
case('cylinder: leaves through the curved side', tube, (e*(R-10)-t*40, e*(R-10)+t*40), (e*(R+10)-t*40, e*(R+10)+t*40), .5, .02)
case('cylinder: inside its wall', tube, (e*500-t*40, e*500+t*40), (e*520-t*40, e*520+t*40), 1, 0)
small = np.linspace(0, 100, 11)
graded = InsideMesh(np.concatenate([grid(small, small, small), grid([100, 2000], [0, 100], [0, 100])]))      # 10 b next to 1900 b
case('graded: in the long element, next to small ones', graded, ([105, 20, 50], [105, 80, 50]), ([125, 20, 50], [125, 80, 50]), 1, 0)
rng = np.random.default_rng(3); P = rng.uniform(-620, 620, (200000, 3))
b = box.contains(P) != np.all(np.abs(P) <= 500, axis=1); h = hole.contains(P) != (np.all(np.abs(P) <= 500, axis=1) & ~np.all(np.abs(P) < 100, axis=1))
print('200000 random points: box %d wrong, pore %d wrong' % (b.sum(), h.sum())); ok &= not b.any() and not h.any()
print('ALL OK' if ok else 'FAILED'); sys.exit(0 if ok else 1)
