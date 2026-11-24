# -*- coding: utf-8 -*-
"""Does the compiled kernel give a different number from the numpy one?

The C-kernel run came out byte-identical to the run from before the library
was built, which is only consistent if 'batch' and 'vec' agree exactly on
this case's geometry.  The module docstring says they part company only for
near-parallel pairs, so that is plausible -- but plausible is not measured.

Pairs are drawn the way the case actually has them: segments a few hundred b
long on {111} planes with <110> Burgers vectors, inside a 1000 b box, which
is where the 48 starting segments live.  A parallel-pair sweep is run on top
of that, since that is where the two kernels are documented to differ.

    python kernel_ab.py

    (11/24/2026, junho)
"""
import os
import sys

import numpy as np

ROOT = os.path.expanduser('~/Codes/OpenDiS_new')
for _p in ('python', 'lib', 'core/pydis/python', 'extensions/eig_fem'):
    sys.path.append(os.path.join(ROOT, *_p.split('/')))

from pydis.calforce.compute_stress_force_analytic_paradis import (  # noqa
    compute_segseg_force_batch)
from pydis.calforce.compute_stress_force_analytic_python import (   # noqa
    python_segseg_force_vec)

MU, NU, A = 27.9152e9, 0.415, 0.1

B110 = np.array([[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1],
                 [0, 1, 1], [0, 1, -1]], float) / np.sqrt(2.0)


def report(name, P1, P2, P3, P4, B12, B34):
    fb = compute_segseg_force_batch(P1, P2, P3, P4, B12, B34, MU, NU, A)
    fv = python_segseg_force_vec(P1, P2, P3, P4, B12, B34, MU, NU, A)
    worst_abs, worst_rel, nexact = 0.0, 0.0, 0
    for b, v in zip(fb, fv):
        d = np.abs(b - v)
        s = np.maximum(np.abs(b), np.abs(v))
        worst_abs = max(worst_abs, float(d.max()))
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(s > 0, d / s, 0.0)
        worst_rel = max(worst_rel, float(np.nanmax(r)))
        nexact += int((b == v).all(axis=-1).sum())
    n = P1.shape[0] * 4
    print('  %-28s pairs %6d   bit-equal endpoints %6d / %6d   '
          'max |d| %.3e   max rel %.3e'
          % (name, P1.shape[0], nexact, n, worst_abs, worst_rel))


rng = np.random.default_rng(0)

# the case's own scale: segments inside a 1000 b box, a few hundred b long
n = 4000
P1 = rng.uniform(-500, 500, (n, 3))
dirs = rng.normal(size=(n, 3))
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
P2 = P1 + dirs * rng.uniform(50, 400, (n, 1))
P3 = rng.uniform(-500, 500, (n, 3))
dirs = rng.normal(size=(n, 3))
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
P4 = P3 + dirs * rng.uniform(50, 400, (n, 1))
B12 = B110[rng.integers(0, 6, n)]
B34 = B110[rng.integers(0, 6, n)]
report('random, case scale', P1, P2, P3, P4, B12, B34)

# exactly parallel, which is where the two are documented to part
n = 2000
P1 = rng.uniform(-500, 500, (n, 3))
t = rng.normal(size=(n, 3))
t /= np.linalg.norm(t, axis=1, keepdims=True)
P2 = P1 + t * 300.0
off = rng.normal(size=(n, 3))
off -= (off * t).sum(1, keepdims=True) * t
off /= np.linalg.norm(off, axis=1, keepdims=True)
P3 = P1 + off * rng.uniform(1, 300, (n, 1))
P4 = P3 + t * 300.0
B12 = B110[rng.integers(0, 6, n)]
B34 = B110[rng.integers(0, 6, n)]
report('exactly parallel', P1, P2, P3, P4, B12, B34)

# near-parallel, swept through the 1-c^2 range the docstring names
for eps in (1e-3, 1e-6, 1e-9, 1e-12):
    n = 1000
    P1 = rng.uniform(-500, 500, (n, 3))
    t = rng.normal(size=(n, 3))
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    P2 = P1 + t * 300.0
    p = rng.normal(size=(n, 3))
    p -= (p * t).sum(1, keepdims=True) * t
    p /= np.linalg.norm(p, axis=1, keepdims=True)
    t2 = t * np.sqrt(1.0 - eps) + p * np.sqrt(eps)
    off = rng.normal(size=(n, 3))
    off -= (off * t).sum(1, keepdims=True) * t
    off /= np.linalg.norm(off, axis=1, keepdims=True)
    P3 = P1 + off * rng.uniform(1, 300, (n, 1))
    P4 = P3 + t2 * 300.0
    B12 = B110[rng.integers(0, 6, n)]
    B34 = B110[rng.integers(0, 6, n)]
    report('near-parallel  1-c^2 = %.0e' % eps, P1, P2, P3, P4, B12, B34)
