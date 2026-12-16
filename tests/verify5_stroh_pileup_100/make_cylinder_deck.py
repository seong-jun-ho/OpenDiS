# -*- coding: utf-8 -*-
"""The ABAQUS deck for the Section 3.2 stress-field test case.

A cylinder along z, meshed by make_cylinder_mesh, with the boundary
conditions the paper uses and no applied load at all: the only thing that
deforms the body is the dislocation.

    edge   both ends held in z            -> plane strain, Equ. C4-C6
    screw  both ends held in x and y      -> anti-plane,   Equ. C1-C3

Those leave rigid-body modes, which an explicit solve will happily drift
along, so three more degrees of freedom are tied down at the far end --
at the axis and at one point on the rim, where the reactions are
essentially zero because a dislocation's own field carries no net force.

The cylinder may be short.  Both cases are independent of z by
construction, so the length only has to be enough to keep the ends away
from the arithmetic; 6 elements is plenty and keeps the mesh at ~20k
elements instead of ~160k.

Material and solver settings are copied from the cube deck that already
runs with the production VUMAT (gold: E = 79 GPa, nu = 0.415).

    python make_cylinder_deck.py --character edge --out cyl_edge.inp

    (11/18/2026, junho)
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cylinder_mesh import build, report, hex_volume     # noqa: E402

E_GOLD = 128640.0       # MPa, as the VUMAT reads PROPS(1)
NU_GOLD = 0.3400
DENSITY = 5.853e-22
STEP_TIME = 3.0e-05


def nearest(nodes, target, mask=None):
    d = np.linalg.norm(nodes - np.asarray(target, float), axis=1)
    if mask is not None:
        d = np.where(mask, d, np.inf)
    return int(np.argmin(d))


def write(path, nodes, elems, R, L, character):
    zlo, zhi = -0.5 * L, 0.5 * L
    tol = 1e-6 * max(L, R)
    zmin = np.where(np.abs(nodes[:, 2] - zlo) < tol)[0]
    zmax = np.where(np.abs(nodes[:, 2] - zhi) < tol)[0]
    on_zmax = np.zeros(len(nodes), bool)
    on_zmax[zmax] = True
    # (11/18/2026, junho) Both restraint points sit on the rim, as far from
    # the core as the body allows.  An earlier version used the node
    # nearest the axis, which is where the dislocation ends up -- its
    # reaction would have landed on top of the field being measured.
    rim_a = nearest(nodes, (R, 0.0, zhi), on_zmax)
    rim_b = nearest(nodes, (-R, 0.0, zhi), on_zmax)

    def nset(f, name, ids, instance=None):
        head = '*Nset, nset=%s' % name
        if instance:
            head += ', instance=%s' % instance
        f.write(head + '\n')
        ids = np.asarray(ids) + 1
        for i in range(0, len(ids), 16):
            f.write(', '.join('%d' % v for v in ids[i:i + 16]) + '\n')

    with open(path, 'w') as f:
        f.write('*Heading\n')
        f.write('** Section 3.2: the stress field of one straight %s '
                'dislocation\n' % character)
        f.write('** cylinder R=%g L=%g, %d nodes, %d C3D8R\n'
                % (R, L, len(nodes), len(elems)))
        f.write('** no applied load - the dislocation is the only thing '
                'that deforms it\n')
        f.write('** made by make_cylinder_deck.py (11/18/2026, junho)\n')
        f.write('*Preprint, echo=NO, model=NO, history=NO, contact=NO\n')
        f.write('**\n*Part, name=Part-1\n')
        f.write('*Node\n')
        for i, p in enumerate(nodes):
            f.write('%d, %.8e, %.8e, %.8e\n' % (i + 1, p[0], p[1], p[2]))
        f.write('*Element, type=C3D8R\n')
        for i, c in enumerate(elems):
            f.write('%d, ' % (i + 1)
                    + ', '.join('%d' % (v + 1) for v in c) + '\n')
        f.write('*Nset, nset=Set-1, generate\n1, %d, 1\n' % len(nodes))
        f.write('*Elset, elset=Set-1, generate\n1, %d, 1\n' % len(elems))
        f.write('** Section: Section-1\n')
        f.write('*Solid Section, elset=Set-1, material=Material-1\n,\n')
        f.write('*End Part\n**\n')
        f.write('*Assembly, name=Assembly\n')
        f.write('*Instance, name=Part-1-1, part=Part-1\n*End Instance\n')
        nset(f, 'ZMIN', zmin, 'Part-1-1')
        nset(f, 'ZMAX', zmax, 'Part-1-1')
        nset(f, 'RIMA', [rim_a], 'Part-1-1')
        nset(f, 'RIMB', [rim_b], 'Part-1-1')
        f.write('*End Assembly\n')
        f.write('**\n** MATERIALS\n**\n')
        f.write('*Material, name=Material-1\n')
        f.write('*Density\n %s,\n' % DENSITY)
        f.write('*Depvar\n     32,\n')
        f.write('*User Material, constants=4\n%s, %s, 1., 0.\n'
                % (E_GOLD, NU_GOLD))
        f.write('*CHARACTERISTIC LENGTH, DEFINITION=USER, COMPONENTS=1\n')
        f.write('** ----------------------------------------------------\n')
        f.write('**\n** STEP: Step-1\n**\n')
        f.write('*Step, name=Step-1, nlgeom=YES\n')
        f.write('*Dynamic, Explicit\n, %s\n' % STEP_TIME)
        f.write('*Bulk Viscosity\n0.06, 1.2\n')
        f.write('*Fixed Mass Scaling, dt=1e-09, type=below min\n')
        f.write('**\n** BOUNDARY CONDITIONS\n**\n')
        if character == 'edge':
            f.write('** plane strain: no z displacement on either end\n')
            f.write('*Boundary\nZMIN, 3, 3\nZMAX, 3, 3\n')
            f.write('** and three more, out on the rim, to stop the body '
                    'sliding and spinning about z\n')
            f.write('*Boundary\nRIMA, 1, 2\nRIMB, 2, 2\n')
        elif character == 'screw':
            f.write('** anti-plane: the ends may only move along z\n')
            f.write('*Boundary\nZMIN, 1, 2\nZMAX, 1, 2\n')
            f.write('** and one more, out on the rim, to stop it sliding '
                    'along z\n')
            f.write('*Boundary\nRIMA, 3, 3\n')
        else:
            sys.exit('character must be edge or screw')
        f.write('**\n** OUTPUT REQUESTS\n**\n')
        f.write('*Restart, write, number interval=1, time marks=NO\n')
        f.write('*Output, field, variable=PRESELECT\n')
        f.write('*Output, history, variable=PRESELECT\n')
        f.write('*End Step\n')

    return dict(zmin=len(zmin), zmax=len(zmax),
                rim_a=nodes[rim_a].tolist(), rim_b=nodes[rim_b].tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--R', type=float, default=1200.0)
    ap.add_argument('--L', type=float, default=300.0)
    ap.add_argument('--h', type=float, default=50.0)
    ap.add_argument('--hz', type=float, default=None)
    ap.add_argument('--n-sq', type=int, default=None,
                    help='cells across the middle square; the default puts '
                         'about one element of h on the outer circle')
    ap.add_argument('--character', default='edge', choices=['edge', 'screw'])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    nodes, elems, info = build(a.R, a.L, a.h, a.n_sq, hz=a.hz)
    report(nodes, elems, a.R, a.L, info)
    d = write(a.out, nodes, elems, a.R, a.L, a.character)
    print('  wrote %s  (%s)' % (a.out, a.character))
    print('  ZMIN %d nodes, ZMAX %d nodes' % (d['zmin'], d['zmax']))
    print('  RIMA at %s, RIMB at %s'
          % (np.round(d['rim_a'], 2).tolist(),
             np.round(d['rim_b'], 2).tolist()))
    mu = E_GOLD / (2.0 * (1.0 + NU_GOLD))
    print('  material: E = %g MPa, nu = %g  ->  mu = %.1f MPa'
          % (E_GOLD, NU_GOLD, mu))
    return 0


if __name__ == '__main__':
    sys.exit(main())
