# -*- coding: utf-8 -*-
"""The ABAQUS deck for the Section 3.1 simple-shear test case.

    P. Cuong Nguyen, N. Aragon, I. Ryu, Int. J. Solids Struct. 307 (2025)
    113132, Section 3.1 / Fig. 5.

A rectangular body sheared by exactly one Burgers vector while a single
edge dislocation glides through its middle.  The point of the case is
that the two cancel: after the dislocation has swept the whole plane the
plastic shear it leaves behind is exactly the applied shear, so a correct
model ends with NO residual stress.  Anything left over is error.

    body      Lx x Ly x Lz, C3D8R of edge h (the paper uses h = 0.5 b)
    slip      plane y = 0 through the middle, line along z
    b         along -x, opposite the glide direction (+x), as the paper has it
    bottom    y = -Ly/2 held in x and y
    top       y = +Ly/2 given u_x = |b| through an amplitude, u_y = 0
    ends      z held, so this is plane strain

Three things Fig. 5 reads off this case:

    (c)  with and without plastic spin   -> PROPS(3) = 1 or 0
    (d)  r_tol swept                     -> EffSlip on the driver
         the shear strain inside the plastic volume falls as r_tol grows,
         but the shear DISPLACEMENT stays b.  That is Equ. (12).

PROPS(3) is the plastic-spin switch.  The production VUMAT ignores
PROPS(3..4) entirely; the gated copy made by make_nospin_vumat.py reads
it.  Decks written here pass it explicitly so the A/B differs by one
number and not by a binary.

    python make_shear_deck.py --out shear.inp --spin 1

    (11/26/2026, junho)
"""
import argparse
import sys

import numpy as np

E_GOLD = 79000.0        # MPa, as the VUMAT reads PROPS(1)
NU_GOLD = 0.4150
DENSITY = 1.573e-21
STEP_TIME = 3.0e-05


def build(lx, ly, lz, h):
    """A structured hex grid on [-lx/2, lx/2] x [-ly/2, ly/2] x [-lz/2, lz/2]."""
    nx, ny, nz = [max(1, int(round(L / h))) for L in (lx, ly, lz)]
    xs = np.linspace(-0.5 * lx, 0.5 * lx, nx + 1)
    ys = np.linspace(-0.5 * ly, 0.5 * ly, ny + 1)
    zs = np.linspace(-0.5 * lz, 0.5 * lz, nz + 1)

    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing='ij')
    # node id = i + j*(nx+1) + k*(nx+1)*(ny+1)
    nodes = np.stack([gx.transpose(2, 1, 0).ravel(),
                      gy.transpose(2, 1, 0).ravel(),
                      gz.transpose(2, 1, 0).ravel()], axis=1)

    def nid(i, j, k):
        return i + j * (nx + 1) + k * (nx + 1) * (ny + 1)

    elems = np.empty((nx * ny * nz, 8), dtype=np.int64)
    e = 0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                elems[e] = [nid(i, j, k), nid(i + 1, j, k),
                            nid(i + 1, j + 1, k), nid(i, j + 1, k),
                            nid(i, j, k + 1), nid(i + 1, j, k + 1),
                            nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
                e += 1
    return nodes, elems, (nx, ny, nz)


# Faces of a C3D8R in ABAQUS node order, each wound so its normal points
# OUT of the element.  Getting these backwards flips the sign of every
# volume, which reads as "the mesh is inverted" when it is not; the
# self-test below is there so that cannot pass silently again.
_FACES_OUT = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
              (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]


def hex_volume(p):
    """Volume of one hex by the divergence theorem over its 12 triangles."""
    v = 0.0
    for f in _FACES_OUT:
        c = p[list(f)].mean(axis=0)
        for a in range(4):
            q1, q2 = p[f[a]], p[f[(a + 1) % 4]]
            v += np.dot(np.cross(q1 - c, q2 - c), c) / 6.0
    return v


def _check_hex_volume():
    """A unit cube in ABAQUS order has volume +1."""
    cube = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                     [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
    v = hex_volume(cube)
    if abs(v - 1.0) > 1e-12:
        sys.exit('hex_volume self-test failed: unit cube gave %r' % v)


def write(path, nodes, elems, lx, ly, lz, burg, spin, ramp):
    tol = 1e-6 * max(lx, ly, lz)
    ymin = np.where(np.abs(nodes[:, 1] + 0.5 * ly) < tol)[0]
    ymax = np.where(np.abs(nodes[:, 1] - 0.5 * ly) < tol)[0]
    zmin = np.where(np.abs(nodes[:, 2] + 0.5 * lz) < tol)[0]
    zmax = np.where(np.abs(nodes[:, 2] - 0.5 * lz) < tol)[0]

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
        f.write('** Section 3.1: simple shear by one edge dislocation\n')
        f.write('** box %g x %g x %g, %d nodes, %d C3D8R\n'
                % (lx, ly, lz, len(nodes), len(elems)))
        f.write('** top sheared by |b| = %g while the dislocation sweeps '
                'the plane y = 0\n' % abs(burg))
        f.write('** plastic spin: %s  (PROPS(3))\n'
                % ('ON' if spin else 'OFF'))
        f.write('** made by make_shear_deck.py (11/26/2026, junho)\n')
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
        nset(f, 'YMIN', ymin, 'Part-1-1')
        nset(f, 'YMAX', ymax, 'Part-1-1')
        nset(f, 'ZMIN', zmin, 'Part-1-1')
        nset(f, 'ZMAX', zmax, 'Part-1-1')
        f.write('*End Assembly\n')
        f.write('**\n** AMPLITUDE\n**\n')
        f.write('** the shear is put on while the dislocation crosses, then '
                'held\n')
        f.write('*Amplitude, name=Amp-shear\n')
        f.write('0., 0., %g, 1., %g, 1.\n' % (ramp, STEP_TIME))
        f.write('**\n** MATERIALS\n**\n')
        f.write('*Material, name=Material-1\n')
        f.write('*Density\n %s,\n' % DENSITY)
        f.write('*Depvar\n     32,\n')
        f.write('*User Material, constants=4\n%s, %s, %s, 0.\n'
                % (E_GOLD, NU_GOLD, float(spin)))
        f.write('*CHARACTERISTIC LENGTH, DEFINITION=USER, COMPONENTS=1\n')
        f.write('** ----------------------------------------------------\n')
        f.write('**\n** STEP: Step-1\n**\n')
        f.write('*Step, name=Step-1, nlgeom=YES\n')
        f.write('*Dynamic, Explicit\n, %s\n' % STEP_TIME)
        f.write('*Bulk Viscosity\n0.06, 1.2\n')
        f.write('*Fixed Mass Scaling, dt=1e-09, type=below min\n')
        f.write('**\n** BOUNDARY CONDITIONS\n**\n')
        f.write('** plane strain\n')
        f.write('*Boundary\nZMIN, 3, 3\nZMAX, 3, 3\n')
        f.write('** bottom held\n')
        f.write('*Boundary\nYMIN, 1, 2\n')
        f.write('** top sheared by one Burgers vector\n')
        f.write('*Boundary, amplitude=Amp-shear\nYMAX, 1, 1, %.8e\n'
                % abs(burg))
        f.write('*Boundary\nYMAX, 2, 2\n')
        f.write('**\n** OUTPUT REQUESTS\n**\n')
        f.write('*Restart, write, number interval=1, time marks=NO\n')
        f.write('*Output, field, variable=PRESELECT\n')
        f.write('*Element Output, directions=YES\nS, SDV, LE\n')
        f.write('*Output, history, variable=PRESELECT\n')
        f.write('*End Step\n')

    return dict(ymin=len(ymin), ymax=len(ymax),
                zmin=len(zmin), zmax=len(zmax))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lx', type=float, default=40.0, help='b')
    ap.add_argument('--ly', type=float, default=20.0, help='b')
    ap.add_argument('--lz', type=float, default=4.0, help='b')
    ap.add_argument('--h', type=float, default=0.5, help='element edge, b')
    ap.add_argument('--burg', type=float, default=1.0,
                    help='|b|; the top is sheared by this much')
    ap.add_argument('--spin', type=int, default=1, choices=[0, 1],
                    help='plastic spin, written to PROPS(3)')
    ap.add_argument('--ramp', type=float, default=2.0e-6,
                    help='seconds over which the shear is applied; set it '
                         'to the time the glide takes (N_STEP * DT)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    if a.ramp >= STEP_TIME:
        sys.exit('ramp must be shorter than the step time %g' % STEP_TIME)

    _check_hex_volume()
    nodes, elems, (nx, ny, nz) = build(a.lx, a.ly, a.lz, a.h)
    vols = np.array([hex_volume(nodes[c]) for c in elems[:200]])
    print('  grid %d x %d x %d  ->  %d nodes, %d elements'
          % (nx, ny, nz, len(nodes), len(elems)))
    print('  element edge %.3f b   smallest volume %.4e b^3   '
          'any non-positive: %s'
          % (a.h, vols.min(), 'YES' if vols.min() <= 0 else 'no'))
    print('  body volume %.6e vs lx*ly*lz %.6e'
          % (len(elems) * a.h ** 3, a.lx * a.ly * a.lz))

    d = write(a.out, nodes, elems, a.lx, a.ly, a.lz, a.burg, a.spin, a.ramp)
    print('  wrote %s' % a.out)
    print('  YMIN %d nodes, YMAX %d nodes, ZMIN %d, ZMAX %d'
          % (d['ymin'], d['ymax'], d['zmin'], d['zmax']))
    print('  shear %g b applied over %.3e s, held to %.3e s'
          % (a.burg, a.ramp, STEP_TIME))
    print('  plastic spin: %s   (PROPS(3) = %.1f)'
          % ('ON' if a.spin else 'OFF', float(a.spin)))
    mu = E_GOLD / (2.0 * (1.0 + NU_GOLD))
    print('  material: E = %g MPa, nu = %g  ->  mu = %.1f MPa'
          % (E_GOLD, NU_GOLD, mu))
    return 0


if __name__ == '__main__':
    sys.exit(main())
