# -*- coding: utf-8 -*-
"""Section 3.1, Eq. (12): how much does the body slip when one dislocation passes?

The paper's claim is that the displacement across the plastic volume comes out
to exactly one Burgers vector no matter how fat that volume is made -- the
smearing radius r_tol spreads the eigenstrain over more elements, but the jump
it adds up to is fixed.  That is the quantitative content of Fig. 5(d), and it
is measurable from the deformed coordinates the coupling already writes.

ABAQUS/OriginalCoordNodes.txt holds, per element, the eight corner positions
before loading.  ABAQUS/Output_nodes0001.txt holds the same eight corners after
each handshake, one block of all elements per cycle, appended.  Subtracting
gives the displacement field.

In this deck the slip plane is y = 0 and the Burgers vector is along x, so
u_x(y) is a ramp (the applied elastic shear) plus a step at y = 0 (the slip the
dislocation left).  Far from y = 0 on each side the ramp is all there is, so a
straight line fitted to each side and extrapolated back to y = 0 separates the
two: the gap between the two extrapolations is the step.

    python shear_slipstep.py <run dir> [<run dir> ...]

Coordinates in these files are already in units of b, so the step is reported
as a multiple of b directly.

    (11/27/2026, junho)
"""
import os
import sys

import numpy as np

N_CORNER = 8


def elem_corners(path, block=None, n_elem=None):
    """Return (ids, xyz) with xyz shaped (n_elem, 8, 3).

    `block` picks one appended cycle out of a file that holds several; the
    cycle count is len(file) / n_elem.  Pass block=-1 for the last one.
    """
    rows = np.loadtxt(path, usecols=range(1, 1 + 3 * N_CORNER), ndmin=2)
    ids = np.loadtxt(path, usecols=(0,), dtype=int, ndmin=1)
    if n_elem is None:
        n_elem = len(rows)
    n_block = len(rows) // n_elem
    if block is not None and n_block > 1:
        b = block % n_block
        sl = slice(b * n_elem, (b + 1) * n_elem)
        rows, ids = rows[sl], ids[sl]
    return ids, rows.reshape(len(rows), N_CORNER, 3), n_block


def align(ids0, xyz0, ids1, xyz1):
    """Put the two corner lists in the same element order.

    ABAQUS writes Output_nodes in its own internal element order, which is not
    the order OriginalCoordNodes was written in -- subtracting them as they sit
    pairs each element with a different one and the result is meaningless.
    """
    common = np.intersect1d(ids0, ids1)
    i0 = np.searchsorted(ids0[np.argsort(ids0)], common)
    i0 = np.argsort(ids0)[i0]
    i1 = np.searchsorted(ids1[np.argsort(ids1)], common)
    i1 = np.argsort(ids1)[i1]
    assert np.array_equal(ids0[i0], ids1[i1]), 'element id alignment failed'
    return xyz0[i0], xyz1[i1]


def node_table(xyz0, xyz1):
    """Collapse the per-element corner lists into unique nodes.

    A corner is shared by up to eight elements, so the same node shows up many
    times; keying on the rounded original position deduplicates it.
    """
    p0 = xyz0.reshape(-1, 3)
    p1 = xyz1.reshape(-1, 3)
    key = np.round(p0, 6)
    _, first = np.unique(key, axis=0, return_index=True)
    first.sort()
    return p0[first], p1[first] - p0[first]


def step_at(y, ux, half_width, y_cut):
    """Fit u_x = a + c*y on each side of the band and report the gap at y = 0.

    half_width   elements inside |y| < half_width are the smeared plastic
                 volume itself and are left out of both fits
    y_cut        only |y| < y_cut is fitted, to stay away from the
                 displacement-controlled surfaces
    """
    lo = (y < -half_width) & (y > -y_cut)
    hi = (y > +half_width) & (y < +y_cut)
    if lo.sum() < 10 or hi.sum() < 10:
        return None
    a_lo, c_lo = np.polyfit(y[lo], ux[lo], 1)[::-1]
    a_hi, c_hi = np.polyfit(y[hi], ux[hi], 1)[::-1]
    return a_hi - a_lo, c_lo, c_hi


def main():
    runs = sys.argv[1:]
    if not runs:
        sys.exit(__doc__)

    n_elem = int(os.environ.get('N_ELEM', '25600'))
    x_lo = float(os.environ.get('X_LO', '-10'))
    x_hi = float(os.environ.get('X_HI', '10'))
    y_cut = float(os.environ.get('Y_CUT', '8'))
    block = int(os.environ.get('BLOCK', '-1'))

    print('window: %.1f < x < %.1f, |y| < %.1f, cycle %s'
          % (x_lo, x_hi, y_cut, block))
    print('%-20s %6s %7s  %9s  %9s %9s'
          % ('run', 'cycles', 'nodes', 'step / b', 'slope-', 'slope+'))

    for rd in runs:
        ab = os.path.join(rd, 'ABAQUS')
        f0 = os.path.join(ab, 'OriginalCoordNodes.txt')
        f1 = os.path.join(ab, 'Output_nodes0001.txt')
        if not (os.path.isfile(f0) and os.path.isfile(f1)):
            print('%-20s  missing coordinate files' % os.path.basename(rd))
            continue

        ids0, xyz0, _ = elem_corners(f0, n_elem=n_elem)
        ids1, xyz1, n_block = elem_corners(f1, block=block, n_elem=n_elem)
        xyz0, xyz1 = align(ids0, xyz0, ids1, xyz1)

        p0, du = node_table(xyz0, xyz1)
        sel = (p0[:, 0] > x_lo) & (p0[:, 0] < x_hi)
        y, ux = p0[sel, 1], du[sel, 0]

        # half the band is excluded from the fit; r_tol is read back from the
        # run's own log so each run is judged against the radius it used
        hw = read_effslip(rd)
        out = step_at(y, ux, hw, y_cut)
        if out is None:
            print('%-20s  too few nodes outside the band' % os.path.basename(rd))
            continue
        step, c_lo, c_hi = out
        print('%-20s %6d %7d  %9.4f  %9.2e %9.2e'
              % (os.path.basename(rd), n_block, sel.sum(), step, c_lo, c_hi))

    print('')
    print('step / b should be 1.0 and should not move with r_tol (Eq. 12).')
    print('the two slopes are the elastic shear on each side; they should match.')
    return 0


def read_effslip(rd):
    """Pull the smearing radius out of the run log, defaulting to 1.6 b."""
    log = os.path.join(rd, 'run.log')
    if os.path.isfile(log):
        with open(log) as fh:
            for line in fh:
                # "+ box 40 x 20 x 4 b, plastic volume radius 1.60 b"
                if 'plastic volume radius' in line:
                    try:
                        return abs(float(line.split('radius')[-1].split()[0]))
                    except (ValueError, IndexError):
                        pass
    return 1.6


if __name__ == '__main__':
    sys.exit(main())
