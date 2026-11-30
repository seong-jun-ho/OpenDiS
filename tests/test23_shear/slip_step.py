# -*- coding: utf-8 -*-
"""Section 3.1, Eq. (12): the displacement across the plastic volume is b.

The paper's claim is that however fat the plastic volume is made, the jump in
displacement across it adds up to exactly one Burgers vector.  A larger r_tol
makes the transition gentler, not larger.  That is Fig. 5(d), and it is the
quantitative half of Section 3.1.

The measurement needs the displacement field, which the coupling's own
Output_nodes file does not carry -- that file holds undeformed coordinates -- so
it comes from the odb via dump_u_odb.py, written to ABAQUS/u_last.txt as

    x  y  z  ux  uy  uz

In this deck the slip plane is y = 0 and b is along x, so u_x(y) at one x is a
straight ramp (the applied elastic shear) with a step at y = 0 wherever the
dislocation has already passed.  Fitting a line to each side, outside the
smeared band, and extrapolating both back to y = 0 separates step from ramp.

Done column by column it gives step(x): a plateau at b behind the dislocation,
zero ahead of it, and the smeared core in between.  Since the dumped frame is
mid-sweep, one run carries both halves of the test.

    python slip_step.py <run dir> [<run dir> ...]

BAND sets the half-width excluded from the fits, as a multiple of r_tol
(default 2.0; the elements straddling r_tol are only partly painted, so
excluding exactly r_tol biases the step low).  BAND=sweep reports the whole
sensitivity curve instead, which is how that default was chosen.

    (11/27/2026, junho)
"""
import os
import sys

import numpy as np

Y_CUT = float(os.environ.get('Y_CUT', '8'))
X_EDGE = float(os.environ.get('X_EDGE', '16'))   # stay off the free ends
BAND_SWEEP = (1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0)


def read_u(path):
    d = np.loadtxt(path, ndmin=2)
    return d[:, :3], d[:, 3:6]


def step_at(y, ux, half_width, y_cut=Y_CUT):
    """Gap between the two one-sided linear fits, extrapolated to y = 0."""
    lo = (y < -half_width) & (y > -y_cut)
    hi = (y > +half_width) & (y < +y_cut)
    if lo.sum() < 6 or hi.sum() < 6:
        return np.nan
    _, a_lo = np.polyfit(y[lo], ux[lo], 1)
    _, a_hi = np.polyfit(y[hi], ux[hi], 1)
    return a_hi - a_lo


def profile(p, u, half_width):
    """step(x), one value per column of nodes."""
    xs = np.unique(np.round(p[:, 0], 4))
    xs = xs[np.abs(xs) <= X_EDGE]
    out = np.empty(len(xs))
    for i, x in enumerate(xs):
        m = np.abs(p[:, 0] - x) < 1e-4
        out[i] = step_at(p[m, 1], u[m, 0], half_width)
    return xs, out


def read_effslip(rd):
    """Pull the smearing radius out of the run's own log."""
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


def frame_time(path):
    """The odb time the dump came from, written there by dump_u_odb.py."""
    with open(path) as fh:
        head = fh.readline()
    if head.startswith('#') and 'frame_time' in head:
        return float(head.split('frame_time')[1].split()[0])
    return None


def disl_x(rd, t_frame):
    """Where the dislocation stood at the dumped frame.

    The driver logs every prescribed position in order, one per handshake of
    fixed length dt, so the frame's time picks the entry directly.  Counting a
    fraction of the whole log instead would run past the end of the glide into
    the settle steps and put the dislocation outside the box.
    """
    log = os.path.join(rd, 'run.log')
    xs, dt = [], None
    if os.path.isfile(log):
        with open(log) as fh:
            for line in fh:
                if 'step_integrate (prescribed)' in line and 'x =' in line:
                    try:
                        xs.append(float(line.split('x =')[1].split('b')[0]))
                        if dt is None and 'dt =' in line:
                            dt = float(line.split('dt =')[1].split()[0])
                    except (ValueError, IndexError):
                        pass
    if not xs or dt is None or t_frame is None:
        return xs[-1] if xs else 10.0
    i = int(round(t_frame / dt)) - 1
    return xs[max(0, min(len(xs) - 1, i))]


def main():
    runs = sys.argv[1:]
    if not runs:
        sys.exit(__doc__)
    band = os.environ.get('BAND', '2.0')

    rows = []
    for rd in runs:
        f = os.path.join(rd, 'ABAQUS', 'u_last.txt')
        if not os.path.isfile(f):
            print('%-20s  no u_last.txt (run dump_u_odb.py first)'
                  % os.path.basename(rd))
            continue
        p, u = read_u(f)
        rows.append((os.path.basename(rd), p, u, read_effslip(rd),
                     disl_x(rd, frame_time(f))))

    if band == 'sweep':
        print('step / b behind the dislocation, vs the half-width left out of '
              'the fits (in units of r_tol)')
        print('%-20s %6s  %s' % ('run', 'r_tol',
                                 ' '.join('%7.2f' % k for k in BAND_SWEEP)))
        for name, p, u, hw, xd in rows:
            vals = []
            for k in BAND_SWEEP:
                xs, st = profile(p, u, k * hw)
                vals.append(np.nanmean(st[xs < xd - 5.0]))
            print('%-20s %6.2f  %s'
                  % (name, hw, ' '.join('%7.4f' % v for v in vals)))
        print('')
        print('the curve should flatten once the partly painted elements are '
              'out of the fit; the plateau is the answer.')
        return 0

    k = float(band)
    print('fit excludes |y| < %.2f r_tol, fitted out to |y| < %.1f b' % (k, Y_CUT))
    print('%-20s %6s %7s %10s %10s %9s'
          % ('run', 'r_tol', 'x_disl', 'behind/b', 'ahead/b', 'spread'))
    for name, p, u, hw, xd in rows:
        xs, st = profile(p, u, k * hw)
        back = st[xs < xd - 5.0]
        fwd = st[xs > xd + 5.0]
        print('%-20s %6.2f %7.1f %10.4f %10.4f %9.4f'
              % (name, hw, xd, np.nanmean(back),
                 np.nanmean(fwd) if fwd.size else np.nan, np.nanstd(back)))
        np.savetxt(os.path.join(name if os.path.isdir(name) else '.',
                                'slip_step_profile.txt'),
                   np.column_stack([xs, st]), fmt='%.6e',
                   header='x[b]  step[b]   r_tol=%.2f  x_disl=%.1f' % (hw, xd))

    print('')
    print('behind: should be 1.0, and the same for every r_tol (Eq. 12).')
    print('ahead:  should be ~0 -- the dislocation has not got there yet.')
    print('spread: scatter of step(x) along the plateau.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
