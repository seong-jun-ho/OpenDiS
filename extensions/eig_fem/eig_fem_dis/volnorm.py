"""Act-volume renormalisation for the eigenstrain deposit (gated, off by default).

The VUMAT spreads a segment's dyad over the elements whose centre falls in a
flat-ended cylinder of radius ``EffSlip`` about the segment, and divides by a
FIXED nominal cross-section (VUMAT:1085)::

    common_omega = t_step*PI*EffSlip*EffSlip/burgers

So whatever part of that cylinder lies outside the body is never deposited.
Within ``EffSlip`` of a free surface roughly half the cylinder is outside and
the Burgers content of the slip trace drops to about half (measured: 0.46-0.50
at 100 b from the surface, test22 edge50/edge100/edge200).

Doing the correction inside the VUMAT does not work: ABAQUS calls
``vucharlength`` in blocks (nblock = 144 here), so a sum taken there is a
partial sum, and normalising by it blows the deposit up (ABAQUS dies with
"excessive distortion" on the second step).  The whole mesh is only visible on
the Python side, so the correction belongs here: scaling a segment's dyad by
``(pi R^2 L) / (volume actually found)`` is exactly equivalent, because the
VUMAT's per-element increment is linear in the dyad.

Off unless the driver puts a VolNorm in ``state['_volnorm']``.

(2026-12-01, junho)
"""
import numpy as np


def _hex_volumes(xyz):
    """Element volumes, replicating CAL_element_volume (VUMAT:698-739).

    xyz : (nelem, 8, 3) nodal coordinates in ABAQUS C3D8 order.
    """
    # the routine's own reordering: 1 2 4 3 5 6 8 7
    n = xyz[:, [0, 1, 3, 2, 4, 5, 7, 6], :]
    a = n[:, 7] - n[:, 0]
    terms = (
        (n[:, 1] - n[:, 0], n[:, 3] - n[:, 5]),
        (n[:, 4] - n[:, 0], n[:, 5] - n[:, 6]),
        (n[:, 2] - n[:, 0], n[:, 6] - n[:, 3]),
    )
    v = np.zeros(len(xyz))
    for b, c in terms:
        v += np.abs(np.einsum('ij,ij->i', a, np.cross(b, c)))
    return v / 6.0


class VolNorm(object):
    """Per-segment scale factors that restore the clipped Burgers content."""

    MAX_SCALE = 4.0          # half a cylinder is 2.0; 4 is a generous ceiling

    def __init__(self, coordnodes_path, window=0):
        # window = 0 : one snapshot at the window midpoint (12/01 behaviour)
        # window = n : integrate over the handshake window with n samples,
        #              the way the VUMAT actually deposits (see _window_scale)
        self.window = int(window)
        raw = np.loadtxt(coordnodes_path, ndmin=2)
        if raw.shape[1] != 25:
            raise ValueError('%s: expected 25 columns (id + 8 nodes x 3), '
                             'got %d' % (coordnodes_path, raw.shape[1]))
        xyz = raw[:, 1:].reshape(-1, 8, 3)
        self.centre = xyz.mean(axis=1)        # C3D8R material point
        self.volume = _hex_volumes(xyz)
        self.nelem = len(xyz)
        print('volnorm: %d elements, total volume %.4e b^3, '
              'median element %.4e b^3'
              % (self.nelem, self.volume.sum(), np.median(self.volume)))

    def _found_volume(self, p1, p2, eff_slip):
        """Volume of the elements the VUMAT would find for this segment."""
        v = p2 - p1
        length = float(np.linalg.norm(v))
        if length <= 0.0:
            return 0.0, 0.0
        v = v / length
        m = self.centre - 0.5 * (p1 + p2)
        z = m @ v
        keep = np.abs(z) <= 0.5 * length
        if not keep.any():
            return 0.0, length
        perp = m[keep] - z[keep, None] * v
        r = np.linalg.norm(perp, axis=1)
        inside = r <= eff_slip
        return float(self.volume[keep][inside].sum()), length

    def _window_scale(self, r1, r2, r1o, r2o, eff_slip):
        """Scale that makes the window-integrated deposit equal its intent.

        Across the handshake window the VUMAT interpolates the segment ends
        old -> new (VUMAT:1104-1110), and at every increment deposits into
        the WHOLE elements whose centre lies in the cylinder about that
        interpolated segment, with a per-element amount that carries no L
        (common_omega, VUMAT:1085).  So, increment by increment,

            landed   ~ sum_s V_found(s)
            intended ~ sum_s pi EffSlip^2 L(s)

        and their ratio is exactly what a dyad scale has to undo (the
        per-element increment is linear in the dyad).  For a nucleated loop
        every old end sits at the loop centre, so L(s) grows 0 -> L and the
        midpoint snapshot used by window = 0 does not stand for the window;
        this is the version that does (counted, not fitted: nuc_axial.py
        reproduces the measured 1.324 / 0.956 / 1.041 with the same sum).
        """
        area = np.pi * eff_slip * eff_slip
        found_sum = 0.0
        nominal_sum = 0.0
        for s in (np.arange(self.window) + 0.5) / self.window:
            p1 = (1.0 - s) * r1o + s * r1
            p2 = (1.0 - s) * r2o + s * r2
            v, length = self._found_volume(p1, p2, eff_slip)
            found_sum += v
            nominal_sum += area * length
        return found_sum, nominal_sum

    def rescale(self, dyad, r1, r2, r1_old, r2_old, eff_slip):
        """Scale each segment's dyad so the deposited content survives clipping.

        The act volume follows the segment across the FEM window, so the
        window-mid position is used: p = (new + old)/2.
        """
        if eff_slip <= 0.0:
            return dyad, 'EffSlip = 0, nothing done'
        nominal_area = np.pi * eff_slip * eff_slip
        scale = np.ones(len(dyad))
        capped = 0
        empty = 0
        for i in range(len(dyad)):
            if not np.any(dyad[i]):
                continue                      # swept nothing
            if self.window > 0:
                found, nominal = self._window_scale(
                    np.asarray(r1[i], float), np.asarray(r2[i], float),
                    np.asarray(r1_old[i], float), np.asarray(r2_old[i], float),
                    eff_slip)
                if found <= 0.0 or nominal <= 0.0:
                    empty += 1
                    continue
                s = nominal / found
            else:
                p1 = 0.5 * (np.asarray(r1[i]) + np.asarray(r1_old[i]))
                p2 = 0.5 * (np.asarray(r2[i]) + np.asarray(r2_old[i]))
                found, length = self._found_volume(p1, p2, eff_slip)
                if found <= 0.0 or length <= 0.0:
                    empty += 1
                    continue
                s = nominal_area * length / found
            if s > self.MAX_SCALE:
                s = self.MAX_SCALE
                capped += 1
            scale[i] = s
        live = scale[scale != 1.0]
        info = ('%d/%d segments scaled, min %.3f mean %.3f max %.3f'
                % (len(live), len(dyad),
                   live.min() if len(live) else 1.0,
                   live.mean() if len(live) else 1.0,
                   live.max() if len(live) else 1.0))
        if capped:
            info += ', %d capped at %.1f' % (capped, self.MAX_SCALE)
        if empty:
            info += ', %d found no element' % empty
        return dyad * scale[:, None, None], info
