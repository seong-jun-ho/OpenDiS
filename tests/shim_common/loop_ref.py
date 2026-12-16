"""Reference for the 3-D case of loop_make.py: circular prismatic loops (radius rho, b = b z, line sense +theta) coaxial
with an infinite isotropic cylinder of radius R, one loop every Lz along the axis.

Infinite-body field of one loop: Cai et al. (2006) non-singular line integral, core radius a (a -> 0: the classical field),
    s_ab = mu/(8 pi) INT [ (L x b)_a dx'_b + (L x b)_b dx'_a ] + mu/(4 pi (1-nu)) INT [ T_iab c_i - d_ab L.c ],  c = b x dx'
    L_i = d_i d_p d_p Ra = -2 R_i/Ra^3 - 3 a^2 R_i/Ra^5,   T_ijk = d_i d_j d_k Ra,   R = x - x',  Ra = sqrt(R^2 + a^2)
Image field of the cylinder surface: the tractions s_rr, s_rz of all loops on r = R are expanded in a Fourier series in
z and cancelled harmonic by harmonic with Love's axisymmetric solutions  phi = [A I0(kr) + B kr I1(kr)] sin kz ;
the k = 0 part is a uniform state s_rr = s_tt = p, s_zz = 2 nu p (no net elongation: the end planes do not move).

    python loop_ref.py test          self-checks
"""
import sys

import numpy as np
from scipy.special import ive

_GX, _GW = np.polynomial.legendre.leggauss(10)


def _theta_nodes(J=44):
    """Gauss nodes on panels graded towards theta = 0 (the field points are at azimuth 0): +-pi 2^-j"""
    e = np.concatenate([[0.0], np.pi * 2.0 ** (-np.arange(J, -1, -1.0))])
    t = np.concatenate([0.5 * (e[i] + e[i + 1]) + 0.5 * (e[i + 1] - e[i]) * _GX for i in range(len(e) - 1)])
    w = np.concatenate([0.5 * (e[i + 1] - e[i]) * _GW for i in range(len(e) - 1)])
    return np.concatenate([-t[::-1], t]), np.concatenate([w[::-1], w])


_TH, _TW = _theta_nodes()


def loop_stress(r, z, rho, a, mu, nu, chunk=4000, uniform=0):
    """stress (xx, yy, zz, yz, xz, xy) = (rr, tt, zz, tz, rz, rt) at the points (r, 0, z) of ONE loop in the plane z = 0
    in an infinite body; b = (0, 0, 1).  uniform = n: n equally spaced quadrature points (for points far from the line)."""
    r = np.atleast_1d(np.asarray(r, float)); z = np.atleast_1d(np.asarray(z, float)); r, z = np.broadcast_arrays(r, z)
    out = np.zeros((r.size, 6)); b = np.array([0.0, 0.0, 1.0])
    TH, TW = (2 * np.pi * np.arange(uniform) / uniform, np.full(uniform, 2 * np.pi / uniform)) if uniform else (_TH, _TW)
    xs = np.column_stack([rho * np.cos(TH), rho * np.sin(TH), np.zeros_like(TH)])
    dx = np.column_stack([-rho * np.sin(TH), rho * np.cos(TH), np.zeros_like(TH)]) * TW[:, None]
    c = np.cross(b, dx)                                                    # (q, 3)
    I = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    for s in range(0, r.size, chunk):
        P = np.column_stack([r.ravel()[s:s + chunk], np.zeros(len(r.ravel()[s:s + chunk])), z.ravel()[s:s + chunk]])
        Rv = P[:, None, :] - xs[None, :, :]; R2 = np.sum(Rv * Rv, axis=2); Ra = np.sqrt(R2 + a * a)
        L = Rv * (-2.0 / Ra ** 3 - 3.0 * a * a / Ra ** 5)[:, :, None]
        Lb = np.cross(L, b); Lc = np.sum(L * c[None], axis=2); Rc = np.sum(Rv * c[None], axis=2)
        for n, (i, j) in enumerate(I):
            t1 = Lb[:, :, i] * dx[None, :, j] + Lb[:, :, j] * dx[None, :, i]
            T = -(c[None, :, i] * Rv[:, :, j] + c[None, :, j] * Rv[:, :, i]) / Ra ** 3 + 3.0 * Rc * Rv[:, :, i] * Rv[:, :, j] / Ra ** 5
            if i == j:
                T = T - Rc / Ra ** 3 - Lc
            out[s:s + chunk, n] = mu / (8 * np.pi) * t1.sum(axis=1) + mu / (4 * np.pi * (1 - nu)) * T.sum(axis=1)
    return out


class Image:
    """image field of the cylinder for the periodic row of loops (spread with core a)"""

    def __init__(self, R, Lz, rho, a, mu, nu, Nz=512, M=40):
        self.R, self.Lz, self.nu = R, Lz, nu
        zj = Lz * np.arange(Nz) / Nz
        zz = (zj[None, :] + Lz * np.arange(-M, M + 1)[:, None]).ravel()
        s = loop_stress(R, zz, rho, a, mu, nu, uniform=256).reshape(2 * M + 1, Nz, 6).sum(axis=0)
        F1, F2 = np.fft.rfft(s[:, 0]) / Nz, np.fft.rfft(s[:, 4]) / Nz
        n = np.arange(1, Nz // 2); self.k = 2 * np.pi * n / Lz
        P, Q = 2 * F1[n].real, -2 * F2[n].imag
        self.p = -F1[0].real
        x = self.k * R; e0, e1 = ive(0, x), ive(1, x)
        a11, a12 = -(e0 - e1 / x), 2 * nu * e0 - e0 - x * e1
        a21, a22 = e1, 2 * (1 - nu) * e1 + x * e0
        det = a11 * a22 - a12 * a21
        self.A = (-P * a22 + Q * a12) / det; self.B = (-a11 * Q + a21 * P) / det
        self.trac = (np.abs(s[:, 0]).max(), np.abs(s[:, 4]).max())

    def stress(self, r, z):
        """(rr, tt, zz, rz) of the image field at (r, z), scalars"""
        k, A, B, nu = self.k, self.A, self.B, self.nu
        x = k * r; sc = np.exp(x - k * self.R); e0, e1 = ive(0, x), ive(1, x)
        e1x = np.where(x > 1e-12, e1 / np.where(x > 1e-12, x, 1.0), 0.5 * e0)
        c, s = np.cos(k * z), np.sin(k * z)
        rr = np.sum(c * sc * (2 * nu * B * e0 - A * (e0 - e1x) - B * (e0 + x * e1)))
        tt = np.sum(c * sc * (2 * nu * B * e0 - A * e1x - B * e0))
        zz = np.sum(c * sc * (A * e0 + B * (2 * (2 - nu) * e0 + x * e1)))
        rz = np.sum(s * sc * (2 * (1 - nu) * B * e1 + A * e1 + B * x * e0))
        return np.array([rr + self.p, tt + self.p, zz + 2 * nu * self.p, rz])


def array_stress(r, z, rho, a, mu, nu, Lz, M=40, skip0=False):
    """infinite-body stress of the row of loops at z = n Lz (n = -M..M; skip0: without the loop n = 0)"""
    n = np.arange(-M, M + 1); n = n[n != 0]
    out = loop_stress(r, z - n * Lz, rho, a, mu, nu, uniform=256).sum(axis=0)
    return out if skip0 else out + loop_stress(r, z, rho, a, mu, nu)[0]


def field(r, z, rho, a, R, Lz, mu, nu, img=None):
    """total stress (rr, tt, zz, rz) at (r, z): row of loops spread with core a + cylinder image"""
    img = img or Image(R, Lz, rho, a, mu, nu)
    s = array_stress(r, z, rho, a, mu, nu, Lz)
    return np.array([s[0], s[1], s[2], s[4]]) + img.stress(r, z)


def at_loop(rho, a, R, Lz, mu, nu):
    """s_zz at the loop itself, (r, z) = (rho, 0), in parts: own loop, the other loops of the row, the image"""
    img = Image(R, Lz, rho, a, mu, nu)
    return dict(own=loop_stress(rho, 0.0, rho, a, mu, nu)[0, 2], row=array_stress(rho, 0.0, rho, a, mu, nu, Lz, skip0=True)[2],
                image=img.stress(rho, 0.0)[2])


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "test":
    mu, nu = 48000.0, 0.34; D = mu / (2 * np.pi * (1 - nu))
    # 1. a huge loop seen from close by is a straight edge dislocation: s_zz = s_rr = -+D/x (classical, x = distance)
    for x in (50.0, -50.0):
        s = loop_stress(1e7 + x, 0.0, 1e7, 1e-3, mu, nu)[0]
        print("straight limit, x = %+g: s_rr, s_zz = %.4f %.4f   D/x = %.4f;   non-singular a = 30: s_zz %.4f  expected -D x (x^2+3a^2)... %.4f"
              % (x, s[0], s[2], D / x, loop_stress(1e7 + x, 0.0, 1e7, 30.0, mu, nu)[0, 2], -D * x * (x * x + 3 * 900) / (x * x + 900) ** 2))
    # 2. equilibrium of the image field and cancelled tractions
    R, Lz, rho, a = 3900.0, 8000.0, 2000.0, 400.0
    img = Image(R, Lz, rho, a, mu, nu)
    for (r, z) in ((1500.0, 700.0), (3000.0, 2500.0)):
        h = 0.5; S = lambda r_, z_: img.stress(r_, z_)
        s0 = S(r, z); dr = (S(r + h, z) - S(r - h, z)) / (2 * h); dz = (S(r, z + h) - S(r, z - h)) / (2 * h)
        print("image field at (%g, %g): rr tt zz rz = %s;  equilibrium residuals %.2e %.2e (scale %.2e)"
              % (r, z, np.round(s0, 5), dr[0] + dz[3] + (s0[0] - s0[1]) / r, dr[3] + dz[2] + s0[3] / r, np.abs(s0).max() / 1000))
    for z in (0.0, 333.0, 1777.0, 4000.0):
        t = field(R, z, rho, a, R, Lz, mu, nu, img)
        print("surface, z = %6g: total s_rr %.2e, s_rz %.2e   (loops alone up to %.3f, %.3f)" % (z, t[0], t[3], img.trac[0], img.trac[1]))
    # 3. no net elongation: integral of the elastic e_zz over one period = -b inside the loop, 0 outside (b = 1)
    E = 2 * mu * (1 + nu); zs = (np.arange(800) + 0.5) * Lz / 800
    IM = Image(R, Lz, rho, 30.0, mu, nu)
    for r in (500.0, 3000.0):
        e = 0.0
        for z in zs:
            t = field(r, z, rho, 30.0, R, Lz, mu, nu, IM); e += (t[2] - nu * (t[0] + t[1])) / E
        print("r = %g: integral of e_zz over the period = %.4f b" % (r, e * Lz / 800))
    for rho in (500.0, 2000.0, 3000.0):
        q = at_loop(rho, 0.1, R, Lz, mu, nu); q2 = at_loop(rho, 400.0, R, Lz, mu, nu)
        print("rho %5g: s_zz at the loop  line (a 0.1): own %.4f row %.4f image %.4f | spread a 400: own %.4f row %.4f image %.4f   (D/rho = %.4f)"
              % (rho, q["own"], q["row"], q["image"], q2["own"], q2["row"], q2["image"], D / rho))
