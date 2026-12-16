"""Image stress of edge dislocations (lines along z, b along x, on the plane y = 0) in a traction-free circular cylinder
of radius R, plane strain.

Method (exact up to the truncation of a power series, no fitted parameter): the infinite-medium (Volterra) field of the
dislocations leaves tractions on r = R; the image field is the regular plane-strain solution in the disc that cancels
them.  It is written with Muskhelishvili's functions  Phi(z) = sum A_n (z/R)^n,  Psi(z) = sum B_n (z/R)^n:
    s_xx + s_yy = 2 (Phi + conj Phi),   s_yy - s_xx + 2 i s_xy = 2 (conj(z) Phi' + Psi),
    s_rr - i s_rt = Phi + conj Phi - e^{2 i theta} (conj(z) Phi' + Psi)      on r = R,
and A_n, B_n follow from a least-squares fit of s_rr - i s_rt = -(infinite-medium value) at M points of the circle.
Stress unit: D = mu / (2 pi (1 - nu)) is passed in, lengths in b, Burgers vector magnitude 1.

self-test:  python cyl_image.py
"""
import numpy as np


def volterra(D, x0, bx, x, y):
    """infinite-medium stress (s_xx, s_yy, s_xy) of an edge dislocation b = bx * x at (x0, 0)"""
    X = x - x0; r4 = (X * X + y * y) ** 2
    return (-D * bx * y * (3 * X * X + y * y) / r4, D * bx * y * (X * X - y * y) / r4, D * bx * X * (X * X - y * y) / r4)


class Image:
    def __init__(self, R, D, N=400, M=4000):
        self.R, self.D, self.N = float(R), float(D), N
        th = 2 * np.pi * (np.arange(M) + 0.5) / M
        self.th = th; e = np.exp(1j * th); n = np.arange(N + 1)
        en = e[:, None] ** n[None, :]                                    # (z/R)^n on the circle
        # g = Phi + conj(Phi) - e^{2it} (conj(z) Phi' + Psi);  unknowns: Re A, Im A, Re B, Im B
        cA = en - n[None, :] * en * e[:, None] ** 0                       # A_n [ (z/R)^n - e^{2it} conj(z) n z^{n-1}/R^n ]
        cA = en - n[None, :] * en                                         # e^{2it} conj(z) z^{n-1} / R^n = e^{i n t} on r = R
        cAc = np.conj(en)                                                 # conj(A_n) coefficient
        cB = -e[:, None] ** 2 * en
        # complex-linear in (A, conj A, B): split into real unknowns
        G = np.hstack([cA + cAc, 1j * (cA - cAc), cB, 1j * cB])           # g = G @ [ReA, ImA, ReB, ImB]
        self.G = np.vstack([G.real, G.imag])
        self.pinv = np.linalg.pinv(self.G, rcond=1e-12)

    def traction(self, disl):
        """s_rr - i s_rt of the infinite-medium field of the dislocations [(x0, bx), ...] on r = R"""
        x, y = self.R * np.cos(self.th), self.R * np.sin(self.th)
        sxx = syy = sxy = 0.0
        for x0, bx in disl:
            a, b, c = volterra(self.D, x0, bx, x, y); sxx = sxx + a; syy = syy + b; sxy = sxy + c
        return 0.5 * (sxx + syy) - 0.5 * (syy - sxx + 2j * sxy) * np.exp(2j * self.th)

    def solve(self, disl):
        g = -self.traction(disl)
        c = self.pinv @ np.concatenate([g.real, g.imag]); k = self.N + 1
        self.A, self.B = c[:k] + 1j * c[k:2 * k], c[2 * k:3 * k] + 1j * c[3 * k:]
        res = self.G @ c - np.concatenate([g.real, g.imag])
        self.residual = np.abs(res).max() / max(np.abs(g).max(), 1e-300)   # relative traction left on the surface
        return self

    def stress(self, x, y):
        """image stress (s_xx, s_yy, s_xy) at points inside the disc"""
        z = (np.asarray(x, float) + 1j * np.asarray(y, float)) / self.R; n = np.arange(self.N + 1)
        zn = z[..., None] ** n
        Phi = (self.A * zn).sum(-1); Psi = (self.B * zn).sum(-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            zPhi1 = (self.A * n * np.where(n > 0, z[..., None] ** np.maximum(n - 1, 0), 0.0)).sum(-1)   # R * Phi'(z)
        S = 4 * Phi.real; T = 2 * (np.conj(z) * zPhi1 + Psi)
        return 0.5 * (S - T.real), 0.5 * (S + T.real), 0.5 * T.imag


def pair_force(R, D, xa, xb, ba=-1.0, bb=1.0, im=None):
    """glide force per unit length on the dislocation at xb (b = bb x) from the one at xa (b = ba x) in the cylinder:
    (infinite-medium part, image part);  F_x = s_xy b_x.  The image part holds the images of BOTH dislocations."""
    im = im or Image(R, D)
    im.solve([(xa, ba), (xb, bb)])
    return bb * volterra(D, xa, ba, xb, 0.0)[2], bb * float(im.stress(np.array(xb), np.array(0.0))[2]), im.residual


# ---------------------------------------------------------------------------------------------------------------------
# CLOSED FORM: Dundurs & Sendeckyj, J. Mech. Phys. Solids 13 (1965) 141-147, "Edge dislocation inside a circular
# inclusion", with a matrix of vanishing rigidity (Gamma = inf, A = B = H = 1): cylinder with a free boundary.
# Their eq. (2), radial Burgers vector b_x, dislocation at (beta a, 0), a = cylinder radius, r1/theta1 measured from the
# dislocation, r2/theta2 from the image point (a / beta, 0);  G b / (pi (kappa + 1)) = D b / 2 in plane strain:
#     chi = D b { -r1 log r1 sin(th1) + r2 log r2 sin(th2)
#                 + (1 - beta^2) a / (2 beta^3) [ sin(2 th2) + (1 - beta^2) a / beta * sin(th2) / r2 ] }
# The first term is the infinite-medium dislocation; the rest is the image field.  s_xy = -d2 chi / dx dy, etc.
# Their eq. (15): force on the dislocation towards the surface  F = D b^2 beta / (a (1 - beta^2)) = D b^2 x0 / (R^2 - x0^2).
def _chi_image(R, D, x0, bx, x, y):
    be = x0 / R; X = x - R / be; r2sq = X * X + y * y
    return D * bx * (0.5 * y * np.log(r2sq)
                     + (1 - be * be) * R / (2 * be ** 3) * (2 * X * y / r2sq + (1 - be * be) * R / be * y / r2sq))


def ds_image_stress(R, D, x0, bx, x, y, h=1.0):
    """image stress (s_xx, s_yy, s_xy) at (x, y) of an edge dislocation b = bx x at (x0, 0), x0 != 0, closed form
    (derivatives of the Airy function by central differences with step h, in b; the field varies over >> h)"""
    if x0 < 0:                                  # rotate by 180 degrees: dislocation at -x0 with -b, point (-x, -y)
        return ds_image_stress(R, D, -x0, -bx, -x, -y, h)
    c = lambda u, v: _chi_image(R, D, x0, bx, u, v)
    sxx = (c(x, y + h) - 2 * c(x, y) + c(x, y - h)) / h ** 2
    syy = (c(x + h, y) - 2 * c(x, y) + c(x - h, y)) / h ** 2
    sxy = -(c(x + h, y + h) - c(x + h, y - h) - c(x - h, y + h) + c(x - h, y - h)) / (4 * h * h)
    return sxx, syy, sxy


def ds_pair_force(R, D, xa, xb, ba=-1.0, bb=1.0):
    """closed-form glide force on the dislocation at xb (b = bb x) in the cylinder, partner at xa (b = ba x):
    (infinite-medium pair part, image part = images of both dislocations)"""
    img = ds_image_stress(R, D, xa, ba, xb, 0.0)[2] + ds_image_stress(R, D, xb, bb, xb, 0.0)[2]
    return bb * volterra(D, xa, ba, xb, 0.0)[2], bb * img


if __name__ == "__main__":
    import sys
    R, D = 3900.0, 1.0
    print("A. closed form (Dundurs & Sendeckyj 1965) against its own eq. (15) and against the series solution")
    for x0 in (500.0, 1950.0, 3000.0, 3500.0):
        f = ds_image_stress(R, D, x0, 1.0, x0, 0.0)[2]
        print("   single dislocation at %4.0f: self image force %.6e,  eq. (15) D x0/(R^2-x0^2) = %.6e" % (x0, f, D * x0 / (R * R - x0 * x0)))
    im = Image(R, D, N=300, M=3000)
    for xa, xb in ((-500.0, 500.0), (-1500.0, 1500.0), (-3000.0, 3000.0), (-1000.0, 2500.0)):
        cf = ds_pair_force(R, D, xa, xb); se = pair_force(R, D, xa, xb, im=im)
        print("   pair at %5.0f, %5.0f: image part closed form %.6e, series %.6e (traction left %.1e); infinite part %.6e"
              % (xa, xb, cf[1], se[1], se[2], cf[0]))
    # off-axis point, all three components, closed form against series
    im.solve([(2000.0, 1.0)]); p = (np.array([1200.0, -2500.0]), np.array([900.0, 1500.0]))
    print("   image stress of a dislocation at 2000 at two off-axis points:\n     closed form", np.array(ds_image_stress(R, D, 2000.0, 1.0, *p)).round(9).tolist(),
          "\n     series     ", np.array(im.stress(*p)).round(9).tolist())
    if len(sys.argv) < 2:
        raise SystemExit
    im = Image(R, D)
    # 1. centred dislocation: known image field  D (3y, y, -x) / R^2   (finite-cylinder Volterra solution, paper 3.2)
    im.solve([(0.0, 1.0)])
    x, y = np.array([500.0, -1200.0, 2500.0, 0.0]), np.array([300.0, 800.0, -2000.0, 3000.0])
    s = np.array(im.stress(x, y)); ref = np.array([3 * y, y, -x]) * D / R ** 2
    print("1. centred dislocation: max |image - D(3y, y, -x)/R^2| / max|ref| = %.2e   (surface traction left: %.1e)"
          % (np.abs(s - ref).max() / np.abs(ref).max(), im.residual))
    # 2. convergence of the image force with the number of terms, dislocation 400 b from the surface
    for N in (100, 200, 400, 800):
        f = pair_force(R, D, -3500.0, 3500.0, im=Image(R, D, N=N, M=10 * N))
        print("2. pair at +-3500 in R 3900, N = %4d: infinite part %.6e, image part %.6e, traction left %.1e" % ((N,) + f))
    # 3. limit of a flat surface: one dislocation at distance l << R from the surface, b normal to the surface,
    #    image force = D / (2 l) towards the surface
    for l in (40.0, 100.0, 400.0):
        im = Image(R, D, N=1500, M=12000).solve([(R - l, 1.0)])
        f = float(im.stress(np.array(R - l), np.array(0.0))[2])
        print("3. single dislocation %4.0f b from the surface: image force %.5e,  flat-surface D/(2l) = %.5e, ratio %.3f"
              % (l, f, D / (2 * l), f / (D / (2 * l))))
