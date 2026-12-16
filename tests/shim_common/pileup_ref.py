"""Case 3, reference: a single-ended pile-up of n edge dislocations of the same sign (b = +x, lines along z) on the slip
plane y = 0 of a cylinder of radius R.  The leading dislocation is locked at x_lock; a uniform applied shear stress
tau (s_xy > 0) pushes the others towards it.  Equilibrium of the free ones (force per unit length, b = 1):
    tau + SUM_{j != i} D / (x_i - x_j) + [image stress of ALL dislocations at x_i] = 0
with the closed-form image of cyl_image.ds_image_stress (free cylinder surface).
    python pileup_ref.py [n=8] [tau=80] [xlock=1000] [R=3900]
"""
import sys

import numpy as np
from scipy.optimize import fsolve

import cyl_image


_CENTRE = {}


def image_sxy(R, D, x0, x):
    """image s_xy at (x, 0) of the dislocation b = +x at (x0, 0).  Closed form (cyl_image.ds_image_stress) except for a
    dislocation on the axis, where the closed form is singular: there the series solution cyl_image.Image is used."""
    if abs(x0) > 1e-6 * R:
        return cyl_image.ds_image_stress(R, D, x0, 1.0, x, 0.0)[2]
    if (R, D) not in _CENTRE:
        _CENTRE[(R, D)] = cyl_image.Image(R, D).solve([(0.0, 1.0)])
    return float(_CENTRE[(R, D)].stress(np.array(x), np.array(0.0))[2])


class Aniso:
    """anisotropic material (name of aniso_ref.MATERIALS): everywhere a function below takes D, an Aniso object may be
    given instead.  Pair force K / d from the Stroh line stress, image of the cylinder from aniso_ref.Stroh.image."""

    def __init__(self, name):
        import aniso_ref
        if name == "iso~":                             # check only: nearly isotropic (mu 48 GPa, nu 0.34), Stroh needs distinct roots
            self.C = aniso_ref.stiffness(mu=48000.0, nu=0.34); self.C[0, 0, 0, 0] *= 1 + 1e-5
        else:
            self.C = aniso_ref.stiffness(name)
        self.name = name; self.stroh = aniso_ref.Stroh(self.C)
        self.K = float(self.stroh.line(np.array([[1.0, 0.0]]), (1, 0, 0))[0, 0, 1])
        V6 = aniso_ref.V                               # control-file lines of the ANISOTROPIC ParaDiS build (as paradis_fem_pair.py)
        import os
        self.ctrl = 'materialTypeName = "FCC"\nanisoHarmonicsNumTermsBase = %s\nanisoHingeIso = 1\nelasticConstantMatrix = [\n' % os.environ.get("PD_QMAX", "20") + "".join(
            "  %.10e\n" % (1.0e6 * self.C[V6[m][0], V6[m][1], V6[n][0], V6[n][1]]) for m in range(6) for n in range(6)) + "  ]\n"


def model(case):
    """(D or Aniso object, pair constant K, extra control-file lines) for a case.json"""
    D = case["mu"] / (2 * np.pi * (1 - case["nu"]))
    if case.get("aniso"):
        A = Aniso(case["aniso"]); return A, A.K, A.ctrl
    return D, D, ""


def forces(x, R, D, tau):
    """glide force per length on every dislocation: (pair part, image part, total with tau)"""
    x = np.asarray(x, float); n = len(x)
    if isinstance(D, Aniso):
        pair = np.array([sum(D.K / (x[i] - x[j]) for j in range(n) if j != i) for i in range(n)])
        if R > 1e8:
            return pair, np.zeros(n), pair + tau
        img = D.stroh.image(R, [(x[j], 0.0, (1, 0, 0)) for j in range(n)])[0](np.column_stack([x, np.zeros(n)]))[:, 0, 1]
        return pair, img, pair + img + tau
    pair = np.array([sum(D / (x[i] - x[j]) for j in range(n) if j != i) for i in range(n)])
    img = np.zeros(n) if R > 1e8 else np.array([sum(image_sxy(R, D, x[j], x[i]) for j in range(n)) for i in range(n)])
    return pair, img, pair + img + tau


def equilibrium(n, tau, xlock, R, D):
    """positions x[0] = xlock > x[1] > ... > x[n-1]"""
    # start: the infinite-body pile-up (Eshelby, Frank, Nabarro 1951): x_lock - x_i = D / (2 tau) * zeros of L_{n-1}^{(1)}
    from scipy.special import roots_genlaguerre
    g = xlock - getattr(D, "K", D) / (2.0 * tau) * np.sort(roots_genlaguerre(n - 1, 1)[0])
    f = lambda y: forces(np.concatenate([[xlock], xlock - np.cumsum(np.exp(y))]), R, D, tau)[2][1:]
    y0 = np.log(np.diff(np.concatenate([[0.0], xlock - g])))
    y, info, ok, msg = fsolve(f, y0, full_output=True, xtol=1e-13)
    x = np.concatenate([[xlock], xlock - np.cumsum(np.exp(y))])
    if np.abs(forces(x, R, D, tau)[2][1:]).max() > (1e-6 if isinstance(D, Aniso) else 1e-8) * tau or x[-1] < -R:
        raise RuntimeError("pile-up equilibrium not found: %s" % msg)
    return x


def jacobian(x, R, D, tau, h=1e-3):
    """d(total force on free i) / d(x of free j)"""
    n = len(x); J = np.zeros((n - 1, n - 1)); h = 0.5 if isinstance(D, Aniso) else h      # the aniso image is a least-squares fit
    for j in range(1, n):
        xp, xm = x.copy(), x.copy(); xp[j] += h; xm[j] -= h
        J[:, j - 1] = (forces(xp, R, D, tau)[2][1:] - forces(xm, R, D, tau)[2][1:]) / (2 * h)
    return J


if __name__ == "__main__":
    par = dict(n=8, tau=80.0, xlock=1000.0, R=3900.0, mu=48000.0, nu=0.34)
    aniso = None
    for a in sys.argv[1:]:
        k, v = a.split("=")
        if k == "aniso":
            aniso = v
        else:
            par[k] = float(v)
    par.pop("check", None)
    D = par["mu"] / (2 * np.pi * (1 - par["nu"])); n = int(par["n"])
    if aniso:                                          # python pileup_ref.py aniso=ti|cu|cu_lomer|iso~ ...
        Diso, D = D, Aniso(aniso)
        print("anisotropic material %s: pair constant K = %.1f MPa b (isotropic mu 48 GPa, nu 0.34: %.1f)" % (aniso, D.K, Diso))
    x = equilibrium(n, par["tau"], par["xlock"], par["R"], D); p, im, tot = forces(x, par["R"], D, par["tau"])
    xi = equilibrium(n, par["tau"], par["xlock"], 1e9, D)
    if aniso:
        xc = equilibrium(n, par["tau"], par["xlock"], par["R"], Diso)
        print("isotropic closed-form positions for comparison: %s" % np.round(xc, 2))
        D = D.K
    print("n %d, tau %g MPa, lock at %g, R %g, D %.1f MPa b: pile-up length %.0f b (infinite body %.0f b; 2 n D / tau = %.0f)"
          % (n, par["tau"], par["xlock"], par["R"], D, x[0] - x[-1], xi[0] - xi[-1], 2 * n * D / par["tau"]))
    print("   i        x    spacing    pair force   image force   total + tau   (infinite body x)")
    for i in range(n):
        print("  %2d  %8.2f  %8.2f   %10.4f   %10.4f   %10.2e   %8.2f" % (i, x[i], x[i - 1] - x[i] if i else np.nan, p[i], im[i], tot[i], xi[i]))
    if len(sys.argv) > 1 and "check=1" in sys.argv:        # series solution against the closed form, source close to the axis
        im = cyl_image.Image(par["R"], D)
        for x0 in (0.0, 5.0, 200.0):
            im.solve([(x0, 1.0)])
            print("image s_xy of a dislocation at x0 = %g, at x = -300, -1500, -3000: series %s   closed form %s" % (x0,
                  np.round([float(im.stress(np.array(v), np.array(0.0))[2]) for v in (-300.0, -1500.0, -3000.0)], 5),
                  "-" if x0 == 0 else np.round([cyl_image.ds_image_stress(par["R"], D, x0, 1.0, v, 0.0)[2] for v in (-300.0, -1500.0, -3000.0)], 5)))
    print("force on the locked dislocation: %.1f MPa b = %.2f x tau (infinite body: n tau)" % (tot[0], tot[0] / par["tau"]))
