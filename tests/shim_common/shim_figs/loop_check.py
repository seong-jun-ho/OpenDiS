"""3-D loop case: what the FE holds.  Plastic strain (total - elastic) summed over the mesh against the loop area, its
spread, and the FE stress on the layer of element centres next to the loop plane against loop_ref.field.
usage: python loop_check.py <FE work dir> <window> [png]"""
import csv
import json
import os
import sys

import numpy as np

import loop_ref

W, k = sys.argv[1], int(sys.argv[2])
case = json.load(open(os.path.join(W, "case.json")))
h, R, Lz, N, mu, nu, E = case["h"], case["R"], case["Lz"], int(case["nseg"]), case["mu"], case["nu"], case["E"]
core = case["effslip"] / float(case["wslip"])
rho = {int(r["window"]): float(r["rho"]) for r in csv.DictReader(open(os.path.join(W, "positions.csv")))}[k]
f = os.path.join(W, "out", "moose_result_w%04d.csv" % k)
hdr = open(f).readline().strip().split(","); t = np.loadtxt(f, delimiter=",", skiprows=1)
c = lambda n: t[:, hdr.index(n)]
x, y, z = c("x"), c("y"), c("z"); r = np.hypot(x, y)
tr = c("s_xx") + c("s_yy") + c("s_zz")
ep = {n: c("e_" + n) - ((1 + nu) * c("s_" + n) - nu * tr) / E for n in ("xx", "yy", "zz")}
ep.update({n: c("e_" + n) - (1 + nu) * c("s_" + n) / E for n in ("xy", "yz", "zx")})
# element volumes from the mesh
nodes, hexes = [], []
mode = None
for l in open(os.path.join(W, "mesh.inp")):
    if l.startswith("*"):
        mode = "n" if l.startswith("*Node") else ("e" if l.startswith("*Element") else None); continue
    p = l.split(",")
    if mode == "n":
        nodes.append([float(v) for v in p[1:4]])
    elif mode == "e":
        hexes.append([int(v) - 1 for v in p[1:9]])
nodes = np.array(nodes); hexes = np.array(hexes); q = nodes[hexes]
a2 = 0.5 * np.abs(np.sum(q[:, :4, 0] * np.roll(q[:, :4, 1], -1, axis=1) - q[:, :4, 1] * np.roll(q[:, :4, 0], -1, axis=1), axis=1))
V = a2 * (q[:, 4, 2] - q[:, 0, 2])
area = 0.5 * N * rho * rho * np.sin(2 * np.pi / N)
print("window %d, loop radius %g, core %g, element %g" % (k, rho, core, h))
print("plastic strain x volume / (b x polygon area):  " + "  ".join("%s %.4f" % (n, np.sum(ep[n] * V) / area) for n in ("xx", "yy", "zz", "xy", "yz", "zx")))
wz = ep["zz"] * V
print("  spread of e_zz^p along z: rms %.1f b (Cai distribution, one direction: core/sqrt(2) = %.1f);  fraction with |z| > 2 core: %.4f"
      % (np.sqrt(np.sum(wz * z * z) / np.sum(wz)), core / np.sqrt(2), np.sum(wz[np.abs(z) > 2 * core]) / np.sum(wz)))
zc = np.min(np.abs(z)); lay = np.abs(z - zc) < 1e-6
print("FE s_zz on the layer z = %g against the reference (loops spread with core %g + image), binned in r:" % (zc, core))
print("      r      FE mean   FE std over angle   reference")
img = loop_ref.Image(R, Lz, rho, core, mu, nu)
G = []
for r0 in np.arange(0, R, h):
    m = lay & (r >= r0) & (r < r0 + h)
    if m.sum():
        rm = r[m].mean()
        G.append((rm, c("s_zz")[m].mean(), c("s_zz")[m].std(), loop_ref.field(rm, zc, rho, core, R, Lz, mu, nu, img)[2], c("s_zz")[m].min(), c("s_zz")[m].max()))
        print("  %6.0f   %9.4f    %9.4f       %9.4f" % G[-1][:4])
if len(sys.argv) > 3:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    G = np.array(G); fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2), dpi=140)
    ax[0].axhline(0, color="k", lw=0.6); ax[0].axvline(rho, color="0.6", lw=0.8, ls=":")
    ax[0].fill_between(G[:, 0], G[:, 4], G[:, 5], color="#c0392b", alpha=0.18, lw=0, label="FE: range over the angle")
    ax[0].plot(G[:, 0], G[:, 1], "o-", color="#c0392b", ms=3.5, lw=1.1, label="FE: mean over the angle")
    rf = np.linspace(20.0, R - 20.0, 160); sf = [loop_ref.field(v, zc, rho, core, R, Lz, mu, nu, img)[2] for v in rf]   # the reference is smooth: fine grid
    ax[0].plot(rf, sf, "-", color="0.15", lw=1.3, label="reference: loop spread with $a$ = %g b + row + image" % core)
    ax[0].set_xlabel("r (b)"); ax[0].set_ylabel("axial stress s_zz (MPa) at z = %g b" % zc); ax[0].legend(frameon=False, fontsize=8)
    m = lay & (r < 2.2 * rho)
    sc = ax[1].scatter(x[m], y[m], c=c("s_zz")[m], s=22, marker="s", cmap="RdBu_r", vmin=-np.abs(G[:, 3]).max(), vmax=np.abs(G[:, 3]).max())
    tt = np.linspace(0, 2 * np.pi, 200); ax[1].plot(rho * np.cos(tt), rho * np.sin(tt), "k-", lw=0.8)
    ax[1].set_aspect("equal"); ax[1].set_xlabel("x (b)"); ax[1].set_ylabel("y (b)"); fig.colorbar(sc, ax=ax[1], label="FE s_zz (MPa)")
    ax[1].set_title("FE s_zz per element, layer z = %g b (circle: the loop)" % zc, fontsize=9.5)
    for a_ in ax[:1]:
        a_.grid(alpha=0.25, lw=0.5); a_.spines["top"].set_visible(False); a_.spines["right"].set_visible(False)
    fig.suptitle("prismatic loop of radius %g b in a cylinder of radius %g b: $h$ = %g b, $a$ = %g b, %d segments of %g b" % (rho, R, h, core, N, 2 * rho * np.sin(np.pi / N)), fontsize=10)
    fig.tight_layout(); fig.savefig(sys.argv[3]); print("wrote", sys.argv[3])