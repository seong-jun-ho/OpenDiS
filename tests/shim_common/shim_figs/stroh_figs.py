"""Stroh case (100 edge dislocations piled up in a cylinder, R 16000 b, tau 160 MPa): schematic, analytic figure and
the before / after result.  Data: <name>_points.npz of fe_moose/cases/stroh100_eval.py (element centres about the head:
rr, th, s_n of the FE alone / coupled / reference) and the force csv of pileup_force.py.
usage: python stroh_figs.py <figures dir> <after npz> <after force csv> [<before npz> <before force csv>]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
from matplotlib.ticker import FuncFormatter
FMT = FuncFormatter(lambda v, _: "%g" % v)
INK, BL, RD, GR, FILL, GY = "#222222", "#3b6fb6", "#d1603d", "#4d9a6a", "#eef2f7", "0.45"
FD = sys.argv[1]; A = np.load(sys.argv[2]); R, tau, L, xd = float(A["R"]), float(A["tau"]), float(A["L"]), A["xd"]; F = 12.5
stroh = lambda r, th: 1.5 * np.sqrt(L / r) * np.sin(th) * np.cos(th / 2)
print("N %d, head at %g b, pile-up length %.0f b, L = 2 D N / tau = %.0f b" % (len(xd), xd.max(), xd.max() - xd.min(), L))

# ---------------------------------------------------------------- schematic
fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.6), gridspec_kw=dict(width_ratios=[1, 1.15])); q = ax[0]; q.set_aspect("equal"); q.axis("off"); t = np.linspace(0, 2 * np.pi, 400)
q.fill(R * np.cos(t), R * np.sin(t), color=FILL, ec=INK, lw=1.4); q.plot([-R, R], [0, 0], color=GY, lw=0.9, ls="--")
q.plot(xd, 0 * xd, "|", color=INK, ms=9, mew=0.8); q.plot([xd.max()], [0], marker="$\\perp$", color=BL, ms=15)
q.annotate("맨 앞 전위(머리): $x$ = 4000 b에 고정", (xd.max(), 300), (0, 6500), fontsize=F - 0.5, color=BL, ha="center", arrowprops=dict(arrowstyle="->", color=BL))
q.annotate("", (xd.max(), -1500), (xd.min(), -1500), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.0)); q.text(0.5 * (xd.max() + xd.min()), -3300, "전위 100개, 길이 %.0f b" % (xd.max() - xd.min()), fontsize=F - 0.5, ha="center")
for a_ in np.radians(np.arange(15, 360, 30)):                          # traction of the pure shear s_xy = tau on the lateral surface
    p_ = R * np.array([np.cos(a_), np.sin(a_)]); v_ = 2500 * np.array([np.sin(a_), np.cos(a_)]); q.annotate("", p_ + v_ + 0.02 * p_, p_ + 0.02 * p_, arrowprops=dict(arrowstyle="-|>", color=GR, lw=1.6))
q.text(0, R + 4000, "옆면의 트랙션 = 전단 응력 $\\tau$ = 160 MPa (초록 화살표), $R$ = 16000 b", fontsize=F, color=GR, ha="center")
q.add_patch(plt.Rectangle((xd.max() - 2200, -2200), 4400, 4400, fc="none", ec=RD, lw=1.2, ls="--")); q.text(xd.max() + 2500, -2900, "오른쪽 그림", fontsize=F - 1.5, color=RD)
q.set_xlim(-R - 3600, R + 3600); q.set_ylim(-R - 3600, R + 6400)
q = ax[1]; q.set_aspect("equal"); q.axis("off"); th0 = np.radians(70.5); r0 = 1.0
q.plot([-1.6, 1.55], [0, 0], color=GY, lw=0.9, ls="--"); q.text(-1.55, -0.13, "슬립면", fontsize=F - 1, color=GY)
for xx in (-0.16, -0.42, -0.82, -1.35): q.plot([xx], [0], marker="$\\perp$", color=INK, ms=13)
q.plot([0], [0], marker="$\\perp$", color=BL, ms=17); q.text(0.03, -0.2, "머리", fontsize=F - 1, color=BL)
p = r0 * np.array([np.cos(th0), np.sin(th0)]); q.plot([0, 1.45 * p[0]], [0, 1.45 * p[1]], color=INK, lw=1.4); q.plot(*p, "o", color=RD, ms=8)
tt = np.linspace(0, th0, 40); q.plot(0.3 * np.cos(tt), 0.3 * np.sin(tt), color=INK, lw=1.0); q.text(0.34, 0.14, "$\\theta$", fontsize=F + 2)
q.text(0.5 * p[0] - 0.13, 0.5 * p[1], "$r$", fontsize=F + 2); n = np.array([-np.sin(th0), np.cos(th0)])
for s in (1, -1): q.annotate("", p + s * 0.42 * n, p + s * 0.04 * n, arrowprops=dict(arrowstyle="-|>", color=RD, lw=2.0))
q.text(p[0] - 0.62, p[1] + 0.22, "$\\sigma_n$", fontsize=F + 3, color=RD); q.text(1.45 * p[0] + 0.05, 1.45 * p[1], "머리를 지나는 면\n(각 $\\theta$)", fontsize=F - 1, va="center")
q.text(-1.55, 1.35, "$\\sigma_n$ = 그 면에 수직인 응력,\n머리에서의 거리 $r$과 각 $\\theta$의 함수", fontsize=F - 0.5, va="top")
q.set_xlim(-1.7, 1.75); q.set_ylim(-0.45, 1.6)
fig.tight_layout(); fig.savefig(os.path.join(FD, "stroh_schematic.png"), dpi=150); print("wrote stroh_schematic.png"); plt.close(fig)

# ---------------------------------------------------------------- analytic: reference against Stroh's formula
rr, th = A["rr"], A["th"]; band = np.abs(th - 70.5) < 3.0; o = np.argsort(rr[band])
fig, q = plt.subplots(figsize=(11.0, 5.2)); rl = np.geomspace(0.004, 0.6, 200) * L
q.plot(rl / L, stroh(rl, th0), "--", color=RD, lw=1.8, label="Stroh 식 (무한 매질, 머리 가까이의 극한)")
q.plot(rr[band][o] / L, A["sn_r"][band][o] / tau, "-", color=INK, lw=2.0, label="기준: 전위 100개의 합 + 원통 표면의 image")
q.set_xscale("log"); q.set_yscale("log"); q.xaxis.set_major_formatter(FMT); q.yaxis.set_major_formatter(FMT); q.set_ylim(0.05, 30); q.set_xlim(0.004, 0.6); q.tick_params(labelsize=11.5); q.grid(alpha=0.25, which="both"); q.legend(fontsize=11.5)
q.set_xlabel("머리에서의 거리 $r / L$,  $\\theta$ = 70.5° ± 3°", fontsize=12.5); q.set_ylabel("$\\sigma_n / \\tau$", fontsize=12.5)
fig.tight_layout(); fig.savefig(os.path.join(FD, "stroh_analytic.png"), dpi=150); print("wrote stroh_analytic.png"); plt.close(fig)

# ---------------------------------------------------------------- result: before / after
sets = [("바꾼 뒤: Cai 분포, 보간, $r_s = 6a$", BL, dict(ms=5.5), A, np.loadtxt(sys.argv[3], delimiter=",", skiprows=1))]
if len(sys.argv) > 5 and os.path.exists(sys.argv[4]) and os.path.exists(sys.argv[5]):
    sets.insert(0, ("바꾸기 전: 균일 원판, 요소 값, $r_s$ = 500 b", RD, dict(ms=6.5, mfc="white", mew=1.6), np.load(sys.argv[4]), np.loadtxt(sys.argv[5], delimiter=",", skiprows=1)))
fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.4)); q = ax[0]
q.plot(rr[band][o] / L, A["sn_r"][band][o] / tau, "-", color=INK, lw=1.8, label="기준", zorder=2)
for lab, c, kw, Z, Fc in sets:
    b = np.abs(Z["th"] - 70.5) < 3.0; q.plot(Z["rr"][b] / L, Z["sn_c"][b] / tau, "o", color=c, label=lab, zorder=3, **kw)
    w = (Z["th"] > 40) & (Z["th"] < 110); rat = Z["sn_c"][w] / Z["sn_r"][w]; fr = 100 * np.abs(Fc[1:, 8]) / tau
    print("%s: s_n coupled / reference over 40 < theta < 110 (%d points): mean %.4f, min %.4f, max %.4f;  residual force / tau: mean %.1f %%, max %.1f %%;  |dx| mean %.1f, max %.1f b"
          % (lab.split(":")[0], w.sum(), rat.mean(), rat.min(), rat.max(), fr.mean(), fr.max(), np.abs(Fc[1:, 9]).mean(), np.abs(Fc[1:, 9]).max()))
q.set_xscale("log"); q.set_yscale("log"); q.xaxis.set_major_formatter(FMT); q.yaxis.set_major_formatter(FMT); q.set_xlim(0.004, 0.6); q.set_ylim(0.05, 30); q.tick_params(labelsize=11.5); q.grid(alpha=0.25, which="both"); q.legend(fontsize=11.5)
q.set_xlabel("머리에서의 거리 $r / L$,  $\\theta$ = 70.5° ± 3°", fontsize=12.5); q.set_ylabel("$\\sigma_n / \\tau$", fontsize=12.5)
q = ax[1]; q.axhline(0, color=INK, lw=1.6)
for lab, c, kw, Z, Fc in sets: q.plot(Fc[1:, 0], 100 * Fc[1:, 8] / tau, "o", color=c, **kw)
q.tick_params(labelsize=11.5); q.grid(alpha=0.25); q.set_xlabel("전위 번호 (0 = 고정된 머리)", fontsize=12.5); q.set_ylabel("기준 위치에서 전위에 남는 응력 / $\\tau$ (%)", fontsize=12.5)
fig.tight_layout(); fig.savefig(os.path.join(FD, "stroh_result.png"), dpi=150); print("wrote stroh_result.png")
