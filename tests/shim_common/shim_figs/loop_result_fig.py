"""Loop case, result: radial force per unit length the coupled ParaDiS build gives the loop (FE stress + correction;
points) against the reference (own force with rc + other loops of the row + cylinder image; line).
csv of fe_moose/cases/paradis_fem_loop.py: rho, ..., coupled (col 7), reference (col 8), scatter over the nodes (col 9).
usage: python loop_result_fig.py <out png> <after csv> [<before csv>]
    after : Cai distribution a = 400 b, interpolation, r_s = 2400 b     before: uniform disc 400 b, element value, r_s = 500 b
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
INK, BL, RD = "#222222", "#3b6fb6", "#d1603d"
ld = lambda f: np.loadtxt(f, delimiter=",", skiprows=1)
aft = ld(sys.argv[2]); bef = ld(sys.argv[3]) if len(sys.argv) > 3 and os.path.exists(sys.argv[3]) else None
for nm, t in (("after", aft), ("before", bef)):
    if t is not None:
        e = 100 * np.abs(t[:, 7] / t[:, 8] - 1); s = 100 * t[:, 9] / np.abs(t[:, 8])
        print("%-6s rho %g-%g b: |coupled/reference - 1| mean %.2f %%, max %.2f %% (rho %g b); scatter over the nodes / force: mean %.2f %%, max %.2f %%" % (nm, t[0, 0], t[-1, 0], e.mean(), e.max(), t[e.argmax(), 0], s.mean(), s.max()))
fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.6)); q = ax[0]
q.plot(aft[:, 0], -aft[:, 8], "-", color=INK, lw=1.8, label="기준: (1) + (2) + (3)", zorder=2)
if bef is not None:
    q.plot(bef[:, 0], -bef[:, 7], "o", color=RD, ms=6.5, mfc="white", mew=1.6, label="바꾸기 전: 균일 원판, 요소 값, $r_s$ = 500 b", zorder=3)
q.plot(aft[:, 0], -aft[:, 7], "o", color=BL, ms=5.5, label="바꾼 뒤: Cai 분포, 보간, $r_s = 6a$", zorder=4)
q.set_yscale("log"); q.tick_params(labelsize=11.5); q.grid(alpha=0.25, which="both"); q.legend(fontsize=11.5)
q.set_xlabel("루프의 반경 $\\rho$ (b)", fontsize=12.5); q.set_ylabel("루프가 받는 힘 (MPa b), 안쪽(줄어드는 방향)", fontsize=12.5)
q = ax[1]; q.axhline(1, color=INK, lw=1.8, zorder=2)
if bef is not None:
    q.plot(bef[:, 0], bef[:, 7] / bef[:, 8], "o", color=RD, ms=6.5, mfc="white", mew=1.6, zorder=3)
q.plot(aft[:, 0], aft[:, 7] / aft[:, 8], "o", color=BL, ms=5.5, zorder=4)
r = np.r_[aft[:, 7] / aft[:, 8], bef[:, 7] / bef[:, 8] if bef is not None else []]; lo, hi = min(0.95, r.min() - 0.02), max(1.05, r.max() + 0.02)
q.set_ylim(lo, hi); q.tick_params(labelsize=11.5); q.grid(alpha=0.25); q.set_xlabel("루프의 반경 $\\rho$ (b)", fontsize=12.5); q.set_ylabel("계산 / 기준", fontsize=12.5)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150); print("wrote", sys.argv[1])
