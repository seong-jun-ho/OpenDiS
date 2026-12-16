"""Pile-up of 8, result: with the dislocations at the reference equilibrium, the stress the coupled ParaDiS build gives
each free dislocation (FE stress + correction) plus the applied stress; zero = it stays there.
csv of fe_moose/cases/pileup_force.py: i, x, paradis_alone, pair_ref, image_ref, fe_part, correction, coupled, residual, dx.
usage: python pileup_result_fig.py <out png> <before csv> <after csv>
    before: uniform disc 400 b, element value, r_s = 500 b      after: Cai distribution a = 400 b, interpolation, r_s = 2400 b
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
INK, BL, RD = "#222222", "#3b6fb6", "#d1603d"; TAU = 80.0
bef, aft = (np.loadtxt(f, delimiter=",", skiprows=1)[1:] for f in sys.argv[2:4])          # row 0 = the locked one
for nm, t in (("before", bef), ("after", aft)):
    r = 100 * np.abs(t[:, 8]) / TAU; print("%-6s residual / tau: mean %.1f %%, max %.1f %% (dislocation %d);  |dx| mean %.1f b, max %.1f b" % (nm, r.mean(), r.max(), t[r.argmax(), 0], np.abs(t[:, 9]).mean(), np.abs(t[:, 9]).max()))
fig, q0 = plt.subplots(figsize=(10.5, 5.0)); ax = [q0]
for q, col, yl in ((ax[0], 8, "남는 응력 / $\\tau$ (%)"),):
    sc = 100 / TAU if col == 8 else 1.0; q.axhline(0, color=INK, lw=1.6, label="기준 (그 자리에서 평형)")
    q.plot(bef[:, 0], sc * bef[:, col], "o", color=RD, ms=8, mfc="white", mew=1.8, label="바꾸기 전: 균일 원판, 요소 값, $r_s$ = 500 b")
    q.plot(aft[:, 0], sc * aft[:, col], "o", color=BL, ms=7, label="바꾼 뒤: Cai 분포, 보간, $r_s = 6a$")
    q.set_xticks(range(1, 8)); q.tick_params(labelsize=11.5); q.grid(alpha=0.25); q.set_xlabel("전위 번호 (0 = 고정된 맨 앞, 7 = 맨 뒤)", fontsize=12.5); q.set_ylabel(yl, fontsize=12.5)
ax[0].legend(fontsize=11.5)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150); print("wrote", sys.argv[1])
