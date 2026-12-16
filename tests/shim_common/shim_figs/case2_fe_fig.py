"""Case 2, calculation against the analytic solution: stress on dislocation B from A (opposite Burgers vector, distance d)
in the cylinder, as ParaDiS computes it in the coupled calculation (FE stress + correction), before and after the changes.
    before: uniform disc (R_tol = 400 b), element value, r_s = 500 b          c2d_h100_a400_const_e400_t500.csv
    after : Cai distribution a = 400 b cut at 4a, interpolation, r_s = 6a     ic2_mid1_interp_e400_t2400.csv
csv columns: d, fe_stress_MPa, paradis_total, reference (negative = towards the partner; plotted with the sign flipped)
usage: python case2_fe_fig.py <dir with the csv> <out png>
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
INK, BL, RD = "#222222", "#3b6fb6", "#d1603d"
D = sys.argv[1]; ld = lambda n: np.genfromtxt(os.path.join(D, n + ".csv"), delimiter=",", skip_header=1)[:, :4]
bef, aft, mid = ld("c2d_h100_a400_const_e400_t500"), ld("ic2_mid1_interp_e400_t2400"), ld("ic2_mid1_const_e400_t2400")
assert np.allclose(bef[:, 3], aft[:, 3])

R, RC = 3900.0, 0.1                                                    # closed form of the slide against the reference column
c = bef[:, 0] / 2; f = 2 * c / (4 * c * c + RC * RC) - c / (R * R - c * c) - c * (1 / (R * R + c * c) + 2 * R * R * (R * R - c * c) / (R * R + c * c) ** 3)
k = -bef[:, 3] / f; print("reference / closed form (= D b, MPa b): min %.4f max %.4f" % (k.min(), k.max()))
for nm, t in (("before (disc, element value, r_s 500)", bef), ("Cai, element value, r_s 2400", mid), ("after (Cai, interpolation, r_s 2400)", aft)):
    e = np.abs(t[:, 2] / t[:, 3] - 1) * 100; print("%-40s error max %.1f %% (d = %g b), mean %.1f %%" % (nm, e.max(), t[e.argmax(), 0], e.mean()))

fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.6)); q = ax[0]
q.plot(bef[:, 0], -bef[:, 3], "-", color=INK, lw=1.8, label="해석해: (1) + (2) + (3)", zorder=2)
q.plot(bef[:, 0], -bef[:, 2], "o", color=RD, ms=6.5, mfc="white", mew=1.6, label="바꾸기 전: 균일 원판, 요소 값, $r_s$ = 500 b", zorder=3)
q.plot(aft[:, 0], -aft[:, 2], "o", color=BL, ms=5.5, label="바꾼 뒤: Cai 분포, 보간, $r_s = 6a$", zorder=4)
q.axvline(500, color=RD, lw=0.9, ls=":"); q.text(515, 70, "바꾸기 전의 $r_s$", color=RD, fontsize=11)
q.set_yscale("log"); q.set_ylim(1, 150); q.set_xlim(0, 2080); q.tick_params(labelsize=11.5)
q.set_xlabel("두 전위 사이의 거리 $d$ (b)", fontsize=12.5); q.set_ylabel("B가 받는 전단 응력 (MPa), + = A 쪽으로", fontsize=12.5); q.legend(fontsize=11.5); q.grid(alpha=0.25, which="both")
q = ax[1]
q.axhline(1, color=INK, lw=1.8, zorder=2)
q.plot(bef[:, 0], bef[:, 2] / bef[:, 3], "o", color=RD, ms=6.5, mfc="white", mew=1.6, zorder=3)
q.plot(aft[:, 0], aft[:, 2] / aft[:, 3], "o", color=BL, ms=5.5, zorder=4)
q.axvline(500, color=RD, lw=0.9, ls=":"); q.set_ylim(0.3, 1.5); q.set_xlim(0, 2080); q.tick_params(labelsize=11.5)
q.set_xlabel("두 전위 사이의 거리 $d$ (b)", fontsize=12.5); q.set_ylabel("계산 / 해석해", fontsize=12.5); q.grid(alpha=0.25)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150); print("wrote", sys.argv[2])
