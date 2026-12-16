"""Case 1, uniform disc -> Cai distribution, WITH the FE results: points = FE element values (rows of elements next to the
slip plane, y = +-h/2), lines = analytic solution of the same spreading at the same y.
  before : original code (uniform disc, R_tol = 400 b)      run c1_e8_h100_a400
  after  : Cai weight a = 400 b cut at 4a, slip conserved   run ic1_mid1
usage: python case1_fe_fig.py <dir with <run>_row.csv, <run>_all.csv> <before png> <cmp png>
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
D_, a, R, h, U = sys.argv[1], 400.0, 4000.0, 100.0, 1000.0
INK, BL, RD, GR = "#222222", "#3b6fb6", "#d1603d", "#4d9a6a"
BEF, AFT = "c1_e8_h100_a400", "ic1_mid1"


def disc(x, y):
    r2 = np.maximum(x * x + y * y, 1e-30)
    return np.where(r2 >= a * a, U * x * ((x * x - y * y) / r2 ** 2 - a * a * (x * x - 3 * y * y) / (2 * r2 ** 3)), U * x / (2 * a * a))


cai = lambda x, y: U * x * (x * x - y * y + a * a) / (x * x + y * y + a * a) ** 2
volt = lambda x, y: U * x * (x * x - y * y) / np.maximum(x * x + y * y, 1e-30) ** 2
ref_b = lambda x, y: disc(x, y) - U * x / R ** 2
ref_a = lambda x, y: cai(x, y) - U * x / (R * R + a * a)


def rows(run):
    A = np.loadtxt(os.path.join(D_, run + "_row.csv"), delimiter=",", skiprows=1); x, y, s = A.T
    s = s * np.sign(np.sum(s * x))                                             # sign convention of the run: positive ahead of the dislocation
    return x, y, s


def field(run):
    A = np.loadtxt(os.path.join(D_, run + "_all.csv"), delimiter=",", skiprows=1); x, y, s = A.T
    return x, y, s * np.sign(np.sum(s * x * (np.abs(y) < 60)))


xb, yb, sb = rows(BEF); xa, ya, sa = rows(AFT); xl = np.linspace(-R, R, 1601); yl = 0 * xl + h / 2
print("rows: before %d points, after %d points; FE max before %.3f (analytic %.3f), after %.3f (analytic %.3f)" % (len(xb), len(xa), sb.max(), ref_b(xl, yl).max(), sa.max(), ref_a(xl, yl).max()))

# ---------------------------------------------------------------- before: FE points on the analytic line, FE map
fig, ax = plt.subplots(1, 2, figsize=(14.5, 6.0), gridspec_kw=dict(width_ratios=[1.25, 1])); q = ax[0]
q.plot(xl, ref_b(xl, yl), "-", color=RD, lw=1.6, label="해석해: 균일 원판(반경 $a$) + image")
q.plot(xb, sb, "o", color=RD, ms=4.2, mfc="white", mew=1.1, label="FE (원래 코드): 슬립면 위아래 요소 줄, $y = \\pm 50$ b")
vv = np.where(np.abs(xl) < 120, np.nan, volt(xl, 0 * xl) - U * xl / R ** 2); q.plot(xl, vv, "-", color="0.6", lw=1.0, label="선에 집중된 전위 + image")
q.axhline(0, color="0.5", lw=0.7); q.axvspan(-a, a, color=RD, alpha=0.06); q.set_ylim(-1.6, 1.6)
q.set_xlabel("$x$ (b)"); q.set_ylabel("$\\sigma_{xy}$  /  ($Db$ / 1000 b)"); q.set_title("(a) 슬립면을 따라: 점 = FE, 선 = 해석해", fontsize=11.5, loc="left"); q.legend(fontsize=9.5, loc="upper left"); q.grid(alpha=0.25)
x, y, s = field(BEF); q = ax[1]
c = q.scatter(x, y, c=np.clip(s, -1.5, 1.5), s=7.5, marker="s", cmap="RdBu_r", vmin=-1.5, vmax=1.5, linewidths=0)
th = np.linspace(0, 2 * np.pi, 400); q.plot(R * np.cos(th), R * np.sin(th), color=INK, lw=1.2); q.plot(a * np.cos(th), a * np.sin(th), color=RD, lw=1.0, ls="--")
q.plot([0], [0], marker="$\\perp$", color=INK, ms=14); q.set_aspect("equal"); q.set_xlabel("$x$ (b)"); q.set_ylabel("$y$ (b)")
q.set_xticks([-4000, -2000, 0, 2000, 4000]); q.set_yticks([-4000, -2000, 0, 2000, 4000]); q.set_title("(b) FE의 요소 응력 (요소 %d개, 점 하나 = 요소 하나)" % len(x), fontsize=11.5, loc="left")
fig.colorbar(c, ax=q, shrink=0.85, pad=0.02, ticks=[-1.5, -1, -0.5, 0, 0.5, 1, 1.5]).set_label("$\\sigma_{xy}$ / ($Db$ / 1000 b)")
fig.suptitle("바꾸기 전: 균일 원판으로 퍼뜨린 원래 코드의 FE 결과와 그 해석해  ($R_{tol}$ = 400 b, 요소 100 b, $R$ = 4000 b)", fontsize=12.5)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150); print("wrote", sys.argv[2])

# ---------------------------------------------------------------- before / after with FE points
fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.6)); q = ax[0]; m = np.abs(xl) <= 2400
q.plot(xl[m], ref_b(xl, yl)[m], "-", color=RD, lw=1.3); q.plot(xl[m], ref_a(xl, yl)[m], "-", color=BL, lw=1.3)
k = np.abs(xb) <= 2400; q.plot(xb[k], sb[k], "o", color=RD, ms=4.5, mfc="white", mew=1.1, label="FE, 바꾸기 전 (균일 원판)")
k = np.abs(xa) <= 2400; q.plot(xa[k], sa[k], "s", color=BL, ms=4.0, label="FE, 바꾼 뒤 (Cai 분포)")
q.plot([], [], "-", color="0.3", lw=1.3, label="선 = 각 분포의 해석해"); q.axhline(0, color="0.5", lw=0.7); q.set_ylim(-1.6, 1.6)
q.set_xlabel("$x$ (b), 요소 줄 $y = \\pm 50$ b"); q.set_ylabel("$\\sigma_{xy}$  /  ($Db$ / 1000 b)"); q.set_title("(a) FE의 $\\sigma_{xy}$", fontsize=11.5, loc="left"); q.legend(fontsize=9.5, loc="upper left"); q.grid(alpha=0.25)
q = ax[1]; xr = np.linspace(0.12 * a, 6 * a, 500); yr = 0 * xr + h / 2
q.plot(xr / a, ref_b(xr, yr) / ref_a(xr, yr), "-", color=RD, lw=1.3)
for xx, yy, ss, col, mk, lab in ((xb, yb, sb, RD, "o", "FE, 바꾸기 전"), (xa, ya, sa, BL, "s", "FE, 바꾼 뒤")):
    k = (xx > 0.12 * a) & (xx <= 6 * a)                      # the side the dislocation has not swept
    q.plot(np.abs(xx[k]) / a, ss[k] / ref_a(xx[k], yy[k]), mk, color=col, ms=4.2, mfc="white" if mk == "o" else col, mew=1.1, label=lab)
q.axhline(1, color=BL, lw=1.0); q.set_ylim(0.45, 1.25); q.set_xlabel("전위 앞쪽의 거리 $x/a$"); q.set_ylabel("FE의 $\\sigma_{xy}$  /  Cai 분포의 해석해")
q.set_title("(b) DD의 보정식이 가정한 응력에 대한 비", fontsize=11.5, loc="left"); q.legend(fontsize=9.5, loc="lower right"); q.grid(alpha=0.25)
q = ax[2]
for xx, yy, ss, col, mk, rs, lab in ((xb, yb, sb, RD, "o", 500.0, "바꾸기 전: 균일 원판, $r_s$ = 500 b"), (xa, ya, sa, BL, "s", 6 * a, "바꾼 뒤: Cai 분포, $r_s = 6a$")):
    k = (xx > 0.35 * a) & (xx <= 7.5 * a); d = xx[k]
    img = -U * xx[k] / (R * R if mk == "o" else R * R + a * a)                              # the image part is not what the pair correction is about: taken out
    tot = (ss[k] - img) + np.where(d < rs, volt(xx[k], yy[k]) - cai(xx[k], yy[k]), 0.0)
    q.plot(d / a, tot / volt(xx[k], yy[k]), mk, color=col, ms=4.2, mfc="white" if mk == "o" else col, mew=1.1, label=lab)
q.axhline(1, color="0.5", lw=0.7); q.set_ylim(0.5, 1.25); q.set_xlabel("두 전위 사이의 거리 $d/a$"); q.set_ylabel("(FE 응력 + DD 보정)  /  $Db\\,d/(d^2+r_c^2)$")
q.set_title("(c) 다른 전위가 받게 되는 응력 (image 제외)", fontsize=11.5, loc="left"); q.legend(fontsize=9.5, loc="lower right"); q.grid(alpha=0.25)
fig.suptitle("바꾸기 전과 후의 FE 결과  ($a$ = 400 b, 요소 100 b; 점 = FE의 요소 값, 선 = 해석해)", fontsize=12.5)
fig.tight_layout(); fig.savefig(sys.argv[3], dpi=150); print("wrote", sys.argv[3])
for xx, yy, ss, lab in ((xb, yb, sb, "before"), (xa, ya, sa, "after")):
    k = (xx > 0.35 * a) & (xx <= 5 * a); r = ss[k] / (ref_b if lab == "before" else ref_a)(xx[k], yy[k])
    print("%s: FE / its own analytic solution for 0.35a < x < 5a (ahead): mean %.4f, min %.4f, max %.4f" % (lab, r.mean(), r.min(), r.max()))

# ---- two panels: (a) FE points and the two analytic lines, (c) what another dislocation gets (the formulas are on the slide)
if len(sys.argv) > 4:
    fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.2)); q = ax[0]; m = np.abs(xl) <= 2400
    q.plot(xl[m], ref_b(xl, yl)[m], "-", color=RD, lw=1.6, label="해석해, 균일 원판"); q.plot(xl[m], ref_a(xl, yl)[m], "-", color=BL, lw=1.6, label="해석해, Cai 분포")
    k = np.abs(xb) <= 2400; q.plot(xb[k], sb[k], "o", color=RD, ms=5.5, mfc="white", mew=1.3, label="FE, 바꾸기 전 (균일 원판)")
    k = np.abs(xa) <= 2400; q.plot(xa[k], sa[k], "s", color=BL, ms=4.8, label="FE, 바꾼 뒤 (Cai 분포)")
    q.axhline(0, color="0.5", lw=0.7); q.set_ylim(-1.6, 1.6); q.tick_params(labelsize=11.5)
    q.set_xlabel("$x$ (b), 슬립면 위아래 요소 줄 $y = \\pm 50$ b", fontsize=12.5); q.set_ylabel("$\\sigma_{xy}$  /  ($Db$ / 1000 b)", fontsize=12.5)
    q.set_title("FE의 $\\sigma_{xy}$와 해석해", fontsize=12.5, loc="left"); q.legend(fontsize=11, loc="upper left"); q.grid(alpha=0.25)
    q = ax[1]; RC = 5.0; pair = lambda x, y: U * x * (x * x - y * y + RC * RC) / (x * x + y * y + RC * RC) ** 2      # what ParaDiS alone computes for the pair (core r_c)
    for xx, yy, ss, col, mk, rs, lab in ((xb, yb, sb, RD, "o", 500.0, "바꾸기 전: 균일 원판, $r_s$ = 500 b"), (xa, ya, sa, BL, "s", 6 * a, "바꾼 뒤: Cai 분포, $r_s = 6a$")):
        k = (xx > 0.35 * a) & (xx <= 7.5 * a); d = xx[k]; img = -U * xx[k] / (R * R if mk == "o" else R * R + a * a)
        tot = (ss[k] - img) + np.where(d < rs, pair(xx[k], yy[k]) - cai(xx[k], yy[k]), 0.0)
        q.plot(d / a, tot / pair(xx[k], yy[k]), mk, color=col, ms=5.5 if mk == "o" else 4.8, mfc="white" if mk == "o" else col, mew=1.3, label=lab)
    q.axhline(1, color="0.5", lw=0.7); q.set_ylim(0.5, 1.25); q.tick_params(labelsize=11.5)
    q.set_xlabel("두 전위 사이의 거리 $d/a$ (전위 앞쪽)", fontsize=12.5); q.set_ylabel("(FE 응력 + DD 보정)   /   $Db\\,d/(d^2+r_c^2)$", fontsize=12.5)
    q.set_title("FE 응력 + DD 보정, ParaDiS만의 쌍 응력에 대한 비", fontsize=12.5, loc="left"); q.legend(fontsize=11, loc="lower right"); q.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(sys.argv[4], dpi=150); print("wrote", sys.argv[4])