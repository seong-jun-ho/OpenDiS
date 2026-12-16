"""Stroh check with the coupled code (as the DDP check of Zheng, Balint, Dunne, Int. J. Plast. 87 (2016) 15, section 3.1):
N = 100 edge dislocations at the reference equilibrium of a pile-up in a cylinder (FE run of stroh100_run.sh, last
window).  Normal stress s_n on the plane through the head at the angle theta (= hoop stress at (r, theta) about the
head, theta towards the tensile side), at the centres of the FE elements:

  coupled     FE element stress  +  SUM over the dislocations closer than r_s of (singular - spread(a)) field
              (the rule of the force law of the coupled code, evaluated here at points off the slip plane)
  reference   singular fields of the 100 dislocations + image of the cylinder surface (closed body, same positions)
  Stroh       s_n / tau = 3/2 sqrt(L / r) sin(theta) cos(theta / 2),  L = 2 D N / tau     (infinite medium, r << L)

The spread field of one dislocation is the closed form of Cai et al. (JMPS 54 (2006) 561) for an infinite straight edge
dislocation (the distribution 2 a^4 / (pi (rho^2 + a^2)^3) in the plane); it is checked below against a quadrature.
The uniform applied tau is in none of the three (it is not in the FE run and not in Stroh's formula).
usage: python stroh100_eval.py <FE work dir> <out png> <a> <r_s> [csv of pileup_force.py]
"""
import csv
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cyl_image

plt.rcParams["font.family"] = "Malgun Gothic"; plt.rcParams["axes.unicode_minus"] = False; plt.rcParams["mathtext.fontset"] = "dejavusans"
W, out, a, rs = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
case = json.load(open(os.path.join(W, "case.json")))
R, tau, h, n = case["R"], case["tau"], case["h"], int(case["n"]); D = case["mu"] / (2 * np.pi * (1 - case["nu"]))
xd = np.array(case["xeq"]); L = 2 * D * n / tau
f = sorted(glob.glob(os.path.join(W, "out", "moose_result_w*.csv")))[-1]; k = int(os.path.basename(f)[14:18])
pos = {int(r["window"]): [float(r[c]) for c in r if c != "window"] for r in csv.DictReader(open(os.path.join(W, "positions.csv")))}
assert np.abs(np.array(pos[k]) - xd).max() < 1e-5, "last window is not the final configuration"
hdr = open(f).readline().strip().split(","); t = np.loadtxt(f, delimiter=",", skiprows=1)
ex, ey = t[:, hdr.index("x")], t[:, hdr.index("y")]
fe_all = np.array([t[:, hdr.index(c)] for c in ("s_xx", "s_yy", "s_xy")])
BL, RD, GR, INK = "#3b6fb6", "#d1603d", "#4d9a6a", "#222222"


def cai(u, v, a=a):
    """spread field (s_xx, s_yy, s_xy) / (D b) of an edge dislocation b = +x at the origin, at (u, v)"""
    q = u * u + v * v + a * a
    return np.array([-v / q * (1 + 2 * (u * u + a * a) / q), v / q * (1 - 2 * (v * v + a * a) / q), u / q * (1 - 2 * v * v / q)])


def sing(u, v):
    q = (u * u + v * v) ** 2
    return np.array([-v * (3 * u * u + v * v) / q, v * (u * u - v * v) / q, u * (u * u - v * v) / q])


def hoop(s, thd):
    """normal stress on the plane at theta (degrees, towards y < 0): the polar angle of the point is -theta"""
    c, sn = np.cos(-np.radians(thd)), np.sin(-np.radians(thd))
    return s[0] * sn * sn + s[1] * c * c - 2 * s[2] * sn * c


# ---- check of the closed form of the spread field: quadrature of the singular field over the distribution
rq = np.concatenate([np.arange(0.5, 6 * a, 1.0), np.geomspace(6 * a, 2.0e6, 400)]); drq = np.gradient(rq); tq = (np.arange(720) + 0.5) * 2 * np.pi / 720
Rq, Tq = np.meshgrid(rq, tq, indexing="ij"); wq = (2 * a ** 4 / (np.pi * (Rq ** 2 + a ** 2) ** 3) * Rq * drq[:, None]).ravel(); wq /= wq.sum()
sx, sy = (Rq * np.cos(Tq)).ravel(), (Rq * np.sin(Tq)).ravel(); worst = 0.0
for u, v in ((300.3, -410.7), (55.1, -120.3), (-800.2, -333.3), (1500.4, -2000.9)):
    num = (wq * sing(u - sx, v - sy)).sum(1); worst = max(worst, np.abs(num - cai(u, v)).max() / np.abs(cai(u, v)).max())
print("closed form of the spread field against the quadrature at 4 points: largest difference %.2e of the largest component" % worst)

# ---- points: element centres around the head
px, py = ex - xd[0], ey
rr, th = np.hypot(px, py), np.degrees(np.arctan2(-py, px))
tha = np.abs(th) if os.environ.get("STROH_BOTH") else th          # STROH_BOTH=1: both sides of the slip plane (th < 0 = the side y > 0)
sel = (rr > 0.5 * h) & (rr < 0.7 * L) & (tha > 4) & (tha < 176) & (np.hypot(ex, ey) < 0.9 * R)
X, Y, rr, th, fe = ex[sel], ey[sel], rr[sel], th[sel], fe_all[:, sel]
U = X[:, None] - xd[None, :]; V = Y[:, None] + 0 * xd[None, :]; near = np.hypot(U, V) < rs
vo, sp = D * sing(U, V), D * cai(U, V)                                 # (3, points, dislocations)
cor = ((vo - sp) * near).sum(2); corfull = (vo - sp).sum(2)
img = np.array(cyl_image.Image(R, D).solve([(float(v), 1.0) for v in xd]).stress(X, Y))
ref_inf = vo.sum(2); ref = ref_inf + img
sn_fe, sn_c, sn_cf, sn_r, sn_ri = hoop(fe, th), hoop(fe + cor, th), hoop(fe + corfull, th), hoop(ref, th), hoop(ref_inf, th)
stroh = lambda r, thd: tau * 1.5 * np.sqrt(L / r) * np.sin(np.radians(thd)) * np.cos(np.radians(thd) / 2)
sn_s = stroh(rr, th)
np.savez(os.path.splitext(out)[0] + "_points.npz", X=X, Y=Y, rr=rr, th=th, sn_fe=sn_fe, sn_c=sn_c, sn_r=sn_r, sn_ri=sn_ri, xd=xd, R=R, D=D, tau=tau, L=L, a=a, rs=rs, h=h)   # for stroh100_cyl.py

print("%s, window %d: N = %d, tau %g MPa, L = %.0f b, pile-up %.0f b, first spacing %.2f b, head %.0f b from the surface;  h %g, a %g, r_s %g;  %d element centres (r %.0f - %.0f b)"
      % (os.path.basename(W.rstrip("/\\")), k, n, tau, L, xd[0] - xd[-1], xd[0] - xd[1], R - xd[0], h, a, rs, len(X), rr.min(), rr.max()))
for name, i in (("s_xx", 0), ("s_yy", 1), ("s_xy", 2)):
    e = fe[i] - (sp.sum(2)[i] + img[i])
    print("  FE %s against (spread fields + image): rms %.2f MPa, largest %.1f MPa  (rms of the field %.1f MPa)" % (name, np.sqrt((e ** 2).mean()), np.abs(e).max(), np.sqrt((fe[i] ** 2).mean())))
rows = []
# ---- which width does the FE field have?  rms of FE - (spread(a') + image) over the three components, a' scanned
sc = []
for ae in np.arange(0.5 * a, 1.26 * a, 0.05 * a):
    e = fe - (D * cai(U, V, ae).sum(2) + img); sc.append((ae, np.sqrt((e ** 2).mean()), np.sqrt((e[:, rr > 2 * a] ** 2).mean())))
sc = np.array(sc); ab = sc[sc[:, 1].argmin(), 0]
print("  FE field against spread fields of the width a' (rms over s_xx, s_yy, s_xy, MPa; all points | points with r > 2a): " + ",  ".join("%g: %.2f | %.2f" % tuple(q) for q in sc[::2]))
print("  smallest rms at a' = %g (a = %g)" % (ab, a))
corb = ((vo - D * cai(U, V, ab)) * near).sum(2); sn_cb = hoop(fe + corb, th)
print("  40 < theta < 110 deg, by distance from the head (ratios of s_n: mean [min, max]):")
print("      r / L          r (b)    points | coupled / reference       | FE alone / reference | reference / Stroh | infinite body / Stroh | coupled / Stroh")
for lo, hi in ((0.004, 0.01), (0.01, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.4)):
    m = (rr >= lo * L) & (rr < hi * L) & (th > 40) & (th < 110)
    if not m.any():
        continue
    q = sn_c[m] / sn_r[m]
    print("   %5.3f - %5.3f  %5.0f - %5.0f  %5d | %.4f [%.4f, %.4f] | %.3f                | %.3f             | %.3f                 | %.3f"
          % (lo, hi, lo * L, hi * L, m.sum(), q.mean(), q.min(), q.max(), (sn_fe[m] / sn_r[m]).mean(), (sn_r[m] / sn_s[m]).mean(), (sn_ri[m] / sn_s[m]).mean(), (sn_c[m] / sn_s[m]).mean()))
    print("        with a' = %g in the correction: coupled / reference %.4f [%.4f, %.4f]" % (ab, (sn_cb[m] / sn_r[m]).mean(), (sn_cb[m] / sn_r[m]).min(), (sn_cb[m] / sn_r[m]).max()))
    rows.append((lo, hi, m.sum(), q.mean(), q.min(), q.max(), (sn_fe[m] / sn_r[m]).mean(), (sn_r[m] / sn_s[m]).mean(), (sn_ri[m] / sn_s[m]).mean(), (sn_c[m] / sn_s[m]).mean()))
m = (th > 40) & (th < 110); d = (sn_c - sn_r)[m]; df = (sn_cf - sn_r)[m]
print("  all %d points with 40 < theta < 110: coupled - reference rms %.2f MPa = %.2f %% of the rms reference (%.1f MPa), largest %.1f MPa;   with the correction of ALL dislocations (no r_s): rms %.2f MPa"
      % (m.sum(), np.sqrt((d ** 2).mean()), 100 * np.sqrt((d ** 2).mean()) / np.sqrt((sn_r[m] ** 2).mean()), np.sqrt((sn_r[m] ** 2).mean()), np.abs(d).max(), np.sqrt((df ** 2).mean())))
m = np.abs(th - 70.5) < 3; kk = m & (rr > 0.01 * L) & (rr < 0.1 * L)
for name, s in (("coupled", sn_c), ("reference", sn_r), ("FE alone", sn_fe)):
    p = np.polyfit(np.log(rr[kk]), np.log(np.abs(s[kk])), 1)[0]
    print("  slope d ln s_n / d ln r at theta 70.5 +- 3 deg, r / L 0.01 - 0.1 (%d points): %s %.3f   (Stroh -0.5)" % (kk.sum(), name, p))
tb = np.arange(10, 172, 4.0)
for v in (0.01, 0.03, 0.1):
    mr = np.abs(rr / (v * L) - 1) < 0.15
    amax = lambda s: tb[np.argmax([s[mr & (np.abs(th - q) < 2)].mean() if (mr & (np.abs(th - q) < 2)).any() else -1e9 for q in tb])]
    print("  r / L = %g +- 15 %%: angle of the largest s_n (4-degree bins): coupled %.0f, reference %.0f deg   (Stroh 70.5)" % (v, amax(sn_c), amax(sn_r)))

# ---- figure
fig, ax = plt.subplots(2, 3, figsize=(16.5, 9.6)); ax = ax.ravel()
m = np.abs(th - 70.5) < 3; o = np.argsort(rr[m]); rl = np.geomspace(rr.min(), 0.7 * L, 200)
ax[0].loglog(rr[m][o] / L, sn_r[m][o] / tau, "-", color=INK, lw=1.2, label="기준: 전위 100개의 정확한 합 + 원통 표면 상")
ax[0].loglog(rr[m][o] / L, sn_fe[m][o] / tau, "s", color="0.6", ms=3.5, mfc="none", label="FE 응력만")
ax[0].loglog(rr[m][o] / L, sn_c[m][o] / tau, "o", color=BL, ms=4, label="결합: FE + ($r<r_s$ 전위의 특이 $-$ 퍼진 응력)")
ax[0].loglog(rl / L, stroh(rl, 70.5) / tau, "--", color=RD, lw=1.2, label="Stroh: $\\frac{3}{2}\\sqrt{L/r}\\,\\sin\\theta\\cos\\frac{\\theta}{2}$")
for v, s in ((h, "$h$"), (a, "$a$"), (rs, "$r_s$")):
    ax[0].axvline(v / L, color="0.75", lw=0.8, ls=":"); ax[0].text(v / L, 0.03, s, transform=ax[0].get_xaxis_transform(), fontsize=9, ha="left", color="0.4")
ax[0].set_xlabel("$r/L$"); ax[0].set_ylabel("$\\sigma_n/\\tau$"); ax[0].set_title("(a) 머리에서의 거리에 대해, $\\theta$ = 70.5° ± 3°", fontsize=11, loc="left"); ax[0].legend(fontsize=8.5)
for v, c in ((0.03, BL), (0.06, GR), (0.1, RD)):
    mr = np.abs(rr / (v * L) - 1) < 0.08; o = np.argsort(th[mr])
    ax[1].plot(th[mr][o], sn_r[mr][o] / stroh(rr[mr][o], 70.5), "-", color=c, lw=1.0)
    ax[1].plot(th[mr][o], sn_c[mr][o] / stroh(rr[mr][o], 70.5), "o", color=c, ms=3.2, label="결합, $r/L$ = %g ± 8 %%" % v)
tl = np.linspace(4, 176, 200); ax[1].plot(tl, stroh(1.0, tl) / stroh(1.0, 70.5), "--", color=INK, lw=1.2, label="Stroh의 각도 의존")
ax[1].axvline(70.5, color="0.5", lw=0.8, ls=":"); ax[1].set_xlabel("$\\theta$ (도)"); ax[1].set_ylabel("$\\sigma_n(r,\\theta)\\,/\\,\\sigma_n^{Stroh}(r, 70.5°)$")
ax[1].set_title("(b) 각도에 대해 (점 = 결합, 실선 = 기준)", fontsize=11, loc="left"); ax[1].legend(fontsize=8.5)
m = (th > 40) & (th < 110) & (rr < 0.4 * L)
ax[2].semilogx(rr[m] / L, sn_fe[m] / sn_r[m], "s", color="0.7", ms=2, mfc="none", label="FE 응력만 / 기준")
ax[2].semilogx(rr[m] / L, sn_c[m] / sn_r[m], "o", color=BL, ms=2.2, label="결합 / 기준")
ax[2].semilogx(rr[m] / L, sn_cb[m] / sn_r[m], ".", color=RD, ms=2.5, label="결합 / 기준, 보정의 폭을 $a'$ = %g 로" % ab)
ax[2].axhline(1, color=INK, lw=0.8); ax[2].set_ylim(0.9, 1.1); ax[2].axvline(rs / L, color="0.6", lw=0.8, ls=":"); ax[2].axvline(2 * a / L, color="0.6", lw=0.8, ls=":"); ax[2].set_xlabel("$r/L$"); ax[2].set_ylabel("비")
ax[2].set_title("(c) 기준에 대한 비, 40° < $\\theta$ < 110° 의 요소 중심 %d개" % m.sum(), fontsize=11, loc="left"); ax[2].legend(fontsize=8.5)
ax[3].semilogx(rr[m] / L, sn_r[m] / sn_s[m], ".", color=INK, ms=2.5, label="기준(원통) / Stroh")
ax[3].semilogx(rr[m] / L, sn_ri[m] / sn_s[m], ".", color=GR, ms=2.5, label="무한 매질의 정확한 합 / Stroh")
ax[3].semilogx(rr[m] / L, sn_c[m] / sn_s[m], ".", color=BL, ms=2.5, label="결합 / Stroh")
ax[3].axhline(1, color=RD, lw=0.9, ls="--"); ax[3].set_ylim(0.3, 1.5); ax[3].set_xlabel("$r/L$"); ax[3].set_ylabel("비")
ax[3].set_title("(d) Stroh 식에 대한 비 (같은 점들; 퍼짐 = 각도 차이)", fontsize=11, loc="left"); ax[3].legend(fontsize=8.5)
if len(sys.argv) > 5 and os.path.exists(sys.argv[5]):
    F = np.loadtxt(sys.argv[5], delimiter=",", skiprows=1); i = F[:, 0]
    ax[4].plot(i[1:], 100 * F[1:, 8] / tau, "o-", color=BL, ms=3, lw=0.8); ax[4].axhline(0, color=INK, lw=0.8)
    ax[4].set_xlabel("전위 번호 (0 = 고정된 머리)"); ax[4].set_ylabel("남는 힘 / $\\tau b$ (%)")
    ax[4].set_title("(e) 기준 평형 위치에서 결합 코드가 주는 힘 + $\\tau$", fontsize=11, loc="left")
    ax[5].plot(i[1:], F[1:, 9], "o-", color=RD, ms=3, lw=0.8); ax[5].axhline(0, color=INK, lw=0.8)
    ax[5].set_xlabel("전위 번호"); ax[5].set_ylabel("b"); ax[5].set_title("(f) 그 힘이 0이 되려면 옮겨야 하는 거리 (선형 추정)", fontsize=11, loc="left")
    fr = np.abs(F[1:, 8]) / tau
    print("  force (ParaDiS, one step): residual on the 99 free dislocations / tau: mean %.2f %%, max %.2f %% (dislocation %d);  |dx| mean %.2f b, max %.2f b;  head: coupled %.1f, reference %.1f MPa b (%.2f %%)"
          % (100 * fr.mean(), 100 * fr.max(), 1 + fr.argmax(), np.abs(F[1:, 9]).mean(), np.abs(F[1:, 9]).max(), F[0, 7], F[0, 3] + F[0, 4], 100 * (F[0, 7] / (F[0, 3] + F[0, 4]) - 1)))
else:
    ax[4].axis("off"); ax[5].axis("off")
from matplotlib.ticker import FuncFormatter
for q in ax:
    q.grid(alpha=0.25, which="both")
    for axis, sc_ in ((q.xaxis, q.get_xscale()), (q.yaxis, q.get_yscale())):
        if sc_ == "log":                               # the Korean font has no minus sign for the powers of ten
            axis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
fig.suptitle("Stroh 검증: 전위 %d개 파일업 (원통 $R$ = %g b, $\\tau$ = %g MPa, $L$ = %.0f b; $h$ = %g, $a$ = %g, $r_s$ = %g b)" % (n, R, tau, L, h, a, rs), fontsize=12)
fig.tight_layout(); fig.savefig(out, dpi=140); print("wrote", out)
np.savetxt(os.path.splitext(out)[0] + ".csv", np.array(rows), delimiter=",", header="rL_lo,rL_hi,points,coupled_over_ref_mean,min,max,fe_over_ref,ref_over_stroh,inf_over_stroh,coupled_over_stroh", comments="")
