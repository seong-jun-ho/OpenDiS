# -*- coding: utf-8 -*-
"""Make tests/verify2_opposite_dislocation_pair/test_pair_axis.py from tests/test24_pair/test_pair_force.py (which is not touched):
case 2 in Shim's configuration (fe_moose/cases/case2c_make.py, run ic2_mid1): the pair is created on the axis and
the two move APART by STEP_D b each per step, so the slipped strip is the strip between them (no slip reaches the
free surface).  Our FE is ABAQUS/Explicit and rings, so the walk stops for N_HOLD steps at each separation of HOLD_D;
the hold schedule is written to output/hold_schedule.csv at the START (it survives a time-out).

  STEP_D  = 25          b per step for each dislocation (Shim: step = 25)
  HOLD_D  = 100,200,400,800,1200,2000   separations to hold at (b)
  N_HOLD  = 16
  X0      = 0.5         start at -X0 / +X0 (the driver tells the two lines apart by the sign of x)

usage: python3 make_pair_axis_driver.py <test24 driver> <out driver>
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
s = open(src, encoding='utf-8').read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:70])
    s = s.replace(a, b)


rep("""force_log = []
""", """force_log = []
# Shim's case-2 configuration (2026-12-07): created on the axis, moving apart.
STEP_D = float(os.environ.get('STEP_D', '25'))
HOLD_D = [float(v) for v in os.environ.get('HOLD_D', '100,200,400,800,1200,2000').split(',')]
N_HOLD = int(os.environ.get('N_HOLD', '16'))
X0 = float(os.environ.get('X0', '0.5'))


def axis_paths():
    \"\"\"x of line (2) per step (line (1) = -x): +STEP_D per step from X0, N_HOLD more steps at each HOLD_D/2\"\"\"
    xs, hold = [], []
    targets = sorted(0.5 * d for d in HOLD_D)
    x, k = X0, 0
    while k < len(targets):
        x = min(x + STEP_D, targets[k]) if x < targets[k] else x
        xs.append(x); hold.append(0)
        if abs(x - targets[k]) < 1e-9:
            hold[-1] = 1
            for _ in range(N_HOLD):
                xs.append(x); hold.append(1)
            k += 1
    return xs, hold
""")
rep("""    xt1, xt2 = -0.5 * D_PERP, +0.5 * D_PERP
    p1 = np.concatenate([np.linspace(-R_CYL, xt1, N_STEP + 1)[1:],
                         np.full(N_SETTLE, xt1)])
    p2 = np.concatenate([np.linspace(+R_CYL, xt2, N_STEP + 1)[1:],
                         np.full(N_SETTLE, xt2)])
    net = pair(-R_CYL, +R_CYL, L_CYL, N_NODE)
""", """    xs, hold = axis_paths()
    p2 = np.array(xs)
    p1 = -p2
    os.makedirs('output', exist_ok=True)
    np.savetxt('output/hold_schedule.csv', np.column_stack([np.arange(len(xs)), 2 * p2, hold]),
               header='step,d,hold', delimiter=',', comments='')
    net = pair(-X0, +X0, L_CYL, N_NODE)
    print('    + CREATED ON THE AXIS (Shim case2c): start at -/+%.2f b, %.1f b per step each, '
          'holding %d steps at d = %s;  %d steps in all'
          % (X0, STEP_D, N_HOLD, HOLD_D, len(xs)))
""")
rep("""    print('    + walk to x = %+.1f and %+.1f b  (d = %.1f b) in %d steps, '
          'then %d at rest' % (xt1, xt2, D_PERP, N_STEP, N_SETTLE))
""", "")
rep("state=state, max_step=N_STEP + N_SETTLE,", "state=state, max_step=len(p2),")
open(dst, 'w', encoding='utf-8').write(s)
print('wrote', dst)
