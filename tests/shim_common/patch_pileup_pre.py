# -*- coding: utf-8 -*-
"""test_pileup_force.py (test28 / test30 copies): two options, both off by default.

  PRE_STEPS = n  : n steps with NO motion before anything moves.  The first ABAQUS window of the exchange does
                   not place the segments ("not placed by the VUMAT"), so the slip of a move made in that window
                   is lost (12/07: case 2 d 100 b error 3.0 % -> 0.1 % with PRE_STEPS=1).
  X0_IN = 1      : the lines that have not started yet wait just INSIDE the surface, at -R + 5 + 0.01 k, instead
                   of outside at -R - k, so the VUMAT has placed them before their first move.

usage: python3 patch_pileup_pre.py <test_pileup_force.py>
"""
import sys

p = sys.argv[1]
s = open(p, encoding='utf-8').read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:70])
    s = s.replace(a, b)


rep("""GAP = int(os.environ.get('GAP', '1'))
""", """GAP = int(os.environ.get('GAP', '1'))
# (12/07) see patch_pileup_pre.py: no-motion steps first, and waiting lines inside the body.  Both off by default.
PRE_STEPS = int(os.environ.get('PRE_STEPS', '0'))
X0_IN = os.environ.get('X0_IN', '0') == '1'
""")
rep("""    nsteps = max(GAP * k + walk[k] for k in range(n)) + N_SETTLE
""", """    nsteps = PRE_STEPS + max(GAP * k + walk[k] for k in range(n)) + N_SETTLE
""")
rep("""        x0 = -R_CYL - 1.0 * k
        for i in range(nsteps):
            j = i + 1 - GAP * k                  # steps walked after this one
""", """        x0 = (-R_CYL + 5.0 + 0.01 * k) if X0_IN else (-R_CYL - 1.0 * k)
        for i in range(nsteps):
            j = i + 1 - PRE_STEPS - GAP * k      # steps walked after this one
""")
open(p, 'w', encoding='utf-8').write(s)
print('patched', p)
