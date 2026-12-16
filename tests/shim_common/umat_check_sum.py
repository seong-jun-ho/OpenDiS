"""Summarise umat_check.txt of a Standard DDM run (DDM_STD_CHECK=1).
Row: k_exchange inc_win  FE(11 22 33 12 23 31)  DD(11 22 33 12 23 31)
FE = sum over elements of volume x eigenstrain put in during the window,
DD = sym(dyad) x swept area of every segment (b = 1).
usage: python3 umat_check_sum.py run_dir [run_dir ...]
"""
import sys, os
import numpy as np

names = ['11', '22', '33', '12', '23', '31']
for run in sys.argv[1:]:
    f = os.path.join(run, 'ABAQUS', 'umat_check.txt')
    if not os.path.exists(f):
        print(run, ': no umat_check.txt'); continue
    a = np.loadtxt(f, ndmin=2)
    k, inc, fe, dd = a[:, 0], a[:, 1], a[:, 2:8], a[:, 8:14]
    mov = np.abs(dd).max(axis=1) > 0
    tot_fe, tot_dd = fe.sum(0), dd.sum(0)
    c = int(np.argmax(np.abs(tot_dd)))
    print('== %s : %d windows (%d with slip), increments per window %s'
          % (os.path.basename(run.rstrip('/')), len(k), mov.sum(), sorted(set(inc.astype(int)))))
    print('   total  DD %s = %.6e   FE = %.6e   FE/DD - 1 = %+.3e'
          % (names[c], tot_dd[c], tot_fe[c], tot_fe[c] / tot_dd[c] - 1))
    r = fe[mov, c] / dd[mov, c]
    print('   per window with slip: FE/DD  min %.6f  max %.6f  mean %.6f' % (r.min(), r.max(), r.mean()))
    other = [i for i in range(6) if i != c]
    print('   other components, max |FE| / |DD %s| over windows: %.2e   (max |DD| other: %.2e)'
          % (names[c], np.abs(fe[:, other]).max() / np.abs(dd[mov, c]).max(),
             np.abs(dd[:, other]).max()))
    nz = np.where(~mov & (np.abs(fe).max(axis=1) > 0))[0]
    print('   windows with FE but no DD slip: %d' % len(nz))
