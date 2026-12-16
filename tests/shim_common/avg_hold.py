"""Average the kept stress files of a run's hold (ABAQUS/Explicit rings, so one snapshot is not enough).
usage: python3 avg_hold.py <run dir> <first step> [last step]   ->  <run dir>/stress_history/avg_hold.txt
"""
import glob
import os
import sys

import numpy as np

run, k0 = sys.argv[1], int(sys.argv[2])
k1 = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
fs = {int(os.path.basename(f)[7:10]): f for f in glob.glob(os.path.join(run, 'stress_history', 'stress_*.txt'))}
ks = [k for k in sorted(fs) if k0 <= k <= k1]
if not ks:
    sys.exit('%s: no stress files from %d to %d (KEEP_STRESS=1?)' % (run, k0, k1))
np.savetxt(os.path.join(run, 'stress_history', 'avg_hold.txt'),
           np.mean([np.loadtxt(fs[k], ndmin=2) for k in ks], axis=0), fmt='%.8e')
print('%s: averaged %d files from %d to %d' % (run, len(ks), ks[0], ks[-1]))
