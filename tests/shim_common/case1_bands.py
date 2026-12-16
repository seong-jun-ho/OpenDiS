"""Case 1 numbers of the summary: mean |FE/ref - 1| of sigma_xy on the row above the slip plane, in bands of |x|,
on the side the dislocation did not sweep (x < 0) and, for information, the swept side (x > 0).
usage: python3 case1_bands.py <*_case1row.csv of case1_compare.py>
"""
import sys

import numpy as np

d = np.genfromtxt(sys.argv[1], delimiter=',', names=True)
x = d['x']
with np.errstate(divide='ignore', invalid='ignore'):
    r = d['fe_sxy'] / d['ref_sxy']
for name, sg in (('not swept (x < 0)', -1), ('swept     (x > 0)', 1)):
    out = []
    for lo, hi in ((0, 500), (500, 1000), (1000, 2000)):
        m = (np.abs(x) >= lo) & (np.abs(x) < hi) & (np.sign(x) == sg)
        out.append('%4d-%4d b: %.1f %%' % (lo, hi, 100 * np.mean(np.abs(r[m] - 1))))
    print('  %s  mean |FE/ref - 1|   %s' % (name, '   '.join(out)))
