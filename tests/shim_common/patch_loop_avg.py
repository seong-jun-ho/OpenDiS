# -*- coding: utf-8 -*-
"""loop_force.py: LOOP_AVG=1 averages every kept stress_history file inside the hold of each radius
(explicit ringing, COWORK section 8) instead of taking the last one.  Default off = unchanged.
usage: python3 patch_loop_avg.py <loop_force.py>
"""
import sys

p = sys.argv[1]
s = open(p, encoding='utf-8').read()
a = """    last = int(rad[(rad[:, 2] == 1) & (rad[:, 1] == rho), 0].max())
    k = max(i for i in files if i <= last)"""
b = """    last = int(rad[(rad[:, 2] == 1) & (rad[:, 1] == rho), 0].max())
    k = max(i for i in files if i <= last)
    if os.environ.get('LOOP_AVG', '0') == '1':
        first = int(rad[(rad[:, 2] == 1) & (rad[:, 1] == rho), 0].min())
        ks = sorted(i for i in files if first <= i <= last)
        avg = os.path.join(run, 'stress_history', 'avg_rho%04d.txt' % int(rho))
        np.savetxt(avg, np.mean([np.loadtxt(files[i], ndmin=2) for i in ks], axis=0), fmt='%.8e')
        files[k] = avg
        print('   rho %g: averaged %d files %s' % (rho, len(ks), ks))"""
assert s.count(a) == 1
s = s.replace(a, b)
open(p, 'w', encoding='utf-8').write(s)
print('patched', p)
