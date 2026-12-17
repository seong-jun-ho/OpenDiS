import sys, json, os
import numpy as np
d = sys.argv[1]; c = json.load(open(os.path.join(d, 'cases.json'))); u = np.loadtxt(os.path.join(d, 'ep.csv'), delimiter=',', skiprows=1)
w = c['T']/c['windows']; n, b = np.array(c['n']), np.array(c['b'])
print('Explicit, slip size = %s: plastic strain accumulated in the elements, zz' % ('swept area' if c['area_slip'] else 'length x travel'))
print('%-28s %10s %14s %14s %9s' % ('case', 'area b^2', 'sum V ep', 'theory', 'ratio'))
at = lambda t: u[np.argmin(abs(u[:, 0]-t)), 1]
for r in c['rows']:
    k = r['window']; th = r['area']*n[2]*b[2]; v = at((k+2.5)*w)-at((k-1.0)*w)
    print('%-28s %10.1f %14.6e %14.6e %9.4f' % (r['name'], r['area'], v, th, v/th))
