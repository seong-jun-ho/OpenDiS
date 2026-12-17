import sys, json, os
import numpy as np
d = sys.argv[1]
c = json.load(open(os.path.join(d, 'cases.json'))); u = np.loadtxt(os.path.join(d, 'u.csv'), delimiter=',', skiprows=1)
t, dy, dz, H = u[:, 0], u[:, 2], u[:, 3], u[0, 4:7]
V = H.prod(); n, b = np.array(c['n']), np.array(c['b'])
w = c['T']/c['windows'] if c['mode'] == 'exp' else 1e-4
print('%s, slip size = %s   (window %.4e s, %d windows)' % ('Standard' if c['mode'] == 'std' else 'Explicit',
      'swept area' if c['area_slip'] else 'length x travel', w, c['windows']))
print('%-28s %10s %14s %14s %9s %9s' % ('case', 'area b^2', 'stretch y, b', 'theory, b', 'ratio y', 'ratio z'))


def level(t0, t1):
    if c['mode'] == 'std':
        i = np.argmin(abs(t-t1)); return dy[i], dz[i]
    m = (t > t0) & (t <= t1); return dy[m].mean(), dz[m].mean()


for r in c['rows']:
    k = r['window']
    # Standard: the window starts one increment before t = k w (Abaqus calls LOP=1 once more at the very start), so
    # the frames one window before and after are the ones with none and all of this move in them.
    if c['mode'] == 'std':
        a, e = level(0, (k-1)*w), level(0, (k+1)*w)
    else:
        a, e = level((k-1.5)*w, (k-0.1)*w), level((k+c['rest']-0.6)*w, (k+c['rest']+0.8)*w)
    th = r['area']*n*b/V*H
    print('%-28s %10.1f %14.6e %14.6e %9.4f %9.4f' % (r['name'], r['area'], e[0]-a[0], th[1], (e[0]-a[0])/th[1], (e[1]-a[1])/th[2]))
