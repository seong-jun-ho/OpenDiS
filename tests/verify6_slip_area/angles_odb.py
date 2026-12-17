"""abaqus python angles_odb.py <odb> <csv>: time, mean U1 U2 U3 over the faces opposite the rollers (area weighted)"""
from __future__ import print_function
import sys
from odbAccess import openOdb
o = openOdb(sys.argv[1], readOnly=True)
ins = list(o.rootAssembly.instances.values())[0]
X = dict((n.label, n.coordinates) for n in ins.nodes)
lo = [min(x[i] for x in X.values()) for i in range(3)]; hi = [max(x[i] for x in X.values()) for i in range(3)]
face = []
for i in range(3):
    w = {}
    for k, x in X.items():
        if abs(x[i]-hi[i]) < 1e-3 or abs(x[i]-lo[i]) < 1e-3:
            s = 1.0 if abs(x[i]-hi[i]) < 1e-3 else -1.0
            q = 1.0
            for j in range(3):
                if j != i and (abs(x[j]-lo[j]) < 1e-3 or abs(x[j]-hi[j]) < 1e-3): q *= 0.5
            w[k] = s*q
    tot = sum(v for v in w.values() if v > 0)
    face.append(dict((k, v/tot) for k, v in w.items()))
f = open(sys.argv[2], 'w'); f.write('time,dU1,dU2,dU3,H1,H2,H3\n')
for fr in list(o.steps.values())[0].frames:
    fo = fr.fieldOutputs['U']; u = {}
    for v in fo.values:
        try: u[v.nodeLabel] = v.dataDouble
        except Exception: u[v.nodeLabel] = v.data
    m = [sum(w*u[k][i] for k, w in face[i].items()) for i in range(3)]
    f.write('%.9e,%.12e,%.12e,%.12e,%g,%g,%g\n' % (fr.frameValue, m[0], m[1], m[2], hi[0]-lo[0], hi[1]-lo[1], hi[2]-lo[2]))
f.close(); print('frames', len(list(o.steps.values())[0].frames), 'box', lo, hi)
