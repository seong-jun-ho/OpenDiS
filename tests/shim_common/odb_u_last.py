# abaqus python odb_u_last.py <odb> <out.npy-ish txt>
# writes label x y z ux uy uz for the last frame of the last step that has frames
import sys
from odbAccess import openOdb
odb = openOdb(sys.argv[1], readOnly=True)
fr = None
for name in odb.steps.keys():
    st = odb.steps[name]
    if len(st.frames) > 0:
        fr = st.frames[-1]
        sname = name
inst = odb.rootAssembly.instances.values()[0]
coord = {}
for n in inst.nodes:
    coord[n.label] = n.coordinates
f = open(sys.argv[2], 'w')
f.write('# step %s frame %d time %g\n' % (sname, fr.frameId, fr.frameValue))
for v in fr.fieldOutputs['U'].values:
    c = coord[v.nodeLabel]
    f.write('%d %.6f %.6f %.6f %.8e %.8e %.8e\n' % (v.nodeLabel, c[0], c[1], c[2], v.data[0], v.data[1], v.data[2]))
f.close()
odb.close()
