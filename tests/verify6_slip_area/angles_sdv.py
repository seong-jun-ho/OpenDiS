"""abaqus python angles_sdv.py <odb> <csv>: time, sum over elements of V x SDV32 (VUMAT: accumulated plastic strain zz); equal cubes"""
from __future__ import print_function
import sys
from odbAccess import openOdb
o = openOdb(sys.argv[1], readOnly=True)
f = open(sys.argv[2], 'w'); f.write('time,sumV_epzz\n')
for fr in list(o.steps.values())[0].frames:
    v = fr.fieldOutputs['SDV32'].values
    f.write('%.9e,%.9e\n' % (fr.frameValue, sum(float(x.dataDouble if str(x.precision) == 'DOUBLE_PRECISION' else x.data) for x in v)*1.0e9/len(v)))
f.close()
