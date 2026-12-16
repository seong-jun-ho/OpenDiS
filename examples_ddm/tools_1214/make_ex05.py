# -*- coding: utf-8 -*-
"""Turn a copy of example 01 into example 05 (shearable precipitate, mobility flag).  Run inside the copy.
    python3 make_ex05.py            (12/14/2026, junho)"""
import os
import subprocess
import sys

here = os.getcwd()
tools = os.path.dirname(os.path.abspath(__file__))

# deck: half the box a shearable precipitate with PROPS(4) = 1
subprocess.check_call([sys.executable, os.path.join(tools, 'make_precip_deck.py'),
                       'ABAQUS/box.inp', 'ABAQUS/box.inp.new', '0'])
os.replace('ABAQUS/box.inp.new', 'ABAQUS/box.inp')

# driver: the three switches
p = 'frank_read_ddm.py'
s = open(p, encoding='utf-8').read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub("COLL = os.environ.get('COLL', 'Retroactive')\n",
    "COLL = os.environ.get('COLL', 'Retroactive')\n"
    "# (12/14/2026, junho) shearable precipitates (Kyeongmi Yeon's rule): the dualPhase VUMAT writes the element's\n"
    "# PROPS(4) as the 9th column of Output_stress; READ_MOBFLAG=1 reads it, a node inside such an element moves at\n"
    "# MOB_SCALE times the bulk velocity and then sees the stress barrier STRESS_BARRIER (Pa).  Her defaults: 0.5, 0.\n"
    "READ_MOBFLAG = os.environ.get('READ_MOBFLAG', '0') not in ('0', 'false', 'False')\n"
    "MOB_SCALE = float(os.environ.get('MOB_SCALE', '0.5'))\n"
    "STRESS_BARRIER = float(os.environ.get('STRESS_BARRIER', '0'))\n")
sub("    mobility = MobilityLaw_withSurface(state=state,\n"
    "                                       mobility_bulk=mobility_bulk)\n",
    "    mobility = MobilityLaw_withSurface(state=state,\n"
    "                                       mobility_bulk=mobility_bulk,\n"
    "                                       mob_scale=MOB_SCALE if READ_MOBFLAG else None,\n"
    "                                       stress_barrier=STRESS_BARRIER)\n"
    "    print('    + precipitate mobility: READ_MOBFLAG = %s, MOB_SCALE = %g, STRESS_BARRIER = %g Pa'\n"
    "          % (READ_MOBFLAG, MOB_SCALE, STRESS_BARRIER))\n")
sub('stress_scale=1.0e6, snapshot_dir="sample_run", interp=STRESS_INTERP)',
    'stress_scale=1.0e6, snapshot_dir="sample_run", interp=STRESS_INTERP,\n'
    '        read_mobflag=READ_MOBFLAG)')
open(p, 'w', encoding='utf-8').write(s)

# run script: dualPhase (improved kernel) and the switches on
p = 'run.sh'
s = open(p, encoding='utf-8').read()
a = 'export ERATE=${ERATE:-1e6}'
i = s.index(a); j = s.index('\n', i) + 1
s = s[:j] + ('export VUMAT_NAME=${VUMAT_NAME:-VUMAT_DDM_multiple_DDcycle_dualPhase_w3d_opendis.for}   # dualPhase + improved kernel\n'
             'export READ_MOBFLAG=${READ_MOBFLAG:-1}       # precipitate mobility flag (Output_stress column 9) on\n'
             'export MOB_SCALE=${MOB_SCALE:-0.1}           # velocity factor inside the precipitate (her default 0.5)\n'
             'export STRESS_BARRIER=${STRESS_BARRIER:-0}   # Pa\n') + s[j:]
open(p, 'w', encoding='utf-8').write(s)
print('example 05 ready in', here)
