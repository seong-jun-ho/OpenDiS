# -*- coding: utf-8 -*-
"""Start the MOOSE FE side of the DDM (fe_backend 'moose').   (12/23/2026)

run_moose(state) does what "abaqus job=box user=UMAT_DDM_standard.for" does for the Standard coupling, and returns at
once:
  1. from the Abaqus/Standard deck <foldername_ABAQUS>/<jobname_head><ABAQUS_input_filename>.inp: the MOOSE mesh
     (mesh.inp), deck (moose_deck.i) and material constants (make_moose_deck.py), in the same folder
  2. starts ddm_std_moose there (UMAT_DDM_standard.for + ddm_std_moose.f90, build_wrapper.sh), which starts MOOSE
     (moose_fe.sh) and then behaves towards the DD side exactly as the UMAT under Abaqus does
Only the Standard UMAT is linked in: state["umatname"] must be UMAT_DDM_standard.for.
Where things are (environment, defaults in brackets):
    DDM_STD_MOOSE_EXE   ddm_std_moose                 [<this folder>/build/ddm_std_moose]
    DDM_MOOSE_APP       the MOOSE application          [$HOME/moose_dev/ddm_fe/ddm_fe-opt]  (build_moose.sh)
    DDM_MOOSE_CONDA     Miniforge with the env "moose" [$HOME/miniforge];  DDM_MOOSE_ENV [moose]
Written in the ABAQUS folder: fe.pid (ddm_std_moose's process id), ddm_std_moose.out, ddm_std_moose.log (one row per
increment), moose_ss.csv (one row per window: face displacement and volume-average stress), moose_run.log (MOOSE).
"""
import os
import subprocess

from .make_moose_deck import make_moose_deck

HERE = os.path.dirname(os.path.abspath(__file__))
UMAT = 'UMAT_DDM_standard.for'


def run_moose(state):
    d = os.path.abspath(state.get('foldername_ABAQUS'))
    job = (state.get('jobname_head') or '') + state.get('ABAQUS_input_filename')
    umat = os.path.basename(str(state.get('umatname') or ''))
    if umat != UMAT:
        raise RuntimeError('FE backend moose runs %s only (the Abaqus/Standard coupling); umatname is %r' % (UMAT, umat))
    inp = os.path.join(d, job + '.inp')
    exe = os.environ.get('DDM_STD_MOOSE_EXE', os.path.join(HERE, 'build', 'ddm_std_moose'))
    app = os.environ.get('DDM_MOOSE_APP', os.path.join(os.path.expanduser('~'), 'moose_dev', 'ddm_fe', 'ddm_fe-opt'))
    for what, p in (('ddm_std_moose (bash build_wrapper.sh)', exe), ('the MOOSE app (bash build_moose.sh)', app),
                    ('the Abaqus/Standard deck (make_standard_deck.py)', inp)):
        if not os.path.isfile(p):
            raise RuntimeError('FE backend moose: no %s at %s' % (what, p))

    info = make_moose_deck(inp, d)
    env = dict(os.environ)
    env['DDM_MOOSE_APP'] = app
    env['DDM_MOOSE_CMD'] = '%s %s' % (os.path.join(HERE, 'moose_fe.sh'), os.path.join(d, 'moose_deck.i'))
    env['DDM_PROPS'] = ' '.join(info['props'])
    env['DDM_STD_DTIME'] = repr(info['dtime'])
    out = open(os.path.join(d, 'ddm_std_moose.out'), 'w')
    p = subprocess.Popen([exe], cwd=d, env=env, stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         start_new_session=True)
    with open(os.path.join(d, 'fe.pid'), 'w') as f:
        f.write('%d\n' % p.pid)
    print('    + MOOSE: %s (pid %d) in %s;  app %s' % (exe, p.pid, d, app))
    print('      deck %s: %d elements, E %g, nu %g, increment %g' % (inp, info['elements'], info['E'], info['nu'],
                                                                     info['dtime']))
    return p
