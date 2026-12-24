# -*- coding: utf-8 -*-
"""Which FE solves the continuum half of the DDM: Abaqus or MOOSE.   (12/23/2026)

    from eig_fem_dis import run_fe
    run_fe(state)                    # in place of run_abaqus(state)

The choice is state["fe_backend"] or, when the state has none, the environment variable DDM_FE:
    abaqus (default)  "abaqus job=<deck> user=<umatname>": Explicit + VUMAT or Standard + UMAT, whichever the deck and
                      state["umatname"] are (eig_fem_dis/abaqus/run_abaqus.py, unchanged)
    moose             eig_fem_dis/moose/run_moose.py: the SAME UMAT_DDM_standard.for, compiled into ddm_std_moose,
                      with MOOSE doing the equilibrium of every increment.  Needs the Abaqus/Standard deck
                      (make_standard_deck.py) for the mesh, the boundary conditions and the material constants.
Either way the FE side is started in the background in state["foldername_ABAQUS"] and talks to the DD side through the
same files and flags (prod_protocol.py), so nothing else in the driver depends on the choice.
"""
import os

BACKENDS = ('abaqus', 'moose')


def fe_backend(state):
    b = str(state.get('fe_backend') or os.environ.get('DDM_FE', 'abaqus')).strip().lower()
    if b not in BACKENDS:
        raise ValueError('fe_backend / DDM_FE = %r: choose one of %s' % (b, ', '.join(BACKENDS)))
    return b


def run_fe(state):
    b = fe_backend(state)
    print('    + FE backend: %s' % b)
    if b == 'moose':
        from .moose.run_moose import run_moose
        return run_moose(state)
    from .abaqus.run_abaqus import run_abaqus
    return run_abaqus(state)
