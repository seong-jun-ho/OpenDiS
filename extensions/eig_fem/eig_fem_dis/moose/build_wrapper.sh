#!/bin/bash
# ddm_std_moose = a Standard UMAT of ../abaqus (as it is) + ddm_std_moose.f90  ->  build/<name>
# Intel Fortran: the UMAT uses IFPORT (SYSTEMQQ, SLEEPQQ), as under Abaqus.   (12/23/2026)
#     bash build_wrapper.sh            (TGM: the compiler module is loaded below; elsewhere put ifort on PATH)
# (12/24/2026) one executable per UMAT (run_moose.py picks it by the case's umatname):
#     ddm_std_moose            UMAT_DDM_standard.for
#     ddm_std_moose_damage     UMAT_DDM_standard_damage.for     (+ -DDDM_DAMAGE: element deletion, see ddm_std_moose.f90)
#     ddm_std_moose_dualPhase  UMAT_DDM_standard_dualPhase.for  (make_dualphase_umat.py)
# Each UMAT has its own module ddm_std, so each is compiled in its own folder.
H=$(cd "$(dirname "$0")" && pwd)
source /etc/profile.d/modules.sh 2>/dev/null
module add compiler/2023.1.0 2>/dev/null
command -v ifort > /dev/null || { echo "ifort not found"; exit 1; }
F="-O2 -fPIC -auto -extend-source -fpp -diag-disable=10448"
one() {   # <executable> <UMAT file> [extra flags]
    mkdir -p "$H/build/obj_$1" && cd "$H/build/obj_$1" || exit 1
    ifort $F $3 -c "$H/../abaqus/$2" -o umat.o || exit 1
    ifort $F $3 -c "$H/ddm_std_moose.f90" -o ddm_std_moose.o || exit 1
    ifort -o "$H/build/$1" umat.o ddm_std_moose.o -static-intel || exit 1
    md5sum "$H/../abaqus/$2"
    ls -la "$H/build/$1"
}
one ddm_std_moose UMAT_DDM_standard.for
one ddm_std_moose_damage UMAT_DDM_standard_damage.for -DDDM_DAMAGE
one ddm_std_moose_dualPhase UMAT_DDM_standard_dualPhase.for
echo "WRAPPER BUILD OK"
