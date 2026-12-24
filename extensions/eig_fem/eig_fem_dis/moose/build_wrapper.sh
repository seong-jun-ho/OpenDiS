#!/bin/bash
# ddm_std_moose = ../abaqus/UMAT_DDM_standard.for (as it is) + ddm_std_moose.f90  ->  build/ddm_std_moose
# Intel Fortran: the UMAT uses IFPORT (SYSTEMQQ, SLEEPQQ), as under Abaqus.   (12/23/2026)
#     bash build_wrapper.sh            (TGM: the compiler module is loaded below; elsewhere put ifort on PATH)
H=$(cd "$(dirname "$0")" && pwd)
source /etc/profile.d/modules.sh 2>/dev/null
module add compiler/2023.1.0 2>/dev/null
command -v ifort > /dev/null || { echo "ifort not found"; exit 1; }
mkdir -p "$H/build" && cd "$H/build" || exit 1
F="-O2 -fPIC -auto -extend-source -fpp -diag-disable=10448"
ifort $F -c "$H/../abaqus/UMAT_DDM_standard.for" -o umat.o || exit 1
ifort $F -c "$H/ddm_std_moose.f90" -o ddm_std_moose.o || exit 1
ifort -o ddm_std_moose umat.o ddm_std_moose.o -static-intel || exit 1
md5sum "$H/../abaqus/UMAT_DDM_standard.for"
ls -la "$H/build/ddm_std_moose" && echo "WRAPPER BUILD OK"
