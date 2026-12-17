# -*- coding: utf-8 -*-
"""Nucleation-block radius separate from the deposit cut, for the improved (w3d) kernel.  (12/17/2026, junho)

With the w3d kernel every element within the cut EffSlip = ratio x a (1600 b) of a segment got SDV14 = 1, and a
surface element with SDV14 = 1 is written to Surface_stress as 1.0: no nucleation there.  A 1000 b box with a single
dislocation could not nucleate at all.  Now SDV14 = 1 only within a (= EffSlip / ratio, 400 b) of a segment, the
same 3-D distance as the deposit rule; the rest of the deposit region is SDV14 = 2 and may nucleate.
DDM_NUC_BLOCK_R = another radius in b.  The slip that is deposited does not change.

Port of mk_nucblk.py (ParaDiS DDM, e15, 2026-12-15); the one difference is the default, a instead of "off".
    python make_nucblock.py <VUMAT w3d .for | UMAT .for> [...]       edits in place, keeps <file>.v1_1217
"""
import shutil
import sys


def patch(path):
    t = open(path, encoding='utf-8', errors='surrogateescape', newline='').read()
    if 'DDM_NUC_BLOCK_R' in t:
        print('already done:', path); return
    nl = '\r\n' if '\r\n' in t else '\n'
    t = t.replace('\r\n', '\n')
    crlf = nl

    def sub(old, new, k=1):
        nonlocal t
        n = t.count(old)
        if n != k:
            sys.exit('%s: expected %d match(es), found %d for:\n%s' % (path, k, n, old))
        t = t.replace(old, new)

    if 'MODULE ddm_std' in t:                                     # the Abaqus/Standard UMATs
        sub("\tINTEGER :: spin_on = 0\n", "\tINTEGER :: spin_on = 0\n"
            "\t! (12/17) nucleation-block radius [b]: act = 1 within it, 2 in the rest of the deposit region (may nucleate).\n"
            "\t! < 0: a = EffSlip / ratio_ker.  DDM_NUC_BLOCK_R overrides.  make_nucblock.py\n"
            "\tREAL(dp) :: r_nucblk = -1.0D0\n")
        sub("\t\tCALL GET_ENVIRONMENT_VARIABLE('DDM_STD_K', ev, nev)\n",
            "\t\tCALL GET_ENVIRONMENT_VARIABLE('DDM_NUC_BLOCK_R', ev, nev)\n\t\tIF (nev > 0) READ(ev,*) r_nucblk\n"
            "\t\tCALL GET_ENVIRONMENT_VARIABLE('DDM_STD_K', ev, nev)\n")
        sub("\t\tREAL(dp) :: ak, cz(3), zlo, zhi, r2d, d2, w, vsel, omn, s\n",
            "\t\tREAL(dp) :: ak, cz(3), zlo, zhi, r2d, d2, w, vsel, omn, s, rnb\n")
        sub("\t\t\t\tak = EffSlip/ratio_ker\n", "\t\t\t\tak = EffSlip/ratio_ker\n\t\t\t\trnb = r_nucblk\n\t\t\t\tIF (rnb < 0.0D0) rnb = ak\n")
        sub("\t\t\t\t\t\t\t\tw = ak**6/(r2d + ak*ak)**3\n", "\t\t\t\t\t\t\t\tw = ak**6/(r2d + ak*ak)**3\n\t\t\t\t\t\t\t\td2 = r2d\n")
        sub("\t\t\t\t\t\t\t\tact(k) = 1\n",
            "\t\t\t\t\t\t\t\tIF (d2 <= rnb*rnb) THEN\n\t\t\t\t\t\t\t\t\tact(k) = 1\n"
            "\t\t\t\t\t\t\t\tELSE IF (act(k) == 0) THEN\n\t\t\t\t\t\t\t\t\tact(k) = 2\n\t\t\t\t\t\t\t\tEND IF\n")
        if "IF (act(NOEL) == 1) STATEV(30)" in t:
            sub("IF (act(NOEL) == 1) STATEV(30)", "IF (act(NOEL) >= 1) STATEV(30)")
    else:                                                         # the w3d VUMATs
        sub("\tCHARACTER(LEN=64) :: v_k2d\n\tINTEGER, DIMENSION (nblock):: element_within\n",
            "\tCHARACTER(LEN=64) :: v_k2d\n\tINTEGER, DIMENSION (nblock):: element_within\n"
            "\t! --- nucleation-block radius separate from the deposit cut (make_nucblock.py, 12/17/2026) ---\n"
            "\tDOUBLE PRECISION, SAVE :: r_nucblk = -1.d0   ! < 0: a = EffSlip/ratio_ker\n"
            "\tDOUBLE PRECISION :: r_nb\n\tINTEGER, DIMENSION (nblock):: element_nucblk\n"
            "\tINTEGER :: n_nbr\n\tCHARACTER(LEN=64) :: v_nbr\n")
        a = "\t\t\tWRITE(*,*) 'vucharlength w3d: DDM_KERNEL_RATIO =', ratio_ker, ' EffSlip =', EffSlip, ' elements =', num_elements\n"
        sub(a, a + "\t\t\tCALL GET_ENVIRONMENT_VARIABLE('DDM_NUC_BLOCK_R', v_nbr, n_nbr)\n"
            "\t\t\tIF (n_nbr.GT.0) READ(v_nbr,*) r_nucblk\n"
            "\t\t\tWRITE(*,*) 'vucharlength w3d: DDM_NUC_BLOCK_R =', r_nucblk, ' (< 0: a)'\n")
        a = "\t\tak_ker=EffSlip/ratio_ker\n"
        sub(a, a + "\t\tr_nb=r_nucblk\n\t\tIF (r_nb.LT.0.d0) r_nb=ak_ker\n")
        sub("\t\telement_within(iBlock)=0\n", "\t\telement_within(iBlock)=0\n\t\telement_nucblk(iBlock)=0\n")
        a = "\t\t\t\tSTATEOLD(iblock,14)=1\n\t\t\t\telement_within(iBlock)=1\n"
        sub(a, a + "\t\t\t\tIF (temp_rn_r.LE.r_nb) element_nucblk(iBlock)=1   ! make_nucblock.py\n")
        # the relabel goes last in the element loop that resets SDV14, after the SDV30 block
        i = t.index("\t\tIF (element_within(iBlock) .EQ. 0) THEN\n")
        j = t.index("\n\tEND DO\n", i) + 1
        t = (t[:j] + "\t\tIF (element_within(iBlock).EQ.1 .AND. element_nucblk(iBlock).EQ.0) THEN\n"
             "\t\t\tSTATEOLD(iblock,14)=2   ! deposit only: Surface_stress blocks SDV14 = 1 only (make_nucblock.py)\n"
             "\t\tEND IF\n" + t[j:])
    shutil.copy2(path, path + '.v1_1217')
    open(path, 'w', encoding='utf-8', errors='surrogateescape', newline='').write(t.replace('\n', crlf))
    print('patched', path)


for p in sys.argv[1:]:
    patch(p)
