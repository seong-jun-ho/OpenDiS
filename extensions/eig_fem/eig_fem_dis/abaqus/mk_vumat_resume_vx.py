# -*- coding: utf-8 -*-
"""Resume for the Explicit VUMATs of OpenDiS DDM (2026-12-18).   python3 mk_vumat_resume_vx.py <in .for> <out .for>

Abaqus/Explicit carries the FE state (it is dynamic: velocities too), so the job is continued with
`abaqus job=<job> recover` from its last restart point (*Restart, write, number interval=..., overlay).  What Abaqus
does not keep is the VUMAT's COMMON (the window being deposited) and, measured 12/18 on example 01, the clock:
after recover VEXTERNALDB's r_Array(1) starts again from 0 while the VUMAT's TOTALTIME carries on from the restart time
(the old ParaDiS "vumat-restart-clock-bug").  This block
  * logs every exchange to ddm_exchange_log.txt: window k, increment, time, t_nextstep (always; nothing else changes
    in a run that is not resumed);
  * with DDM_VX_RESUME=1, at the first StartStep of the recovered job (its kInc is the restart increment): keeps only the
    log lines up to that increment, takes the last window K exchanged by then, writes K to vx_resume.txt for the DD side,
    copies that window's inputs back from ../resume_x/w_<K>/ and reads them as at an exchange, without the handshake,
    with k_exchange = K and t_nextstep from the log;
  * measures the clock offset at the first EndIncrement (TOTALTIME of the VUMAT minus r_Array(1), the same instant) and
    adds it to r_Array(1) from then on; until then no exchange is tried;
  * leaves out VUAMP's start-up kick (+0.004 at step time 0) in a resumed job.
"""
import sys, re, hashlib

src, dst = sys.argv[1:3]
t = open(src, encoding='utf-8', errors='surrogateescape').read()
if 'DDM_VX_RESUME' in t:
    sys.exit('already patched: ' + src)


def sub(old, new, count=1):
    global t
    k = t.count(old)
    if k != count:
        sys.exit('%s: expected %d, found %d for:\n%s' % (src, count, k, old))
    t = t.replace(old, new)


def section(name):
    i = t.index('SUBROUTINE %s(' % name)
    j = t.index('END SUBROUTINE %s' % name, i)
    return i, j


VXCOM = ("	! (12/18) resume of the Explicit job, mk_vumat_resume_vx.py\n"
         "	INTEGER:: vx_state, vx_kr\n"
         "	LOGICAL:: vx_reload, vx_resumed\n"
         "	DOUBLE PRECISION:: vx_toff, vx_tvu, vx_tnext\n"
         "	COMMON /ddmvx/ vx_toff, vx_tvu, vx_tnext, vx_state, vx_kr, vx_reload, vx_resumed\n")

# ---- vucharlength: remember the VUMAT's time
i, j = section('vucharlength')
body = t[i:j]
a = '	common_omega=t_step*PI*EffSlip*EffSlip/burgers\n'
assert body.count(a) == 1, 'vucharlength anchor'
# declarations go right before the first executable line we know: put them just after the IMPLICIT/declaration block by
# inserting before the line that precedes 'common_omega' would be wrong (executables above); use the COMMON /sharedf/ line
m = re.search(r'\n(\tCOMMON /sharedf/[^\n]*\n)', body)
assert m, 'vucharlength COMMON /sharedf/'
body = body[:m.end()] + VXCOM + body[m.end():]
body = body.replace(a, '	vx_tvu = totalTime                                   ! (12/18) for the clock offset after recover\n' + a, 1)
t = t[:i] + body + t[j:]

# ---- VUAMP: no start-up kick in a resumed job
i, j = section('VUAMP')
body = t[i:j]
a = '	COMMON /sharednextdt/ LoadType, FEM_Du\n'
assert body.count(a) == 1
body = body.replace(a, a + VXCOM, 1)
a = '		IF (tim .le. 0.0) THEN\n'
assert body.count(a) == 1
body = body.replace(a, '		IF ((tim .le. 0.0) .AND. (.NOT. vx_resumed)) THEN\n', 1)
t = t[:i] + body + t[j:]

# ---- vexternaldb
i, j = section('vexternaldb')
body = t[i:j]
a = '	COMMON /sharednextdt/ LoadType, FEM_Du\n'
assert body.count(a) == 1
body = body.replace(a, a + VXCOM +
                    "	CHARACTER(LEN=1024):: vx_dir, vx_line\n"
                    "	CHARACTER(LEN=32):: vx_ev\n"
                    "	INTEGER:: vx_n, vx_ios, vx_k, vx_ki, vx_kk, vx_nl\n"
                    "	DOUBLE PRECISION:: vx_t, vx_tn\n"
                    "	CHARACTER(LEN=200), ALLOCATABLE:: vx_keep(:)\n"
                    "	LOGICAL:: vx_res\n", 1)
a = '	IF (lOp .eq. j_int_StartAnalysis) THEN\n'
assert body.count(a) == 1
body = body.replace(a, a +
    "		vx_state = 0; vx_kr = -1; vx_toff = 0.0D0; vx_reload = .FALSE.; vx_resumed = .FALSE.\n"
    "		CALL GET_ENVIRONMENT_VARIABLE('DDM_VX_RESUME', vx_ev, vx_n)\n"
    "		IF (vx_n > 0) THEN\n"
    "			IF (TRIM(vx_ev) == '1') THEN\n"
    "				vx_state = 1; vx_resumed = .TRUE.\n"
    "			END IF\n"
    "		END IF\n", 1)
a = '	time_now = r_Array(1) ! the current total simulation time\n'
assert body.count(a) == 1
body = body.replace(a,
    "	! (12/18) resumed job: which window, and the clock\n"
    "	IF ((vx_state == 1) .AND. (lOp == j_int_StartStep) .AND. (vx_kr < 0)) THEN\n"
    "		vx_kr = kInc\n"
    "		CALL VGETOUTDIR(vx_dir, LENOUTDIR)\n"
    "		vx_dir = vx_dir(1:LENOUTDIR)\n"
    "		! the log up to the restart increment; the last window exchanged by then\n"
    "		vx_kk = 0; vx_nl = 0\n"
    "		ALLOCATE(vx_keep(200000))\n"
    "		OPEN(19, file=TRIM(vx_dir)//'/ddm_exchange_log.txt', status='old', iostat=vx_ios)\n"
    "		IF (vx_ios /= 0) THEN\n"
    "			WRITE(*,*) 'DDM_VX_RESUME: no ddm_exchange_log.txt'\n"
    "			CALL XPLB_EXIT\n"
    "		END IF\n"
    "		DO\n"
    "			READ(19, '(A)', iostat=vx_ios) vx_line\n"
    "			IF (vx_ios /= 0) EXIT\n"
    "			READ(vx_line, *, iostat=vx_ios) vx_k, vx_ki, vx_t, vx_tn\n"
    "			IF (vx_ios /= 0) CYCLE\n"
    "			IF (vx_ki > vx_kr) CYCLE\n"
    "			vx_nl = vx_nl + 1\n"
    "			IF (vx_nl <= SIZE(vx_keep)) vx_keep(vx_nl) = vx_line(1:200)\n"
    "			IF (vx_k >= vx_kk) THEN\n"
    "				vx_kk = vx_k; vx_tnext = vx_tn\n"
    "			END IF\n"
    "		END DO\n"
    "		CLOSE(19)\n"
    "		OPEN(19, file=TRIM(vx_dir)//'/ddm_exchange_log.txt', status='replace')\n"
    "		DO vx_k = 1, MIN(vx_nl, SIZE(vx_keep))\n"
    "			WRITE(19, '(A)') TRIM(vx_keep(vx_k))\n"
    "		END DO\n"
    "		CLOSE(19)\n"
    "		DEALLOCATE(vx_keep)\n"
    "		IF (vx_kk == 0) THEN\n"
    "			WRITE(*,*) 'DDM_VX_RESUME: no window exchanged before increment', vx_kr\n"
    "			CALL XPLB_EXIT\n"
    "		END IF\n"
    "		WRITE(vx_line, '(A,I6.6)') TRIM(vx_dir)//'/../resume_x/w_', vx_kk\n"
    "		INQUIRE(FILE=TRIM(vx_line)//'/Data_segs.txt', EXIST=vx_res)\n"
    "		IF (.NOT. vx_res) THEN\n"
    "			WRITE(*,*) 'DDM_VX_RESUME: no saved window ', TRIM(vx_line)\n"
    "			CALL XPLB_EXIT\n"
    "		END IF\n"
    "		vx_res = SYSTEMQQ('cp '//TRIM(vx_line)//'/Data_segs.txt '//TRIM(vx_line)//'/rn_matrix.txt '//TRIM(vx_line)//'/FEM_deltaU.txt '//TRIM(vx_dir)//'/')\n"
    "		OPEN(19, file=TRIM(vx_dir)//'/vx_resume.txt', status='replace')\n"
    "		WRITE(19, '(I8,I10,ES26.17)') vx_kk, vx_kr, vx_tnext\n"
    "		CLOSE(19)\n"
    "		WRITE(*,*) 'DDM_VX_RESUME: restart increment', vx_kr, ' window', vx_kk, ' t_nextstep', vx_tnext\n"
    "		vx_reload = .TRUE.\n"
    "	END IF\n"
    "	IF ((vx_state == 1) .AND. (lOp == j_int_EndIncrement)) THEN\n"
    "		vx_toff = vx_tvu - r_Array(1)\n"
    "		vx_state = 0\n"
    "		WRITE(*,*) 'DDM_VX_RESUME: clock offset', vx_toff\n"
    "	END IF\n"
    "	time_now = r_Array(1) + vx_toff ! the current total simulation time (+ the offset after a recover, 12/18)\n", 1)
a = '	IF(time_now.GT.t_nextstep) THEN!Run ParaDis through Matlab and wait until ABAQUSworking.flag exists\n'
assert body.count(a) == 1
body = body.replace(a, '	IF (((vx_state == 0) .AND. (time_now.GT.t_nextstep)) .OR. vx_reload) THEN!Run ParaDis through Matlab and wait until ABAQUSworking.flag exists\n', 1)
m = re.search(r'\n(\t\tFILECHANGERESULT=SYSTEMQQ\("mv "[^\n]*\n)', body)
assert m and body.count('FILECHANGERESULT=SYSTEMQQ("mv "') == 1
body = body[:m.start(1)] + '\t\tIF (.NOT. vx_reload) ' + body[m.start(1) + 2:]
a = '		MATLABWORKING=1\n'
assert body.count(a) == 1
body = body.replace(a, a + '		IF (vx_reload) MATLABWORKING=0                       ! (12/18) resumed window: no handshake\n', 1)
a = '		t_nextstep=time_now+t_step\n'
assert body.count(a) == 1
gate = '		k_written=vx_kk-1\n' if 'k_written' in body else ''
body = body.replace(a,
    '		IF (vx_reload) THEN\n'
    '			t_nextstep=vx_tnext\n'
    '			k_exchange=vx_kk-1\n' + gate.replace('\t\t', '\t\t\t') +
    '		ELSE\n'
    '			t_nextstep=time_now+t_step\n'
    '		END IF\n', 1)
# after the counter, log (normal exchange) and clear the reload flag
if '		k_exchange=k_exchange+1\n' in body:
    tail_anchor = '		k_exchange=k_exchange+1\n'
    body = body.replace(tail_anchor, tail_anchor, 1)
    log_after = tail_anchor
else:
    # damage / dualPhase variants have no counter: keep one here
    body = body.replace('	COMMON /ddmvx/', '	INTEGER:: k_exchange\n	COMMON /ddmvxk/ k_exchange\n	COMMON /ddmvx/', 1)
    body = body.replace('		END IF\n', '		END IF\n', 1)
    i2 = body.index('		IF (vx_reload) THEN\n			t_nextstep=vx_tnext\n')
    j2 = body.index('		END IF\n', body.index('		ELSE\n			t_nextstep=time_now+t_step\n', i2)) + len('		END IF\n')
    body = body[:j2] + '		k_exchange=k_exchange+1\n' + body[j2:]
    log_after = '		k_exchange=k_exchange+1\n'
k = body.index(log_after, body.index('			t_nextstep=vx_tnext\n')) + len(log_after)
body = body[:k] + (
    "		IF (.NOT. vx_reload) THEN                              ! (12/18) the exchange log the resume reads\n"
    "			CALL VGETOUTDIR(vx_dir, LENOUTDIR)\n"
    "			OPEN(19, file=vx_dir(1:LENOUTDIR)//'/ddm_exchange_log.txt', position='append', status='unknown')\n"
    "			WRITE(19, '(I8,I12,2ES26.17)') k_exchange, kInc, time_now, t_nextstep\n"
    "			CLOSE(19)\n"
    "		END IF\n"
    "		vx_reload = .FALSE.\n") + body[k:]
# k_exchange must start at 0 in the variants without the gate
if 'COMMON /ddmvxk/' in body:
    body = body.replace("		vx_state = 0; vx_kr = -1;", "		k_exchange = 0\n		vx_state = 0; vx_kr = -1;", 1)
t = t[:i] + body + t[j:]
t = t.replace('!DIR$ FREEFORM\n', '!DIR$ FREEFORM\n!  + mk_vumat_resume_vx.py (2026-12-18): DDM_VX_RESUME, see that script.\n', 1) if t.startswith('!DIR$ FREEFORM') else \
    '!  + mk_vumat_resume_vx.py (2026-12-18): DDM_VX_RESUME, see that script.\n' + t
open(dst, 'w', encoding='utf-8', errors='surrogateescape', newline='').write(t)
print(dst, hashlib.md5(t.encode('utf-8', 'surrogateescape')).hexdigest()[:8])
