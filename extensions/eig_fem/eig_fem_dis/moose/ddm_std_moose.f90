! ddm_std_moose.f90 -- the FE side of the OpenDiS DDM with MOOSE in place of Abaqus/Standard.  (12/23/2026)
! Started by eig_fem_dis/moose/run_moose.py (fe_backend 'moose'); built by build_wrapper.sh.
!
! Port of 규장 선배's fe_moose/src/ddm_static.f90 (ParaDiS + VUMAT + MOOSE) to OUR Standard coupling:
! the user routines of UMAT_DDM_standard.for (UEXTERNALDB, UAMP, UMAT and the module ddm_std) are compiled UNMODIFIED
! and linked in; this program calls them the way Abaqus/Standard does (*Static, DIRECT, fixed increment DDM_STD_DTIME,
! nlgeom=NO), increment by increment:
!     UEXTERNALDB(LOP=1)  handshake with the DD side when a window starts (flags ABAQUSworking/Matlabworking0001.flag,
!                         Data_segs.txt, rn_matrix.txt, FEM_deltaU.txt), slip deposit of this increment
!     UAMP                load amplitude of the loaded face (FEM_Du per window, K equal parts)
!     UMAT                every element (one point, C3D8R): stress update with the eigenstrain increment
!     UEXTERNALDB(LOP=2)  at the end of the window's K-th increment: Output_stress, Surface_stress, Output_link,
!                         rn_check, FEM_Dt, umat_state.bin
! What MOOSE does is only the equilibrium of each increment (Abaqus' Newton step), as in ddm_static.f90:
!     let e_n = element strain of the previous increment's solution.  One scratch UMAT call per element with strain
!     increment -e_n (from copies of the committed stress / state variables; nothing kept) gives
!         s_init = the stress the UMAT would hold at zero total strain (all eigenstrain increments so far included).
!     MOOSE (one process for the whole run, 규장 선배's app: DdmExchange + ExchangePrestressEigenstrain + DdmExchangeLoad,
!     HEX8 one point + HourglassStiffnessHex8) solves  div( C : eps(u) + s_init ) = 0  with the TOTAL face displacement
!     and returns the element strain e_n+1.  The kept UMAT call gets  DSTRAN = e_n+1 - e_n; for the linear UMAT
!     (DDM_STD_SPIN=0) its stress equals the MOOSE element stress, which is logged every increment
!     ("max|UMAT-MOOSE|"); with the spin on, the UMAT's update is C followed by a small rotation, and the log shows
!     how far that one linear solve is from the UMAT (Abaqus iterates instead).
! Order inside an increment: LOP=1 before UAMP.  (Abaqus calls UAMP first except at the very first increment; the UMAT
! takes the exchange in UAMP for that reason.  Calling LOP=1 first gives every window its own FEM_Du, which is what
! the UMAT's UAMP block makes Abaqus do.)
! Element numbers: the UMAT's NOEL = Abaqus label = row of surface_elements.txt / OriginalCoordNodes.txt.  MOOSE's ids
! are paired with them once, by element centroid (a pairing step without load), as ddm_static.f90 does.
!
! Environment
!   DDM_MOOSE_CMD   command that runs MOOSE on the deck (required); this program appends
!                   Outputs/file_base=moose_out watch_pid=<its pid>
!   DDM_PROPS       the *User Material constants (default "79000 0.415 1. 0.")
!   DDM_NSTATEV     *Depvar (default 32)
!   DDM_STD_DTIME   the fixed increment of the *Static step (default 1e-5; only FEM_Dt and TIME see it)
!   (the UMAT's own: DDM_STD_K, DDM_STD_DU_SCALE, DDM_STD_SPIN, DDM_KERNEL_RATIO, DDM_STD_SAVE, ...)
!   run_moose.py sets the first three from the deck.
! Files written here (working directory = the case's ABAQUS/ folder)
!   ddm_std_moose.log  one row per increment
!   moose_ss.csv       one row per window: window,time,amplitude,S11,S22,S33,S12,S13,S23,volume -- the face displacement
!       (UAMP amplitude) and the volume average of the element stress.  With tractions only on the faces,
!       V <S_ij> = sum over the boundary of x_j t_i, so for the examples' boxes <S_22> = sum RF2 / (Lx Lz) of the loaded
!       face (and <S_12> = sum RF1 / (Lx Lz) in shear); for one-point HEX8 this holds exactly in the discrete problem
!       too (the hourglass forces have zero first moment).  examples_ddm/extract_ss_moose.py turns it into ss.csv.
!   fe_fatal.log       only on an error, with "***ERROR" so that prod_protocol._abaqus_died sees it
! Stop: ABAQUS_stop.flag or FESTOP.flag, looked at before every handshake.
! (12/24/2026) Three builds of the same source (build_wrapper.sh), one per Standard UMAT:
!     ddm_std_moose            UMAT_DDM_standard.for
!     ddm_std_moose_damage     UMAT_DDM_standard_damage.for, compiled with -DDDM_DAMAGE: an element whose SDV34 the
!                              UMAT set to 0 (alive() of its module) is deleted from the next increment on, as Abaqus
!                              does at the end of that increment: no more UMAT calls, stress 0, and in MOOSE its
!                              stiffness (elastic and hourglass) times DEAD_SCALE (the 7th number of its row in
!                              moose_prestress.csv; 1 for a live element)
!     ddm_std_moose_dualPhase  UMAT_DDM_standard_dualPhase.for (make_dualphase_umat.py)
! (12/26/2026) -DDDM_PARADIS: the same program around the ParaDiS DDM's Standard UMATs (UMAT_DDM_multiple_DDcycle_std.for,
!   _damage_std.for, ParaDiS static option; their module is also ddm_std).  Two differences only: they restore a resumed
!   job in 2 increments (no n_rest0), and the damage one marks deleted elements in dead() by the row noel_row() it found
!   for the element (no alive()).  Their handshake is at LOP=2 (the window end), which waits for the next DD cycle:
!   the window's moose_state.bin and moose_ss.csv row are written before that call (12/28), after it for OpenDiS.
!   Built in ~/platform_1225 (build_paradis_moose.sh), not by build_wrapper.sh.
!   DDM_PROPS_FILE  one row per element label (1, 2, ...): its *User Material constants, for a deck with more than one
!                   material (make_moose_deck.py writes props_elem.txt; their E and nu must agree: one MOOSE material)
!   Resume (DDM_STD_RESUME=1, run_std.sh RESUME=1): the UMAT restores its state (umat_state_resume.bin) in the first
!   window of the new job (its n_restore increments) as under Abaqus.  MOOSE is not asked during that window: the first
!   increment hands the UMAT the saved strain itself (DSTRAN = saved strain, so stress = saved stress exactly); in the
!   others nothing changes (the UMAT is not called) -- what Abaqus' Newton does there, the state being in equilibrium.
!   The element strains this program carries are kept bit for bit as well: the UMAT saves STRAN + DSTRAN, which can
!   differ from them in the last bit, so at every saved window this program writes its own (moose_state.bin, kept in
!   resume/ by the driver, put back as moose_state_resume.bin by run_std.sh) and takes them back after the restore.
!   (A fresh MOOSE solve, or that last bit, was enough to move a DD run with nucleation off the uninterrupted one:
!   example 03, 12/24.)
!   ddm_std_moose.log and moose_ss.csv are appended to when run_std.sh has put the dead job's back (rows up to the
!   saved window); the restored window gets no new row.
MODULE dsm_data
    IMPLICIT NONE
    INTEGER, PARAMETER :: NSTMAX = 64, NPMAX = 32
    INTEGER :: NST = 32, nprops = 4, ne = 0, mpid = 0, mstep = 0
    LOGICAL :: lstarted = .FALSE.
    DOUBLE PRECISION :: props(NPMAX) = 0.d0, dtinc = 1.d-5
    DOUBLE PRECISION, ALLOCATABLE :: sg_old(:,:), sg_new(:,:), st_old(:,:), st_new(:,:), st_scr(:,:)
    DOUBLE PRECISION, ALLOCATABLE :: eps_prev(:,:), eps_new(:,:), sig_m(:,:), s_init(:,:), dstr(:,:)
    INTEGER, ALLOCATABLE :: row_of(:)
    DOUBLE PRECISION, ALLOCATABLE :: eprops(:,:)        ! (12/24) constants of each element (DDM_PROPS_FILE, else props)
    LOGICAL, ALLOCATABLE :: dead(:)                     ! (12/24) deleted by the damage UMAT
    DOUBLE PRECISION, PARAMETER :: DEAD_SCALE = 1.d-6   ! stiffness factor of a deleted element in MOOSE
    CHARACTER(LEN=2000) :: moose_cmd = ' '
    CHARACTER(LEN=80) :: cmname = 'MATERIAL-1'
END MODULE dsm_data

PROGRAM ddm_std_moose
    USE IFPORT
#ifdef DDM_PARADIS
    USE ddm_std, ONLY: ec, vol, num_elements, inc_win, K_std, written, k_exchange, n_restore, rs_eps, save_window
#ifdef DDM_DAMAGE
    USE ddm_std, ONLY: dead_u => dead, noel_row
#endif
#else
    USE ddm_std, ONLY: ec, vol, num_elements, inc_win, K_std, written, k_exchange, n_restore, n_rest0, rs_eps, save_window
#ifdef DDM_DAMAGE
    USE ddm_std, ONLY: alive
#endif
#endif
    USE dsm_data
    IMPLICIT NONE
#ifdef DDM_PARADIS
    INTEGER, PARAMETER :: n_rest0 = 2                              ! the ParaDiS UMATs restore in two increments
#endif
    INTEGER :: n, ios, kinc, lfi(3), lfd(5), jsl(1), imax(2), kwin_ss
    DOUBLE PRECISION :: tm(2), t0, t1, amp_old, amp_new, sv(1), sens(1), ad, asd, aii, aid, dmax, tq, tw_m, tw0
    CHARACTER(LEN=80) :: ampname, sname(1)
    CHARACTER(LEN=2000) :: v
    LOGICAL :: ex1, ex2, resumed, restoring, due, have_exact, sw, wrote
    INTEGER :: kx, nx, kw
    DOUBLE PRECISION, ALLOCATABLE :: eps_exact(:,:)
    DOUBLE PRECISION, EXTERNAL :: dsm_wall

    ampname = 'AMP-1'; sname(1) = ' '; sv = 0; sens = 0; jsl = 0; lfd = 0
    CALL GET_ENVIRONMENT_VARIABLE('DDM_MOOSE_CMD', moose_cmd, n)
    IF (n .LE. 0) CALL dsm_fatal('DDM_MOOSE_CMD is not set')
    CALL GET_ENVIRONMENT_VARIABLE('DDM_NSTATEV', v, n)
    IF (n .GT. 0) READ(v, *) NST
    IF (NST .LT. 32 .OR. NST .GT. NSTMAX) CALL dsm_fatal('DDM_NSTATEV must be 32..64')
    CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_DTIME', v, n)
    IF (n .GT. 0) READ(v, *) dtinc
    props(1:4) = (/79000.d0, 0.415d0, 1.d0, 0.d0/); nprops = 4
    CALL GET_ENVIRONMENT_VARIABLE('DDM_PROPS', v, n)
    IF (n .GT. 0) THEN
        nprops = 0
        DO
            READ(v, *, IOSTAT=ios) props(1:nprops+1)
            IF (ios .NE. 0) EXIT
            nprops = nprops + 1
            IF (nprops .EQ. NPMAX) EXIT
        END DO
    END IF

    tm = 0.d0
    CALL UEXTERNALDB(0, 0, tm, 0.d0, 1, 0)                      ! start of the analysis: the UMAT reads the mesh files
    ne = num_elements
    ALLOCATE(sg_old(ne,6), sg_new(ne,6), st_old(ne,NST), st_new(ne,NST), st_scr(ne,NST), eps_prev(ne,6), eps_new(ne,6))
    ALLOCATE(sig_m(ne,6), s_init(ne,6), dstr(ne,6), row_of(ne))
    sg_old = 0; sg_new = 0; st_old = 0; st_new = 0; st_scr = 0; eps_prev = 0; eps_new = 0; sig_m = 0; s_init = 0; dstr = 0
    ALLOCATE(eprops(ne,NPMAX), dead(ne))
    dead = .FALSE.
    DO n = 1, ne
        eprops(n,:) = props
    END DO
    CALL GET_ENVIRONMENT_VARIABLE('DDM_PROPS_FILE', v, n)
    IF (n .GT. 0) THEN
        OPEN(97, FILE=TRIM(v), STATUS='old', IOSTAT=ios)
        IF (ios .NE. 0) CALL dsm_fatal('cannot open DDM_PROPS_FILE '//TRIM(v))
        DO n = 1, ne
            READ(97, *, IOSTAT=ios) eprops(n,1:nprops)
            IF (ios .NE. 0) CALL dsm_fatal('DDM_PROPS_FILE has fewer rows than elements, or fewer constants than DDM_PROPS')
        END DO
        CLOSE(97)
    END IF
    CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_RESUME', v, n)
    resumed = (n .GT. 0 .AND. TRIM(v) .EQ. '1')
    lfi = (/1, 0, 0/)
    CALL UAMP(ampname, tm, 0.d0, 0.d0, 0, sv, 0, sv, lfi, 0, sens, sname, jsl, amp_new, lfd, ad, asd, aii, aid)
    amp_old = amp_new

    tq = dsm_wall()
    CALL dsm_moose(0.d0, .TRUE.)                                   ! pairing: no load, no pre-stress
    INQUIRE(FILE='ddm_std_moose.log', EXIST=ex1)
    IF (resumed .AND. ex1) THEN
        OPEN(95, FILE='ddm_std_moose.log', POSITION='append')
        WRITE(95,'(a,i0,a)') '# resumed after window ', k_exchange, ' (a new job: increments counted from 1 again)'
    ELSE
        OPEN(95, FILE='ddm_std_moose.log', STATUS='replace')
    END IF
    WRITE(95,'(a,i8,a,i4,a,es10.3,a,i3,a,f7.2,a)') '# ddm_std_moose: ', ne, ' elements, ', NST, ' state variables, increment ', &
        dtinc, ', ', nprops, ' material constants;  pairing ', dsm_wall() - tq, ' s'
    WRITE(95,'(a)') '# columns: increment  window  inc_in_window  t_end  amplitude  volume-average S22 (UMAT)  ' // &
        'max|UMAT-MOOSE|  element  component  wall_moose_s  wall_increment_s  deleted_elements'
    CLOSE(95)
    INQUIRE(FILE='moose_ss.csv', EXIST=ex1)
    IF (.NOT. (resumed .AND. ex1)) THEN
        OPEN(94, FILE='moose_ss.csv', STATUS='replace')
        WRITE(94,'(a)') 'window,time,amplitude,S11,S22,S33,S12,S13,S23,volume'
        WRITE(94,'(a,es16.9)') '0,0,0,0,0,0,0,0,0,', SUM(vol)
        CLOSE(94)
    END IF

    t0 = 0.d0; kinc = 0; kwin_ss = 0
    IF (resumed) THEN
        kwin_ss = k_exchange                                       ! the saved window has its row already
        t0 = DBLE(k_exchange*K_std - n_rest0)*dtinc                ! the time column goes on (no physics in it)
    END IF
    ! (12/24) this program's own element strains of the saved window, bit for bit (see the header)
    have_exact = .FALSE.
    ALLOCATE(eps_exact(ne,6)); eps_exact = 0.d0
    IF (resumed) THEN
        OPEN(97, FILE='moose_state_resume.bin', FORM='unformatted', ACCESS='stream', STATUS='old', IOSTAT=ios)
        IF (ios .EQ. 0) THEN
            READ(97, IOSTAT=ios) kx, nx
            IF (ios .EQ. 0 .AND. kx .EQ. k_exchange .AND. nx .EQ. ne) READ(97, IOSTAT=ios) eps_exact
            have_exact = (ios .EQ. 0 .AND. kx .EQ. k_exchange .AND. nx .EQ. ne)
            CLOSE(97)
        END IF
        WRITE(*,*) 'ddm_std_moose: resumed after window ', k_exchange, '; own strains of that window: ', have_exact
    END IF
    DO
        ! a handshake is due at the start of this increment: end here if the driver has finished
        IF (k_exchange .GT. 0 .AND. inc_win .GE. K_std) THEN
            INQUIRE(FILE='ABAQUS_stop.flag', EXIST=ex1)
            INQUIRE(FILE='FESTOP.flag', EXIST=ex2)
            IF (ex1 .OR. ex2) THEN
                WRITE(*,*) 'ddm_std_moose: stop flag seen after window ', k_exchange, ' -- ending'
                CALL dsm_moose_stop
                EXIT
            END IF
        END IF
        tw0 = dsm_wall()
        kinc = kinc + 1
        t1 = t0 + dtinc
        tm = (/t0, t0/)
        CALL UEXTERNALDB(1, 0, tm, dtinc, 1, kinc)                 ! may wait for the DD side; deposit of this increment
        tm = (/t1, t1/)
        lfi = (/0, 0, 0/)
        CALL UAMP(ampname, tm, amp_old, dtinc, 0, sv, 0, sv, lfi, 0, sens, sname, jsl, amp_new, lfd, ad, asd, aii, aid)
#ifdef DDM_DAMAGE
#ifdef DDM_PARADIS
        IF (ALLOCATED(noel_row)) THEN                              ! the UMAT's rows (found by centre at its first call)
            DO n = 1, ne
                IF (noel_row(n) .GT. 0) dead(n) = (dead_u(noel_row(n)) .EQ. 1)
            END DO
        END IF
#else
        dead = (alive .EQ. 0)                                      ! deleted at the end of an earlier increment (or saved so)
#endif
#endif
        restoring = (n_restore .GT. 0)
        IF (restoring) THEN
            ! (12/24) a resumed job restoring the saved state: no MOOSE solve (see the header)
            IF (n_restore .EQ. n_rest0) THEN
                DO n = 1, ne
                    eps_new(n,:) = rs_eps(1:6,n)
                END DO
            END IF
            tw_m = 0.d0
        ELSE
            ! scratch: stress at zero total strain
            dstr = -eps_prev
            CALL dsm_umat_all(dstr, s_init, st_scr, t0, kinc)
            tq = dsm_wall()
            CALL dsm_moose(amp_new, .FALSE.)
            tw_m = dsm_wall() - tq
        END IF
        ! kept
        IF (restoring .AND. n_restore .LT. n_rest0) THEN
            sg_new = sg_old; st_new = st_old; eps_new = eps_prev       ! (12/24) restore window: nothing changes
        ELSE
            dstr = eps_new - eps_prev
            CALL dsm_umat_all(dstr, sg_new, st_new, t0, kinc)
        END IF
        IF (restoring) THEN
            sig_m = sg_new
            IF (n_restore .EQ. n_rest0 .AND. have_exact) eps_new = eps_exact
        END IF
        dmax = MAXVAL(ABS(sg_new - sig_m)); imax = MAXLOC(ABS(sg_new - sig_m))
        eps_prev = eps_new; sg_old = sg_new; st_old = st_new; amp_old = amp_new
        tm = (/t1, t1/)
        due = (k_exchange .GT. 0 .AND. (.NOT. written) .AND. inc_win .GE. K_std .AND. n_restore .EQ. 0)
        ! (12/26) the window that ends here, and whether it is a saved one, taken BEFORE the call: the ParaDiS UMATs
        ! hand over to the next window inside LOP=2 (k_exchange + 1, written and inc_win reset); ours at the next LOP=1
        kw = k_exchange; sw = .FALSE.
        IF (due) sw = save_window()
#ifdef DDM_PARADIS
        ! (12/28) ParaDiS: LOP=2 writes this window's files when due (the same condition) and then waits for the DD
        ! side's next cycle; the driver snapshots this window (resume/) while that wait goes on, and the last window of
        ! a run never comes back from it.  So what belongs to the window is written BEFORE the call: moose_state.bin
        ! (else resume/ held the one of the window saved before: have_exact = F on resume) and its moose_ss.csv row
        ! (else the last window of a run, the resume point, had none).
        wrote = due
        IF (wrote .AND. sw) CALL dsm_save_own(eps_prev, kw)
        IF (wrote .AND. kw .GT. kwin_ss) THEN
            kwin_ss = kw
            OPEN(94, FILE='moose_ss.csv', POSITION='append')
            WRITE(94,'(i0,9(a,es17.9e3))') kw, ',', t1, ',', amp_new, (',', SUM(vol*sg_new(:,n))/SUM(vol), n = 1, 6), &
                ',', SUM(vol)
            CLOSE(94)
        END IF
        CALL UEXTERNALDB(2, 0, tm, dtinc, 1, kinc)                 ! window end: the files the DD side reads
#else
        CALL UEXTERNALDB(2, 0, tm, dtinc, 1, kinc)                 ! window end: the files the DD side reads
        wrote = due .AND. (written .OR. k_exchange .GT. kw)
        IF (wrote .AND. sw) CALL dsm_save_own(eps_prev, kw)        ! (12/24) next to the UMAT's umat_state.bin
#endif
        OPEN(95, FILE='ddm_std_moose.log', POSITION='append')
        WRITE(95,'(i8,i7,i4,es16.8,es16.8,es16.8,es11.3,i8,i3,2f9.3,i8)') kinc, kw, inc_win, t1, amp_new, &
            SUM(vol*sg_new(:,2))/SUM(vol), dmax, imax(1), imax(2), tw_m, dsm_wall() - tw0, COUNT(dead)
        CLOSE(95)
        IF (wrote .AND. kw .GT. kwin_ss) THEN
            kwin_ss = kw
            OPEN(94, FILE='moose_ss.csv', POSITION='append')
            WRITE(94,'(i0,9(a,es17.9e3))') kw, ',', t1, ',', amp_new, (',', SUM(vol*sg_new(:,n))/SUM(vol), n = 1, 6), &
                ',', SUM(vol)
            CLOSE(94)
        END IF
        t0 = t1
    END DO
END PROGRAM ddm_std_moose

DOUBLE PRECISION FUNCTION dsm_wall()
    IMPLICIT NONE
    INTEGER(KIND=8) :: c, r
    CALL SYSTEM_CLOCK(c, r)
    dsm_wall = DBLE(c) / DBLE(r)
END FUNCTION dsm_wall

!-----------------------------------------------------------------------------------------------------------------
! The UMAT for every element (one integration point), from the committed stress / state variables, with the given
! strain increments (UMAT order 11 22 33 12 13 23, engineering shear).  sn, stn: the new stress / state variables.
SUBROUTINE dsm_umat_all(de, sn, stn, tstart, kinc)
    USE ddm_std, ONLY: ec
    USE dsm_data
    IMPLICIT NONE
    DOUBLE PRECISION, INTENT(IN) :: de(ne,6), tstart
    DOUBLE PRECISION, INTENT(OUT) :: sn(ne,6), stn(ne,NST)
    INTEGER, INTENT(IN) :: kinc
    INTEGER :: i, jstep(4)
    DOUBLE PRECISION :: stress(6), statev(NSTMAX), ddsdde(6,6), sse, spd, scd, rpl, ddsddt(6), drplde(6), drpldt, &
        stran(6), dstran(6), tm(2), temp, dtemp, predef(1), dpred(1), coords(3), drot(3,3), pnewdt, celent, &
        dfgrd0(3,3), dfgrd1(3,3)
    jstep = (/1, 0, 0, 0/); tm = (/tstart, tstart/)
    drot = 0.d0; drot(1,1) = 1.d0; drot(2,2) = 1.d0; drot(3,3) = 1.d0
    dfgrd0 = drot; dfgrd1 = drot
    DO i = 1, ne
        IF (dead(i)) THEN                                          ! (12/24) a deleted element is not called any more
            sn(i,:) = 0.d0; stn(i,:) = st_old(i,:)
            CYCLE
        END IF
        stress = sg_old(i,:); statev = 0.d0; statev(1:NST) = st_old(i,:)
        stran = eps_prev(i,:); dstran = de(i,:)
        sse = 0; spd = 0; scd = 0; rpl = 0; ddsddt = 0; drplde = 0; drpldt = 0; temp = 0; dtemp = 0
        predef = 0; dpred = 0; pnewdt = 1.d0; celent = 1.d0; coords = ec(i,:)
        CALL UMAT(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, stran, dstran, tm, dtinc, temp, &
            dtemp, predef, dpred, cmname, 3, 3, 6, NST, eprops(i,:), nprops, coords, drot, pnewdt, celent, dfgrd0, dfgrd1, &
            i, 1, 1, 1, jstep, kinc)
        sn(i,:) = stress; stn(i,:) = statev(1:NST)
    END DO
END SUBROUTINE dsm_umat_all

!-----------------------------------------------------------------------------------------------------------------
! One solve of the MOOSE process (ddm_static.f90's ddm_moose + ddm_moose_persistent, static mode only).
! pairing = .TRUE.: no pre-stress, no load; builds row_of() from the element centroids.  Otherwise hands over s_init
! (MOOSE element order, xx yy zz xy yz zx), and fills eps_new and sig_m (UMAT order, by label).
SUBROUTINE dsm_moose(load, pairing)
    USE IFPORT
    USE ddm_std, ONLY: ec
    USE dsm_data
    IMPLICIT NONE
    DOUBLE PRECISION, INTENT(IN) :: load
    LOGICAL, INTENT(IN) :: pairing
    CHARACTER(LEN=4000) :: line
    CHARACTER(LEN=40) :: names(64), want(16), a1, fn
    INTEGER :: col(16), ncol, i, j, k, ios, p0, p1, nrow, rc, nwait
    DOUBLE PRECISION :: vals(64), scale, d, dbest
    DOUBLE PRECISION, ALLOCATABLE :: rows(:,:), pre(:,:)
    INTEGER, ALLOCATABLE :: lab_of(:)
    LOGICAL :: ex, alive
    DATA want /'id', 'x', 'y', 'z', 'e_xx', 'e_yy', 'e_zz', 'e_xy', 'e_yz', 'e_zx', 's_xx', 's_yy', 's_zz', 's_xy', 's_yz', 's_zx'/

    ! ---- start the one MOOSE process of the run
    IF (.NOT. lstarted) THEN
        WRITE(a1,'(i0)') GETPID()
        line = 'rm -f moose_go moose_done moose_out_elem_*.csv moose_result.csv moose.pid; nohup '// &
            TRIM(moose_cmd)//' Outputs/file_base=moose_out watch_pid='//TRIM(a1)// &
            ' > moose_run.log 2>&1 < /dev/null & echo $! > moose.pid'
        CALL EXECUTE_COMMAND_LINE(TRIM(line), EXITSTAT=rc)
        OPEN(97, FILE='moose.pid', STATUS='old', IOSTAT=ios)
        IF (ios .EQ. 0) READ(97, *, IOSTAT=ios) mpid
        CLOSE(97)
        IF (rc .NE. 0 .OR. ios .NE. 0 .OR. mpid .LE. 0) CALL dsm_fatal('could not start MOOSE: '//TRIM(line))
        lstarted = .TRUE.; mstep = 0
    END IF

    ! ---- hand over the pre-stress, the stiffness factor (12/24: 1, or DEAD_SCALE for a deleted element) and the load
    ALLOCATE(pre(ne,7)); pre = 0.d0; pre(:,7) = 1.d0
    IF (.NOT. pairing) THEN
        DO i = 1, ne
            pre(row_of(i),1:6) = (/s_init(i,1), s_init(i,2), s_init(i,3), s_init(i,4), s_init(i,6), s_init(i,5)/)
            IF (dead(i)) pre(row_of(i),7) = DEAD_SCALE
        END DO
    END IF
    OPEN(97, FILE='moose_prestress.csv', STATUS='replace')
    DO i = 1, ne
        WRITE(97,'(7es25.16e3)') pre(i,:)
    END DO
    CLOSE(97)
    DEALLOCATE(pre)
    INQUIRE(FILE='moose_done', EXIST=ex)
    IF (ex) THEN
        OPEN(97, FILE='moose_done'); CLOSE(97, STATUS='delete')
    END IF
    mstep = mstep + 1
    OPEN(97, FILE='moose_go.tmp', STATUS='replace')
    WRITE(97,'(es24.16e3)') load
    CLOSE(97)
    ios = RENAME('moose_go.tmp', 'moose_go')

    ! ---- wait for the answer
    WRITE(a1,'(i0)') mpid
    nwait = 0
    DO
        INQUIRE(FILE='moose_done', EXIST=ex)
        IF (ex) EXIT
        CALL SLEEPQQ(1)
        nwait = nwait + 1
        IF (MOD(nwait, 200) .EQ. 0) THEN
            INQUIRE(FILE='/proc/'//TRIM(a1)//'/status', EXIST=alive)
            IF (.NOT. alive) THEN
                INQUIRE(FILE='moose_done', EXIST=ex)
                IF (ex) EXIT
                CALL EXECUTE_COMMAND_LINE('tail -25 moose_run.log')
                CALL dsm_fatal('the MOOSE process is gone, see moose_run.log')
            END IF
        END IF
    END DO
    IF (mstep .LT. 10000) THEN
        WRITE(fn,'(a,i4.4,a)') 'moose_out_elem_', mstep, '.csv'
    ELSE
        WRITE(fn,'(a,i0,a)') 'moose_out_elem_', mstep, '.csv'
    END IF
    ios = RENAME(TRIM(fn), 'moose_result.csv')
    IF (ios .NE. 0) CALL dsm_fatal('no MOOSE output file '//TRIM(fn))

    ! ---- read it
    OPEN(97, FILE='moose_result.csv', STATUS='old', IOSTAT=ios)
    IF (ios .NE. 0) CALL dsm_fatal('cannot open moose_result.csv')
    READ(97,'(a)') line
    ncol = 0; p0 = 1
    DO
        p1 = INDEX(line(p0:), ',')
        ncol = ncol + 1
        IF (p1 .EQ. 0) THEN
            names(ncol) = ADJUSTL(line(p0:))
            EXIT
        END IF
        names(ncol) = ADJUSTL(line(p0:p0+p1-2))
        p0 = p0 + p1
    END DO
    col = 0
    DO j = 1, 16
        DO k = 1, ncol
            IF (TRIM(names(k)) .EQ. TRIM(want(j))) col(j) = k
        END DO
        IF (col(j) .EQ. 0) CALL dsm_fatal('column '//TRIM(want(j))//' missing in moose_result.csv')
    END DO
    ALLOCATE(rows(ne,16))
    nrow = 0
    DO
        READ(97, *, IOSTAT=ios) vals(1:ncol)
        IF (ios .NE. 0) EXIT
        nrow = nrow + 1
        IF (nrow .GT. ne) EXIT
        IF (NINT(vals(col(1))) .NE. nrow - 1) CALL dsm_fatal('moose_result.csv rows are not sorted by element id from 0')
        DO j = 1, 16
            rows(nrow,j) = vals(col(j))
        END DO
    END DO
    CLOSE(97)
    IF (nrow .NE. ne) CALL dsm_fatal('the MOOSE csv and surface_elements.txt have different element counts')
    IF (pairing) THEN
        scale = MAXVAL(ABS(ec)) + 1.d-30
        ALLOCATE(lab_of(ne)); lab_of = 0
        row_of = 0
        DO i = 1, ne
            dbest = HUGE(1.d0); k = 0
            DO j = 1, ne
                d = ABS(rows(j,2)-ec(i,1)) + ABS(rows(j,3)-ec(i,2)) + ABS(rows(j,4)-ec(i,3))
                IF (d .LT. dbest) THEN
                    dbest = d; k = j
                END IF
            END DO
            IF (dbest .GT. 1.d-6*scale .OR. lab_of(k) .NE. 0) CALL dsm_fatal('an element has no unique MOOSE element at its centroid')
            row_of(i) = k; lab_of(k) = i
        END DO
        DEALLOCATE(lab_of)
    ELSE
        ! MOOSE xx yy zz xy yz zx (tensor) -> UMAT 11 22 33 12 13 23 (engineering shear for the strain)
        DO i = 1, ne
            k = row_of(i)
            eps_new(i,:) = (/rows(k,5), rows(k,6), rows(k,7), 2.d0*rows(k,8), 2.d0*rows(k,10), 2.d0*rows(k,9)/)
            sig_m(i,:) = (/rows(k,11), rows(k,12), rows(k,13), rows(k,14), rows(k,16), rows(k,15)/)
        END DO
    END IF
    DEALLOCATE(rows)
END SUBROUTINE dsm_moose

! (12/24) this program's element strains of a saved window, bit for bit (see the header): moose_state.bin
SUBROUTINE dsm_save_own(eps, kw)
    USE IFPORT
    USE dsm_data, ONLY: ne
    IMPLICIT NONE
    DOUBLE PRECISION, INTENT(IN) :: eps(ne,6)
    INTEGER, INTENT(IN) :: kw                          ! (12/26) the window saved (k_exchange may be the next one already)
    INTEGER :: ios
    OPEN(97, FILE='moose_state.tmp', FORM='unformatted', ACCESS='stream', STATUS='replace')
    WRITE(97) kw, ne
    WRITE(97) eps
    CLOSE(97)
    ios = RENAME('moose_state.tmp', 'moose_state.bin')
END SUBROUTINE dsm_save_own

! Tell the MOOSE process to end.
SUBROUTINE dsm_moose_stop
    USE IFPORT
    USE dsm_data
    IMPLICIT NONE
    INTEGER :: ios
    IF (.NOT. lstarted) RETURN
    OPEN(97, FILE='moose_go.tmp', STATUS='replace')
    WRITE(97,'(a)') 'stop'
    CLOSE(97)
    ios = RENAME('moose_go.tmp', 'moose_go')
END SUBROUTINE dsm_moose_stop

! Error: a line the driver's _abaqus_died recognises, MOOSE told to end, exit code 202.
SUBROUTINE dsm_fatal(msg)
    IMPLICIT NONE
    CHARACTER(*), INTENT(IN) :: msg
    OPEN(93, FILE='fe_fatal.log', POSITION='append')
    WRITE(93,'(a)') '***ERROR ddm_std_moose: '//msg
    CLOSE(93)
    WRITE(*,*) '***ERROR ddm_std_moose: ', msg
    CALL dsm_moose_stop
    CALL EXIT(202)
END SUBROUTINE dsm_fatal

!-----------------------------------------------------------------------------------------------------------------
! Stand-ins for the Abaqus utilities the UMAT files call.
SUBROUTINE GETOUTDIR(outdir, lenout)
    USE IFPORT
    IMPLICIT NONE
    CHARACTER(*) :: outdir
    INTEGER :: lenout, ios
    ios = GETCWD(outdir)
    lenout = LEN_TRIM(outdir)
END SUBROUTINE GETOUTDIR

SUBROUTINE XIT
    IMPLICIT NONE
    CALL dsm_fatal('the UMAT called XIT (reason in DDM_FATAL.txt)')
END SUBROUTINE XIT

! (12/24/2026) Abaqus' SPRINC (called by UMAT_DDM_standard_damage.for): the principal values of a stress (LSTR = 1) or
! strain (LSTR = 2: engineering shear, halved here) in Abaqus order 11 22 33 12 13 23, by Jacobi rotations; unsorted,
! as Abaqus gives them (the UMAT sorts).  NDI = 3, NSHR = 3 only (solids).
SUBROUTINE SPRINC(S, PS, LSTR, NDI, NSHR)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: LSTR, NDI, NSHR
    DOUBLE PRECISION, INTENT(IN) :: S(NDI+NSHR)
    DOUBLE PRECISION, INTENT(OUT) :: PS(3)
    DOUBLE PRECISION :: a(3,3), f, th, t, c, sn, g, h, off, aa
    INTEGER :: it, p, q, r
    IF (NDI .NE. 3 .OR. NSHR .NE. 3) CALL dsm_fatal('SPRINC: only NDI = 3, NSHR = 3')
    f = 1.d0
    IF (LSTR .EQ. 2) f = 0.5d0
    a = 0.d0
    a(1,1) = S(1); a(2,2) = S(2); a(3,3) = S(3)
    a(1,2) = f*S(4); a(1,3) = f*S(5); a(2,3) = f*S(6)
    a(2,1) = a(1,2); a(3,1) = a(1,3); a(3,2) = a(2,3)
    aa = MAXVAL(ABS(a))
    DO it = 1, 50
        off = ABS(a(1,2)) + ABS(a(1,3)) + ABS(a(2,3))
        IF (off .LE. 1.d-15*aa .OR. off .EQ. 0.d0) EXIT
        DO p = 1, 2
            DO q = p+1, 3
                IF (a(p,q) .EQ. 0.d0) CYCLE
                th = 0.5d0*(a(q,q) - a(p,p))/a(p,q)
                t = SIGN(1.d0, th)/(ABS(th) + SQRT(th*th + 1.d0))
                c = 1.d0/SQRT(t*t + 1.d0); sn = t*c
                DO r = 1, 3                                        ! a <- a J  (columns p, q)
                    g = a(r,p); h = a(r,q)
                    a(r,p) = c*g - sn*h; a(r,q) = sn*g + c*h
                END DO
                DO r = 1, 3                                        ! a <- J^T a  (rows p, q)
                    g = a(p,r); h = a(q,r)
                    a(p,r) = c*g - sn*h; a(q,r) = sn*g + c*h
                END DO
            END DO
        END DO
    END DO
    PS = (/a(1,1), a(2,2), a(3,3)/)
END SUBROUTINE SPRINC
