!DIR$ FREEFORM
!====================================================================================
!  UMAT_DDM_standard_damage.for -- UMAT_DDM_standard.for + the damage law of
!  VUMAT_DDM_multiple_DDcycle_damage_opendis.for (= _damage_w3d_opendis.for without the kernel, which
!  this UMAT already has).  (12/15/2026, junho)  What the damage VUMAT adds to the base VUMAT, ported as is:
!      PROPS(3) damage model, PROPS(4) critical damage D_c  (*User Material, constants=4)
!      SDV30 equivalent plastic strain += sqrt(2/3 de:de) of this increment's eigenstrain (tensor shear)
!      SDV33 damage D: 1 = SDV30; 2 = Freudenthal, += 0.5 (Mises_old + Mises_new) deqps;
!          3 = Cockcroft & Latham, += (sigma_1 / Mises_old) deqps when Mises_old >= 1e-3 and sigma_1 >= 0
!          (principal stresses of the stress at the START of the increment, as vsprinc(STRESSOLD));
!          4 = Rice & Tracy, += exp(3 sigma_h / Mises_new) deqps, sigma_h = tr(sigma)/3 of the new stress
!          (12/15: the OpenDiS damage VUMATs had sigma_h = (1/3)*(..), an integer 1/3 = 0, i.e. += deqps;
!          fixed here and in those three VUMATs, as the ParaDiS-side VUMATs already had (1.d0/3.d0));
!          5 = dislocation density SDV31 (computed here since 12/15, see below)
!      SDV34 = 0 when D > D_c: the element is deleted (*Depvar, delete=34), and it no longer takes a
!          segment (Output_link) or a node (rn_check), as the VUMAT's STATEOLD(34) .EQ. 1 tests.
!  Standard-only: SDV34 starts at 0 in Standard (the VUMAT sets 1 in vucharlength's first call); an element
!  that is called is alive (a deleted one is not called), so a 0 on entry is set to 1.  A deleted element's
!  stress is written as 0 in Output_stress (the Explicit deck's odb has S = 0 there; its Output_stress rows
!  carry only ~1e-3 MPa, one increment's worth).  The slip deposit is unchanged (the VUMAT also deposits into
!  deleted elements and counts their volume in the kernel normalisation).
!====================================================================================
!  UMAT_DDM_standard.for -- DDM coupling for Abaqus/STANDARD (static), first version.
!  (12/14/2026, junho)  Port of VUMAT_DDM_multiple_DDcycle.for (Abaqus/Explicit) to
!      UEXTERNALDB  : the turn handover with the DD side (same flags and files as the VUMAT),
!                     reading Data_segs / rn_matrix / FEM_deltaU, the slip deposit of every
!                     increment (was vucharlength, now over the WHOLE mesh at once), and the
!                     window-end outputs Output_stress / Surface_stress / Output_link /
!                     rn_check / FEM_Dt (was the VUMAT and vucharlength write blocks)
!      UMAT         : isotropic linear elasticity with the eigenstrain increment
!                     dEp = rate(element) * DTIME;  DDSDDE = C (one iteration, linear)
!  What this first version leaves out, against the Explicit VUMAT:
!      the crystal rotation (spin, SDV27-29: as the _nospin VUMAT), the dislocation density
!      SDV31, the Hold-Stress flags, and the load (VUAMP):
!      FEM_deltaU is read but not applied yet -- the first test, case 1, has no load.
!  (12/15/2026, junho) Cai / 3-D kernel of make_w3d_vumat.py added, switched by the same environment
!      variables as the _w3d VUMAT: DDM_KERNEL_RATIO (> 0: Cai weight with core a = EffSlip/ratio, cut
!      EffSlip, distance to the nearest end point past the end planes, slip normalised by the sum of
!      weight x volume of the selected elements; unset or <= 0: original uniform kernel),
!      DDM_KERNEL_PBCZ (z period, images), DDM_KERNEL_NIM (images per side), DDM_KERNEL_2D (1: weight of an
!      infinite line between the end planes).  Unlike the VUMAT, an unset ratio means the ORIGINAL kernel.
!  (12/15/2026, junho) Windows by COUNT and the load:
!      a window is exactly DDM_STD_K increments (default 10, the K of make_standard_deck.py), whatever
!      t_step the DD side sends: the handshake at the start of increment 1, the outputs at the end of
!      increment K, and each increment takes 1/K of the window's slip (dEp = rate * t_step/K, not
!      rate * DTIME).  The Abaqus time of a static step has no physics in it, so a DD side with a
!      varying dt (dt control r_max/v_max) still gets every window's slip and load whole.  For a
!      constant t_step = K x DTIME this is the time-based first version exactly.
!      UAMP (Standard's VUAMP): the amplitude grows by DDM_STD_DU_SCALE x FEM_Du / K per increment, i.e.
!      FEM_Du per window -- the nominal rate (FEM_Du = erate dt_DD L).  The Explicit VUAMP adds
!      0.01 FEM_Du per Explicit increment (LoadType 2), so there the face moves 0.01 x (increments in
!      the window) x FEM_Du; to repeat an Explicit run's loading set DDM_STD_DU_SCALE to that factor.
!      LoadType 1 (FEM_Du per Explicit increment) is treated the same way (FEM_Du per window).
!  Use with nlgeom=NO and *Static, DIRECT with K equal increments per window (make_standard_deck.py);
!  the deposit is sampled once per increment, at its middle (vucharlength samples the start of each
!  Explicit increment, which only works because there are hundreds of them in a window).
!  DDM_STD_CHECK=1 (diagnostic, off by default, results unchanged): umat_check.txt gets one row per
!      window: k_exchange, increments, sum over elements of volume x eigenstrain put in (11 22 33 12 23 31),
!      then the same from the DD side, sym(dyad) x swept quadrilateral area of every segment (b = 1).
!      A repeated LOP=1 (the first increment, a cutback) is not counted again (12/16).
!  (12/15/2026, junho) The plastic spin and the dislocation density of the VUMAT, added:
!      spin: the antisymmetric half of each segment's dyad (dw_p = (t12-t21)/4, (t13-t31)/4, (t23-t32)/4) is
!      deposited with the same kernel weights as the slip -> SDV27-29 (rate); with DDM_STD_SPIN=1 the stress
!      update is the VUMAT's: into the crystal frame of P (SDV4-12), + C:(de_local - de_p) (de_p in the global
!      frame, as the VUMAT), out with Pnew = Q(dw) P (Update_Crystal_Orientation).  Unset / 0 = no rotation
!      (the _nospin VUMAT, what the verification cases use); the examples' run_std.sh set 1, as their
!      Explicit VUMAT rotates.  SDV1-3 = the point's coordinates.
!      SDV31 dislocation density [1/m^2] = line length in the element / (volume b_mag^2), at each window's end,
!      as the VUMAT's "Update the density of each element" (see ddm_write_outputs for what is kept as is).
!  Fixed numbers as in the VUMAT: shape_fn_tol 1.1 (segment centre), shape_fn_tol_rn 1.15 (node).
!  State variables kept where the VUMAT puts them: 14 (element active this increment),
!  15-20 (eigenstrain rate 11,22,33,12,23,31), 21-26 (stress 11,22,33,12,23,31), 30 (eq. plastic strain).
!====================================================================================
MODULE ddm_std
	IMPLICIT NONE
	INTEGER, PARAMETER :: dp = KIND(1.0D0)
	REAL(dp), PARAMETER :: PI = 3.14159265358979323846D0, burgers = 1.0D0
	REAL(dp), PARAMETER :: shape_fn_tol = 1.1D0, shape_fn_tol_rn = 1.15D0
	INTEGER :: num_elements = 0
	INTEGER, ALLOCATABLE :: surf(:), act(:)
	INTEGER, ALLOCATABLE :: alive(:)       ! damage: SDV34 of each element (1 alive, 0 deleted)
	REAL(dp), ALLOCATABLE :: xn(:,:,:), ec(:,:), emin(:,:), emax(:,:)
	REAL(dp), ALLOCATABLE :: rate(:,:), es(:,:)
	INTEGER :: n_segment = 0, n_segment_final = 0, num_rn = 0, k_exchange = 0, LoadType = 2
	REAL(dp) :: t_step = 0.0D0, t_nextstep = 0.0D0, EffSlip = 0.0D0, FEM_Du = 0.0D0
	INTEGER, ALLOCATABLE :: node_id(:,:), rn_id(:,:), rn_el(:)
	REAL(dp), ALLOCATABLE :: rn1o(:,:), rn2o(:,:), rn1n(:,:), rn2n(:,:), dep(:,:), rn_xyz(:,:)
	! Cai / 3-D kernel (make_w3d_vumat.py): ratio_ker <= 0 = original kernel
	REAL(dp) :: ratio_ker = 0.0D0, per_z = 0.0D0
	INTEGER :: n_im = -1, k2d = 0
	REAL(dp), ALLOCATABLE :: vol(:)
	! (12/15) the VUMAT's plastic spin (SDV27-29 rate, SDV4-12 rotation P, applied only when DDM_STD_SPIN=1)
	! and its dislocation density SDV31 (b_mag as in the VUMAT this UMAT follows)
	INTEGER :: spin_on = 0
	! (12/17) nucleation-block radius [b]: act = 1 within it, 2 in the rest of the deposit region (may nucleate).
	! < 0: a = EffSlip / ratio_ker.  DDM_NUC_BLOCK_R overrides.  make_nucblock.py
	REAL(dp) :: r_nucblk = -1.0D0
	REAL(dp), PARAMETER :: b_mag = 2.864D-10
	REAL(dp), ALLOCATABLE :: srate(:,:), dens(:), dw(:,:)
	! windows by count (DDM_STD_K increments) and the load scale (DDM_STD_DU_SCALE)
	INTEGER :: K_std = 10, inc_win = 0, last_step = -1, last_inc = -1
	REAL(dp) :: du_scale = 1.0D0, frac = 0.0D0
	! DDM_STD_CHECK=1 (diagnostic, off by default): per window, sum over elements of volume x eigenstrain
	! put in (acc_fe) against the DD side's sym(dyad) x swept area of Data_segs.txt (acc_dd) -> umat_check.txt
	LOGICAL :: chk = .FALSE.
	REAL(dp) :: acc_fe(6) = 0.0D0, acc_dd(6) = 0.0D0
	CHARACTER(LEN=1024) :: outdir = ' '
	INTEGER :: lenout = 0
	LOGICAL :: written = .TRUE.
	! (12/18/2026, junho) resume, as UMAT_DDM_standard.for (see there); here the integer array of the state file
	! holds 1 - alive (deleted elements), and a deleted element is restored as deleted.
	INTEGER, PARAMETER :: n_sv = 40, state_magic = 20261217
	INTEGER :: n_save = 0, n_restore = 0, n_rest0 = 0
	REAL(dp) :: amp_now = 0.0D0, amp_saved = 0.0D0
	REAL(dp), ALLOCATABLE :: rs_sig(:,:), rs_eps(:,:), rs_sv(:,:)
CONTAINS
	FUNCTION fpath(name) RESULT(p)
		CHARACTER(*), INTENT(IN) :: name
		CHARACTER(LEN=1100) :: p
		p = outdir(1:lenout)//'/'//name
	END FUNCTION fpath

	SUBROUTINE ddm_read_mesh()
		INTEGER :: k, j, m, ios, k3
		REAL(dp) :: v(24)
		INTEGER :: a, b, nev
		CHARACTER(LEN=64) :: ev
		! number of elements = lines of surface_elements.txt (one per element, as the VUMAT reads it)
		num_elements = 0
		OPEN(16, file=TRIM(fpath('surface_elements.txt')), status='old')
		DO
			READ(16, *, iostat=ios) a, b
			IF (ios /= 0) EXIT
			num_elements = num_elements + 1
		END DO
		CLOSE(16)
		ALLOCATE(surf(num_elements), act(num_elements), xn(num_elements,8,3), ec(num_elements,3))
		ALLOCATE(emin(num_elements,3), emax(num_elements,3), rate(num_elements,6), es(num_elements,7))
		act = 0; rate = 0.0D0; es = 0.0D0
		ALLOCATE(alive(num_elements))
		alive = 1
		OPEN(16, file=TRIM(fpath('surface_elements.txt')), status='old')
		DO k = 1, num_elements
			READ(16, *) a, surf(k)
		END DO
		CLOSE(16)
		OPEN(16, file=TRIM(fpath('OriginalCoordNodes.txt')), status='old')
		DO k = 1, num_elements
			READ(16, *) k3, (v(j), j=1,24)
			DO j = 1, 8
				DO m = 1, 3
					xn(k,j,m) = v(3*(j-1)+m)
				END DO
			END DO
			DO m = 1, 3
				ec(k,m) = SUM(xn(k,:,m)) / 8.0D0
				emin(k,m) = MINVAL(xn(k,:,m))
				emax(k,m) = MAXVAL(xn(k,:,m))
			END DO
		END DO
		CLOSE(16)
		ALLOCATE(vol(num_elements))
		DO k = 1, num_elements
			CALL CAL_element_volume(vol(k), xn(k,:,:))
		END DO
		CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_RATIO', ev, nev)
		IF (nev > 0) READ(ev,*) ratio_ker
		CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_PBCZ', ev, nev)
		IF (nev > 0) READ(ev,*) per_z
		CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_NIM', ev, nev)
		IF (nev > 0) READ(ev,*) n_im
		CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_2D', ev, nev)
		IF (nev > 0) READ(ev,*) k2d
		CALL GET_ENVIRONMENT_VARIABLE('DDM_NUC_BLOCK_R', ev, nev)
		IF (nev > 0) READ(ev,*) r_nucblk
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_K', ev, nev)
		IF (nev > 0) READ(ev,*) K_std
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_DU_SCALE', ev, nev)
		IF (nev > 0) READ(ev,*) du_scale
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_CHECK', ev, nev)
		IF (nev > 0) chk = (TRIM(ev) == '1')
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_SPIN', ev, nev)
		IF (nev > 0) READ(ev,*) spin_on
		ALLOCATE(srate(num_elements,3), dens(num_elements))
		srate = 0.0D0; dens = 0.0D0
		WRITE(*,*) 'UMAT_DDM_standard: DDM_STD_SPIN =', spin_on, ' b_mag (SDV31) =', b_mag
		ALLOCATE(rs_sig(6,num_elements), rs_eps(6,num_elements), rs_sv(n_sv,num_elements))
		rs_sig = 0.0D0; rs_eps = 0.0D0; rs_sv = 0.0D0
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_SAVE', ev, nev)
		IF (nev > 0) READ(ev,*) n_save
		CALL GET_ENVIRONMENT_VARIABLE('DDM_STD_RESUME', ev, nev)
		IF (nev > 0) THEN
			IF (TRIM(ev) == '1') CALL ddm_load_state()
		END IF
		WRITE(*,*) 'UMAT_DDM_standard: DDM_STD_SAVE =', n_save, ' resumed =', (n_restore > 0)
		WRITE(*,*) 'UMAT_DDM_standard_damage: damage law of the _damage VUMAT (PROPS 3, 4; SDV 30, 33, 34)'
		WRITE(*,*) 'UMAT_DDM_standard: DDM_STD_K =', K_std, ' DDM_STD_DU_SCALE =', du_scale, ' CHECK =', chk
		IF (per_z <= 0.0D0) n_im = 0
		WRITE(*,*) 'UMAT_DDM_standard: ', num_elements, ' elements read, volume sum ', SUM(vol)
		WRITE(*,*) 'UMAT_DDM_standard: DDM_KERNEL_RATIO =', ratio_ker, ' PBCZ =', per_z, ' NIM =', n_im, ' 2D =', k2d
	END SUBROUTINE ddm_read_mesh

	SUBROUTINE ddm_handshake(t)
		USE IFPORT
		REAL(dp), INTENT(IN) :: t
		LOGICAL(4) :: res
		LOGICAL :: ex
		CHARACTER(LEN=1100) :: fa, fm
		INTEGER :: k, j
		REAL(dp) :: tens(3,3), cr(3)
		fa = fpath('ABAQUSworking0001.flag')
		fm = fpath('Matlabworking0001.flag')
		res = SYSTEMQQ('mv '//TRIM(fa)//' '//TRIM(fm))
		DO
			CALL SLEEPQQ(250)
			INQUIRE(FILE=TRIM(fa), EXIST=ex)
			IF (ex) EXIT
		END DO
		! Data_segs.txt: header (n_segment n_segment_final t_step EffSlip), then one row per segment
		OPEN(16, file=TRIM(fpath('Data_segs.txt')), status='old')
		READ(16, *) n_segment, n_segment_final, t_step, EffSlip
		IF (ALLOCATED(node_id)) DEALLOCATE(node_id, rn1o, rn2o, rn1n, rn2n, dep, dw)
		ALLOCATE(node_id(MAX(n_segment,1),2), rn1o(MAX(n_segment,1),3), rn2o(MAX(n_segment,1),3))
		ALLOCATE(rn1n(MAX(n_segment,1),3), rn2n(MAX(n_segment,1),3), dep(MAX(n_segment,1),6))
		ALLOCATE(dw(MAX(n_segment,1),3))
		DO k = 1, n_segment
			READ(16, *) (node_id(k,j), j=1,2), (rn1o(k,j), j=1,3), (rn2o(k,j), j=1,3), &
				(rn1n(k,j), j=1,3), (rn2n(k,j), j=1,3), (tens(1,j), j=1,3), (tens(2,j), j=1,3), (tens(3,j), j=1,3)
			IF (ISNAN(tens(1,1))) THEN
				dep(k,:) = 0.0D0
				dw(k,:) = 0.0D0
			ELSE
				dep(k,1) = tens(1,1); dep(k,2) = tens(2,2); dep(k,3) = tens(3,3)
				dep(k,4) = 0.5D0*(tens(1,2)+tens(2,1))     ! 12, tensor component
				dep(k,5) = 0.5D0*(tens(2,3)+tens(3,2))     ! 23
				dep(k,6) = 0.5D0*(tens(3,1)+tens(1,3))     ! 31
				! half of the spin, as the VUMAT's dw_p: w12, w13, w23
				dw(k,1) = 0.25D0*(tens(1,2)-tens(2,1))
				dw(k,2) = 0.25D0*(tens(1,3)-tens(3,1))
				dw(k,3) = 0.25D0*(tens(2,3)-tens(3,2))
			END IF
		END DO
		CLOSE(16)
		OPEN(16, file=TRIM(fpath('FEM_deltaU.txt')), status='old')
		READ(16, *) LoadType, FEM_Du
		CLOSE(16)
		OPEN(17, file=TRIM(fpath('rn_matrix.txt')), status='old')
		READ(17, *) num_rn
		IF (ALLOCATED(rn_id)) DEALLOCATE(rn_id, rn_xyz, rn_el)
		ALLOCATE(rn_id(MAX(num_rn,1),3), rn_xyz(MAX(num_rn,1),3), rn_el(MAX(num_rn,1)))
		DO k = 1, num_rn
			READ(17, *) (rn_id(k,j), j=1,3), (rn_xyz(k,j), j=1,3)
		END DO
		CLOSE(17)
		t_nextstep = t + t_step
		k_exchange = k_exchange + 1
		written = .FALSE.
		inc_win = 0
		frac = t_step/DBLE(K_std)
		IF (chk) THEN
			! the DD side's plastic "volume" of this window: sym(dyad) x area of the quadrilateral swept by
			! each segment (old r1 r2 -> new r2 r1), independent of the kernel and of the UMAT's |dc| x L
			acc_fe = 0.0D0
			acc_dd = 0.0D0
			DO k = 1, n_segment
				CALL CAL_cross_product(cr, rn2n(k,:)-rn1o(k,:), rn1n(k,:)-rn2o(k,:))
				acc_dd = acc_dd + dep(k,:)*0.5D0*SQRT(SUM(cr*cr))
			END DO
		END IF
	END SUBROUTINE ddm_handshake

	! The slip of this increment, vucharlength's loop over the whole mesh: every element whose centre is
	! within EffSlip of the segment (time-interpolated between its old and new position, cut at the
	! segment's end planes) takes de_p / temp_omega as an eigenstrain RATE.  Original kernel.
	! Cai 2006 non-singular weight integrated along a segment of length L, at in-plane distance^2 r2
	! and axial offset z from the segment centre, core ak (make_w3d_vumat.py, wker)
	PURE FUNCTION w_cai(r2, z, L, ak) RESULT(w)
		REAL(dp), INTENT(IN) :: r2, z, L, ak
		REAL(dp) :: w, c2, t1, t2
		c2 = r2 + ak*ak
		t1 = -0.5D0*L - z
		t2 = 0.5D0*L - z
		w = ak**6/(16.0D0*c2**3)*(t2*(8.0D0*t2**4+20.0D0*t2*t2*c2+15.0D0*c2*c2)/(t2*t2+c2)**2.5D0 &
			- t1*(8.0D0*t1**4+20.0D0*t1*t1*c2+15.0D0*c2*c2)/(t1*t1+c2)**2.5D0)
	END FUNCTION w_cai

	SUBROUTINE ddm_deposit()
		INTEGER :: is, k, m, im, pass
		REAL(dp) :: r1(3), r2(3), c(3), v(3), L, rmin(3), rmax(3), om, cm, d(3), z, r
		REAL(dp) :: ak, cz(3), zlo, zhi, r2d, d2, w, vsel, omn, s, rnb
		rate = 0.0D0
		srate = 0.0D0
		act = 0
		IF (k_exchange == 0 .OR. t_step <= 0.0D0) RETURN
		cm = t_step*PI*EffSlip*EffSlip/burgers
		IF (ratio_ker > 0.0D0 .AND. n_im < 0) n_im = CEILING(EffSlip/per_z)
		! the segment where it is in the MIDDLE of this increment (inc_win of K_std): old -> new linearly.
		! (12/15) The VUMAT samples the start of each increment; with hundreds of Explicit increments per
		! window that is harmless, but with K = 10 it put the slip of case 1 (250 b a window) half an
		! increment = 12.5 b behind: the field near the core came out shifted ~12 b (0-500 b band 4.9 %).
		s = (DBLE(inc_win) - 0.5D0)/DBLE(K_std)
		DO is = 1, n_segment
			DO m = 1, 3
				r1(m) = (1.0D0-s)*rn1o(is,m) + s*rn1n(is,m)
				r2(m) = (1.0D0-s)*rn2o(is,m) + s*rn2n(is,m)
			END DO
			c = 0.5D0*(r1+r2); v = r2-r1; L = SQRT(SUM(v*v))
			IF (L > 0.0D0) v = v/L
			DO m = 1, 3
				rmax(m) = MAX(r1(m),r2(m)) + EffSlip
				rmin(m) = MIN(r1(m),r2(m)) - EffSlip
			END DO
			om = 0.5D0*SQRT(SUM((rn1n(is,:)+rn2n(is,:)-rn1o(is,:)-rn2o(is,:))**2))
			IF (om /= 0.0D0) om = cm/om
			IF (ratio_ker > 0.0D0) THEN
				! Cai / 3-D kernel.  pass 1: sum of weight x volume of the elements this segment selects
				! (the whole mesh at once, so no nblock partial sums); pass 2: deposit with that normalisation:
				! the VUMAT's temp_omega * vsel/(pi EffSlip^2 L), then de_p * wker / temp_omega
				ak = EffSlip/ratio_ker
				rnb = r_nucblk
				IF (rnb < 0.0D0) rnb = ak
				vsel = 0.0D0
				omn = om
				DO pass = 1, 2
					DO im = -n_im, n_im
						cz = c; cz(3) = c(3) + im*per_z
						zlo = rmin(3) + im*per_z; zhi = rmax(3) + im*per_z
						DO k = 1, num_elements
							IF (ec(k,1) > rmax(1) .OR. ec(k,1) < rmin(1)) CYCLE
							IF (ec(k,2) > rmax(2) .OR. ec(k,2) < rmin(2)) CYCLE
							IF (ec(k,3) > zhi .OR. ec(k,3) < zlo) CYCLE
							d = ec(k,:) - cz
							z = SUM(d*v)
							r2d = MAX(SUM(d*d) - z*z, 0.0D0)
							IF (k2d == 1) THEN
								IF (ABS(z) > 0.5D0*L .OR. r2d > EffSlip*EffSlip) CYCLE
								w = ak**6/(r2d + ak*ak)**3
								d2 = r2d
							ELSE
								d2 = r2d + MAX(ABS(z) - 0.5D0*L, 0.0D0)**2
								IF (d2 > EffSlip*EffSlip) CYCLE
								w = w_cai(r2d, z, L, ak)
							END IF
							IF (pass == 1) THEN
								vsel = vsel + vol(k)*w
							ELSE
								IF (d2 <= rnb*rnb) THEN
									act(k) = 1
								ELSE IF (act(k) == 0) THEN
									act(k) = 2
								END IF
								IF (omn /= 0.0D0) rate(k,:) = rate(k,:) + dep(is,:)*w/omn
								IF (omn /= 0.0D0) srate(k,:) = srate(k,:) + dw(is,:)*w/omn
							END IF
						END DO
					END DO
					IF (pass == 1 .AND. om /= 0.0D0 .AND. vsel > 0.0D0 .AND. L > 0.0D0) &
						omn = om*vsel/(PI*EffSlip*EffSlip*L)
				END DO
				CYCLE
			END IF
			DO k = 1, num_elements
				IF (ANY(ec(k,:) > rmax) .OR. ANY(ec(k,:) < rmin)) CYCLE
				d = ec(k,:) - c
				z = SUM(d*v)
				IF (ABS(z) > 0.5D0*L) THEN
					r = 2.0D0*EffSlip
				ELSE
					r = SQRT(SUM((d - z*v)**2))
				END IF
				IF (r <= EffSlip) THEN
					act(k) = 1
					IF (om /= 0.0D0) rate(k,:) = rate(k,:) + dep(is,:)/om
					IF (om /= 0.0D0) srate(k,:) = srate(k,:) + dw(is,:)/om
				END IF
			END DO
		END DO
		IF (chk) acc_fe = acc_fe + frac*MATMUL(vol, rate)
	END SUBROUTINE ddm_deposit

	! element holding point p (bounding box, then the 8-node shape-function test of the VUMAT), 0 = none
	INTEGER FUNCTION find_element(p, tol)
		REAL(dp), INTENT(IN) :: p(3), tol
		INTEGER :: k
		REAL(dp) :: xx(8,3), invxv(3,3), ra(3), eta(3)
		find_element = 0
		DO k = 1, num_elements
			IF (alive(k) == 0) CYCLE              ! damage VUMAT: IF (STATEOLD(iblock,34).EQ.1)
			IF (ANY(emax(k,:) < p) .OR. ANY(emin(k,:) > p)) CYCLE
			xx = xn(k,:,:)
			invxv = 0.0D0
			CALL CAL_shapefunc8(xx, invxv)
			ra = p - ec(k,:)
			eta = MATMUL(invxv, ra)
			IF (ALL(ABS(eta) <= tol)) THEN
				find_element = k
				RETURN
			END IF
		END DO
	END FUNCTION find_element

	SUBROUTINE ddm_write_outputs(dtime)
		REAL(dp), INTENT(IN) :: dtime
		INTEGER :: k, is, irn, j, nb, s0, chk, se
		INTEGER, ALLOCATABLE :: segel(:)
		REAL(dp) :: cc(3)
		REAL(dp) :: p(3), old(3), proj(3), a(3), b(3), xx(8,3), dot, sl, nl
		! element stress (xx yy zz yz zx xy, temperature), as the VUMAT writes STATENEW 21,22,23,25,26,24
		OPEN(16, file=TRIM(fpath('Output_stress0001.txt')), position='append')
		OPEN(17, file=TRIM(fpath('Surface_stress0001.txt')), position='append')
		DO k = 1, num_elements
			WRITE(16, "(I8.8, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2)") k, es(k,1:7)
			IF (surf(k) >= 1) THEN
				IF (act(k) == 1) THEN
					WRITE(17, "(I8.8, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2)") k, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0
				ELSE
					WRITE(17, "(I8.8, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2)") k, es(k,1:6)
				END IF
			END IF
		END DO
		CLOSE(17); CLOSE(16)
		OPEN(16, file=TRIM(fpath('FEM_Dt0001.txt')), position='append')
		WRITE(16, "(E16.8E2)") dtime
		CLOSE(16)
		! Output_link: element of each final segment's centre
		s0 = n_segment - n_segment_final
		ALLOCATE(segel(MAX(n_segment,1)))
		segel = 0
		OPEN(16, file=TRIM(fpath('Output_link0001.txt')), position='append')
		DO is = s0+1, n_segment
			p = 0.5D0*(rn1n(is,:) + rn2n(is,:))
			k = find_element(p, shape_fn_tol)
			segel(is) = k
			IF (k > 0) WRITE(16, "(I6.6, I10.6, I12.8)") node_id(is,1), node_id(is,2), k
		END DO
		CLOSE(16)
		! rn_check: element of each node; projection of surface nodes (flag 6) that left the mesh
		DO irn = 1, num_rn
			rn_el(irn) = find_element(rn_xyz(irn,:), shape_fn_tol_rn)
		END DO
		OPEN(16, file=TRIM(fpath('rn_check0001.txt')), position='append')
		DO irn = 1, num_rn
			old = 0.0D0
			IF (rn_id(irn,2) == 6) CALL old_position(rn_id(irn,1), old)
			IF (rn_el(irn) > 0) THEN
				WRITE(16, "(I6.6, I6.2, E16.8E2, E16.8E2, E16.8E2)") rn_id(irn,1), rn_id(irn,2), old(1), old(2), old(3)
			ELSE IF (rn_id(irn,2) == 6) THEN
				proj = 0.0D0
				IF (rn_id(irn,3) <= 1) THEN
					! the neighbour across this node's single arm, and the arm from it to the node
					nb = 0; chk = 0
					DO is = s0+1, n_segment
						IF (node_id(is,1) == rn_id(irn,1)) THEN
							nb = node_el(node_id(is,2)); a = rn2n(is,:); b = rn1n(is,:); chk = 1
						ELSE IF (node_id(is,2) == rn_id(irn,1)) THEN
							nb = node_el(node_id(is,1)); a = rn1n(is,:); b = rn2n(is,:); chk = 1
						END IF
						IF (chk == 1) EXIT
					END DO
					IF (nb > 0) THEN
						IF (surf(nb) >= 1) THEN
							xx = xn(nb,:,:)
							CALL Find_Projection(proj, xx, a, b)
							dot = SUM((proj-a)*(b-a))
							sl = SQRT(SUM((b-a)**2)); nl = SQRT(SUM((proj-a)**2))
							IF ((dot <= 0.0D0) .OR. (nl > sl) .OR. (nl < 80.0D0)) proj = 0.0D0
						END IF
					END IF
				ELSE
					proj = old
				END IF
				IF (ANY(ABS(proj) > 0.0D0)) &
					WRITE(16, "(I6.6, I6.2, E16.8E2, E16.8E2, E16.8E2)") rn_id(irn,1), rn_id(irn,2), proj(1), proj(2), proj(3)
			END IF
		END DO
		CLOSE(16)
		! (12/23/2026, junho) the deleted elements (SDV34 = 0), the ones find_element skips, for rn_check on the DD
		! side (rn_check_py.py): one element number per line (as the Explicit damage VUMATs).  Replaced at every
		! exchange.
		OPEN(16, file=TRIM(fpath('Deleted_elements0001.txt')), status='replace')
		DO k = 1, num_elements
			IF (alive(k) == 0) WRITE(16, "(I10)") k
		END DO
		CLOSE(16)
		! SDV31, the VUMAT's "Update the density of each element": each half of a final segment (centre -> node)
		! goes to the element of the centre, or is split at that element's face when the node lies in another
		! element.  Kept as in the VUMAT: the half length is |dx|+|dy|+|dz| (not the Euclidean length), and the
		! inside part too.  Not kept: the VUMAT's rn2 half projects onto a stale xx (the previous element's)
		! when the rn1 half stayed inside; here both halves use the centre's element.
		dens = 0.0D0
		DO is = s0+1, n_segment
			se = segel(is)
			IF (se <= 0) CYCLE
			cc = 0.5D0*(rn1n(is,:) + rn2n(is,:))
			sl = SUM(ABS(cc - rn1n(is,:)))
			DO j = 1, 2
				IF (j == 1) THEN
					a = rn1n(is,:); nb = node_el(node_id(is,1))
				ELSE
					a = rn2n(is,:); nb = node_el(node_id(is,2))
				END IF
				IF (nb == se) THEN
					dens(se) = dens(se) + sl/(vol(se)*b_mag*b_mag)
				ELSE
					xx = xn(se,:,:)
					proj = 0.0D0
					CALL Find_Projection(proj, xx, cc, a)
					nl = SUM(ABS(cc - proj))
					IF (nl < sl) THEN
						dens(se) = dens(se) + nl/(vol(se)*b_mag*b_mag)
						IF (nb > 0) dens(nb) = dens(nb) + (sl - nl)/(vol(nb)*b_mag*b_mag)
					ELSE
						dens(se) = dens(se) + sl/(vol(se)*b_mag*b_mag)
					END IF
				END IF
			END DO
		END DO
		DEALLOCATE(segel)
	END SUBROUTINE ddm_write_outputs

	LOGICAL FUNCTION save_window()
		save_window = .FALSE.
		IF (n_save > 0 .AND. k_exchange > 0) save_window = (MOD(k_exchange, n_save) == 0)
	END FUNCTION save_window

	SUBROUTINE ddm_save_state()
		USE IFPORT
		LOGICAL(4) :: res
		OPEN(19, file=TRIM(fpath('umat_state.tmp')), form='unformatted', access='stream', status='replace')
		WRITE(19) state_magic, num_elements, n_sv, k_exchange, amp_now
		WRITE(19) rs_sig, rs_eps, rs_sv, dens
		WRITE(19) 1 - alive
		CLOSE(19)
		res = SYSTEMQQ('mv '//TRIM(fpath('umat_state.tmp'))//' '//TRIM(fpath('umat_state.bin')))
	END SUBROUTINE ddm_save_state

	SUBROUTINE ddm_load_state()
		INTEGER :: m, ne, ns, ios
		INTEGER, ALLOCATABLE :: idum(:)
		OPEN(19, file=TRIM(fpath('umat_state_resume.bin')), form='unformatted', access='stream', status='old', iostat=ios)
		IF (ios /= 0) CALL ddm_fatal('DDM_STD_RESUME is set but there is no umat_state_resume.bin')
		READ(19) m, ne, ns, k_exchange, amp_saved
		IF (m /= state_magic .OR. ne /= num_elements .OR. ns /= n_sv) CALL ddm_fatal('umat_state_resume.bin does not belong to this mesh')
		READ(19) rs_sig, rs_eps, rs_sv, dens
		ALLOCATE(idum(num_elements)); READ(19) idum
		CLOSE(19)
		alive = 1 - idum
		amp_now = amp_saved
		n_rest0 = MAX(2, K_std)
		n_restore = n_rest0
		WRITE(*,*) 'UMAT_DDM_standard: RESUME after window', k_exchange, ' face displacement', amp_saved, &
			' deleted elements', SUM(idum)
	END SUBROUTINE ddm_load_state

	! stop the analysis, with the reason in DDM_FATAL.txt
	SUBROUTINE ddm_fatal(msg)
		CHARACTER(*), INTENT(IN) :: msg
		OPEN(19, file=TRIM(fpath('DDM_FATAL.txt')), status='replace')
		WRITE(19, '(A)') msg
		CLOSE(19)
		WRITE(*,*) 'UMAT_DDM_standard: FATAL: ', msg
		CALL XIT
	END SUBROUTINE ddm_fatal

	SUBROUTINE old_position(id, old)
		INTEGER, INTENT(IN) :: id
		REAL(dp), INTENT(OUT) :: old(3)
		INTEGER :: is
		old = 0.0D0
		DO is = n_segment - n_segment_final + 1, n_segment
			IF (node_id(is,1) == id) THEN
				old = rn1o(is,:); RETURN
			ELSE IF (node_id(is,2) == id) THEN
				old = rn2o(is,:); RETURN
			END IF
		END DO
	END SUBROUTINE old_position

	INTEGER FUNCTION node_el(id)
		INTEGER, INTENT(IN) :: id
		INTEGER :: irn
		node_el = 0
		DO irn = 1, num_rn
			IF (rn_id(irn,1) == id) THEN
				node_el = rn_el(irn); RETURN
			END IF
		END DO
	END FUNCTION node_el
END MODULE ddm_std
!====================================================================================
SUBROUTINE UEXTERNALDB(LOP, LRESTART, TIME, DTIME, KSTEP, KINC)
	USE ddm_std
	IMPLICIT NONE
	INTEGER :: LOP, LRESTART, KSTEP, KINC
	REAL(dp) :: TIME(2), DTIME
	IF (LOP == 0) THEN
		CALL GETOUTDIR(outdir, lenout)
		CALL ddm_read_mesh()
	ELSE IF (LOP == 1) THEN
		IF (n_restore > 0) RETURN                             ! resumed job: the state first, no window
		! start of an increment: a new window when the previous one has had its K_std increments
		! (the first at the first increment)
		! (12/16/2026, junho) counted once per increment: Abaqus calls LOP=1 twice for the very first increment
		! (and would again for an increment it repeats), which dropped 1/K of that window's slip and load.
		IF ((KSTEP /= last_step) .OR. (KINC /= last_inc)) THEN
			IF ((k_exchange == 0) .OR. (inc_win >= K_std)) CALL ddm_handshake(TIME(2))
			inc_win = inc_win + 1
			last_step = KSTEP
			last_inc = KINC
			CALL ddm_deposit()
		END IF
	ELSE IF (LOP == 2) THEN
		IF (n_restore > 0) THEN
			n_restore = n_restore - 1
			IF (n_restore == 0) THEN
				inc_win = K_std
				written = .TRUE.
			END IF
			RETURN
		END IF
		! end of increment K_std of the window -> write what the DD side reads
		IF ((k_exchange > 0) .AND. (.NOT. written) .AND. (inc_win >= K_std)) THEN
			CALL ddm_write_outputs(DTIME)
			written = .TRUE.
			IF (save_window()) CALL ddm_save_state()        ! (12/18) before the turn goes to the DD side
			IF (chk) THEN
				OPEN(18, file=TRIM(fpath('umat_check.txt')), position='append', status='unknown')
				WRITE(18, '(I6,1X,I4,12(1X,ES16.8))') k_exchange, inc_win, acc_fe, acc_dd
				CLOSE(18)
			END IF
		END IF
	END IF
	RETURN
END SUBROUTINE UEXTERNALDB
!====================================================================================
!  UAMP: the displacement amplitude of the loaded face (*Amplitude, definition=USER), Standard's VUAMP.
!  FEM_Du per window, spread evenly over its K_std increments (times DDM_STD_DU_SCALE).  Built on
!  ampValueOld (the value at the start of the increment), so a repeated call gives the same value.
!====================================================================================
SUBROUTINE UAMP(ampName, time, ampValueOld, dt, nProps, props, nSvars, svars, lFlagsInfo, &
		nSensor, sensorValues, sensorNames, jSensorLookUpTable, AmpValueNew, lFlagsDefine, &
		AmpDerivative, AmpSecDerivative, AmpIncIntegral, AmpIncDoubleIntegral)
	USE ddm_std
	IMPLICIT NONE
	CHARACTER*80 :: ampName
	INTEGER :: nProps, nSvars, nSensor
	REAL(dp) :: time(2), ampValueOld, dt, props(*), svars(*), sensorValues(*)
	CHARACTER*80 :: sensorNames(*)
	INTEGER :: lFlagsInfo(*), jSensorLookUpTable(*), lFlagsDefine(*)
	REAL(dp) :: AmpValueNew, AmpDerivative, AmpSecDerivative, AmpIncIntegral, AmpIncDoubleIntegral
	REAL(dp) :: du
	IF (lFlagsInfo(1) == 1) THEN                 ! iInitialization
		AmpValueNew = 0.0D0
		RETURN
	END IF
	! (12/17/2026, junho) Abaqus calls UAMP before UEXTERNALDB(LOP=1): the first increment of a window moved the face
	! by the PREVIOUS window's FEM_Du.  So when the last window is finished and written, take the exchange here;
	! LOP=1 then finds it done.  (The very first one is LOP=1's: there it does come first.)
	IF ((n_restore == 0) .AND. (k_exchange > 0) .AND. written .AND. (inc_win >= K_std)) CALL ddm_handshake(time(2))
	du = 0.0D0
	IF (k_exchange > 0) du = du_scale*FEM_Du/DBLE(K_std)
	IF (n_restore > 0) du = 0.0D0
	IF ((n_restore > 0) .AND. (n_restore == n_rest0)) du = amp_saved - ampValueOld   ! resumed job: back to where the face was
	AmpValueNew = ampValueOld + du
	amp_now = AmpValueNew
	IF (dt > 0.0D0) AmpDerivative = du/dt
	AmpSecDerivative = 0.0D0
	AmpIncIntegral = 0.5D0*(ampValueOld + AmpValueNew)*dt
	AmpIncDoubleIntegral = 0.0D0
	RETURN
END SUBROUTINE UAMP
!====================================================================================
SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,RPL,DDSDDT,DRPLDE,DRPLDT,STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP, &
		PREDEF,DPRED,CMNAME,NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,CELENT,DFGRD0,DFGRD1, &
		NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
	USE ddm_std
	IMPLICIT NONE
	CHARACTER*80 CMNAME
	INTEGER :: NDI, NSHR, NTENS, NSTATV, NPROPS, NOEL, NPT, LAYER, KSPT, JSTEP(4), KINC
	REAL(dp) :: STRESS(NTENS), STATEV(NSTATV), DDSDDE(NTENS,NTENS), SSE, SPD, SCD, RPL, DDSDDT(NTENS), &
		DRPLDE(NTENS), DRPLDT, STRAN(NTENS), DSTRAN(NTENS), TIME(2), DTIME, TEMP, DTEMP, PREDEF(1), DPRED(1), &
		PROPS(NPROPS), COORDS(3), DROT(3,3), PNEWDT, CELENT, DFGRD0(3,3), DFGRD1(3,3)
	REAL(dp) :: E, nu, lam, mu, de(6), e11, e22, e33, e12, e13, e23, tr, r(6)
	REAL(dp) :: damage_model, critical_damage, deqps, mis_old, mis_new, ps(3), swp, hydro, triax
	REAL(dp) :: sr(3), P(3,3), Pn(3,3), sg(3,3), dg(3,3), ep(3,3), sl(3,3), dl(3,3), dom(3), trl
	INTEGER :: i, j
	E = PROPS(1); nu = PROPS(2)
	damage_model = 0.0D0; critical_damage = HUGE(1.0D0)
	IF (NPROPS >= 4) THEN
		damage_model = PROPS(3); critical_damage = PROPS(4)
	END IF
	IF (NSTATV < 34) THEN
		WRITE(7,*) 'UMAT_DDM_standard_damage: *Depvar needs 34 state variables (delete=34)'
		CALL XIT
	END IF
	! called = alive: a 0 here is Standard's initial value, not a deletion (see the header)
	IF (STATEV(34) == 0.0D0) STATEV(34) = 1.0D0
	! the damage VUMAT: Mises of the stress before the update, principal stresses of STRESSOLD (vsprinc)
	mis_old = SQRT(((STRESS(1)-STRESS(2))**2 + (STRESS(2)-STRESS(3))**2 + (STRESS(3)-STRESS(1))**2 &
		+ 6.0D0*(STRESS(4)**2 + STRESS(5)**2 + STRESS(6)**2))/2.0D0)
	CALL SPRINC(STRESS, ps, 1, NDI, NSHR)
	lam = E*nu/((1.0D0+nu)*(1.0D0-2.0D0*nu)); mu = E/(2.0D0*(1.0D0+nu))
	DDSDDE = 0.0D0
	DO i = 1, 3
		DO j = 1, 3
			DDSDDE(i,j) = lam
		END DO
		DDSDDE(i,i) = lam + 2.0D0*mu
	END DO
	DO i = 4, NTENS
		DDSDDE(i,i) = mu
	END DO
	! (12/18) first increment of a resumed job: the saved state, plus what is elastic between the saved and the present
	! strain; a deleted element goes back with SDV34 = 0 and no stress, and Abaqus deletes it at the end of this increment
	IF ((n_restore > 0) .AND. (n_restore == n_rest0)) THEN
		IF ((NOEL < 1) .OR. (NOEL > num_elements)) CALL ddm_fatal('DDM_STD_RESUME: element number outside the mesh')
		STATEV(1:NSTATV) = rs_sv(1:NSTATV,NOEL)
		IF (alive(NOEL) == 0) THEN
			STATEV(34) = 0.0D0
			STRESS = 0.0D0
			DDSDDE = 1.0D-9*DDSDDE
			RETURN
		END IF
		STRESS = rs_sig(1:6,NOEL) + MATMUL(DDSDDE, DSTRAN - rs_eps(1:6,NOEL))
		RETURN
	END IF
	r = 0.0D0
	sr = 0.0D0
	IF (ALLOCATED(rate)) THEN
		IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) THEN
			r = rate(NOEL,:)
			sr = srate(NOEL,:)
		END IF
	END IF
	de = r*frac                                    ! 11 22 33 12 23 31, tensor shear; 1/K of the window
	! crystal rotation P (SDV4-12, row by row as the VUMAT); Standard starts at 0 -> identity, as the
	! VUMAT's vucharlength sets on its first call
	P = 0.0D0
	P(1,1) = 1.0D0; P(2,2) = 1.0D0; P(3,3) = 1.0D0
	IF (ANY(STATEV(4:12) /= 0.0D0)) THEN
		P(1,:) = STATEV(4:6); P(2,:) = STATEV(7:9); P(3,:) = STATEV(10:12)
	END IF
	Pn = P
	IF (spin_on == 1) THEN
		! the VUMAT's update with the plastic spin: stress and strain increment into the crystal frame of P,
		! + C:(de_local - de_p) with de_p left in the global frame (as the VUMAT does), then back out with
		! Pnew = Q(dw) P, dw = spin rate (half, w12 w13 w23) x the increment's share of the window
		sg(1,1) = STRESS(1); sg(2,2) = STRESS(2); sg(3,3) = STRESS(3)
		sg(1,2) = STRESS(4); sg(1,3) = STRESS(5); sg(2,3) = STRESS(6)
		sg(2,1) = sg(1,2); sg(3,1) = sg(1,3); sg(3,2) = sg(2,3)
		dg(1,1) = DSTRAN(1); dg(2,2) = DSTRAN(2); dg(3,3) = DSTRAN(3)
		dg(1,2) = 0.5D0*DSTRAN(4); dg(1,3) = 0.5D0*DSTRAN(5); dg(2,3) = 0.5D0*DSTRAN(6)
		dg(2,1) = dg(1,2); dg(3,1) = dg(1,3); dg(3,2) = dg(2,3)
		ep(1,1) = de(1); ep(2,2) = de(2); ep(3,3) = de(3)
		ep(1,2) = de(4); ep(2,3) = de(5); ep(1,3) = de(6)
		ep(2,1) = ep(1,2); ep(3,2) = ep(2,3); ep(3,1) = ep(1,3)
		sl = MATMUL(P, MATMUL(sg, TRANSPOSE(P)))
		dl = MATMUL(P, MATMUL(dg, TRANSPOSE(P))) - ep
		trl = dl(1,1) + dl(2,2) + dl(3,3)
		sl = sl + 2.0D0*mu*dl
		DO i = 1, 3
			sl(i,i) = sl(i,i) + lam*trl
		END DO
		dom = sr*frac
		CALL Update_Crystal_Orientation(dom, P, Pn)
		sg = MATMUL(TRANSPOSE(Pn), MATMUL(sl, Pn))
		STRESS(1) = sg(1,1); STRESS(2) = sg(2,2); STRESS(3) = sg(3,3)
		STRESS(4) = sg(1,2); STRESS(5) = sg(1,3); STRESS(6) = sg(2,3)
	ELSE
	! Standard order 11 22 33 12 13 23, engineering shear in DSTRAN
	e11 = DSTRAN(1) - de(1); e22 = DSTRAN(2) - de(2); e33 = DSTRAN(3) - de(3)
	e12 = 0.5D0*DSTRAN(4) - de(4); e13 = 0.5D0*DSTRAN(5) - de(6); e23 = 0.5D0*DSTRAN(6) - de(5)
	tr = e11 + e22 + e33
	STRESS(1) = STRESS(1) + lam*tr + 2.0D0*mu*e11
	STRESS(2) = STRESS(2) + lam*tr + 2.0D0*mu*e22
	STRESS(3) = STRESS(3) + lam*tr + 2.0D0*mu*e33
	STRESS(4) = STRESS(4) + 2.0D0*mu*e12
	STRESS(5) = STRESS(5) + 2.0D0*mu*e13
	STRESS(6) = STRESS(6) + 2.0D0*mu*e23
	END IF
	STATEV(1:3) = COORDS
	STATEV(4:6) = Pn(1,:); STATEV(7:9) = Pn(2,:); STATEV(10:12) = Pn(3,:)
	STATEV(27:29) = sr
	IF (ALLOCATED(dens)) THEN
		IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) STATEV(31) = dens(NOEL)
	END IF
	IF (NSTATV >= 30) THEN
		STATEV(15:20) = r
		STATEV(21) = STRESS(1); STATEV(22) = STRESS(2); STATEV(23) = STRESS(3)
		STATEV(24) = STRESS(4); STATEV(25) = STRESS(6); STATEV(26) = STRESS(5)
		IF (ALLOCATED(act)) THEN
			IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) STATEV(14) = act(NOEL)
		END IF
	END IF
	! ---- damage (VUMAT_DDM_multiple_DDcycle_damage_opendis.for, VUMAT lines 408-468) ----
	! deqps for every element (r = 0 where no segment deposited: the base UMAT's act-gated SDV30 update)
	deqps = frac*SQRT(2.0D0*(r(1)**2 + r(2)**2 + r(3)**2 + 2.0D0*r(4)**2 + 2.0D0*r(5)**2 + 2.0D0*r(6)**2)/3.0D0)
	STATEV(30) = STATEV(30) + deqps
	mis_new = SQRT(((STRESS(1)-STRESS(2))**2 + (STRESS(2)-STRESS(3))**2 + (STRESS(3)-STRESS(1))**2 &
		+ 6.0D0*(STRESS(4)**2 + STRESS(5)**2 + STRESS(6)**2))/2.0D0)
	IF (damage_model == 1.0D0) THEN                ! plastic strain
		STATEV(33) = STATEV(30)
	ELSE IF (damage_model == 2.0D0) THEN           ! Freudenthal, plastic work
		STATEV(33) = STATEV(33) + 0.5D0*(mis_old + mis_new)*deqps
	ELSE IF (damage_model == 3.0D0) THEN           ! Cockcroft & Latham, max. principal stress
		IF (ps(1) < ps(2)) THEN; swp = ps(1); ps(1) = ps(2); ps(2) = swp; END IF
		IF (ps(2) < ps(3)) THEN; swp = ps(2); ps(2) = ps(3); ps(3) = swp; END IF
		IF (ps(1) < ps(2)) THEN; swp = ps(1); ps(1) = ps(2); ps(2) = swp; END IF
		IF (.NOT. ((mis_old < 1.0D-3) .OR. (ps(1) < 0.0D0))) STATEV(33) = STATEV(33) + (ps(1)/mis_old)*deqps
	ELSE IF (damage_model == 4.0D0) THEN           ! Rice & Tracy (integer 1/3 fixed 12/15)
		IF (mis_new >= 1.0D-3) THEN
			hydro = (1.0D0/3.0D0)*(STRESS(1) + STRESS(2) + STRESS(3))
			triax = (3.0D0*hydro)/mis_new
			STATEV(33) = STATEV(33) + EXP(triax)*deqps
		END IF
	ELSE IF (damage_model == 5.0D0) THEN           ! dislocation density SDV31 (12/15, now computed here)
		STATEV(33) = STATEV(31)
	END IF
	IF ((damage_model > 0.0D0) .AND. (STATEV(33) > critical_damage)) STATEV(34) = 0.0D0
	IF (ALLOCATED(alive)) THEN
		IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) alive(NOEL) = NINT(STATEV(34))
	END IF
	IF (ALLOCATED(es)) THEN
		IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) THEN
			es(NOEL,1) = STRESS(1); es(NOEL,2) = STRESS(2); es(NOEL,3) = STRESS(3)
			es(NOEL,4) = STRESS(6); es(NOEL,5) = STRESS(5); es(NOEL,6) = STRESS(4)
			es(NOEL,7) = TEMP + DTEMP
			IF (STATEV(34) == 0.0D0) es(NOEL,1:6) = 0.0D0   ! deleted at the end of this increment
		END IF
	END IF
	! (12/18) what a resume needs, at the last increment of a window that is saved
	IF ((n_restore == 0) .AND. (inc_win >= K_std)) THEN
		IF (save_window()) THEN
			IF (NSTATV > n_sv .OR. NTENS /= 6 .OR. NPT /= 1) &
				CALL ddm_fatal('DDM_STD_SAVE: more state variables than n_sv, not a solid, or more than one point')
			IF ((NOEL >= 1) .AND. (NOEL <= num_elements)) THEN
				rs_sig(1:6,NOEL) = STRESS; rs_eps(1:6,NOEL) = STRAN + DSTRAN
				rs_sv(1:NSTATV,NOEL) = STATEV
			END IF
		END IF
	END IF
	RETURN
END SUBROUTINE UMAT
!====================================================================================
!  helpers copied unchanged from VUMAT_DDM_multiple_DDcycle.for
!====================================================================================
SUBROUTINE CAL_shapefunc8(xx,invxv)
	IMPLICIT NONE
	DOUBLE PRECISION:: detinv
	DOUBLE PRECISION, DIMENSION(3,3):: xv, invxv
	DOUBLE PRECISION, DIMENSION(8,3):: xx
	INTEGER:: K1
!
!	Three vectors for eta calculation (basis for the shape function)
	DO K1=1,3
		xv(K1,1)=0.125*(xx(2,K1)+xx(3,K1)+xx(6,K1)+xx(7,K1)-xx(1,K1)-xx(4,K1)-xx(5,K1)-xx(8,K1))
		xv(K1,2)=0.125*(xx(3,K1)+xx(4,K1)+xx(7,K1)+xx(8,K1)-xx(1,K1)-xx(2,K1)-xx(5,K1)-xx(6,K1))
		xv(K1,3)=0.125*(xx(5,K1)+xx(6,K1)+xx(7,K1)+xx(8,K1)-xx(1,K1)-xx(2,K1)-xx(3,K1)-xx(4,K1))
	END DO
!
	detinv = 1/(xv(1,1)*xv(2,2)*xv(3,3) - xv(1,1)*xv(2,3)*xv(3,2)&
	-xv(1,2)*xv(2,1)*xv(3,3)+xv(1,2)*xv(2,3)*xv(3,1)&
	+xv(1,3)*xv(2,1)*xv(3,2)-xv(1,3)*xv(2,2)*xv(3,1))
!
! Calculate the inverse of the matrix xv
    invxv(1,1) = +detinv * (xv(2,2)*xv(3,3) - xv(2,3)*xv(3,2))
    invxv(2,1) = -detinv * (xv(2,1)*xv(3,3) - xv(2,3)*xv(3,1))
    invxv(3,1) = +detinv * (xv(2,1)*xv(3,2) - xv(2,2)*xv(3,1))
    invxv(1,2) = -detinv * (xv(1,2)*xv(3,3) - xv(1,3)*xv(3,2))
    invxv(2,2) = +detinv * (xv(1,1)*xv(3,3) - xv(1,3)*xv(3,1))
    invxv(3,2) = -detinv * (xv(1,1)*xv(3,2) - xv(1,2)*xv(3,1))
    invxv(1,3) = +detinv * (xv(1,2)*xv(2,3) - xv(1,3)*xv(2,2))
    invxv(2,3) = -detinv * (xv(1,1)*xv(2,3) - xv(1,3)*xv(2,1))
    invxv(3,3) = +detinv * (xv(1,1)*xv(2,2) - xv(1,2)*xv(2,1))
!	
	RETURN
END SUBROUTINE CAL_shapefunc8

SUBROUTINE CAL_shapefunc4(xx,invxv)
	IMPLICIT NONE
	DOUBLE PRECISION:: detinv
	DOUBLE PRECISION, DIMENSION(3,3):: xv, invxv
	DOUBLE PRECISION, DIMENSION(4,3):: xx
	INTEGER:: K1
!
!	Three vectors for eta calculation (basis for the shape function)
	DO K1=1,3
		xv(K1,1)=xx(2,K1)-xx(1,K1)
		xv(K1,2)=xx(3,K1)-xx(1,K1)
		xv(K1,3)=xx(4,K1)-xx(1,K1)
	END DO
!
	detinv = 1/(xv(1,1)*xv(2,2)*xv(3,3) - xv(1,1)*xv(2,3)*xv(3,2)&
	-xv(1,2)*xv(2,1)*xv(3,3)+xv(1,2)*xv(2,3)*xv(3,1)&
	+xv(1,3)*xv(2,1)*xv(3,2)-xv(1,3)*xv(2,2)*xv(3,1))
!
! Calculate the inverse of the matrix xv
    invxv(1,1) = +detinv * (xv(2,2)*xv(3,3) - xv(2,3)*xv(3,2))
    invxv(2,1) = -detinv * (xv(2,1)*xv(3,3) - xv(2,3)*xv(3,1))
    invxv(3,1) = +detinv * (xv(2,1)*xv(3,2) - xv(2,2)*xv(3,1))
    invxv(1,2) = -detinv * (xv(1,2)*xv(3,3) - xv(1,3)*xv(3,2))
    invxv(2,2) = +detinv * (xv(1,1)*xv(3,3) - xv(1,3)*xv(3,1))
    invxv(3,2) = -detinv * (xv(1,1)*xv(3,2) - xv(1,2)*xv(3,1))
    invxv(1,3) = +detinv * (xv(1,2)*xv(2,3) - xv(1,3)*xv(2,2))
    invxv(2,3) = -detinv * (xv(1,1)*xv(2,3) - xv(1,3)*xv(2,1))
    invxv(3,3) = +detinv * (xv(1,1)*xv(2,2) - xv(1,2)*xv(2,1))
!	
	RETURN
END SUBROUTINE CAL_shapefunc4
!==================================== ====================================
!
!
!==================================== ====================================
!   Update the rotation matrix P
!==================================== ====================================
SUBROUTINE Update_Crystal_Orientation(dOmega,P,Pnew)
    IMPLICIT NONE
    DOUBLE PRECISION, PARAMETER :: PI=acos(-1.0_16)
    DOUBLE PRECISION :: w12, w13, w23, determinant
	DOUBLE PRECISION, DIMENSION(3) :: dOmega
    DOUBLE PRECISION, DIMENSION(3,3) :: Qr, P, Pnew
    INTEGER :: i, j, k
	!
    w12=dOmega(1)
	w13=dOmega(2)
	w23=dOmega(3)
	determinant=1.0+w12*w12+w13*w13+w23*w23
	!
	Qr(1,1)=(1.0+w23*w23-w12*w12-w13*w13)/determinant
    Qr(1,2)=(2.0*w12-2.0*w13*w23)/determinant
    Qr(1,3)=(2.0*w13+2.0*w12*w23)/determinant
    Qr(2,1)=(-2.0*w12-2.0*w13*w23)/determinant
    Qr(2,2)=(1.0+w13*w13-w12*w12-w23*w23)/determinant
    Qr(2,3)=(2.0*w23-2.0*w12*w13)/determinant
    Qr(3,1)=(-2.0*w13+2.0*w12*w23)/determinant
    Qr(3,2)=(-2.0*w23-2.0*w12*w13)/determinant
    Qr(3,3)=(1.0+w12*w12-w13*w13-w23*w23)/determinant
    !
    Pnew(1,1)=Qr(1,1)*P(1,1)+Qr(1,2)*P(2,1)+Qr(1,3)*P(3,1)
    Pnew(1,2)=Qr(1,1)*P(1,2)+Qr(1,2)*P(2,2)+Qr(1,3)*P(3,2)
    Pnew(1,3)=Qr(1,1)*P(1,3)+Qr(1,2)*P(2,3)+Qr(1,3)*P(3,3)
    Pnew(2,1)=Qr(2,1)*P(1,1)+Qr(2,2)*P(2,1)+Qr(2,3)*P(3,1)
    Pnew(2,2)=Qr(2,1)*P(1,2)+Qr(2,2)*P(2,2)+Qr(2,3)*P(3,2)
    Pnew(2,3)=Qr(2,1)*P(1,3)+Qr(2,2)*P(2,3)+Qr(2,3)*P(3,3)
    Pnew(3,1)=Qr(3,1)*P(1,1)+Qr(3,2)*P(2,1)+Qr(3,3)*P(3,1)
    Pnew(3,2)=Qr(3,1)*P(1,2)+Qr(3,2)*P(2,2)+Qr(3,3)*P(3,2)
    Pnew(3,3)=Qr(3,1)*P(1,3)+Qr(3,2)*P(2,3)+Qr(3,3)*P(3,3)
    !
    RETURN
END SUBROUTINE Update_Crystal_Orientation

!==================================== ====================================
!
! Find cross product of two vector
SUBROUTINE CAL_cross_product(cross, a, b)
	DOUBLE PRECISION, DIMENSION(3) :: cross, a, b
	
	cross(1) = a(2)*b(3) - a(3)*b(2)
	cross(2) = a(3)*b(1) - a(1)*b(3)
	cross(3) = a(1)*b(2) - a(2)*b(1)
	
	RETURN
END SUBROUTINE CAL_cross_product
!==================================== ====================================
!
! Find the volume of the element (in Burger's scale)
SUBROUTINE CAL_element_volume(elem_volume, xx)
	IMPLICIT NONE
	DOUBLE PRECISION:: elem_volume
	DOUBLE PRECISION, DIMENSION(3) :: A, B, C, B_cross_C
	DOUBLE PRECISION, DIMENSION(8,3):: xx, nodal_xx
	INTEGER:: i, j	
	DO i=1,3
		nodal_xx(1,i)=xx(1,i)
		nodal_xx(2,i)=xx(2,i)
		nodal_xx(3,i)=xx(4,i)
		nodal_xx(4,i)=xx(3,i)
		nodal_xx(5,i)=xx(5,i)
		nodal_xx(6,i)=xx(6,i)
		nodal_xx(7,i)=xx(8,i)
		nodal_xx(8,i)=xx(7,i)
	END DO
	! First term of the sum
	DO i=1,3
		A(i)=nodal_xx(8,i)-nodal_xx(1,i)
		B(i)=nodal_xx(2,i)-nodal_xx(1,i)
		C(i)=nodal_xx(4,i)-nodal_xx(6,i)
	END DO
	CALL CAL_cross_product(B_cross_C, B, C)
	elem_volume=abs(A(1)*B_cross_C(1) + A(2)*B_cross_C(2) + A(3)*B_cross_C(3))
	! Second term of the sum
	DO i=1,3
		B(i)=nodal_xx(5,i)-nodal_xx(1,i)
		C(i)=nodal_xx(6,i)-nodal_xx(7,i)
	END DO
	CALL CAL_cross_product(B_cross_C, B, C)
	elem_volume=elem_volume + abs(A(1)*B_cross_C(1) + A(2)*B_cross_C(2) + A(3)*B_cross_C(3))
	! Third term of the sum
	DO i=1,3
		B(i)=nodal_xx(3,i)-nodal_xx(1,i)
		C(i)=nodal_xx(7,i)-nodal_xx(4,i)
	END DO
	CALL CAL_cross_product(B_cross_C, B, C)
	elem_volume=elem_volume + abs(A(1)*B_cross_C(1) + A(2)*B_cross_C(2) + A(3)*B_cross_C(3))	
	
	elem_volume=elem_volume/6.0
	RETURN
END SUBROUTINE CAL_element_volume
!==================================== ====================================
!
! Find projection of a surface node on the surface plane
SUBROUTINE Find_Projection(projection, xx, rn1_xx, rn2_xx)
	IMPLICIT NONE
	DOUBLE PRECISION:: min_distance, i_distance
	DOUBLE PRECISION, DIMENSION(3):: projection, rn1_xx, rn2_xx, node1, node2, node3, node4, i_intersect
	DOUBLE PRECISION, DIMENSION(8,3):: xx
	INTEGER:: i, j
	
	! Surface from element node 1, 2, 3, 4
	DO i=1,3 
		node1(i)=xx(1,i)
		node2(i)=xx(2,i)
		node3(i)=xx(3,i)
		node4(i)=xx(4,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	min_distance = i_distance
	projection(1)= i_intersect(1)
	projection(2)= i_intersect(2)
	projection(3)= i_intersect(3)
	! Surface from element node 1, 4, 8, 5
	DO i=1,3 
		node1(i)=xx(1,i)
		node2(i)=xx(4,i)
		node3(i)=xx(8,i)
		node4(i)=xx(5,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IF (min_distance.GT.i_distance) THEN
		projection(1)= i_intersect(1)
		projection(2)= i_intersect(2)
		projection(3)= i_intersect(3)
		min_distance=i_distance
	END IF
	! Surface from element node 1, 2, 6, 5
	DO i=1,3 
		node1(i)=xx(1,i)
		node2(i)=xx(2,i)
		node3(i)=xx(6,i)
		node4(i)=xx(5,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IF (min_distance.GT.i_distance) THEN
		projection(1)= i_intersect(1)
		projection(2)= i_intersect(2)
		projection(3)= i_intersect(3)
		min_distance=i_distance
	END IF	
	! Surface from element node 3, 4, 8, 7
	DO i=1,3 
		node1(i)=xx(3,i)
		node2(i)=xx(4,i)
		node3(i)=xx(8,i)
		node4(i)=xx(7,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IF (min_distance.GT.i_distance) THEN
		projection(1)= i_intersect(1)
		projection(2)= i_intersect(2)
		projection(3)= i_intersect(3)
		min_distance=i_distance
	END IF	
	! Surface from element node 2, 3, 7, 6
	DO i=1,3 
		node1(i)=xx(2,i)
		node2(i)=xx(3,i)
		node3(i)=xx(7,i)
		node4(i)=xx(6,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IF (min_distance.GT.i_distance) THEN
		projection(1)= i_intersect(1)
		projection(2)= i_intersect(2)
		projection(3)= i_intersect(3)
		min_distance=i_distance
	END IF	
	! Surface from element node 5, 6, 7, 8
	DO i=1,3 
		node1(i)=xx(5,i)
		node2(i)=xx(6,i)
		node3(i)=xx(7,i)
		node4(i)=xx(8,i)
		i_intersect(i)=0.0
	END DO
	i_distance=0.0
	CALL Find_Intersection_Surface(i_intersect, i_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IF (min_distance.GT.i_distance) THEN
		projection(1)= i_intersect(1)
		projection(2)= i_intersect(2)
		projection(3)= i_intersect(3)
		min_distance=i_distance
	END IF		
	
	RETURN
END SUBROUTINE	Find_Projection


!==================================== ====================================
!
! Find intersection of a segment to the surface
SUBROUTINE Find_Intersection_Surface(intersection, min_distance, node1, node2, node3, node4, rn1_xx, rn2_xx)
	IMPLICIT NONE
	DOUBLE PRECISION:: min_distance, i_distance
	DOUBLE PRECISION, DIMENSION(3):: intersection, rn1_xx, rn2_xx, node1, node2, node3, node4, point1, point2, point3, i_intersect
	INTEGER:: i, j
	! Plane from point 1, 2, 3
	DO i=1,3 
		point1(i)=node1(i)
		point2(i)=node2(i)
		point3(i)=node3(i)
		i_intersect(i)=0.0
	END DO	
	i_distance=0.0
	CALL Find_Intersection_Plane(i_intersect, i_distance, point1, point2, point3, rn1_xx, rn2_xx)
	min_distance = i_distance
	intersection(1)= i_intersect(1)
	intersection(2)= i_intersect(2)
	intersection(3)= i_intersect(3)	
	! Plane from point 1, 2, 4
	DO i=1,3 
		point1(i)=node1(i)
		point2(i)=node2(i)
		point3(i)=node4(i)
		i_intersect(i)=0.0
	END DO	
	i_distance=0.0
	CALL Find_Intersection_Plane(i_intersect, i_distance, point1, point2, point3, rn1_xx, rn2_xx)	
	IF (min_distance.GT.i_distance) THEN
		intersection(1)= i_intersect(1)
		intersection(2)= i_intersect(2)
		intersection(3)= i_intersect(3)	
		min_distance=i_distance
	END IF
	! Plane from point 1, 3, 4
	DO i=1,3 
		point1(i)=node1(i)
		point2(i)=node3(i)
		point3(i)=node4(i)
		i_intersect(i)=0.0
	END DO	
	i_distance=0.0
	CALL Find_Intersection_Plane(i_intersect, i_distance, point1, point2, point3, rn1_xx, rn2_xx)	
	IF (min_distance.GT.i_distance) THEN
		intersection(1)= i_intersect(1)
		intersection(2)= i_intersect(2)
		intersection(3)= i_intersect(3)	
		min_distance=i_distance
	END IF	
	! Plane from point 2, 3, 4
	DO i=1,3 
		point1(i)=node2(i)
		point2(i)=node3(i)
		point3(i)=node4(i)
		i_intersect(i)=0.0
	END DO	
	i_distance=0.0
	CALL Find_Intersection_Plane(i_intersect, i_distance, point1, point2, point3, rn1_xx, rn2_xx)	
	IF (min_distance.GT.i_distance) THEN
		intersection(1)= i_intersect(1)
		intersection(2)= i_intersect(2)
		intersection(3)= i_intersect(3)	
		min_distance=i_distance
	END IF	
	
	RETURN
END SUBROUTINE Find_Intersection_Surface

!==================================== ====================================
!
! Find intersection of a segment to a plane
SUBROUTINE Find_Intersection_Plane(intersection, distance, point1, point2, point3, rn1_xx, rn2_xx)
	IMPLICIT NONE
	DOUBLE PRECISION:: distance, normal_length, rn_dot_n, d
	DOUBLE PRECISION, DIMENSION(3):: intersection, rn1_xx, rn2_xx, point1, point2, point3
	DOUBLE PRECISION, DIMENSION(3):: vector_a, vector_b, vector_rn, rn_center, plane_normal
	INTEGER:: LENOUTDIR, KPROCESSNUM
	CHARACTER(LEN=1024) :: foldername, filename_output, filename_intersect
	INTEGER:: i, j
	
	DO i=1,3
		vector_a(i)=point2(i)-point1(i)
		vector_b(i)=point3(i)-point1(i)
		vector_rn(i)=rn2_xx(i)-rn1_xx(i)
		rn_center(i)=0.5*(rn1_xx(i)+rn2_xx(i))
	END DO
	CALL CAL_cross_product(plane_normal, vector_a, vector_b)
	!
	rn_dot_n=vector_rn(1)*plane_normal(1)+vector_rn(2)*plane_normal(2)+vector_rn(3)*plane_normal(3)
	IF (abs(rn_dot_n).GT.0.0) THEN! There is one intersection
		d=(point1(1)-rn1_xx(1))*plane_normal(1)+(point1(2)-rn1_xx(2))*plane_normal(2)+(point1(3)-rn1_xx(3))*plane_normal(3)
		d=d/rn_dot_n
		intersection(1)=rn1_xx(1)+d*vector_rn(1)
		intersection(2)=rn1_xx(2)+d*vector_rn(2)
		intersection(3)=rn1_xx(3)+d*vector_rn(3)
		distance=sqrt((intersection(1)-rn_center(1))*(intersection(1)-rn_center(1))+(intersection(2)-rn_center(2))*(intersection(2)-rn_center(2))+(intersection(3)-rn_center(3))*(intersection(3)-rn_center(3)))
	ELSE ! Segment parallel or coincide with plane
		distance=1.0e9
		intersection(1)=0.0
		intersection(2)=0.0
		intersection(3)=0.0
	END IF
	! (12/15) VGETOUTDIR/VGETRANK removed: Explicit-only utilities -> "undefined symbol vgetoutdir_"
	! kills Abaqus/Standard the first time a segment crosses the surface. The file write below was
	! already commented out, so behaviour is unchanged.
	!CALL VGETOUTDIR(foldername, LENOUTDIR)
	!CALL VGETRANK(KPROCESSNUM)
	!foldername=foldername(1:LENOUTDIR)
	!write (filename_output, "(I4.4)") KPROCESSNUM+1
	!filename_intersect=TRIM(foldername)//"/plane_intersection"//TRIM(filename_output)//".txt"
	!OPEN(17,file=TRIM(filename_intersect),POSITION='append')
	!WRITE(17,"(E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2, E16.8E2)")  rn1_xx(3), rn2_xx(3), distance, intersection(1), intersection(2), intersection(3)
	!CLOSE(17)
	
	RETURN
END SUBROUTINE Find_Intersection_Plane
