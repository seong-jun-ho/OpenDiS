# -*- coding: utf-8 -*-
"""Make VUMAT_DDM_multiple_DDcycle_w3d.for from our production copy.

Port of Shim's patch_w3d.py block (DD_MOOSE_test_cases_2026-12-02,
code/DDM_Linux_v0/VUMAT_DDM_multiple_DDcycle_w3dz.for), taking only the two
mapping changes and leaving out the extras that are off by default there
(slip path quadrature, periodic z images, sub-points along the element):

  1. Cai weight instead of the uniform cylinder.  Each element inside the cut
     (distance to the SEGMENT <= EffSlip) gets the Cai 2006 non-singular
     weight integrated along the segment, core a = EffSlip / DDM_KERNEL_RATIO.
     The segment's slip is normalised by the sum of (weight x volume) over
     ALL elements it selects -- computed from original_coordNodes, the whole
     mesh, not the nblock subset, which is why it works where our
     ..._volnorm.for did not (nblock = 144 partial sums).
  2. 3-D rule at the segment ends: distance to the nearest end point instead
     of excluding every element beyond the end planes (temp_rn_r = 2*EffSlip).

The original file is not touched.  usage:
    python make_w3d_vumat.py <in .for> <out .for>
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
t = open(src, encoding='utf-8', errors='surrogateescape').read()
n0 = t.count('\n')


def sub(old, new, count=1):
    global t
    k = t.count(old)
    if k != count:
        sys.exit('expected %d match(es), found %d for:\n%s' % (count, k, old))
    t = t.replace(old, new)


# ---- declarations, in vucharlength only (anchor is unique to it)
sub("""	DOUBLE PRECISION, DIMENSION(nblock):: element_volume, element_density
	INTEGER, DIMENSION (nblock):: element_within
""", """	DOUBLE PRECISION, DIMENSION(nblock):: element_volume, element_density
	! --- 3-D smooth, slip-conserving variant (Shim patch_w3d.py, ported 2026-12-07) ---
	LOGICAL, SAVE :: sl_init = .FALSE.
	DOUBLE PRECISION, ALLOCATABLE, SAVE :: sl_cen(:,:), sl_vol(:), sl_vsel(:)
	DOUBLE PRECISION, SAVE :: sl_time = -1.d0, ratio_ker = 3.0D0
	DOUBLE PRECISION :: sl_m(3), sl_z, sl_r2, sl_d2, sl_c2, sl_t1, sl_t2, sl_v, sl_xx(8,3), wker, ak_ker
	INTEGER :: sl_e, sl_k, n_ker
	CHARACTER(LEN=64) :: v_ker
	! --- periodic images along z (Shim patch_w3dp.py, generalised to n_im images per side) ---
	DOUBLE PRECISION, SAVE :: per_z = 0.d0
	INTEGER, SAVE :: n_im = 0
	DOUBLE PRECISION :: pz_c0, pz_lo0, pz_hi0
	INTEGER :: sl_im, n_per, n_nim
	CHARACTER(LEN=64) :: v_per, v_nim
	! --- 2-D mode for plane-strain slabs: weight of an infinite straight line, Cai (r^2+a^2)^-3, on the
	!     elements between the segment's end planes (the original inclusion rule); same as Shim's ext=2000 rows ---
	INTEGER, SAVE :: k2d = 0
	INTEGER :: n_k2d
	CHARACTER(LEN=64) :: v_k2d
	INTEGER, DIMENSION (nblock):: element_within
""")

# ---- normalisation: sum of weight x volume of the elements this segment selects
sub("""		IF(temp_omega/=0) THEN
			temp_omega=common_omega/temp_omega
		END IF
""", """		IF(temp_omega/=0) THEN
			temp_omega=common_omega/temp_omega
		END IF
		! --- 3-D smooth, slip-conserving variant: sum of (weight x volume) of the elements this segment selects ---
		IF (.NOT. sl_init) THEN
			CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_RATIO', v_ker, n_ker)
			IF (n_ker.GT.0) READ(v_ker,*) ratio_ker
			CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_PBCZ', v_per, n_per)
			IF (n_per.GT.0) READ(v_per,*) per_z
			IF (per_z.GT.0.d0) THEN
				n_im=CEILING(EffSlip/per_z)
				CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_NIM', v_nim, n_nim)
				IF (n_nim.GT.0) READ(v_nim,*) n_im
			END IF
			WRITE(*,*) 'vucharlength w3d: DDM_KERNEL_PBCZ =', per_z, ' images per side =', n_im
			CALL GET_ENVIRONMENT_VARIABLE('DDM_KERNEL_2D', v_k2d, n_k2d)
			IF (n_k2d.GT.0) READ(v_k2d,*) k2d
			WRITE(*,*) 'vucharlength w3d: DDM_KERNEL_2D =', k2d
			WRITE(*,*) 'vucharlength w3d: DDM_KERNEL_RATIO =', ratio_ker, ' EffSlip =', EffSlip, ' elements =', num_elements
			ALLOCATE(sl_cen(num_elements,3), sl_vol(num_elements), sl_vsel(n_segment_max))
			DO sl_e=1, num_elements
				DO sl_k=1,3
					sl_cen(sl_e,sl_k)=SUM(original_coordNodes(sl_e,1:8,sl_k))/8.d0
				END DO
				sl_xx(:,:)=original_coordNodes(sl_e,:,:)
				CALL CAL_element_volume(sl_v, sl_xx)
				sl_vol(sl_e)=sl_v
			END DO
			sl_vsel(:)=-1.d0
			sl_init=.TRUE.
		END IF
		ak_ker=EffSlip/ratio_ker
		IF (totalTime.NE.sl_time) THEN
			sl_vsel(1:max(n_segment,1))=-1.d0
			sl_time=totalTime
		END IF
		IF (sl_vsel(i_segment).LT.0.d0) THEN
			sl_v=0.d0
			pz_c0=temp_rn_center(3)
			pz_lo0=rn_min(3)
			pz_hi0=rn_max(3)
			DO sl_im=-n_im, n_im
			temp_rn_center(3)=pz_c0+sl_im*per_z
			rn_min(3)=pz_lo0+sl_im*per_z
			rn_max(3)=pz_hi0+sl_im*per_z
			DO sl_e=1, num_elements
				IF (sl_cen(sl_e,1).GT.rn_max(1) .OR. sl_cen(sl_e,1).LT.rn_min(1)) CYCLE
				IF (sl_cen(sl_e,2).GT.rn_max(2) .OR. sl_cen(sl_e,2).LT.rn_min(2)) CYCLE
				IF (sl_cen(sl_e,3).GT.rn_max(3) .OR. sl_cen(sl_e,3).LT.rn_min(3)) CYCLE
				sl_m(1)=sl_cen(sl_e,1)-temp_rn_center(1)
				sl_m(2)=sl_cen(sl_e,2)-temp_rn_center(2)
				sl_m(3)=sl_cen(sl_e,3)-temp_rn_center(3)
				sl_z=sl_m(1)*temp_rn_v(1)+sl_m(2)*temp_rn_v(2)+sl_m(3)*temp_rn_v(3)
				sl_r2=max(sl_m(1)**2+sl_m(2)**2+sl_m(3)**2-sl_z*sl_z, 0.d0)
				IF (k2d.EQ.1) THEN
					IF (abs(sl_z).GT.0.5d0*temp_rn_length .OR. sl_r2.GT.EffSlip*EffSlip) CYCLE
					sl_v=sl_v+sl_vol(sl_e)*ak_ker**6/(sl_r2+ak_ker*ak_ker)**3
					CYCLE
				END IF
				sl_d2=sl_r2+max(abs(sl_z)-0.5d0*temp_rn_length, 0.d0)**2
				IF (sl_d2.GT.EffSlip*EffSlip) CYCLE
				sl_c2=sl_r2+ak_ker*ak_ker
				sl_t1=-0.5d0*temp_rn_length-sl_z
				sl_t2=0.5d0*temp_rn_length-sl_z
				sl_v=sl_v+sl_vol(sl_e)*ak_ker**6/(16.d0*sl_c2**3)*(sl_t2*(8.d0*sl_t2**4+20.d0*sl_t2*sl_t2*sl_c2+15.d0*sl_c2*sl_c2)/(sl_t2*sl_t2+sl_c2)**2.5d0-sl_t1*(8.d0*sl_t1**4+20.d0*sl_t1*sl_t1*sl_c2+15.d0*sl_c2*sl_c2)/(sl_t1*sl_t1+sl_c2)**2.5d0)
			END DO
			END DO   ! images
			temp_rn_center(3)=pz_c0
			rn_min(3)=pz_lo0
			rn_max(3)=pz_hi0
			sl_vsel(i_segment)=sl_v
		END IF
		IF (temp_omega/=0 .AND. sl_vsel(i_segment).GT.0.d0 .AND. temp_rn_length.GT.0) THEN
			temp_omega=temp_omega*sl_vsel(i_segment)/(PI*EffSlip*EffSlip*temp_rn_length)
		END IF
		! --- end of the block ---
""")

# ---- images around the deposit loop (patch_w3dp.py)
sub("""		!! Element loop start
		DO iBlock = 1, nblock
""", """		pz_c0=temp_rn_center(3)
		pz_lo0=rn_min(3)
		pz_hi0=rn_max(3)
		DO sl_im=-n_im, n_im   ! images (patch_w3dp.py)
		temp_rn_center(3)=pz_c0+sl_im*per_z
		rn_min(3)=pz_lo0+sl_im*per_z
		rn_max(3)=pz_hi0+sl_im*per_z
		!! Element loop start
		DO iBlock = 1, nblock
""")
sub("""		END DO
		!!
	END DO
	DO iBlock = 1, nblock
""", """		END DO
		END DO   ! images (patch_w3dp.py)
		temp_rn_center(3)=pz_c0
		rn_min(3)=pz_lo0
		rn_max(3)=pz_hi0
		!!
	END DO
	DO iBlock = 1, nblock
""")

# ---- end caps: distance to the nearest end, not exclusion
sub("""							temp_rn_r=2*EffSlip
""", """							IF (k2d.EQ.1) THEN
								temp_rn_r=2*EffSlip
							ELSE
								temp_rn_r=sqrt(max(temp_rn_m(1)**2+temp_rn_m(2)**2+temp_rn_m(3)**2-temp_rn_z*temp_rn_z, 0.d0)+(abs(temp_rn_z)-0.5d0*temp_rn_length)**2)   ! patch_w3d.py
							END IF
""")

# ---- weight of this element
sub("""			IF (wt_Act_Vol.EQ.1) THEN
				IF(STATEOLD(iblock,14).EQ.0) THEN
""", """			IF (wt_Act_Vol.EQ.1) THEN
				sl_r2=max(temp_rn_m(1)**2+temp_rn_m(2)**2+temp_rn_m(3)**2-temp_rn_z*temp_rn_z, 0.d0)   ! weight of this point (patch_w3d.py)
				sl_c2=sl_r2+ak_ker*ak_ker
				sl_t1=-0.5d0*temp_rn_length-temp_rn_z
				sl_t2=0.5d0*temp_rn_length-temp_rn_z
				wker=ak_ker**6/(16.d0*sl_c2**3)*(sl_t2*(8.d0*sl_t2**4+20.d0*sl_t2*sl_t2*sl_c2+15.d0*sl_c2*sl_c2)/(sl_t2*sl_t2+sl_c2)**2.5d0-sl_t1*(8.d0*sl_t1**4+20.d0*sl_t1*sl_t1*sl_c2+15.d0*sl_c2*sl_c2)/(sl_t1*sl_t1+sl_c2)**2.5d0)
				IF (k2d.EQ.1) wker=ak_ker**6/(sl_r2+ak_ker*ak_ker)**3
				IF(STATEOLD(iblock,14).EQ.0) THEN
""")

for k, tail in ((15, '1'), (16, '2'), (17, '3'), (18, '4'), (19, '5'), (20, '6')):
    sub("STATEOLD(iBlock,%d)=STATEOLD(iBlock,%d)+de_p(i_segment,%s)/temp_omega" % (k, k, tail),
        "STATEOLD(iBlock,%d)=STATEOLD(iBlock,%d)+de_p(i_segment,%s)*wker/temp_omega" % (k, k, tail))
for k, tail in ((27, '1'), (28, '2'), (29, '3')):
    sub("STATEOLD(iBlock,%d)=STATEOLD(iBlock,%d)+dw_p(i_segment,%s)/temp_omega" % (k, k, tail),
        "STATEOLD(iBlock,%d)=STATEOLD(iBlock,%d)+dw_p(i_segment,%s)*wker/temp_omega" % (k, k, tail))

hdr = ("!  VUMAT_DDM_multiple_DDcycle_w3d.for -- generated by make_w3d_vumat.py from\n"
       "!  VUMAT_DDM_multiple_DDcycle.for (Cai weight + 3-D end rule, slip conserved).\n"
       "!  Set DDM_KERNEL_RATIO (EffSlip / core a); Shim's runs use 4.\n"
       "!  DDM_KERNEL_PBCZ = z period (slab thickness), images make the kernel that of a long line.\n"
       "!  DDM_KERNEL_2D = 1: infinite-line weight between the segment end planes (plane-strain slabs, cheap).\n")
open(dst, 'w', encoding='utf-8', errors='surrogateescape', newline='').write(hdr + t)
print('%s -> %s : %d -> %d lines' % (src, dst, n0, (hdr + t).count('\n')))
