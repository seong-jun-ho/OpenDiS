# -*- coding: utf-8 -*-
"""Write <vumat>_nospin.for: the same VUMAT with the plastic spin (lattice rotation, SDV 27-29) switched off.

The production VUMAT rotates every element's crystal frame P by the plastic spin of the slip it received
(Update_Crystal_Orientation, domega = SDV27-29 * DT) and keeps the stress in that rotated frame.  With 100 b of slip
in one band (Stroh, case 5) the spin is ~0.1 rad and the band's stress picks up terms of order (slip)^2 that linear
dislocation theory -- and Shim's small-strain MOOSE -- do not have (12/08: tail force 30-60 % off).
Linear benchmarks therefore use the _nospin copy together with *Step, nlgeom=NO.  The original file is not touched.

usage: python3 make_nospin_vumat.py <VUMAT .for> [<VUMAT .for> ...]
"""
import sys

OLD = """			domega(3)=STATEOLD(iBlock,29)*DT
		END IF
"""
NEW = """			domega(3)=STATEOLD(iBlock,29)*DT
		END IF
		! (12/08/2026) _nospin copy, made by make_nospin_vumat.py: no lattice rotation from the plastic spin.
		domega(1)=0.0
		domega(2)=0.0
		domega(3)=0.0
"""
for src in sys.argv[1:]:
    s = open(src, encoding='utf-8', errors='surrogateescape').read()
    assert s.count(OLD) == 1, (src, s.count(OLD))
    dst = src[:-4] + '_nospin.for'
    open(dst, 'w', encoding='utf-8', errors='surrogateescape').write(s.replace(OLD, NEW))
    print('wrote', dst)
