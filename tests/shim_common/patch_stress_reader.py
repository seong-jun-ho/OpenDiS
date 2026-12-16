# -*- coding: utf-8 -*-
"""prod_protocol.read_element_stress: fall back to a fixed-width read when np.loadtxt fails.

VUMAT writes Output_stress as I8 + 7 x E16.8 (120 characters).  Far from the dislocations,
before the waves arrive, ABAQUS/Explicit stresses underflow to ~1e-90 .. 1e-100 and a
three-digit exponent does not fit E16.8: the field comes out as '****************' (seen in
the R = 16000 b Stroh deck, 12/07, both runs died at step 2).  Only on loadtxt failure:
parse fixed width, a '*' field becomes 0 if every readable field of that row is below 1e-30
(underflow), otherwise raise.  Behaviour on files loadtxt can read is unchanged.
usage (server): python3 patch_stress_reader.py <prod_protocol.py>
"""
import sys

p = sys.argv[1]
s = open(p, encoding='utf-8').read()
old = """            found.append(os.path.basename(p))
            d = np.loadtxt(p, ndmin=2)
            if d.size:
                nel = len(self._elem_ids)"""
new = """            found.append(os.path.basename(p))
            try:
                d = np.loadtxt(p, ndmin=2)
            except ValueError:
                d = _read_fixed_stress(p, self._say)
            if d.size:
                nel = len(self._elem_ids)"""
assert s.count(old) == 1, s.count(old)
s = s.replace(old, new)
helper = '''

def _read_fixed_stress(path, say=print):
    """Fixed-width read of Output_stress (I8 + 7 x E16.8), for rows np.loadtxt rejects.
    A field of asterisks (exponent below -99 does not fit E16.8) becomes 0 when the rest of the
    row is underflow (< 1e-30); anything else raises.  patch_stress_reader.py, 12/07."""
    rows, nfix = [], 0
    with open(path) as f:
        for ln in f:
            ln = ln.rstrip('\\n')
            if not ln.strip():
                continue
            vals, bad = [float(ln[:8])], []
            for k in range(7):
                fld = ln[8 + 16 * k:24 + 16 * k]
                if '*' in fld:
                    bad.append(k)
                    vals.append(0.0)
                else:
                    vals.append(float(fld))
            if bad:
                if max(abs(v) for v in vals[1:]) > 1e-30:
                    raise ValueError('unreadable stress field in %s: %s' % (path, ln))
                nfix += 1
            rows.append(vals)
    say('element stress: %s needed the fixed-width read, %d rows with underflow fields set to 0'
        % (path, nfix))
    return np.array(rows, ndmin=2)
'''
s = s.rstrip('\n') + '\n' + helper
open(p, 'w', encoding='utf-8').write(s)
print('patched', p)
