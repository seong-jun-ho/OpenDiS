# -*- coding: utf-8 -*-
"""Second step of patch_stress_reader.py (12/07): the Surface_stress file (I8 + 6 x E16.8, 104 chars)
has the same '****' underflow fields.  Make _read_fixed_stress take the field count from the line
length, and use it as the fallback in write_SurfaceStress too.  Files np.loadtxt can read: unchanged.
usage (server): python3 patch_stress_reader2.py <prod_protocol.py>
"""
import sys

p = sys.argv[1]
s = open(p, encoding='utf-8').read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:70])
    s = s.replace(a, b)


rep("""            vals, bad = [float(ln[:8])], []
            for k in range(7):""",
    """            vals, bad = [float(ln[:8])], []
            for k in range((len(ln) - 8) // 16):""")
rep("""            p = self._p('Surface_stress%04d.txt' % (r + 1))
            if not os.path.exists(p):
                continue
            d = np.loadtxt(p, ndmin=2)""",
    """            p = self._p('Surface_stress%04d.txt' % (r + 1))
            if not os.path.exists(p):
                continue
            try:
                d = np.loadtxt(p, ndmin=2)
            except ValueError:
                d = _read_fixed_stress(p, self._say)""")
open(p, 'w', encoding='utf-8').write(s)
print('patched', p)
