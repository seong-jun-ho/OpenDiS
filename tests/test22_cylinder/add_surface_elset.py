# -*- coding: utf-8 -*-
"""Add the surface element set the MATLAB driver looks for.

import_elements_nodes.m searches the deck for 'elset=Set-SurfaceEl' and
fails on an empty match, so a deck without it cannot be run by the
production driver at all.  Every production deck carries one; the cube
deck built for OpenDiS did not, because nothing on that side reads it.

Which elements are on the surface is already decided -- gen_prod_inputs.py
writes flag 6 for them in surface_elements.txt, by the free-face test --
so this takes that list rather than deciding again.

    python add_surface_elset.py <deck.inp> <surface_elements.txt> <out.inp>

    (11/18/2026, junho)
"""
import io
import sys

deck, surf, out = sys.argv[1], sys.argv[2], sys.argv[3]

ids = []
for line in io.open(surf, encoding='utf-8'):
    p = line.split()
    if len(p) >= 2 and int(p[1]) >= 1:
        ids.append(int(p[0]))
if not ids:
    sys.exit('no surface elements in %s' % surf)

s = io.open(deck, encoding='utf-8', errors='surrogateescape').read()
if 'elset=Set-SurfaceEl' in s:
    sys.exit('the deck already has Set-SurfaceEl')

# Put it with the other assembly-level sets, just before *End Assembly
ANCHOR = '*End Assembly'
assert s.count(ANCHOR) == 1, s.count(ANCHOR)

rows = []
for i in range(0, len(ids), 16):
    rows.append(', '.join('%d' % v for v in ids[i:i + 16]))
block = ('*Elset, elset=Set-SurfaceEl, instance=Part-1-1\n'
         + '\n'.join(rows) + '\n')

s = s.replace(ANCHOR, block + ANCHOR)
io.open(out, 'w', encoding='utf-8', errors='surrogateescape').write(s)
print('wrote %s' % out)
print('  Set-SurfaceEl: %d elements (of the deck), from %s'
      % (len(ids), surf))
