# -*- coding: utf-8 -*-
"""Make the precipitate deck of example 05 from example 01's box.inp.

Elements whose centroid has x > X0 (default 0, i.e. half of the -500..500 box) become a shearable precipitate
with the mobility flag on: *User Material E, nu, PROPS(3)=1 (shearable), PROPS(4)=1 (mobility x MobScale).
The rest stay matrix: PROPS(3)=1, PROPS(4)=0.  Same elastic constants on both sides, so the only thing that
differs is the mobility (Kyeongmi Yeon's rule, ppt 2025-02-27 slide 7).

    python3 make_precip_deck.py <in box.inp> <out box.inp> [X0=0]      (12/14/2026, junho)
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
X0 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
s = open(src, encoding='utf-8').read()

nodes = s.split('*Node\n', 1)[1].split('*Element', 1)[0]
X = {}
for ln in nodes.strip().split('\n'):
    p = [float(v) for v in ln.split(',')]
    X[int(p[0])] = p[1:4]
el_block = s.split('*Element, type=C3D8R\n', 1)[1].split('*', 1)[0]
prec, mat = [], []
for ln in el_block.strip().split('\n'):
    p = [int(v) for v in ln.split(',')]
    xc = sum(X[n][0] for n in p[1:]) / len(p[1:])
    (prec if xc > X0 else mat).append(p[0])


def elset(name, ids):
    out = ['*Elset, elset=%s' % name]
    for k in range(0, len(ids), 16):
        out.append(', '.join(str(i) for i in ids[k:k + 16]))
    return '\n'.join(out) + '\n'


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub('*Solid Section, elset=Set-1, material=Material-1\n,\n',
    elset('Set-Matrix', mat) + elset('Set-Precip', prec) +
    '** Section: matrix and shearable precipitate (x > %g b)\n' % X0 +
    '*Solid Section, elset=Set-Matrix, material=Material-1\n,\n'
    '*Solid Section, elset=Set-Precip, material=Material-Precip\n,\n')
i = s.index('*Material, name=Material-1\n')
j = s.index('*CHARACTERISTIC LENGTH', i)
j = s.index('\n', j) + 1
m1 = s[i:j]
assert '79000.0, 0.4150, 1., 0.' in m1, m1
m1 = m1.replace('79000.0, 0.4150, 1., 0.',
                '** E, nu, PROPS(3) shearable (1) / not (0), PROPS(4) mobility x MobScale (1) / as is (0)\n'
                '79000.0, 0.4150, 1., 0.')
m2 = m1.replace('*Material, name=Material-1', '*Material, name=Material-Precip').replace(
    '79000.0, 0.4150, 1., 0.', '79000.0, 0.4150, 1., 1.')
s = s[:i] + m1 + m2 + s[j:]
s = s.replace('*Heading\n', '*Heading\n** example 05: half of the box (element centroid x > %g b) is a shearable precipitate, '
              'PROPS(4) = 1\n' % X0, 1)
open(dst, 'w', encoding='utf-8').write(s)
print('precipitate elements %d, matrix %d -> %s' % (len(prec), len(mat), dst))
