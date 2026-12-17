# -*- coding: utf-8 -*-
"""Turn an Abaqus/Explicit DDM deck into the Abaqus/Standard one for UMAT_DDM_standard.for.

    python3 make_standard_deck.py <explicit .inp> <standard .inp> <handshake period dt> [K=10] [total=1.0]

The step becomes *Static, DIRECT with K equal increments per handshake period (dt/K each), nlgeom=NO;
the Explicit-only cards go (*Dynamic, *Bulk Viscosity, *Fixed Mass Scaling, *CHARACTERISTIC LENGTH,
*Restart); field and history output every K increments (once per handshake); C3D8R with a user
material needs an hourglass stiffness in Standard, set to the shear modulus E / 2(1+nu) of the
*User Material.  (12/14/2026, junho)
(12/15/2026) A *Boundary with an amplitude is kept: its *Amplitude, definition=USER is the UAMP of
UMAT_DDM_standard.for (FEM_Du per window), so the loaded examples run as they are.
"""
import os
import re
import sys

src, dst, dt = sys.argv[1], sys.argv[2], float(sys.argv[3])
K = int(sys.argv[4]) if len(sys.argv) > 4 else 10
total = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
lines = open(src, encoding='utf-8').read().split('\n')

# (12/15) comment lines (** ...) may sit between the card and its data line (example 04)
m = re.search(r'\*User Material, constants=\d+\s*\n(?:\s*\*\*[^\n]*\n)*\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)', '\n'.join(lines))
E, nu = float(m.group(1)), float(m.group(2))
G = E / (2.0 * (1.0 + nu))
# (12/17/2026) DDM_HOURGLASS: the hourglass stiffness as a fraction of G, default 1 as before (0.005 = Abaqus's own
# default for built-in materials).  Being checked: element stresses depend on it, the mean stress does not.
HG = G * float(os.environ.get('DDM_HOURGLASS', '1'))

out, i, n = [], 0, len(lines)
while i < n:
    ln = lines[i]
    low = ln.lower().replace(' ', '')
    if low.startswith('*step,'):
        out.append(re.sub(r'nlgeom=\w+', 'nlgeom=NO', ln, flags=re.I) + ', inc=10000000')
    elif low.startswith('*dynamic'):
        out.append('*Static, direct')
        out.append('%.8e, %.8e' % (dt / K, total))
        i += 1                                   # skip the Explicit time line
    elif low.startswith('*bulkviscosity'):
        i += 1                                   # and its data line
    elif low.startswith('*fixedmassscaling') or low.startswith('*characteristiclength') or low.startswith('*restart'):
        pass
    elif low.startswith('*output,field') or low.startswith('*output,history'):
        out.append(re.sub(r',\s*(time interval|number interval|frequency)=[^,]*', '', ln, flags=re.I)
                   + ', frequency=%d' % K)
    else:
        out.append(ln)
        if low.startswith('*solidsection'):
            out.append(lines[i + 1])             # its data line
            out.append('*Hourglass Stiffness')
            out.append('%.6e,' % HG)
            i += 1
    i += 1
text = '\n'.join(out)
text = text.replace('*Heading\n', '*Heading\n** Abaqus/Standard version for UMAT_DDM_standard.for (make_standard_deck.py): '
                    '*Static, %d increments per handshake of %.3e\n' % (K, dt), 1)
open(dst, 'w', encoding='utf-8').write(text)
print('wrote %s: *Static dt %.3e (K=%d per %.3e), hourglass stiffness %.4g = %g G' % (dst, dt / K, K, dt, HG, HG / G))
