# -*- coding: utf-8 -*-
"""Abaqus/Standard deck (make_standard_deck.py output) -> MOOSE mesh + deck for ddm_std_moose.   (12/23/2026)

    python3 make_moose_deck.py <box.inp> <out_dir> [<template.i>]      (run_moose.py calls make_moose_deck())

Writes in <out_dir>:
    mesh.inp       the part's *Node / *Element (as C3D8) and every node set a *Boundary names, under lower-case names
                   (what 규장 선배's fe_moose/cases/case_tools.write_mesh_inp writes; FileMeshGenerator reads it)
    moose_deck.i   deck_template.i (= 규장 선배's fe_moose/inputs/cube_ddm_persist.i) with [Mesh] -> FileMeshGenerator mesh.inp,
                   [BCs] -> the deck's *Boundary, the elastic constants of *User Material (E, nu = first two),
                   hg_modulus = lambda + 2 mu.  One-point integration + HourglassStiffnessHex8 kept (C3D8R).
    props.txt      the *User Material constants on one line (DDM_PROPS of ddm_std_moose)
    props_elem.txt (12/24/2026) only when the part has materials with different constants (example 05: matrix and
                   precipitate): one row per element label, its material's constants (DDM_PROPS_FILE of ddm_std_moose).
                   Their E and nu must agree (MOOSE gets one elastic material); the rest (PROPS(3), PROPS(4), ...) may
                   differ.  Materials come from the part's *Solid Section (elset -> material) and *Elset.
*Boundary handled: XSYMM / YSYMM / ZSYMM / ENCASTRE / PINNED, and "set, d1, d2, value" with or without
amplitude= (with an amplitude the value must be 1: the face displacement is the UMAT's UAMP amplitude, handed to
MOOSE by DdmExchangeLoad).  Anything else is refused (ValueError).
Returned: dict with props (strings), E, nu, dtime (the *Static initial increment), nodes, elements,
nstatev (largest *Depvar), props_file (path of props_elem.txt or None).
"""
import os
import re
import sys


def blocks(lines):
    """(keyword line, [data lines]) in order; comments dropped"""
    out = []
    for ln in lines:
        s = ln.strip()
        if not s or s.startswith('**'):
            continue
        if s.startswith('*'):
            out.append([s, []])
        elif out:
            out[-1][1].append(s)
    return out


def opt(kw, name):
    m = re.search(r',\s*%s\s*=\s*([^,\s]+)' % name, kw, re.I)
    return m.group(1) if m else None


def nums(rows):
    v = []
    for r in rows:
        v += [x for x in r.replace(',', ' ').split() if x]
    return v


def make_moose_deck(inp, out, tpl=None):
    tpl = tpl or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'deck_template.i')
    B = blocks(open(inp, encoding='utf-8', errors='replace').read().splitlines())
    nodes, elems, nsets, bcs, props, dtime = {}, [], {}, [], None, None
    elsets, sections, mat_props, mat_nsv, mat = {}, [], {}, {}, None
    in_part = False
    for kw, rows in B:
        k = kw.lower()
        if k.startswith('*part'):
            in_part = True
        elif k.startswith('*end part'):
            in_part = False
        elif k.startswith('*node') and not k.startswith('*node output') and in_part:
            for r in rows:
                v = r.split(',')
                nodes[int(v[0])] = tuple(float(x) for x in v[1:4])
        elif k.startswith('*element') and not k.startswith('*element output') and in_part:
            t = (opt(kw, 'type') or '').upper()
            if t not in ('C3D8R', 'C3D8'):
                raise ValueError('element type %s: only C3D8R / C3D8' % t)
            v = [int(x) for x in nums(rows)]
            if len(v) % 9:
                raise ValueError('element block is not 9 numbers per element')
            elems += [v[i:i + 9] for i in range(0, len(v), 9)]
        elif k.startswith('*elset') and in_part:
            v = [int(x) for x in nums(rows)]
            if 'generate' in k:
                ids = []
                for i in range(0, len(v), 3):
                    ids += list(range(v[i], v[i + 1] + 1, v[i + 2]))
                v = ids
            elsets[opt(kw, 'elset')] = v
        elif k.startswith('*solid section') and in_part:
            sections.append((opt(kw, 'elset'), opt(kw, 'material')))
        elif k.startswith('*material'):
            mat = opt(kw, 'name')
        elif k.startswith('*depvar'):
            mat_nsv[mat] = int(float(nums(rows)[0]))
        elif k.startswith('*nset'):
            name = opt(kw, 'nset')
            v = [int(x) for x in nums(rows)]
            if 'generate' in k:
                ids = []
                for i in range(0, len(v), 3):
                    ids += list(range(v[i], v[i + 1] + 1, v[i + 2]))
                v = ids
            nsets[name] = v
        elif k.startswith('*boundary'):
            amp = opt(kw, 'amplitude')
            for r in rows:
                v = [x.strip() for x in r.split(',') if x.strip()]
                bcs.append((v, amp))
        elif k.startswith('*user material'):
            mat_props[mat] = nums(rows)
            if props is None:
                props = mat_props[mat]
        elif k.startswith('*static'):
            dtime = float(rows[0].split(',')[0])
    if not nodes or not elems or props is None or dtime is None:
        raise ValueError('no nodes, elements, *User Material or *Static in %s (an Abaqus/Standard deck is needed)' % inp)
    E, nu = float(props[0]), float(props[1])
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))

    # ---- materials of the elements (12/24)
    labels = sorted(e[0] for e in elems)
    if labels != list(range(1, len(elems) + 1)):
        raise ValueError('element labels are not 1..%d (the UMAT numbers elements by label)' % len(elems))
    mat_of = {}
    for es, m in sections:
        if es not in elsets or m not in mat_props:
            raise ValueError('*Solid Section elset=%s material=%s: no such elset or user material' % (es, m))
        for i in elsets[es]:
            mat_of[i] = m
    used_mats = sorted(set(mat_of.values())) or sorted(mat_props)
    for m in used_mats:
        pm = mat_props[m]
        if len(pm) != len(props) or abs(float(pm[0]) - E) > 0 or abs(float(pm[1]) - nu) > 0:
            raise ValueError('material %s: constants %s; MOOSE needs one E, nu (%g, %g) and as many constants for all'
                             % (m, ' '.join(pm), E, nu))
    nstatev = max([mat_nsv.get(m, 0) for m in used_mats] + [0]) or None
    props_file = None
    if len(set(tuple(mat_props[m]) for m in used_mats)) > 1:
        missing = [i for i in labels if i not in mat_of]
        if missing:
            raise ValueError('%d elements (first %d) have no *Solid Section' % (len(missing), missing[0]))
        props_file = os.path.join(out, 'props_elem.txt')

    # ---- BCs
    used, txt = {}, []
    comp = {1: 'disp_x', 2: 'disp_y', 3: 'disp_z'}
    for v, amp in bcs:
        s = v[0]
        if s not in nsets:
            raise ValueError('*Boundary on %s: not a node set of the deck' % s)
        nm = re.sub(r'[^a-z0-9]', '', s.lower())
        used[nm] = nsets[s]
        if len(v) == 2:
            t = v[1].upper()
            dofs = {'XSYMM': [1], 'YSYMM': [2], 'ZSYMM': [3], 'ENCASTRE': [1, 2, 3], 'PINNED': [1, 2, 3]}.get(t)
            if dofs is None:
                raise ValueError('*Boundary type %s not handled' % t)
            val = 0.0
        else:
            d1 = int(v[1]); d2 = int(v[2]) if len(v) > 2 else d1
            dofs = [d for d in range(d1, d2 + 1) if d <= 3]
            val = float(v[3]) if len(v) > 3 else 0.0
        for d in dofs:
            bname = '%s_%s' % (nm, comp[d][-1])
            if amp:
                if abs(val - 1.0) > 0:
                    raise ValueError('*Boundary with amplitude and value %g: only 1 is handled' % val)
                txt.append('  [%s]\n    # %s, amplitude %s (UAMP via DdmExchangeLoad)\n    type = FunctionDirichletBC\n'
                           '    variable = %s\n    boundary = %s\n    function = top_load\n  []' % (bname, s, amp, comp[d], nm))
            else:
                txt.append('  [%s]\n    # %s\n    type = DirichletBC\n    variable = %s\n    boundary = %s\n'
                           '    value = %r\n  []' % (bname, s, comp[d], nm, val))

    # ---- mesh.inp
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'mesh.inp'), 'w', newline='\n', encoding='utf-8') as f:
        f.write('*Heading\n** generated by eig_fem_dis/moose/make_moose_deck.py from %s\n*Node\n' % os.path.abspath(inp))
        for i in sorted(nodes):
            f.write('%d, %.10g, %.10g, %.10g\n' % ((i,) + nodes[i]))
        f.write('*Element, type=C3D8, elset=ALL\n')
        for e in elems:
            f.write(', '.join(str(x) for x in e) + '\n')
        for nm, ids in used.items():
            f.write('*Nset, nset=%s\n' % nm)
            for k in range(0, len(ids), 12):
                f.write(', '.join(str(x) for x in ids[k:k + 12]) + '\n')
        f.write('*End\n')

    # ---- moose_deck.i from the template
    t = open(tpl, encoding='utf-8').read()
    t = ('# GENERATED by eig_fem_dis/moose/make_moose_deck.py from %s and %s\n' % (os.path.abspath(inp), os.path.abspath(tpl))) + t
    mesh_blk = '\n[Mesh]\n  [file]\n    type = FileMeshGenerator\n    file = %s\n  []\n[]\n' % os.path.abspath(os.path.join(out, 'mesh.inp'))
    bc_blk = '\n[BCs]\n' + '\n'.join(txt) + '\n[]\n'
    t, n1 = re.subn(r'(?s)\n\[Mesh\]\n.*?\n\[\]\n', lambda m: mesh_blk, t, count=1)
    t, n2 = re.subn(r'(?s)\n\[BCs\]\n.*?\n\[\]\n', lambda m: bc_blk, t, count=1)
    t, n3 = re.subn(r'youngs_modulus = \S+', 'youngs_modulus = %r' % E, t, count=1)
    t, n4 = re.subn(r'poissons_ratio = \S+', 'poissons_ratio = %r' % nu, t, count=1)
    t, n5 = re.subn(r'(?m)^hg_modulus = .*$', 'hg_modulus = %r      # lambda + 2 mu' % (lam + 2 * mu), t, count=1)
    if (n1, n2, n3, n4, n5) != (1, 1, 1, 1, 1):
        raise ValueError('template %s: replacements %s' % (tpl, (n1, n2, n3, n4, n5)))
    open(os.path.join(out, 'moose_deck.i'), 'w', newline='\n', encoding='utf-8').write(t)
    open(os.path.join(out, 'props.txt'), 'w', newline='\n').write(' '.join(props) + '\n')
    if props_file:
        with open(props_file, 'w', newline='\n') as f:
            for i in labels:
                f.write(' '.join(mat_props[mat_of[i]]) + '\n')
    print('make_moose_deck: %d nodes, %d elements, %d node sets, %d BCs; E %g nu %g (lambda+2mu %g); props %s; increment %g'
          % (len(nodes), len(elems), len(used), len(txt), E, nu, lam + 2 * mu, ' '.join(props), dtime))
    if props_file:
        print('make_moose_deck: %d materials (%s) -> %s' % (len(used_mats), ', '.join(
            '%s: %s, %d elements' % (m, ' '.join(mat_props[m]), sum(1 for i in labels if mat_of[i] == m)) for m in used_mats),
            props_file))
    return dict(props=props, E=E, nu=nu, dtime=dtime, nodes=len(nodes), elements=len(elems), nstatev=nstatev,
                props_file=props_file)


if __name__ == '__main__':
    make_moose_deck(*sys.argv[1:4])
