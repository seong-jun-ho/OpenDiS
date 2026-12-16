"""Surface nodes of a DDM run after they are projected onto the surface: do their segments get a FE stress,
how fast do they move, and does dt drop because of them.   (12/15/2026, junho)
    python3 surf_check.py <run dir> [first step] [last step]
run.log: the lines before 'step = N, ...' (since the previous one) belong to step N:
    [RN] counts, [PROD] FEMSTRESS counters, [UserStress] Segment (i,j) -> Stress: [6].
output/disnet_N.json: tags, positions, constraints of the nodes (state at the end of step N).
Speed of a node in step N = |x_N - x_{N-1}| / dt_N for nodes present in both.
"""
import json
import os
import re
import sys

import numpy as np

run = sys.argv[1]
s0 = int(sys.argv[2]) if len(sys.argv) > 2 else 0
s1 = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9

pat_step = re.compile(r'^step = (\d+), nodes = (\d+), dt = ([-\d.eE+]+), time = ([-\d.eE+]+), elapsed = ([-\d.eE+]+)')
pat_rn = re.compile(r'^\[RN\] (\d+) nodes: (\d+) left the body, (\d+) pinned by the FEM, (\d+) projected onto the surface, (\d+) unpinned')
pat_fs = re.compile(r'FEMSTRESS: (\d+) segments, (\d+) written, (\d+) not placed by the VUMAT \((\d+) since the start\), (\d+) placed but the element had no stress')
pat_us = re.compile(r'^\[UserStress\] Segment \((\d+),\s*(\d+)\) \S+ Stress: \[([^\]]*)\]')

steps = {}
cur = {'rn': None, 'fs': None, 'us': {}}
buf = None
for ln in open(os.path.join(run, 'run.log'), errors='replace'):
    if buf is not None:                       # numpy wraps the 6 stresses over two lines
        buf += ' ' + ln.strip()
        if ']' not in ln:
            continue
        ln, buf = buf, None
    elif ln.startswith('[UserStress] Segment') and ']' not in ln.split('Stress:')[-1]:
        buf = ln.rstrip('\n')
        continue
    m = pat_step.match(ln)
    if m:
        n = int(m.group(1))
        cur.update(nodes=int(m.group(2)), dt=float(m.group(3)), elapsed=float(m.group(5)))
        steps[n] = cur
        cur = {'rn': None, 'fs': None, 'us': {}}
        continue
    m = pat_rn.match(ln)
    if m:
        cur['rn'] = tuple(int(v) for v in m.groups())
        continue
    m = pat_fs.search(ln)
    if m:
        cur['fs'] = tuple(int(v) for v in m.groups())
        continue
    m = pat_us.match(ln)
    if m:
        cur['us'][(int(m.group(1)), int(m.group(2)))] = np.array([float(v) for v in m.group(3).split()])


def disnet(n):
    f = os.path.join(run, 'output', 'disnet_%d.json' % n)
    if not os.path.exists(f):
        return None
    d = json.load(open(f))
    nd = d['nodes']
    tags = [tuple(t) for t in nd['tags']]
    return {'tag': tags, 'x': np.array(nd['positions'], float), 'c': np.array(nd['constraints'], int),
            'seg': [tuple(s) for s in d['segs']['nodeids']]}


def vm(s):
    xx, yy, zz, a, b, c = s
    return np.sqrt(0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (a * a + b * b + c * c))


ks = sorted(k for k in steps if s0 <= k <= s1)
first = [k for k in sorted(steps) if steps[k]['rn'] and (steps[k]['rn'][3] or steps[k]['rn'][1])]
print('%s: steps %d..%d in the log; first step with a node projected/left: %s'
      % (os.path.basename(run.rstrip('/')), min(steps), max(steps), first[0] if first else 'none'))
print('step  nodes surf  proj left | dt        wall/step | v_bulk med/max   v_surf med/max (b/s) | '
      'FE stress: surf segs (zero) med vM  | bulk segs (zero) med vM | FEMSTRESS written/not placed/no stress')
prev = None
prevk = None
for k in ks:
    st = steps[k]
    net = disnet(k)
    wall = st['elapsed'] - steps[k - 1]['elapsed'] if (k - 1) in steps else float('nan')
    rn = st['rn'] or (0, 0, 0, 0, 0)
    fs = st['fs'] or (0, 0, 0, 0, 0)
    line = '%4d %5d' % (k, st['nodes'])
    vb = vs = (np.nan, np.nan)
    nsurf = 0
    sv = bv = (0, 0, np.nan)
    if net is not None:
        surf = set(i for i, c in enumerate(net['c']) if c == 6)
        nsurf = len(surf)
        if prev is not None and prevk == k - 1:
            pos = {t: x for t, x in zip(prev['tag'], prev['x'])}
            sp_b, sp_s = [], []
            for i, (t, x) in enumerate(zip(net['tag'], net['x'])):
                if t in pos and net['c'][i] != 7:
                    v = np.linalg.norm(x - pos[t]) / st['dt']
                    (sp_s if i in surf else sp_b).append(v)
            if sp_b:
                vb = (np.median(sp_b), np.max(sp_b))
            if sp_s:
                vs = (np.median(sp_s), np.max(sp_s))
        # UserStress keys: node positions in the list (as segs nodeids) or the tag indices -- take the one
        # that matches more of the network's segments
        segset = set(tuple(sorted(s)) for s in net['seg'])
        by_tag = {t[1]: i for i, t in enumerate(net['tag'])}
        keys = list(st['us'])
        hit_list = sum(tuple(sorted(k_)) in segset for k_ in keys)
        hit_tag = sum(a in by_tag and b in by_tag and tuple(sorted((by_tag[a], by_tag[b]))) in segset for a, b in keys)
        idx = by_tag if hit_tag > hit_list else {i: i for i in range(len(net['tag']))}
        s_s, s_b, z_s, z_b = [], [], 0, 0
        for (a, b), s in st['us'].items():
            if a not in idx or b not in idx:
                continue
            on = idx[a] in surf or idx[b] in surf
            v = vm(s) / 1e6           # Pa -> MPa
            if on:
                s_s.append(v)
                z_s += v == 0
            else:
                s_b.append(v)
                z_b += v == 0
        sv = (len(s_s), z_s, np.median(s_s) if s_s else np.nan)
        bv = (len(s_b), z_b, np.median(s_b) if s_b else np.nan)
    print('%s %4d %4d %4d | %.3e %7.1f s | %.2e/%.2e  %.2e/%.2e | %3d (%2d) %8.2f | %3d (%2d) %8.2f | %d/%d/%d'
          % (line, nsurf, rn[3], rn[1], st['dt'], wall, vb[0], vb[1], vs[0], vs[1],
             sv[0], sv[1], sv[2], bv[0], bv[1], bv[2], fs[1], fs[2], fs[4]))
    prev, prevk = net, k
