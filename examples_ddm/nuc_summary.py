# -*- coding: utf-8 -*-
"""예제 06 요약: run.log 에서 사이클마다 핵생성 판정값과 실제 핵생성을 뽑습니다.

    python3 nuc_summary.py <run dir>

쓰는 것: <run dir>/nuc_history.csv
    cycle, max_RSS_GPa (SCF 곱한 값), totalR (그 사이클 기대 발화 수), fired (0/1)
화면: 처음 totalR 이 0.01, 1 을 넘은 사이클, 핵생성된 루프 목록(사이클, 중심, 슬립계)
"""
import os
import re
import sys

run = sys.argv[1] if len(sys.argv) > 1 else '.'
log = os.path.join(run, 'run.log')

cyc = 0
rows = {}          # cycle -> [maxRSS, totalR, fired]
loops = []         # (cycle, centre, slip_id, RSS)
slip = rss = None
re_tot = re.compile(r'\[NUC\] totals: totalR=([-+0-9.eE]+), maxP=[-+0-9.eE]+, max\|RSS\|=([-+0-9.eE]+) Pa')
re_ins = re.compile(r'Nucleation loop inserted! center=\[([^\]]*)\]')
re_sl = re.compile(r'\[NUC\] site \d+: slip_id=(\d+)')
re_rs = re.compile(r'\[NUC\] RSSmax=([-+0-9.eE]+) Pa')

with open(log, errors='replace') as f:
    for line in f:
        if line.startswith('------step_begin'):
            cyc += 1
            continue
        m = re_tot.search(line)
        if m:
            rows[cyc] = [float(m.group(2)) / 1e9, float(m.group(1)), 0]
            continue
        m = re_sl.search(line)
        if m:
            slip = int(m.group(1))
            continue
        m = re_rs.search(line)
        if m:
            rss = float(m.group(1)) / 1e9
            continue
        m = re_ins.search(line)
        if m:
            c = ' '.join('%.0f' % float(v) for v in m.group(1).split())
            loops.append((cyc, c, slip, rss))
            if cyc in rows:
                rows[cyc][2] += 1

out = os.path.join(run, 'nuc_history.csv')
with open(out, 'w') as f:
    f.write('cycle,max_RSS_GPa,totalR,fired\n')
    for k in sorted(rows):
        f.write('%d,%.4f,%.4e,%d\n' % (k, *rows[k]))

print('%s: %d cycles read, judged on %d of them -> %s' % (run, cyc, len(rows), out))
if rows:
    last = max(rows)
    print('  last judged cycle %d: max|RSS|*SCF = %.2f GPa, totalR = %.3e'
          % (last, rows[last][0], rows[last][1]))
for thr in (0.01, 1.0):
    hit = [k for k in sorted(rows) if rows[k][1] >= thr]
    if hit:
        print('  totalR >= %g first at cycle %d (max|RSS|*SCF = %.2f GPa)'
              % (thr, hit[0], rows[hit[0]][0]))
    else:
        print('  totalR never reached %g' % thr)
print('  loops nucleated: %d' % len(loops))
for c, cen, s, r in loops:
    print('    cycle %4d  centre (%s) b  slip system %s  RSS %s GPa'
          % (c, cen, s, '%.2f' % r if r is not None else '?'))
