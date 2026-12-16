# -*- coding: utf-8 -*-
"""응력-변형률 곡선과 전위 밀도 그리기.

    python3 plot_ss.py <run dir> <tension|compression|shear>

읽는 것: <run dir>/ss.csv (extract_ss.py), <run dir>/output/stress_strain_dens.dat (드라이버가 쓰는 밀도)
쓰는 것: <run dir>/ss.png, 화면에 탄성 기울기와 마지막 값
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

run, mode = sys.argv[1], sys.argv[2]
d = np.genfromtxt(os.path.join(run, 'ss.csv'), delimiter=',', names=True)
e, s = d['strain'], d['stress_MPa']
if mode == 'compression':          # draw the magnitudes; the axis labels say so
    e, s = -e, -s
lab_e, lab_s = {'tension': (r'$\varepsilon_{yy}$ (%)', r'$\sigma_{yy}$ (MPa)'),
                'compression': (r'$-\varepsilon_{yy}$ (%)', r'$-\sigma_{yy}$ (MPa)'),
                'shear': (r'$\gamma_{xy}$ (%)', r'$\tau_{xy}$ (MPa)')}[mode]
m = (e > 0) & (e < 0.4 * e.max())
slope = np.polyfit(e[m], s[m], 1)[0] if m.sum() > 2 else np.nan
print('%s: %d points, initial slope %.0f MPa (%s), last strain %.3f %%, last stress %.1f MPa'
      % (run, len(e), slope, 'mu' if mode == 'shear' else 'E', 100 * e[-1], s[-1]))

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(100 * e, s, '-', color='k', lw=1.5)
ax[0].set_xlabel(lab_e); ax[0].set_ylabel(lab_s); ax[0].grid(alpha=0.3)
f = os.path.join(run, 'output', 'stress_strain_dens.dat')
if os.path.exists(f):
    r = np.loadtxt(f, ndmin=2)
    ax[1].plot(r[:, 0], r[:, 3], '-', color='k', lw=1.5)
    ax[1].set_xlabel('DD cycle'); ax[1].set_ylabel(r'dislocation density (m$^{-2}$)'); ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(run, 'ss.png'), dpi=130)
print('wrote', os.path.join(run, 'ss.png'))
