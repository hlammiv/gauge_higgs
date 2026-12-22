#!/usr/bin/env python3
"""beta_c vs 1/kappa: U(1)->Z_q against exact values, SU(2)->2T against pure 2T from the same locator. Reads summary files only."""
import re, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK, MUTE, GRID, S = '#191919', '#666666', '#e1e0d9', ['#257de0', '#f47230', '#00b894']
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': MUTE, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE})
fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.3), constrained_layout=True)
def cubic(k, y, s):
    A = np.vander(1/k, 4, increasing=True)/s[:, None]; return np.linalg.lstsq(A, y/s, rcond=None)[0]
x = np.linspace(0, .52, 200); ex = {2: .5*np.log(1+2**.5), 3: 2/3*np.log(1+3**.5), 4: np.log(1+2**.5)}
for i, q in enumerate((2, 3, 4)):
    p = np.array([list(map(float, m)) for m in re.findall(rf'L=12 q={q} k=([\d.]+).*-> ([\d.]+)\(([\d.]+)\)', open('stage2/summary.txt').read())]); p = p[p[:, 0] >= 2]
    k, y, s = p[:, 0], p[:, 1], np.maximum(p[:, 2], 5e-5); c = cubic(k, y, s)
    a.plot(x, np.polyval(c[::-1], x), color=S[i], lw=2); a.plot(1/k, y, 'o', color=S[i], ms=7, mec='white', mew=1.2)
    a.plot(0, ex[q], 'D', color='white', mec=INK, ms=8, mew=1.5, zorder=5, clip_on=False); a.text(.5, np.polyval(c[::-1], .5)+.018, f'q = {q}', ha='center', va='bottom')
a.set(xlim=(0, .56), ylim=(.38, 1), xlabel='1/κ', ylabel=r'$\beta_c$', title='U(1) + charge-q Higgs → $Z_q$'); a.text(.02, .955, '◇ exact $Z_q$ value', color=INK)
p = np.array([list(map(float, m)) for m in re.findall(r'L=12 k=([\d.]+).*-> ([\d.]+)\(([\d.]+)\)', open('stage3c/summary.txt').read())])
k, y, s = p.T; c = cubic(k, y, s); xx = np.linspace(0, .26, 200)
b.plot(xx, np.polyval(c[::-1], xx), color=S[0], lw=2); m = k >= 4; b.errorbar(1/k[m], y[m], s[m], fmt='o', color=S[0], ms=7, mec='white', mew=1.2)
r = re.search(r'L=12 k=1e\+09.*-> ([\d.]+)\(([\d.]+)\)', open('pure2T/summary.txt').read())
b.errorbar(0, float(r[1]), float(r[2]), fmt='D', color=INK, mfc='white', ms=8, mew=1.5, zorder=5, clip_on=False)
b.annotate(f'pure 2T, same method: {float(r[1]):.4f}', (0, float(r[1])), (.03, 2.135), arrowprops=dict(arrowstyle='-', color=MUTE), va='center')
b.text(.1, 2.2, 'κ→∞ fit, fixed before\npure 2T was run: 2.1545(28)', va='top'); b.set(xlim=(0, .27), ylim=(2.1, 2.52), xlabel='1/κ', title='SU(2) + spin-3 Higgs → 2T')
for z in (a, b): z.grid(color=GRID, lw=.8); z.set_axisbelow(True); z.spines[['top', 'right']].set_visible(False)
fig.savefig('stage3_matching.png', dpi=170)
