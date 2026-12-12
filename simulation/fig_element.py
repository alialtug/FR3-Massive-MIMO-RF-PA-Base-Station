import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from networks import ms_width, ms_elec_len, RO4350B_10mil as SUB
mx = json.load(open('ant_post.json'))['mx']
F0 = 7.76e9; W = lambda Z: ms_width(Z, SUB) * 1e3; Lq = lambda Z, d=90: ms_elec_len(Z, d, SUB, F0) * 1e3
fig, ax = plt.subplots(1, 2, figsize=(11, 5))
a = ax[0]; P = 17.85
a.add_patch(Rectangle((-P/2, -P/2), P, P, fill=False, ec='k', ls=':'))
a.add_patch(Rectangle((-4.5, -4.5), 9, 9, fc='#c8a03a', alpha=0.5, ec='k', label='driven patch 9.0 mm (L2)'))
a.add_patch(Rectangle((-4.5, -4.5), 9, 9, fill=False, ec='#7b5800', lw=2, ls='--', label='parasitic patch 9.0 mm (L1)'))
a.add_patch(Circle((3.6, 0), 0.3, fc='r', label='probe X (port 1)')); a.add_patch(Circle((0, 3.6), 0.3, fc='b', label='probe Y (port 2)'))
a.set_xlim(-10, 10); a.set_ylim(-10, 10); a.set_aspect('equal'); a.legend(fontsize=7, loc='lower left'); a.set_title('Element top view (unit cell 17.85 mm)', fontsize=9); a.set_xlabel('mm')
b = ax[1]; cu = '#c87533'
zs, zp = 35.36, 50.0; L35, L50 = Lq(zs), Lq(zp); w35, w50 = W(zs), W(zp)
x0, y0 = -L35 / 2, -L50 / 2
b.add_patch(Rectangle((x0, y0 - w35/2), L35, w35, fc=cu)); b.add_patch(Rectangle((x0, y0 + L50 - w35/2), L35, w35, fc=cu))
b.add_patch(Rectangle((x0 - w50/2, y0), w50, L50, fc=cu)); b.add_patch(Rectangle((x0 + L35 - w50/2, y0), w50, L50, fc=cu))
b.add_patch(Rectangle((x0 - 3, y0 - w50/2), 3, w50, fc=cu)); b.text(x0 - 3, y0 - 1.0, 'IN (from Wilkinson)', fontsize=6)
b.add_patch(Rectangle((x0 - 2, y0 + L50 - w50/2), 2, w50, fc=cu)); b.add_patch(Rectangle((x0 - 3.0, y0 + L50 - 0.3), 1.0, 0.6, fc='#6a1b9a')); b.text(x0 - 4.6, y0 + L50 + 0.6, '50 Ω FC0402 (isolated port)', fontsize=6)
# outputs -> match -> probe vias
w1, l1 = W(mx[0]), ms_elec_len(mx[0], mx[1], SUB, F0) * 1e3; ws, ls_ = W(mx[2]), ms_elec_len(mx[2], mx[3], SUB, F0) * 1e3
for (sx, sy, lab) in ((x0 + L35, y0, 'to probe X'), (x0 + L35, y0 + L50, 'to probe Y')):
    b.add_patch(Rectangle((sx, sy - w1/2), l1, w1, fc=cu)); b.add_patch(Rectangle((sx + l1 - ws/2, sy), ws, ls_ if sy > y0 else -ls_, fc=cu))
    b.add_patch(Circle((sx + l1 + 0.4, sy), 0.25, fc='w', ec='k')); b.text(sx + l1 + 0.8, sy, lab + ' (via L7→L2)', fontsize=6, va='center')
b.set_aspect('equal'); b.set_xlim(-9, 12); b.set_ylim(-6, 7); b.set_xlabel('mm')
b.set_title('CP feed on RO4350B (L7), to scale: branch-line hybrid (35.4/50 Ω) + per-probe match', fontsize=8)
fig.tight_layout(); fig.savefig('fig4_element_layout.png', dpi=170)
print('hybrid arms: 35.4 ohm w=%.3f L=%.2f mm, 50 ohm w=%.3f L=%.2f mm; match line w=%.3f L=%.2f, stub w=%.3f L=%.2f' % (w35, L35, w50, L50, w1, l1, ws, ls_))
