"""Figures for the 8-layer layout: (a) one column on L4 / L8 / L6 with vias, (b) 8-layer stack-up."""
import sys, json, math; sys.path[:0] = ['/tmp', '.']
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon
import kicad_gen as K
T, b0, o4, cols = K.tile()
D, H = K.D, K.COLH
NETC = lambda n: ('#9a9a9a' if n == 'GND' else '#d62728' if n == '+20V' else '#ff7f0e' if '+8V' in str(n) else
                  '#2ca02c' if 'VG' in str(n) else '#1f77b4' if 'FEED' in str(n) else '#b8860b' if n in ('PX_D1_G', 'PX_RFIN', 'PX_PAD') else '#8c564b')
def draw(ax, layer, title):
    ax.add_patch(Rectangle((0, 0), D, H, fc='#fbfaf5', ec='k', lw=0.8))
    for k in range(4):
        cx, cy = D / 2, D / 2 + k * D
        ax.add_patch(Rectangle((cx - 4.5, cy - 4.5), 9, 9, fc='none', ec='#c8b98a', lw=0.6, ls='--'))
    for r in b0.rects:
        if r[4] != layer: continue
        ax.add_patch(Rectangle((r[0], r[1]), r[2] - r[0], r[3] - r[1], fc=NETC(r[5]), ec='none', alpha=0.85))
    for (p, w, ly, n, t) in b0.tracks:
        if ly != layer: continue
        xs, ys = zip(*p); ax.plot(xs, ys, color=NETC(n), lw=max(w * 7.2, 0.6), solid_capstyle='butt', alpha=0.9)
    for v in b0.vias:
        if layer not in K.via_layers(v): continue
        c = {'probe': '#1f77b4', 'paout': '#9467bd', 'gnd_buried': '#555555', 'gnd': '#555555', 'bias': '#2ca02c', 'pwr': '#d62728', 'stitch': '#333333'}.get(v['kind'], 'k')
        ax.add_patch(Circle((v['x'], v['y']), v['size'] / 2, fc='white', ec=c, lw=0.8))
    if layer == 'B.Cu':
        for f in b0.fps:
            if f['kind'] == 'QFN16_QPD1022': ax.add_patch(Rectangle((f['x'] - 1.5, f['y'] - 1.5), 3, 3, fc='none', ec='k', lw=1.0)); ax.text(f['x'] - 4.6, f['y'], 'QPD1022', fontsize=6, va='center')
            if f['kind'].startswith('DIE_'): ax.text(f['x'] + 0.9, f['y'] + 0.2, f['value'], fontsize=5.5, va='center')
            if f['kind'] == 'SMPM_JACK': ax.add_patch(Circle((f['x'], f['y']), 0.9, fc='none', ec='k', lw=0.8)); ax.text(f['x'] - 3.8, f['y'] - 1.3, 'TRX in (SMPM)', fontsize=5.5)
            if f['kind'] == 'IFPAD': pass
        ax.add_patch(Rectangle((K.TX0 - 2, K.TY0 - 2), 4, 4, fc='none', ec='#d62728', lw=0.8, ls=':')); ax.text(K.TX0 - 2, K.TY0 + 2.8, 'power term.\n(in 8/16 cols)', fontsize=5)
    ax.set_xlim(-0.5, D + 0.5); ax.set_ylim(H + 0.5, -0.5); ax.set_aspect('equal'); ax.set_title(title, fontsize=8)
    ax.tick_params(labelsize=6); ax.set_xlabel('mm', fontsize=6)
fig, axs = plt.subplots(1, 3, figsize=(9.2, 12.2))
draw(axs[0], 'In3.Cu', 'L4 stripline (In3): CP feed\n1:4 Wilkinson + 4 branch-line hybrids')
draw(axs[1], 'B.Cu', 'L8 microstrip (B.Cu): PA line-up\nSMPM → pad → D1 → D2 → D3 → QPD1022')
draw(axs[2], 'In5.Cu', 'L6 (In5): routed bias\n(+20 V plane fills the rest)')
from matplotlib.lines import Line2D
leg = [Line2D([0], [0], color=c, lw=4, label=l) for c, l in [('#1f77b4', 'RF feed (FEED)'), ('#b8860b', 'RF input / D1 gate'), ('#8c564b', 'RF chain / matching'),
       ('#d62728', '+20 V (PA drain)'), ('#ff7f0e', '+8 V (drivers)'), ('#2ca02c', 'gate bias (VG)'), ('#9a9a9a', 'GND')]]
fig.legend(handles=leg, loc='lower center', ncol=4, fontsize=7, frameon=False)
fig.suptitle('One 17.85 × 71.4 mm column (4 elements, 1 TX path) — copper per layer, vias as circles, patches dashed', fontsize=9)
plt.tight_layout(rect=(0, 0.04, 1, 0.97)); plt.savefig('fig5_column_layers.png', dpi=170)
# ---------------- stack-up
lay = [('L1 F.Cu  parasitic patch 9.0 mm', 0.018, '#b87333'), ('RO4730G3 1.524 + RO4450F 0.102', 1.626, '#e8d8a8'),
       ('L2 In1  driven patch 9.0 mm', 0.018, '#b87333'), ('RO4730G3 1.524 + RO4450F 0.102', 1.626, '#e8d8a8'),
       ('L3 In2  GND', 0.018, '#b87333'), ('RO4350B 0.254', 0.254, '#cfe3c3'), ('L4 In3  stripline CP feed + Ohmega-Ply R', 0.018, '#b87333'),
       ('RO4450F 0.102 + RO4350B 0.168', 0.270, '#cfe3c3'), ('L5 In4  GND', 0.035, '#b87333'), ('FR-4 high-Tg 0.10', 0.10, '#d9d9b0'),
       ('L6 In5  +20 V plane / bias routing', 0.035, '#b87333'), ('FR-4 high-Tg 0.10', 0.10, '#d9d9b0'), ('L7 In6  GND', 0.035, '#b87333'),
       ('RO4350B 0.254', 0.254, '#cfe3c3'), ('L8 B.Cu  PA microstrip, QFN/dies', 0.035, '#b87333'),
       ('PTM7950 TIM 0.04', 0.04, '#f2b8b8'), ('Al cold plate 3.45 (milled pockets, pedestals)', 3.45, '#c0c8d0')]
fig, ax = plt.subplots(figsize=(8.4, 7.4)); y = 0; vis = lambda t: 0.28 if t < 0.05 else (0.55 if t < 0.5 else (1.3 if t < 2 else 1.8))
for name, t, c in lay:
    h = vis(t); ax.add_patch(Rectangle((0, -y - h), 4, h, fc=c, ec='k', lw=0.4))
    ax.text(4.15, -y - h / 2, f'{name}   ({t:.3f} mm)', va='center', fontsize=7); y += h
# vias
def via(x, a, b, c, lab):
    ya = -sum(vis(l[1]) for l in lay[:a]); yb = -sum(vis(l[1]) for l in lay[:b + 1])
    ax.add_patch(Rectangle((x - 0.06, yb), 0.12, ya - yb, fc=c, ec='k', lw=0.3)); ax.text(x, ya + 0.1, lab, fontsize=5.5, ha='center', va='bottom', rotation=90)
via(0.5, 2, 6, '#1f77b4', 'probe (buried L2–L4)'); via(1.0, 4, 6, '#555', 'iso GND (L3–L4)'); via(1.6, 6, 14, '#9467bd', 'PA out (blind L8–L4)')
via(2.2, 10, 14, '#2ca02c', 'bias (L8–L6)'); via(2.7, 12, 14, '#777', 'GND (L8–L7)'); via(3.4, 0, 14, '#333', 'stitch (through)')
tot_pcb = sum(l[1] for l in lay[:15]); tot = sum(l[1] for l in lay)
ax.set_xlim(-0.2, 11.5); ax.set_ylim(-y - 0.3, 2.6); ax.axis('off')
ax.set_title(f'8-layer stack-up: PCB {tot_pcb:.2f} mm + TIM + cold plate = {tot:.2f} mm (limit 8.0 mm); heights not to scale', fontsize=8.5)
plt.tight_layout(); plt.savefig('fig5_stackup8.png', dpi=170)
print('PCB', tot_pcb, 'total', tot)
