"""MMIC floor-plan / layout drawing of the 2-stage GaN PA (2.2 x 1.3 mm) + schematic, from the optimised element values."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

dF = json.load(open('design3_final.json')); dD = json.load(open('design3_driver.json'))
AU, MIM, RES, VIA, GATE = '#d4a017', '#5dade2', '#7d3c98', '#555555', '#c0392b'

def spiral(ax, x, y, L_nH, label):
    od = 60 + 38 * np.sqrt(L_nH)            # um, empirical for 10 um lines on SiC
    n = max(1.5, 1.0 + L_nH / 2.2)
    pts = []; s = od; cx, cy = x, y
    turns = int(np.ceil(n * 4)); step = 18
    xx, yy = cx - s / 2, cy - s / 2; d = [(1, 0), (0, 1), (-1, 0), (0, -1)]; length = s
    pts.append((xx, yy))
    for k in range(turns):
        dx, dy = d[k % 4]
        xx += dx * length; yy += dy * length; pts.append((xx, yy))
        if k % 2 == 1: length -= step
        if length <= 10: break
    p = np.array(pts); ax.plot(p[:, 0], p[:, 1], color=AU, lw=1.3)
    ax.text(x, y - od / 2 - 18, label, ha='center', va='top', fontsize=4.6)
    return od

def mim(ax, x, y, C_pF, label):
    a = max(12, np.sqrt(C_pF * 1e3 / 0.4))       # 400 pF/mm^2 -> um side
    ax.add_patch(Rectangle((x - a / 2, y - a / 2), a, a, fc=MIM, ec='k', lw=0.4))
    ax.text(x, y + a / 2 + 6, label, ha='center', fontsize=4.6)

def res(ax, x, y, R, label, vertical=False):
    w, h = (10, 40) if vertical else (40, 10)
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, fc=RES, ec='k', lw=0.3))
    ax.text(x, y + (h / 2 + 5), label, ha='center', fontsize=4.6)

def via(ax, x, y, r=25):
    ax.add_patch(Circle((x, y), r, fc=VIA, ec='k', lw=0.4))

def hemt(ax, x, y, nf, wf, label):
    w = nf * 14 + 30; h = wf + 40
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, fc='#f0f0f0', ec='k', lw=0.6))
    for k in range(nf):
        xf = x - w / 2 + 22 + k * 14
        ax.plot([xf, xf], [y - wf / 2, y + wf / 2], color=GATE, lw=0.9)
    ax.add_patch(Rectangle((x - w / 2, y + wf / 2 + 2), w, 16, fc=AU, ec='k', lw=0.3))   # drain manifold
    ax.add_patch(Rectangle((x - w / 2, y - wf / 2 - 18), w, 16, fc=AU, ec='k', lw=0.3))  # gate manifold
    via(ax, x - w / 2 - 28, y, 20); via(ax, x + w / 2 + 28, y, 20)                         # source vias
    ax.text(x, y - h / 2 - 34, label, ha='center', fontsize=5, weight='bold')

def pad(ax, x, y, label, gsg=False):
    if gsg:
        for k, dy in enumerate([-150, 0, 150]):
            ax.add_patch(Rectangle((x - 40, y + dy - 40), 80, 80, fc=AU, ec='k', lw=0.5))
            if k != 1: via(ax, x, y + dy, 18)
    else:
        ax.add_patch(Rectangle((x - 45, y - 45), 90, 90, fc=AU, ec='k', lw=0.5))
    ax.text(x, y - (215 if gsg else 60), label, ha='center', fontsize=5)

def line(ax, pts, w=1.6):
    p = np.array(pts); ax.plot(p[:, 0], p[:, 1], color=AU, lw=w, solid_capstyle='butt')

fig, ax = plt.subplots(figsize=(11, 6.6))
W, H = 2200, 1300
ax.add_patch(Rectangle((0, 0), W, H, fc='#2e4053', ec='k', lw=1.2, alpha=0.18))
yc = 650
yD, xD = dD['y'], dD['x']; yF, xF = dF['y'], dF['x']
# RF in
pad(ax, 90, yc, 'RF IN (GSG)', gsg=True)
line(ax, [(130, yc), (230, yc)])
mim(ax, 250, yc, 3.0, 'Cdc 3pF')
line(ax, [(262, yc), (330, yc)])
spiral(ax, 330, yc + 200, yD[0], f'L1 {yD[0]:.2f}nH'); line(ax, [(330, yc), (330, yc + 140)])
res(ax, 330, yc + 330, yD[6], f'Rgb {yD[6]:.0f}Ω', vertical=True); pad(ax, 330, 1215, 'VG1')
od = spiral(ax, 470, yc, yD[1], f'L2 {yD[1]:.2f}nH')
line(ax, [(530, yc), (590, yc)]); mim(ax, 590, yc - 70, yD[2], f'C2 {yD[2]*1e3:.0f}fF'); via(ax, 590, yc - 130)
res(ax, 640, yc, yD[3] if yD[3] > 0.5 else 1, f'R0 {yD[3]:.1f}Ω'); res(ax, 700, yc + 35, yD[4], f'Rp {yD[4]:.0f}Ω'); mim(ax, 700, yc - 35, yD[5], f'Cp {yD[5]*1e3:.0f}fF')
line(ax, [(720, yc), (760, yc)])
hemt(ax, 800, yc, 4, 15 * 2, 'DRIVER 4×15 µm')
# driver OMN
line(ax, [(800, yc + 50), (800, yc + 90), (880, yc + 90)])
spiral(ax, 800, yc + 300, xD[4], f'Lch {xD[4]:.1f}nH'); line(ax, [(800, yc + 90), (800, yc + 230)]); pad(ax, 800, 1215, 'VD1 (28 V)')
spiral(ax, 950, yc + 90, xD[1], f'La {xD[1]:.1f}nH')
mim(ax, 1050, yc + 20, xD[2], f'C1 {xD[2]*1e3:.0f}fF'); via(ax, 1050, yc - 40)
line(ax, [(1020, yc + 90), (1050, yc + 90), (1050, yc + 30)])
spiral(ax, 1050, yc - 230, xD[3], f'Lb {xD[3]:.2f}nH'); line(ax, [(1050, yc + 20), (1050, yc - 170)])
mim(ax, 1150, yc - 230, 4.0, 'Cdc 4pF'); line(ax, [(1095, yc - 230), (1140, yc - 230)])
# final IMN
line(ax, [(1160, yc - 230), (1210, yc - 230), (1210, yc)])
spiral(ax, 1210, yc + 250, yF[0], f'L1 {yF[0]:.2f}nH'); line(ax, [(1210, yc), (1210, yc + 185)])
res(ax, 1210, yc + 390, yF[6], f'Rgb {yF[6]:.0f}Ω', vertical=True); pad(ax, 1210, 1215, 'VG2')
spiral(ax, 1340, yc, yF[1], f'L2 {yF[1]:.2f}nH')
line(ax, [(1395, yc), (1440, yc)]); mim(ax, 1440, yc - 70, yF[2], f'C2 {yF[2]*1e3:.0f}fF'); via(ax, 1440, yc - 130)
res(ax, 1490, yc, yF[3], f'R0 {yF[3]:.1f}Ω'); res(ax, 1550, yc + 35, yF[4], f'Rp {yF[4]:.0f}Ω'); mim(ax, 1550, yc - 35, yF[5], f'Cp {yF[5]*1e3:.0f}fF')
line(ax, [(1570, yc), (1610, yc)])
hemt(ax, 1670, yc, 4, 40 * 2, 'FINAL 4×40 µm')
# final OMN
line(ax, [(1670, yc + 80), (1670, yc + 120), (1780, yc + 120)])
spiral(ax, 1670, yc + 330, xF[4], f'Lch {xF[4]:.1f}nH'); line(ax, [(1670, yc + 120), (1670, yc + 255)]); pad(ax, 1670, 1215, 'VD2 (28 V)')
spiral(ax, 1840, yc + 120, xF[1], f'La {xF[1]:.2f}nH')
mim(ax, 1940, yc + 40, xF[2], f'C1 {xF[2]*1e3:.0f}fF'); via(ax, 1940, yc - 20)
line(ax, [(1900, yc + 120), (1940, yc + 120), (1940, yc + 50)])
spiral(ax, 1960, yc - 230, xF[3], f'Lb {xF[3]:.2f}nH'); line(ax, [(1940, yc + 30), (1940, yc - 170)])
mim(ax, 2040, yc - 230, 4.0, 'Cdc 4pF')
line(ax, [(2050, yc - 230), (2110, yc - 230), (2110, yc)])
pad(ax, 2110, yc, 'RF OUT (GSG)', gsg=True)
for xg in [330, 800, 1210, 1670]:
    mim(ax, xg + 110, 1215, 10, '10pF byp'); via(ax, xg + 110, 1150, 18)
ax.set_xlim(-30, W + 30); ax.set_ylim(-30, H + 30); ax.set_aspect('equal')
ax.set_xlabel('µm'); ax.set_ylabel('µm')
ax.set_title('Two-stage GaN-on-SiC PA MMIC layout (2.2 × 1.3 mm, 100 µm SiC, Au metal, through-substrate vias) — values from optimisation', fontsize=9)
import matplotlib.lines as ml
h = [Rectangle((0, 0), 1, 1, fc=AU), Rectangle((0, 0), 1, 1, fc=MIM), Rectangle((0, 0), 1, 1, fc=RES), Circle((0, 0), 1, fc=VIA), ml.Line2D([], [], color=GATE)]
ax.legend(h, ['Au metal / spiral', 'MIM capacitor', 'TaN thin-film resistor', 'through-SiC via (GND)', 'gate fingers'], fontsize=6, loc='lower center', ncol=5)
fig.tight_layout(); fig.savefig('fig_mmic_layout.png', dpi=180)
print('ok')
