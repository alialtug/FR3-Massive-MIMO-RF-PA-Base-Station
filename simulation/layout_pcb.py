"""Panel / tile / stack-up / test-board layout drawings (matplotlib)."""
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch, Polygon

D = 17.85          # element pitch (mm) = lambda/2 @ 8.4 GHz
NT = 8             # 8x8 elements per tile
EDGE = 5.0
PATCH = 9.6        # driven patch size on Dk~3 antenna laminate (approx.)

COL = dict(patch='#c8a03a', gnd='#bdbdbd', rf='#c0392b', vdd='#e67e22', vg='#8e44ad', pa='#2c3e50', pd='#16a085', cp='#7f8c8d')

def tile_front(ax, x0=0, y0=0, labels=True):
    W = NT * D
    ax.add_patch(Rectangle((x0, y0), W, W, fc='#2d5a3d', ec='k', lw=0.8))
    for i in range(NT):
        for j in range(NT):
            cx, cy = x0 + D / 2 + i * D, y0 + D / 2 + j * D
            ax.add_patch(Rectangle((cx - PATCH / 2, cy - PATCH / 2), PATCH, PATCH, fc=COL['patch'], ec='k', lw=0.3))
    # sub-array outlines (1x4 vertical)
    for i in range(NT):
        for j in range(2):
            ax.add_patch(Rectangle((x0 + i * D + 1, y0 + j * 4 * D + 1), D - 2, 4 * D - 2, fill=False, ec='w', lw=0.6, ls='--'))
    return W

def tile_back(ax):
    W = NT * D
    ax.add_patch(Rectangle((0, 0), W, W, fc='#e8f0e8', ec='k', lw=0.8))
    # VDD distribution: horizontal 28V rails between sub-array rows (inner layer L5, shown dashed)
    for yy in [2 * D, 6 * D]:
        ax.plot([2, W - 2], [yy, yy], color=COL['vdd'], lw=2.5, ls='--', alpha=0.8)
    ax.add_patch(Rectangle((4 * D - 3.2, 66), 6.4, 8, fc=COL['vdd'], ec='k', lw=0.6))
    ax.text(4 * D, 70, '28V\ntap', ha='center', va='center', fontsize=4.5)
    ax.add_patch(Rectangle((6 * D - 3.2, 66), 6.4, 8, fc=COL['vg'], ec='k', lw=0.5))
    ax.text(6 * D, 70, 'bias\n-5V', ha='center', va='center', fontsize=4.5, color='w')
    for i in range(NT):
        for j in range(2):
            xc = D / 2 + i * D
            ys = [j * 4 * D + D / 2 + k * D for k in range(4)]
            yc = (ys[1] + ys[2]) / 2
            # input via (from TRX through cold-plate)
            ax.add_patch(Circle((xc + 5.5, yc), 1.2, fc='w', ec=COL['rf'], lw=0.8))
            # driver
            ax.add_patch(Rectangle((xc - 1.5 + 2.5, yc - 1.5), 3, 3, fc=COL['pd'], ec='k', lw=0.4))
            # Wilkinson level 1 + level 2 (schematic traces)
            ax.plot([xc + 2.5, xc - 2.5, xc - 2.5], [yc, yc, yc], color=COL['rf'], lw=0.8)
            ax.plot([xc - 2.5, xc - 2.5], [ys[0] + 2, ys[3] - 2], color=COL['rf'], lw=0.8)
            for yy in [(ys[0] + ys[1]) / 2, (ys[2] + ys[3]) / 2]:
                ax.add_patch(Rectangle((xc - 3.3, yy - 0.6), 1.6, 1.2, fc='k'))   # isolation R
            ax.add_patch(Rectangle((xc - 3.3, yc - 0.6), 1.6, 1.2, fc='k'))
            for yk in ys:
                ax.plot([xc - 2.5, xc - 1.5], [yk - 3.5, yk - 3.5], color=COL['rf'], lw=0.8)
                ax.add_patch(Rectangle((xc - 1.5, yk - 5), 3, 3, fc=COL['pa'], ec='k', lw=0.4))   # PA QFN 3x3
                ax.plot([xc, xc], [yk - 2, yk], color=COL['rf'], lw=1.0)
                ax.add_patch(Circle((xc, yk), 0.6, fc='w', ec=COL['rf'], lw=0.8))  # feed via to patch
                ax.add_patch(Rectangle((xc + 2.0, yk - 4.6), 1.0, 0.5, fc=COL['vdd']))  # decap
                ax.add_patch(Rectangle((xc + 2.0, yk - 3.7), 1.0, 0.5, fc=COL['vdd']))
    return W

def draw_tile():
    fig, axs = plt.subplots(1, 2, figsize=(11, 6.3))
    tile_front(axs[0]); axs[0].set_title('Tile front (antenna side): 8×8 stacked patches, pitch 17.85 mm\n(dashed = 1×4 vertical sub-array fed by one TRX input)', fontsize=8)
    tile_back(axs[1]); axs[1].set_title('Tile back (RF/DC layer, L6): 16 paths = 16 drivers + 16 Wilkinson 1:4 + 64 PA MMICs', fontsize=8)
    for a in axs:
        a.set_aspect('equal'); a.set_xlim(-3, NT * D + 3); a.set_ylim(-3, NT * D + 3); a.set_xlabel('mm'); a.set_ylabel('mm')
    import matplotlib.lines as ml
    h = [Rectangle((0, 0), 1, 1, fc=COL['pa']), Rectangle((0, 0), 1, 1, fc=COL['pd']), ml.Line2D([], [], color=COL['rf']),
         ml.Line2D([], [], color=COL['vdd'], ls='--', lw=2), Circle((0, 0), 1, fc='w', ec=COL['rf'])]
    axs[1].legend(h, ['2-stage GaN PA MMIC (QFN 3×3)', 'GaN driver MMIC', 'RF microstrip (Wilkinson/feed)', '28 V plane rails (L5)', 'RF via (input / patch feed)'],
                  fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3)
    fig.tight_layout(); fig.savefig('fig_tile.png', dpi=170)

def draw_zoom():
    fig, ax = plt.subplots(figsize=(4.8, 7.0))
    tile_back(ax)
    ax.set_xlim(0, 2 * D); ax.set_ylim(0, 4 * D); ax.set_aspect('equal')
    ax.set_title('Zoom: one TX path (1 input → 4 PAs → 4 antennas)', fontsize=8)
    ax.set_xlabel('mm'); ax.set_ylabel('mm')
    fig.tight_layout(); fig.savefig('fig_path_zoom.png', dpi=170)

def draw_panel():
    fig, ax = plt.subplots(figsize=(6.4, 6.4))
    T = NT * D
    for i in range(4):
        for j in range(4):
            x0, y0 = EDGE + i * T, EDGE + j * T
            tile_front(ax, x0, y0)
            ax.text(x0 + T / 2, y0 + T / 2, f'T{4*j+i+1}', color='w', ha='center', va='center', fontsize=9, weight='bold')
    S = 4 * T + 2 * EDGE
    ax.add_patch(Rectangle((0, 0), S, S, fill=False, ec='k', lw=1.5))
    ax.set_xlim(-10, S + 10); ax.set_ylim(-10, S + 10); ax.set_aspect('equal')
    ax.set_title(f'Full panel: 4×4 tiles = 32×32 = 1024 antennas, {S:.0f} × {S:.0f} mm', fontsize=9)
    ax.set_xlabel('mm'); ax.set_ylabel('mm')
    fig.tight_layout(); fig.savefig('fig_panel.png', dpi=150)
    return S

def draw_power():
    fig, ax = plt.subplots(figsize=(6.4, 6.0))
    T = NT * D; S = 4 * T + 2 * EDGE
    ax.add_patch(Rectangle((0, 0), S, S, fc='#ecf0f1', ec='k'))
    for i in range(4):
        for j in range(4):
            ax.add_patch(Rectangle((EDGE + i * T + 2, EDGE + j * T + 2), T - 4, T - 4, fc='w', ec='0.5'))
            ax.add_patch(Circle((EDGE + i * T + T / 2, EDGE + j * T + T / 2), 5, fc=COL['vdd'], ec='k'))
    # bus bars (vertical, between tile columns at tile centres)
    for i in range(4):
        x = EDGE + i * T + T / 2
        ax.add_patch(Rectangle((x - 4, EDGE), 8, 4 * T, fc=COL['vdd'], alpha=0.35, ec=COL['vdd']))
    ax.add_patch(Rectangle((EDGE, S - 12), 4 * T, 8, fc=COL['vdd'], alpha=0.6, ec='k'))
    ax.add_patch(Rectangle((S / 2 - 30, S + 2), 60, 14, fc='#f1c40f', ec='k'))
    ax.text(S / 2, S + 9, '28 V PSU (single rail) + 0 V return', ha='center', va='center', fontsize=7)
    ax.plot([S / 2, S / 2], [S + 2, S - 4], color='k', lw=2)
    ax.text(S / 2, S - 20, 'header bus bar (Cu 4×10 mm)', ha='center', fontsize=6)
    ax.text(EDGE + T / 2, EDGE + 1.5 * T + 18, 'Cu bus bar\n3×8 mm', fontsize=6, ha='center', rotation=90)
    ax.set_xlim(-10, S + 10); ax.set_ylim(-10, S + 25); ax.set_aspect('equal')
    ax.set_title('Back of cold plate: 28 V distribution (tree: PSU → header bar → 4 column bars → 16 tile taps)', fontsize=8)
    ax.set_xlabel('mm')
    fig.tight_layout(); fig.savefig('fig_power.png', dpi=150)

def draw_stackup():
    layers = [  # name, thickness mm, colour, label
        ('L1 parasitic patch (Cu 18 µm)', 0.018, COL['patch']),
        ('RO4730G3  Dk 3.0  0.76 mm', 0.76, '#f5deb3'),
        ('L2 driven patch (Cu 18 µm)', 0.018, COL['patch']),
        ('RO4730G3  Dk 3.0  0.51 mm', 0.51, '#f5deb3'),
        ('L3 GND (Cu 35 µm)', 0.035, COL['gnd']),
        ('FR4 prepreg/core  0.20 mm', 0.20, '#9acd32'),
        ('L4 control/SPI, gate bias', 0.035, COL['vg']),
        ('FR4 core  0.10 mm', 0.10, '#9acd32'),
        ('L5 28 V plane (Cu 70 µm, 2 oz)', 0.070, COL['vdd']),
        ('FR4 prepreg  0.10 mm', 0.10, '#9acd32'),
        ('L6 GND (RF reference, 35 µm)', 0.035, COL['gnd']),
        ('RO4350B  Dk 3.66  0.254 mm', 0.254, '#fff2cc'),
        ('L7 RF microstrip + components (Cu 35 µm)', 0.035, COL['rf']),
        ('Components (QFN 0.85 mm) in cold-plate pockets / gap pad 0.15 mm', 0.15, '#dddddd'),
        ('Al 6063 cold plate 5.0 mm (2.0 mm liquid channels, pockets 1.0 mm)', 5.0, '#b0c4de'),
    ]
    fig, ax = plt.subplots(figsize=(8.5, 6.2))
    y = 0; draw_scale = []
    for name, t, c in layers[::-1]:
        h = max(t, 0.06) if t < 1 else t * 0.35
        ax.add_patch(Rectangle((0, y), 10, h, fc=c, ec='k', lw=0.4))
        ax.text(10.3, y + h / 2, f'{name}', va='center', fontsize=7)
        draw_scale.append((y, h)); y += h
    tot = sum(t for _, t, _ in layers)
    pcb = sum(t for n, t, _ in layers[:13])
    ax.set_xlim(-0.5, 20); ax.set_ylim(-0.1, y + 0.3); ax.axis('off')
    ax.set_title(f'Hybrid stack-up (front at top). PCB = {pcb:.2f} mm, total incl. cooling = {tot:.2f} mm (< 8 mm)\n'
                 '(cold plate drawn at 35 % vertical scale)', fontsize=9)
    fig.tight_layout(); fig.savefig('fig_stackup.png', dpi=170)
    return pcb, tot

def draw_testboard():
    fig, ax = plt.subplots(figsize=(6.5, 5.0))
    W, H = 60, 90
    ax.add_patch(Rectangle((0, 0), W, H, fc='#e8f0e8', ec='k'))
    xc = 30
    ys = [H / 2 - 1.5 * D + k * D for k in range(4)]
    for yk in ys:
        ax.add_patch(Rectangle((xc - 1.5, yk - 5), 3, 3, fc=COL['pa'], ec='k'))
        ax.add_patch(Circle((xc, yk), 0.6, fc='w', ec=COL['rf']))
        ax.add_patch(Rectangle((xc - PATCH / 2 + 15, yk - PATCH / 2), PATCH, PATCH, fill=False, ec=COL['patch'], ls=':'))
        # phase shifter option footprint
        ax.add_patch(Rectangle((xc - 9.5, yk - 5.2), 4, 3.4, fill=False, ec=COL['vg'], lw=0.8, ls='--'))
    ax.plot([xc - 7.5, xc - 7.5], [ys[0] - 3.5, ys[3] - 3.5], color=COL['rf'])
    for yk in ys: ax.plot([xc - 7.5, xc - 1.5], [yk - 3.5, yk - 3.5], color=COL['rf'])
    ax.add_patch(Rectangle((xc - 18, H / 2 - 2), 4, 4, fc=COL['pd'], ec='k'))
    ax.plot([xc - 14, xc - 7.5], [H / 2, H / 2], color=COL['rf'])
    ax.add_patch(Rectangle((0, H / 2 - 2), 5, 4, fc='gold', ec='k')); ax.text(6, H / 2 + 3, 'SMA in (0 dBm)', fontsize=6)
    ax.plot([5, xc - 18], [H / 2, H / 2], color=COL['rf'])
    for k, yk in enumerate(ys):
        ax.text(xc + 8, yk - 4, f'PA{k+1} → patch {k+1}\n(or SMA test port)', fontsize=5.5)
    ax.add_patch(Rectangle((W - 12, 2), 10, 8, fc=COL['vdd'], ec='k')); ax.text(W - 7, 6, '28V/GND\n-5V gen', fontsize=5, ha='center', va='center')
    ax.text(xc - 9.5, ys[3] + 1.0, 'optional PS\nfootprint', fontsize=5, color=COL['vg'])
    ax.set_xlim(-2, W + 2); ax.set_ylim(-2, H + 2); ax.set_aspect('equal')
    ax.set_title('Bonus test board (one TX path): 60 × 90 mm, same stack-up', fontsize=8)
    fig.tight_layout(); fig.savefig('fig_testboard.png', dpi=170)

if __name__ == '__main__':
    draw_tile(); draw_zoom(); S = draw_panel(); draw_power(); pcb, tot = draw_stackup(); draw_testboard()
    print('panel', S, 'pcb', pcb, 'total', tot)
