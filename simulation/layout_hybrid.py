"""Physical microstrip layout of the TX line-up (QPD1022 QFN final stage) on RO4350B 0.254 mm, drawn to scale from the optimised
line impedances/electrical lengths (widths and lengths computed with the Hammerstad-Jensen/Kirschning model)."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon
from networks import ms_width, ms_elec_len, RO4350B_10mil as SUB

F0 = 7.76e9
def wl(Z, deg): return ms_width(Z, SUB) * 1e3, ms_elec_len(Z, deg, SUB, F0) * 1e3

def draw_stage(ax, x0, y0, d, name, die_w, die_h, cu='#c87533', qfn=False):
    """returns end x; draws IMN (left) -> die -> OMN (right) along y0"""
    Z1, th1, Zs, ths, Z2, th2, R0, Rp, Cp = d['y'][:9]
    thb, oZ1, oth1, oZs, oths, oZ2, oth2 = d['x'][:7]
    rows = []
    x = x0
    def seg(Z, deg, label):
        nonlocal x
        w, L = wl(Z, deg)
        ax.add_patch(Rectangle((x, y0 - w / 2), L, w, fc=cu, ec='k', lw=0.3))
        rows.append((name, label, Z, deg, w, L)); x += L
    def stub(Z, deg, label, up=True):
        w, L = wl(Z, deg)
        yy = y0 if up else y0 - L
        ax.add_patch(Rectangle((x - w / 2, yy), w, L, fc=cu, ec='k', lw=0.3))
        rows.append((name, label, Z, deg, w, L))
    def cap(label):
        nonlocal x
        ax.add_patch(Rectangle((x, y0 - 0.25), 1.0, 0.5, fc='#8d6e63', ec='k', lw=0.3)); ax.text(x + 0.5, y0 + 0.5, label, fontsize=4.5, ha='center'); x += 1.0
    w50, _ = wl(50, 10)
    ax.add_patch(Rectangle((x, y0 - w50 / 2), 1.0, w50, fc=cu, ec='k', lw=0.3)); x += 1.0
    cap('10p')
    seg(Z1, th1, 'IMN TL1'); stub(Zs, ths, 'IMN open stub', up=False); seg(Z2, th2, 'IMN TL2')
    stub(70, 90, 'gate bias λ/4', up=True)
    ax.add_patch(Rectangle((x - 0.25, y0 + wl(70, 90)[1]), 0.5, 1.0, fc='#455a64')); ax.text(x, y0 + wl(70, 90)[1] + 1.3, 'Vg', fontsize=5, ha='center')
    ax.add_patch(Rectangle((x, y0 - 0.25), 1.0, 0.5, fc='#6a1b9a')); ax.text(x + 0.5, y0 - 1.1, f'{R0:.1f}Ω‖{Rp:.0f}Ω,{Cp:.1f}pF', fontsize=4.2, ha='center'); x += 1.0
    # coin + die + bond wires
    x += 0.4
    ax.add_patch(Rectangle((x - 0.3, y0 - die_h / 2 - 0.5), die_w + 0.6, die_h + 1.0, fc='#ffcc80', ec='k', lw=0.4, alpha=0.7))
    ax.add_patch(Rectangle((x, y0 - die_h / 2), die_w, die_h, fc='#37474f', ec='k'))
    ax.text(x + die_w / 2, y0 - die_h / 2 - 1.6, name, fontsize=5.5, ha='center', weight='bold')
    for k in ((-0.12, 0.12) if not qfn else ()):
        ax.plot([x - 0.4, x + 0.08], [y0 + k, y0 + k * 0.5], color='gold', lw=0.6)
        ax.plot([x + die_w - 0.08, x + die_w + 0.4], [y0 + k * 0.5, y0 + k], color='gold', lw=0.6)
    x += die_w + 0.4
    stub(60, thb, 'drain bias λ/4 (2f0 short)', up=True)
    ax.add_patch(Rectangle((x - 0.5, y0 + wl(60, thb)[1]), 1.0, 1.0, fc='#e65100')); ax.text(x, y0 + wl(60, thb)[1] + 1.4, 'Vd', fontsize=5, ha='center')
    seg(oZ1, oth1, 'OMN TL1'); stub(oZs, oths, 'OMN open stub', up=False); seg(oZ2, oth2, 'OMN TL2')
    cap('10p')
    ax.add_patch(Rectangle((x, y0 - w50 / 2), 1.0, w50, fc=cu, ec='k', lw=0.3)); x += 1.0
    return x, rows

if __name__ == '__main__':
    dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa_q.json'))
    fig, ax = plt.subplots(figsize=(13, 4.2))
    x, r1 = draw_stage(ax, 0, 0, dq, 'QPD2018D', 0.41, 0.34)
    x, r2 = draw_stage(ax, x + 0.5, 0, dq, 'QPD2018D', 0.41, 0.34)
    x, r3 = draw_stage(ax, x + 0.5, 0, d3, 'QPD2060D', 0.41, 0.34)
    x, r4 = draw_stage(ax, x + 0.5, 0, dp, 'QPD1022 (QFN)', 3.0, 3.0, qfn=True)
    ax.set_aspect('equal'); ax.set_xlabel('mm'); ax.set_ylabel('mm'); ax.grid(alpha=0.2)
    ax.set_title('TX-path RF line-up on RO4350B 0.254 mm, drawn to scale from the optimised networks (GaAs dies wire-bonded on Cu coins; QPD1022 3×3 QFN soldered on a Cu coin)', fontsize=9)
    fig.tight_layout(); fig.savefig('fig3_layout_lineup.png', dpi=200)
    json.dump([r for r in r1 + r3 + r4], open('layout_dims.json', 'w'), indent=1)
    print('total length %.1f mm' % x)
    for r in r1 + r3 + r4: print('%-9s %-28s Z=%5.1f ohm  %5.1f deg  w=%.3f mm  L=%.2f mm' % r)
