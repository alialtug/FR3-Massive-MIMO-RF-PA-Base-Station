import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon
import numpy as np
def draw(b, layers, fn, size=(4.6, 16), xlim=None, ylim=None, title=''):
    fig, ax = plt.subplots(figsize=size)
    cmap = {}
    def col(net):
        if net == 'GND': return '#777777'
        if net not in cmap: cmap[net] = plt.cm.tab20(len(cmap) % 20)
        return cmap[net]
    for pts, w, ly, net, tag in b.tracks:
        if ly not in layers: continue
        for a, c in zip(pts[:-1], pts[1:]):
            ax.plot([a[0], c[0]], [a[1], c[1]], color=col(net), lw=max(w * 72 / 25.4 * size[0] / ((xlim[1]-xlim[0]) if xlim else 20) * 1.0, 0.3), solid_capstyle='round', alpha=0.9)
    for r in b.rects:
        if r[4] in layers: ax.add_patch(Rectangle((r[0], r[1]), r[2] - r[0], r[3] - r[1], fc=col(r[5]), ec='k', lw=0.15, alpha=0.85))
    for v in b.vias:
        ax.add_patch(Circle((v['x'], v['y']), v['size'] / 2, fc='w' if v['kind'] != 'gnd' else '#bbb', ec='k', lw=0.3))
    for f in b.fps:
        if f.get('outline'):
            ax.add_patch(Polygon(f['outline'], closed=True, fill=False, ec='r', lw=0.4))
    if xlim: ax.set_xlim(*xlim)
    if ylim: ax.set_ylim(ylim[1], ylim[0])
    ax.set_aspect('equal'); ax.grid(alpha=.25); ax.set_title(title, fontsize=8)
    fig.tight_layout(); fig.savefig(fn, dpi=150); plt.close(fig)
