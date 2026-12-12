import sys, numpy as np; sys.path[:0]=['/tmp','.']
import kicad_gen as K
from scipy import ndimage
T, b0, o4, cols = K.tile(); K.add_terminals(T)
G = 0.1; nx, ny = int(K.TW / G) + 1, int(K.TH / G) + 1
blk = np.zeros((nx, ny), bool)
def disk(x, y, r):
    i0, i1 = max(int((x - r) / G), 0), min(int((x + r) / G) + 2, nx); j0, j1 = max(int((y - r) / G), 0), min(int((y + r) / G) + 2, ny)
    I, J = np.meshgrid(np.arange(i0, i1) * G, np.arange(j0, j1) * G, indexing='ij')
    blk[i0:i1, j0:j1] |= (I - x) ** 2 + (J - y) ** 2 < r * r
for (p, w, ly, n, t) in T.tracks:
    if ly != 'In5.Cu' or n == '+20V': continue
    for a, c in zip(p[:-1], p[1:]):
        L = np.hypot(c[0] - a[0], c[1] - a[1]); k = max(int(L / 0.05), 1)
        for s in np.linspace(0, 1, k + 1): disk(a[0] + s * (c[0] - a[0]), a[1] + s * (c[1] - a[1]), w / 2 + 0.38)
for v in T.vias:
    if 'In5.Cu' in K.via_layers(v) and v['net'] != '+20V': disk(v['x'], v['y'], v['size'] / 2 + 0.38)
blk[:3, :] = blk[-3:, :] = True; blk[:, :3] = blk[:, -3:] = True
lab, n = ndimage.label(~blk)
from collections import defaultdict
reg = defaultdict(list)
for v in T.vias:
    if v['net'] == '+20V': reg[lab[int(round(v['x'] / G)), int(round(v['y'] / G))]].append((round(v['x'], 1), round(v['y'], 1), v['kind']))
for k, l in reg.items(): print(k, len(l), sorted(set(x[2] for x in l)), l[:3])
