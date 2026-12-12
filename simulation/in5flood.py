import sys, numpy as np; sys.path[:0]=['/tmp','.']
import kicad_gen as K
from scipy import ndimage
def flood_check(b0, zclr=0.3, G=0.05):
    nx, ny = int(K.D / G) + 1, int(K.COLH / G) + 1
    X, Y = np.meshgrid(np.arange(nx) * G, np.arange(ny) * G, indexing='ij')
    blk = (X < 0.0) | (Y < 0.2) | (Y > K.COLH - 0.2)
    for (p, w, ly, n, t) in b0.tracks:
        if ly != 'In5.Cu' or n == '+20V': continue
        for a, c in zip(p[:-1], p[1:]):
            dx, dy = c[0] - a[0], c[1] - a[1]; L2 = dx * dx + dy * dy or 1e-12
            tt = np.clip(((X - a[0]) * dx + (Y - a[1]) * dy) / L2, 0, 1)
            blk |= (X - a[0] - tt * dx) ** 2 + (Y - a[1] - tt * dy) ** 2 < (w / 2 + zclr + 0.075) ** 2
    for v in b0.vias:
        if 'In5.Cu' in K.via_layers(v) and v['net'] != '+20V':
            blk |= (X - v['x']) ** 2 + (Y - v['y']) ** 2 < (v['size'] / 2 + zclr + 0.075) ** 2
    lab, n = ndimage.label(~blk)
    g = lambda x, y: lab[int(round(x / G)), int(round(y / G))]
    pts = [(v['x'], v['y']) for v in b0.vias if v['net'] == '+20V']
    labs = {g(*p) for p in pts}
    tl = g(K.TX0, K.TY0)
    # left/right borders of the column connect to neighbours
    border = set(np.unique(lab[0, :])) | set(np.unique(lab[-1, :]))
    return dict(terminal=tl, pa=labs, border_has_terminal=tl in border, all_same=labs <= {tl} | border)
if __name__ == '__main__':
    T, b0, o4, cols = K.tile()
    print(flood_check(b0))
