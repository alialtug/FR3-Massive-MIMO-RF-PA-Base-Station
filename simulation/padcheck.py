import sys, math; sys.path[:0]=['/tmp','.']
import kicad_gen as K
from geom import check
def fp_pads(fp):
    k, x, y, rot, nn = fp['kind'], fp['x'], fp['y'], fp['rot'], fp['nets']; P = []
    def add(dx, dy, w, h, n, prot=0):
        a = (rot if prot is None else prot) % 180
        if a == 90: w, h = h, w
        P.append((x + dx - w / 2, y + dy - h / 2, x + dx + w / 2, y + dy + h / 2, n))
    if k in ('R_0402', 'C_0402'):
        for s, n in ((-0.5, nn[0]), (0.5, nn[1])):
            dx, dy = K.rot_xy(s, 0, rot); add(dx, dy, 0.5, 0.55, n, None)
    elif k.startswith('DIE_'):
        dx, dy = K.rot_xy(-0.85, 0, rot); add(dx, dy, 0.3, 0.3, nn[0]); add(0, 0, 1.0, 1.0, 'GND')
    elif k == 'QFN16_QPD1022':
        for side, n in ((-1, nn[0]), (1, nn[1])):
            for p in (-0.75, -0.25, 0.25, 0.75):
                dx, dy = K.rot_xy(side * 1.375, p, rot); add(dx, dy, 0.55, 0.25, n, None)
        for side in (-1, 1):
            for p in (-0.75, -0.25, 0.25, 0.75):
                dx, dy = K.rot_xy(p, side * 1.375, rot); add(dx, dy, 0.25, 0.55, 'NC', None)
        add(0, 0, 1.7, 1.7, 'GND')
    elif k == 'SMPM_JACK':
        add(0, 0, 0.5, 0.5, nn[0])
        for a, c in K.SMPM_GND: add(a, c, 0.6, 0.6, 'GND')
    return P
if __name__ == '__main__':
    b0, o4 = K.template(); K.add_interface(b0)
    for fp in b0.fps:
        for r in fp_pads(fp): b0.rect(r[0], r[1], r[2], r[3], 'B.Cu', r[4], 'PAD_' + fp['kind'])
    bad = check(b0, 'B.Cu', clr=0.15, bounds=(0, 0, K.D, K.COLH), edge=0.3)
    for x in bad: print(x)
    print(len(bad))
