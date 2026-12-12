"""layout_l4.py -- stripline layer L4 (KiCad In3.Cu) of one TX column: 1:4 Wilkinson (equal-length corporate feed,
embedded thin-film resistors), four 45-degree branch-line hybrids, 80-ohm probe lines + 15-ohm stubs, iso terminations.
Column-local coordinates (mm), KiCad y down, origin = top-left corner of the 17.85 x 71.4 column."""
import json, numpy as np
import stripline as sl
from geom import Board

D = 17.85; CX = D / 2
L4 = 'In3.Cu'
cpsl = json.load(open('cp_feed_sl.json'))
Z1, th1, Zs, ths = cpsl['mx']
w35, w50, w70 = sl.width(35.36) * 1e3, sl.width(50) * 1e3, sl.width(70.71) * 1e3
wm, Lm = sl.width(Z1) * 1e3, sl.length(th1) * 1e3
ws, Ls = sl.width(Zs) * 1e3, sl.length(ths) * 1e3
Q = sl.length(90) * 1e3                                   # lambda/4 (all impedances, TEM)
VIA_DY = 0.92                                             # PA-output via sits 0.92 mm north of the W1 input
NH = np.array([-1, 1]) / np.sqrt(2)                        # unit vector from the probe line into the hybrid
U = np.array([-1, -1]) / np.sqrt(2)

def plen(pts):
    return sum(np.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(pts[:-1], pts[1:]))

def build(b, ox, oy, pfx):
    P = lambda x, y: (ox + x, oy + y)
    out = dict(paths={}, probes=[], embR=[])
    cyc = [D / 2 + k * D for k in range(4)]
    n0s = []
    for k, cy in enumerate(cyc):
        net = f'{pfx}FEED'
        A = np.array([CX + 3.6, cy]); B = np.array([CX, cy - 3.6])
        n1 = A + Lm * NH; n3 = B + Lm * NH; n0 = n1 + Q * NH; n2 = n3 + Q * NH
        for p, q, w in ((n0, n1, w35), (n2, n3, w35), (n0, n2, w50), (n1, n3, w50)):
            b.track([P(*p), P(*q)], w, L4, net, 'hyb')
        b.track([P(*n1), P(*A)], wm, L4, net, 'match'); b.track([P(*n3), P(*B)], wm, L4, net, 'match')
        for pr in (A, B):          # 15-ohm open stub at the probe, pointing away from the hybrid
            c = pr - (Ls / 2) * NH; e1 = c + (ws / 2 - Ls / 2) * U; e2 = c - (ws / 2 - Ls / 2) * U
            b.track([P(*e1), P(*e2)], Ls, L4, net, 'stub')
            b.via(*P(*pr), net, 'In1.Cu', 'In3.Cu', drill=0.25, size=0.5, kind='probe')
            out['probes'].append((P(*pr), net))
        # isolated port: 0.3 mm 50-ohm lead, 0.4 x 0.4 embedded 50-ohm resistor (50 ohm/sq), GND pad + through via
        r0 = n2 + 0.3 * NH; r1 = r0 + 0.4 * NH; r1c = r1 + 0.2 * NH; g = r1 + 0.75 * NH
        b.track([P(*n2), P(*r0)], w50, L4, net, 'iso')
        b.track([P(*r1c), P(*g)], 0.4, L4, 'GND', 'isognd'); b.via(*P(*g), 'GND', 'In2.Cu', 'In3.Cu', kind='gnd_buried')
        out['embR'].append((P(*r0), P(*r1), 0.4, '50R'))
        n0s.append(n0)
    # ---------------- Wilkinson tree ----------------
    xj = 15.7; a1 = 1.0; a2 = Q - a1 - (a1 - 0.25); g = 0.5
    h = [cy + 7.0 for cy in cyc]
    def W2(yj, k0, net_in):
        """level-2 Wilkinson, input from the north at (xj, yj); outputs to hybrids k0 (up) and k0+1 (down)"""
        na = nb = f'{pfx}FEED'
        E1 = (xj - 0.25, yj + a2); E2 = (xj + 0.25, yj + a2)
        b.track([P(xj, yj), P(xj - a1, yj), P(xj - a1, yj + a2), P(*E1)], w70, L4, na, 'wilk')
        b.track([P(xj, yj), P(xj + a1, yj), P(xj + a1, yj + a2), P(*E2)], w70, L4, nb, 'wilk')
        b.track([P(xj, yj - 0.01), P(xj, yj)], w50, L4, net_in)          # junction belongs to the input net
        out['embR'].append((P(*E1), P(*E2), 0.25, '100R'))
        n0a, n0b = n0s[k0], n0s[k0 + 1]
        pa = [E1, (E1[0], E1[1] + 0.4), (xj - 1.5, E1[1] + 0.4), (xj - 1.5, h[k0]), (n0a[0], h[k0]), tuple(n0a)]
        pb = [E2, (E2[0], h[k0 + 1]), (n0b[0], h[k0 + 1]), tuple(n0b)]
        b.track([P(*q) for q in pa], w50, L4, na, 'feed'); b.track([P(*q) for q in pb], w50, L4, nb, 'feed')
        arm = a1 + a2 + (a1 - 0.25)
        return arm + plen(pa), arm + plen(pb)
    # equalise the two branches of each level-2 Wilkinson: solve yj from the path-length difference
    def yj_for(k0):
        f = lambda yj: (lambda r: r[0] - r[1])(W2_len(yj, k0))
        lo, hi = h[k0] + 1.0, h[k0 + 1] - a2 - 1.0
        from scipy.optimize import brentq
        return brentq(f, lo, hi)
    def W2_len(yj, k0):
        E1 = (xj - 0.25, yj + a2); E2 = (xj + 0.25, yj + a2); n0a, n0b = n0s[k0], n0s[k0 + 1]
        pa = [E1, (E1[0], E1[1] + 0.4), (xj - 1.5, E1[1] + 0.4), (xj - 1.5, h[k0]), (n0a[0], h[k0]), tuple(n0a)]
        pb = [E2, (E2[0], h[k0 + 1]), (n0b[0], h[k0 + 1]), tuple(n0b)]
        return plen(pa), plen(pb)
    yja = yj_for(0); yjb = yja + 2 * D
    La = W2(yja, 0, f'{pfx}FEED'); Lb = W2(yjb, 2, f'{pfx}FEED')
    # level-1 Wilkinson, input from the west at (x1, y1); outputs east then up (to W2a) / down (to W2b) along x = 17.2
    xr = 17.2; x1 = xr - 0.3 - a2; yjog_a, yjog_b = yja - 1.4, yjb - 1.4
    def W1_paths(y1):
        E1 = (x1 + a2, y1 - 0.25); E2 = (x1 + a2, y1 + 0.25)
        pa = [E1, (xr, E1[1]), (xr, yjog_a), (xj, yjog_a), (xj, yja)]
        pb = [E2, (xr, E2[1]), (xr, yjog_b), (xj, yjog_b), (xj, yjb)]
        return E1, E2, pa, pb
    from scipy.optimize import brentq
    y1 = brentq(lambda y: plen(W1_paths(y)[2]) - plen(W1_paths(y)[3]), yja + 6, yjb - 6)
    E1, E2, pa, pb = W1_paths(y1)
    b.track([P(x1, y1), P(x1, y1 - a1), P(x1 + a2, y1 - a1), P(*E1)], w70, L4, f'{pfx}FEED', 'wilk')
    b.track([P(x1, y1), P(x1, y1 + a1), P(x1 + a2, y1 + a1), P(*E2)], w70, L4, f'{pfx}FEED', 'wilk')
    b.track([P(*q) for q in pa], w50, L4, f'{pfx}FEED', 'feed'); b.track([P(*q) for q in pb], w50, L4, f'{pfx}FEED', 'feed')
    out['embR'].append((P(*E1), P(*E2), 0.25, '100R'))
    # input: PA output arrives through a blind via (B.Cu -> In3.Cu) 1.3 mm west of the level-1 junction
    vin = (x1 - 1.3, y1 - VIA_DY)
    b.track([P(*vin), P(vin[0], y1), P(x1, y1)], w50, L4, f'{pfx}FEED', 'in')
    b.via(*P(*vin), f'{pfx}FEED', 'In3.Cu', 'B.Cu', drill=0.25, size=0.5, kind='paout')
    arm = a1 + a2 + (a1 - 0.25)
    out['paout_via'] = P(*vin)
    out['lengths'] = dict(level1=[arm + plen(pa), arm + plen(pb)], level2a=list(La), level2b=list(Lb),
                          total=[1.3 + VIA_DY + arm + plen(pa) + La[0], 1.3 + VIA_DY + arm + plen(pa) + La[1], 1.3 + VIA_DY + arm + plen(pb) + Lb[0], 1.3 + VIA_DY + arm + plen(pb) + Lb[1]])
    out['W'] = dict(yja=yja, yjb=yjb, y1=y1, x1=x1)
    return out

if __name__ == '__main__':
    from geom import check
    b = Board(); o = build(b, 0, 0, 'P0_')
    print('path lengths (mm):', {k: np.round(v, 3).tolist() for k, v in o['lengths'].items()}, o['W'])
    ign = lambda n1, n2: False
    bad = check(b, L4, clr=0.2, bounds=(0, 0, D, 4 * D), edge=0.3)
    print(len(bad), 'L4 violations'); [print(x) for x in bad[:20]]
    print('widths: 35=%.3f 50=%.3f 70.7=%.3f match=%.3f/%.2f stub=%.3f/%.2f q=%.2f' % (w35, w50, w70, wm, Lm, ws, Ls, Q))
