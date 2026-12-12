import numpy as np
from column_layout import w_of, l_of
a, b = l_of(35.36, 90), l_of(50, 90); wa, wb, wm = w_of(35.36), w_of(50), w_of(100); Lm = l_of(100, 42.7)
def ptrect(px, py, r):
    dx = max(r[0] - px, 0, px - r[2]); dy = max(r[1] - py, 0, py - r[3]); return np.hypot(dx, dy)
def seg_rect(p, q, w): return (min(p[0], q[0]) - w / 2, min(p[1], q[1]) - w / 2, max(p[0], q[0]) + w / 2, max(p[1], q[1]) + w / 2)
def routes(n, p):
    dx, dy = p[0] - n[0], p[1] - n[1]; out = []
    s = min(abs(dx), abs(dy)); diag = (np.sign(dx) * s, np.sign(dy) * s)
    L = s * np.sqrt(2) + abs(abs(dx) - abs(dy))
    if abs(L - Lm) > 0.08: return out
    for order in ('diag_first', 'axis_first'):
        if order == 'diag_first': m = (n[0] + diag[0], n[1] + diag[1])
        else: m = (p[0] - diag[0], p[1] - diag[1])
        out.append([n, m, p])
    return out
def clearance(poly, arms, skip_first=0.5):
    g = 9
    for (p, q) in zip(poly[:-1], poly[1:]):
        Ls = np.hypot(q[0] - p[0], q[1] - p[1])
        for t in np.linspace(0, 1, max(2, int(Ls / 0.05))):
            x, y = p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])
            if np.hypot(x - poly[0][0], y - poly[0][1]) < skip_first: continue
            g = min(g, min(ptrect(x, y, r) for r in arms) - wm / 2)
    return g
res = []
for name, (pT, pC) in {'A': ((0, 3.6), (3.6, 0)), 'B': ((-3.6, 0), (0, 3.6)), 'C': ((0, -3.6), (-3.6, 0)), 'D': ((3.6, 0), (0, -3.6))}.items():
    for rot in range(4):
        for mir in (1, -1):
            loc = {'n1': (0, 0), 'n3': (0, -b), 'n0': (-a, 0), 'n2': (-a, -b)}
            def tr(p):
                x, y = p[0] * mir, p[1]
                for _ in range(rot): x, y = -y, x
                return x, y
            L = {k: tr(v) for k, v in loc.items()}
            for ox in np.arange(-8, 8.001, 0.05):
                for oy in np.arange(-8, 8.001, 0.05):
                    P = {k: (v[0] + ox, v[1] + oy) for k, v in L.items()}
                    xs = [q[0] for q in P.values()]; ys = [q[1] for q in P.values()]
                    if min(xs) < -8.2 or max(xs) > 8.2 or min(ys) < -8.2 or max(ys) > 8.2: continue
                    r1 = routes(P['n1'], pT)
                    if not r1: continue
                    r3 = routes(P['n3'], pC)
                    if not r3: continue
                    arms = [seg_rect(P['n0'], P['n1'], wa), seg_rect(P['n2'], P['n3'], wa), seg_rect(P['n0'], P['n2'], wb), seg_rect(P['n1'], P['n3'], wb)]
                    g1 = max((clearance(r, arms), i) for i, r in enumerate(r1)); g3 = max((clearance(r, arms), i) for i, r in enumerate(r3))
                    # probe pads (0.8 sq) and stubs clear of arms
                    gp = min(ptrect(pr[0], pr[1], arm) for pr in (pT, pC) for arm in arms) - 0.55
                    sc = min(g1[0], g3[0], gp)
                    if sc > -0.5: res.append((round(sc, 3), name, rot, mir, round(ox, 2), round(oy, 2), r1[g1[1]], r3[g3[1]], P))
res.sort(key=lambda r: -r[0]); print(len(res))
for r in res[:6]: print(r[:6], [tuple(np.round(q, 2)) for q in r[6]], [tuple(np.round(q, 2)) for q in r[7]])
import pickle; pickle.dump(res[:20], open('hyb_best.pkl', 'wb'))
