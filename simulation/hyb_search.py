"""search hybrid square placement around the dual probes of one patch (cell centre at 0,0, KiCad y down).
Branch-line: n0 in, n1 thru, n3 coupled, n2 iso; series (35.36 ohm, a) n0-n1 and n2-n3; shunt (50 ohm, b) n0-n2, n1-n3.
RHCP needs thru -> y-probe at (0,+3.6) [KiCad] and coupled -> x-probe (3.6,0)  (equivalently thru->(0,-3.6)... see notes)."""
import numpy as np, itertools
from column_layout import w_of, l_of
a, b = l_of(35.36, 90), l_of(50, 90); wa, wb = w_of(35.36), w_of(50); wm = w_of(100); Lm = l_of(100, 42.7)
def seg_rect(p, q, w):
    return (min(p[0], q[0]) - w / 2, min(p[1], q[1]) - w / 2, max(p[0], q[0]) + w / 2, max(p[1], q[1]) + w / 2)
def gap(r, s):
    dx = max(r[0] - s[2], s[0] - r[2], 0); dy = max(r[1] - s[3], s[1] - r[3], 0); return np.hypot(dx, dy)
best = []
probes_opts = {'RHCP_1': ((0, 3.6), (3.6, 0)),     # thru -> (0,+3.6), coupled -> (3.6,0)
               'RHCP_2': ((-3.6, 0), (0, 3.6)),    # rotated 90 deg version of the same feed (probes at -x and +y)
               }
for name, (pT, pC) in probes_opts.items():
    for rot in range(4):
        # local square: n1 at (0,0), n3 at (0,-b) [shunt], n0 at (-a,0), n2 at (-a,-b); rotate & mirror
        for mir in (1, -1):
            loc = {'n1': (0, 0), 'n3': (0, -b), 'n0': (-a, 0), 'n2': (-a, -b)}
            def tr(p):
                x, y = p[0] * mir, p[1]
                for _ in range(rot): x, y = -y, x
                return x, y
            L = {k: tr(v) for k, v in loc.items()}
            for ox in np.arange(-8, 8.01, 0.1):
                for oy in np.arange(-8, 8.01, 0.1):
                    P = {k: (v[0] + ox, v[1] + oy) for k, v in L.items()}
                    # square inside cell (+-8.6) with margin
                    xs = [p[0] for p in P.values()]; ys = [p[1] for p in P.values()]
                    if min(xs) < -8.0 or max(xs) > 8.0 or min(ys) < -8.0 or max(ys) > 8.0: continue
                    ok = True; routes = []
                    arms = [seg_rect(P['n0'], P['n1'], wa), seg_rect(P['n2'], P['n3'], wa), seg_rect(P['n0'], P['n2'], wb), seg_rect(P['n1'], P['n3'], wb)]
                    for nn, pr in (('n1', pT), ('n3', pC)):
                        n = P[nn]; md = abs(n[0] - pr[0]) + abs(n[1] - pr[1])
                        if md > Lm + 0.02 or md < 1.0: ok = False; break
                        # two L-routes: x-first or y-first; pick one clear of the arms (except at its start node)
                        cand = []
                        for order in ('xy', 'yx'):
                            mid = (pr[0], n[1]) if order == 'xy' else (n[0], pr[1])
                            r1, r2 = seg_rect(n, mid, wm), seg_rect(mid, pr, wm)
                            pad = (pr[0] - 0.4, pr[1] - 0.4, pr[0] + 0.4, pr[1] + 0.4)
                            g = min(gap(r, arm) for r in (r2, pad) for arm in arms)
                            # first leg leaves the node: must not run along an arm (check midpoint region)
                            g1 = min(gap((r1[0] + (0.6 if mid[0] > n[0] else 0) - (0.6 if mid[0] < n[0] else 0) * 0, r1[1], r1[2], r1[3]), arm) for arm in arms)
                            cand.append((g, order, mid))
                        g, order, mid = max(cand)
                        if g < 0.30: ok = False; break
                        routes.append((nn, order, mid, g, md))
                    if not ok: continue
                    # probes outside the square interior
                    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
                    inside = sum(1 for pr in (pT, pC) if x0 < pr[0] < x1 and y0 < pr[1] < y1)
                    score = min(r[3] for r in routes) - 2 * inside
                    best.append((score, name, rot, mir, round(ox, 2), round(oy, 2), inside, routes, P))
best.sort(key=lambda r: -r[0])
for r in best[:8]: print(r[:7], [(x[0], x[1], round(x[3], 2), round(x[4], 2)) for x in r[7]])
