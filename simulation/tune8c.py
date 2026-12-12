import layout_l8 as L, layout_l4 as L4, json, copy, itertools, sys
from geom import Board, check
def mk(f1, a2, D3turn, d3d, d2):
    P = copy.deepcopy(L.PLAN3)
    P['D1'] = dict(istub='L', i2=[(f1, 'L')], ostub='L', gside='L', gstraight=True, dside='R', o1=[(0.05, 'L'), (0.40, 'R'), (0.50, 'R'), (0.75, 'L')])
    st, sd, gv, dv = d2
    P['D2'] = dict(istub=st, ostub=st, gside=sd, dside=sd, gvia=gv, dvia=dv, o1=[(0.05, sd), (0.40, st), (0.50, st), (0.75, sd)])
    P['D3'] = dict(istub='R', i2=[(0.02, 'L')], gside='L', gstraight=True, ostub='R' if d3d == 'L' else 'L', dside=d3d)
    P['D3']['turn_before_rc' if D3turn == 'rc' else 'turn_before_die'] = 'L'
    P['PA'] = dict(istub='R', ostub='L', gside='L', dside='R', boss='R')
    R = dict(L.ROUTE3); R.update(conn_y=4.6, pre=0.3, a2=a2, a3=0.5, a4=0.5)
    return P, R
res = []
for f1, a2, vdy, turn, d3d, d2 in itertools.product([0.45, 0.55, 0.65], [18, 19, 20, 21], [0.92, 1.4, 1.9], ['rc', 'die'], ['L', 'R'],
                                                    [('R', 'L', 'out', 'out'), ('L', 'R', 'in', 'out')]):
    P, R = mk(f1, a2, turn, d3d, d2); L4.VIA_DY = vdy
    try:
        b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', P, R)
    except Exception: continue
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    v = o4['paout_via']; dy = end[1] - v[1]
    score = len(bad) + (0 if 0.2 < dy < 2.0 else 30) + abs(end[0] - v[0]) * 2
    res.append((score, len(bad), f1, a2, vdy, turn, d3d, d2, [round(e, 2) for e in end], [round(x, 2) for x in v]))
res.sort(key=lambda r: r[0])
for r in res[:8]: print(r)
json.dump(res[0], open('tune8c_best.json', 'w'))
