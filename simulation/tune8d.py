import sys; sys.path.insert(0, '/tmp')
import itertools, json, copy
import layout_l8 as L
from geom import Board, check
from try8 import plan
res = []
D2s = [('L', 'R', 'in', 'out'), ('L', 'R', 'L', 'out'), ('L', 'R', 'R', 'out'), ('R', 'L', 'out', 'out'), ('R', 'L', 'L', 'in')]
D3x = [dict(gside='L', gstraight=True, gvia='R'), dict(gside='L', gstraight=True, gvia='L'), dict(gside='R', gstraight=True, gvia='out'),
       dict(gside='L', gfold='L', gstraight=False), dict(gside='R', gfold='R', gstraight=False)]
for f1, a2, vdy, turn, d3d, d2, d3x in itertools.product([0.02, 0.1, 0.2, 0.3], [19, 20, 21], [0.92, 1.4], ['rc', 'die'], ['L', 'R'], D2s, D3x):
    try:
        P, R = plan(f1=f1, a2=a2, vdy=vdy, d3turn=turn, d3d=d3d, D2=d2, extra={'D3': d3x})
        b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', P, R)
    except Exception as e: continue
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    v = o4['paout_via']; dy = end[1] - v[1]
    score = len(bad) + (0 if 0.2 < dy < 2.0 else 30) + abs(end[0] - v[0]) * 2
    res.append((round(float(score), 2), len(bad), dict(f1=f1, a2=a2, vdy=vdy, d3turn=turn, d3d=d3d, D2=d2, d3x=d3x), [round(float(e), 2) for e in end]))
res.sort(key=lambda r: r[0])
for r in res[:8]: print(r)
json.dump(res[:20], open('tune8d.json', 'w'))
