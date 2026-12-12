import layout_l8 as L, json, itertools, copy, sys
from geom import Board, check
base_plan = copy.deepcopy(L.PLAN3)
base_plan['D1'] = dict(istub='L', i2=[(0.45, 'L')], ostub='R', gside='L', dside='L', o1=[(0.05, 'R'), (0.40, 'L'), (0.50, 'L'), (0.75, 'R')])
base_plan['D2'] = dict(istub='L', ostub='L', gside='R', dside='R', o1=[(0.05, 'L'), (0.40, 'R'), (0.50, 'R'), (0.75, 'L')])
base_plan['D3'] = dict(istub='R', i2=[(0.02, 'L')], gside='L', gfold='L', turn_before_die='L', ostub='R', dside='L')
base_plan['PA'] = dict(istub='R', ostub='L', gside='L', dside='R', boss='R')
def evaluate(plan, R):
    b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', plan, R)
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    v = o4['paout_via']
    return len(bad), end, v, bad, b
best = None
for f1 in [0.35, 0.40, 0.45, 0.50]:
    for a2 in [14, 16, 18, 20, 22]:
        R = dict(L.ROUTE3); R.update(conn_y=4.6, pre=0.3, a2=a2, a3=0.5, a4=0.5)
        P = copy.deepcopy(base_plan); P['D1']['i2'] = [(f1, 'L')]
        n, end, v, bad, b = evaluate(P, R)
        dy = end[1] - v[1]
        score = n + (0 if 0.2 < dy < 2.5 else 50) + abs(end[0] - 13.2) * 3
        print(f1, a2, 'viol', n, 'end', [round(e, 2) for e in end], 'dy %.2f' % dy, 'score %.1f' % score, flush=True)
        if best is None or score < best[0]: best = (score, f1, a2, bad)
print('BEST', best[:3]); [print(x) for x in best[3][:30]]
