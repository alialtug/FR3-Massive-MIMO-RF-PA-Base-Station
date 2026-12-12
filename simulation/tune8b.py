import layout_l8 as L, layout_l4 as L4, json, copy, random, sys
from geom import Board, check
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def evaluate(plan, R, vdy):
    L4.VIA_DY = vdy
    b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', plan, R)
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    return bad, end, o4['paout_via']
choices = dict(
    f1=[0.40, 0.45, 0.5, 0.55, 0.6],
    a2=[17, 18, 19, 20, 21],
    vdy=[0.92, 1.4, 1.9, 2.4],
    D2=[('L', 'R', 'out', 'out'), ('L', 'R', 'in', 'out'), ('L', 'R', 'in', 'in'), ('R', 'L', 'out', 'out'), ('R', 'L', 'in', 'in')],
    D3g=[('L', 'L', False), ('L', 'R', False), ('L', None, True)],
    D3turn=['rc', 'die'],
    D3d=['L', 'R'],
    pa=[('R', 'L', 'L', 'R'), ('R', 'L', 'L', 'R')],
)
best = None
for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 120):
    c = {k: random.choice(v) for k, v in choices.items()}
    P = copy.deepcopy(L.PLAN3)
    P['D1'] = dict(istub='L', i2=[(c['f1'], 'L')], ostub='R', gside='L', dside='L', o1=[(0.05, 'R'), (0.40, 'L'), (0.50, 'L'), (0.75, 'R')])
    st, sd, gv, dv = c['D2']
    P['D2'] = dict(istub=st, ostub=st, gside=sd, dside=sd, gvia=gv, dvia=dv,
                   o1=[(0.05, sd), (0.40, st), (0.50, st), (0.75, sd)])
    gs, gf, gstr = c['D3g']
    P['D3'] = dict(istub='R', i2=[(0.02, 'L')], gside=gs, ostub='R' if c['D3d'] == 'L' else 'L', dside=c['D3d'])
    if gf: P['D3']['gfold'] = gf
    if gstr: P['D3']['gstraight'] = True
    if c['D3turn'] == 'rc': P['D3']['turn_before_rc'] = 'L'
    else: P['D3']['turn_before_die'] = 'L'
    P['PA'] = dict(istub='R', ostub='L', gside='L', dside='R', boss='R')
    R = dict(L.ROUTE3); R.update(conn_y=4.6, pre=0.3, a2=c['a2'], a3=0.5, a4=0.5)
    try:
        bad, end, v = evaluate(P, R, c['vdy'])
    except Exception as e:
        continue
    dy = end[1] - v[1]
    score = len(bad) + (0 if 0.2 < dy < 2.0 else 30) + abs(end[0] - v[0]) * 2
    if best is None or score < best[0]:
        best = (score, c, len(bad), [round(e, 2) for e in end], [round(x, 2) for x in v])
        print(round(score, 1), len(bad), c, best[3], best[4], flush=True)
json.dump(dict(score=best[0], c=best[1]), open('tune8b_best_%s.json' % (sys.argv[1] if len(sys.argv) > 1 else '1'), 'w'))
