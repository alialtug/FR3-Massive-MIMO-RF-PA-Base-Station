import layout_l8 as L, layout_l4 as L4, json, copy, sys
from geom import Board, check
import viz_board as V
def plan(f1=0.65, a2=20, vdy=1.4, d3turn='die', d3d='L', D2=('L', 'R', 'in', 'out'), boss=(3.0, -1.4, 1.6, 3.5), extra=None, cy=4.6):
    P = copy.deepcopy(L.PLAN3)
    P['D1'] = dict(istub='L', i2=[(f1, 'L')], ostub='R', gside='L', gstraight=True, dside='L', o1=[(0.05, 'R'), (0.40, 'L'), (0.50, 'L'), (0.75, 'R')])
    st, sd, gv, dv = D2
    P['D2'] = dict(istub=st, ostub=st, gside=sd, dside=sd, gvia=gv, dvia=dv, o1=[(0.05, sd), (0.40, st), (0.50, st), (0.75, sd)])
    P['D3'] = dict(istub='R', i2=[(0.02, 'L')], gside='L', gstraight=True, ostub='R' if d3d == 'L' else 'L', dside=d3d)
    P['D3']['turn_before_rc' if d3turn == 'rc' else 'turn_before_die'] = 'L'
    P['PA'] = dict(istub='R', ostub='L', gside='L', dside='R', boss='R')
    if extra:
        for k, v in extra.items(): P[k].update(v)
    R = dict(L.ROUTE3); R.update(conn_y=cy, pre=0.3, a2=a2, a3=0.5, a4=0.5)
    L.Turtle.boss_geom = boss; L4.VIA_DY = vdy
    return P, R
if __name__ == '__main__':
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    if 'D2' in kw: kw['D2'] = tuple(kw['D2'])
    if 'boss' in kw: kw['boss'] = tuple(kw['boss'])
    P, R = plan(**kw)
    b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', P, R)
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    print('end', [round(e, 2) for e in end], 'via', [round(x, 2) for x in o4['paout_via']], 'viol', len(bad))
    for x in bad: print(x)
    b.vias = [v for v in b.vias if v['kind'] not in ('probe', 'gnd_buried')]
    V.draw(b, ['B.Cu'], '/tmp/l8.png', xlim=(-0.5, 18.35), ylim=(-0.5, 71.9), title='L8')

def run_best(cfg, png='/tmp/l8.png', show=True):
    cfg = dict(cfg); d3x = cfg.pop('d3x'); cfg['D2'] = tuple(cfg['D2'])
    P, R = plan(extra={'D3': d3x}, **cfg)
    b = Board(); o4, t, end = L.column3(b, 0, 0, 'P0_', P, R)
    bad = check(b, 'B.Cu', clr=0.2, bounds=(0, 0, L.D, 4 * L.D), edge=0.3)
    if show:
        print('end', end, 'via', o4['paout_via'], len(bad))
        for x in bad: print(x)
        bb = copy.deepcopy(b); bb.vias = [v for v in bb.vias if v['kind'] not in ('probe', 'gnd_buried')]
        V.draw(bb, ['B.Cu'], png, xlim=(-0.5, 18.35), ylim=(-0.5, 71.9), title='L8')
    return b, o4, bad
