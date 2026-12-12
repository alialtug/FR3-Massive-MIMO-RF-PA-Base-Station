"""layout_l8.py -- back layer L8 (KiCad B.Cu, microstrip on RO4350B 0.254 mm over the L7 ground) of one TX column:
TRX input connector, 3 dB pi pad, QPD2018D -> QPD2018D -> QPD2060D -> QPD1022 with their synthesised matching
networks, folded bias lines, bridge-coin bosses, and the PA output blind via down to the L4 Wilkinson.
Every microstrip section keeps its synthesised width and centre-line length (90-degree corners, mitre ignored)."""
import json, numpy as np
from networks import ms_width, ms_elec_len, RO4350B_10mil as SUB
from geom import Board

F0 = 7.76e9; D = 17.85; L8 = 'B.Cu'
def w_of(Z): return float(ms_width(Z, SUB) * 1e3)
def l_of(Z, deg): return float(ms_elec_len(Z, deg, SUB, F0) * 1e3)
DIRS = {'E': (1, 0), 'S': (0, 1), 'W': (-1, 0), 'N': (0, -1)}
LEFT = {'E': 'N', 'N': 'W', 'W': 'S', 'S': 'E'}; RIGHT = {v: k for k, v in LEFT.items()}
ROT = {'E': 0, 'N': 90, 'W': 180, 'S': 270}          # KiCad footprint rotation (deg, CCW, y down)

class Turtle:
    def __init__(self, b, x, y, h, net, w, pfx):
        self.b, self.x, self.y, self.h, self.net, self.w, self.p = b, x, y, h, net, w, pfx
        self.len = 0.0
    def _rect(self, x0, y0, x1, y1, net=None, tag=''):
        self.b.rect(x0, y0, x1, y1, L8, net or self.net, tag)
    def seg(self, L, w=None, tag='ms'):
        w = self.w if w is None else w; dx, dy = DIRS[self.h]; x1, y1 = self.x + dx * L, self.y + dy * L
        if dx: self._rect(self.x, self.y - w / 2, x1, y1 + w / 2, tag=tag)
        else: self._rect(self.x - w / 2, self.y, x1 + w / 2, y1, tag=tag)
        self.x, self.y = x1, y1; self.len += L; return self
    def line(self, Z, L): self.w = w_of(Z); return self.seg(L)
    def turn(self, side):
        s = self.w / 2; self._rect(self.x - s, self.y - s, self.x + s, self.y + s, tag='corner')
        self.h = LEFT[self.h] if side == 'L' else RIGHT[self.h]; return self
    def stub(self, Z, deg, side):
        w = w_of(Z); L = l_of(Z, deg); hh = LEFT[self.h] if side == 'L' else RIGHT[self.h]; dx, dy = DIRS[hh]
        if dx: self._rect(self.x, self.y - w / 2, self.x + dx * L, self.y + w / 2, tag='stub')
        else: self._rect(self.x - w / 2, self.y, self.x + w / 2, self.y + dy * L, tag='stub')
    def part(self, kind, value, nets, x, y, h, ref=None):
        self.b.fps.append(dict(kind=kind, value=value, nets=nets, x=x, y=y, rot=ROT[h], ref=ref, layer=L8))
    def series(self, kind, value, new_net, L=1.0):
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * L / 2, self.y + dy * L / 2
        # copper lands under the 0402 pads (0.55 x 0.6), line ends meet the pads
        for s, n in ((-0.5, self.net), (0.5, new_net)):
            px, py = cx + dx * s, cy + dy * s
            hw = max(self.w / 2, 0.3)
            if dx: self._rect(px - 0.28, py - hw, px + 0.28, py + hw, n, 'land')
            else: self._rect(px - hw, py - 0.28, px + hw, py + 0.28, n, 'land')
        self.part(kind, value, [self.net, new_net], cx, cy, self.h)
        self.x, self.y = self.x + dx * L, self.y + dy * L; self.net = new_net; self.len += L; return self
    def parallel_RC(self, R, C, new_net):
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * 0.75, self.y + dy * 0.75
        ox, oy = (0, 0.4) if dx else (0.4, 0)
        for s, n in ((-0.5, self.net), (0.5, new_net)):
            px, py = cx + dx * s, cy + dy * s
            hw = max(self.w / 2, 0.75)
            if dx: self._rect(px - 0.28, py - hw, px + 0.28, py + hw, n, 'land')
            else: self._rect(px - hw, py - 0.28, px + hw, py + 0.28, n, 'land')
        self.part('R_0402', R, [self.net, new_net], cx - ox, cy - oy, self.h)
        self.part('C_0402', C, [self.net, new_net], cx + ox, cy + oy, self.h)
        self.x, self.y = self.x + dx * 1.5, self.y + dy * 1.5; self.net = new_net; self.len += 1.5; return self
    def bias(self, Z, deg, side, leg1, fold, cap, capval, feed_net, series_R=None, mid_net=None, via_layer='In5.Cu', via_dir='out'):
        """lambda/4 bias line: leg1 perpendicular, then turn `fold` (relative) for the rest; at its cold end an
        0402 bypass to a GND via and a blind via (B.Cu -> In5.Cu) to the bias network (gate: via a 50-ohm 0402)"""
        w = w_of(Z); L = l_of(Z, deg); hh = LEFT[self.h] if side == 'L' else RIGHT[self.h]
        sub = Turtle(self.b, self.x, self.y, hh, self.net, w, self.p)
        sub.seg(min(leg1, L), w, 'bias')
        if fold and L > leg1: sub.turn(fold); sub.seg(L - leg1, w, 'bias')
        elif L > leg1: sub.seg(L - leg1, w, 'bias')
        node = self.net
        if series_R:
            sub.series('R_0402', series_R, mid_net); node = mid_net
        # bypass cap straight on, GND via after it; DC feed via sideways
        sub.series(cap, capval, 'GND')
        gx, gy = sub.x + DIRS[sub.h][0] * 0.35, sub.y + DIRS[sub.h][1] * 0.35
        self._rect(gx - 0.35, gy - 0.35, gx + 0.35, gy + 0.35, 'GND', 'gndpad'); self.b.via(gx, gy, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        # feed via 0.9 mm to the side of the node just before the cap
        ex, ey = sub.x - DIRS[sub.h][0] * 1.0, sub.y - DIRS[sub.h][1] * 1.0
        vd = hh if via_dir == 'out' else (LEFT[LEFT[hh]])
        if not fold: vd = LEFT[sub.h] if via_dir in ('out', 'L') else RIGHT[sub.h]
        if via_dir in ('L', 'R'): vd = LEFT[sub.h] if via_dir == 'L' else RIGHT[sub.h]
        sdx, sdy = DIRS[vd]
        vx, vy = ex + sdx * 0.85, ey + sdy * 0.85
        self._rect(min(ex, vx) - 0.12, min(ey, vy) - 0.12, max(ex, vx) + 0.12, max(ey, vy) + 0.12, node, 'feed')
        self._rect(vx - 0.3, vy - 0.3, vx + 0.3, vy + 0.3, node, 'feedpad')
        self.b.via(vx, vy, feed_net or node, via_layer, 'B.Cu', 0.2, 0.45, 'bias')
        return (vx, vy)
    def die(self, name, size=1.0):
        dx, dy = DIRS[self.h]; g = 0.45; cx, cy = self.x + dx * (g + size / 2), self.y + dy * (g + size / 2)
        self._rect(cx - size / 2, cy - size / 2, cx + size / 2, cy + size / 2, 'GND', 'coin')
        self.part('DIE_' + name, name, [self.net, None, 'GND'], cx, cy, self.h)
        self.b.notes.append(('coin', dict(x=cx, y=cy, a=1.0)))
        self.x, self.y = self.x + dx * (2 * g + size), self.y + dy * (2 * g + size); self.len += 2 * g + size; return self
    def qfn(self, drain_net, boss_side):
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * 1.45, self.y + dy * 1.45
        gate = self.net
        self.part('QFN16_QPD1022', 'QPD1022', [gate, drain_net, 'GND'], cx, cy, self.h)
        hh = LEFT[self.h] if boss_side == 'L' else RIGHT[self.h]; ex, ey = DIRS[hh]
        lat, along, wl, wa = getattr(self, 'boss_geom', (3.2, -1.4, 2.0, 3.5))
        bc = (cx + ex * lat + dx * along, cy + ey * lat + dy * along)
        hx, hy = (wl / 2, wa / 2) if ex else (wa / 2, wl / 2)
        self._rect(bc[0] - hx, bc[1] - hy, bc[0] + hx, bc[1] + hy, 'GND', 'boss')
        self.b.notes.append(('bridge', dict(paddle=(cx, cy), boss=bc)))
        self.x, self.y = self.x + dx * 2.9, self.y + dy * 2.9; self.net = drain_net; self.len += 2.9; return self

def stage(t, p, dev, tag, F, Vd_net):
    x, y = p['x'], p['y']
    thb, oZ1, oth1, oZs, oths, oZ2, oth2 = x[:7]
    iZ1, ith1, iZs, iths, iZ2, ith2, R0, Rp, Cp = y[:9]
    def ln(Z, deg, key):
        L = l_of(Z, deg); f = F.get(key)
        if f:
            for (fr, side) in f:
                pass
            done = 0.0
            for (fr, side) in f:
                seg = L * fr - done; t.line(Z, seg); t.turn(side); done = L * fr
            t.line(Z, L - done)
        else: t.line(Z, L)
    t.series('C_0402', '10pF', f'{tag}_G')
    ln(iZ1, ith1, 'i1'); t.stub(iZs, iths, F.get('istub', 'R')); ln(iZ2, ith2, 'i2')
    gs = F.get('gside', 'L'); gleg = F.get('gleg', max(w_of(iZ2), w_of(iZ1), 1.5) / 2 + 0.55)
    gfold = F.get('gfold', gs)            # same letter -> fold back upstream, parallel to the IMN
    if F.get('gstraight'): gfold = None
    if F.get('gres'):   # resistive gate feed: 1 kOhm 0402 directly at the gate node (gate current ~uA), no lambda/4 line
        gl = F.get('gres_len', w_of(iZ2) / 2 + 0.45)
        t.bias(70, 90 * gl / l_of(70, 90), gs, gl, None, 'C_0402', '10pF', None, series_R='1k', mid_net=f'{tag}_VG', via_dir=F.get('gvia', 'out'))
    else:
        t.bias(70, 90, gs, gleg, gfold, 'C_0402', '10pF', None, series_R='50R', mid_net=f'{tag}_VG', via_dir=F.get('gvia', 'out'))
    if F.get('turn_before_rc'):
        t.line(50, F.get('rc_pre', 0.9)); t.turn(F['turn_before_rc']); t.line(50, F.get('rc_post', 0.9))
    if R0 > 0.5:
        t.series('R_0402', f'{R0:.1f}R', f'{tag}_G2')
    t.parallel_RC(f'{Rp:.0f}R', f'{Cp:.1f}pF', f'{tag}_G3')
    if F.get('turn_before_die'):
        t.line(50, 1.2); t.turn(F['turn_before_die']); t.line(50, 1.0)
    if dev == 'QPD1022': t.qfn(Vd_net, F.get('boss', 'R'))
    else: t.die(dev); t.net = Vd_net
    ds = F.get('dside', 'L'); dleg = F.get('dleg', max(w_of(oZ1), w_of(oZ2), 1.5) / 2 + 0.55)
    dfold = F.get('dfold', 'R' if ds == 'L' else 'L')   # opposite letter -> fold downstream, parallel to the OMN
    t.bias(60, thb, ds, dleg, dfold, 'C_0402', '20pF', Vd_net, via_dir=F.get('dvia', 'out'))
    ln(oZ1, oth1, 'o1'); t.stub(oZs, oths, F.get('ostub', 'R')); ln(oZ2, oth2, 'o2')
    need = w_of(oZs) / 2 + 0.75 - l_of(oZ2, oth2)
    if need > 0: t.line(50, need)                         # 50-ohm landing so the DC block clears the wide OMN stub
    t.series('C_0402', '10pF', f'{tag}_OUT')

PLAN = dict(
    D1=dict(gside='R', gleg=1.4, gfold='L', dside='R', dleg=1.4, dfold='L', istub='L', ostub='L'),
    D2=dict(gside='L', gleg=1.4, gfold='R', dside='L', dleg=1.4, dfold='R', istub='R', ostub='R'),
    D3=dict(gside='L', gleg=1.4, gfold='R', dside='L', dleg=1.4, dfold='R', istub='R', ostub='R'),
    PA=dict(gside='L', gleg=1.4, gfold='R', dside='L', dleg=1.4, dfold='R', istub='R', ostub='R', boss='R'),
)

def build(b, ox, oy, pfx, l4out, plan=PLAN, route=None):
    """l4out: dict from layout_l4.build (PA-output via position, already in board coordinates)"""
    dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa_q.json'))
    w50 = w_of(50); R = route or {}
    # TRX input connector (SMPM blind-mate jack) at top-right, signal leaves heading West
    cx0, cy0 = ox + R.get('conn_x', 15.3), oy + R.get('conn_y', 2.6)
    b.fps.append(dict(kind='SMPM_JACK', value='SMPM', nets=[f'{pfx}RFIN', 'GND'], x=cx0, y=cy0, rot=0, layer=L8))
    t = Turtle(b, cx0 - 0.0, cy0, 'W', f'{pfx}RFIN', w50, pfx)
    t.line(50, R.get('in1', 1.6))
    # 3 dB pi pad: series 17.6 ohm, shunts 292 ohm to GND
    for k, (Rv, nn) in enumerate((('17.4R', f'{pfx}PAD'),)):
        nodeA = t.net
        t.part('R_0402', '294R', [nodeA, 'GND'], t.x, t.y - 0.9, 'N')
        t.b.rect(t.x - 0.3, t.y - 1.95, t.x + 0.3, t.y - 1.35, L8, 'GND', 'gndpad'); t.b.via(t.x, t.y - 1.65, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        t.b.rect(t.x - 0.3, t.y - 0.45, t.x + 0.3, t.y + w50 / 2, L8, nodeA, 'land')
        t.series('R_0402', Rv, nn)
        t.part('R_0402', '294R', [nn, 'GND'], t.x, t.y - 0.9, 'N')
        t.b.rect(t.x - 0.3, t.y - 1.95, t.x + 0.3, t.y - 1.35, L8, 'GND', 'gndpad'); t.b.via(t.x, t.y - 1.65, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        t.b.rect(t.x - 0.3, t.y - 0.45, t.x + 0.3, t.y + w50 / 2, L8, nn, 'land')
    t.line(50, R.get('in2', 0.6)); t.turn('L')                      # now heading South (lane B, x ~ 13.1)
    t.line(50, R.get('in3', 0.8))
    stage(t, dq, 'QPD2018D', f'{pfx}D1', plan['D1'], '+8V')
    t.line(50, R.get('x1', 0.6)); t.turn('R'); t.line(50, R.get('x2', 6.0)); t.turn('L')   # cross to lane A, heading S
    t.line(50, R.get('x3', 0.5))
    stage(t, dq, 'QPD2018D', f'{pfx}D2', plan['D2'], '+8V')
    t.line(50, R.get('x4', 0.5))
    stage(t, d3, 'QPD2060D', f'{pfx}D3', plan['D3'], '+8V')
    t.line(50, R.get('x5', 0.5)); t.turn('L'); t.line(50, R.get('x6', 6.0)); t.turn('L')  # U-turn to lane B, heading N
    t.line(50, R.get('x7', 0.5))
    stage(t, dp, 'QPD1022', f'{pfx}PA', plan['PA'], '+20V')
    # PA output to the blind via (L8 -> L4)
    vx, vy = l4out['paout_via']
    end = (t.x, t.y)
    pts = [end, (end[0], vy), (vx, vy)] if abs(end[0] - vx) > 0.05 else [end, (vx, vy)]
    for a, c in zip(pts[:-1], pts[1:]):
        b.rect(min(a[0], c[0]) - w50 / 2, min(a[1], c[1]) - w50 / 2, max(a[0], c[0]) + w50 / 2, max(a[1], c[1]) + w50 / 2, L8, t.net, 'paout')
    # the via itself belongs to the L4 FEED net: the L8 copper must carry the same net
    b.rects[:] = [r if r[6] != 'paout' and not (r[5] == t.net and False) else r for r in b.rects]
    return t, end

def rename(b, old, new):
    b.rects[:] = [(r[0], r[1], r[2], r[3], r[4], new if r[5] == old else r[5], r[6]) for r in b.rects]
    for f in b.fps: f['nets'] = [new if n == old else n for n in f['nets']]
    for v in b.vias:
        if v['net'] == old: v['net'] = new

def column(b, ox, oy, pfx, plan=PLAN, route=None):
    import layout_l4
    o4 = layout_l4.build(b, ox, oy, pfx)
    t, end = build(b, ox, oy, pfx, o4, plan, route)
    rename(b, f'{pfx}PA_OUT', f'{pfx}FEED')
    return o4, t

if __name__ == '__main__':
    import viz_board as V
    from geom import check
    b = Board(); o4, t = column(b, 0, 0, 'P0_')
    bad = check(b, L8, clr=0.2, bounds=(0, 0, D, 4 * D), edge=0.3)
    print(len(bad), 'L8 violations'); [print(x) for x in bad[:30]]
    V.draw(b, [L8], '/tmp/l8.png', xlim=(-0.5, 18.35), ylim=(-0.5, 71.9), title='L8')

PLAN2 = dict(
    # lane B (x ~ 13), heading S: stubs East ('L' of S), bias West ('R' of S)
    D1=dict(istub='L', ostub='L', gside='R', dside='R'),
    # lane A (x ~ 4.6), heading S: stubs West ('R'), bias East ('L')
    D2=dict(istub='R', ostub='R', gside='L', dside='L'),
    # D3 starts in lane A heading S, turns East inside IMN TL1, then North inside IMN TL2 -> lane B heading N
    D3=dict(istub='L', i1=[(0.5, 'L')], i2=[(0.78, 'L')], ostub='R', gside='L', dside='L'),
    # lane B heading N: stubs East ('R' of N), bias West ('L' of N), bridge-coin boss East
    PA=dict(istub='R', ostub='L', gside='L', dside='R', boss='R'),
)
ROUTE2 = dict(conn_x=15.6, conn_y=2.4, lane_b=13.0, lane_a=4.6, a3=12.4)

def build2(b, ox, oy, pfx, l4out, plan=PLAN2, R=ROUTE2):
    dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa_q.json'))
    w50 = w_of(50)
    cx0, cy0 = ox + R['conn_x'], oy + R['conn_y']
    b.fps.append(dict(kind='SMPM_JACK', value='SMPM', nets=[f'{pfx}RFIN', 'GND'], x=cx0, y=cy0, rot=0, layer=L8))
    t = Turtle(b, cx0 - 0.9, cy0, 'W', f'{pfx}RFIN', w50, pfx)
    t.line(50, 0.4)
    nodeA = t.net
    def shunt(n):
        t.part('R_0402', '294R', [n, 'GND'], t.x, t.y - 0.9, 'N')
        t.b.rect(t.x - 0.3, t.y - 1.95, t.x + 0.3, t.y - 1.35, L8, 'GND', 'gndpad'); t.b.via(t.x, t.y - 1.65, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        t.b.rect(t.x - 0.3, t.y - 0.45, t.x + 0.3, t.y + w50 / 2, L8, n, 'land')
    shunt(nodeA); t.series('R_0402', '17.4R', f'{pfx}PAD'); shunt(f'{pfx}PAD')
    t.line(50, cx0 - 0.9 - 0.4 - 1.0 - (ox + R['lane_b']) ); t.turn('L')          # heading S in lane B
    t.line(50, R.get('a0', 0.6))
    stage(t, dq, 'QPD2018D', f'{pfx}D1', plan['D1'], '+8V')
    t.line(50, R.get('a1', 0.5)); t.turn('R'); t.line(50, (ox + R['lane_b']) - (ox + R['lane_a'])); t.turn('L')   # to lane A, heading S
    t.line(50, R.get('a2', 0.5))
    stage(t, dq, 'QPD2018D', f'{pfx}D2', plan['D2'], '+8V')
    t.line(50, R.get('a3', 0.5))
    stage(t, d3, 'QPD2060D', f'{pfx}D3', plan['D3'], '+8V')
    t.line(50, R.get('a4', 0.5))
    stage(t, dp, 'QPD1022', f'{pfx}PA', plan['PA'], '+20V')
    vx, vy = l4out['paout_via']; end = (t.x, t.y)
    pts = [end, (end[0], vy), (vx, vy)]
    for a, c in zip(pts[:-1], pts[1:]):
        b.rect(min(a[0], c[0]) - w50 / 2, min(a[1], c[1]) - w50 / 2, max(a[0], c[0]) + w50 / 2, max(a[1], c[1]) + w50 / 2, L8, t.net, 'paout')
    b.rect(vx - 0.35, vy - 0.35, vx + 0.35, vy + 0.35, L8, t.net, 'viapad')
    return t, end

def column2(b, ox, oy, pfx, plan=PLAN2, R=ROUTE2):
    import layout_l4
    o4 = layout_l4.build(b, ox, oy, pfx)
    t, end = build2(b, ox, oy, pfx, o4, plan, R)
    rename(b, f'{pfx}PA_OUT', f'{pfx}FEED')
    return o4, t, end

def report(b, show=25):
    from geom import check
    bad = check(b, L8, clr=0.2, bounds=(0, 0, D, 4 * D), edge=0.3)
    print(len(bad), 'L8 violations'); [print(x) for x in bad[:show]]
    return bad

PLAN3 = dict(
    # D1 starts heading West along the top, turns South inside IMN TL2 -> lane A
    D1=dict(istub='L', i2=[(0.10, 'L')], ostub='R', gside='L', dside='L', o1=[(0.05, 'R'), (0.40, 'L'), (0.50, 'L'), (0.75, 'R')]),
    D2=dict(istub='R', ostub='R', gside='L', dside='L', o1=[(0.05, 'R'), (0.40, 'L'), (0.50, 'L'), (0.75, 'R')]),
    D3=dict(istub='R', i2=[(0.02, 'L')], gside='L', gfold='R', turn_before_die='L', ostub='R', dside='L'),
    PA=dict(istub='R', ostub='L', gside='L', dside='R', boss='R'),
)
ROUTE3 = dict(conn_x=16.0, conn_y=4.6, pre=0.3, a2=20.0, a3=0.5, a4=0.5)

def build3(b, ox, oy, pfx, l4out, plan=PLAN3, R=ROUTE3):
    dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa_q.json'))
    w50 = w_of(50)
    cx0, cy0 = ox + R['conn_x'], oy + R['conn_y']
    b.fps.append(dict(kind='SMPM_JACK', value='SMPM', nets=[f'{pfx}RFIN', 'GND'], x=cx0, y=cy0, rot=0, layer=L8))
    t = Turtle(b, cx0 - 0.9, cy0, 'W', f'{pfx}RFIN', w50, pfx)
    t.line(50, 0.4)
    def shunt(n):
        t.part('R_0402', '294R', [n, 'GND'], t.x, t.y - 0.9, 'N')
        t.b.rect(t.x - 0.3, t.y - 1.95, t.x + 0.3, t.y - 1.35, L8, 'GND', 'gndpad'); t.b.via(t.x, t.y - 1.65, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        t.b.rect(t.x - 0.3, t.y - 0.45, t.x + 0.3, t.y + w50 / 2, L8, n, 'land')
    shunt(t.net); t.series('R_0402', '17.4R', f'{pfx}PAD'); shunt(f'{pfx}PAD')
    t.line(50, R['pre'])
    stage(t, dq, 'QPD2018D', f'{pfx}D1', plan['D1'], '+8V')
    t.line(50, R['a2'])
    stage(t, dq, 'QPD2018D', f'{pfx}D2', plan['D2'], '+8V')
    t.line(50, R['a3'])
    stage(t, d3, 'QPD2060D', f'{pfx}D3', plan['D3'], '+8V')
    t.line(50, R['a4'])
    stage(t, dp, 'QPD1022', f'{pfx}PA', plan['PA'], '+20V')
    vx, vy = l4out['paout_via']; end = (t.x, t.y)
    pts = [end, (end[0], vy), (vx, vy)]
    for a, c in zip(pts[:-1], pts[1:]):
        b.rect(min(a[0], c[0]) - w50 / 2, min(a[1], c[1]) - w50 / 2, max(a[0], c[0]) + w50 / 2, max(a[1], c[1]) + w50 / 2, L8, t.net, 'paout')
    b.rect(vx - 0.35, vy - 0.35, vx + 0.35, vy + 0.35, L8, t.net, 'viapad')
    return t, end

def column3(b, ox, oy, pfx, plan=PLAN3, R=ROUTE3):
    import layout_l4
    o4 = layout_l4.build(b, ox, oy, pfx)
    t, end = build3(b, ox, oy, pfx, o4, plan, R)
    rename(b, f'{pfx}PA_OUT', f'{pfx}FEED')
    return o4, t, end
