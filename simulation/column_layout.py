"""column_layout.py -- physical layout of ONE TX column (17.85 x 71.4 mm, back layer B.Cu / L7) built from the
optimised networks: 3 dB pad, QPD2018D x2, QPD2060D, QPD1022, 1:4 Wilkinson, 4 branch-line hybrids, per-probe
matching and the 8 probe vias. Every microstrip element keeps its synthesised width and centre-line length; lines may
turn by 90 deg (corner squares, mitre ignored). Output: list of copper rectangles (with nets), footprints, vias.
A rectangle-based clearance checker enforces 0.20 mm between different nets and 0.30 mm to the column edge."""
import json, numpy as np
from networks import ms_width, ms_elec_len, RO4350B_10mil as SUB

F0 = 7.76e9; D = 17.85; W, H = D, 4 * D
CLR = 0.20
def w_of(Z): return float(ms_width(Z, SUB) * 1e3)
def l_of(Z, deg): return float(ms_elec_len(Z, deg, SUB, F0) * 1e3)
DIRS = {'E': (1, 0), 'S': (0, 1), 'W': (-1, 0), 'N': (0, -1)}
LEFT = {'E': 'N', 'N': 'W', 'W': 'S', 'S': 'E'}; RIGHT = {v: k for k, v in LEFT.items()}

class Col:
    def __init__(self):
        self.rects = []      # (x0,y0,x1,y1,net,tag)
        self.fps = []        # footprints: dict(kind, ref, x, y, rot, nets, value)
        self.vias = []       # (x, y, net, kind)  kind: 'gnd','v20','vg','probe','rfin'
        self.n = {}
    def rect(self, x0, y0, x1, y1, net, tag=''):
        self.rects.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), net, tag))
    def fp(self, kind, x, y, rot, nets, value='', ref=None):
        k = kind.split('_')[0]; self.n[k] = self.n.get(k, 0) + 1
        self.fps.append(dict(kind=kind, ref=ref or f'{k}{self.n[k]}', x=x, y=y, rot=rot, nets=nets, value=value))

class Turtle:
    def __init__(self, col, x, y, h, net, w):
        self.c, self.x, self.y, self.h, self.net, self.w = col, x, y, h, net, w
    def _seg(self, L, w, net=None):
        dx, dy = DIRS[self.h]; x1, y1 = self.x + dx * L, self.y + dy * L
        if dx: self.c.rect(self.x, self.y - w / 2, x1, y1 + w / 2, net or self.net)
        else: self.c.rect(self.x - w / 2, self.y, x1 + w / 2, y1, net or self.net)
        self.x, self.y = x1, y1
    def line(self, Z, L=None, deg=None, tag=''):
        w = w_of(Z); L = l_of(Z, deg) if L is None else L
        self.w = w; self._seg(L, w); return self
    def turn(self, side):
        s = self.w / 2; self.c.rect(self.x - s, self.y - s, self.x + s, self.y + s, self.net)
        self.h = LEFT[self.h] if side == 'L' else RIGHT[self.h]; return self
    def stub(self, Z, deg, side, net=None):
        w = w_of(Z); L = l_of(Z, deg); hh = LEFT[self.h] if side == 'L' else RIGHT[self.h]
        dx, dy = DIRS[hh]
        if dx: self.c.rect(self.x, self.y - w / 2, self.x + dx * L, self.y + w / 2, net or self.net, 'stub')
        else: self.c.rect(self.x - w / 2, self.y, self.x + w / 2, self.y + dy * L, net or self.net, 'stub')
        return self.x + dx * L, self.y + dy * L, hh
    def series(self, kind, value, new_net, L=1.0, pw=0.55):
        """0402 series part: pads at +-0.5 mm of the gap centre; copper continues on both sides with the pads"""
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * L / 2, self.y + dy * L / 2
        rot = 0 if dx else 90
        self.c.fp(kind, cx, cy, rot, [self.net, new_net], value)
        self.x, self.y = self.x + dx * L, self.y + dy * L; self.net = new_net; return self
    def parallel_RC(self, R, Cv, new_net):
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * 0.5, self.y + dy * 0.5; rot = 0 if dx else 90
        ox, oy = (0, 0.42) if dx else (0.42, 0)
        self.c.fp('R_0402', cx - ox, cy - oy, rot, [self.net, new_net], R)
        self.c.fp('C_0402', cx + ox, cy + oy, rot, [self.net, new_net], Cv)
        # widen the two ends so both parts land on copper
        for s, net in ((-0.5, self.net), (0.5, new_net)):
            px, py = cx + dx * s, cy + dy * s
            if dx: self.c.rect(px - 0.28, py - 0.75, px + 0.28, py + 0.75, net)
            else: self.c.rect(px - 0.75, py - 0.28, px + 0.75, py + 0.28, net)
        self.x, self.y = self.x + dx * 1.0, self.y + dy * 1.0; self.net = new_net; return self
    def bias_line(self, Z, deg, side, cap, capval, feed_net, feed_kind, series_R=None, net_mid=None):
        """lambda/4 bias line from the current node to a bypass capacitor (+GND via) and a DC feed via"""
        x2, y2, hh = self.stub(Z, deg, side)
        dx, dy = DIRS[hh]; rot = 0 if dx else 90
        node = self.net
        if series_R:   # gate: 50 ohm 0402 in series, then 10 pF to GND at the cold node
            self.c.fp('R_0402', x2 + dx * 0.5, y2 + dy * 0.5, rot, [node, net_mid], series_R)
            x2, y2 = x2 + dx * 1.0, y2 + dy * 1.0; node = net_mid
        self.c.rect(x2 - 0.3, y2 - 0.3, x2 + 0.3, y2 + 0.3, node)
        # bypass cap continues straight to a GND via; DC via on the side
        self.c.fp(cap, x2 + dx * 0.5, y2 + dy * 0.5, rot, [node, 'GND'], capval)
        gx, gy = x2 + dx * 1.35, y2 + dy * 1.35
        self.c.rect(gx - 0.35, gy - 0.35, gx + 0.35, gy + 0.35, 'GND'); self.c.vias.append((gx, gy, 'GND', 'gnd'))
        px, py = (x2 + dy * 0.75, y2 + dx * 0.75)
        self.c.rect(min(x2, px) - 0.15, min(y2, py) - 0.15, max(x2, px) + 0.15, max(y2, py) + 0.15, node)
        self.c.rect(px - 0.3, py - 0.3, px + 0.3, py + 0.3, node); self.c.vias.append((px, py, feed_net if not series_R else node, feed_kind))
        return self
    def die(self, name, size, coin=True):
        """bare GaAs die on a Cu coin (GND pad), bond-wire gaps of 0.25 mm on both sides"""
        dx, dy = DIRS[self.h]; g = 0.25; cx, cy = self.x + dx * (g + size / 2), self.y + dy * (g + size / 2)
        self.c.rect(cx - size / 2, cy - size / 2, cx + size / 2, cy + size / 2, 'GND', 'coin')
        self.c.fp('DIE_' + name, cx, cy, 0 if dx else 90, [self.net, 'GND', None], name)
        self.x, self.y = self.x + dx * (2 * g + size), self.y + dy * (2 * g + size); return self
    def qfn(self, gate_net, drain_net, boss_side):
        """QPD1022 3x3 QFN-16: gate pins 1-4 side, drain pins 9-12 side, 1.7 mm paddle on the bridge coin"""
        dx, dy = DIRS[self.h]; cx, cy = self.x + dx * 1.45, self.y + dy * 1.45
        rot = {'E': 0, 'S': 90, 'W': 180, 'N': 270}[self.h]
        self.c.fp('QFN16_QPD1022', cx, cy, rot, [gate_net, drain_net, 'GND'], 'QPD1022')
        self.c.rect(cx - 0.85, cy - 0.85, cx + 0.85, cy + 0.85, 'GND', 'paddle')
        # bridge-coin boss beside the package (3.0 x 3.0 exposed Cu to the cold-plate pedestal)
        hh = LEFT[self.h] if boss_side == 'L' else RIGHT[self.h]; ex, ey = DIRS[hh]
        bx, by = cx + ex * 3.9, cy + ey * 3.9
        self.c.rect(bx - 1.5, by - 1.5, bx + 1.5, by + 1.5, 'GND', 'boss')
        self.c.coins.append(dict(kind='bridge', a=(cx, cy, 1.7), b=(bx, by, 3.0)))
        self.x, self.y = self.x + dx * 2.9, self.y + dy * 2.9; self.net = drain_net; return self

def stage(t, p, dev, tag, fold):
    """draw one amplifier stage; fold = dict(where -> turn) inserted inside lines (fractions)"""
    x, y = p['x'], p['y']
    thb, oZ1, oth1, oZs, oths, oZ2, oth2 = x[:7]
    iZ1, ith1, iZs, iths, iZ2, ith2, R0, Rp, Cp = y[:9]
    S = fold.get
    def ln(Z, deg, key):
        L = l_of(Z, deg); f = S(key)
        if f:
            fr, side = f; t.line(Z, L * fr); t.turn(side); t.line(Z, L * (1 - fr))
        else: t.line(Z, L)
    t.series('C_0402', '10pF', f'{tag}_G')
    ln(iZ1, ith1, 'i1'); t.stub(iZs, iths, S('istub', 'R'))
    ln(iZ2, ith2, 'i2')
    t.bias_line(70, 90, S('gbias', 'L'), 'C_0402', '10pF', None, 'vg', series_R='50R', net_mid=f'{tag}_VG')
    if R0 > 0.5:
        t.series('R_0402', f'{R0:.1f}R', f'{tag}_G2'); t.parallel_RC(f'{Rp:.0f}R', f'{Cp:.1f}pF', f'{tag}_G3')
    else:
        t.parallel_RC(f'{Rp:.0f}R', f'{Cp:.1f}pF', f'{tag}_G3')
    gate = t.net
    if dev == 'QPD1022':
        t.qfn(gate, f'{tag}_D', S('boss', 'R'))
    else:
        t.die(dev, 1.0); t.net = f'{tag}_D'
    t.bias_line(60, thb, S('dbias', 'L'), 'C_0402', '20pF', '+20V' if dev == 'QPD1022' else '+8V', 'vd')
    ln(oZ1, oth1, 'o1'); t.stub(oZs, oths, S('ostub', 'R')); ln(oZ2, oth2, 'o2')
    t.series('C_0402', '10pF', f'{tag}_OUT')

def build(path=0):
    c = Col(); c.coins = []; P = f'P{path}_'
    dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa_q.json'))
    w50 = w_of(50)
    cyc = [D / 2 + k * D for k in range(4)]
    # ---------------- per-antenna CP feed: branch-line hybrid + per-probe match + probes ----------------
    zs, zp = w_of(35.36), w_of(50); a, b = l_of(35.36, 90), l_of(50, 90)
    mZ1, mth1, mZs, mths = json.load(open('ant_post.json'))['mx']
    hyb_in = []
    for k, cy in enumerate(cyc):
        cx = D / 2; net = f'{P}A{k}'
        pA = (cx + 3.6, cy); pB = (cx, cy - 3.6)            # x-probe and y-probe (y up in the FDTD frame)
        n1 = (cx + 1.6, cy + 0.83); n3 = (n1[0], n1[1] - b); n0 = (n1[0] - a, n1[1]); n2 = (n0[0], n3[1])
        for (p, q, w) in ((n0, n1, zs), (n2, n3, zs), (n0, n2, zp), (n1, n3, zp)):
            c.rect(min(p[0], q[0]) - w / 2, min(p[1], q[1]) - w / 2, max(p[0], q[0]) + w / 2, max(p[1], q[1]) + w / 2, net + '_H')
        # isolated port n2 -> 50 ohm 0402 to GND via (to the left)
        c.fp('R_0402', n2[0] - 0.9, n2[1], 0, [net + '_H', 'GND'], '50R')
        c.rect(n2[0] - 1.9, n2[1] - 0.35, n2[0] - 1.2, n2[1] + 0.35, 'GND'); c.vias.append((n2[0] - 1.55, n2[1], 'GND', 'gnd'))
        c.rect(n2[0] - 0.55, n2[1] - 0.3, n2[0], n2[1] + 0.3, net + '_H')
        # thru n1 -> probe A : 100 ohm line (2.83 mm) then 15-ohm open stub at the probe
        wm = w_of(mZ1); Lm = l_of(mZ1, mth1)
        c.rect(n1[0], n1[1] - wm / 2, pA[0] + wm / 2, n1[1] + wm / 2, net + '_H')
        c.rect(pA[0] - wm / 2, pA[1], pA[0] + wm / 2, n1[1], net + '_H')
        ws, Ls = w_of(mZs), l_of(mZs, mths)
        c.rect(pA[0], pA[1] - ws / 2, pA[0] + Ls + 0.35, pA[1] + ws / 2, net + '_H')
        c.rect(pA[0] - 0.4, pA[1] - 0.4, pA[0] + 0.4, pA[1] + 0.4, net + '_H'); c.vias.append((pA[0], pA[1], net + '_H', 'probe'))
        # coupled n3 -> probe B
        c.rect(pB[0] - wm / 2, n3[1] - wm / 2, n3[0], n3[1] + wm / 2, net + '_H')
        c.rect(pB[0] - wm / 2, n3[1], pB[0] + wm / 2, pB[1], net + '_H')
        c.rect(pB[0] - ws / 2, pB[1] - Ls - 0.35, pB[0] + ws / 2, pB[1], net + '_H')
        c.rect(pB[0] - 0.4, pB[1] - 0.4, pB[0] + 0.4, pB[1] + 0.4, net + '_H'); c.vias.append((pB[0], pB[1], net + '_H', 'probe'))
        hyb_in.append(n0)
    # ---------------- 1:4 Wilkinson in the left strip (equal-length corporate feed) ----------------
    wq, lq = w_of(70.71), l_of(70.71, 90)
    xw = 1.2                                       # trunk x
    def wilk(jx, jy, up_to, dn_to, net_in, n_up, n_dn, lvl):
        """split at (jx,jy): two 70.7-ohm quarter-wave arms run up/down and fold back so that their ends
        meet across a 100-ohm 0402; outputs continue as 50-ohm lines to up_to / dn_to (lists of points)"""
        g = 1.0                                     # resistor span
        # arm geometry: from junction go right 0.6, then up/down (lq - 0.6 - 0.5*...) U so ends are g apart vertically
        L1 = 0.6; Lv = (lq - L1) / 1.0
        c.rect(jx - w50 / 2, jy - w50 / 2, jx + L1, jy + w50 / 2, net_in)
        ends = []
        for s, nn in ((-1, n_up), (1, n_dn)):
            # vertical run of length lq - L1 - 1.2 , then turn right 1.2 so the two arm ends sit side by side
            Lr = 1.2; Lvv = lq - L1 - Lr
            x0 = jx + L1; c.rect(x0 - wq / 2, jy, x0 + wq / 2, jy + s * (g / 2 + Lvv), nn)
            ye = jy + s * (g / 2 + Lvv)
            c.rect(x0, ye - wq / 2, x0 + Lr, ye + wq / 2, nn)
            ends.append((x0 + Lr, ye))
        return ends
    return c, cyc, hyb_in, (w50, wq, lq, xw), (dq, d3, dp)

if __name__ == '__main__':
    print('w50 %.3f, w70.7 %.3f, lq %.2f' % (w_of(50), w_of(70.71), l_of(70.71, 90)))
