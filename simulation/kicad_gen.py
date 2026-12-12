"""kicad_gen.py -- builds the KiCad 8-layer board of one 142.8 x 142.8 mm tile (8 x 2 columns, 64 elements) from the
geometry of layout_l4 (stripline CP feed, L4) and layout_l8 (PA line-up, L8), adds the stacked patches (L1/L2),
GND/+20 V planes, the In5 bias routing (A* router), GND stitching vias, power terminals and the board stack-up.
Writes ee433_tile.kicad_pcb / .kicad_pro."""
import sys, json, copy, heapq, math, uuid
import numpy as np
sys.path[:0] = ['/tmp', '.']
import layout_l8 as L, layout_l4 as L4
from geom import Board, check, LAYER_ORDER, via_layers
import try8

D = 17.85; COLH = 4 * D; NX, NY = 8, 2; TW, TH = NX * D, NY * COLH
PATCH = 9.0
LAYER_ID = {'F.Cu': 0, 'In1.Cu': 1, 'In2.Cu': 2, 'In3.Cu': 3, 'In4.Cu': 4, 'In5.Cu': 5, 'In6.Cu': 6, 'B.Cu': 31}

# ---------------------------------------------------------------- column template (prefix PX_)
def template():
    import show10
    b, o4, end, bad, c, pa = show10.build(a2=19.0, vdy=6.4)
    assert not bad, bad
    json.dump(dict(cfg=c, pa=pa, a2=19.0, vdy=6.4), open('l8_final_cfg.json', 'w'), indent=1, default=str)
    b.vias = [dict(v) for v in b.vias]
    for v in b.vias:   # drills: PA output via (L8->L4) 0.3/0.6, others as built
        if v['kind'] == 'paout': v['drill'], v['size'] = 0.3, 0.6
    # rename prefix P0_ -> PX_
    ren = lambda n: n.replace('P0_', 'PX_') if isinstance(n, str) else n
    b.tracks = [(p, w, ly, ren(n), t) for (p, w, ly, n, t) in b.tracks]
    b.rects = [r[:5] + (ren(r[5]), r[6]) for r in b.rects]
    for v in b.vias: v['net'] = ren(v['net'])
    for f in b.fps: f['nets'] = [ren(n) for n in f['nets']]
    return b, o4

IFX, IFY, IFP = 9.4, 28.6, 1.27
YBUS, XSP = 1.25, 16.6          # bias interface pad row (L8, free area of the column)
IF_NETS = ['PX_D1_VG', 'PX_D2_VG', 'PX_D3_VG', 'PX_PA_VG', '+8V', 'GND']

def add_interface(b):
    pins = {}
    for i, n in enumerate(IF_NETS):
        x = IFX + i * IFP
        b.rect(x - 0.45, IFY - 0.75, x + 0.45, IFY + 0.75, 'B.Cu', n, 'ifpad')
        b.fps.append(dict(kind='IFPAD', value=n.replace('PX_', ''), nets=[n], x=x, y=IFY, rot=0, layer='B.Cu'))
        if n == 'GND': b.via(x, IFY, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.45, 'gnd')
        else: b.via(x, IFY, n, 'In5.Cu', 'B.Cu', 0.2, 0.45, 'bias'); pins[n] = (x, IFY)
    return pins

def add_gnd_vias(b):
    """every GND copper piece / GND component pad on L8 gets at least one via to the L7 GND plane"""
    import padcheck as PC
    pieces = [(r[0], r[1], r[2], r[3]) for r in b.rects if r[4] == 'B.Cu' and r[5] == 'GND']
    for fp in b.fps:
        for q in PC.fp_pads(fp):
            if q[4] == 'GND': pieces.append(q[:4])
    holes = [(v['x'], v['y'], v['drill']) for v in b.vias]
    added = 0
    for (x0, y0, x1, y1) in pieces:
        if any(x0 <= v['x'] <= x1 and y0 <= v['y'] <= y1 for v in b.vias if v['net'] == 'GND'): continue
        if min(x1 - x0, y1 - y0) < 0.44: continue
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        if any(math.hypot(cx - hx, cy - hy) < (0.2 + hd) / 2 + 0.25 for hx, hy, hd in holes): continue
        b.via(cx, cy, 'GND', 'In6.Cu', 'B.Cu', 0.2, 0.4, 'gnd'); holes.append((cx, cy, 0.2)); added += 1
    print('gnd vias added', added)

# ---------------------------------------------------------------- In5 router (grid A*, 8-connected)
G = 0.05
def route_in5(b, start_pins, widths, clr=0.2, edge=0.35, extra_targets=None):
    nx, ny = int(round(D / G)) + 1, int(round(COLH / G)) + 1
    xs = np.arange(nx) * G; ys = np.arange(ny) * G
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    # obstacles: every via that crosses In5 (keyed by net) + routed tracks
    obst = [(v['x'], v['y'], v['size'] / 2, v['net']) for v in b.vias if 'In5.Cu' in via_layers(v)]
    routed = []   # (x0,y0,x1,y1,w,net)
    order = sorted(start_pins, key=lambda n: widths[n])
    for net in order:
        w = widths[net]
        blocked = np.zeros((nx, ny), bool)
        m = edge + w / 2
        blocked |= (X < m) | (X > D - m) | (Y < m) | (Y > COLH - m)
        blocked |= (abs(X - TX0) < TS / 2 + 0.5 + w / 2) & (abs(Y - TY0) < TS / 2 + 0.5 + w / 2)   # power-terminal via field
        for (x, y, r, n) in obst:
            if n == net: continue
            blocked |= (X - x) ** 2 + (Y - y) ** 2 < (r + clr + w / 2) ** 2
        for (x0, y0, x1, y1, ww, n) in routed:
            if n == net: continue
            dx, dy = x1 - x0, y1 - y0; L2 = dx * dx + dy * dy
            t = np.clip(((X - x0) * dx + (Y - y0) * dy) / L2, 0, 1) if L2 > 0 else 0
            blocked |= (X - (x0 + t * dx)) ** 2 + (Y - (y0 + t * dy)) ** 2 < (ww / 2 + clr + w / 2) ** 2
        targets = [(v['x'], v['y']) for v in b.vias if v['net'] == net and v['kind'] == 'bias']
        src = start_pins[net]
        tree = {(int(round(src[0] / G)), int(round(src[1] / G)))}
        targets.sort(key=lambda p: (p[0] - src[0]) ** 2 + (p[1] - src[1]) ** 2)
        targets += (extra_targets or {}).get(net, [])
        for (tx, ty) in targets:
            gi, gj = min(int(round(tx / G)), nx - 1), min(int(round(ty / G)), ny - 1)
            if (gi, gj) in tree: continue
            if gi in (0, nx - 1) or gj in (0, ny - 1):   # bus tie point on the column border: open a short corridor inward
                k = int(round((edge + w) / G)) + 2
                if gi == 0: blocked[0:k, gj] = False
                if gi == nx - 1: blocked[nx - k:nx, gj] = False
                if gj == 0: blocked[gi, 0:k] = False
                if gj == ny - 1: blocked[gi, ny - k:ny] = False
            path = astar(blocked, (gi, gj), tree)
            if path is None: raise RuntimeError(f'no route for {net} at {tx:.2f},{ty:.2f}')
            pts = simplify(path)
            for a, c in zip(pts[:-1], pts[1:]):
                seg = (a[0] * G, a[1] * G, c[0] * G, c[1] * G, w, net); routed.append(seg)
                b.track([(seg[0], seg[1]), (seg[2], seg[3])], w, 'In5.Cu', net, 'bias_rt')
            tree |= set(path)
    return routed

def astar(blocked, s, tree):
    nx, ny = blocked.shape; tl = np.array(list(tree))
    def h(p): return float(np.min(np.hypot(tl[:, 0] - p[0], tl[:, 1] - p[1])))
    for (i, j) in list(tree) + [s]: blocked[i, j] = False   # endpoints sit on their own vias
    openh = [(h(s), 0.0, s, None)]; came = {}; gbest = {s: 0.0}
    nb = [(1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1), (1, 1, 1.4142), (1, -1, 1.4142), (-1, 1, 1.4142), (-1, -1, 1.4142)]
    while openh:
        f, g, p, par = heapq.heappop(openh)
        if p in came: continue
        came[p] = par
        if p in tree:
            path = [p]
            while came[path[-1]] is not None: path.append(came[path[-1]])
            return path[::-1]
        for dx, dy, c in nb:
            q = (p[0] + dx, p[1] + dy)
            if not (0 <= q[0] < nx and 0 <= q[1] < ny) or blocked[q] or q in came: continue
            # penalise direction changes a little (cleaner tracks)
            pen = 0.3 if par is not None and (p[0] - par[0], p[1] - par[1]) != (dx, dy) else 0.0
            ng = g + c + pen
            if ng < gbest.get(q, 1e18):
                gbest[q] = ng; heapq.heappush(openh, (ng + h(q), ng, q, p))
    return None

def simplify(path):
    pts = [path[0]]
    for k in range(1, len(path) - 1):
        a, b_, c = pts[-1], path[k], path[k + 1]
        if (b_[0] - a[0]) * (c[1] - b_[1]) != (b_[1] - a[1]) * (c[0] - b_[0]): pts.append(b_)
    pts.append(path[-1]); return pts

# ---------------------------------------------------------------- tile assembly
def tile():
    b0, o4 = template()
    b0.rect(15.05, 2.6 - 0.278, 16.0, 2.6 + 0.278, 'B.Cu', 'PX_RFIN', 'ms')   # SMPM centre pin -> 50 ohm line
    pins = add_interface(b0)
    add_gnd_vias(b0)
    widths = {'+8V': 0.9, 'PX_D1_VG': 0.2, 'PX_D2_VG': 0.2, 'PX_D3_VG': 0.2, 'PX_PA_VG': 0.2}
    # +8V is a tile-wide net: tie points on the left/right column borders (row bus) and top/bottom (column spine)
    route_in5(b0, pins, widths, extra_targets={'+8V': [(0.0, YBUS), (D, YBUS)]})
    T = Board(); cols = []
    for j in range(NY):
        for i in range(NX):
            ox, oy = i * D, j * COLH; tag = f'C{j}{i}_'
            ren = lambda n, j=j: (f'+8V_ROW{j}' if n == '+8V' else n.replace('PX_', tag)) if isinstance(n, str) else n   # one LMR33640 buck per tile row
            cl = lambda x, y: (min(max(x, 2.0), TW - 2.0), min(max(y, 0.8), TH - 0.8))   # +8V row bus stops 1.6 mm from tile edge: +20V plane passes around it
            for (p, w, ly, n, t) in b0.tracks:
                pts = [(x + ox, y + oy) for x, y in p]
                if t == 'bias_rt': pts = [cl(x, y) for x, y in pts]
                T.track(pts, w, ly, ren(n), t)
            for r in b0.rects: T.rect(r[0] + ox, r[1] + oy, r[2] + ox, r[3] + oy, r[4], ren(r[5]), r[6])
            for v in b0.vias: vv = dict(v); vv['x'] += ox; vv['y'] += oy; vv['net'] = ren(v['net']); T.vias.append(vv)
            for f in b0.fps: ff = dict(f); ff['x'] += ox; ff['y'] += oy; ff['nets'] = [ren(n) for n in f['nets']]; ff['col'] = tag; T.fps.append(ff)
            for (p0, p1, wr, val) in o4['embR']:
                T.notes.append(('embR', dict(p0=(p0[0] + ox, p0[1] + oy), p1=(p1[0] + ox, p1[1] + oy), w=wr, val=val)))
            for k in range(4):
                cx, cy = ox + D / 2, oy + D / 2 + k * D
                T.notes.append(('patch', dict(x=cx, y=cy, net=f'{tag}FEED')))
            cols.append(tag)
    return T, b0, o4, cols

# power terminals: SMD press-fit/solder terminals on L8, blind via arrays to In5 (+20 V) / In6 (GND)
TERM = [  # (column index i, j, net) -> placed in the free area at (12.6, 18.5)
    (1, 0, '+20V'), (6, 0, 'GND'), (1, 1, 'GND'), (6, 1, '+20V'), (3, 0, '+20V'), (4, 1, '+20V'), (3, 1, 'GND'), (4, 0, 'GND')]
TX0, TY0, TS = 2.5, 33.0, 4.0
def add_terminals(T):
    for (i, j, net) in TERM:
        cx, cy = i * D + TX0, j * COLH + TY0
        T.rect(cx - TS / 2, cy - TS / 2, cx + TS / 2, cy + TS / 2, 'B.Cu', net, 'term')
        T.fps.append(dict(kind='PWR_TERM', value=net, nets=[net], x=cx, y=cy, rot=0, layer='B.Cu', col='T'))
        top = 'In5.Cu' if net == '+20V' else 'In6.Cu'
        for a in (-1.2, -0.4, 0.4, 1.2):
            for c in (-1.2, -0.4, 0.4, 1.2):
                T.via(cx + a, cy + c, net, top, 'B.Cu', 0.2, 0.45, 'pwr')

# GND stitching: through vias along the cell borders, kept only where every layer has room
def add_stitching(T, pitch=1.0):
    cand = []
    for k in range(NX + 1):
        x = min(max(k * D, 0.6), TW - 0.6)
        for y in np.arange(0.6, TH - 0.6 + 1e-9, pitch): cand.append((x, float(y)))
    for k in range(NY * 4 + 1):
        y = min(max(k * D, 0.6), TH - 0.6)
        for x in np.arange(0.6, TW - 0.6 + 1e-9, pitch): cand.append((float(x), y))
    # inner-cell fence ring around each probe pair / hybrid is not added (would cut the stripline)
    keep = []
    test = Board(); test.tracks, test.rects, test.vias = T.tracks, T.rects, list(T.vias)
    from geom import items, dist
    cache = {ly: items(T, ly) for ly in LAYER_ORDER}
    patches = [(p['x'], p['y']) for kind, p in T.notes if kind == 'patch']
    r = 0.3; seen = set(); grid = {}; vgrid = {}
    for v in T.vias: vgrid.setdefault((int(v['x'] // 2), int(v['y'] // 2)), []).append((v['x'], v['y'], v['drill']))
    for (x, y) in cand:
        key = (round(x, 2), round(y, 2))
        if key in seen: continue
        seen.add(key)
        if any(abs(x - px) < PATCH / 2 + 0.4 and abs(y - py) < PATCH / 2 + 0.4 for px, py in patches): continue
        if (x < 2.8 or x > TW - 2.8) and any(abs(y - (j * COLH + YBUS)) < 2.5 for j in range(NY)): continue   # keep +20V plane neck open
        me = ('c', (x, y, r), 'GND', 'stitch', (x - r, y - r, x + r, y + r)); ok = True
        for ly in ('In3.Cu', 'In5.Cu', 'B.Cu', 'In1.Cu'):
            need = 0.5 if ly == 'In3.Cu' else 0.25
            for it in cache[ly]:
                if it[2] == 'GND' and ly != 'B.Cu': continue
                bb = it[4]
                if bb[0] > x + r + need or bb[2] < x - r - need or bb[1] > y + r + need or bb[3] < y - r - need: continue
                if dist(me, it) < need: ok = False; break
            if not ok: break
        if ok:
            gk = (int(x // 2), int(y // 2))
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    for (vx, vy) in grid.get((gk[0] + di, gk[1] + dj), []):
                        if math.hypot(vx - x, vy - y) < 1.0: ok = False
            for (hx, hy, hd) in vgrid.get((int(x // 2), int(y // 2)), []) + sum([vgrid.get((int(x // 2) + di, int(y // 2) + dj), []) for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)], []):
                if math.hypot(hx - x, hy - y) < (0.3 + hd) / 2 + 0.3: ok = False
        if ok: grid.setdefault((int(x // 2), int(y // 2)), []).append((x, y))
        if ok: keep.append((x, y))
    for (x, y) in keep: T.via(x, y, 'GND', 'F.Cu', 'B.Cu', 0.3, 0.6, 'stitch')
    return len(keep)

# ---------------------------------------------------------------- KiCad writer
def U(): return str(uuid.uuid4())
def f(v): return f'{v:.4f}'.rstrip('0').rstrip('.')

FP_LIB = 'EE433'
SMPM_GND = [(0.9, -0.9), (0.9, 0.9), (0.0, 0.95)]
def pad_line(num, shape, x, y, w, h, layers, net, nets, rot=0, extra=''):
    nid = nets.get(net, 0)
    nn = f' (net {nid} "{net}")' if net else ''
    ly = ' '.join(f'"{l}"' for l in layers)
    return f'    (pad "{num}" smd {shape} (at {f(x)} {f(y)} {f(rot)}) (size {f(w)} {f(h)}) (layers {ly}){nn}{extra} (uuid "{U()}"))\n'

def footprint(name, ref, value, x, y, layer, pads, graphics='', attr='smd', mirror=True):
    side = 'B' if layer == 'B.Cu' else 'F'
    just = ' (justify mirror)' if side == 'B' else ''
    s = f'  (footprint "{FP_LIB}:{name}" (layer "{layer}") (uuid "{U()}") (at {f(x)} {f(y)})\n'
    s += f'    (property "Reference" "{ref}" (at 0 0 0) (layer "{side}.Fab") (uuid "{U()}") (effects (font (size 0.3 0.3) (thickness 0.05)){just}))\n'
    s += f'    (property "Value" "{value}" (at 0 0.4 0) (layer "{side}.Fab") (hide yes) (uuid "{U()}") (effects (font (size 0.3 0.3) (thickness 0.05)){just}))\n'
    s += f'    (attr {attr})\n' + graphics + ''.join(pads) + '  )\n'
    return s

def rot_xy(dx, dy, deg):
    a = math.radians(deg); return dx * math.cos(a) + dy * math.sin(a), -dx * math.sin(a) + dy * math.cos(a)

def write_pcb(T, path, nfiles):
    nets = {'': 0}
    def addn(n):
        if n and n not in nets: nets[n] = len(nets)
    for (_, _, _, n, _) in T.tracks: addn(n)
    for r in T.rects: addn(r[5])
    for v in T.vias: addn(v['net'])
    for fp in T.fps:
        for n in fp['nets']: addn(n)
    for kind, p in T.notes:
        if kind == 'patch': addn(p['net'])
    out = []
    out.append('(kicad_pcb (version 20240108) (generator "ee433_kicad_gen") (generator_version "8.0")\n')
    out.append('  (general (thickness 4.462) (legacy_teardrops no))\n  (paper "A3")\n')
    out.append('''  (title_block (title "EE-433 FR3 massive-MIMO TX panel - tile (64 elements)") (date "2026-12-11") (rev "v4") (company "EE-433 term project")
    (comment 1 "8 Cu, sequential lamination: buried In1-In3 (probes), In2-In3 (iso GND); blind B.Cu-In3 (PA out), B.Cu-In5/In6")
    (comment 2 "Embedded thin-film resistors (Ohmega-Ply 50 ohm/sq) on In3: drawn on User.1"))
''')
    out.append('''  (layers
    (0 "F.Cu" signal "L1_parasitic_patch") (1 "In1.Cu" signal "L2_driven_patch") (2 "In2.Cu" power "L3_GND") (3 "In3.Cu" signal "L4_stripline")
    (4 "In4.Cu" power "L5_GND") (5 "In5.Cu" mixed "L6_+20V_bias") (6 "In6.Cu" power "L7_GND") (31 "B.Cu" signal "L8_PA_microstrip")
    (32 "B.Adhes" user "B.Adhesive") (33 "F.Adhes" user "F.Adhesive") (34 "B.Paste" user) (35 "F.Paste" user) (36 "B.SilkS" user "B.Silkscreen")
    (37 "F.SilkS" user "F.Silkscreen") (38 "B.Mask" user) (39 "F.Mask" user) (40 "Dwgs.User" user "User.Drawings") (41 "Cmts.User" user "User.Comments")
    (42 "Eco1.User" user "User.Eco1") (43 "Eco2.User" user "User.Eco2") (44 "Edge.Cuts" user) (45 "Margin" user) (46 "B.CrtYd" user "B.Courtyard")
    (47 "F.CrtYd" user "F.Courtyard") (48 "B.Fab" user) (49 "F.Fab" user) (50 "User.1" user "Embedded_R") (51 "User.2" user "Bridge_coin"))
''')
    def diel(name, t, mat, er, tand):
        return f'      (layer "{name}" (type "core") (thickness {t}) (material "{mat}") (epsilon_r {er}) (loss_tangent {tand}))\n'
    st = '  (setup\n    (stackup\n'
    st += '      (layer "F.SilkS" (type "Top Silk Screen"))\n      (layer "F.Mask" (type "Top Solder Mask") (thickness 0.01))\n'
    seq = [('F.Cu', 0.018), ('d1', 1.626, 'RO4730G3 1.524 + RO4450F 0.102', 3.0, 0.0028), ('In1.Cu', 0.018),
           ('d2', 1.626, 'RO4730G3 1.524 + RO4450F 0.102', 3.0, 0.0028), ('In2.Cu', 0.018),
           ('d3', 0.254, 'RO4350B', 3.66, 0.0037), ('In3.Cu', 0.018),
           ('d4', 0.270, 'RO4450F 0.102 + RO4350B 0.168', 3.6, 0.004), ('In4.Cu', 0.035),
           ('d5', 0.1, 'FR4 high-Tg', 4.3, 0.02), ('In5.Cu', 0.035), ('d6', 0.1, 'FR4 high-Tg', 4.3, 0.02), ('In6.Cu', 0.035),
           ('d7', 0.254, 'RO4350B', 3.66, 0.0037), ('B.Cu', 0.035)]
    k = 1
    for e in seq:
        if e[0].startswith('d'):
            st += diel(f'dielectric {k}', e[1], e[2], e[3], e[4]); k += 1
        else:
            st += f'      (layer "{e[0]}" (type "copper") (thickness {e[1]}))\n'
    st += '      (layer "B.Mask" (type "Bottom Solder Mask") (thickness 0.01))\n      (layer "B.SilkS" (type "Bottom Silk Screen"))\n'
    st += '      (copper_finish "ENIG") (dielectric_constraints no))\n'
    st += '    (pad_to_mask_clearance 0.05) (allow_soldermask_bridges_in_footprints no)\n'
    st += '    (pcbplotparams (layerselection 0x00010fc_ffffffff) (plot_on_all_layers_selection 0x0000000_00000000) (disableapertmacros no) (usegerberextensions no) (usegerberattributes yes) (usegerberadvancedattributes yes) (creategerberjobfile yes) (dashed_line_dash_ratio 12.0) (dashed_line_gap_ratio 3.0) (svgprecision 4) (plotframeref no) (viasonmask no) (mode 1) (useauxorigin no) (hpglpennumber 1) (hpglpenspeed 20) (hpglpendiameter 15.0) (pdf_front_fp_property_popups yes) (pdf_back_fp_property_popups yes) (dxfpolygonmode yes) (dxfimperialunits yes) (dxfusepcbnewfont yes) (psnegative no) (psa4output no) (plotreference yes) (plotvalue yes) (plotfptext yes) (plotinvisibletext no) (sketchpadsonfab no) (subtractmaskfromsilk no) (outputformat 1) (mirror no) (drillshape 0) (scaleselection 1) (outputdirectory "gerber/"))\n'
    st += '  )\n'
    out.append(st)
    for n, i in sorted(nets.items(), key=lambda kv: kv[1]): out.append(f'  (net {i} "{n}")\n')
    # ---- microstrip / pad copper on B.Cu grouped per net into "MS" footprints (rect pads, Cu only)
    groups = {}
    for r in T.rects:
        groups.setdefault((r[4], r[5]), []).append(r)
    ms_i = 0
    for (ly, net), rs in groups.items():
        # one footprint per net (anchor = first rect centre)
        ax, ay = (rs[0][0] + rs[0][2]) / 2, (rs[0][1] + rs[0][3]) / 2
        pads = []
        for r in rs:
            cx, cy = (r[0] + r[2]) / 2, (r[1] + r[3]) / 2
            w, h = r[2] - r[0], r[3] - r[1]
            if w < 1e-3 or h < 1e-3: continue
            w += 0.01; h += 0.01      # 5 um overlap so abutting sections are connected in KiCad
            layers = [ly] + (['B.Mask'] if r[6] in ('land', 'term', 'ifpad', 'gndpad', 'feedpad', 'boss', 'viapad') else [])
            pads.append(pad_line('1', 'rect', cx - ax, cy - ay, w, h, layers, net, nets))
        ms_i += 1
        out.append(footprint('MS_COPPER', f'MS{ms_i}', net, ax, ay, 'B.Cu' if ly == 'B.Cu' else 'F.Cu', pads, attr='smd board_only exclude_from_pos_files exclude_from_bom'))
    # ---- components
    refc = {}
    def ref(prefix):
        refc[prefix] = refc.get(prefix, 0) + 1; return f'{prefix}{refc[prefix]}'
    for fp in T.fps:
        k, x, y, rot, nn = fp['kind'], fp['x'], fp['y'], fp['rot'], fp['nets']
        pads = []
        if k in ('R_0402', 'C_0402'):
            for s, n in ((-0.5, nn[0]), (0.5, nn[1])):
                dx, dy = rot_xy(s, 0, rot)
                pads.append(pad_line('1' if s < 0 else '2', 'roundrect', dx, dy, 0.5, 0.55, ['B.Cu', 'B.Paste', 'B.Mask'], n, nets, rot, ' (roundrect_rratio 0.25)'))
            gr = f'    (fp_rect (start -0.5 -0.25) (end 0.5 0.25) (stroke (width 0.05) (type solid)) (fill none) (layer "B.Fab") (uuid "{U()}"))\n'
            out.append(footprint(f'{k}_RF', ref('R' if k[0] == 'R' else 'C'), fp['value'], x, y, 'B.Cu', pads, gr))
        elif k.startswith('DIE_'):
            gate, _, gnd = nn
            for s, n in ((-0.85, gate), (0.85, None)):
                dx, dy = rot_xy(s, 0, rot)
                if n is None: continue
                pads.append(pad_line('G', 'rect', dx, dy, 0.3, 0.3, ['B.Cu'], n, nets))
            pads.append(pad_line('S', 'rect', 0, 0, 1.0, 1.0, ['B.Cu', 'B.Mask'], 'GND', nets))
            out.append(footprint(k, ref('U'), fp['value'] + ' (die, AuSn on Cu coin, 0.7 mil Au bonds)', x, y, 'B.Cu', pads))
        elif k == 'QFN16_QPD1022':
            gate, drain, gnd = nn
            for side, n in ((-1, gate), (1, drain)):
                for p in (-0.75, -0.25, 0.25, 0.75):
                    dx, dy = rot_xy(side * 1.375, p, rot)
                    pads.append(pad_line(f'{"G" if side < 0 else "D"}{p:+.2f}', 'rect', dx, dy, 0.55, 0.25, ['B.Cu', 'B.Paste', 'B.Mask'], n, nets, rot))
            for side in (-1, 1):
                for p in (-0.75, -0.25, 0.25, 0.75):
                    dx, dy = rot_xy(p, side * 1.375, rot)
                    pads.append(pad_line(f'N{side}{p:+.2f}', 'rect', dx, dy, 0.25, 0.55, ['B.Cu', 'B.Paste', 'B.Mask'], None, nets, rot))   # NC pins
            pads.append(pad_line('EP', 'rect', 0, 0, 1.7, 1.7, ['B.Cu', 'B.Paste', 'B.Mask'], 'GND', nets))
            gr = f'    (fp_rect (start -1.5 -1.5) (end 1.5 1.5) (stroke (width 0.05) (type solid)) (fill none) (layer "B.Fab") (uuid "{U()}"))\n'
            out.append(footprint('QFN-16_3x3_QPD1022_bridge_coin', ref('Q'), 'QPD1022SR', x, y, 'B.Cu', pads, gr))
        elif k == 'SMPM_JACK':
            pads.append(pad_line('1', 'circle', 0, 0, 0.5, 0.5, ['B.Cu', 'B.Paste', 'B.Mask'], nn[0], nets))
            for a, c in SMPM_GND:
                pads.append(pad_line('2', 'rect', a, c, 0.6, 0.6, ['B.Cu', 'B.Paste', 'B.Mask'], 'GND', nets))
            out.append(footprint('SMPM_PCB_Jack_SMT', ref('J'), 'SMPM blind-mate SMT jack', x, y, 'B.Cu', pads))
        elif k == 'IFPAD':
            pads.append(pad_line('1', 'rect', 0, 0, 0.9, 1.5, ['B.Cu', 'B.Mask'], nn[0], nets))
            out.append(footprint('Bias_interface_pad', ref('TP'), fp['value'], x, y, 'B.Cu', pads))
        elif k == 'PWR_TERM':
            pads.append(pad_line('1', 'rect', 0, 0, TS, TS, ['B.Cu', 'B.Paste', 'B.Mask'], nn[0], nets))
            out.append(footprint('Wurth_REDCUBE_SMT_terminal', ref('PW'), 'Wurth REDCUBE SMT ' + nn[0], x, y, 'B.Cu', pads))
    # ---- patches: driven (In1.Cu, net FEED) as filled zones, parasitic (F.Cu, no net) as zones
    def zone(net, layer, poly, filled=True, prio=0, clearance=0.2, island='always'):
        nid = nets.get(net, 0)
        pts = ' '.join(f'(xy {f(x)} {f(y)})' for x, y in poly)
        s = f'  (zone (net {nid}) (net_name "{net}") (layer "{layer}") (uuid "{U()}") (hatch edge 0.5)\n'
        s += f'    (priority {prio})\n' if prio else ''
        s += f'    (connect_pads yes (clearance {clearance})) (min_thickness 0.15) (filled_areas_thickness no)\n'
        s += f'    (fill yes (thermal_gap 0.25) (thermal_bridge_width 0.3) (island_removal_mode 1) (island_area_min 0.5))\n'
        s += f'    (polygon (pts {pts}))\n'
        if filled: s += f'    (filled_polygon (layer "{layer}") (pts {pts}))\n'
        s += '  )\n'
        return s
    for kind, p in T.notes:
        if kind != 'patch': continue
        x, y, h = p['x'], p['y'], PATCH / 2
        sq = [(x - h, y - h), (x + h, y - h), (x + h, y + h), (x - h, y + h)]
        out.append(zone(p['net'], 'In1.Cu', sq, True, 5, 0.3))
        out.append(zone('', 'F.Cu', sq, True, 5, 0.3))
    # ---- planes (KiCad fills them: Edit > Fill all zones)
    rect = [(0.2, 0.2), (TW - 0.2, 0.2), (TW - 0.2, TH - 0.2), (0.2, TH - 0.2)]
    for ly in ('In2.Cu', 'In4.Cu', 'In6.Cu'): out.append(zone('GND', ly, rect, False, 0, 0.25))
    out.append(zone('+20V', 'In5.Cu', rect, False, 0, 0.3))
    # ---- tracks
    for (pts, w, ly, n, t) in T.tracks:
        for a, c in zip(pts[:-1], pts[1:]):
            if math.hypot(a[0] - c[0], a[1] - c[1]) < 1e-4: continue
            out.append(f'  (segment (start {f(a[0])} {f(a[1])}) (end {f(c[0])} {f(c[1])}) (width {f(w)}) (layer "{ly}") (net {nets[n]}) (uuid "{U()}"))\n')
    # ---- vias
    for v in T.vias:
        thr = (v['top'], v['bot']) == ('F.Cu', 'B.Cu')
        kw = '' if thr else ' blind'
        out.append(f'  (via{kw} (at {f(v["x"])} {f(v["y"])}) (size {f(v["size"])}) (drill {f(v["drill"])}) (layers "{v["top"]}" "{v["bot"]}") (net {nets[v["net"]]}) (uuid "{U()}"))\n')
    # ---- embedded resistors (User.1) and notes
    for kind, p in T.notes:
        if kind == 'embR':
            (x0, y0), (x1, y1) = p['p0'], p['p1']; cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            L_ = math.hypot(x1 - x0, y1 - y0); ux, uy = (x1 - x0) / L_, (y1 - y0) / L_; nx_, ny_ = -uy * p['w'] / 2, ux * p['w'] / 2
            poly = [(x0 + nx_ - cx, y0 + ny_ - cy), (x1 + nx_ - cx, y1 + ny_ - cy), (x1 - nx_ - cx, y1 - ny_ - cy), (x0 - nx_ - cx, y0 - ny_ - cy)]
            pts = ' '.join(f'(xy {f(a)} {f(b)})' for a, b in poly)
            gr = f'    (fp_poly (pts {pts}) (stroke (width 0) (type solid)) (fill solid) (layer "User.1") (uuid "{U()}"))\n'
            out.append(footprint('R_Embedded_OhmegaPly_50ohm_sq', ref('RE'), p['val'] + ' embedded NiP thin film (In3)', cx, cy, 'B.Cu', [], gr, attr='smd board_only exclude_from_pos_files'))
    # ---- outline
    out.append(f'  (gr_rect (start 0 0) (end {f(TW)} {f(TH)}) (stroke (width 0.1) (type solid)) (fill none) (layer "Edge.Cuts") (uuid "{U()}"))\n')
    out.append(f'  (gr_text "EE-433 FR3 TX tile 64 el. / 8 Cu / L8 view" (at {f(TW/2)} {f(TH - 0.8)} 0) (layer "B.SilkS") (uuid "{U()}") (effects (font (size 0.6 0.6) (thickness 0.1)) (justify mirror)))\n')
    out.append(')\n')
    open(path, 'w').write(''.join(out))
    return nets

if __name__ == '__main__':
    T, b0, o4, cols = tile()
    add_terminals(T)
    ns = add_stitching(T)
    # checks on every layer
    tot = 0
    for ly in LAYER_ORDER:
        if ly in ('F.Cu', 'In1.Cu'): continue
        bad = check(T, ly, clr=0.2 if ly != 'In3.Cu' else 0.15, bounds=(0, 0, TW, TH), edge=0.3)
        print(ly, len(bad), bad[:3]); tot += len(bad)
    nets = write_pcb(T, 'kicad/ee433_tile.kicad_pcb', 0)
    print('stitch vias', ns, 'nets', len(nets), 'vias', len(T.vias), 'fps', len(T.fps), 'tracks', len(T.tracks))
    json.dump(dict(stitch=ns, nets=len(nets), vias=len(T.vias), fps=len(T.fps), viol=tot,
                   vias_by_kind={k: sum(1 for v in T.vias if v['kind'] == k) for k in set(v['kind'] for v in T.vias)},
                   fps_by_kind={k: sum(1 for v in T.fps if v['kind'] == k) for k in set(v['kind'] for v in T.fps)}),
              open('kicad/tile_stats.json', 'w'), indent=1)
