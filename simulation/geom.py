"""geom.py -- tiny PCB geometry model shared by the layout scripts: tracks (polylines with width), rectangles
(square-ended copper, e.g. microstrip sections and pads), circles (via pads), each with layer and net; a clearance
checker (different nets, same layer) based on exact segment/segment and point/rect distances."""
import numpy as np

class Board:
    def __init__(self):
        self.tracks = []   # (pts[(x,y)...], w, layer, net, tag)
        self.rects = []    # (x0,y0,x1,y1, layer, net, tag)
        self.circles = []  # (x,y,r, layers(set), net, tag)
        self.vias = []     # dict(x,y,drill,size,layers(top,bot),net,kind)
        self.fps = []      # footprints
        self.notes = []    # (layer, kind, data)
    def track(self, pts, w, layer, net, tag=''):
        self.tracks.append(([tuple(map(float, p)) for p in pts], float(w), layer, net, tag))
    def rect(self, x0, y0, x1, y1, layer, net, tag=''):
        self.rects.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), layer, net, tag))
    def via(self, x, y, net, top, bot, drill=0.2, size=0.45, kind='via'):
        self.vias.append(dict(x=float(x), y=float(y), net=net, top=top, bot=bot, drill=drill, size=size, kind=kind))

LAYER_ORDER = ['F.Cu', 'In1.Cu', 'In2.Cu', 'In3.Cu', 'In4.Cu', 'In5.Cu', 'In6.Cu', 'B.Cu']
def via_layers(v):
    i, j = LAYER_ORDER.index(v['top']), LAYER_ORDER.index(v['bot'])
    return set(LAYER_ORDER[min(i, j):max(i, j) + 1])

def _segseg(p1, p2, q1, q2):
    p1, p2, q1, q2 = map(np.asarray, (p1, p2, q1, q2))
    def pt_seg(p, a, b):
        ab = b - a; t = 0.0 if not ab.any() else np.clip(np.dot(p - a, ab) / np.dot(ab, ab), 0, 1)
        return np.linalg.norm(p - (a + t * ab))
    # intersection test
    def ccw(a, b, c): return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2, d3, d4 = ccw(q1, q2, p1), ccw(q1, q2, p2), ccw(p1, p2, q1), ccw(p1, p2, q2)
    if ((d1 > 0) != (d2 > 0)) and ((d3 > 0) != (d4 > 0)): return 0.0
    return min(pt_seg(p1, q1, q2), pt_seg(p2, q1, q2), pt_seg(q1, p1, p2), pt_seg(q2, p1, p2))

def _rect_rect(a, b):
    dx = max(a[0] - b[2], b[0] - a[2], 0); dy = max(a[1] - b[3], b[1] - a[3], 0); return np.hypot(dx, dy)
def _seg_rect(p, q, r):
    if r[0] <= p[0] <= r[2] and r[1] <= p[1] <= r[3]: return 0.0
    if r[0] <= q[0] <= r[2] and r[1] <= q[1] <= r[3]: return 0.0
    cs = [(r[0], r[1]), (r[2], r[1]), (r[2], r[3]), (r[0], r[3])]
    return min(_segseg(p, q, cs[i], cs[(i + 1) % 4]) for i in range(4))

def items(board, layer):
    out = []
    for pts, w, ly, net, tag in board.tracks:
        if ly != layer: continue
        for a, b in zip(pts[:-1], pts[1:]):
            out.append(('s', (a, b, w), net, tag, (min(a[0], b[0]) - w / 2, min(a[1], b[1]) - w / 2, max(a[0], b[0]) + w / 2, max(a[1], b[1]) + w / 2)))
    for r in board.rects:
        if r[4] == layer: out.append(('r', r[:4], r[5], r[6], r[:4]))
    for v in board.vias:
        if layer in via_layers(v):
            rr = v['size'] / 2; out.append(('c', (v['x'], v['y'], rr), v['net'], v['kind'], (v['x'] - rr, v['y'] - rr, v['x'] + rr, v['y'] + rr)))
    for (x, y, r, lys, net, tag) in board.circles:
        if layer in lys: out.append(('c', (x, y, r), net, tag, (x - r, y - r, x + r, y + r)))
    return out

def dist(a, b):
    ka, ga = a[0], a[1]; kb, gb = b[0], b[1]
    if ka == 'c' and kb == 'c': return np.hypot(ga[0] - gb[0], ga[1] - gb[1]) - ga[2] - gb[2]
    if ka == 'c': a, b, ka, kb, ga, gb = b, a, kb, ka, gb, ga
    if kb == 'c':
        pt = (gb[0], gb[1]); r = gb[2]
        if ka == 's': return _segseg(ga[0], ga[1], pt, pt) - ga[2] / 2 - r
        return _seg_rect(pt, pt, ga) - r
    if ka == 's' and kb == 's': return _segseg(ga[0], ga[1], gb[0], gb[1]) - ga[2] / 2 - gb[2] / 2
    if ka == 'r' and kb == 'r': return _rect_rect(ga, gb)
    if ka == 'r': a, b, ga, gb = b, a, gb, ga
    return _seg_rect(ga[0], ga[1], gb) - ga[2] / 2

def check(board, layer, clr=0.2, bounds=None, edge=0.3, ignore=lambda n1, n2: False):
    it = items(board, layer); bad = []
    bb = np.array([i[4] for i in it])
    for i in range(len(it)):
        for j in range(i + 1, len(it)):
            if it[i][2] == it[j][2] or ignore(it[i][2], it[j][2]): continue
            if bb[i][0] > bb[j][2] + clr or bb[j][0] > bb[i][2] + clr or bb[i][1] > bb[j][3] + clr or bb[j][1] > bb[i][3] + clr: continue
            d = dist(it[i], it[j])
            if d < clr - 1e-6: bad.append((round(d, 3), it[i][2], it[i][3], it[j][2], it[j][3], tuple(np.round(bb[i][:2], 2))))
    if bounds:
        for k in it:
            x0, y0, x1, y1 = k[4]
            if x0 < bounds[0] + edge - 1e-6 or y0 < bounds[1] + edge - 1e-6 or x1 > bounds[2] - edge + 1e-6 or y1 > bounds[3] - edge + 1e-6:
                bad.append(('edge', k[2], k[3], tuple(np.round(k[4], 2))))
    return bad
