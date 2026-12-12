"""Calibrate the Angelov GaN model (+ QFN package parasitics) to the Qorvo QPD1022 datasheet (Rev. H, Dec 2025)
pulsed load-pull data: VD = 32 V, IDQ = 50 mA, 100 us / 20 %, reference planes at the package leads,
3 dB compression referenced to peak gain. Targets: P3dB, PAE3dB, G3dB at 4/6/9/10 GHz, power- and efficiency-tuned,
with the datasheet source impedance Zs(fo) applied in each case."""
import numpy as np, json, sys, time
from scipy.optimize import minimize, brentq
from gan_hb import HEMT, HB, dBm, P as P0

# (f GHz, tuning, Zs(fo), ZL(fo), P3dB dBm, PAE3dB %, G3dB dB)   -- datasheet tables + Smith-chart pages 8-11
DATA = [
    (4, 'P', 10.53 + 2.31j, 9.136 + 10.385j, 40.3, 57.0, 16.7),
    (4, 'E', 10.53 + 2.31j, 4.579 + 14.616j, 38.3, 69.4, 18.3),
    (6, 'P', 14.49 - 1.71j, 6.435 + 4.119j, 40.4, 54.5, 13.1),
    (6, 'E', 14.49 - 1.71j, 4.026 + 5.948j, 39.4, 61.2, 13.9),
    (9, 'P', 9.28 - 23.74j, 5.294 - 7.136j, 40.0, 45.0, 9.2),
    (9, 'E', 9.28 - 23.74j, 3.829 - 5.880j, 39.4, 50.3, 9.9),
    (10, 'P', 7.70 - 20.19j, 5.599 - 10.67j, 39.9, 40.0, 7.7),
    (10, 'E', 7.70 - 20.19j, 3.227 - 8.357j, 38.7, 46.3, 8.9),
]
VD, IDQ = 32.0, 0.050

class Pkg(HEMT):
    """GaN die + QFN package: Lg/Ld = internal wires + leads, Cpg/Cpd = die pad + lead-frame capacitance."""
    def __init__(self, W, p, nf=16):
        super().__init__(nf, W * 1000 / nf, p)
        self.Lg, self.Ld, self.Ls = p['Lg'], p['Ld'], p['Ls']
        self.Cpg, self.Cpd, self.Rg = p['Cpg'], p['Cpd'], p['Rg']
        self.common_source = True

NAMES = ['W', 'Ipk', 'Vpk', 'P1', 'P3', 'alpha', 'lam', 'Cgs_max', 'Cgs_min', 'Cgd', 'Cds', 'Rs', 'Rd', 'Rg',
         'Lg', 'Ld', 'Ls', 'Cpg', 'Cpd', 'tau']
X0 = np.array([1.9, 0.42, -2.2, 1.0, 0.06, 1.4, 0.004, 1.8e-12, 0.25e-12, 0.10e-12, 0.20e-12, 0.5, 0.7, 0.6,
               0.30e-9, 0.30e-9, 20e-12, 0.15e-12, 0.15e-12, 2.0e-12])
SC = np.array([1, 1, 1, 1, 0.1, 1, 0.01, 1e-12, 1e-12, 1e-13, 1e-13, 1, 1, 1, 1e-10, 1e-10, 1e-11, 1e-13, 1e-13, 1e-12])

def make(x):
    p = dict(P0)
    for n, v in zip(NAMES[1:], x[1:]): p[n] = v
    p['BV'] = 100.0
    return Pkg(x[0], p)

def vq_for(dev, Vd=VD, Idq=IDQ):
    return brentq(lambda v: dev.ids(v, Vd) - Idq, -8, 0)

def lp_point(dev, f, Zs, ZL, Vd=VD, pins=np.arange(4, 34.01, 1.5)):
    Vq = vq_for(dev, Vd)
    hb = HB(dev, f * 1e9, lambda ff: Zs if abs(ff - f * 1e9) < 1 else 50.0,
            lambda ff: ZL if abs(ff - f * 1e9) < 1 else 50.0, Vq, Vd)
    res = hb.sweep(pins)
    po = np.array([dBm(r['Pout']) for r in res]); g = po - pins
    pae = np.array([(r['Pout'] - r['Pin']) / r['Pdc'] for r in res]) * 100
    ok = all(r['ok'] for r in res)
    gp = g.max(); k = np.where((g <= gp - 3) & (np.arange(len(g)) > np.argmax(g)))[0]   # ref. to peak gain
    if len(k) == 0: return None
    k = k[0]
    return dict(P3=po[k], PAE3=pae[k], G3=g[k], Glin=g[0], ok=ok, Vq=Vq)

def cost(xn, verbose=False):
    x = xn * SC
    if x[0] < 0.8 or x[0] > 4 or x[1] < 0.2 or x[5] < 0.5 or min(x[7:20]) <= 0 or x[8] >= x[7]: return 1e6
    dev = make(x); c = 0; rows = []
    for (f, t, Zs, ZL, P3, E3, G3) in DATA:
        try: r = lp_point(dev, f, Zs, ZL)
        except Exception: r = None
        if r is None: c += 400; continue
        if not r['ok']: c += 50
        c += ((r['P3'] - P3) / 0.3)**2 + ((r['PAE3'] - E3) / 2.5)**2 + ((r['G3'] - G3) / 0.5)**2
        rows.append((f, t, round(r['P3'], 2), P3, round(r['PAE3'], 1), E3, round(r['G3'], 2), G3))
    if verbose:
        for r in rows: print(r)
    return c

if __name__ == '__main__':
    OUT = sys.argv[3] if len(sys.argv) > 3 else 'qpd1022_fit.json'
    t = time.time(); x0n = X0 / SC
    if len(sys.argv) > 2: x0n = np.array(json.load(open(sys.argv[2]))['x']) / SC
    print('initial cost', cost(x0n, True), '%.1fs' % (time.time() - t), flush=True)
    best = [1e9]
    def cb(xk):
        c = cost(xk)
        if c < best[0]:
            best[0] = c
            json.dump(dict(x=list(xk * SC), cost=c, names=NAMES), open(OUT, 'w'))
            print('cost', round(c, 2), '%.0fs' % (time.time() - t), flush=True)
    r = minimize(cost, x0n, method='Nelder-Mead', callback=cb,
                 options=dict(maxiter=int(sys.argv[1]) if len(sys.argv) > 1 else 600, xatol=1e-3, fatol=1e-3, adaptive=True))
    json.dump(dict(x=list(r.x * SC), cost=float(r.fun), names=NAMES), open(OUT, 'w'))
    print('final cost', r.fun); cost(r.x, True)
    for n, v in zip(NAMES, r.x * SC): print(n, v)
