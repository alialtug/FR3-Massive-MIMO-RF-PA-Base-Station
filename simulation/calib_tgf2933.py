"""Calibrate the Angelov GaN model to the Qorvo TGF2933 datasheet (Rev A, 2016) load-pull data.
Datasheet conditions: CW, IDQ = 80 mA, bond wires excluded (die pad reference), harmonics at 50 ohm,
source Zs(fo) and load ZL as listed. Targets: P3dB, PAE3dB, G3dB for 6 and 10 GHz, 20 and 28 V,
power- and efficiency-tuned; plus Zs (source-pull, ~ conjugate of device input)."""
import numpy as np, json, sys, time
from scipy.optimize import minimize, brentq
from gan_hb import HEMT, HB, dBm, P as P0

def g2z(mag, ang):
    G = mag * np.exp(1j * np.radians(ang)); return 50 * (1 + G) / (1 - G)

# (f GHz, Vd, tuning, Zs, ZL, P3dB, PAE3dB, G3dB)   -- datasheet tables
DATA = [
    (6, 20, 'P', 3.06 + 11.28j, 18.293 + 14.634j, 37.7, 60.3, 15.5),
    (6, 20, 'E', 3.06 + 11.28j, 13.348 + 22.624j, 36.6, 63.6, 16.3),
    (10, 20, 'P', 2.38 + 6.14j, 8.824 + 14.706j, 37.5, 59.2, 11.7),
    (10, 20, 'E', 2.38 + 6.14j, 6.939 + 17.793j, 36.2, 59.7, 12.0),
    (6, 28, 'P', 2.76 + 9.74j, 20.27 + 21.621j, 39.0, 58.0, 16.3),
    (6, 28, 'E', 2.76 + 9.74j, 17.01 + 25.773j, 38.6, 60.6, 16.9),
    (10, 28, 'P', 2.28 + 5.86j, 12.241 + 16.597j, 38.6, 50.5, 11.9),
    (10, 28, 'E', 2.28 + 5.86j, 6.939 + 17.793j, 38.5, 57.0, 12.6),
]
ZS_ALL = {3: 2.39 + 18.77j, 6: 2.76 + 9.74j, 10: 2.28 + 5.86j, 18: 2.12 + 5.44j}   # 28 V source-pull

class Die(HEMT):
    """HEMT with an explicit periphery W (mm) and parameter dict."""
    def __init__(self, W, p, nf=10):
        wf = W * 1000 / nf
        super().__init__(nf, wf, p)
        self.Lg, self.Ld, self.Ls = p['Lg'], p['Ld'], p['Ls']
        self.Cpg, self.Cpd = p['Cpg'], p['Cpd']
        self.Rg = p['Rg']

NAMES = ['W', 'Ipk', 'Vpk', 'P1', 'P3', 'alpha', 'lam', 'Cgs_max', 'Cgs_min', 'Cgd', 'Cds', 'Rs', 'Rd', 'Rg', 'Lg', 'Ld', 'tau']
X0 = np.array([1.20, 0.45, -1.9, 1.1, 0.06, 1.6, 0.006, 1.9e-12, 0.25e-12, 0.11e-12, 0.22e-12, 0.45, 0.65, 0.8, 40e-12, 40e-12, 1.6e-12])
SC = np.array([1, 1, 1, 1, 0.1, 1, 0.01, 1e-12, 1e-12, 1e-13, 1e-13, 1, 1, 1, 1e-11, 1e-11, 1e-12])

def make(x):
    p = dict(P0)
    for n, v in zip(NAMES[1:], x[1:]): p[n] = v
    p.update(dict(Ls=6e-12, Cpg=40e-15, Cpd=40e-15, BV=60.0))
    return Die(x[0], p)

def vq_for(dev, Vd, Idq=0.080):
    return brentq(lambda v: dev.ids(v, Vd) - Idq, -6, 0)

def lp_point(dev, f, Vd, Zs, ZL, pins=np.arange(0, 34.01, 1.0)):
    Vq = vq_for(dev, Vd)
    hb = HB(dev, f * 1e9, lambda ff: Zs if abs(ff - f * 1e9) < 1 else 50.0,
            lambda ff: ZL if abs(ff - f * 1e9) < 1 else 50.0, Vq, Vd)
    res = hb.sweep(pins)
    po = np.array([dBm(r['Pout']) for r in res]); g = po - pins
    pae = np.array([(r['Pout'] - r['Pin']) / r['Pdc'] for r in res]) * 100
    ok = all(r['ok'] for r in res)
    k = np.where(g <= g[0] - 3)[0]
    if len(k) == 0: return None
    k = k[0]
    return dict(P3=po[k], PAE3=pae[k], G3=g[k], ok=ok, vdmax=max(r['vd'].max() for r in res[:k + 1]), Vq=Vq)

def zin_conj(dev, f, Vd):
    Vq = vq_for(dev, Vd)
    S = dev.sparams(np.array([f * 1e9]), Vq, Vd)[0]
    # source-pull optimum ~ conjugate of input with the datasheet load attached (use 50 -> approx; use S11 conj)
    Zin = 50 * (1 + S[0, 0]) / (1 - S[0, 0])
    return np.conj(Zin)

def cost(xn, verbose=False):
    x = xn * SC
    if x[0] < 0.5 or x[0] > 2.5 or x[1] < 0.2 or x[5] < 0.5 or min(x[7:17]) <= 0 or x[8] >= x[7]: return 1e6
    dev = make(x)
    c = 0; rows = []
    for (f, Vd, t, Zs, ZL, P3, E3, G3) in DATA:
        try:
            r = lp_point(dev, f, Vd, Zs, ZL)
        except Exception:
            r = None
        if r is None or not r['ok']: return 1e5
        e = ((r['P3'] - P3) / 0.3)**2 + ((r['PAE3'] - E3) / 2.0)**2 + ((r['G3'] - G3) / 0.5)**2
        c += e; rows.append((f, Vd, t, r['P3'], P3, r['PAE3'], E3, r['G3'], G3))
    for f, Zs in ZS_ALL.items():
        zc = zin_conj(dev, f, 28)
        c += (abs(zc.imag - Zs.imag) / max(1.0, 0.15 * abs(Zs.imag)))**2
        rows.append(('Zs', f, zc, Zs))
    if verbose:
        for r in rows: print(r)
    return c

if __name__ == '__main__':
    t = time.time()
    x0n = X0 / SC
    print('initial cost', cost(x0n, True), time.time() - t, flush=True)
    best = [1e9, x0n]
    def cb(xk):
        c = cost(xk)
        if c < best[0]:
            best[0], best[1] = c, xk.copy()
            json.dump(dict(x=list(xk * SC), cost=c, names=NAMES), open('tgf2933_fit.json', 'w'))
            print('cost', round(c, 2), flush=True)
    r = minimize(cost, x0n, method='Nelder-Mead', callback=cb,
                 options=dict(maxiter=int(sys.argv[1]) if len(sys.argv) > 1 else 600, xatol=1e-3, fatol=1e-3, adaptive=True))
    x = r.x * SC
    json.dump(dict(x=list(x), cost=float(r.fun), names=NAMES), open('tgf2933_fit.json', 'w'))
    print('final cost', r.fun); cost(r.x, True)
    for n, v in zip(NAMES, x): print(n, v)
