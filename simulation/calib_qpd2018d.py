"""Calibrate an Angelov GaAs-pHEMT model of the Qorvo QPD2018D (180 um, 0.25 um pHEMT) to its published
typical performance: 12 GHz, VD = 8 V, IDQ = 29 mA -> P1dB 22 dBm, gain 14 dB, PAE 55 % (at P1dB, load-pull optimum).
Only these headline numbers are public in text form, so the fit has 3 free parameters (Ipk, alpha, Cgs_max)."""
import numpy as np, json
from scipy.optimize import minimize, brentq
from gan_hb import HEMT, HB, dBm, P as P0

BASE = dict(P0)
BASE.update(dict(Ipk=0.25, Vpk=-0.55, P1=2.2, P2=0.0, P3=0.15, alpha=2.6, lam=0.03,
                 Cgs_min=0.35e-12, Cgs_max=1.25e-12, Vc=-1.0, kc=2.5, Cgd=0.09e-12, Cds=0.18e-12,
                 Rs=0.5, Rd=0.6, tau=1.5e-12, BV=15.0))

class PHEMT(HEMT):
    def __init__(self, p, W=0.18, nf=4):
        super().__init__(nf, W * 1000 / nf, p)
        self.Lg = self.Ld = 15e-12; self.Ls = 10e-12; self.Cpg = self.Cpd = 12e-15; self.Rg = 1.5

def make(x):
    p = dict(BASE); p['Ipk'], p['alpha'], p['Cgs_max'], p['Cgd'] = x[0], x[1], x[2] * 1e-12, x[3] * 1e-12
    d = PHEMT(p); d.Rg = x[4]; return d

def vq(dev, Vd=8.0, I=0.029):
    return brentq(lambda v: dev.ids(v, Vd) - I, -2.5, 0.5)

def best_lp(dev, f=12e9, Vd=8.0):
    Vq = vq(dev, Vd)
    best = None
    pins = np.arange(-10, 20.01, 1.0)
    for R in np.arange(40, 220, 20):
        for X in np.arange(0, 180, 20):
            ZL = complex(R, X)
            S = dev.sparams(np.array([f]), Vq, Vd)[0]
            GL = (ZL - 50) / (ZL + 50)
            Gin = S[0, 0] + S[0, 1] * S[1, 0] * GL / (1 - S[1, 1] * GL)
            Zs = np.conj(50 * (1 + Gin) / (1 - Gin)); Zs = complex(max(Zs.real, 1), Zs.imag)
            hb = HB(dev, f, lambda ff: Zs if abs(ff - f) < 1 else 50.0, lambda ff: ZL if abs(ff - f) < 1 else 50.0, Vq, Vd)
            res = hb.sweep(pins)
            if not all(r['ok'] for r in res): continue
            po = np.array([dBm(r['Pout']) for r in res]); g = po - pins
            k = np.where(g <= g[0] - 1)[0]
            if not len(k): continue
            k = k[0]
            pae = 100 * (res[k]['Pout'] - res[k]['Pin']) / res[k]['Pdc']
            if best is None or po[k] > best['P1']:
                best = dict(P1=po[k], PAE=pae, G=g[k] + 1, ZL=ZL, Zs=Zs)
    return best

def cost(x):
    if x[0] < 0.1 or x[1] < 0.8 or x[2] < 0.5 or x[3] < 0.02 or x[4] < 0.5: return 1e3
    b = best_lp(make(x))
    if b is None: return 1e3
    c = ((b['P1'] - 22) / 0.2)**2 + ((b['PAE'] - 55) / 2)**2 + ((b['G'] - 14) / 0.4)**2
    print(np.round(x, 3), {k: (np.round(v, 2) if not isinstance(v, complex) else v) for k, v in b.items()}, round(c, 2), flush=True)
    return c

if __name__ == '__main__':
    r = minimize(cost, [0.24, 2.6, 1.3, 0.25, 6.0], method='Nelder-Mead', options=dict(maxiter=70, xatol=1e-3, fatol=0.05))
    x = r.x; b = best_lp(make(x))
    json.dump(dict(x=list(x), P1=b['P1'], PAE=b['PAE'], G=b['G'], ZL=[b['ZL'].real, b['ZL'].imag]), open('qpd2018d_fit.json', 'w'))
    print('FINAL', x, b)

def make2060(x):
    """QPD2060D = same 0.25 um pHEMT process, 600 um periphery: the calibrated per-mm model scaled by 600/180"""
    p = dict(BASE); p['Ipk'], p['alpha'], p['Cgs_max'], p['Cgd'] = x[0], x[1], x[2] * 1e-12, x[3] * 1e-12
    d = PHEMT(p, W=0.60, nf=8); d.Rg = x[4] * 0.18 / 0.60 * 2; d.Cpg = d.Cpd = 25e-15; d.Lg = d.Ld = 20e-12; d.Ls = 6e-12
    return d
