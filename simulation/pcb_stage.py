"""pcb_stage.py -- one PA stage built from a real transistor die (chip-and-wire) on RO4350B 0.254 mm:
bond wires, microstrip matching (series lines + open stubs), lambda/4 bias lines, chip capacitors, RC stabilisation.
Flow: load-pull maps -> OMN fit to Zopt(f) (+2f0 short) -> IMN fit (flat gain, mu>1 0.05-40 GHz) -> HB with real networks."""
import numpy as np, json, sys
from scipy.optimize import differential_evolution
from gan_hb import HB, dBm, stab
from networks import *

SUB = RO4350B_10mil
FB = np.array([7.125e9, 7.76e9, 8.4e9]); F0 = 7.76e9
LBW = 0.30e-9          # 2 parallel 0.7-mil Au bond wires, ~0.5 mm long
QCAP = 120.0           # 0402 high-Q chip capacitor

def tl(Z, deg, f):
    w = ms_width(Z, SUB); L = ms_elec_len(Z, deg, SUB, F0); g, Zc = ms_gamma(w, SUB, f)
    return Zc, g * L
def ser_tl(Z, deg, f):
    Zc, gl = tl(Z, deg, f); return abcd_tl(Zc, gl)
def stub_open(Z, deg, f):
    Zc, gl = tl(Z, deg, f); return Zc / np.tanh(gl)
def stub_to(Z, deg, f, Zt):
    Zc, gl = tl(Z, deg, f); t = np.tanh(gl); return Zc * (Zt + Zc * t) / (Zc + Zt * t)
def bw(f, L=None):
    L = LBW if L is None else L
    return abcd_series(1j * 2 * np.pi * f * L + (0.15 if L > 0.1e-9 else 0.03))

def omn_T(x, f):
    """die drain -> 50 ohm: bond wire, lambda/4 drain-bias line (60 ohm) to 2x10 pF + 1 uF bypass, series TL1, open stub, series TL2, DC block
    x = [thb, Z1, th1, Zs, ths, Z2, th2]"""
    thb, Z1, th1, Zs, ths, Z2, th2 = x[:7]
    Lw = x[7] * 1e-9 if len(x) > 7 else None          # 8th element: package lead-to-pad L (QFN) instead of bond wires
    byp = C_el(20e-12, f, QCAP) + 1j * 2 * np.pi * f * 0.15e-9                 # bypass caps + via
    T = bw(f, Lw) @ abcd_shunt(1 / stub_to(60, thb, f, byp))
    T = T @ ser_tl(Z1, th1, f) @ abcd_shunt(1 / stub_open(Zs, ths, f)) @ ser_tl(Z2, th2, f)
    return T @ abcd_series(C_el(10e-12, f, QCAP))

def imn_T(y, f):
    """50 ohm -> die gate: DC block, series TL1, open stub, series TL2, stabilisation (R0 + Rp||Cp), gate bias lambda/4 line via Rb, bond wire
    y = [Z1, th1, Zs, ths, Z2, th2, R0, Rp, Cp(pF)]"""
    Z1, th1, Zs, ths, Z2, th2, R0, Rp, Cp = y[:9]
    Lw = y[9] * 1e-9 if len(y) > 9 else None
    T = abcd_series(C_el(10e-12, f, QCAP)) @ ser_tl(Z1, th1, f) @ abcd_shunt(1 / stub_open(Zs, ths, f)) @ ser_tl(Z2, th2, f)
    T = T @ abcd_shunt(1 / stub_to(70, 90, f, 50.0 + C_el(10e-12, f, QCAP)))   # gate bias line, 50 ohm series R at cold end
    T = T @ abcd_series(R0 + 1 / (1 / Rp + 1j * 2 * np.pi * f * Cp * 1e-12))
    return T @ bw(f, Lw)

def gp_net(T):
    S = abcd2s(T); return abs(S[1, 0])**2 / (1 - abs(S[0, 0])**2)

def stage_S(dev, Vq, Vd, x, y, f):
    Sd = dev.sparams(f, Vq, Vd)
    return np.array([abcd2s(imn_T(y, fi) @ s2abcd(Sd[i]) @ omn_T(x, fi)) for i, fi in enumerate(f)])

def loadpull_maps(dev, Vq, Vd, Rr, Xr, pins, tag):
    out = []
    for f in FB:
        P = np.full((len(Rr), len(Xr)), np.nan); E = P.copy(); G = P.copy()
        S = dev.sparams(np.array([f]), Vq, Vd)[0]
        for i, R in enumerate(Rr):
            for j, X in enumerate(Xr):
                ZL = complex(R, X); GL = (ZL - 50) / (ZL + 50)
                Gin = S[0, 0] + S[0, 1] * S[1, 0] * GL / (1 - S[1, 1] * GL)
                Zs = np.conj(50 * (1 + Gin) / (1 - Gin)); Zs = complex(max(Zs.real, 0.5), Zs.imag)
                def Zl(ff, ZL=ZL):
                    k = round(ff / f); return ZL if k == 1 else (0.5 + 0j if k == 2 else 50.0)
                hb = HB(dev, f, lambda ff, Zs=Zs: Zs if abs(ff - f) < 1 else 50.0, Zl, Vq, Vd)
                try:
                    res = hb.sweep(pins)
                except Exception:
                    continue
                if not all(r['ok'] for r in res): continue
                po = np.array([dBm(r['Pout']) for r in res]); g = po - pins
                k = np.where(g <= g[0] - 3)[0]
                if not len(k): continue
                k = k[0]
                P[i, j] = po[k]; E[i, j] = 100 * (res[k]['Pout'] - res[k]['Pin']) / res[k]['Pdc']; G[i, j] = g[k]
        np.savez(f'lp_{tag}_{int(f/1e6)}.npz', R=Rr, X=Xr, P=P, E=E, G=G)
        out.append((P, E, G))
        print(tag, 'LP done', f / 1e9, 'maxP %.2f maxPAE %.1f' % (np.nanmax(P), np.nanmax(E)), flush=True)
    return out

def zopt(maps, Rr, Xr, Pmin):
    Z = []
    for P, E, G in maps:
        m = np.where(P >= Pmin, E, np.nan)
        if np.all(np.isnan(m)): m = P
        a, b = np.unravel_index(np.nanargmax(m), m.shape)
        Z.append((complex(Rr[a], Xr[b]), P[a, b], E[a, b], G[a, b]))
    return Z

def fit_omn(Zo, seed=2, Lw=None):
    ext = [] if Lw is None else [Lw]
    def cost(x):
        x = list(x) + ext
        c = 0
        for f, z in zip(FB, Zo):
            T = omn_T(x, f); Z = zin_from_abcd(T, 50.0)
            c += 4 * abs((Z - z) / (Z + np.conj(z)))**2 + 6 * (1 - gp_net(T))
        for f in 2 * FB:
            Z2 = zin_from_abcd(omn_T(x, f), 50.0); c += 0.3 * min(abs(Z2) / 15, 3)
        return c
    bnd = [(80, 100), (10, 60), (2, 120), (10, 70), (2, 120), (20, 90), (2, 120)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=400, popsize=20, tol=0, atol=0, polish=True, init='sobol')
    return np.array(list(r.x) + ext)

def fit_imn(dev, Vq, Vd, x, gtgt=None, seed=2, Lw=None):
    ext = [] if Lw is None else [Lw]
    fb7 = np.linspace(FB[0], FB[-1], 7); fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 90)
    def cost(y):
        y = list(y) + ext
        S = stage_S(dev, Vq, Vd, x, y, fss); mu = stab(S)[1]
        pen = np.sum(np.maximum(1.03 - mu, 0)) * 60
        Sb = stage_S(dev, Vq, Vd, x, y, fb7); g = 20 * np.log10(abs(Sb[:, 1, 0])); s11 = 20 * np.log10(abs(Sb[:, 0, 0]))
        flat = (g.max() - g.min()) if gtgt is None else np.sqrt(np.mean((g - gtgt)**2)) * 2
        return pen - g.mean() + 0.8 * flat + 0.4 * np.sum(np.maximum(s11 + 10, 0))
    bnd = [(10, 90), (2, 120), (10, 90), (2, 120), (10, 90), (2, 120), (0, 15), (5, 300), (0.1, 10)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=200, popsize=15, tol=0, atol=0, polish=False, init='sobol')
    return np.array(list(r.x) + ext)

def hb_stage(dev, Vq, Vd, x, y, f0, pins):
    Zs = lambda f: zout_from_abcd(imn_T(y, f), 50.0)
    Zl = lambda f: zin_from_abcd(omn_T(x, f), 50.0)
    hb = HB(dev, f0, Zs, Zl, Vq, Vd, N=7, M=64)
    T = imn_T(y, f0); scale = 1 / (T[0, 0] + 50 * T[1, 0]); Gp = gp_net(omn_T(x, f0))
    out = []
    for p in pins:
        Pav = 1e-3 * 10**(p / 10)
        r = hb.solve(np.sqrt(8 * 50 * Pav) * scale)
        Po = r['Pout'] * Gp
        out.append(dict(Pin=float(p), Pout=float(dBm(Po)), PAE=float(100 * (Po - Pav) / r['Pdc']), Pdc=float(r['Pdc']),
                        ph=float(np.degrees(r['phase'])), ok=bool(r['ok']), vdmax=float(r['vd'].max()),
                        vgmax=float(r['vg'].max()), vgmin=float(r['vg'].min()), vd=r['vd'].tolist(), id=r['id'].tolist()))
    return out
