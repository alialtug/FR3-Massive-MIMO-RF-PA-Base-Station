"""stage3.py -- lumped-element (spiral L, MIM C) MMIC networks: OMN fitted to load-pull Zopt(f),
IMN + RC stabilisation optimised under mu>1 (0.05-40 GHz), then HB verification with real harmonic terminations."""
import numpy as np, json, sys
from scipy.optimize import differential_evolution, minimize
from gan_hb import HEMT, HB, dBm, stab
from networks import *

FB = np.array([7.125e9, 7.76e9, 8.4e9])
F0 = 7.76e9
FSS = np.logspace(np.log10(0.05e9), np.log10(40e9), 160)
QL, QC = 25.0, 60.0

def omn_T(x, f):
    """device -> 50 : shunt C0, series La, shunt C1, series Lb, shunt bias choke Lch (cold end: Rd_byp + bypass), series Cdc
    x = [C0 pF, La nH, C1 pF, Lb nH, Lch nH, Rbyp ohm]"""
    C0, La, C1, Lb, Lch, Rb = x
    T = abcd_shunt(1 / C_el(max(C0, 1e-3) * 1e-12, f, QC))
    T = T @ abcd_series(L_el(La * 1e-9, f, QL)) @ abcd_shunt(1 / C_el(C1 * 1e-12, f, QC))
    T = T @ abcd_series(L_el(Lb * 1e-9, f, QL))
    Zch = L_el(Lch * 1e-9, f, QL) + 1 / (1 / Rb + 1j * 2 * np.pi * f * 20e-12) if Rb > 0 else L_el(Lch * 1e-9, f, QL)
    T = T @ abcd_shunt(1 / (Zch + 1 / (1j * 2 * np.pi * f * 100e-12)) + 0)      # choke -> (R||20pF) -> 100 pF off-chip
    T = T @ abcd_series(C_el(4e-12, f, QC))
    return T

def imn_T(y, f):
    """50 -> gate: series Cdc, shunt L1 (to gate-bias via Rg_b), series L2, shunt C2, stabilisation R0 + (Rp||Cp)
    y = [L1 nH, L2 nH, C2 pF, R0, Rp, Cp pF, Rgb]"""
    L1, L2, C2, R0, Rp, Cp, Rgb = y
    T = abcd_series(C_el(3e-12, f, QC))
    T = T @ abcd_shunt(1 / (L_el(L1 * 1e-9, f, QL) + 1 / (1 / Rgb + 1j * 2 * np.pi * f * 10e-12)))
    T = T @ abcd_series(L_el(L2 * 1e-9, f, QL)) @ abcd_shunt(1 / C_el(C2 * 1e-12, f, QC))
    T = T @ abcd_series(R0 + 1 / (1 / Rp + 1j * 2 * np.pi * f * Cp * 1e-12))
    return T

def gp_net(T):
    S = abcd2s(T)
    return abs(S[1, 0])**2 / (1 - abs(S[0, 0])**2)

def stage_S(dev, Vq, Vdd, x, y, f):
    Sd = dev.sparams(f, Vq, Vdd)
    return np.array([abcd2s(imn_T(y, fi) @ s2abcd(Sd[i]) @ omn_T(x, fi)) for i, fi in enumerate(f)])

def zopt_from_maps(which, Pmin):
    Z, P, E = [], [], []
    for i in range(3):
        d = np.load(f'lp_{which}_{i}.npz')
        m = np.where(d['P'] >= Pmin, d['E'], np.nan)
        a, b = np.unravel_index(np.nanargmax(m), m.shape)
        Z.append(complex(d['R'][a], d['X'][b])); P.append(d['P'][a, b]); E.append(d['E'][a, b])
    return np.array(Z), P, E

def fit_omn(Zopt, seed=5):
    def cost(x):
        c = 0
        for f, Zo in zip(FB, Zopt):
            T = omn_T(x, f); Z = zin_from_abcd(T, 50.0)
            G = (Z - Zo) / (Z + np.conj(Zo))
            c += 4 * abs(G)**2 + 6 * (1 - gp_net(T))
        return c
    bnd = [(0.0, 0.3), (0.5, 6), (0.02, 1.0), (0.2, 4), (1.0, 12), (0, 30)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=400, popsize=20, tol=0, atol=0, polish=True, init='sobol')
    return r.x

def fit_imn(dev, Vq, Vdd, x, mu_t=1.02, seed=5, gmax=None):
    fb7 = np.linspace(7.125e9, 8.4e9, 7)
    fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 90)
    def cost(y):
        S = stage_S(dev, Vq, Vdd, x, y, fss); K, mu, _ = stab(S)
        pen = np.sum(np.maximum(mu_t - mu, 0)) * 60
        Sb = stage_S(dev, Vq, Vdd, x, y, fb7)
        g = 20 * np.log10(abs(Sb[:, 1, 0])); s11 = 20 * np.log10(abs(Sb[:, 0, 0]))
        return pen - g.mean() + 0.6 * (g.max() - g.min()) + 0.4 * np.sum(np.maximum(s11 + 10, 0))
    bnd = [(0.3, 6), (0.1, 4), (0.02, 1.5), (0, 12), (5, 300), (0.05, 3), (50, 1000)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=200, popsize=15, tol=0, atol=0, polish=False, init='sobol')
    return r.x

def hb_stage(dev, Vq, Vdd, x, y, f0, pins, N=7):
    Zs = lambda f: zout_from_abcd(imn_T(y, f), 50.0)
    Zl = lambda f: zin_from_abcd(omn_T(x, f), 50.0)
    hb = HB(dev, f0, Zs, Zl, Vq, Vdd, N=N, M=64)
    T = imn_T(y, f0)
    scale = 1 / (T[0, 0] + 50 * T[1, 0])
    Gp = gp_net(omn_T(x, f0))
    out = []
    for p in pins:
        Pav = 1e-3 * 10**(p / 10)
        r = hb.solve(np.sqrt(8 * 50 * Pav) * scale)
        Po = r['Pout'] * Gp
        out.append(dict(Pin=float(p), Pout=float(dBm(Po)), PAE=float(100 * (Po - Pav) / r['Pdc']), DE=float(100 * Po / r['Pdc']),
                        Pdc=float(r['Pdc']), ph=float(np.degrees(r['phase'])), ok=bool(r['ok']),
                        vdmax=float(r['vd'].max()), vdmin=float(r['vd'].min()), vgmax=float(r['vg'].max()), vgmin=float(r['vg'].min()),
                        vd=r['vd'].tolist(), id=r['id'].tolist()))
    return out

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'final':
        dev, Vq, Pmin = HEMT(4, 40), -2.95, 29.0
    else:
        dev, Vq, Pmin = HEMT(4, 15), -2.8, 24.5
    Zopt, P, E = zopt_from_maps(which, Pmin)
    print('Zopt', Zopt, 'P', np.round(P, 2), 'PAE', np.round(E, 1))
    x = fit_omn(Zopt)
    for f, Zo in zip(FB, Zopt):
        T = omn_T(x, f); print('  OMN f=%.3f Zpres=%s  Zopt=%s  loss=%.2f dB' % (f / 1e9, np.round(zin_from_abcd(T, 50), 1), Zo, -10 * np.log10(gp_net(T))))
    for f in 2 * FB: print('  2f0 %.2f Z=%s' % (f / 1e9, np.round(zin_from_abcd(omn_T(x, f), 50), 1)))
    print('x', np.round(x, 3)); sys.stdout.flush()
    y = fit_imn(dev, Vq, 28, x)
    S = stage_S(dev, Vq, 28, x, y, FSS); K, mu, _ = stab(S)
    Sb = stage_S(dev, Vq, 28, x, y, np.linspace(7.125e9, 8.4e9, 7))
    print('y', np.round(y, 3), 'mu_min', mu.min())
    print('G', np.round(20 * np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20 * np.log10(abs(Sb[:, 0, 0])), 1), 'S22', np.round(20 * np.log10(abs(Sb[:, 1, 1])), 1))
    json.dump(dict(x=list(x), y=list(y), Vq=Vq, mu_min=float(mu.min()), Zopt=[[z.real, z.imag] for z in Zopt]), open(f'design3_{which}.json', 'w'), indent=1)
