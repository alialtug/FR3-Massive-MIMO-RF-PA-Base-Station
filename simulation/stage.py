"""stage.py -- design of one GaN PA stage (load-pull -> OMN -> IMN/stabilisation -> HB)"""
import numpy as np, json, sys
from scipy.optimize import differential_evolution, minimize
from gan_hb import HEMT, HB, dBm, stab
from networks import *
from loadpull import run_point, summarize

FB = np.array([7.125e9, 7.76e9, 8.4e9])
F0 = 7.76e9
FSS = np.logspace(np.log10(0.05e9), np.log10(40e9), 300)

# ---------------- network topologies ----------------
def omn_T(x, f):
    """device side -> 50 ohm.  x = [Lb, Lt, L1, C1, L2, C2]  (nH, nH, nH, pF, nH, pF)"""
    Lb, Lt, L1, C1, L2, C2 = x
    Lb, Lt, L1, L2 = Lb * 1e-9, Lt * 1e-9, L1 * 1e-9, L2 * 1e-9
    C1, C2 = C1 * 1e-12, C2 * 1e-12
    Ct = 1 / ((2 * np.pi * 2 * F0)**2 * Lt)
    T = abcd_shunt(1 / (L_el(Lb, f, Q=25) + 0.3))           # drain bias spiral to RF-gnd (bypass + via)
    T = T @ abcd_shunt(1 / (L_el(Lt, f) + C_el(Ct, f)))       # 2f0 trap
    T = T @ abcd_series(L_el(L1, f)) @ abcd_shunt(1 / C_el(C1, f))
    T = T @ abcd_series(L_el(L2, f)) @ abcd_shunt(1 / C_el(C2, f))
    T = T @ abcd_series(C_el(10e-12, f))                       # DC block
    return T

def imn_T(y, f):
    """50 ohm -> gate. y = [C0, Lsh, Ls, Csh, R0, Rp, Cp, Rb] ; includes stabilisation + gate bias"""
    C0, Lsh, Ls, Csh, R0, Rp, Cp, Rb = y
    T = abcd_series(C_el(C0 * 1e-12, f))
    T = T @ abcd_shunt(1 / L_el(Lsh * 1e-9, f))
    T = T @ abcd_series(L_el(Ls * 1e-9, f)) @ abcd_shunt(1 / C_el(Csh * 1e-12, f))
    T = T @ abcd_shunt(1 / (Rb + L_el(1.0e-9, f)))             # gate bias feed: Rb + spiral
    T = T @ abcd_series(R0 + 1 / (1 / Rp + 1j * 2 * np.pi * f * Cp * 1e-12))  # stabilisation
    return T

def stage_S(dev, Vq, Vdd, x, y, f):
    Sd = dev.sparams(f, Vq, Vdd)
    out = np.zeros((len(f), 2, 2), complex)
    for i, fi in enumerate(f):
        T = imn_T(y, fi) @ s2abcd(Sd[i]) @ np.linalg.inv(omn_T(x, fi)[::-1, ::-1] * 0 + omn_rev(x, fi))
        out[i] = abcd2s(T)
    return out

def omn_rev(x, f):
    # omn_T is device->50; as a cascade element (port1=device side) it is used directly
    return np.linalg.inv(omn_T(x, f))

def stage_S(dev, Vq, Vdd, x, y, f):
    Sd = dev.sparams(f, Vq, Vdd)
    out = np.zeros((len(f), 2, 2), complex)
    for i, fi in enumerate(f):
        T = imn_T(y, fi) @ s2abcd(Sd[i]) @ omn_T(x, fi)
        out[i] = abcd2s(T)
    return out

def gp_net(T):
    S = abcd2s(T)
    return abs(S[1, 0])**2 / (1 - abs(S[0, 0])**2)

# ---------------- design flow ----------------
def design(dev, Vq, Vdd, Pmin, tag, seed=1):
    pins = np.arange(-20, 28, 1.0)
    # 1. load-pull at band edges/centre
    Zopt = []
    for f0 in FB:
        best = None
        for R in np.arange(40, 420, 15):
            for X in np.arange(-20, 420, 15):
                Zl = complex(R, X)
                res, Zs = run_point(dev, f0, Zl, Vq, Vdd, pins)
                if not all(r['ok'] for r in res): continue
                s = summarize(res, pins)
                if s['P3dB'] < Pmin: continue
                sc = s['PAE3dB']
                if best is None or sc > best[0]: best = (sc, Zl, s)
        print(tag, 'loadpull', f0 / 1e9, best); sys.stdout.flush()
        Zopt.append(best[1])
    Zopt = np.array(Zopt)

    # 2. OMN: device sees Zopt(f) at f0, near-short at 2f0
    def cost_omn(x):
        c = 0
        for f, Zo in zip(FB, Zopt):
            T = omn_T(x, f)
            Zd = zout_from_abcd(T, 50.0)
            G = (Zd - Zo) / (Zd + np.conj(Zo))
            c += abs(G)**2 * 4 + (1 - gp_net(T)) * 3
        for f in 2 * FB:
            Zd = zout_from_abcd(omn_T(x, f), 50.0)
            c += 0.5 * (abs(Zd) / 50)**2 if abs(Zd) > 10 else 0
        return c
    bnd = [(0.3, 6), (0.1, 2.0), (0.05, 3), (0.02, 1.5), (0.05, 3), (0.02, 1.5)]
    r = differential_evolution(cost_omn, bnd, seed=seed, maxiter=300, tol=1e-8, polish=True)
    x = r.x

    # 3. IMN + stabilisation from small-signal S with OMN connected
    def cost_imn(y):
        S = stage_S(dev, Vq, Vdd, x, y, FSS)
        K, mu, _ = stab(S)
        pen = np.sum(np.maximum(1.05 - mu, 0)) * 50
        Sb = stage_S(dev, Vq, Vdd, x, y, np.linspace(7.125e9, 8.4e9, 7))
        g = 20 * np.log10(abs(Sb[:, 1, 0]))
        s11 = 20 * np.log10(abs(Sb[:, 0, 0]))
        return pen - g.min() + 0.5 * (g.max() - g.min()) + 0.3 * np.sum(np.maximum(s11 + 12, 0))
    bnd2 = [(0.1, 5), (0.2, 5), (0.05, 3), (0.02, 2), (0, 15), (5, 200), (0.1, 5), (50, 1000)]
    r2 = differential_evolution(cost_imn, bnd2, seed=seed, maxiter=250, tol=1e-8, polish=False, popsize=18)
    y = r2.x
    S = stage_S(dev, Vq, Vdd, x, y, FSS)
    K, mu, _ = stab(S)
    print(tag, 'OMN', np.round(x, 3), 'IMN', np.round(y, 3), 'mu_min', mu.min()); sys.stdout.flush()
    return dict(Zopt=[[z.real, z.imag] for z in Zopt], x=list(x), y=list(y), mu_min=float(mu.min()))

def hb_stage(dev, Vq, Vdd, x, y, f0, pins):
    """HB with the real networks: returns Pout into 50 ohm, PAE, gain, phase"""
    Ti = lambda f: imn_T(y, f)
    Zs = lambda f: zout_from_abcd(imn_T(y, f), 50.0)
    Zl = lambda f: zout_from_abcd(omn_T(x, f), 50.0)
    hb = HB(dev, f0, Zs, Zl, Vq, Vdd)
    T = imn_T(y, f0)
    scale = 1 / (T[0, 0] + 50 * T[1, 0])            # Voc at device = Vs * scale
    Gp = gp_net(omn_T(x, f0))
    out = []
    hb.x0 = None
    for p in pins:
        Pav = 1e-3 * 10**(p / 10)
        Vs = np.sqrt(8 * 50 * Pav)
        r = hb.solve(Vs * scale)
        Po = r['Pout'] * Gp
        out.append(dict(Pin=p, Pout=dBm(Po), PAE=100 * (Po - Pav) / r['Pdc'], DE=100 * Po / r['Pdc'],
                        Pdc=r['Pdc'], ph=np.degrees(r['phase']), ok=r['ok'], vdmax=r['vd'].max(), vdmin=r['vd'].min(),
                        vgmax=r['vg'].max(), vd=r['vd'], id=r['id']))
    return out

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'final':
        dev = HEMT(4, 40); d = design(dev, -2.95, 28, 29.5, 'FS')
    else:
        dev = HEMT(4, 16); d = design(dev, -2.95, 28, 24.5, 'DS')
    json.dump(d, open(f'design_{which}.json', 'w'), indent=1)
