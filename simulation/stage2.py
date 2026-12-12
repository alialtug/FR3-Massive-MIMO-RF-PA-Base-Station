"""stage2.py -- MMIC stage networks with SiC microstrip TLs + MIM caps (lossy), contour-based OMN design,
stability-constrained IMN design, and HB verification with the real (all-harmonic) terminations."""
import numpy as np, json, sys
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import differential_evolution
from gan_hb import HEMT, HB, dBm, stab
from networks import *

SUB = SiC_100um
FB = np.array([7.125e9, 7.76e9, 8.4e9])
F0 = 7.76e9
FSS = np.logspace(np.log10(0.05e9), np.log10(40e9), 160)

def tl(Z, deg, f):
    """SiC microstrip of impedance Z, electrical length deg at F0, evaluated at f (lossy, dispersive)"""
    w = ms_width(Z, SUB)
    L = ms_elec_len(Z, deg, SUB, F0)
    g, Zc = ms_gamma(w, SUB, f)
    return Zc, g * L

def shunt_tl_to(Z, deg, f, Zterm):
    Zc, gl = tl(Z, deg, f)
    t = np.tanh(gl)
    return Zc * (Zterm + Zc * t) / (Zc + Zterm * t)

def series_tl(Z, deg, f):
    Zc, gl = tl(Z, deg, f)
    return abcd_tl(Zc, gl)

def omn_T(x, f):
    """device -> 50.  x = [thb, Rbyp, Lt(nH), th1, Z1, C1(pF), th2, Z2]"""
    thb, Rbyp, Lt, th1, Z1, C1, th2, Z2 = x
    Ct = 1 / ((2 * np.pi * 2 * F0)**2 * Lt * 1e-9)
    Zbyp = Rbyp + C_el(15e-12, f) + 1j * 2 * np.pi * f * 15e-12      # bypass MIM + via, with damping R
    T = abcd_shunt(1 / shunt_tl_to(60, thb, f, Zbyp))                 # drain bias line
    if Lt > 0.05:
        T = T @ abcd_shunt(1 / (L_el(Lt * 1e-9, f, Q=25) + C_el(Ct, f)))   # optional 2f0 trap
    T = T @ series_tl(Z1, th1, f) @ abcd_shunt(1 / C_el(C1 * 1e-12, f))
    T = T @ series_tl(Z2, th2, f)
    T = T @ abcd_series(C_el(5e-12, f))                                # DC block
    return T

def imn_T(y, f):
    """50 -> gate. y = [C0(pF), th_s(shunt stub to gnd via cap, deg), th1, Z1, C1(pF), R0, Rp, Cp(pF)]"""
    C0, ths, th1, Z1, C1, R0, Rp, Cp = y
    T = abcd_series(C_el(C0 * 1e-12, f))
    Zg_bias = 200.0 + C_el(15e-12, f) + 1j * 2 * np.pi * f * 15e-12   # gate bias stub: cold end R 200 ohm + bypass
    T = T @ abcd_shunt(1 / shunt_tl_to(70, ths, f, Zg_bias))
    T = T @ series_tl(Z1, th1, f) @ abcd_shunt(1 / C_el(C1 * 1e-12, f))
    T = T @ abcd_series(R0 + 1 / (1 / Rp + 1j * 2 * np.pi * f * Cp * 1e-12))
    return T

def gp_net(T):
    S = abcd2s(T)
    return abs(S[1, 0])**2 / (1 - abs(S[0, 0])**2)

def stage_S(dev, Vq, Vdd, x, y, f):
    Sd = dev.sparams(f, Vq, Vdd)
    return np.array([abcd2s(imn_T(y, fi) @ s2abcd(Sd[i]) @ omn_T(x, fi)) for i, fi in enumerate(f)])

def load_maps(which):
    m = []
    for i in range(3):
        d = np.load(f'lp_{which}_{i}.npz')
        P = np.nan_to_num(d['P'], nan=0.0); E = np.nan_to_num(d['E'], nan=0.0)
        m.append((RegularGridInterpolator((d['R'], d['X']), P, bounds_error=False, fill_value=0.0),
                  RegularGridInterpolator((d['R'], d['X']), E, bounds_error=False, fill_value=0.0)))
    return m

def design_omn(which, Pmin, seed=3):
    maps = load_maps(which)
    def cost(x):
        c = 0; pae = []
        for k, f in enumerate(FB):
            T = omn_T(x, f); Z = zin_from_abcd(T, 50.0)
            gp = gp_net(T)
            p = maps[k][0]([[Z.real, Z.imag]])[0] + 10 * np.log10(gp)
            e = maps[k][1]([[Z.real, Z.imag]])[0] * gp
            pae.append(e)
            c += 3 * max(Pmin - p, 0)**2
        for f in 2 * FB:
            Z2 = zin_from_abcd(omn_T(x, f), 50.0)
            c += 0.02 * max(abs(Z2) - 15, 0)
        return c - min(pae) / 10
    bnd = [(20, 95), (0, 20), (0.2, 2.0), (5, 120), (25, 90), (0.02, 1.0), (5, 120), (0.02, 1.0)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=300, popsize=20, tol=1e-10, polish=True)
    x = r.x
    out = []
    for k, f in enumerate(FB):
        T = omn_T(x, f); Z = zin_from_abcd(T, 50.0); gp = gp_net(T)
        out.append((f / 1e9, Z, maps[k][0]([[Z.real, Z.imag]])[0], maps[k][1]([[Z.real, Z.imag]])[0], -10 * np.log10(gp)))
    return x, out

def design_imn(dev, Vq, Vdd, x, seed=3, mu_t=1.02):
    fb7 = np.linspace(7.125e9, 8.4e9, 7)
    def cost(y):
        S = stage_S(dev, Vq, Vdd, x, y, FSS); K, mu, _ = stab(S)
        pen = np.sum(np.maximum(mu_t - mu, 0)) * 100
        Sb = stage_S(dev, Vq, Vdd, x, y, fb7)
        g = 20 * np.log10(abs(Sb[:, 1, 0])); s11 = 20 * np.log10(abs(Sb[:, 0, 0]))
        return pen - g.min() + 0.3 * (g.max() - g.min()) + 0.3 * np.sum(np.maximum(s11 + 10, 0))
    bnd = [(0.1, 3), (20, 90), (5, 100), (25, 90), (0.02, 1.5), (0, 10), (10, 150), (0.1, 3)]
    r = differential_evolution(cost, bnd, seed=seed, maxiter=150, popsize=14, tol=1e-10, polish=False)
    return r.x

def hb_stage(dev, Vq, Vdd, x, y, f0, pins, Zsrc=50.0):
    Zs = lambda f: zout_from_abcd(imn_T(y, f), Zsrc)
    Zl = lambda f: zin_from_abcd(omn_T(x, f), 50.0)
    hb = HB(dev, f0, Zs, Zl, Vq, Vdd, N=7, M=64)
    T = imn_T(y, f0)
    scale = 1 / (T[0, 0] + Zsrc * T[1, 0])
    Gp = gp_net(omn_T(x, f0))
    out = []
    for p in pins:
        Pav = 1e-3 * 10**(p / 10)
        Vs = np.sqrt(8 * 50 * Pav)
        r = hb.solve(Vs * scale)
        Po = r['Pout'] * Gp
        out.append(dict(Pin=p, Pout=dBm(Po), PAE=100 * (Po - Pav) / r['Pdc'], DE=100 * Po / r['Pdc'], Pdc=r['Pdc'],
                        ph=float(np.degrees(r['phase'])), ok=bool(r['ok']), vdmax=float(r['vd'].max()), vdmin=float(r['vd'].min()),
                        vgmax=float(r['vg'].max()), vgmin=float(r['vg'].min())))
    return out

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'final':
        dev, Vq, Pmin = HEMT(4, 40), -2.95, 29.0
    else:
        dev, Vq, Pmin = HEMT(4, 15), -2.8, 24.0
    x, info = design_omn(which, Pmin)
    for i in info: print('OMN', np.round(i, 2) if False else i)
    for f in 2 * FB: print(' 2f0', f / 1e9, np.round(zout_from_abcd(omn_T(x, f), 50), 1))
    sys.stdout.flush()
    y = design_imn(dev, Vq, 28, x)
    S = stage_S(dev, Vq, 28, x, y, FSS); K, mu, _ = stab(S)
    Sb = stage_S(dev, Vq, 28, x, y, np.linspace(7.125e9, 8.4e9, 7))
    print('x', np.round(x, 3)); print('y', np.round(y, 3))
    print('mu_min', mu.min(), 'G', np.round(20 * np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20 * np.log10(abs(Sb[:, 0, 0])), 1))
    json.dump(dict(x=list(x), y=list(y), Vq=Vq, mu_min=float(mu.min())), open(f'design2_{which}.json', 'w'), indent=1)
