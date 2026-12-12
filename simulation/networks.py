"""networks.py -- ABCD/S-parameter network library (NumPy), microstrip models
(Hammerstad-Jensen + Kirschning-Jansen dispersion, conductor + dielectric loss),
lossy lumped MMIC elements."""
import numpy as np

Z0 = 50.0
c0 = 299792458.0
mu0 = 4e-7 * np.pi

def abcd_series(Z):
    return np.array([[1, Z], [0, 1]], complex)

def abcd_shunt(Y):
    return np.array([[1, 0], [Y, 1]], complex)

def abcd_tl(Zc, gl):  # gl = gamma*l (complex)
    return np.array([[np.cosh(gl), Zc * np.sinh(gl)], [np.sinh(gl) / Zc, np.cosh(gl)]], complex)

def abcd2s(T, z0=Z0):
    A, B, C, D = T[0, 0], T[0, 1], T[1, 0], T[1, 1]
    den = A + B / z0 + C * z0 + D
    return np.array([[(A + B / z0 - C * z0 - D) / den, 2 * (A * D - B * C) / den],
                     [2 / den, (-A + B / z0 - C * z0 + D) / den]])

def s2abcd(S, z0=Z0):
    s11, s12, s21, s22 = S[0, 0], S[0, 1], S[1, 0], S[1, 1]
    A = ((1 + s11) * (1 - s22) + s12 * s21) / (2 * s21)
    B = z0 * ((1 + s11) * (1 + s22) - s12 * s21) / (2 * s21)
    C = ((1 - s11) * (1 - s22) - s12 * s21) / (2 * s21) / z0
    D = ((1 - s11) * (1 + s22) + s12 * s21) / (2 * s21)
    return np.array([[A, B], [C, D]])

def zin_from_abcd(T, ZL):
    return (T[0, 0] * ZL + T[0, 1]) / (T[1, 0] * ZL + T[1, 1])

def zout_from_abcd(T, ZS):
    return (T[1, 1] * ZS + T[0, 1]) / (T[1, 0] * ZS + T[0, 0])

# ---------------- lossy lumped elements (MMIC) ----------------
def L_el(L, f, Q=20.0, f_q=8e9):
    w = 2 * np.pi * f
    R = 2 * np.pi * f_q * L / Q * np.sqrt(f / f_q)   # skin-effect scaling
    return R + 1j * w * L

def C_el(C, f, Q=60.0):
    w = 2 * np.pi * f
    return 1 / (1j * w * C) + 1 / (w * C * Q)

# ---------------- microstrip ----------------
class Substrate:
    def __init__(self, name, er, h, tand, t=35e-6, sigma=5.8e7, rough_rms=0.0):
        self.name, self.er, self.h, self.tand, self.t, self.sigma, self.rough = name, er, h, tand, t, sigma, rough_rms

RO4350B_10mil = Substrate('RO4350B 0.254mm (Dk 3.66)', 3.66, 0.254e-3, 0.0037, t=18e-6, rough_rms=0.6e-6)
RO4350B_20mil = Substrate('RO4350B 0.508mm (Dk 3.66)', 3.66, 0.508e-3, 0.0037, t=18e-6, rough_rms=0.6e-6)
SiC_100um = Substrate('SiC 100um MMIC', 9.7, 100e-6, 0.0005, t=3e-6, sigma=4.1e7)

def ms_static(w, sub):
    u = w / sub.h; er = sub.er
    a = 1 + np.log((u**4 + (u / 52)**2) / (u**4 + 0.432)) / 49 + np.log(1 + (u / 18.1)**3) / 18.7
    b = 0.564 * ((er - 0.9) / (er + 3))**0.053
    eeff = (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / u)**(-a * b)
    fu = 6 + (2 * np.pi - 6) * np.exp(-(30.666 / u)**0.7528)
    Z01 = 60 * np.log(fu / u + np.sqrt(1 + (2 / u)**2))
    return Z01 / np.sqrt(eeff), eeff

def ms_eeff_f(w, sub, f):
    _, e0 = ms_static(w, sub)
    er = sub.er; u = w / sub.h
    fn = f * sub.h / 1e6 * 1e-3 * 1e3  # f[GHz]*h[mm]
    fn = (f / 1e9) * (sub.h * 1e3)
    P1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn)**20) * u - 0.065683 * np.exp(-8.7513 * u)
    P2 = 0.33622 * (1 - np.exp(-0.03442 * er))
    P3 = 0.0363 * np.exp(-4.6 * u) * (1 - np.exp(-(fn / 38.7)**4.97))
    P4 = 1 + 2.751 * (1 - np.exp(-(er / 15.916)**8))
    Pf = P1 * P2 * ((0.1844 + P3 * P4) * fn)**1.5763
    return er - (er - e0) / (1 + Pf)

def ms_gamma(w, sub, f):
    Zc, _ = ms_static(w, sub)
    ee = ms_eeff_f(w, sub, f)
    beta = 2 * np.pi * f * np.sqrt(ee) / c0
    Rs = np.sqrt(np.pi * f * mu0 / sub.sigma)
    delta = 1 / np.sqrt(np.pi * f * mu0 * sub.sigma)
    Kr = 1 + 2 / np.pi * np.arctan(1.4 * (sub.rough / delta)**2)
    ac = Kr * Rs / (Zc * w) * 1.0                      # Np/m (wide-strip approx, both conductors)
    ad = np.pi * f / c0 * sub.er * (ee - 1) * sub.tand / (np.sqrt(ee) * (sub.er - 1))
    return ac + ad + 1j * beta, Zc

from functools import lru_cache

def ms_width(Zt, sub):
    return _ms_width(round(float(Zt), 1), sub)

@lru_cache(maxsize=100000)
def _ms_width(Zt, sub):
    lo, hi = 0.01 * sub.h, 20 * sub.h
    for _ in range(80):
        m = np.sqrt(lo * hi)
        if ms_static(m, sub)[0] > Zt: lo = m
        else: hi = m
    return m

def ms_line(Zt, length, sub, f):
    w = ms_width(Zt, sub)
    g, Zc = ms_gamma(w, sub, f)
    return abcd_tl(Zc, g * length)

def ms_elec_len(Zt, deg, sub, f0):
    return deg / 360 * _lam(round(float(Zt), 1), sub, f0)

@lru_cache(maxsize=100000)
def _lam(Zt, sub, f0):
    w = ms_width(Zt, sub)
    ee = ms_eeff_f(w, sub, f0)
    return c0 / (f0 * np.sqrt(ee))
