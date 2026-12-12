"""stripline.py -- symmetric stripline on L4 (RO4350B core 0.254 mm + RO4450F/RO4350B to L5, b = 0.526 mm),
Cohn's exact zero-thickness impedance K(k)/K(k'), Pozar conductor loss, dielectric loss; TEM so lambda = c/(f sqrt(er)).
Used for the CP feed (branch-line hybrids, per-probe matching) and the 1:4 Wilkinson, which moved from L7 microstrip
to an L3/L5-shielded stripline layer so that the whole back layer is free for the PA line-up."""
import numpy as np
from scipy.special import ellipk
from scipy.optimize import brentq
ER, TAND, B, T = 3.62, 0.0037, 0.526e-3, 18e-6      # mixed RO4350B (3.66) / RO4450F (3.52) -> 3.62
SIGMA, ROUGH = 5.8e7 * 0.85, 0.6e-6
c0 = 299792458.0; mu0 = 4e-7 * np.pi; F0 = 7.76e9

def z0(w):
    k = 1 / np.cosh(np.pi * w / (2 * B)); kp = np.tanh(np.pi * w / (2 * B))
    return 30 * np.pi / np.sqrt(ER) * ellipk(k**2) / ellipk(kp**2)
def width(Z):
    return brentq(lambda w: z0(w) - Z, 5e-6, 20e-3)
def length(deg, f0=F0):
    return deg / 360 * c0 / (f0 * np.sqrt(ER))
def gamma(Z, f):
    w = width(Z); Rs = np.sqrt(np.pi * f * mu0 / SIGMA)
    delta = 1 / np.sqrt(np.pi * f * mu0 * SIGMA); Kr = 1 + 2 / np.pi * np.arctan(1.4 * (ROUGH / delta)**2)
    A = 1 + 2 * w / (B - T) + (B + T) / (np.pi * (B - T)) * np.log((2 * B - T) / T)
    ac = 2.7e-3 * Rs * ER * Z / (30 * np.pi * (B - T)) * A * Kr if Z * np.sqrt(ER) < 120 else \
        0.16 * Rs / (Z * B) * (1 + B / (0.5 * w + 0.7 * T) * (0.5 + 0.414 * T / w + np.log(4 * np.pi * w / T) / (2 * np.pi))) * Kr
    k = 2 * np.pi * f * np.sqrt(ER) / c0; ad = k * TAND / 2
    return ac + ad + 1j * k

if __name__ == '__main__':
    for Z in (15, 25, 35.36, 50, 60, 70.71, 80, 100):
        print('%6.2f ohm  w = %.3f mm   lambda/4 = %.2f mm   loss %.3f dB/cm' % (Z, width(Z) * 1e3, length(90) * 1e3, 8.686 * gamma(Z, F0).real / 100))
