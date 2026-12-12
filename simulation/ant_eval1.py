import sys, numpy as np
from ant_opt import FB
import ant_opt
from fdtd import run
p = [float(v) for v in sys.argv[1:6]]   # Ld Lp a h1 h2
Ld, Lp, a, h1, h2 = p
import fdtd
r = run(Ld*1e-3, Lp*1e-3, a*1e-3, h1=h1*1e-3, h2=h2*1e-3, er=2.98, er2=2.98, dx=0.5e-3, dzc=0.381e-3,
        nz_air=16, margin=7e-3, nsteps=6000, freqs=FB, verbose=False, plane_k_off=8)
from cp_feed import match_T
from networks import abcd2s
from scipy.optimize import differential_evolution
m = (FB >= 7.1e9) & (FB <= 8.45e9); f = FB[m]; s = r['S11'][m]
def gam(x):
    return np.array([abs((lambda S: S[0, 0] + S[0, 1] * S[1, 0] * si / (1 - S[1, 1] * si))(abcd2s(match_T(x, fi)))) for fi, si in zip(f, s)])
rm = differential_evolution(lambda x: gam(x).max(), [(20, 100), (5, 170), (15, 100), (5, 170)], seed=1, maxiter=60, popsize=12, tol=1e-6)
print(p, 'matched worst %.2f dB' % (20*np.log10(gam(rm.x).max())), 'raw S11:', np.round(20*np.log10(abs(r['S11'])),1).tolist(), 'Z:', [f'{z.real:.0f}{z.imag:+.0f}' for z in r['Zin']], flush=True)
