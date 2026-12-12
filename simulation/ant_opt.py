"""Automatic optimisation of the foam-spaced stacked patch: (Ld, Lp, a, h2) -> worst-case matched |S11| over 7.125-8.4 GHz."""
import json, numpy as np, sys, time
from scipy.optimize import differential_evolution
from fdtd import run, save
from cp_feed import match_T
from networks import abcd2s
FB = np.linspace(7.0e9, 8.6e9, 17)
def evaluate(p, final=False):
    Ld, Lp, a, h2 = p
    r = run(Ld * 1e-3, Lp * 1e-3, a * 1e-3, h1=0.762e-3, h2=h2 * 1e-3, er=2.98, er2=2.98, dx=0.5e-3, dzc=0.381e-3,
            nz_air=16, margin=7e-3, nsteps=5500 if not final else 9000, freqs=FB, verbose=False, plane_k_off=8)
    m = (FB >= 7.1e9) & (FB <= 8.45e9); f = FB[m]; s = r['S11'][m]
    def gam(x):
        return np.array([abs((lambda S: S[0, 0] + S[0, 1] * S[1, 0] * si / (1 - S[1, 1] * si))(abcd2s(match_T(x, fi)))) for fi, si in zip(f, s)])
    rm = differential_evolution(lambda x: gam(x).max(), [(20, 100), (5, 170), (15, 100), (5, 170)], seed=1, maxiter=40, popsize=10, tol=1e-6)
    c = 20 * np.log10(gam(rm.x).max())
    raw = 20 * np.log10(abs(s)).max()
    with open('ant_opt_log.txt', 'a') as fh: fh.write('%s matched %.2f raw %.2f x=%s\n' % (np.round(p, 3).tolist(), c, raw, np.round(rm.x, 1).tolist()))
    return (c, r, rm.x) if final else c
if __name__ == '__main__':
    bnd = [(7.0, 11.0), (6.0, 11.5), (1.5, 4.5), (0.76, 1.6)]
    r = differential_evolution(evaluate, bnd, seed=3, maxiter=7, popsize=5, tol=1e-6, workers=2, updating='deferred', polish=False, init='sobol')
    print('BEST', r.x, r.fun)
    json.dump(dict(p=list(r.x), cost=float(r.fun)), open('ant_best.json', 'w'))
