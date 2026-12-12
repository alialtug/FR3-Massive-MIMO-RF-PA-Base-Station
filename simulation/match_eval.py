import glob, json, numpy as np
from scipy.optimize import differential_evolution
from cp_feed import load_ant, match_T
from networks import abcd2s
for fn in sorted(glob.glob('ant_*.json')):
    a = load_ant(fn); m = (a['f'] >= 7.125e9) & (a['f'] <= 8.4e9)
    f = a['f'][m]; s = a['S11'][m]
    def gam(x):
        out = []
        for fi, si in zip(f, s):
            S = abcd2s(match_T(x, fi)); out.append(abs(S[0, 0] + S[0, 1] * S[1, 0] * si / (1 - S[1, 1] * si)))
        return np.array(out)
    r = differential_evolution(lambda x: gam(x).max(), [(20, 100), (5, 170), (15, 100), (5, 170)], seed=1, maxiter=120, tol=1e-8)
    g = gam(r.x)
    print(fn, 'best worst-case |S11| with match %.1f dB, mean %.1f, x=%s' % (20*np.log10(g.max()), 20*np.log10(g).mean(), np.round(r.x, 1)))
