"""CP feed re-synthesised in stripline (layer L4): hybrid + per-probe match + 1:4 Wilkinson; matching re-optimised
with the series line limited to <= 80 ohm (>= 0.107 mm, fabricable) and the result compared with the L7 version."""
import json, numpy as np
from scipy.optimize import differential_evolution
import cp_feed as cf, stripline as sl
from networks import abcd_tl, abcd_shunt

def tlY_sl(Z, deg, f):
    g = sl.gamma(Z, f); gl = g * sl.length(deg)
    return np.array([[1 / (Z * np.tanh(gl)), -1 / (Z * np.sinh(gl))], [-1 / (Z * np.sinh(gl)), 1 / (Z * np.tanh(gl))]])
def match_T_sl(x, f):
    Z1, th1, Zs, ths = x
    T = abcd_tl(Z1, sl.gamma(Z1, f) * sl.length(th1))
    Zst = Zs / np.tanh(sl.gamma(Zs, f) * sl.length(ths))
    return T @ abcd_shunt(1 / Zst)
cf.tlY = tlY_sl; cf.match_T = match_T_sl            # element() / hybrid1_S() now use stripline

ant = cf.load_ant('antfinal_9.0_9.0_3.6.json')
band = (ant['f'] >= 7.125e9) & (ant['f'] <= 8.4e9)
antb = {k: (v[band] if isinstance(v, np.ndarray) else v) for k, v in ant.items()}
def cost(mx):
    e = cf.element(antb, 'hyb1', mx=mx)
    gr = np.array([q['GR'] for q in e]); s11 = np.array([q['S11'] for q in e])
    return -gr.min() + 0.2 * np.sum(np.maximum(s11 + 15, 0))
r = differential_evolution(cost, [(20, 80), (5, 170), (15, 80), (5, 170)], seed=2, maxiter=150, popsize=15, tol=1e-8)
mx = list(r.x)
get = lambda E, k: np.array([q[k] for q in E])
E = cf.element(ant, 'hyb1', mx=mx)
res = dict(mx=mx, S11_worst=float(get(E, 'S11')[band].max()), AR_worst=float(get(E, 'AR')[band].max()),
           GR_min=float(get(E, 'GR')[band].min()), GR_max=float(get(E, 'GR')[band].max()), GL_worst=float(get(E, 'GL')[band].max()),
           Piso_max=float(get(E, 'Piso')[band].max()),
           widths=dict(Z1=sl.width(mx[0]) * 1e3, L1=sl.length(mx[1]) * 1e3, Zs=sl.width(mx[2]) * 1e3, Ls=sl.length(mx[3]) * 1e3,
                       hyb_series=sl.width(35.36) * 1e3, hyb_shunt=sl.width(50) * 1e3, q=sl.length(90) * 1e3,
                       w50=sl.width(50) * 1e3, w70=sl.width(70.71) * 1e3),
           f=list(ant['f'] / 1e9), S11=list(get(E, 'S11')), AR=list(get(E, 'AR')), GR=list(get(E, 'GR')), GL=list(get(E, 'GL')))
# hybrid alone
for f in (7.125e9, 7.76e9, 8.4e9):
    S = cf.hybrid1_S(f)
    print('hyb %.3f: |S21| %.2f |S31| %.2f dB, dphi %.1f, S11 %.1f' % (f / 1e9, 20 * np.log10(abs(S[1, 0])), 20 * np.log10(abs(S[2, 0])),
          np.degrees(np.angle(S[1, 0] / S[2, 0])), 20 * np.log10(abs(S[0, 0]))))
json.dump(res, open('cp_feed_sl.json', 'w'), indent=1)
print({k: v for k, v in res.items() if k not in ('f', 'S11', 'AR', 'GR', 'GL')})
