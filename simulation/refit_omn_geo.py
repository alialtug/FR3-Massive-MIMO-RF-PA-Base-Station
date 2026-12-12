"""Refit the QPD1022 OMN with a layout constraint: the open stub must clear the QFN side pins
(stub centre distance from the drain pin edge >= w(Zs)/2 - 0.35 mm). Then re-check stability, gain and HB PAE."""
import json, numpy as np
from scipy.optimize import differential_evolution
from pcb_stage import *
import calib_qpd1022 as C
from layout_l8 import w_of, l_of
P = json.load(open('pcb_pa_q.json')); xold = np.array(P['x']); yi = np.array(P['y'])
Zo = [complex(a, b) for a, b in P['Zopt']]; LW = xold[7]
def cost(x):
    x = list(x) + [LW]; c = 0
    for f, z in zip(FB, Zo):
        T = omn_T(x, f); Z = zin_from_abcd(T, 50.0)
        c += 4 * abs((Z - z) / (Z + np.conj(z)))**2 + 6 * (1 - gp_net(T))
    for f in 2 * FB:
        c += 0.3 * min(abs(zin_from_abcd(omn_T(x, f), 50.0)) / 15, 3)
    gap = l_of(x[1], x[2]) - (w_of(x[3]) / 2 - 0.35)
    c += 20 * max(-gap, 0)
    return c
bnd = [(80, 100), (10, 60), (2, 120), (10, 70), (2, 120), (20, 90), (2, 120)]
best = None
for seed in (2, 5):
    r = differential_evolution(cost, bnd, seed=seed, maxiter=400, popsize=20, tol=0, atol=0, polish=True, init='sobol')
    if best is None or r.fun < best.fun: best = r
xo = np.array(list(best.x) + [LW])
print('old cost', cost(xold[:7]), 'new cost', best.fun, 'x', np.round(xo, 2))
print('gap', l_of(xo[1], xo[2]) - (w_of(xo[3]) / 2 - 0.35))
for f, z in zip(FB, Zo):
    T = omn_T(xo, f); print('OMN', f / 1e9, np.round(zin_from_abcd(T, 50), 2), 'target', np.round(z, 2), 'loss %.2f dB' % (-10 * np.log10(gp_net(T))))
for f in 2 * FB: print(' 2f0', np.round(zin_from_abcd(omn_T(xo, f), 50), 1))
dev = C.make(np.array(json.load(open('qpd1022_fit.json'))['x'])); Vq, Vd = P['Vq'], P['Vd']
S = stage_S(dev, Vq, Vd, xo, yi, np.logspace(np.log10(0.05e9), np.log10(40e9), 300)); mu = stab(S)[1]
Sb = stage_S(dev, Vq, Vd, xo, yi, np.linspace(FB[0], FB[-1], 7))
print('mu_min', mu.min(), 'G', np.round(20 * np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20 * np.log10(abs(Sb[:, 0, 0])), 1))
res = {}
for f0 in FB:
    o = hb_stage(dev, Vq, Vd, xo, yi, f0, [26.0, 27.0, 27.6])
    res[f0] = [(d['Pin'], round(d['Pout'], 2), round(d['PAE'], 1)) for d in o]; print(f0 / 1e9, res[f0], flush=True)
json.dump(dict(x=list(xo), y=list(yi), Vq=Vq, Vd=Vd, Idq=P['Idq'], Zopt=P['Zopt'], mu_min=float(mu.min()), x_prev=list(xold),
               hb={str(k): v for k, v in res.items()}), open('pcb_pa_q_geo.json', 'w'))
