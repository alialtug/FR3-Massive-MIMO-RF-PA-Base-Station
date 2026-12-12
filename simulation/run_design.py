import numpy as np, json, sys
from scipy.optimize import differential_evolution
from stage import *
FSS2 = np.logspace(np.log10(0.05e9), np.log10(40e9), 120)
ZOPT = {'final': [190+190j, 160+205j, 160+175j], 'driver': [340+415j, 310+400j, 265+400j]}
which = sys.argv[1]
dev = HEMT(4, 40) if which == 'final' else HEMT(4, 16)
Vq, Vdd = -2.95, 28
Zopt = np.array(ZOPT[which])
def cost_omn(x):
    c = 0
    for f, Zo in zip(FB, Zopt):
        T = omn_T(x, f); Zd = zout_from_abcd(T, 50.0)
        G = (Zd - Zo) / (Zd + np.conj(Zo))
        c += abs(G)**2 * 4 + (1 - gp_net(T)) * 3
    for f in 2 * FB:
        Zd = zout_from_abcd(omn_T(x, f), 50.0)
        c += 0.5 * (abs(Zd) / 50)**2 if abs(Zd) > 10 else 0
    return c
bnd = [(0.3, 8), (0.1, 2.0), (0.05, 4), (0.01, 1.5), (0.05, 4), (0.01, 1.5)]
r = differential_evolution(cost_omn, bnd, seed=1, maxiter=200, tol=1e-9, polish=True, workers=1)
x = r.x
for f, Zo in zip(FB, Zopt):
    T = omn_T(x, f); print('OMN', f/1e9, 'Zpres', np.round(zout_from_abcd(T, 50),1), 'Zopt', Zo, 'loss dB', round(-10*np.log10(gp_net(T)),2))
for f in 2*FB: print('  2f0', f/1e9, np.round(zout_from_abcd(omn_T(x, f), 50),1))
sys.stdout.flush()
fb7 = np.linspace(7.125e9, 8.4e9, 7)
def cost_imn(y):
    S = stage_S(dev, Vq, Vdd, x, y, FSS2); K, mu, _ = stab(S)
    pen = np.sum(np.maximum(1.05 - mu, 0)) * 50
    Sb = stage_S(dev, Vq, Vdd, x, y, fb7)
    g = 20*np.log10(abs(Sb[:, 1, 0])); s11 = 20*np.log10(abs(Sb[:, 0, 0]))
    return pen - g.min() + 0.5*(g.max()-g.min()) + 0.3*np.sum(np.maximum(s11 + 12, 0))
bnd2 = [(0.1, 5), (0.2, 5), (0.05, 3), (0.02, 2), (0, 15), (5, 200), (0.1, 5), (50, 1000)]
r2 = differential_evolution(cost_imn, bnd2, seed=1, maxiter=120, tol=1e-9, polish=False, popsize=12)
y = r2.x
S = stage_S(dev, Vq, Vdd, x, y, FSS); K, mu, _ = stab(S)
Sb = stage_S(dev, Vq, Vdd, x, y, fb7)
print('IMN', np.round(y,3), 'mu_min', mu.min(), 'G', np.round(20*np.log10(abs(Sb[:,1,0])),2), 'S11', np.round(20*np.log10(abs(Sb[:,0,0])),1))
json.dump(dict(Zopt=[[z.real, z.imag] for z in Zopt], x=list(x), y=list(y), mu_min=float(mu.min())), open(f'design_{which}.json','w'), indent=1)
