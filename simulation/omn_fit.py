import numpy as np, sys, json
from scipy.optimize import differential_evolution, minimize
from stage2 import *
which = sys.argv[1]
d = [np.load(f'lp_{which}_{i}.npz') for i in range(3)]
Pmin = 29.0 if which == 'final' else 24.5
Zopt = []
for di in d:
    P, E = di['P'], di['E']
    i, j = np.unravel_index(np.nanargmax(np.where(P >= Pmin, E, np.nan)), E.shape)
    Zopt.append(complex(di['R'][i], di['X'][j]))
Zopt = np.array(Zopt); print('Zopt', Zopt)
maps = load_maps(which)
def cost(x):
    c = 0
    for k, (f, Zo) in enumerate(zip(FB, Zopt)):
        T = omn_T(x, f); Z = zin_from_abcd(T, 50.0)
        G = (Z - Zo) / (Z + np.conj(Zo))
        c += 4 * abs(G)**2 + 5 * (1 - gp_net(T))
    for f in 2 * FB:
        Z2 = zin_from_abcd(omn_T(x, f), 50.0); c += 0.004 * max(abs(Z2) - 10, 0)
    return c
bnd = [(70, 100), (0, 6), (0.0, 1.5), (5, 150), (50, 100), (0.005, 0.8), (2, 150), (50, 100)]
r = differential_evolution(cost, bnd, seed=11, maxiter=500, popsize=25, tol=0, atol=0, polish=True, init='sobol')
x = r.x
print('cost', r.fun, 'x', np.round(x, 3))
for k, f in enumerate(FB):
    T = omn_T(x, f); Z = zin_from_abcd(T, 50.0); gp = gp_net(T)
    print('f %.3f Z %s Zopt %s loss %.2f dB  mapP %.2f mapPAE %.1f' % (f/1e9, np.round(Z,1), Zopt[k], -10*np.log10(gp), maps[k][0]([[Z.real,Z.imag]])[0], maps[k][1]([[Z.real,Z.imag]])[0]))
for f in 2*FB: print(' 2f0', f/1e9, np.round(zin_from_abcd(omn_T(x, f), 50.0),1))
json.dump(dict(x=list(x), Zopt=[[z.real,z.imag] for z in Zopt]), open(f'omn_{which}.json','w'))
