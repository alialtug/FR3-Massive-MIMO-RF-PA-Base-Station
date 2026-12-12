import numpy as np, sys
from gan_hb import HEMT
from loadpull import run_point, summarize
which, fi = sys.argv[1], int(sys.argv[2])
f0 = [7.125e9, 7.76e9, 8.4e9][fi]
dev = HEMT(4, 40) if which == 'final' else HEMT(4, 15)
Vq = -2.95 if which == 'final' else -2.8
pins = np.arange(-20, 28, 1.0)
Rs = np.arange(30, 451, 15); Xs = np.arange(-30, 451, 15)
P = np.full((len(Rs), len(Xs)), np.nan); E = P.copy(); G = P.copy(); Pi = P.copy()
for i, R in enumerate(Rs):
    for j, X in enumerate(Xs):
        res, Zs = run_point(dev, f0, complex(R, X), Vq, 28, pins)
        if not all(r['ok'] for r in res): continue
        s = summarize(res, pins)
        P[i, j], E[i, j], G[i, j] = s['P3dB'], s['PAE3dB'], s['Gss']
np.savez(f'lp_{which}_{fi}.npz', R=Rs, X=Xs, P=P, E=E, G=G)
print('done', which, fi)
