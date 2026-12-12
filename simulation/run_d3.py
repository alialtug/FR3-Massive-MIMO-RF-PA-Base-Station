import json, numpy as np
from pcb_stage import *
import calib_qpd2018d as Q
from scipy.optimize import brentq
dev = Q.make2060(json.load(open('qpd2018d_fit.json'))['x']); Vd = 8.0
Vq = brentq(lambda v: dev.ids(v, Vd) - 0.097, -2.5, 0.5)
Rr = np.arange(6, 61, 3.0); Xr = np.arange(0, 61, 3.0)
maps = loadpull_maps(dev, Vq, Vd, Rr, Xr, np.arange(-20, 30.01, 1.0), 'q2060')
Zo = zopt(maps, Rr, Xr, 27.5)
print('Zopt', [(z, round(p, 2), round(e, 1), round(g, 1)) for z, p, e, g in Zo], flush=True)
xo = fit_omn([z for z, *_ in Zo])
for f, z in zip(FB, Zo): T = omn_T(xo, f); print('OMN', f/1e9, np.round(zin_from_abcd(T, 50), 1), z[0], 'loss %.2f' % (-10*np.log10(gp_net(T))), flush=True)
yi = fit_imn(dev, Vq, Vd, xo)
S = stage_S(dev, Vq, Vd, xo, yi, np.logspace(np.log10(0.05e9), np.log10(40e9), 300)); mu = stab(S)[1]
Sb = stage_S(dev, Vq, Vd, xo, yi, np.linspace(FB[0], FB[-1], 7))
print('mu_min', mu.min(), 'G', np.round(20*np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20*np.log10(abs(Sb[:, 0, 0])), 1))
json.dump(dict(x=list(xo), y=list(yi), Vq=Vq, Vd=Vd, Zopt=[[z.real, z.imag] for z, *_ in Zo], mu_min=float(mu.min())), open('pcb_d3.json', 'w'))
