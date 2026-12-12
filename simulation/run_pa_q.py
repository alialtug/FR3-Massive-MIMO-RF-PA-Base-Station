"""QPD1022 (packaged 3x3 QFN) final stage on RO4350B: load-pull with the datasheet-calibrated model -> OMN/IMN fit -> stability.
usage: python run_pa_q.py Vd [Idq_mA] [Pmin]"""
import json, sys, numpy as np
from pcb_stage import *
import calib_qpd1022 as C

LW = 0.05                                     # nH, QFN lead -> 50-ohm-line pad transition (no bond wires)
x = np.array(json.load(open('qpd1022_fit.json'))['x']); dev = C.make(x)
Vd = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
Idq = float(sys.argv[2]) * 1e-3 if len(sys.argv) > 2 else 0.050
Pmin = float(sys.argv[3]) if len(sys.argv) > 3 else 37.0
Vq = C.vq_for(dev, Vd, Idq)
Rr = np.arange(2, 30.1, 1.5); Xr = np.arange(-20, 20.1, 1.5)
maps = loadpull_maps(dev, Vq, Vd, Rr, Xr, np.arange(4, 34.01, 1.0), 'q1022_%d' % Vd)
Zo = zopt(maps, Rr, Xr, Pmin)
print('Zopt', [(np.round(z, 2), round(p, 2), round(e, 1), round(g, 1)) for z, p, e, g in Zo], flush=True)
xo = fit_omn([z for z, *_ in Zo], Lw=LW)
for f, z in zip(FB, Zo):
    T = omn_T(xo, f); print('OMN', f / 1e9, np.round(zin_from_abcd(T, 50), 2), np.round(z[0], 2), 'loss %.2f dB' % (-10 * np.log10(gp_net(T))))
for f in 2 * FB: print(' 2f0', np.round(zin_from_abcd(omn_T(xo, f), 50), 1))
yi = fit_imn(dev, Vq, Vd, xo, Lw=LW)
S = stage_S(dev, Vq, Vd, xo, yi, np.logspace(np.log10(0.05e9), np.log10(40e9), 300)); mu = stab(S)[1]
Sb = stage_S(dev, Vq, Vd, xo, yi, np.linspace(FB[0], FB[-1], 7))
print('mu_min', mu.min(), 'G', np.round(20 * np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20 * np.log10(abs(Sb[:, 0, 0])), 1))
json.dump(dict(x=list(xo), y=list(yi), Vq=Vq, Vd=Vd, Idq=Idq, Zopt=[[z.real, z.imag] for z, *_ in Zo], mu_min=float(mu.min())),
          open('pcb_pa_q.json', 'w'))
