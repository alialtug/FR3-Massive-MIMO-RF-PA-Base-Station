import sys, numpy as np
from fdtd import run, save
Ld, Lp, a = [float(v) * 1e-3 for v in sys.argv[1:4]]
r = run(Ld, Lp, a, h1=1.524e-3, h2=1.524e-3, er=2.98, er2=2.98, dx=0.4e-3, dzc=0.254e-3, nz_air=24, margin=8e-3,
        nsteps=10000, freqs=np.linspace(6.8e9, 8.8e9, 41), verbose=False, plane_k_off=14)
save(r, 'antfinal_%s.json' % '_'.join(sys.argv[1:4]))
db = lambda x: 20 * np.log10(abs(x))
for f, s, s2, z, g in zip(r['freqs'], r['S11'], r['S21'], r['Zin'], r['G']):
    print('%.2f S11 %.1f S21 %.1f Z %.0f%+.0fj G %.2f' % (f / 1e9, db(s), db(s2), z.real, z.imag, 10 * np.log10(g)))
