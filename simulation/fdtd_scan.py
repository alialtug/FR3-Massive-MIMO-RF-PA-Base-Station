import sys, json, numpy as np
from fdtd import run
Ld, Lp, a = [float(x) * 1e-3 for x in sys.argv[1:4]]
h1 = float(sys.argv[4]) * 1e-3 if len(sys.argv) > 4 else 0.508e-3
h2 = float(sys.argv[5]) * 1e-3 if len(sys.argv) > 5 else 0.762e-3
r = run(Ld, Lp, a, h1=h1, h2=h2, nsteps=9000, verbose=False, freqs=np.linspace(6.5e9, 9.2e9, 28))
db = lambda x: 20 * np.log10(abs(x))
band = (r['freqs'] >= 7.125e9) & (r['freqs'] <= 8.4e9)
tag = '_'.join(sys.argv[1:])
print(tag, 'band S11 worst %.1f  mean %.1f  S21 worst %.1f  G mean %.2f dBi' % (db(r['S11'][band]).max(), db(r['S11'][band]).mean(), db(r['S21'][band]).max(), 10*np.log10(r['G'][band]).mean()))
print(' S11:', np.round(db(r['S11']), 1).tolist())
print(' Z:', [f'{z.real:.0f}{z.imag:+.0f}j' for z in r['Zin']])
from fdtd import save; save(r, f'ant_{tag}.json')
