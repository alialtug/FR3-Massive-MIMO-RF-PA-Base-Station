import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import calib_tgf2933 as C
x = np.array(json.load(open('tgf2933_fit.json'))['x']); dev = C.make(x)
rows = []
for (f, Vd, t, Zs, ZL, P3, E3, G3) in C.DATA:
    r = C.lp_point(dev, f, Vd, Zs, ZL); rows.append((f, Vd, t, P3, r['P3'], E3, r['PAE3'], G3, r['G3']))
json.dump(rows, open('calib_table.json', 'w'))
lab = ['%dG %dV %s' % (f, v, 'pwr' if t == 'P' else 'eff') for f, v, t, *_ in rows]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6)); xx = np.arange(len(rows))
for a, (i, j, yl) in zip(ax, [(3, 4, 'P3dB (dBm)'), (5, 6, 'PAE @ P3dB (%)'), (7, 8, 'G3dB (dB)')]):
    a.bar(xx - 0.2, [r[i] for r in rows], 0.4, label='Qorvo datasheet (measured)', color='0.6')
    a.bar(xx + 0.2, [r[j] for r in rows], 0.4, label='calibrated model (HB)', color='C0')
    a.set_xticks(xx); a.set_xticklabels(lab, rotation=45, fontsize=7); a.set_ylabel(yl); a.grid(alpha=.3, axis='y')
    lo = min(min(r[i] for r in rows), min(r[j] for r in rows)); a.set_ylim(lo * 0.85, None)
ax[0].legend(fontsize=7)
fig.suptitle('TGF2933 model calibration: same source/load impedances as the datasheet load-pull tables (bond wires excluded, IDQ 80 mA)', fontsize=9)
fig.tight_layout(); fig.savefig('fig3_calibration.png', dpi=160)
for r in rows: print(r)
