import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import calib_qpd1022 as C
x = np.array(json.load(open('qpd1022_fit.json'))['x']); dev = C.make(x)
rows = []
for (f, t, Zs, ZL, P3, E3, G3) in C.DATA:
    r = C.lp_point(dev, f, Zs, ZL); rows.append((f, 32, t, P3, r['P3'], E3, r['PAE3'], G3, r['G3']))
json.dump(rows, open('calib_table_q.json', 'w'))
lab = ['%dG %s' % (f, 'pwr' if t == 'P' else 'eff') for f, v, t, *_ in rows]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6)); xx = np.arange(len(rows))
for a, (i, j, yl) in zip(ax, [(3, 4, 'P3dB (dBm)'), (5, 6, 'PAE @ P3dB (%)'), (7, 8, 'G3dB (dB)')]):
    a.bar(xx - 0.2, [r[i] for r in rows], 0.4, label='Qorvo datasheet (measured)', color='0.6')
    a.bar(xx + 0.2, [r[j] for r in rows], 0.4, label='calibrated model (HB)', color='C0')
    a.set_xticks(xx); a.set_xticklabels(lab, rotation=45, fontsize=7); a.set_ylabel(yl); a.grid(alpha=.3, axis='y')
    lo = min(min(r[i] for r in rows), min(r[j] for r in rows)); a.set_ylim(lo * 0.85, None)
ax[0].legend(fontsize=7)
fig.suptitle('QPD1022 model calibration (die + QFN package): datasheet load-pull Zs/ZL at the package leads, 32 V, IDQ 50 mA', fontsize=9)
fig.tight_layout(); fig.savefig('fig3_calibration.png', dpi=160)
for r in rows: print(r)
