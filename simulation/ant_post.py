"""Combine the FDTD dual-port stacked patch with (a) per-probe matching and (b) the CP feed (branch-line hybrid vs
Wilkinson + lambda/4 delay line). Outputs input match, AR, RHCP/LHCP realized gain, isolated-port loss, patterns."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import differential_evolution
from cp_feed import load_ant, element, match_T
from networks import ms_width, ms_elec_len, RO4350B_10mil as SUB

ant = load_ant('antfinal_9.0_9.0_3.6.json')
band = (ant['f'] >= 7.125e9) & (ant['f'] <= 8.4e9)
antb = {k: (v[band] if isinstance(v, np.ndarray) else v) for k, v in ant.items()}

def cost(mx):
    e = element(antb, 'hyb1', mx=mx)
    gr = np.array([q['GR'] for q in e]); s11 = np.array([q['S11'] for q in e])
    return -gr.min() + 0.2 * np.sum(np.maximum(s11 + 15, 0))
r = differential_evolution(cost, [(20, 100), (5, 170), (15, 100), (5, 170)], seed=2, maxiter=120, popsize=15, tol=1e-8)
mx = r.x
print('per-probe match: series line %.1f ohm / %.1f deg, open stub %.1f ohm / %.1f deg' % tuple(mx))
for Z, d in ((mx[0], mx[1]), (mx[2], mx[3])):
    print('   %.1f ohm: w = %.3f mm, L = %.2f mm' % (Z, ms_width(Z, SUB) * 1e3, ms_elec_len(Z, d, SUB, 7.76e9) * 1e3))
EH = element(ant, 'hyb1', mx=mx); ED = element(ant, 'delay', mx=mx); E0 = element(ant, 'hyb1', mx=None)
f = ant['f'] / 1e9
get = lambda E, k: np.array([q[k] for q in E])
for name, E in (('hybrid + match', EH), ('lambda/4 delay + match', ED), ('hybrid, no match', E0)):
    print('%-24s in-band: input S11 worst %.1f dB | AR worst %.2f dB | RHCP realized gain %.2f..%.2f dBi | LHCP %.1f dBi worst | isolated-port loss max %.1f %%' % (
        name, get(E, 'S11')[band].max(), get(E, 'AR')[band].max(), get(E, 'GR')[band].min(), get(E, 'GR')[band].max(),
        get(E, 'GL')[band].max(), 100 * get(E, 'Piso')[band].max()))

# radiation patterns (RHCP/LHCP) at 3 frequencies from the aperture-plane far field, port1 + port2 combined via hybrid weights
d = json.load(open('antfinal_9.0_9.0_3.6.json'))
th = np.array(d['th']); pats = d['pat']
fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
for ax, (fk, cuts) in zip(axs, pats.items()):
    fi = np.argmin(abs(ant['f'] - float(fk)))
    q = EH[fi]
    for ci, cut in enumerate(cuts):
        rows = np.array(cut[0])                                   # (Eth_re, Eth_im, Eph_re, Eph_im)
        Eth = rows[:, 0] + 1j * rows[:, 1]; Eph = rows[:, 2] + 1j * rows[:, 3]
        # port 2 = port 1 rotated by 90 deg in phi: for the two principal cuts, phi=0 cut of port2 equals phi=90 cut of port1 (up to sign)
        other = np.array(cuts[1 - ci][0]); Eth2 = other[:, 0] + 1j * other[:, 1]; Eph2 = other[:, 2] + 1j * other[:, 3]
        # equal-amplitude quadrature excitation (what the hybrid delivers)
        Et = Eth + (-1j) * (Eth2 if ci == 0 else -Eth2); Ep = Eph + (-1j) * (Eph2 if ci == 0 else -Eph2)
        ER = (Et - 1j * Ep) / np.sqrt(2); EL = (Et + 1j * Ep) / np.sqrt(2)
        nrm = max(abs(ER).max(), abs(EL).max())
        ax.plot(np.degrees(th), 20 * np.log10(abs(ER) / nrm + 1e-6), label=('RHCP' if ci == 0 else None), color='C0', ls=['-', '--'][ci])
        ax.plot(np.degrees(th), 20 * np.log10(abs(EL) / nrm + 1e-6), label=('LHCP' if ci == 0 else None), color='C3', ls=['-', '--'][ci])
    ax.set_ylim(-35, 2); ax.set_xlabel('θ (deg)'); ax.set_title('%.3f GHz (solid φ=0°, dashed φ=90°)' % (float(fk) / 1e9), fontsize=8); ax.grid(alpha=.3)
axs[0].set_ylabel('normalized pattern (dB)'); axs[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig4_ant_patterns.png', dpi=160)

fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
db = lambda x: 20 * np.log10(abs(x))
ax[0].plot(f, db(ant['S11']), label='probe port |S11| (raw)'); ax[0].plot(f, db(ant['S21']), label='port isolation |S21|')
ax[0].plot(f, get(EH, 'S11'), lw=2, label='element input (match + hybrid)'); ax[0].plot(f, get(ED, 'S11'), ls='--', label='element input (λ/4 delay line)')
ax[0].set_ylabel('dB'); ax[0].set_ylim(-40, 0); ax[0].legend(fontsize=6)
ax[1].plot(f, get(EH, 'AR'), lw=2, label='hybrid'); ax[1].plot(f, get(ED, 'AR'), ls='--', label='λ/4 delay line'); ax[1].axhline(3, color='r', lw=.7)
ax[1].set_ylabel('boresight axial ratio (dB)'); ax[1].set_ylim(0, 8); ax[1].legend(fontsize=7)
ax[2].plot(f, get(EH, 'GR'), lw=2, label='RHCP, hybrid'); ax[2].plot(f, get(EH, 'GL'), label='LHCP, hybrid'); ax[2].plot(f, get(ED, 'GR'), ls='--', label='RHCP, delay line')
ax[2].set_ylabel('realized gain, lower bound (dBic)'); ax[2].legend(fontsize=6); ax[2].set_ylim(-20, 8)
for a in ax: a.axvspan(7.125, 8.4, color='0.92'); a.set_xlabel('Frequency (GHz)'); a.grid(alpha=.3)
fig.suptitle('Dual-probe stacked patch (FDTD) + per-probe match + 90° hybrid: element performance', fontsize=9)
fig.tight_layout(); fig.savefig('fig4_ant_element.png', dpi=160)
json.dump(dict(mx=list(mx), f=f.tolist(), hyb={k: get(EH, k).tolist() for k in ('S11', 'AR', 'GR', 'GL', 'Piso')},
               dly={k: get(ED, k).tolist() for k in ('S11', 'AR', 'GR', 'GL')}), open('ant_post.json', 'w'), indent=1)
