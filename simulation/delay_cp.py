"""Path delay and CP phase analysis.
 1) Group delay to each of the 4 antennas through the 1:4 Wilkinson (equal by construction -> show numbers)
 2) Group delay of the whole TX path (small-signal S21 of every stage + Wilkinson + hybrid) and its flatness over the band
 3) 90-degree CP phase: branch-line hybrid vs Wilkinson + lambda/4 delay line, vs frequency -> axial ratio of an ideal dual-fed patch
 4) Beam squint check: equal-delay (true-time-delay) feed vs phase-only steering across 7.125-8.4 GHz"""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from wilkinson import wilkinson_S
from cp_feed import hybrid1_S, wilk_delay_S
from pcb_stage import stage_S
import calib_qpd2018d as Q, calib_tgf2933 as C

f = np.linspace(7.0e9, 8.55e9, 156); w = 2 * np.pi * f
band = (f >= 7.125e9) & (f <= 8.4e9)
def gd(ph):  # group delay from unwrapped phase
    return -np.gradient(np.unwrap(ph), w)

# 1) Wilkinson branches
SW = np.array([wilkinson_S(fi) for fi in f])
br = [gd(np.angle(SW[:, k, 0])) for k in range(1, 5)]
ph_br = [np.degrees(np.angle(SW[:, k, 0])) for k in range(1, 5)]
print('Wilkinson branch group delay (ps) at 7.76 GHz:', [round(b[np.argmin(abs(f - 7.76e9))] * 1e12, 3) for b in br])
print('max branch-to-branch delay difference over band: %.4f ps, phase difference %.4f deg' % (
    max((np.max(np.abs(br[i][band] - br[0][band])) for i in range(4))) * 1e12,
    max((np.max(np.abs(ph_br[i][band] - ph_br[0][band])) for i in range(4)))))

# 2) whole path group delay (small signal)
dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json')); dp = json.load(open('pcb_pa.json'))
xq = json.load(open('qpd2018d_fit.json'))['x']
QD, Q6, TG = Q.make(xq), Q.make2060(xq), C.make(np.array(json.load(open('tgf2933_fit.json'))['x']))
S1 = stage_S(QD, dq['Vq'], dq['Vd'], dq['x'], dq['y'], f)
S3 = stage_S(Q6, d3['Vq'], d3['Vd'], d3['x'], d3['y'], f)
S4 = stage_S(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], f)
SH = np.array([hybrid1_S(fi) for fi in f])
ph_path = 2 * np.angle(S1[:, 1, 0]) + np.angle(S3[:, 1, 0]) + np.angle(S4[:, 1, 0]) + np.angle(SW[:, 1, 0]) + np.angle(SH[:, 1, 0])
gdp = gd(ph_path)
print('TX path group delay (stages+Wilkinson+hybrid): %.1f ps at 7.76 GHz, variation over band %.1f ps (min %.1f, max %.1f)' % (
    gdp[np.argmin(abs(f - 7.76e9))] * 1e12, (gdp[band].max() - gdp[band].min()) * 1e12, gdp[band].min() * 1e12, gdp[band].max() * 1e12))

# 3) CP: hybrid vs delay line; AR of an ideal dual-fed patch fed with amplitude ratio a and phase d
def ar_db(a_ratio, dphi_deg):
    Ex = 1.0; Ey = a_ratio * np.exp(-1j * np.radians(dphi_deg))
    ER = abs(Ex + 1j * Ey) / np.sqrt(2); EL = abs(Ex - 1j * Ey) / np.sqrt(2)
    return 20 * np.log10((ER + EL) / abs(ER - EL))
SD = np.array([wilk_delay_S(fi) for fi in f])
hyb_amp = abs(SH[:, 1, 0]) / abs(SH[:, 2, 0]); hyb_ph = np.degrees(np.angle(SH[:, 1, 0] / SH[:, 2, 0]))
del_amp = abs(SD[:, 1, 0]) / abs(SD[:, 2, 0]); del_ph = np.degrees(np.angle(SD[:, 1, 0] / SD[:, 2, 0]))
AR_h = ar_db(1 / hyb_amp, abs(hyb_ph)); AR_d = ar_db(1 / del_amp, abs(del_ph))
print('Hybrid: phase %.1f..%.1f deg, AR %.2f..%.2f dB | lambda/4 delay line: phase %.1f..%.1f deg, AR %.2f..%.2f dB' % (
    abs(hyb_ph[band]).min(), abs(hyb_ph[band]).max(), AR_h[band].min(), AR_h[band].max(),
    abs(del_ph[band]).min(), abs(del_ph[band]).max(), AR_d[band].min(), AR_d[band].max()))

# 4) squint: 32 columns at 17.85 mm, steer to 45 deg at 7.76 GHz
d = 17.85e-3; c0 = 299792458.0; th0 = np.radians(45)
ang_phase = np.degrees(np.arcsin(np.clip(7.76e9 / f * np.sin(th0), -1, 1)))
print('Phase-only steering to 45 deg: beam at 7.125 GHz %.1f deg, at 8.4 GHz %.1f deg. TTD (delay) steering: 45.0 deg at all f' % (
    ang_phase[np.argmin(abs(f - 7.125e9))], ang_phase[np.argmin(abs(f - 8.4e9))]))

json.dump(dict(f=f.tolist(), br_ps=[(b * 1e12).tolist() for b in br], gd_path_ps=(gdp * 1e12).tolist(),
               hyb_ph=hyb_ph.tolist(), del_ph=del_ph.tolist(), AR_h=AR_h.tolist(), AR_d=AR_d.tolist()), open('delay_cp.json', 'w'))

fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
for k in range(4): ax[0].plot(f / 1e9, br[k] * 1e12, label=f'to antenna {k+1}', ls=['-', '--', ':', '-.'][k])
ax[0].plot(f / 1e9, gdp * 1e12 - gdp[band].mean() * 1e12 + br[0][band].mean() * 1e12, 'k', lw=0.8, label='whole TX path (offset)')
ax[0].axvspan(7.125, 8.4, color='0.92'); ax[0].set_ylabel('group delay (ps)'); ax[0].legend(fontsize=6); ax[0].set_title('Equal path delay to the 4 antennas', fontsize=8)
ax[1].plot(f / 1e9, abs(hyb_ph), label='branch-line hybrid'); ax[1].plot(f / 1e9, abs(del_ph), label='Wilkinson + λ/4 delay line')
ax[1].axhline(90, color='k', lw=0.6); ax[1].axvspan(7.125, 8.4, color='0.92'); ax[1].set_ylabel('phase difference X vs Y probe (deg)'); ax[1].legend(fontsize=7)
ax[1].set_title('How the 90° is made', fontsize=8)
ax[2].plot(f / 1e9, AR_h, label='hybrid'); ax[2].plot(f / 1e9, AR_d, label='λ/4 delay line'); ax[2].axhline(3, color='r', lw=0.6)
ax[2].axvspan(7.125, 8.4, color='0.92'); ax[2].set_ylabel('axial ratio from the feed alone (dB)'); ax[2].legend(fontsize=7); ax[2].set_title('Feed-limited axial ratio', fontsize=8)
for a in ax: a.set_xlabel('Frequency (GHz)'); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig('fig4_delay_cp.png', dpi=160)
