"""Linearity at full power: 400 MHz OFDM (120 kHz SCS, 64/256-QAM) through the HB-derived AM-AM/AM-PM of the PA MMIC.
Cases: raw PA, CFR only, CFR + LUT DPD. Also two-tone IMD3. Average-power efficiency computed quasi-statically."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ofdm_lin import *

_c = json.load(open('chain3.json'))['curves']
am = {k: dict(pin=v['pin'], pout=v['pout'], ph=v['ph'], pdc=v['pdc']) for k, v in _c.items()}
FREQS = ['7.125', '7.635', '8.400']
x0, syms, idx, N = ofdm(nsym=12, qam=256)
NSC = 3168
xc = cfr(x0, 8.0, N, idx)
print('PAPR raw %.2f dB, after CFR %.2f dB, CFR EVM %.2f%%' % (papr(x0), papr(xc), evm(xc, x0, N, idx, 12)))

def amp(pdbm): return np.sqrt(10**(np.asarray(pdbm) / 10) * 1e-3 * 100)

KEYS = list(am.keys())
rng2 = np.random.default_rng(3)
def dpd_model(fk, same=False):
    """DPD identified on a *different* model: neighbouring HB frequency (~250 MHz away, i.e. channel-edge behaviour),
    64-entry LUT, measurement noise 0.03 dB / 0.3 deg -> realistic residual error instead of a perfect inverse"""
    i = KEYS.index(fk); j = i if same else (i + 1 if i + 1 < len(KEYS) else i - 1)
    d = am[KEYS[j]]
    pin = np.array(d['pin']); pout = np.array(d['pout']); ph = np.array(d['ph'])
    sel = np.linspace(0, len(pin) - 1, 64).astype(int)
    pout_m = pout[sel] + rng2.normal(0, 0.03, 64); ph_m = ph[sel] + rng2.normal(0, 0.3, 64)
    pout_m = np.maximum.accumulate(pout_m + 1e-4 * np.arange(64))
    return PAModel(pin[sel], pout_m, ph_m)

def run(fk, pout_avg_list, mode):
    d = am[fk]
    pin = np.array(d['pin']); pout = np.array(d['pout']); ph = np.array(d['ph']); pdc = np.array(d['pdc'])
    pa = PAModel(pin, pout, ph)
    G = amp(pout[0]) / amp(pin[0])
    out = []
    for po in pout_avg_list:
        ref = xc if mode != 'raw' else x0
        target = ref / np.sqrt(np.mean(abs(ref)**2)) * amp(po)          # desired linear output
        u = target / G
        if mode in ('dpd', 'dpdcal'):
            pm = dpd_model(fk, same=(mode == 'dpdcal'))
            u = dpd_lut(pm, u, G)
        y = pa(u)
        a_in = abs(u)
        p_inst_in = 10 * np.log10(np.maximum(a_in**2 / 100 / 1e-3, 1e-12))
        pdc_avg = np.mean(np.interp(p_inst_in, pin, pdc))
        Pout_W = np.mean(abs(y)**2) / 100; Pin_W = np.mean(a_in**2) / 100
        out.append(dict(Pavg=10 * np.log10(Pout_W / 1e-3), ACLR=aclr(y, N, NSC, 1), EVM=evm(y, x0, N, idx, 12),
                        PAE=100 * (Pout_W - Pin_W) / pdc_avg, DE=100 * Pout_W / pdc_avg))
    return out

P = np.arange(22, 37.01, 0.5)
results = {}
for fk in FREQS:
    results[fk] = {m: run(fk, P, m) for m in ['raw', 'cfr', 'dpd', 'dpdcal']}

# operating point: max average power with ACLR <= -45 dBc and EVM <= 3.5 % (256-QAM)  (3GPP-like BS limits)
summary = {}
for fk in FREQS:
    s = {}
    for m in ['raw', 'cfr', 'dpd', 'dpdcal']:
        ok = [r for r in results[fk][m] if r['ACLR'] <= -45 and r['EVM'] <= 3.5]
        s[m] = max(ok, key=lambda r: r['Pavg']) if ok else None
    summary[fk] = s
    for m in ['raw', 'cfr', 'dpd', 'dpdcal']:
        r = s[m]
        print(fk, m, 'max Pavg meeting ACLR<-45 & EVM<3.5%%:', None if r is None else 'Pavg %.1f dBm, ACLR %.1f dBc, EVM %.2f%%, PAE %.1f%%' % (r['Pavg'], r['ACLR'], r['EVM'], r['PAE']))

# "full-power" point: average output when OFDM peaks (after CFR) reach the PA's P1dB-ish ceiling -> report at Pavg = P3dB - PAPR_cfr
full = {}
for fk in FREQS:
    d = am[fk]; pout = np.array(d['pout']); g = pout - np.array(d['pin']); k3 = np.where(g <= g[0] - 3)[0][0]
    pfull = pout[k3] - papr(xc)
    r = {m: run(fk, [pfull], m)[0] for m in ['raw', 'cfr', 'dpd', 'dpdcal']}
    full[fk] = dict(Pavg=pfull, **{m: r[m] for m in r})
    print('FULL-POWER', fk, 'Pavg %.2f dBm' % pfull, {m: 'ACLR %.1f, EVM %.2f, PAE %.1f' % (r[m]['ACLR'], r[m]['EVM'], r[m]['PAE']) for m in r})

# two-tone IMD3 (20 MHz spacing) vs output power, centre frequency
def imd3(fk, plist):
    d = am[fk]; pa = PAModel(d['pin'], d['pout'], d['ph']); G = amp(d['pout'][0]) / amp(d['pin'][0])
    n = 4096; t = np.arange(n); k = 64
    s = (np.exp(2j * np.pi * k * t / n) + np.exp(-2j * np.pi * k * t / n)) / np.sqrt(2)
    res = []
    for po in plist:
        y = pa(s * amp(po) / G); Y = abs(np.fft.fft(y))**2
        res.append((po, 10 * np.log10(Y[3 * k] / Y[k]), 10 * np.log10(np.mean(abs(y)**2) / 100 / 1e-3)))
    return res
tt = imd3('7.635', np.arange(20, 38.01, 0.5))

json.dump(dict(summary=summary, full=full, imd3=tt, papr_cfr=papr(xc), papr_raw=papr(x0)), open('lin3_results.json', 'w'), indent=1, default=float)

# figures
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
sty = dict(raw=('C3', 'no CFR/DPD'), cfr=('C1', 'CFR 8 dB'), dpd=('C2', 'CFR+DPD, off-freq model'), dpdcal=('C0', 'CFR+DPD, calibrated'))
for fk, ls in zip(FREQS, ['-', '--', ':']):
    for m in ['raw', 'cfr', 'dpd', 'dpdcal']:
        r = results[fk][m]; c, lab = sty[m]
        ax[0].plot([q['Pavg'] for q in r], [q['ACLR'] for q in r], color=c, ls=ls, label=f'{lab} @ {fk}' if True else None)
        ax[1].plot([q['Pavg'] for q in r], [q['EVM'] for q in r], color=c, ls=ls)
        ax[2].plot([q['Pavg'] for q in r], [q['PAE'] for q in r], color=c, ls=ls)
ax[0].axhline(-45, color='k', lw=0.7); ax[1].axhline(3.5, color='k', lw=0.7)
ax[0].set_ylabel('ACLR (dBc)'); ax[1].set_ylabel('EVM (%) 256-QAM'); ax[2].set_ylabel('PAE with OFDM (%)'); ax[1].set_ylim(0, 12); ax[0].set_ylim(-70, -15)
for a in ax: a.set_xlabel('Average output power (dBm)'); a.grid(alpha=.3)
ax[0].legend(fontsize=5.5, ncol=1)
fig.suptitle('400 MHz OFDM (3168 sc, 120 kHz SCS) through the real-part TX path (QPD2018D x2, QPD2060D, TGF2933) — solid 7.125, dashed 7.635, dotted 8.4 GHz', fontsize=9)
fig.tight_layout(); fig.savefig('fig3_linearity.png', dpi=160)

fig, ax = plt.subplots(figsize=(5, 3.4))
for fk in ['7.635']:
    for m in ['raw', 'dpdcal']:
        d = am[fk]; pa = PAModel(d['pin'], d['pout'], d['ph']); G = amp(d['pout'][0]) / amp(d['pin'][0])
        ref = xc if m == 'dpdcal' else x0
        po = full[fk]['Pavg']
        u = ref / np.sqrt(np.mean(abs(ref)**2)) * amp(po) / G
        if m == 'dpdcal': u = dpd_lut(dpd_model(fk, True), u, G)
        y = pa(u)
        Y = np.zeros(N)
        for k in range(len(y) // N): Y += abs(np.fft.fft(y[k * N:(k + 1) * N]))**2
        Y = np.fft.fftshift(Y); Y = 10 * np.log10(Y / Y.max() + 1e-15)
        fs = 4096 * 4 * 120e3
        fr = (np.arange(N) - N / 2) * fs / N / 1e6
        k = 16; Ys = np.convolve(Y, np.ones(k) / k, 'same')
        ax.plot(fr, Ys, label=('no CFR/DPD' if m == 'raw' else 'CFR + DPD'))
ax.set_xlim(-1200, 1200); ax.set_ylim(-80, 5); ax.set_xlabel('Offset (MHz)'); ax.set_ylabel('PSD (dB, norm.)'); ax.grid(alpha=.3); ax.legend(fontsize=7)
ax.set_title('Output spectrum at full-power point, 7.635 GHz', fontsize=8)
fig.tight_layout(); fig.savefig('fig3_spectrum.png', dpi=160)
