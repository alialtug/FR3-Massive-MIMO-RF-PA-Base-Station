"""Real-part lineup per TX path: TRX 0 dBm -> QPD2018D (D1) -> QPD2018D (D2) -> QPD1022 (packaged GaN PA, 20 V) -> 1:4 Wilkinson (RO4350B)
-> 4 antennas. HB of every stage with its real PCB networks at 6 frequencies; cascade with mismatch."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pcb_stage import *
import calib_qpd2018d as Q, calib_qpd1022 as C
from wilkinson import wilkinson_S

dq = json.load(open('pcb_driver.json')); dp = json.load(open('pcb_pa_q.json')); d3 = json.load(open('pcb_d3.json'))
xq = json.load(open('qpd2018d_fit.json'))['x']
QD = Q.make(xq); Q6 = Q.make2060(xq); TG = C.make(np.array(json.load(open('qpd1022_fit.json'))['x']))
PAD = float(__import__('sys').argv[1]) if len(__import__('sys').argv) > 1 else 0.0
freqs = np.linspace(7.125e9, 8.4e9, 6)
VIA = 0.16          # dB, probe-fed via into each stacked patch

def curve(r):
    return [np.array([q[k] for q in r]) for k in ('Pin', 'Pout', 'Pdc', 'ph')]

import pickle, os
R0 = pickle.load(open('hb_cache.pkl', 'rb'))          # driver HB results (unchanged QPD2018D / QPD2060D stages)
R = pickle.load(open('hb_cache4.pkl', 'rb')) if os.path.exists('hb_cache4.pkl') else {}
for f in ([] if R else freqs):
    rq, _, s11q, _, r6, s116 = R0[f]
    rp = hb_stage(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], f, np.arange(-10, 36.01, 0.5))
    s11p = abs(stage_S(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], np.array([f]))[0, 0, 0])
    R[f] = (rq, rp, s11q, s11p, r6, s116)
    print('f %.3f  QPD2018D max %.2f | QPD2060D max %.2f dBm | QPD1022 max %.2f dBm, max PAE %.1f%%, vdmax %.1f V' % (f / 1e9, max(q['Pout'] for q in rq), max(q['Pout'] for q in r6),
          max(q['Pout'] for q in rp), max(q['PAE'] for q in rp), max(q['vdmax'] for q in rp)), flush=True)

def path(f, pin):
    rq, rp, s11q, s11p, r6, s116 = R[f]
    a, b, c, d = curve(rq); A, B, Cc, D = curve(rp); a6, b6, c6, d6 = curve(r6)
    mq, mp, m6 = [-10 * np.log10(1 - s**2) for s in (s11q, s11p, s116)]
    st = lambda p, x, y, cc, dd: (np.interp(p, x, y), np.interp(p, x, cc), np.interp(p, x, np.unwrap(np.radians(dd))))
    p1, c1, h1 = st(pin - PAD, a, b, c, d)
    p2, c2, h2 = st(p1 - mq, a, b, c, d)
    p25, c25, h25 = st(p2 - m6, a6, b6, c6, d6)
    p3, c3, h3 = st(p25 - mp, A, B, Cc, D)
    return p1, p25, p3, c1 + c2, c25, c3, np.degrees(h1 + h2 + h25 + h3), p25 - mp

rows, curves = [], {}
pin = np.arange(-30, 6.01, 0.25)
for f in freqs:
    # v4.1: the 1:4 Wilkinson is stripline on L4 (layout_l4): 52.673 mm per branch, 2 x 5.08 mm of 70.7 ohm, rest 50 ohm
    import stripline as SL
    a50, a70 = np.real(SL.gamma(50, f)), np.real(SL.gamma(70.71, f))
    wil = -10 * np.log10(4) - 8.686 * (a50 * (52.673 - 10.16) + a70 * 10.16) * 1e-3
    p1, p2, p3, c1, c2, c3, ph, ppa = path(f, pin)
    pant = p3 + wil - VIA
    pdc = c1 + c2 + c3
    pae_path = 100 * (4 * 10**(pant / 10) - 10**(pin / 10)) / 1000 / pdc
    g = p3 - pin
    k0 = np.argmin(abs(pin - 0.0))
    pa_pin = ppa[k0]
    gpa = np.array(curve(R[f][1])[1]) - np.array(curve(R[f][1])[0])
    comp = gpa[0] - np.interp(pa_pin, curve(R[f][1])[0], gpa)
    pae_pa = 100 * (10**(p3[k0] / 10) - 10**(pa_pin / 10)) / 1000 / c3[k0]
    rows.append(dict(f=f / 1e9, P_d1=p1[k0], P_d3=p2[k0], P_pa_in=pa_pin, P_pa=p3[k0], comp=comp, wilk=wil, P_ant=pant[k0],
                     P_path=pant[k0] + 6.02, PAE_pa=pae_pa, Pdc_drv=c1[k0] + c2[k0], Pdc_d12=c1[k0], Pdc_d3=c2[k0], Pdc_pa=c3[k0], Pdc_path=pdc[k0], PAE_path=pae_path[k0],
                     AMPM=ph[k0] - ph[0]))
    curves[f] = dict(pin=pin.tolist(), pout=p3.tolist(), ph=ph.tolist(), pdc=pdc.tolist(), pant=pant.tolist())
for r in rows:
    print('f=%.3f D1 %.2f | D3 %.2f | PA in %.2f | PA out %.2f (comp %.1f) | wilk %.2f | ant %.2f | path %.2f | PAE_PA %.1f | path PAE %.1f | Pdc drv %.2f PA %.2f W'
          % (r['f'], r['P_d1'], r['P_d3'], r['P_pa_in'], r['P_pa'], r['comp'], r['wilk'], r['P_ant'], r['P_path'], r['PAE_pa'], r['PAE_path'], r['Pdc_drv'], r['Pdc_pa']))

pickle.dump(R, open('hb_cache4.pkl', 'wb'))
# PA-alone summary (QPD1022 stage) and stability
summ = []
for f in freqs:
    A, B, Cc, D = curve(R[f][1]); g = B - A; k1 = np.where(g <= g[0] - 1)[0][0]; k3 = np.where(g <= g[0] - 3)[0][0]
    pae = 100 * (10**(B / 10) - 10**(A / 10)) / 1000 / Cc
    summ.append(dict(f=f / 1e9, Gss=g[0], P1=B[k1], P3=B[k3], PAE3=pae[k3], PAEmax=pae[:k3 + 1].max(), AMPM3=D[k3] - D[0]))
    print('PA QPD1022 f=%.3f Gss %.1f P1dB %.2f P3dB %.2f PAE@P3dB %.1f' % (f / 1e9, g[0], B[k1], B[k3], pae[k3]))
fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 400)
muP = stab(stage_S(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], fss))[1]
muQ = stab(stage_S(QD, dq['Vq'], dq['Vd'], dq['x'], dq['y'], fss))[1]
mu6 = stab(stage_S(Q6, d3['Vq'], d3['Vd'], d3['x'], d3['y'], fss))[1]
print('mu min QPD2060D (f>=0.1GHz) %.4f' % mu6[fss >= 1e8].min())
print('mu min PA %.4f (f>=0.1GHz %.4f), driver %.4f (f>=0.1GHz %.4f)' % (muP.min(), muP[fss >= 1e8].min(), muQ.min(), muQ[fss >= 1e8].min()))

json.dump(dict(rows=rows, pa=summ, curves={('%.3f' % (f / 1e9)): curves[f] for f in freqs},
               pad=PAD, mu=dict(pa=float(muP[fss >= 1e8].min()), drv=float(muQ[fss >= 1e8].min()), d3=float(mu6[fss >= 1e8].min()))), open('chain4.json', 'w'), indent=1)

# figures
cols = plt.cm.viridis(np.linspace(0, .9, len(freqs)))
fig, ax = plt.subplots(1, 3, figsize=(13, 3.7))
for c, f in zip(cols, freqs):
    A, B, Cc, D = curve(R[f][1]); pae = 100 * (10**(B / 10) - 10**(A / 10)) / 1000 / Cc
    ax[0].plot(A, B, color=c, label='%.3f GHz' % (f / 1e9)); ax[0].plot(A, B - A, color=c, ls='--')
    ax[1].plot(B, pae, color=c); ax[2].plot(B, D - D[0], color=c)
ax[0].set_xlabel('QPD1022 input (dBm)'); ax[0].set_ylabel('Pout (dBm) solid / gain (dB) dashed'); ax[0].legend(fontsize=6); ax[0].set_xlim(0, 30)
ax[1].set_xlabel('Pout (dBm)'); ax[1].set_ylabel('PAE (%)'); ax[1].set_xlim(20, 39)
ax[2].set_xlabel('Pout (dBm)'); ax[2].set_ylabel('AM-PM (deg)'); ax[2].set_xlim(20, 39)
for a in ax: a.grid(alpha=.3)
fig.suptitle('QPD1022 PA stage (3x3 QFN, 20 V, IDQ 50 mA, SMT on RO4350B) — HB with datasheet-calibrated model', fontsize=9)
fig.tight_layout(); fig.savefig('fig3_pa.png', dpi=160)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
fq = [r['f'] for r in rows]
ax[0].plot(fq, [r['P_ant'] for r in rows], 'o-', label='per antenna'); ax[0].plot(fq, [r['P_path'] for r in rows], 's-', label='per TX path')
ax[0].axhline(27, ls='--', color='C0', lw=.8); ax[0].axhline(33, ls='--', color='C1', lw=.8)
ax[0].set_xlabel('Frequency (GHz)'); ax[0].set_ylabel('Output at 0 dBm TRX input (dBm)'); ax[0].legend(fontsize=7); ax[0].grid(alpha=.3)
ax[1].plot(fq, [r['PAE_pa'] for r in rows], 'o-', label='QPD1022 stage PAE'); ax[1].plot(fq, [r['PAE_path'] for r in rows], 's-', label='TX path PAE (drivers + divider + via)')
ax[1].set_xlabel('Frequency (GHz)'); ax[1].set_ylabel('%'); ax[1].set_ylim(0, 60); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3)
fig.tight_layout(); fig.savefig('fig3_chain.png', dpi=160)

fig, ax = plt.subplots(figsize=(5.5, 3.4))
ax.semilogx(fss / 1e9, muP, label='QPD1022 stage'); ax.semilogx(fss / 1e9, muQ, label='QPD2018D stage'); ax.semilogx(fss / 1e9, mu6, label='QPD2060D stage'); ax.axhline(1, color='r', lw=.8)
ax.set_ylim(0, 5); ax.set_xlabel('Frequency (GHz)'); ax.set_ylabel('μ'); ax.grid(alpha=.3, which='both'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig3_stability.png', dpi=160)
