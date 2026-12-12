"""Real-part lineup per TX path: TRX 0 dBm -> QPD2018D (D1) -> QPD2018D (D2) -> TGF2933 (PA, 20 V) -> 1:4 Wilkinson (RO4350B)
-> 4 antennas. HB of every stage with its real PCB networks at 6 frequencies; cascade with mismatch."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pcb_stage import *
import calib_qpd2018d as Q, calib_tgf2933 as C
from wilkinson import wilkinson_S

dq = json.load(open('pcb_driver.json')); dp = json.load(open('pcb_pa.json'))
QD = Q.make(json.load(open('qpd2018d_fit.json'))['x']); TG = C.make(np.array(json.load(open('tgf2933_fit.json'))['x']))
freqs = np.linspace(7.125e9, 8.4e9, 6)
VIA = 0.16          # dB, probe-fed via into each stacked patch

def curve(r):
    return [np.array([q[k] for q in r]) for k in ('Pin', 'Pout', 'Pdc', 'ph')]

R = {}
for f in freqs:
    rq = hb_stage(QD, dq['Vq'], dq['Vd'], dq['x'], dq['y'], f, np.arange(-40, 26.01, 0.5))
    rp = hb_stage(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], f, np.arange(-10, 38.01, 0.5))
    s11q = abs(stage_S(QD, dq['Vq'], dq['Vd'], dq['x'], dq['y'], np.array([f]))[0, 0, 0])
    s11p = abs(stage_S(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], np.array([f]))[0, 0, 0])
    R[f] = (rq, rp, s11q, s11p)
    print('f %.3f  QPD max %.2f dBm | TGF max %.2f dBm, max PAE %.1f%%, vdmax %.1f V' % (f / 1e9, max(q['Pout'] for q in rq),
          max(q['Pout'] for q in rp), max(q['PAE'] for q in rp), max(q['vdmax'] for q in rp)), flush=True)

def path(f, pin):
    rq, rp, s11q, s11p = R[f]
    a, b, c, d = curve(rq); A, B, Cc, D = curve(rp)
    mq, mp = -10 * np.log10(1 - s11q**2), -10 * np.log10(1 - s11p**2)
    p1 = np.interp(pin, a, b); c1 = np.interp(pin, a, c); h1 = np.interp(pin, a, np.unwrap(np.radians(d)))
    p2 = np.interp(p1 - mq, a, b); c2 = np.interp(p1 - mq, a, c); h2 = np.interp(p1 - mq, a, np.unwrap(np.radians(d)))
    p3 = np.interp(p2 - mp, A, B); c3 = np.interp(p2 - mp, A, Cc); h3 = np.interp(p2 - mp, A, np.unwrap(np.radians(D)))
    return p1, p2, p3, c1, c2, c3, np.degrees(h1 + h2 + h3), p2 - mp

rows, curves = [], {}
pin = np.arange(-30, 6.01, 0.25)
for f in freqs:
    wil = 20 * np.log10(abs(wilkinson_S(f)[1, 0]))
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
    rows.append(dict(f=f / 1e9, P_d1=p1[k0], P_d2=p2[k0], P_pa_in=pa_pin, P_pa=p3[k0], comp=comp, wilk=wil, P_ant=pant[k0],
                     P_path=pant[k0] + 6.02, PAE_pa=pae_pa, Pdc_drv=c1[k0] + c2[k0], Pdc_pa=c3[k0], Pdc_path=pdc[k0], PAE_path=pae_path[k0],
                     AMPM=ph[k0] - ph[0]))
    curves[f] = dict(pin=pin.tolist(), pout=p3.tolist(), ph=ph.tolist(), pdc=pdc.tolist(), pant=pant.tolist())
for r in rows:
    print('f=%.3f D1 %.2f | D2 %.2f | PA in %.2f | PA out %.2f (comp %.1f) | wilk %.2f | ant %.2f | path %.2f | PAE_PA %.1f | path PAE %.1f | Pdc drv %.2f PA %.2f W'
          % (r['f'], r['P_d1'], r['P_d2'], r['P_pa_in'], r['P_pa'], r['comp'], r['wilk'], r['P_ant'], r['P_path'], r['PAE_pa'], r['PAE_path'], r['Pdc_drv'], r['Pdc_pa']))

# PA-alone summary (TGF2933 stage) and stability
summ = []
for f in freqs:
    A, B, Cc, D = curve(R[f][1]); g = B - A; k1 = np.where(g <= g[0] - 1)[0][0]; k3 = np.where(g <= g[0] - 3)[0][0]
    pae = 100 * (10**(B / 10) - 10**(A / 10)) / 1000 / Cc
    summ.append(dict(f=f / 1e9, Gss=g[0], P1=B[k1], P3=B[k3], PAE3=pae[k3], PAEmax=pae[:k3 + 1].max(), AMPM3=D[k3] - D[0]))
    print('PA TGF2933 f=%.3f Gss %.1f P1dB %.2f P3dB %.2f PAE@P3dB %.1f' % (f / 1e9, g[0], B[k1], B[k3], pae[k3]))
fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 400)
muP = stab(stage_S(TG, dp['Vq'], dp['Vd'], dp['x'], dp['y'], fss))[1]
muQ = stab(stage_S(QD, dq['Vq'], dq['Vd'], dq['x'], dq['y'], fss))[1]
print('mu min PA %.4f (f>=0.1GHz %.4f), driver %.4f (f>=0.1GHz %.4f)' % (muP.min(), muP[fss >= 1e8].min(), muQ.min(), muQ[fss >= 1e8].min()))

json.dump(dict(rows=rows, pa=summ, curves={('%.3f' % (f / 1e9)): curves[f] for f in freqs},
               mu=dict(pa=float(muP[fss >= 1e8].min()), drv=float(muQ[fss >= 1e8].min()))), open('chain2.json', 'w'), indent=1)

# figures
cols = plt.cm.viridis(np.linspace(0, .9, len(freqs)))
fig, ax = plt.subplots(1, 3, figsize=(13, 3.7))
for c, f in zip(cols, freqs):
    A, B, Cc, D = curve(R[f][1]); pae = 100 * (10**(B / 10) - 10**(A / 10)) / 1000 / Cc
    ax[0].plot(A, B, color=c, label='%.3f GHz' % (f / 1e9)); ax[0].plot(A, B - A, color=c, ls='--')
    ax[1].plot(B, pae, color=c); ax[2].plot(B, D - D[0], color=c)
ax[0].set_xlabel('TGF2933 input (dBm)'); ax[0].set_ylabel('Pout (dBm) solid / gain (dB) dashed'); ax[0].legend(fontsize=6); ax[0].set_xlim(0, 30)
ax[1].set_xlabel('Pout (dBm)'); ax[1].set_ylabel('PAE (%)'); ax[1].set_xlim(20, 39)
ax[2].set_xlabel('Pout (dBm)'); ax[2].set_ylabel('AM-PM (deg)'); ax[2].set_xlim(20, 39)
for a in ax: a.grid(alpha=.3)
fig.suptitle('TGF2933 PA stage (20 V, IDQ 80 mA, chip-and-wire on RO4350B) — HB with datasheet-calibrated model', fontsize=9)
fig.tight_layout(); fig.savefig('fig2_pa.png', dpi=160)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
fq = [r['f'] for r in rows]
ax[0].plot(fq, [r['P_ant'] for r in rows], 'o-', label='per antenna'); ax[0].plot(fq, [r['P_path'] for r in rows], 's-', label='per TX path')
ax[0].axhline(27, ls='--', color='C0', lw=.8); ax[0].axhline(33, ls='--', color='C1', lw=.8)
ax[0].set_xlabel('Frequency (GHz)'); ax[0].set_ylabel('Output at 0 dBm TRX input (dBm)'); ax[0].legend(fontsize=7); ax[0].grid(alpha=.3)
ax[1].plot(fq, [r['PAE_pa'] for r in rows], 'o-', label='TGF2933 stage PAE'); ax[1].plot(fq, [r['PAE_path'] for r in rows], 's-', label='TX path PAE (drivers + divider + via)')
ax[1].set_xlabel('Frequency (GHz)'); ax[1].set_ylabel('%'); ax[1].set_ylim(0, 60); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3)
fig.tight_layout(); fig.savefig('fig2_chain.png', dpi=160)

fig, ax = plt.subplots(figsize=(5.5, 3.4))
ax.semilogx(fss / 1e9, muP, label='TGF2933 stage'); ax.semilogx(fss / 1e9, muQ, label='QPD2018D stage'); ax.axhline(1, color='r', lw=.8)
ax.set_ylim(0, 5); ax.set_xlabel('Frequency (GHz)'); ax.set_ylabel('μ'); ax.grid(alpha=.3, which='both'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig2_stability.png', dpi=160)
