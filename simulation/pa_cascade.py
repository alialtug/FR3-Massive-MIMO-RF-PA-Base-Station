"""HB of each stage with its real networks at 7 frequencies; cascade DS -> FS (interstage via 50-ohm reference,
mismatch loss from FS S11 included); driver MMIC = 2x DS-type stage; writes pa_results.json and figures."""
import numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from gan_hb import HEMT, stab
from stage3 import *

dF = json.load(open('design3_final.json')); dD = json.load(open('design3_driver.json'))
FS, DS = HEMT(4, 40), HEMT(4, 15)
freqs = np.linspace(7.125e9, 8.4e9, 6)
pinsF = np.arange(-30, 30.01, 0.5); pinsD = np.arange(-40, 24.01, 0.5)

res = {}
for f in freqs:
    rF = hb_stage(FS, dF['Vq'], 28, dF['x'], dF['y'], f, pinsF)
    rD = hb_stage(DS, dD['Vq'], 28, dD['x'], dD['y'], f, pinsD)
    S11F = stage_S(FS, dF['Vq'], 28, dF['x'], dF['y'], np.array([f]))[0, 0, 0]
    res[f] = (rF, rD, abs(S11F))
    print('f=%.3f  FS: Psat3dB-ish max Pout %.2f, max PAE %.1f | DS: max Pout %.2f' % (f / 1e9, max(r['Pout'] for r in rF), max(r['PAE'] for r in rF), max(r['Pout'] for r in rD)), flush=True)

def curve(r):
    return (np.array([q['Pin'] for q in r]), np.array([q['Pout'] for q in r]), np.array([q['Pdc'] for q in r]),
            np.array([q['ph'] for q in r]), np.array([q['ok'] for q in r]))

def cascade(f, pin_pa):
    rF, rD, s11 = res[f]
    a, b, c, d, okD = curve(rD); A, B, C, Dp, okF = curve(rF)
    ml = -10 * np.log10(1 - s11**2)
    p_d = np.interp(pin_pa, a, b); pdc_d = np.interp(pin_pa, a, c); ph_d = np.interp(pin_pa, a, np.unwrap(np.radians(d)))
    p_fin = p_d - ml
    p_o = np.interp(p_fin, A, B); pdc_f = np.interp(p_fin, A, C); ph_f = np.interp(p_fin, A, np.unwrap(np.radians(Dp)))
    pdc = pdc_d + pdc_f
    pae = 100 * (10**(p_o / 10) - 10**(pin_pa / 10)) / 1000 / pdc
    return p_o, pae, pdc, np.degrees(ph_d + ph_f), p_d, pdc_d, pdc_f

pin = np.arange(-25, 16.01, 0.25)
summary = []
curves = {}
for f in freqs:
    po, pae, pdc, ph, pd_, pdcd, pdcf = cascade(f, pin)
    g = po - pin; g0 = g[0]
    k1 = np.where(g <= g0 - 1)[0][0]; k3 = np.where(g <= g0 - 3)[0]; k3 = k3[0] if len(k3) else len(g) - 1
    kpk = np.argmax(pae)
    summary.append(dict(f=f / 1e9, Gss=g0, P1dB=po[k1], P3dB=po[k3], PAE3dB=pae[k3], Pin3dB=pin[k3], PAEmax=pae[kpk], Pdc3dB=pdc[k3],
                        AMPM3dB=ph[k3] - ph[0], Pdc_drv3dB=pdcd[k3], Pdc_fin3dB=pdcf[k3]))
    curves[f] = (po, pae, ph, g, pdc)
    print('f=%.3f Gss=%.1f P1dB=%.2f P3dB=%.2f PAE@P3dB=%.1f Pin@P3dB=%.2f PAEmax=%.1f AMPM=%.1f deg  Pdc=%.2f W' %
          (f / 1e9, g0, po[k1], po[k3], pae[k3], pin[k3], pae[kpk], ph[k3] - ph[0], pdc[k3]))

# ---------------- stability of each stage (mu) ----------------
fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 400)
muF = stab(stage_S(FS, dF['Vq'], 28, dF['x'], dF['y'], fss))[1]
muD = stab(stage_S(DS, dD['Vq'], 28, dD['x'], dD['y'], fss))[1]
fsb = np.linspace(5e9, 11e9, 121)
SF = stage_S(FS, dF['Vq'], 28, dF['x'], dF['y'], fsb); SD = stage_S(DS, dD['Vq'], 28, dD['x'], dD['y'], fsb)

# ---------------- driver MMIC: 2 x DS-type stages, 0 dBm input ----------------
drv = []
for f in freqs:
    rF, rD, s11 = res[f]
    a, b, c, d, _ = curve(rD)
    S11D = abs(stage_S(DS, dD['Vq'], 28, dD['x'], dD['y'], np.array([f]))[0, 0, 0])
    ml = -10 * np.log10(1 - S11D**2)
    p1 = np.interp(0.0, a, b); pdc1 = np.interp(0.0, a, c)
    gd = b - a; k1 = np.where(gd <= gd[0] - 1)[0][0]
    drv.append((f / 1e9, p1, pdc1, b[k1], S11D))
    print('driver MMIC (1 stage) f=%.3f  Pout(0 dBm in)=%.2f dBm  Pdc=%.3f W  OP1dB=%.2f' % (f / 1e9, p1, pdc1, b[k1]))

json.dump(dict(summary=summary, drv=drv), open('pa_stage_summary.json', 'w'), indent=1)

# ---------------- figures ----------------
cols = plt.cm.viridis(np.linspace(0, 0.9, len(freqs)))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for c, f in zip(cols, freqs):
    po, pae, ph, g, _ = curves[f]
    ax[0].plot(pin, po, color=c, label='%.3f GHz' % (f / 1e9)); ax[0].plot(pin, g, color=c, ls='--')
    ax[1].plot(po, pae, color=c)
ax[0].set_xlim(-15, 16); ax[0].set_xlabel('PA input power (dBm)'); ax[0].set_ylabel('Pout (dBm) — solid,  Gain (dB) — dashed'); ax[0].grid(alpha=.3); ax[0].legend(fontsize=7)
ax[1].set_xlabel('Pout (dBm)'); ax[1].set_ylabel('PAE (%) — 2-stage PA MMIC'); ax[1].grid(alpha=.3); ax[1].set_xlim(10, 31)
fig.suptitle('Two-stage GaN PA MMIC: harmonic-balance results with real (lossy) matching networks', fontsize=9)
fig.tight_layout(); fig.savefig('fig_pa_pout_pae.png', dpi=160)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
for c, f in zip(cols, freqs):
    po, pae, ph, g, _ = curves[f]
    ax[0].plot(po, g - g[0], color=c, label='%.3f GHz' % (f / 1e9)); ax[1].plot(po, ph - ph[0], color=c)
ax[0].set_xlabel('Pout (dBm)'); ax[0].set_ylabel('AM-AM: gain change (dB)'); ax[0].set_xlim(10, 31); ax[0].grid(alpha=.3); ax[0].legend(fontsize=7)
ax[1].set_xlabel('Pout (dBm)'); ax[1].set_ylabel('AM-PM (deg)'); ax[1].set_xlim(10, 31); ax[1].grid(alpha=.3)
fig.tight_layout(); fig.savefig('fig_pa_amam_ampm.png', dpi=160)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].semilogx(fss / 1e9, muF, label='final stage'); ax[0].semilogx(fss / 1e9, muD, label='driver stage')
ax[0].axhline(1, color='r', lw=0.8); ax[0].set_ylim(0, 6); ax[0].set_xlabel('Frequency (GHz)'); ax[0].set_ylabel('μ (Edwards–Sinsky)'); ax[0].grid(alpha=.3, which='both'); ax[0].legend()
db = lambda s: 20 * np.log10(abs(s))
ax[1].plot(fsb / 1e9, db(SF[:, 1, 0]), 'C0', label='FS S21'); ax[1].plot(fsb / 1e9, db(SF[:, 0, 0]), 'C0--', label='FS S11')
ax[1].plot(fsb / 1e9, db(SD[:, 1, 0]), 'C1', label='DS S21'); ax[1].plot(fsb / 1e9, db(SD[:, 0, 0]), 'C1--', label='DS S11')
ax[1].axvspan(7.125, 8.4, color='0.9'); ax[1].set_xlabel('Frequency (GHz)'); ax[1].set_ylabel('dB'); ax[1].grid(alpha=.3); ax[1].legend(fontsize=7); ax[1].set_ylim(-30, 20)
fig.tight_layout(); fig.savefig('fig_stability_sparams.png', dpi=160)

# waveforms at P3dB centre
f = freqs[2]; rF = res[f][0]
A, B, C, Dp, _ = curve(rF)
k = np.argmin(abs(B - summary[2]['P3dB'] + 0.0)); q = rF[k]
t = np.arange(64) / 64 / f * 1e12
fig, ax = plt.subplots(figsize=(5.5, 3.4)); ax2 = ax.twinx()
ax.plot(t, q['vd'], 'C0'); ax2.plot(t, np.array(q['id']) * 1e3, 'C3')
ax.set_xlabel('time (ps)'); ax.set_ylabel('v_DS intrinsic (V)', color='C0'); ax2.set_ylabel('i_DS (mA)', color='C3')
ax.set_title('Final-stage intrinsic waveforms at P3dB, %.2f GHz (peak v_DS %.0f V < BV 95 V)' % (f / 1e9, q['vdmax']), fontsize=8)
fig.tight_layout(); fig.savefig('fig_waveforms.png', dpi=160)

# AM/AM-PM table for linearity sim (centre & edges)
json.dump({('%.3f' % (f / 1e9)): dict(pin=pin.tolist(), pout=curves[f][0].tolist(), ph=curves[f][2].tolist(), pae=curves[f][1].tolist(), pdc=curves[f][4].tolist()) for f in freqs},
          open('pa_amam.json', 'w'))
print('mu_min FS %.3f DS %.3f' % (muF.min(), muD.min()))
print('vdmax FS at P3dB centre', q['vdmax'], 'vgmax', q['vgmax'], 'vgmin', q['vgmin'])
