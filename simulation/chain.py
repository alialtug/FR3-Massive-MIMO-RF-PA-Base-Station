"""End-to-end TX path lineup at 0 dBm TRX input: driver MMIC -> 1:4 Wilkinson (RO4350B) -> 4x PA MMIC -> package/via -> antenna."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from wilkinson import wilkinson_S

am = json.load(open('pa_amam.json')); st = json.load(open('pa_stage_summary.json'))
POST_PA = 0.35      # dB: QFN transition 0.15 + 2 mm microstrip 0.04 + through-stack via/probe feed 0.16
rows = []
for (fk, d), drv in zip(am.items(), st['drv']):
    f = float(fk) * 1e9
    S = wilkinson_S(f)
    wil = 20 * np.log10(abs(S[1, 0]))
    p_drv, pdc_drv = drv[1], drv[2]
    p_pa_in = p_drv + wil
    pin = np.array(d['pin']); pout = np.array(d['pout']); pdc = np.array(d['pdc']); ph = np.array(d['ph'])
    p_pa = np.interp(p_pa_in, pin, pout); pdc_pa = np.interp(p_pa_in, pin, pdc)
    g = pout - pin; comp = g[0] - np.interp(p_pa_in, pin, g)
    p_ant = p_pa - POST_PA
    pdc_path = 4 * pdc_pa + pdc_drv
    eff = 4 * 10**(p_ant / 10) / 1000 / pdc_path
    pae_path = (4 * 10**(p_ant / 10) - 1.0) / 1000 / pdc_path
    pae_pa = (10**(p_pa / 10) - 10**(p_pa_in / 10)) / 1000 / pdc_pa
    rows.append(dict(f=float(fk), P_drv=p_drv, wilk_dB=wil, P_pa_in=p_pa_in, P_pa_out=p_pa, comp=comp, P_ant=p_ant,
                     P_path=p_ant + 10 * np.log10(4), Pdc_pa=pdc_pa, Pdc_drv=pdc_drv, Pdc_path=pdc_path, PAE_pa=100 * pae_pa,
                     DE_path=100 * eff, PAE_path=100 * pae_path))
for r in rows:
    print('f=%.3f drv %.2f | wilk %.2f | PA in %.2f | PA out %.2f (comp %.1f dB) | ant %.2f dBm | path %.2f dBm | PAE_PA %.1f%% | path PAE %.1f%%  Pdc_path %.2f W'
          % (r['f'], r['P_drv'], r['wilk_dB'], r['P_pa_in'], r['P_pa_out'], r['comp'], r['P_ant'], r['P_path'], r['PAE_pa'], r['PAE_path'], r['Pdc_path']))

res = dict(rows=rows, Pout_sat_min=min(r['P_pa_out'] for r in rows), Pdc_sat_max=max(r['Pdc_pa'] for r in rows),
           Pdc_drv=max(r['Pdc_drv'] for r in rows), post_pa_loss_dB=POST_PA, Pin_pa_dBm=max(r['P_pa_in'] for r in rows))
json.dump(res, open('pa_results.json', 'w'), indent=1)

f = [r['f'] for r in rows]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(f, [r['P_ant'] for r in rows], 'o-', label='per antenna (after package/via)')
ax[0].plot(f, [r['P_path'] for r in rows], 's-', label='per TX path (4 antennas)')
ax[0].axhline(27, color='C0', ls='--', lw=0.8); ax[0].axhline(33, color='C1', ls='--', lw=0.8)
ax[0].text(7.13, 27.2, 'spec 27 dBm', fontsize=7, color='C0'); ax[0].text(7.13, 33.2, 'spec 33 dBm', fontsize=7, color='C1')
ax[0].set_xlabel('Frequency (GHz)'); ax[0].set_ylabel('Saturated output (dBm) @ 0 dBm TRX input'); ax[0].grid(alpha=.3); ax[0].legend(fontsize=7)
ax[1].plot(f, [r['PAE_pa'] for r in rows], 'o-', label='PA MMIC PAE')
ax[1].plot(f, [r['PAE_path'] for r in rows], 's-', label='whole TX path PAE (incl. driver, divider, losses)')
ax[1].set_xlabel('Frequency (GHz)'); ax[1].set_ylabel('%'); ax[1].set_ylim(0, 55); ax[1].grid(alpha=.3); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig_chain.png', dpi=160)
