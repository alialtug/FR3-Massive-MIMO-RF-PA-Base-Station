"""Passive gain-slope equaliser (shunt R-L-C, lossy) placed between driver and Wilkinson; designed so that every PA runs
near 2 dB compression across the band at 0 dBm TRX input."""
import json, numpy as np
from scipy.optimize import minimize
from networks import *
from wilkinson import wilkinson_S
am = json.load(open('pa_amam.json')); st = json.load(open('pa_stage_summary.json'))
need = []
for (fk, d), drv in zip(am.items(), st['drv']):
    f = float(fk) * 1e9
    pin = np.array(d['pin']); g = np.array(d['pout']) - pin
    k2 = np.where(g <= g[0] - 2.0)[0][0]
    avail = drv[1] + 20 * np.log10(abs(wilkinson_S(f)[1, 0]))
    need.append((f, pin[k2], avail, max(avail - pin[k2], 0)))
    print('f=%.3f  Pin@2dB comp %.2f  available %.2f  -> wanted EQ loss %.2f dB' % (f / 1e9, pin[k2], avail, max(avail - pin[k2], 0)))
def eq_T(p, f):
    R, L, C = p
    Z = R + 1j * 2 * np.pi * f * L * 1e-9 + 1 / (1j * 2 * np.pi * f * C * 1e-12)
    return abcd_shunt(1 / Z)
def loss(p, f): return -20 * np.log10(abs(abcd2s(eq_T(p, f))[1, 0]))
def cost(p):
    if min(p) <= 0: return 1e9
    return sum((loss(p, f) - w)**2 for f, _, _, w in need) + sum(max(20*np.log10(abs(abcd2s(eq_T(p,f))[0,0]))+15,0) for f,_,_,_ in need)
best = min((minimize(cost, [R, L, C], method='Nelder-Mead', options=dict(maxiter=4000)) for R in [30, 60, 100] for L in [1, 3, 6] for C in [0.1, 0.3, 1]), key=lambda r: r.fun)
p = best.x
print('EQ: R=%.1f ohm, L=%.2f nH, C=%.3f pF (f_res %.2f GHz)' % (p[0], p[1], p[2], 1 / (2 * np.pi * np.sqrt(p[1] * 1e-9 * p[2] * 1e-12)) / 1e9))
for f, _, _, w in need: print('  f=%.3f EQ loss %.2f (wanted %.2f), S11 %.1f dB' % (f / 1e9, loss(p, f), w, 20*np.log10(abs(abcd2s(eq_T(p,f))[0,0]))))
json.dump(dict(R=p[0], L=p[1], C=p[2], loss={('%.3f' % (f / 1e9)): loss(p, f) for f, *_ in need}), open('eq.json', 'w'), indent=1)

# ---- realisable version: shunt [R + open-circuited lambda/4 stub (resonant at fr)] on RO4350B ----
SUB = RO4350B_10mil
def eq2_T(p, f):
    R, Z0, fr = p
    w = ms_width(Z0, SUB); g, Zc = ms_gamma(w, SUB, f)
    L = ms_elec_len(Z0, 90, SUB, fr)
    Zst = Zc / np.tanh(g * L)
    return abcd_shunt(1 / (R + Zst))
def loss2(p, f): return -20 * np.log10(abs(abcd2s(eq2_T(p, f))[1, 0]))
def s11_2(p, f): return 20 * np.log10(abs(abcd2s(eq2_T(p, f))[0, 0]))
def cost2(p):
    R, Z0, fr = p
    if R < 5 or Z0 < 30 or Z0 > 110 or fr < 5e9 or fr > 7.6e9: return 1e9
    return sum((loss2(p, f) - w)**2 for f, _, _, w in need) + sum(max(s11_2(p, f) + 15, 0) for f, *_ in need)
b2 = min((minimize(cost2, [R, Z, fr], method='Nelder-Mead', options=dict(maxiter=3000)) for R in [40, 80, 150] for Z in [60, 100] for fr in [6.5e9, 7.0e9]), key=lambda r: r.fun)
p2 = b2.x
print('EQ2: R=%.1f ohm, stub Z0=%.1f ohm, lambda/4 @ %.2f GHz -> width %.3f mm, length %.2f mm' % (p2[0], p2[1], p2[2] / 1e9, ms_width(p2[1], SUB) * 1e3, ms_elec_len(p2[1], 90, SUB, p2[2]) * 1e3))
for f, _, _, w in need: print('  f=%.3f EQ2 loss %.2f (wanted %.2f) S11 %.1f' % (f / 1e9, loss2(p2, f), w, s11_2(p2, f)))
json.dump(dict(R=p2[0], Z0=p2[1], fr=p2[2], loss={('%.3f' % (f / 1e9)): loss2(p2, f) for f, *_ in need},
               w_mm=ms_width(p2[1], SUB) * 1e3, l_mm=ms_elec_len(p2[1], 90, SUB, p2[2]) * 1e3), open('eq.json', 'w'), indent=1)
