import numpy as np, sys
from gan_hb import HEMT, HB, dBm, stab

def zin_conj(dev, f, Vq, Vdd, Zl):
    S = dev.sparams(np.array([f]), Vq, Vdd)[0]
    GL = (Zl - 50) / (Zl + 50)
    Gin = S[0, 0] + S[0, 1] * S[1, 0] * GL / (1 - S[1, 1] * GL)
    Zin = 50 * (1 + Gin) / (1 - Gin)
    return np.conj(Zin)

def run_point(dev, f0, Zl_f, Vq, Vdd, pins, Z2=1e-3+0j, Zs=None):
    if Zs is None:
        Zs = zin_conj(dev, f0, Vq, Vdd, Zl_f)
        Zs = complex(max(Zs.real, 1.0), Zs.imag)
    Zsf = lambda f: Zs if abs(f - f0) < 1 else 50.0
    def Zlf(f):
        k = round(f / f0)
        return Zl_f if k == 1 else (Z2 if k == 2 else 1e-3)
    hb = HB(dev, f0, Zsf, Zlf, Vq, Vdd)
    return hb.sweep(pins), Zs

def summarize(res, pins):
    po = np.array([dBm(r['Pout']) for r in res])
    pae = np.array([(r['Pout'] - r['Pin']) / r['Pdc'] for r in res]) * 100
    g = po - pins
    gss = g[0]
    i3 = np.where(g <= gss - 3)[0]
    k = i3[0] if len(i3) else len(g) - 1
    kmax = np.argmax(pae[:k + 1])
    vdmax = max(r['vd'].max() for r in res[:k + 1])
    return dict(P3dB=po[k], PAE3dB=pae[k], PAEmax=pae[kmax], Pmax=po[kmax], Gss=gss, vdmax=vdmax)

if __name__ == '__main__':
    f0 = 7.76e9
    pins = np.arange(-20, 26, 1.0)
    for Vdd, nf, wf in [(20, 4, 60), (24, 4, 50), (28, 4, 40), (28, 4, 50)]:
        dev = HEMT(nf, wf)
        Vq = -2.95
        best = None
        for R in np.arange(40, 260, 15):
            for X in np.arange(-20, 200, 15):
                Zl = complex(R, X)
                try:
                    res, Zs = run_point(dev, f0, Zl, Vq, Vdd, pins)
                except Exception as e:
                    continue
                if not all(r['ok'] for r in res):
                    continue
                s = summarize(res, pins)
                if s['P3dB'] < 28.5: continue
                if best is None or s['PAE3dB'] > best[1]['PAE3dB']:
                    best = (Zl, s, Zs)
        print(Vdd, nf, wf, best)
        sys.stdout.flush()
