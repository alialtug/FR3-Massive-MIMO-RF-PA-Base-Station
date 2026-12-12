import numpy as np
from gan_hb import HEMT, stab
from networks import *
f = np.logspace(np.log10(0.05e9), np.log10(40e9), 400)

def stage_S(dev, Vq, Vdd, Rs_, Cs_, Rsh, f=f):
    Sd = dev.sparams(f, Vq, Vdd)
    out = []
    for i, fi in enumerate(f):
        w = 2*np.pi*fi
        Zser = 1/(1/Rs_ + 1j*w*Cs_)                      # R || C in series with gate
        Ysh = 1/(Rsh + 1j*w*2e-9)                         # gate bias: R + choke-ish (shunt, bypassed at RF by L)
        T = abcd_shunt(Ysh) @ abcd_series(Zser) @ s2abcd(Sd[i])
        out.append(abcd2s(T))
    return np.array(out)

if __name__ == '__main__':
    for name, dev, Vq in [('final 4x40', HEMT(4,40), -2.95), ('driver 4x15', HEMT(4,15), -2.95)]:
        best=None
        for R in [10,15,20,25,30,40,50,60,80,100]:
            for C in [0.2e-12,0.3e-12,0.4e-12,0.6e-12,0.8e-12,1.0e-12,1.5e-12]:
                for Rsh in [100,150,200,300,500]:
                    S = stage_S(dev, Vq, 28, R, C, Rsh)
                    K, mu, G = stab(S)
                    i0 = np.argmin(abs(f-7.76e9)); i1=np.argmin(abs(f-7.125e9)); i2=np.argmin(abs(f-8.4e9))
                    if mu.min() > 1.03:
                        g = min(G[i1], G[i2])
                        if best is None or g > best[0]: best=(g, R, C, Rsh, mu.min(), G[i1],G[i0],G[i2])
        print(name, best)
