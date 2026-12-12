import json, numpy as np, calib_qpd1022 as C
from gan_hb import HB, dBm
x=np.array(json.load(open('qpd1022_fit.json'))['x']); dev=C.make(x); f=7.76e9; out={}
for Vd in [20,24,28,32]:
    Vq=C.vq_for(dev,Vd,0.05); S=dev.sparams(np.array([f]),Vq,Vd)[0]; best=[]
    for R in np.arange(3,26,1.5):
        for X in np.arange(-12,14,1.5):
            ZL=complex(R,X); GL=(ZL-50)/(ZL+50); Gin=S[0,0]+S[0,1]*S[1,0]*GL/(1-S[1,1]*GL)
            Zs=np.conj(50*(1+Gin)/(1-Gin)); Zs=complex(max(Zs.real,0.5),Zs.imag)
            hb=HB(dev,f,lambda ff:Zs if abs(ff-f)<1 else 50.0,lambda ff:ZL if round(ff/f)==1 else (0.5 if round(ff/f)==2 else 50.0),Vq,Vd)
            pin=np.arange(4,34.01,1.0)
            try: res=hb.sweep(pin)
            except Exception: continue
            if not all(r['ok'] for r in res): continue
            po=np.array([dBm(r['Pout']) for r in res]); g=po-pin; pae=np.array([100*(r['Pout']-r['Pin'])/r['Pdc'] for r in res])
            k3=np.where(g<=g[0]-3)[0]
            if not len(k3) or po.max()<36.5: continue
            k3=k3[0]; best.append((np.interp(36.5,po[:k3+1],pae[:k3+1]),po[k3]))
    b=max(best); out[Vd]=b; print(Vd,np.round(b,1),flush=True)
json.dump({str(k):list(v) for k,v in out.items()},open('vd_sweep.json','w'))
