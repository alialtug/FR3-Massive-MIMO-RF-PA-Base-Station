import json, numpy as np, calib_qpd1022 as C
x=np.array(json.load(open('qpd1022_fit_uncoupled.json'))['x'])
x[C.NAMES.index('Ls')]=15e-12
best=C.cost(x/C.SC); print('start',best,flush=True)
for sc in [0.25,0.12,0.06,0.03,0.015]:
    for it in range(6):
        imp=False
        for i,k in enumerate(C.NAMES):
            for fct in (1-sc,1+sc):
                y=x.copy(); y[i]*=fct; c=C.cost(y/C.SC)
                if c<best: best,x,imp=c,y,True
        print(sc,it,round(best,2),flush=True)
        json.dump(dict(x=list(x),cost=best,names=C.NAMES),open('qfit_coord2.json','w'))
        if not imp: break
C.cost(x/C.SC,True)
