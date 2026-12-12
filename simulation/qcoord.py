import json, numpy as np, calib_qpd1022 as C, sys
x=np.array(json.load(open('q_start_d.json'))['x']); best=C.cost(x/C.SC)
for sc in [0.08,0.04,0.02]:
    for it in range(3):
        imp=False
        for i,k in enumerate(C.NAMES):
            for fct in (1-sc,1+sc):
                y=x.copy(); y[i]*=fct; c=C.cost(y/C.SC)
                if c<best: best,x,imp=c,y,True
        print(sc,it,round(best,2),flush=True)
        json.dump(dict(x=list(x),cost=best,names=C.NAMES),open('qfit_coord.json','w'))
        if not imp: break
C.cost(x/C.SC,True)
