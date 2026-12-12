import json, numpy as np
from scipy.optimize import minimize
import calib_tgf2933 as C
d=json.load(open('tgf2933_fit.json')); x0=np.array(d['x'])/C.SC
best=[d['cost']]
def cb(xk):
    c=C.cost(xk)
    if c<best[0]:
        best[0]=c; json.dump(dict(x=list(xk*C.SC),cost=c,names=C.NAMES),open('tgf2933_fit.json','w')); print('cost',round(c,2),flush=True)
minimize(C.cost,x0*1.02,method='Nelder-Mead',callback=cb,options=dict(maxiter=300,adaptive=True))
