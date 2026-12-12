import json, numpy as np
from scipy.optimize import differential_evolution
from stage3 import *
d = json.load(open('design3_driver.json')); x = d['x']; dev = HEMT(4, 15); Vq = d['Vq']
fb7 = np.linspace(7.125e9, 8.4e9, 7); tgt = np.linspace(12.6, 14.2, 7)
fss = np.logspace(np.log10(0.05e9), np.log10(40e9), 90)
def cost(y):
    S = stage_S(dev, Vq, 28, x, y, fss); mu = stab(S)[1]
    pen = np.sum(np.maximum(1.02 - mu, 0)) * 60
    Sb = stage_S(dev, Vq, 28, x, y, fb7); g = 20*np.log10(abs(Sb[:, 1, 0])); s11 = 20*np.log10(abs(Sb[:, 0, 0]))
    return pen + np.sum((g - tgt)**2) + 0.3*np.sum(np.maximum(s11 + 8, 0))
bnd = [(0.3, 6), (0.1, 4), (0.02, 1.5), (0, 12), (5, 300), (0.05, 3), (50, 1000)]
r = differential_evolution(cost, bnd, seed=7, maxiter=200, popsize=15, tol=0, atol=0, polish=False, init='sobol')
y = r.x
S = stage_S(dev, Vq, 28, x, y, FSS); mu = stab(S)[1]; Sb = stage_S(dev, Vq, 28, x, y, fb7)
print('y', np.round(y, 3), 'mu_min', mu.min()); print('G', np.round(20*np.log10(abs(Sb[:, 1, 0])), 2), 'S11', np.round(20*np.log10(abs(Sb[:, 0, 0])), 1))
d['y_flat'] = d['y']; d['y'] = list(y); d['mu_min'] = float(mu.min())
json.dump(d, open('design3_driver.json', 'w'), indent=1)
