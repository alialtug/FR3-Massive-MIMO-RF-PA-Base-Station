"""cp_feed.py -- circular-polarisation feed for the dual-probe stacked patch, on RO4350B 0.254 mm (layer L7):
 (A) two-section branch-line 90-degree hybrid (chosen), (B) Wilkinson + lambda/4 delay line (comparison),
 plus a per-probe matching section (series line + open stub). Combines with the FDTD 2-port antenna data
 (S-matrix + boresight far field per port) to give input match, axial ratio, RHCP realized gain."""
import json, numpy as np
from scipy.optimize import differential_evolution
from networks import ms_gamma, ms_width, ms_elec_len, RO4350B_10mil as SUB, abcd_tl, abcd_shunt, abcd2s
F0 = 7.76e9; c0 = 299792458.0; eta0 = 376.730313

def tlY(Z, deg, f):
    g, Zc = ms_gamma(ms_width(Z, SUB), SUB, f); gl = g * ms_elec_len(Z, deg, SUB, F0)
    return np.array([[1 / (Zc * np.tanh(gl)), -1 / (Zc * np.sinh(gl))], [-1 / (Zc * np.sinh(gl)), 1 / (Zc * np.tanh(gl))]])

def nodal(n, elems, ports, Z0=50.0):
    Y = np.zeros((n, n), complex)
    for (i, j, y2) in elems: Y[np.ix_([i, j], [i, j])] += y2
    internal = [k for k in range(n) if k not in ports]
    Ypp = Y[np.ix_(ports, ports)]
    if internal:
        Ypp = Ypp - Y[np.ix_(ports, internal)] @ np.linalg.solve(Y[np.ix_(internal, internal)], Y[np.ix_(internal, ports)])
    I = np.eye(len(ports)); y = Ypp * Z0
    return (I - y) @ np.linalg.inv(I + y)

def hybrid2_S(f, Zs, Z1, Z2):
    """2-section branch line. nodes: top 0-1-2, bottom 3-4-5. ports: 0 in(1), 2 thru(2), 5 coupled(3), 3 isolated(4)."""
    el = [(0, 1, tlY(Zs, 90, f)), (1, 2, tlY(Zs, 90, f)), (3, 4, tlY(Zs, 90, f)), (4, 5, tlY(Zs, 90, f)),
          (0, 3, tlY(Z1, 90, f)), (1, 4, tlY(Z2, 90, f)), (2, 5, tlY(Z1, 90, f))]
    return nodal(6, el, [0, 2, 5, 3])

def hybrid1_S(f, Zs=35.36, Zp=50.0):
    el = [(0, 1, tlY(Zs, 90, f)), (2, 3, tlY(Zs, 90, f)), (0, 2, tlY(Zp, 90, f)), (1, 3, tlY(Zp, 90, f))]
    return nodal(4, el, [0, 1, 3, 2])

def wilk_delay_S(f):
    """Wilkinson (70.7 ohm arms, 100 ohm) then +90 deg (at F0) extra 50-ohm line on output 3: ports 1 in, 2, 3"""
    el = [(0, 1, tlY(70.71, 90, f)), (0, 2, tlY(70.71, 90, f)), (2, 3, tlY(50, 90, f))]
    Y100 = np.array([[1, -1], [-1, 1]]) / 100.0
    el.append((1, 2, Y100))
    return nodal(4, el, [0, 1, 3])

def match_T(x, f):
    """per-probe matching: series line (Z1, th1) then open stub (Zs, ths) at the probe side"""
    Z1, th1, Zs, ths = x
    g, Zc = ms_gamma(ms_width(Z1, SUB), SUB, f); T = abcd_tl(Zc, g * ms_elec_len(Z1, th1, SUB, F0))
    g2, Zc2 = ms_gamma(ms_width(Zs, SUB), SUB, f); Zst = Zc2 / np.tanh(g2 * ms_elec_len(Zs, ths, SUB, F0))
    return T @ abcd_shunt(1 / Zst)

def load_ant(fn):
    d = json.load(open(fn)); c = lambda k: np.array(d[k][0]) + 1j * np.array(d[k][1])
    return dict(f=np.array(d['freqs']), S11=c('S11'), S21=c('S21'), Fx=c('Fx'), Fy=c('Fy'))

def element(ant, feed='hyb2', hyb=(35.4, 100.0, 60.0), mx=None):
    """returns per-frequency: input reflection, RHCP/LHCP realized gain, AR (dB), power lost in isolated load"""
    out = []
    for i, f in enumerate(ant['f']):
        k = 2 * np.pi * f / c0
        SA = np.array([[ant['S11'][i], ant['S21'][i]], [ant['S21'][i], ant['S11'][i]]])
        F1 = np.array([ant['Fx'][i], ant['Fy'][i]]); F2 = np.array([-F1[1], F1[0]])      # 90-deg rotational symmetry
        if mx is not None:                       # add matching section on each probe -> new antenna 2-port seen by feed
            S2 = abcd2s(match_T(mx, f))          # port1 = feed side, port2 = probe side
            # cascade 2-port matching on each antenna port: solve generalized network
            # waves: feed->m: a_f ; m->ant: b_m2 = a_ant ; ant->m: b_ant = a_m2
            M = np.zeros((2, 2), complex); Ft = np.zeros((2, 2), complex)
            for p in range(2):
                ae = np.zeros(2); ae[p] = 1.0
                # unknown a_ant (2): a_ant = S2[1,0]*ae + S2[1,1]*b_ant ; b_ant = SA a_ant
                A = np.eye(2) - S2[1, 1] * SA
                a_ant = np.linalg.solve(A, S2[1, 0] * ae)
                b_ant = SA @ a_ant
                M[:, p] = S2[0, 0] * ae + S2[0, 1] * b_ant
                Ft[:, p] = a_ant
            SA_eff = M; F1e = Ft[0, 0] * F1 + Ft[1, 0] * F2; F2e = Ft[0, 1] * F1 + Ft[1, 1] * F2
        else:
            SA_eff, F1e, F2e = SA, F1, F2
        if feed == 'hyb2': SH = hybrid2_S(f, *hyb); nport = 4
        elif feed == 'hyb1': SH = hybrid1_S(f); nport = 4
        else: SH = wilk_delay_S(f); nport = 3
        # feed ports: 0 input, 1 -> ant port1 (x probe), 2 -> ant port2 (y probe), [3 isolated, matched]
        # a_feed[1:3] = b_ant ; a_ant = b_feed[1:3]
        S12 = SH[1:3, 1:3]; s_in = SH[1:3, 0]
        a_ant = np.linalg.solve(np.eye(2) - S12 @ SA_eff, s_in)          # waves into the antenna
        b_ant = SA_eff @ a_ant
        b_in = SH[0, 0] + SH[0, 1:3] @ b_ant
        p_iso = abs(SH[3, 0] + SH[3, 1:3] @ b_ant)**2 if nport == 4 else 0.0
        E = a_ant[0] * F1e + a_ant[1] * F2e
        ER = (E[0] + 1j * E[1]) / np.sqrt(2); EL = (E[0] - 1j * E[1]) / np.sqrt(2)
        GR = k**2 * abs(ER)**2 / (8 * np.pi * eta0 * 0.5); GL = k**2 * abs(EL)**2 / (8 * np.pi * eta0 * 0.5)
        ar = (abs(ER) + abs(EL)) / max(abs(abs(ER) - abs(EL)), 1e-12)
        out.append(dict(f=f, S11=20 * np.log10(abs(b_in)), GR=10 * np.log10(GR), GL=10 * np.log10(GL + 1e-12), AR=20 * np.log10(ar), Piso=p_iso))
    return out

if __name__ == '__main__':
    fb = np.linspace(7.125e9, 8.4e9, 11)
    def cost(z):
        c = 0
        for f in fb:
            S = hybrid2_S(f, *z)
            a2, a3 = abs(S[1, 0]), abs(S[2, 0]); ph = np.degrees(np.angle(S[1, 0] / S[2, 0]))
            c += (20 * np.log10(a2 / a3))**2 + ((abs(ph) - 90) / 3)**2 + 50 * abs(S[0, 0])**2 + 50 * abs(S[3, 0])**2
        return c
    r = differential_evolution(cost, [(25, 60), (60, 100), (30, 100)], seed=1, maxiter=200, tol=1e-10)
    z = r.x; print('2-section hybrid: Zseries %.1f, Zouter shunt %.1f, Zmid shunt %.1f ohm' % tuple(z))
    for Z in z: print('   %.1f ohm: w=%.3f mm, lambda/4=%.2f mm' % (Z, ms_width(Z, SUB) * 1e3, ms_elec_len(Z, 90, SUB, F0) * 1e3))
    for f in fb:
        S = hybrid2_S(f, *z); S1 = hybrid1_S(f)
        print('%.3f GHz 2-sec: |S21| %.2f |S31| %.2f dB, dphase %.1f, S11 %.1f, iso %.1f | 1-sec: imb %.2f dB dphase %.1f' % (
            f / 1e9, 20*np.log10(abs(S[1, 0])), 20*np.log10(abs(S[2, 0])), np.degrees(np.angle(S[1, 0] / S[2, 0])), 20*np.log10(abs(S[0, 0])), 20*np.log10(abs(S[3, 0])),
            20*np.log10(abs(S1[1, 0]) / abs(S1[2, 0])), np.degrees(np.angle(S1[1, 0] / S1[2, 0]))))
    json.dump(dict(hyb2=list(z)), open('hyb2.json', 'w'))
