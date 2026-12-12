"""1:4 two-level Wilkinson corporate divider on RO4350B (0.254 mm), nodal S-parameter solve."""
import numpy as np
from networks import *

SUB = RO4350B_10mil
F0 = 7.76e9

def tl_Y(Zt, L, f):
    g, Zc = ms_gamma(ms_width(Zt, SUB), SUB, f)
    gl = g * L
    y11 = 1 / (Zc * np.tanh(gl)); y12 = -1 / (Zc * np.sinh(gl))
    return np.array([[y11, y12], [y12, y11]])

def wilkinson_S(f, Zq=70.7, Rw=100.0, feed_len=(4e-3, 9e-3, 18e-3)):
    """nodes: 0=in, 1,2 = level-1 outputs; 3..6 = level-2 outputs (ports). Feed lines added between levels.
    feed_len: (input line, between levels, output line) lengths"""
    lq = ms_elec_len(Zq, 90, SUB, F0)
    # nodes: p_in(0), a(1) junction1, b1(2) b2(3) [after first quarter-wave], c1(4) c2(5) [after inter-level line = junction2],
    # d1..d4 (6..9) after 2nd quarter-wave, o1..o4 (10..13) ports
    n = 14
    Y = np.zeros((n, n), complex)
    def add(i, j, y2):
        Y[np.ix_([i, j], [i, j])] += y2
    def addR(i, j, R):
        y = 1 / R; Y[i, i] += y; Y[j, j] += y; Y[i, j] -= y; Y[j, i] -= y
    add(0, 1, tl_Y(50, feed_len[0], f))
    add(1, 2, tl_Y(Zq, lq, f)); add(1, 3, tl_Y(Zq, lq, f)); addR(2, 3, Rw)
    add(2, 4, tl_Y(50, feed_len[1], f)); add(3, 5, tl_Y(50, feed_len[1], f))
    for k, c in enumerate([4, 5]):
        d1, d2 = 6 + 2 * k, 7 + 2 * k
        add(c, d1, tl_Y(Zq, lq, f)); add(c, d2, tl_Y(Zq, lq, f)); addR(d1, d2, Rw)
    for k in range(4):
        add(6 + k, 10 + k, tl_Y(50, feed_len[2], f))
    ports = [0, 10, 11, 12, 13]
    internal = [i for i in range(n) if i not in ports]
    Ypp = Y[np.ix_(ports, ports)]; Ypi = Y[np.ix_(ports, internal)]
    Yip = Y[np.ix_(internal, ports)]; Yii = Y[np.ix_(internal, internal)]
    Yr = Ypp - Ypi @ np.linalg.solve(Yii, Yip)
    I = np.eye(5); y = Yr * 50
    return (I - y) @ np.linalg.inv(I + y)

if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    f = np.linspace(6e9, 9.5e9, 141)
    S = np.array([wilkinson_S(fi) for fi in f])
    db = lambda x: 20 * np.log10(abs(x))
    band = (f >= 7.125e9) & (f <= 8.4e9)
    print('S21 band (dB): %.2f..%.2f' % (db(S[band, 1, 0]).min(), db(S[band, 1, 0]).max()))
    print('S11 worst %.1f dB, isolation S32 worst %.1f dB, S22 worst %.1f' % (db(S[band, 0, 0]).max(), db(S[band, 2, 1]).max(), db(S[band, 1, 1]).max()))
    print('excess loss over 6.02 dB: %.2f dB (worst)' % (-db(S[band, 1, 0]).max() - 6.02 + (db(S[band,1,0]).max()-db(S[band,1,0]).min())))
    print('lambda/4 70.7 ohm: w=%.3f mm l=%.2f mm' % (ms_width(70.7, SUB) * 1e3, ms_elec_len(70.7, 90, SUB, F0) * 1e3))
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.plot(f / 1e9, db(S[:, 1, 0]), label='S21 (in → out1)')
    ax.plot(f / 1e9, db(S[:, 0, 0]), label='S11')
    ax.plot(f / 1e9, db(S[:, 1, 1]), label='S22')
    ax.plot(f / 1e9, db(S[:, 2, 1]), label='S32 isolation (adjacent)')
    ax.plot(f / 1e9, db(S[:, 3, 1]), label='S42 isolation (other branch)')
    ax.axvspan(7.125, 8.4, color='0.9'); ax.set_xlabel('Frequency (GHz)'); ax.set_ylabel('dB'); ax.set_ylim(-45, 0)
    ax.grid(alpha=.3); ax.legend(fontsize=7, loc='lower right'); ax.set_title('1:4 Wilkinson corporate feed on RO4350B (0.254 mm)')
    fig.tight_layout(); fig.savefig('fig_wilkinson.png', dpi=160)
