"""OFDM linearity (ACLR / EVM) with measured-by-HB AM-AM/AM-PM, CFR and LUT-based memoryless DPD."""
import numpy as np

rng = np.random.default_rng(7)

def ofdm(nsym=24, nfft=4096, nsc=3168, osr=4, qam=64):
    """400 MHz NR-like carrier: 120 kHz SCS, 3168 active subcarriers (264 PRB) -> 380 MHz occupied"""
    m = int(np.sqrt(qam))
    lv = np.arange(m) * 2 - (m - 1)
    N = nfft * osr
    sig, syms = [], []
    for _ in range(nsym):
        d = rng.choice(lv, nsc) + 1j * rng.choice(lv, nsc)
        d = d / np.sqrt(2 * (m**2 - 1) / 3)
        X = np.zeros(N, complex)
        idx = np.r_[np.arange(1, nsc // 2 + 1), N - np.arange(1, nsc // 2 + 1)[::-1]]
        X[idx] = d
        x = np.fft.ifft(X) * np.sqrt(N)
        sig.append(x); syms.append(d)
    return np.concatenate(sig), syms, idx, N

def cfr(x, papr_db, N, idx, iters=8):
    """iterative clip-and-filter: clip to target PAPR, remove out-of-band clipping noise"""
    A = np.sqrt(np.mean(abs(x)**2)) * 10**(papr_db / 20)
    mask = np.zeros(N, bool); mask[idx] = True
    x = x.copy()
    for _ in range(iters):
        x = np.where(abs(x) > A, A * x / np.maximum(abs(x), 1e-12), x)
        X = np.fft.fft(x.reshape(-1, N), axis=1)
        X[:, ~mask] = 0
        x = np.fft.ifft(X, axis=1).ravel()
    return x

def papr(x):
    return 10 * np.log10(np.max(abs(x)**2) / np.mean(abs(x)**2))

class PAModel:
    def __init__(self, pin_dbm, pout_dbm, phase_deg):
        vin = np.sqrt(10**(np.asarray(pin_dbm) / 10) * 1e-3 * 100)    # amplitude in sqrt(W*2*50)
        vout = np.sqrt(10**(np.asarray(pout_dbm) / 10) * 1e-3 * 100)
        ph = np.radians(np.asarray(phase_deg) - phase_deg[0])
        # extend table linearly to zero amplitude (small-signal gain/phase below the first HB point)
        self.vin = np.r_[0.0, vin]; self.vout = np.r_[0.0, vout]; self.ph = np.r_[ph[0], ph]
    def __call__(self, x):
        a = abs(x)
        g = np.interp(a, self.vin, self.vout, right=self.vout[-1])
        p = np.interp(a, self.vin, self.ph)
        return g * np.exp(1j * (np.angle(x) + p))
    def inverse(self, target_amp):
        return np.interp(target_amp, self.vout, self.vin)

def dpd_lut(pa, x, G):
    """memoryless LUT pre-inverse for linear gain G (complex out = G*x up to Psat)"""
    t = abs(x) * G
    t = np.minimum(t, pa.vout[-1] * 0.999)
    a = pa.inverse(t)
    ph = np.interp(a, pa.vin, pa.ph)
    return a * np.exp(1j * (np.angle(x) - ph))

def aclr(y, N, nsc, fs_rel):
    """ACLR (dBc) using adjacent channel of the same bandwidth at +/- channel spacing (400 MHz)"""
    seg = N
    Y = np.zeros(seg)
    for k in range(len(y) // seg):
        Y += abs(np.fft.fft(y[k * seg:(k + 1) * seg]))**2
    Y = np.fft.fftshift(Y)
    c = seg // 2
    half = nsc // 2
    spacing = int(round(nsc / 0.95))       # channel BW ~ occupied/0.95
    main = Y[c - half:c + half].sum()
    up = Y[c + spacing - half:c + spacing + half].sum()
    lo = Y[c - spacing - half:c - spacing + half].sum()
    return 10 * np.log10(max(up, lo) / main)

def evm(y, x_ref, N, idx, nsym):
    e, r = 0, 0
    # LS gain/phase normalisation
    g = np.vdot(x_ref, y) / np.vdot(x_ref, x_ref)
    for k in range(nsym):
        Y = np.fft.fft(y[k * N:(k + 1) * N])[idx]
        X = np.fft.fft(x_ref[k * N:(k + 1) * N])[idx]
        e += np.sum(abs(Y / g - X)**2); r += np.sum(abs(X)**2)
    return 100 * np.sqrt(e / r)
