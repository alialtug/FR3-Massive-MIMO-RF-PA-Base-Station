"""
gan_hb.py  --  Open-source (NumPy/SciPy) GaN HEMT large-signal model + single-tone
harmonic-balance (HB) solver used for the EE-433 FR3 PA design.

Model: Angelov (Chalmers) drain-current model, nonlinear gate charge (tanh C-V),
linear Cgd/Cds, extrinsic Rg/Rs/Rd/Lg/Ld/Ls and pad capacitances.
Parameters are representative of a generic 0.15-um GaN-on-SiC HEMT process
(scaled per mm of gate periphery). They are NOT a foundry PDK.
"""
import numpy as np
from scipy.optimize import root

# ---------------- representative 0.15 um GaN-on-SiC HEMT (per mm periphery) -------------
P = dict(
    Ipk=0.45,      # A/mm  current at peak gm
    Vpk=-1.9,      # V
    P1=1.1, P2=0.0, P3=0.06,   # 1/V, 1/V^2, 1/V^3
    alpha=1.6,     # 1/V  (knee)
    lam=0.006,     # 1/V
    Cgs_min=0.25e-12, Cgs_max=1.9e-12, Vc=-2.6, kc=1.6,   # F/mm (tanh C-V)
    Cgd=0.11e-12, Cds=0.22e-12,          # F/mm
    Rs=0.45, Rd=0.65,                    # ohm*mm
    Rg_f=40.0,                           # ohm*um (gate finger resistance)  -> Rg = Rg_f * Wf / (3 Nf * 1mm) approx
    tau=1.6e-12,
    BV=95.0,       # V   off-state breakdown (typical 0.15 um field-plated)
)


class HEMT:
    def __init__(self, nf, wf_um, p=P):
        self.nf, self.wf = nf, wf_um
        self.W = nf * wf_um * 1e-3          # mm
        W = self.W
        self.p = p
        self.Ipk = p['Ipk'] * W
        self.Cgs_min, self.Cgs_max = p['Cgs_min'] * W, p['Cgs_max'] * W
        self.Cgd, self.Cds = p['Cgd'] * W, p['Cds'] * W
        self.Rs, self.Rd = p['Rs'] / W, p['Rd'] / W
        self.Rg = 0.15 * wf_um / (3.0 * nf) + 0.5   # ohm: distributed finger R (0.15 ohm/um) + contact
        self.Lg, self.Ld, self.Ls = 25e-12, 25e-12, 8e-12
        self.Cpg, self.Cpd = 15e-15, 15e-15

    # Angelov drain current
    def ids(self, vgs, vds):
        p = self.p
        x = vgs - p['Vpk']
        psi = p['P1'] * x + p['P2'] * x**2 + p['P3'] * x**3
        return self.Ipk * (1 + np.tanh(psi)) * (1 + p['lam'] * vds) * np.tanh(p['alpha'] * vds)

    def qgs(self, vgs):
        p = self.p
        a = (self.Cgs_max - self.Cgs_min) / 2
        k = p['kc']
        z = np.abs(k * (vgs - p['Vc']))
        logcosh = z + np.log1p(np.exp(-2 * z)) - np.log(2.0)      # overflow-safe log(cosh)
        return self.Cgs_min * vgs + a * (vgs + logcosh / k)

    def cgs(self, vgs):
        p = self.p
        return self.Cgs_min + (self.Cgs_max - self.Cgs_min) / 2 * (1 + np.tanh(p['kc'] * (vgs - p['Vc'])))

    # ---------------- small-signal S-parameters (for stability / gain) ----------------
    def sparams(self, f, Vgs, Vds, Z0=50.0):
        d = 1e-4
        gm = (self.ids(Vgs + d, Vds) - self.ids(Vgs - d, Vds)) / (2 * d)
        gds = (self.ids(Vgs, Vds + d) - self.ids(Vgs, Vds - d)) / (2 * d)
        Cgs = self.cgs(Vgs)
        S = np.zeros((len(f), 2, 2), complex)
        for i, fi in enumerate(f):
            w = 2 * np.pi * fi
            Y = np.array([[1j * w * (Cgs + self.Cgd), -1j * w * self.Cgd],
                          [gm * np.exp(-1j * w * self.p['tau']) - 1j * w * self.Cgd,
                           gds + 1j * w * (self.Cds + self.Cgd)]])
            Z = np.linalg.inv(Y)
            Zs = self.Rs + 1j * w * self.Ls
            Z = Z + np.array([[self.Rg + 1j * w * self.Lg + Zs, Zs],
                              [Zs, self.Rd + 1j * w * self.Ld + Zs]])
            Y = np.linalg.inv(Z) + np.diag([1j * w * self.Cpg, 1j * w * self.Cpd])
            S[i] = y2s(Y, Z0)
        return S


def y2s(Y, Z0=50.0):
    I = np.eye(2)
    y = Y * Z0
    return (I - y) @ np.linalg.inv(I + y)


def stab(S):
    s11, s12, s21, s22 = S[:, 0, 0], S[:, 0, 1], S[:, 1, 0], S[:, 1, 1]
    D = s11 * s22 - s12 * s21
    K = (1 - abs(s11)**2 - abs(s22)**2 + abs(D)**2) / (2 * abs(s12 * s21))
    mu = (1 - abs(s11)**2) / (abs(s22 - D * np.conj(s11)) + abs(s12 * s21))
    MSG = abs(s21) / abs(s12)
    MAG = np.where(K > 1, MSG * (K - np.sqrt(np.maximum(K**2 - 1, 0))), MSG)
    return K, mu, 10 * np.log10(MAG)


# ---------------- harmonic balance ----------------
class HB:
    """Single-tone HB on the intrinsic gate/drain nodes.
    Zs(f): source impedance seen at device extrinsic gate pad (callable)
    Zl(f): load impedance seen at device extrinsic drain pad (callable)
    """

    def __init__(self, dev, f0, Zs, Zl, Vgg, Vdd, N=7, M=64):
        self.d, self.f0, self.N, self.M = dev, f0, N, M
        self.Vgg, self.Vdd = Vgg, Vdd
        k = np.arange(1, N + 1)
        w = 2 * np.pi * f0 * k
        d = dev
        zs = np.array([Zs(f0 * kk) for kk in k], complex)
        zl = np.array([Zl(f0 * kk) for kk in k], complex)
        # pad capacitors -> Thevenin / Norton equivalents
        zcpg, zcpd = 1 / (1j * w * d.Cpg), 1 / (1j * w * d.Cpd)
        self.vs_scale = zcpg / (zs + zcpg)               # Vs' = Vs*scale (fund only used)
        zs_p = zs * zcpg / (zs + zcpg)
        zl_p = zl * zcpd / (zl + zcpd)
        self.Zg = zs_p + d.Rg + 1j * w * d.Lg + d.Rs + 1j * w * d.Ls
        self.Zd = zl_p + d.Rd + 1j * w * d.Ld + d.Rs + 1j * w * d.Ls
        # common-source coupling (Rs + jwLs carries Ig + Id) -- opt-in so earlier calibrated dies are unchanged
        self.cs = bool(getattr(d, 'common_source', False))
        self.Zc = d.Rs + 1j * w * d.Ls
        self.Zg0 = zs_p + d.Rg + 1j * w * d.Lg
        self.Zd0 = zl_p + d.Rd + 1j * w * d.Ld
        self.zl_p, self.zl, self.zcpd = zl_p, zl, zcpd
        self.zs, self.w = zs, w
        self.x0 = None

    def _wave(self, X0, Xk):
        spec = np.zeros(self.M // 2 + 1, complex)
        spec[0] = X0 * self.M
        spec[1:self.N + 1] = Xk * self.M / 2
        return np.fft.irfft(spec, self.M)

    def _spec(self, x):
        s = np.fft.rfft(x) / self.M
        return s[0].real, 2 * s[1:self.N + 1]

    def residual(self, x, Vs):
        N = self.N
        Vd0 = x[0]
        Vg = x[1:1 + N] + 1j * x[1 + N:1 + 2 * N]
        Vd = x[1 + 2 * N:1 + 3 * N] + 1j * x[1 + 3 * N:1 + 4 * N]
        vg = self._wave(self.Vgg, Vg)
        vd = self._wave(Vd0, Vd)
        d = self.d
        i_ds = d.ids(vg, vd)
        q_g = d.qgs(vg) + d.Cgd * (vg - vd)
        q_d = d.Cds * vd - d.Cgd * (vg - vd)
        I0, Ik = self._spec(i_ds)
        _, Qg = self._spec(q_g)
        _, Qd = self._spec(q_d)
        Ig = 1j * self.w * Qg
        Id = Ik + 1j * self.w * Qd
        Vsrc = np.zeros(N, complex)
        Vsrc[0] = Vs * self.vs_scale[0]
        if self.cs:
            Vs_node = self.Zc * (Ig + Id)
            rg = (Vsrc - Vg - Vs_node) / self.Zg0 - Ig
            rd = (-Vd - Vs_node) / self.Zd0 - Id
        else:
            rg = (Vsrc - Vg) / self.Zg - Ig
            rd = -Vd / self.Zd - Id
        r0 = Vd0 - (self.Vdd - (d.Rd + d.Rs) * I0)
        sc = 1.0
        return np.concatenate([[r0], rg.real * sc, rg.imag * sc, rd.real * sc, rd.imag * sc]), (I0, Vg, Vd, Id)

    def solve(self, Vs):
        N = self.N
        if self.x0 is None:
            self.x0 = np.zeros(1 + 4 * N)
            self.x0[0] = self.Vdd
        sol = root(lambda x: self.residual(x, Vs)[0], self.x0, method='hybr', options={'xtol': 1e-10, 'maxfev': 20000})
        if not sol.success:
            sol = root(lambda x: self.residual(x, Vs)[0], self.x0, method='lm', options={'xtol': 1e-10, 'maxiter': 20000})
        self.x0 = sol.x
        r, (I0, Vg, Vd, Id) = self.residual(sol.x, Vs)
        # output power delivered to external load at fundamental
        d = self.d
        Vx = -Id * self.zl_p                         # voltage across (pad cap || external load)
        IL = Vx / self.zl
        Pout = 0.5 * np.real(Vx[0] * np.conj(IL[0]))
        Pavs = abs(Vs)**2 / (8 * self.zs[0].real)
        Pdc = self.Vdd * I0
        vd_t = self._wave(sol.x[0], Vd)
        vg_t = self._wave(self.Vgg, Vg)
        id_t = d.ids(vg_t, vd_t)
        return dict(Pout=Pout, Pin=Pavs, Pdc=Pdc, I0=I0, ok=np.max(abs(r)) < 1e-6,
                    phase=np.angle(Vx[0]), vd=vd_t, vg=vg_t, id=id_t, Vx=Vx, IL=IL)

    def sweep(self, Pin_dBm):
        res = []
        self.x0 = None
        for p in Pin_dBm:
            Pavs = 1e-3 * 10**(p / 10)
            Vs = np.sqrt(8 * self.zs[0].real * Pavs)
            res.append(self.solve(Vs))
        return res


def dBm(p):
    return 10 * np.log10(np.maximum(p, 1e-15) / 1e-3)
