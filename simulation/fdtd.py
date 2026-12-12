"""fdtd.py -- 3-D Yee FDTD (NumPy) for the dual-probe-fed stacked patch on RO4730G3.
Infinite ground plane at z=0 (PEC across the whole domain), graded matched-loss absorbing layers on the
4 side walls and the top, two 50-ohm lumped coaxial-probe ports (port 1 active, port 2 matched load),
run-time DFT of port V/I and of tangential E/H on a plane above the antenna -> S11, S21, boresight
far field (equivalence principle) and approximate patterns."""
import numpy as np, time, json, sys

c0 = 299792458.0; mu0 = 4e-7 * np.pi; eps0 = 1 / (mu0 * c0**2); eta0 = np.sqrt(mu0 / eps0)

def run(Ld=9.0e-3, Lp=10.4e-3, a_feed=2.6e-3, h1=0.508e-3, h2=0.762e-3, er=2.98, tand=0.0028, er2=None, dzc=0.2535e-3,
        dx=0.4e-3, nz_air=24, npml=10, margin=8.0e-3, nsteps=7000, freqs=None, verbose=True, plane_k_off=12):
    if freqs is None: freqs = np.linspace(6.5e9, 9.5e9, 31)
    dy = dx
    n1 = int(round(h1 / dzc)); n2 = int(round(h2 / dzc)); dz = (h1 + h2) / (n1 + n2)
    er2 = er if er2 is None else er2
    L = max(Ld, Lp)
    Nx = Ny = int(round((L + 2 * margin) / dx)) + 2 * npml
    Nz = n1 + n2 + nz_air + npml
    dt = 0.98 / (c0 * np.sqrt(1 / dx**2 + 1 / dy**2 + 1 / dz**2))
    ic = Nx // 2; jc = Ny // 2
    kd, kp = n1, n1 + n2                       # z-index of driven and parasitic patch planes
    # ---------------- material (eps at component positions) ----------------
    def epsr_at(zc):                           # zc: z coordinate (m)
        e = np.ones_like(zc)
        e[zc < (h1 + h2) - 1e-9] = er2
        e[zc < h1 - 1e-9] = er
        e[np.isclose(zc, h1)] = (er + er2) / 2
        e[np.isclose(zc, h1 + h2)] = (er2 + 1) / 2
        return e
    zE = np.arange(Nz + 1) * dz                # Ex,Ey planes
    zEz = (np.arange(Nz) + 0.5) * dz
    erxy = epsr_at(zE); erz = epsr_at(zEz)
    sig_d_xy = 2 * np.pi * 7.76e9 * eps0 * erxy * tand * (zE < h1 + 1e-9)
    sig_d_z = 2 * np.pi * 7.76e9 * eps0 * erz * tand * (zEz < h1)
    # ---------------- graded absorber profile ----------------
    m = 3; smax = 0.8 * (m + 1) / (eta0 * dx)
    def prof(n, N, half=0.0):
        x = np.arange(N) + half
        d = np.maximum(np.maximum(npml - x, x - (N - 1 - npml)), 0) / npml
        return smax * np.clip(d, 0, 1)**m
    def profz(N, half=0.0):
        x = np.arange(N) + half
        d = np.maximum(x - (N - 1 - npml), 0) / npml
        return smax * np.clip(d, 0, 1)**m
    def coefE(sx, sy, sz, er_, sd):
        s = sx[:, None, None] + sy[None, :, None] + sz[None, None, :]
        e = eps0 * er_[None, None, :]
        s = s * e / eps0 + sd[None, None, :]
        ca = (1 - s * dt / (2 * e)) / (1 + s * dt / (2 * e)); cb = (dt / e) / (1 + s * dt / (2 * e))
        return ca, cb
    def coefH(sx, sy, sz):
        sm = (sx[:, None, None] + sy[None, :, None] + sz[None, None, :]) * mu0 / eps0
        da = (1 - sm * dt / (2 * mu0)) / (1 + sm * dt / (2 * mu0)); db = (dt / mu0) / (1 + sm * dt / (2 * mu0))
        return da, db
    caEx, cbEx = coefE(prof(0, Nx, .5), prof(0, Ny + 1), profz(Nz + 1), erxy, sig_d_xy)
    caEy, cbEy = coefE(prof(0, Nx + 1), prof(0, Ny, .5), profz(Nz + 1), erxy, sig_d_xy)
    caEz, cbEz = coefE(prof(0, Nx + 1), prof(0, Ny + 1), profz(Nz, .5), erz, sig_d_z)
    daHx, dbHx = coefH(prof(0, Nx + 1), prof(0, Ny, .5), profz(Nz, .5))
    daHy, dbHy = coefH(prof(0, Nx, .5), prof(0, Ny + 1), profz(Nz, .5))
    daHz, dbHz = coefH(prof(0, Nx, .5), prof(0, Ny, .5), profz(Nz + 1))
    Ex = np.zeros((Nx, Ny + 1, Nz + 1)); Ey = np.zeros((Nx + 1, Ny, Nz + 1)); Ez = np.zeros((Nx + 1, Ny + 1, Nz))
    Hx = np.zeros((Nx + 1, Ny, Nz)); Hy = np.zeros((Nx, Ny + 1, Nz)); Hz = np.zeros((Nx, Ny, Nz + 1))
    # ---------------- PEC masks ----------------
    xEx = (np.arange(Nx) + 0.5 - ic) * dx; yEx = (np.arange(Ny + 1) - jc) * dy
    xEy = (np.arange(Nx + 1) - ic) * dx; yEy = (np.arange(Ny) + 0.5 - jc) * dy
    def patch_mask(xx, yy, Lsq):
        return (abs(xx)[:, None] <= Lsq / 2 + 1e-12) & (abs(yy)[None, :] <= Lsq / 2 + 1e-12)
    mExd, mEyd = patch_mask(xEx, yEx, Ld), patch_mask(xEy, yEy, Ld)
    mExp, mEyp = patch_mask(xEx, yEx, Lp), patch_mask(xEy, yEy, Lp)
    off = int(round(a_feed / dx))
    p1 = (ic + off, jc); p2 = (ic, jc + off)
    # ---------------- lumped ports (Ez at k=0), probe wires Ez=0 for k=1..kd-1 ----------------
    R = 50.0
    def port_coef(i, j):
        e = eps0 * erz[0]
        beta = dt * dz / (2 * R * e * dx * dy)
        return (1 - beta) / (1 + beta), dt / e / (1 + beta), dt / (R * e * dx * dy) / (1 + beta)
    pc = port_coef(*p1)
    tau = 0.12e-9; t0 = 5 * tau; f0 = 7.8e9
    src = lambda t: np.exp(-((t - t0) / tau)**2) * np.sin(2 * np.pi * f0 * (t - t0))
    # ---------------- DFT accumulators ----------------
    nf = len(freqs); w = 2 * np.pi * freqs
    V = np.zeros((2, nf), complex); I = np.zeros((2, nf), complex); VS = np.zeros(nf, complex)
    kpl = kp + plane_k_off
    i0, i1 = npml + 2, Nx - npml - 2
    PEx = np.zeros((nf, i1 - i0, i1 - i0), complex); PEy = PEx.copy(); PHx = PEx.copy(); PHy = PEx.copy()
    t_start = time.time()
    for n in range(nsteps):
        t = n * dt
        # H update
        Hx = daHx * Hx - dbHx * ((Ez[:, 1:, :] - Ez[:, :-1, :]) / dy - (Ey[:, :, 1:] - Ey[:, :, :-1]) / dz)
        Hy = daHy * Hy - dbHy * ((Ex[:, :, 1:] - Ex[:, :, :-1]) / dz - (Ez[1:, :, :] - Ez[:-1, :, :]) / dx)
        Hz = daHz * Hz - dbHz * ((Ey[1:, :, :] - Ey[:-1, :, :]) / dx - (Ex[:, 1:, :] - Ex[:, :-1, :]) / dy)
        # E update (interior)
        Ex[:, 1:-1, 1:-1] = caEx[:, 1:-1, 1:-1] * Ex[:, 1:-1, 1:-1] + cbEx[:, 1:-1, 1:-1] * (
            (Hz[:, 1:, 1:-1] - Hz[:, :-1, 1:-1]) / dy - (Hy[:, 1:-1, 1:] - Hy[:, 1:-1, :-1]) / dz)
        Ey[1:-1, :, 1:-1] = caEy[1:-1, :, 1:-1] * Ey[1:-1, :, 1:-1] + cbEy[1:-1, :, 1:-1] * (
            (Hx[1:-1, :, 1:] - Hx[1:-1, :, :-1]) / dz - (Hz[1:, :, 1:-1] - Hz[:-1, :, 1:-1]) / dx)
        # port cells: save curl for lumped update
        curl = {}
        for (i, j) in (p1, p2):
            curl[(i, j)] = (Hy[i, j, 0] - Hy[i - 1, j, 0]) / dx - (Hx[i, j, 0] - Hx[i, j - 1, 0]) / dy
        Ez[1:-1, 1:-1, :] = caEz[1:-1, 1:-1, :] * Ez[1:-1, 1:-1, :] + cbEz[1:-1, 1:-1, :] * (
            (Hy[1:, 1:-1, :] - Hy[:-1, 1:-1, :]) / dx - (Hx[1:-1, 1:, :] - Hx[1:-1, :-1, :]) / dy)
        vs = src(t + 0.5 * dt)
        a_, b_, c_ = pc
        Ez[p1[0], p1[1], 0] = a_ * Ez[p1[0], p1[1], 0] + b_ * curl[p1] - c_ * vs
        Ez[p2[0], p2[1], 0] = a_ * Ez[p2[0], p2[1], 0] + b_ * curl[p2]
        # PEC: patches and probe wires
        Ex[:, :, kd][mExd] = 0; Ey[:, :, kd][mEyd] = 0
        Ex[:, :, kp][mExp] = 0; Ey[:, :, kp][mEyp] = 0
        for (i, j) in (p1, p2):
            Ez[i, j, 1:kd] = 0
        # DFT
        ph = np.exp(-1j * w * (n + 1) * dt); phh = np.exp(-1j * w * (n + 0.5) * dt)
        for q, (i, j) in enumerate((p1, p2)):
            V[q] += -Ez[i, j, 0] * dz * ph
            Iq = (Hy[i, j, 0] - Hy[i - 1, j, 0]) * dy - (Hx[i, j, 0] - Hx[i, j - 1, 0]) * dx
            I[q] += Iq * phh
        VS += vs * phh
        if n % 4 == 0:
            exs = 0.5 * (Ex[i0:i1, i0:i1, kpl] + Ex[i0:i1, i0 + 1:i1 + 1, kpl])
            eys = 0.5 * (Ey[i0:i1, i0:i1, kpl] + Ey[i0 + 1:i1 + 1, i0:i1, kpl])
            hxs = 0.25 * (Hx[i0:i1, i0:i1, kpl] + Hx[i0 + 1:i1 + 1, i0:i1, kpl] + Hx[i0:i1, i0:i1, kpl - 1] + Hx[i0 + 1:i1 + 1, i0:i1, kpl - 1])
            hys = 0.25 * (Hy[i0:i1, i0:i1, kpl] + Hy[i0:i1, i0 + 1:i1 + 1, kpl] + Hy[i0:i1, i0:i1, kpl - 1] + Hy[i0:i1, i0 + 1:i1 + 1, kpl - 1])
            phs = ph[:, None, None] * 4
            PEx += exs[None] * phs; PEy += eys[None] * phs
            PHx += hxs[None] * (phh[:, None, None] * 4); PHy += hys[None] * (phh[:, None, None] * 4)
        if verbose and n % 1000 == 0:
            print('step', n, 'max|Ez port|', abs(Ez[p1[0], p1[1], 0]), 't %.0fs' % (time.time() - t_start), flush=True)
    # ---------------- post-processing ----------------
    if np.mean((V[0] / I[0]).real) < 0: I = -I
    Zin = V[0] / I[0]
    a1 = (V[0] + R * I[0]) / (2 * np.sqrt(R)); b1 = (V[0] - R * I[0]) / (2 * np.sqrt(R))
    b2 = (V[1] - R * I[1]) / (2 * np.sqrt(R))
    S11 = b1 / a1; S21 = b2 / a1
    k = w / c0
    Fx = (PEx.sum((1, 2)) + eta0 * PHy.sum((1, 2))) * dx * dy / a1     # per unit incident wave
    Fy = (PEy.sum((1, 2)) - eta0 * PHx.sum((1, 2))) * dx * dy / a1
    Pinc = 0.5                                                          # |a|^2/2 with a = 1
    G = k**2 * (abs(Fx)**2 + abs(Fy)**2) / (8 * np.pi * eta0 * Pinc)     # realized gain (port 2 matched)
    # flux through plane (fraction of accepted power captured)
    flux = 0.5 * np.real(PEx * np.conj(PHy) - PEy * np.conj(PHx)).sum((1, 2)) * dx * dy / abs(a1)**2
    Pacc = 0.5 * (1 - abs(S11)**2 - abs(S21)**2)
    # pattern samples (theta cuts, phi = 0 and 90) from the plane aperture
    xs = (np.arange(i0, i1) + 0.5 - ic) * dx
    th = np.radians(np.arange(-80, 81, 5))
    pat = {}
    for fi in [np.argmin(abs(freqs - f)) for f in (7.125e9, 7.76e9, 8.4e9)]:
        cuts = []
        for phi in (0, np.pi / 2):
            row = []
            for t_ in th:
                kx = k[fi] * np.sin(t_) * np.cos(phi); ky = k[fi] * np.sin(t_) * np.sin(phi)
                e = np.exp(1j * (kx * xs[:, None] + ky * xs[None, :]))
                Nx_ = -(PHy[fi] * e).sum(); Ny_ = (PHx[fi] * e).sum(); Lx_ = (PEy[fi] * e).sum(); Ly_ = -(PEx[fi] * e).sum()
                ct, cp_, st, sp = np.cos(t_), np.cos(phi), np.sin(t_), np.sin(phi)
                Nth = (Nx_ * cp_ + Ny_ * sp) * ct; Nph = -Nx_ * sp + Ny_ * cp_
                Lth = (Lx_ * cp_ + Ly_ * sp) * ct; Lph = -Lx_ * sp + Ly_ * cp_
                Eth = -(Lph + eta0 * Nth); Eph = (Lth - eta0 * Nph)
                row.append((Eth * dx * dy / a1[fi], Eph * dx * dy / a1[fi]))
            cuts.append(row)
        pat[float(freqs[fi])] = cuts
    return dict(freqs=freqs, S11=S11, S21=S21, Zin=Zin, Fx=Fx, Fy=Fy, G=G, flux=flux, Pacc=Pacc, pat=pat, th=th,
                grid=(Nx, Ny, Nz, dx, dz, dt, nsteps), ports=(p1, p2))

def save(r, fn):
    out = {k: (np.stack([np.real(v), np.imag(v)]).tolist() if np.iscomplexobj(v) else (v.tolist() if isinstance(v, np.ndarray) else v))
           for k, v in r.items() if k != 'pat'}
    out['pat'] = {str(f): [[[(complex(a).real, complex(a).imag, complex(b).real, complex(b).imag) for a, b in row]] for row in cuts]
                  for f, cuts in r['pat'].items()}
    json.dump(out, open(fn, 'w'))

if __name__ == '__main__':
    args = [float(a) * 1e-3 for a in sys.argv[1:4]] if len(sys.argv) > 3 else []
    r = run(*args) if args else run()
    db = lambda x: 20 * np.log10(abs(x))
    for f, s11, s21, z, g, fl, pa in zip(r['freqs'], r['S11'], r['S21'], r['Zin'], r['G'], r['flux'], r['Pacc']):
        print('%.2f GHz  S11 %6.1f dB  S21 %6.1f dB  Zin %6.1f%+6.1fj  Grealized %5.2f dBi  flux/Pacc %.2f' % (f / 1e9, db(s11), db(s21), z.real, z.imag, 10 * np.log10(g), fl / pa))
