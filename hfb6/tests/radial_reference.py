"""Independent axisymmetric reference for a radial hydraulic fracture (homogeneous
medium, point source, no lag, no leak-off).  Shares no code with the planar solver.

Formulation (moving radius R(t), scaled coordinate rho = r/R):
  * elasticity in pressure form (Sneddon):  phi(t) = (2/pi) int_0^t s p(s)/sqrt(t^2-s^2) ds,
        w(r) = (4/E') int_r^R phi(t)/sqrt(t^2-r^2) dt,   K_I = sqrt(pi/R) phi(R);
    with p piecewise linear in rho, phi is evaluated in closed form.
  * lubrication in cumulative finite-volume form on faces that move with rho:
        d/dt M(rho_f) = Q - 2 pi r_f q_f + 2 pi r_f w_f r_f_dot,   q = -w^3/mu' dp/dr
  * propagation: K_I = K_Ic (LEFM), no tip asymptote; the tip is resolved by a
    Chebyshev-graded mesh (cell size ~ 6e-5 R at the tip for N = 200).
  * backward Euler (or BDF2) in time, Newton with a finite-difference Jacobian.

usage: radial_reference.py N dt_over_t out.npz [E nu]
"""
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

E, NU = 25e9, 0.2
KIC, MU, Q = 1.2e6, 1e-3, 2e-3
T_END = 1200.0


def build(N, nu_q=400, ng=6):
    s = np.linspace(0, 1, N + 1)
    rf = 0.5 * (1 - np.cos(np.pi * s))          # faces, refined at source and tip
    c = 0.5 * (rf[1:] + rf[:-1])                # pressure nodes (cell centres)
    # segments: [0,c0] const, [c_j,c_j+1] linear, [c_N-1, 1] const
    s1 = np.concatenate([[0.0], c])
    s2 = np.concatenate([c, [1.0]])
    A = np.zeros((N + 1, N))                    # p(s) = A p + B p * s on each segment
    B = np.zeros((N + 1, N))
    A[0, 0] = 1.0
    A[N, N - 1] = 1.0
    for j in range(N - 1):
        d = c[j + 1] - c[j]
        A[j + 1, j], B[j + 1, j] = c[j + 1] / d, -1 / d
        A[j + 1, j + 1], B[j + 1, j + 1] = -c[j] / d, 1 / d

    def Phi(t):
        """phi(t) basis matrix (len(t), N) for unit radius."""
        t = np.asarray(t, float)[:, None]
        a = np.minimum(s1[None, :], t)
        b = np.minimum(s2[None, :], t)
        tt = np.maximum(t, 1e-300)
        F1 = lambda x: -np.sqrt(np.maximum(tt ** 2 - x ** 2, 0))
        F2 = lambda x: 0.5 * tt ** 2 * np.arcsin(np.clip(x / tt, -1, 1)) \
            - 0.5 * x * np.sqrt(np.maximum(tt ** 2 - x ** 2, 0))
        I1 = F1(b) - F1(a)
        I2 = F2(b) - F2(a)
        return (2 / np.pi) * (I1 @ A + I2 @ B)

    xu, wu = leggauss(nu_q)
    xu, wu = 0.5 * (xu + 1), 0.5 * wu

    def Wmat(rho):
        """w(rho) = W p for unit radius and E' = 1."""
        out = np.zeros((len(rho), N))
        for i, r in enumerate(rho):
            if r >= 1:
                continue
            t = r + (1 - r) * xu ** 2
            g = 2 * np.sqrt(1 - r) * wu / np.sqrt(t + r)
            out[i] = 4 * (g @ Phi(t))
        return out

    Wf = Wmat(rf)                                # openings at faces
    xg, wg = leggauss(ng)
    Mcell = np.zeros((N, N))
    for j in range(N):
        a, b = rf[j], rf[j + 1]
        if j == N - 1:  # sqrt tip: substitute rho = 1 - (1-a) v^2
            v = 0.5 * (xg + 1)
            rho = 1 - (1 - a) * v ** 2
            wts = 0.5 * wg * 2 * (1 - a) * v
        else:
            rho = a + (b - a) * 0.5 * (xg + 1)
            wts = 0.5 * (b - a) * wg
        Mcell[j] = 2 * np.pi * (wts * rho) @ Wmat(rho)
    Mf = np.vstack([np.zeros(N), np.cumsum(Mcell, 0)])   # cumulative volume at faces
    Phi1 = Phi(np.array([1.0]))[0]
    W0 = Wmat(np.array([0.0]))[0]
    return dict(rf=rf, c=c, Wf=Wf, Mf=Mf, Phi1=Phi1, W0=W0, Wmat=Wmat, N=N)


def solve(N=200, dtr=0.01, Ep=None, t0=0.05, out_times=None, bdf2=True, verbose=False):
    Ep = E / (1 - NU ** 2) if Ep is None else Ep
    mup = 12 * MU
    G = build(N)
    rf, c, Wf, Mf, Phi1 = G["rf"], G["c"], G["Wf"], G["Mf"], G["Phi1"]
    dc = np.diff(c)

    def fields(p, R):
        w = R / Ep * (Wf @ p)
        M = R ** 3 / Ep * (Mf @ p)
        return w, M

    # K-vertex start (uniform pressure) at t0
    V0 = Q * t0
    R = (6 * Ep * V0 / (16 * np.sqrt(np.pi) * KIC)) ** 0.4
    p = np.full(N, KIC * np.sqrt(np.pi) / (2 * np.sqrt(R)))
    t = t0
    hist = []
    out_times = list(out_times or [])
    prev = None      # (M_faces at previous level evaluated on its own rho grid, R) for BDF2

    def residual(x, Mold, Rold, dt, Mold2, Rold2, dt_prev):
        pp, RR = x[:N] * 1e6, x[N] * 10
        w, M = fields(pp, RR)
        r = RR * rf
        q = np.zeros(N + 1)
        q[1:N] = -(w[1:N] ** 3 / mup) * (pp[1:] - pp[:-1]) / (RR * dc)
        if Mold2 is None:
            Rdot = (RR - Rold) / dt
            dMdt = (M - Mold) / dt
        else:  # variable-step BDF2
            om = dt / dt_prev
            a0 = (1 + 2 * om) / (1 + om)
            a1 = -(1 + om)
            a2 = om ** 2 / (1 + om)
            Rdot = (a0 * RR + a1 * Rold + a2 * Rold2) / dt
            dMdt = (a0 * M + a1 * Mold + a2 * Mold2) / dt
        rhs = Q - 2 * np.pi * r * q + 2 * np.pi * r * w * rf * Rdot
        res = (dMdt[1:] - rhs[1:]) / Q
        Kres = (np.sqrt(np.pi * RR) * (Phi1 @ pp) - KIC) / KIC
        return np.concatenate([res, [Kres]])

    dt_prev = None
    Mm1 = Rm1 = None
    while t < T_END - 1e-9:
        dt = min(dtr * t, T_END - t)
        nxt = [x for x in out_times if x > t + 1e-9]
        if nxt and t + dt > nxt[0] - 1e-9:
            dt = nxt[0] - t
        _, Mold = fields(p, R)
        use2 = bdf2 and Mm1 is not None
        args = (Mold, R, dt, Mm1 if use2 else None, Rm1, dt_prev)
        x = np.concatenate([p / 1e6, [R / 10]])
        # predictor
        if Rm1 is not None and dt_prev:
            x[N] = (R + (R - Rm1) * dt / dt_prev) / 10
        for it in range(30):
            F = residual(x, *args)
            nrm = np.max(np.abs(F))
            if nrm < 1e-11:
                break
            J = np.empty((N + 1, N + 1))
            for k in range(N + 1):
                e = np.zeros(N + 1)
                e[k] = 1e-7 * max(1.0, abs(x[k]))
                J[:, k] = (residual(x + e, *args) - F) / e[k]
            dx = np.linalg.solve(J, -F)
            lam = 1.0
            while lam > 1e-3:
                xn = x + lam * dx
                if xn[N] > 0 and np.max(np.abs(residual(xn, *args))) < (1 - 0.3 * lam) * nrm + 1e-12:
                    break
                lam *= 0.5
            x = xn
        else:
            raise RuntimeError(f"Newton failed at t={t}, res={nrm}")
        Mm1, Rm1 = Mold, R
        p, R = x[:N] * 1e6, x[N] * 10
        t += dt
        dt_prev = dt
        if any(abs(t - o) < 1e-9 for o in out_times):
            w0 = R / Ep * (G["W0"] @ p)
            hist.append((t, R, w0, p.copy()))
            if verbose:
                print(f"t={t:8.2f} R={R:.4f} w0={w0*1e3:.5f}mm p(src cell)={p[0]/1e6:.5f}MPa")
    return G, hist


def probe(G, R, p, r, Ep):
    """Opening and net pressure at radii r (m) from a stored state."""
    rho = np.asarray(r, float) / R
    w = np.where(rho < 1, R / Ep * (G["Wmat"](np.minimum(rho, 1.0)) @ p), 0.0)
    pr = np.interp(rho, G["c"], p)
    return w, np.where(rho < 1, pr, np.nan)


if __name__ == "__main__":
    N, dtr, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    Ep = E / (1 - NU ** 2)
    times = [30.0 * k for k in range(1, 41)]
    G, hist = solve(N, dtr, Ep, out_times=times, verbose=True)
    radii = np.array([0.0, 10.0, 20.0, 20 * np.sqrt(2), np.hypot(20, 10)])
    W = np.zeros((len(hist), len(radii)))
    P = np.zeros_like(W)
    for i, (t, R, w0, p) in enumerate(hist):
        W[i], P[i] = probe(G, R, p, radii, Ep)
    np.savez(out, t=[h[0] for h in hist], R=[h[1] for h in hist], w0=[h[2] for h in hist],
             radii=radii, W=W, P=P, psrc=[h[3][0] for h in hist], N=N, dtr=dtr)
