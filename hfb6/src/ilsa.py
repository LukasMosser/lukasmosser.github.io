"""Planar 3D hydraulic fracture simulator: implicit level set algorithm (ILSA)
with a universal toughness-viscosity tip asymptote, piecewise-constant
displacement-discontinuity elasticity (optionally corrected for elastic
layering), finite-volume lubrication, and Newton coupling.

Half domain x >= 0 (mirror symmetry about x = 0).  Cells are squares of size
h with edges on x = 0.  Unknowns per time step: openings in channel cells and
fluid pressures in tip cells; tip-cell openings come from the asymptote.
"""
import time
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from tip import TipAsymptote
from fmm import signed_distance_from

SQ = np.sqrt


class Problem:
    """Physical parameters.  layer_of(z) -> index into E, nu arrays."""

    def __init__(self, E, nu, zif, KIc, mu, sigma, Q_of_t):
        self.E = np.atleast_1d(np.asarray(E, float))
        self.nu = np.atleast_1d(np.asarray(nu, float))
        self.zif = np.asarray(zif, float)  # interface z positions (ascending)
        self.KIc = KIc
        self.mu = mu
        self.sigma = sigma
        self.Q_of_t = Q_of_t
        self.Ep_layers = self.E / (1 - self.nu ** 2)
        self.Kp = 4 * SQ(2 / np.pi) * KIc
        self.mup = 12 * mu

    def layer(self, z):
        return np.searchsorted(self.zif, z)  # 0 = lowest layer

    def Ep(self, z):
        return self.Ep_layers[self.layer(z)]


class Mesh:
    def __init__(self, h, nx, zlo, nz):
        self.h, self.nx, self.zlo, self.nz = h, nx, zlo, nz
        self.xc = (np.arange(nx) + 0.5) * h
        self.zc = zlo + (np.arange(nz) + 0.5) * h
        X, Z = np.meshgrid(self.xc, self.zc, indexing="ij")
        self.X, self.Z = X.ravel(), Z.ravel()
        self.N = nx * nz
        I, K = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
        self.I, self.K = I.ravel(), K.ravel()
        # neighbour edges (undirected): x-direction and z-direction
        idx = np.arange(self.N).reshape(nx, nz)
        ex = np.stack([idx[:-1, :].ravel(), idx[1:, :].ravel()], 1)
        ez = np.stack([idx[:, :-1].ravel(), idx[:, 1:].ravel()], 1)
        self.edges = np.concatenate([ex, ez])

    def grid(self, v):
        return v.reshape(self.nx, self.nz)


def build_elasticity(mesh, prob, fe=None, verbose=True):
    """Dense elasticity matrix (Pa per m of opening) on all mesh cells, folded
    about x = 0.  Rows scaled by the receiver's E'; optional FE layering
    correction from fe (dict from run_fe25d)."""
    from dd_kernel import rect_kernel_unit
    h = mesh.h
    N = mesh.N
    t0 = time.time()
    Eprow = prob.Ep(mesh.Z)
    Kmat = np.empty((N, N))
    if fe is not None:
        zc_fe = fe["zc"]
        kz = np.searchsorted(zc_fe, mesh.zc - 1e-9)
        assert np.allclose(zc_fe[kz], mesh.zc), "FE correction grid mismatch"
        Tl = fe["layered"]  # (S, ix, k)
        names = [n for n in fe.files if n.startswith("hom_")]
        # map layer index -> homogeneous table (by E value)
        homs = []
        for L in range(len(prob.E)):
            name = [n for n in names if n.startswith(f"hom_E{prob.E[L]/1e9:g}_")][0]
            homs.append(fe[name])
        nrec = Tl.shape[1]
        layer_row = prob.layer(mesh.Z)
    blk = 2000
    for r0 in range(0, N, blk):
        r = slice(r0, min(N, r0 + blk))
        dxm = mesh.X[r, None] - mesh.X[None, :]
        dxp = mesh.X[r, None] + mesh.X[None, :]
        dz = mesh.Z[r, None] - mesh.Z[None, :]
        Kmat[r] = Eprow[r, None] * (rect_kernel_unit(dxm, dz, h, h) + rect_kernel_unit(dxp, dz, h, h))
        if fe is not None:
            ii = mesh.I[r, None]
            jj = mesh.I[None, :]
            im = np.abs(ii - jj)
            ip = ii + jj + 1
            krow = kz[mesh.K[r]][:, None]
            kcol = kz[mesh.K][None, :]
            C = np.zeros((r.stop - r.start, N))
            for L in range(len(prob.E)):
                rows = layer_row[r] == L
                if not rows.any():
                    continue
                D = Tl - homs[L]  # correction table (S, ix, k)
                for ixs in (im, ip):
                    ok = ixs[rows] < nrec
                    val = np.zeros(ok.shape)
                    sidx = np.broadcast_to(kcol, ixs.shape)[rows]
                    kidx = np.broadcast_to(krow, ixs.shape)[rows]
                    val[ok] = D[sidx[ok], ixs[rows][ok], kidx[ok]]
                    C[rows] += val
            Kmat[r] += C
    if verbose:
        print(f"  elasticity matrix {N}x{N} built in {time.time()-t0:.1f}s", flush=True)
    return Kmat


class ILSA:
    def __init__(self, mesh, prob, Kmat, src_cells, cfl=0.5, verbose=True):
        self.m, self.p, self.Kmat = mesh, prob, Kmat
        self.tip = TipAsymptote()
        self.src_cells = np.asarray(src_cells)
        self.cfl = cfl
        self.verbose = verbose
        self.Ep_cell = prob.Ep(mesh.Z)
        self.stats = dict(steps=0, dt_min=np.inf, dt_max=0.0, newton=0, front_it=0,
                          rejected=0)
        self.t = 0.0

    # ------------------------------------------------------------ geometry
    def gradient(self, phi):
        m = self.m
        g = m.grid(phi)
        gp = np.pad(g, ((1, 1), (1, 1)), mode="edge")
        gp[0, :] = gp[1, :]  # mirror about x = 0
        gx = (gp[2:, 1:-1] - gp[:-2, 1:-1]) / (2 * m.h)
        gz = (gp[1:-1, 2:] - gp[1:-1, :-2]) / (2 * m.h)
        # one-sided where the central difference straddles a kink is not
        # treated; normalise
        nrm = np.maximum(np.hypot(gx, gz), 1e-12)
        return (gx / nrm).ravel(), (gz / nrm).ravel()

    def classify(self, phi):
        """Return channel mask, tip mask, ribbon mask, normals and corner
        distances (inside positive) from the local planar front."""
        m = self.m
        h = m.h
        gx, gz = self.gradient(phi)
        # max / min of planar phi over the cell corners
        ext = (np.abs(gx) + np.abs(gz)) * h / 2
        phimin = phi - ext
        phimax = phi + ext
        channel = phimax < 0
        tip = (phimin < 0) & ~channel
        # ribbon: channel cells with a tip 4-neighbour
        T = m.grid(tip)
        nb = np.zeros_like(T)
        nb[1:, :] |= T[:-1, :]
        nb[:-1, :] |= T[1:, :]
        nb[:, 1:] |= T[:, :-1]
        nb[:, :-1] |= T[:, 1:]
        ribbon = channel & nb.ravel()
        return channel, tip, ribbon, gx, gz

    def tip_widths(self, phi, tipmask, gx, gz, V, Ep):
        """Cell-averaged asymptotic width in tip cells (planar front)."""
        h = self.m.h
        s0 = -phi[tipmask]  # distance from front at cell centre (inside +)
        a = -gx[tipmask]  # inward normal
        b = -gz[tipmask]
        Kp, mup = self.p.Kp, self.p.mup
        W2 = lambda s: self.tip.W2(s, V, Kp, Ep, mup)
        W1 = lambda s: self.tip.W1(s, V, Kp, Ep, mup)
        ab = a * b
        out = np.zeros(len(s0))
        big = np.abs(ab) > 1e-4
        sc = lambda dx, dz: s0 + a * dx + b * dz
        hh = h / 2
        G = (W2(sc(hh, hh)) - W2(sc(-hh, hh)) - W2(sc(hh, -hh)) + W2(sc(-hh, -hh)))
        out[big] = (G / np.where(big, ab, 1))[big]
        # nearly axis-aligned fronts: 1D integral along the dominant direction
        ax = ~big & (np.abs(a) >= np.abs(b))
        out[ax] = (h * (W1(sc(hh, 0)) - W1(sc(-hh, 0))) / np.where(ax, a, 1))[ax]
        az = ~big & ~ax
        out[az] = (h * (W1(sc(0, hh)) - W1(sc(0, -hh))) / np.where(az, b, 1))[az]
        return np.maximum(out / h ** 2, 0.0)

    # --------------------------------------------------------- EHD solve
    def solve_ehd(self, w_old, w_guess, chan, tipm, wtip, dt, Qcell, tol=1e-9, maxit=40):
        """Newton solve for channel widths and tip pressures."""
        m = self.m
        h = m.h
        A = np.where(chan | tipm)[0]
        nA = len(A)
        pos = -np.ones(m.N, int)
        pos[A] = np.arange(nA)
        isC = chan[A]
        Cl = np.where(isC)[0]  # local indices of channel cells
        Tl = np.where(~isC)[0]
        # edges inside the active set
        e = m.edges
        ok = (pos[e[:, 0]] >= 0) & (pos[e[:, 1]] >= 0)
        ea = pos[e[ok, 0]]
        eb = pos[e[ok, 1]]
        KAA = self.Kmat[np.ix_(A, A)]
        KCA = KAA[Cl]
        w = w_guess[A].copy()
        w[~isC] = wtip[A][~isC]
        wo = w_old[A]
        Q = Qcell[A]
        pT = np.zeros(len(Tl))
        # initial tip pressures: elastic estimate
        p = np.empty(nA)
        p[Cl] = KCA @ w
        p[Tl] = KAA[Tl] @ w
        pT = p[Tl].copy()
        mup = self.p.mup
        wscale = max(np.max(w), 1e-12)
        for it in range(maxit):
            p[Cl] = KCA @ w
            p[Tl] = pT
            we = 0.5 * (w[ea] + w[eb])
            we = np.maximum(we, 1e-4 * wscale)  # floor keeps empty tip cells solvable
            k = we ** 3 / mup  # square cells: h/h = 1
            flux = k * (p[eb] - p[ea])  # from b to a
            div = np.zeros(nA)
            np.add.at(div, ea, flux)
            np.add.at(div, eb, -flux)
            R = h ** 2 * (w - wo) / dt - div - Q
            res = np.max(np.abs(R)) * dt / h ** 2 / (np.max(np.abs(w)) + 1e-30)
            if res < tol and it > 0:
                break
            # Jacobian (sparse lubrication Laplacian times dense elasticity)
            Ls = sp.coo_matrix((np.concatenate([k, k, -k, -k]),
                                (np.concatenate([ea, eb, ea, eb]), np.concatenate([eb, ea, ea, eb]))),
                               shape=(nA, nA)).tocsc()
            J = np.empty((nA, nA))
            J[:, Cl] = -(Ls[:, Cl] @ KCA[:, Cl])
            J[:, Tl] = -Ls[:, Tl].toarray()
            J[Cl, Cl] += h ** 2 / dt
            # conductivity derivative: dk/dw = 3 we^2/(2 mup) w.r.t. both ends
            dk = 1.5 * we ** 2 / mup
            dp = p[eb] - p[ea]
            v = dk * dp
            Dm = sp.coo_matrix((np.concatenate([v, v, -v, -v]),
                                (np.concatenate([ea, ea, eb, eb]), np.concatenate([ea, eb, ea, eb]))),
                               shape=(nA, nA)).tocsc()
            J[:, Cl] -= Dm[:, Cl].toarray()
            # the channel-pressure dependence on tip widths is fixed (no column)
            cs = 1.0 / np.maximum(np.max(np.abs(J), axis=0), 1e-300)  # column equilibration
            dx = sla.solve(J * cs[None, :], -R, check_finite=False) * cs
            lam = 1.0
            wC = w[Cl]
            dwC = dx[Cl]
            neg = wC + dwC < 0
            if neg.any():
                lam = min(1.0, 0.9 * np.min(wC[neg] / -dwC[neg]))
            w[Cl] = wC + lam * dwC
            pT = pT + lam * dx[Tl]
            self.stats["newton"] += 1
        else:
            if self.verbose:
                print(f"    newton not converged res={res:.2e}")
        wf = np.zeros(m.N)
        wf[A] = w
        pf = np.full(m.N, np.nan)
        p[Cl] = KCA @ w
        p[Tl] = pT
        pf[A] = p
        return wf, pf, res

    # ------------------------------------------------------- ribbon inversion
    def invert_ribbon(self, wr, s_old, dt, Ep):
        """Solve w_asym(s, V=(s-s_old)/dt) = wr for s >= max(s_old, 0)."""
        Kp, mup = self.p.Kp, self.p.mup
        f = lambda s: self.tip.width(s, np.maximum((s - s_old) / dt, 0.0), Kp, Ep, mup) - wr
        lo = np.maximum(s_old, 1e-9)
        arrested = f(lo) >= 0
        hi = lo + self.m.h
        for _ in range(60):
            bad = f(hi) < 0
            if not bad.any():
                break
            hi = np.where(bad, lo + 2 * (hi - lo), hi)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fm = f(mid)
            lo = np.where(fm < 0, mid, lo)
            hi = np.where(fm < 0, hi, mid)
        s = 0.5 * (lo + hi)
        s = np.where(arrested, lo, s)
        return s

    # ------------------------------------------------------------ stepping
    def init_radial(self, R0, t0, w_profile):
        m = self.m
        r = np.hypot(m.X, m.Z)
        self.phi = r - R0
        self.w = np.where(r < R0, w_profile(r), 0.0)
        self.t = t0
        self.V = np.zeros(m.N)
        ch, tp, rb, gx, gz = self.classify(self.phi)
        Ep = self.Ep_cell[tp]
        self.w[tp] = self.tip_widths(self.phi, tp, gx, gz, 1e-12, Ep)
        # renormalise to the injected volume
        Vinj = self.injected(t0)
        self.w *= Vinj / (2 * m.h ** 2 * self.w.sum())
        self.p_fluid = np.full(m.N, np.nan)

    def injected(self, t, n=2000):
        ts = np.linspace(0, t, n)
        return np.trapezoid([self.p.Q_of_t(x) for x in ts], ts)

    def step(self, dt, phi_guess=None, max_front=40, tol_front=1e-3):
        m = self.m
        h = m.h
        t1 = self.t + dt
        Qtot = self.injected(t1) - self.injected(self.t)
        Qcell = np.zeros(m.N)
        Qcell[self.src_cells] = 0.5 * Qtot / dt / len(self.src_cells)  # half model
        phi = (self.phi - self.V * dt) if phi_guess is None else phi_guess.copy()
        w_guess = self.w.copy()
        hist = []
        for it in range(max_front):
            ch, tp, rb, gx, gz = self.classify(phi)
            Vt = np.maximum((self.phi - phi) / dt, 0.0)
            wtip = np.zeros(m.N)
            wtip[tp] = self.tip_widths(phi, tp, gx, gz, Vt[tp], self.Ep_cell[tp])
            w_new, p_new, res = self.solve_ehd(self.w, w_guess, ch, tp, wtip, dt, Qcell)
            # ribbon inversion
            s_old = -self.phi[rb]
            s_new = self.invert_ribbon(w_new[rb], s_old, dt, self.Ep_cell[rb])
            phi_new = signed_distance_from(m.grid(rb), m.grid(self._scatter(rb, -s_new)),
                                           m.grid(ch), h).ravel()
            dphi = np.max(np.abs(phi_new - phi)[tp | rb]) / h if (tp | rb).any() else 0
            hist.append(dphi)
            self.stats["front_it"] += 1
            w_guess = w_new
            if dphi < tol_front:
                phi = phi_new
                break
            # relaxation if oscillating
            relax = 1.0 if it < 8 else 0.5
            phi = relax * phi_new + (1 - relax) * phi
        else:
            if self.verbose:
                print(f"    front not converged after {max_front} its, last dphi={hist[-1]:.2e}")
            return False, hist
        # accept with final classification consistent with phi
        ch, tp, rb, gx, gz = self.classify(phi)
        Vt = np.maximum((self.phi - phi) / dt, 0.0)
        wtip = np.zeros(m.N)
        wtip[tp] = self.tip_widths(phi, tp, gx, gz, Vt[tp], self.Ep_cell[tp])
        w_new, p_new, res = self.solve_ehd(self.w, w_new, ch, tp, wtip, dt, Qcell)
        # front velocity field for the next trial (extend from front cells)
        Vf = (self.phi - phi) / dt
        band = tp | rb
        self.V = self._extend(Vf, band)
        self.phi, self.w, self.p_fluid = phi, w_new, p_new
        self.chan, self.tipm, self.rib = ch, tp, rb
        self.Vtip = Vt
        self.t = t1
        st = self.stats
        st["steps"] += 1
        st["dt_min"] = min(st["dt_min"], dt)
        st["dt_max"] = max(st["dt_max"], dt)
        return True, hist

    def _scatter(self, mask, vals):
        out = np.zeros(self.m.N)
        out[mask] = vals
        return out

    def _extend(self, Vf, band):
        from scipy.spatial import cKDTree
        m = self.m
        pts = np.stack([m.X[band], m.Z[band]], 1)
        if len(pts) == 0:
            return np.zeros(m.N)
        tree = cKDTree(pts)
        d, j = tree.query(np.stack([m.X, m.Z], 1), k=min(4, len(pts)))
        vals = Vf[band][j]
        wts = 1 / (d + 1e-6)
        return np.maximum((vals * wts).sum(1) / wts.sum(1), 0.0)

    def front_speed(self):
        b = self.tipm | self.rib
        return np.max(self.V[b]) if b.any() else 0.0
