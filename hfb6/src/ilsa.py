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

    def Ep_segment_arith(self, za, zb):
        """Length-weighted arithmetic mean of E' over [za, zb] (stiffness average);
        used only as a model-form sensitivity alternative to Ep_segment."""
        za, zb = np.broadcast_arrays(np.asarray(za, float), np.asarray(zb, float))
        lo, hi = np.minimum(za, zb), np.maximum(za, zb)
        L = hi - lo
        acc = np.zeros(lo.shape)
        edges = np.concatenate([[-np.inf], self.zif, [np.inf]])
        for k in range(len(self.Ep_layers)):
            acc += np.clip(np.minimum(hi, edges[k + 1]) - np.maximum(lo, edges[k]), 0, None) * self.Ep_layers[k]
        point = L < 1e-12
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(point, self.Ep(lo), acc / np.where(point, 1, L))

    def Ep_segment(self, za, zb):
        """Length-weighted harmonic mean of E' over z in [za, zb] (compliance
        average); reduces to E'(za) when za == zb."""
        za, zb = np.broadcast_arrays(np.asarray(za, float), np.asarray(zb, float))
        lo, hi = np.minimum(za, zb), np.maximum(za, zb)
        L = hi - lo
        comp = np.zeros(lo.shape)
        edges = np.concatenate([[-np.inf], self.zif, [np.inf]])
        for k in range(len(self.Ep_layers)):
            seg = np.clip(np.minimum(hi, edges[k + 1]) - np.maximum(lo, edges[k]), 0, None)
            comp += seg / self.Ep_layers[k]
        point = L < 1e-12
        with np.errstate(invalid="ignore", divide="ignore"):
            out = np.where(point, self.Ep(lo), L / np.where(point, 1, comp))
        return out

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


def build_elasticity(mesh, prob, fe=None, verbose=True, symmetrize=False):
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
    if fe is not None and symmetrize:
        # NOT used: reciprocity holds for Galerkin, not for centre collocation across
        # a modulus jump.  The plane-strain check against an independent P2 FE
        # solution (tests/plane_strain_check.py) shows that symmetrizing creates
        # 4-6% errors in the cells adjacent to an interface that do not vanish with
        # refinement, whereas the one-sided (receiver-row) operator is as accurate
        # as the homogeneous constant-DD discretization.
        Kmat += Kmat.T
        Kmat *= 0.5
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
        self.tol_front = 1e-3      # front fixed-point tolerance (fraction of h)
        self.newton_tol = 1e-9     # EHD Newton tolerance (relative width residual)
        self.ep_mode = "segment"   # E' used in the tip asymptote: segment | cell | front
        self.energy_cb = None      # optional per-step callback(sim, dt) for diagnostics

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
    def solve_ehd(self, w_old, w_guess, chan, tipm, wtip, dt, Qcell, tol=None, maxit=60):
        """Newton solve for channel widths and tip pressures."""
        tol = self.newton_tol if tol is None else tol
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
        ok_flag = False

        def residual(w, pT):
            p = np.empty(nA)
            p[Cl] = KCA @ w
            p[Tl] = pT
            we = np.maximum(0.5 * (w[ea] + w[eb]), 1e-4 * wscale)  # floor keeps empty tip cells solvable
            k = we ** 3 / mup  # square cells: h/h = 1
            flux = k * (p[eb] - p[ea])  # from b to a
            div = np.zeros(nA)
            np.add.at(div, ea, flux)
            np.add.at(div, eb, -flux)
            R = h ** 2 * (w - wo) / dt - div - Q
            return R, p, we, k

        def rnorm(R):
            return np.max(np.abs(R)) * dt / h ** 2 / wscale

        R, p, we, k = residual(w, pT)
        res = rnorm(R)
        res0 = res
        key = (hash(A.tobytes()), round(dt, 12))
        cache = getattr(self, "_lu_cache", None)
        if cache is not None and cache[0] == key:
            lu, cs, contraction = cache[1], cache[2], 0.0   # reuse factors from previous front iteration
        else:
            lu, contraction = None, 1.0
        for it in range(maxit):
            if res < tol and it > 0:
                ok_flag = True
                break
            # Jacobian (sparse lubrication Laplacian times dense elasticity);
            # chord iterations reuse the LU factors while convergence is fast
            fresh = lu is None or contraction > 0.25
            if fresh:
                Ls = sp.coo_matrix((np.concatenate([k, k, -k, -k]),
                                    (np.concatenate([ea, eb, ea, eb]), np.concatenate([eb, ea, ea, eb]))),
                                   shape=(nA, nA)).tocsc()
                J = np.empty((nA, nA))
                J[:, Cl] = -(Ls[:, Cl] @ KCA[:, Cl])
                J[:, Tl] = -Ls[:, Tl].toarray()
                J[Cl, Cl] += h ** 2 / dt
                dk = 1.5 * we ** 2 / mup * (0.5 * (w[ea] + w[eb]) > 1e-4 * wscale)
                v = dk * (p[eb] - p[ea])
                Dm = sp.coo_matrix((np.concatenate([v, v, -v, -v]),
                                    (np.concatenate([ea, ea, eb, eb]), np.concatenate([ea, eb, ea, eb]))),
                                   shape=(nA, nA)).tocsc()
                J[:, Cl] -= Dm[:, Cl].toarray()
                cs = 1.0 / np.maximum(np.max(np.abs(J), axis=0), 1e-300)  # column equilibration
                lu = sla.lu_factor(J * cs[None, :], check_finite=False)
                self._lu_cache = (key, lu, cs)
                self.stats["lu"] = self.stats.get("lu", 0) + 1
            dx = sla.lu_solve(lu, -R, check_finite=False) * cs
            wC = w[Cl]
            dwC = dx[Cl]
            lam = 1.0
            neg = wC + dwC <= 0
            if neg.any():
                lam = min(1.0, 0.5 * np.min(wC[neg] / -dwC[neg]))
            # backtracking on the residual norm
            decreased = False
            for ls in range(8):
                w_try = w.copy()
                w_try[Cl] = wC + lam * dwC
                pT_try = pT + lam * dx[Tl]
                R_t, p_t, we_t, k_t = residual(w_try, pT_try)
                res_t = rnorm(R_t)
                if res_t < res or res_t < tol:
                    decreased = True
                    break
                lam *= 0.5
            if not decreased:
                if not fresh:          # stale chord factors: rebuild the Jacobian and retry
                    lu = None
                    self.stats["chord_reset"] = self.stats.get("chord_reset", 0) + 1
                    continue
                if res_t > 2.0 * res:  # fresh Jacobian and no descent: give up (step is halved)
                    break
            contraction = res_t / max(res, 1e-300)
            w, pT, R, p, we, k, res = w_try, pT_try, R_t, p_t, we_t, k_t, res_t
            self.stats["newton"] += 1
            if it >= 25 and res > 1e-3 * res0 and res > 1e-4:
                break  # stagnating / diverging
        if not ok_flag and res < tol:
            ok_flag = True
        if not ok_flag and self.verbose:
            print(f"    newton failed res={res:.2e} (res0={res0:.2e})")
        self.newton_ok = ok_flag
        wf = np.zeros(m.N)
        wf[A] = w
        pf = np.full(m.N, np.nan)
        pf[A] = p
        return wf, pf, res

    # ------------------------------------------------------- ribbon inversion
    def invert_ribbon(self, wr, s_old, dt, Ep):
        """Solve w_asym(s, V=(s-s_old)/dt) = wr for s >= max(s_old, 0).
        Ep: array or callable Ep(s) (effective modulus between cell and front)."""
        Kp, mup = self.p.Kp, self.p.mup
        Ef = Ep if callable(Ep) else (lambda s: Ep)
        f = lambda s: self.tip.width(s, np.maximum((s - s_old) / dt, 0.0), Kp, Ef(s), mup) - wr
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

    def step(self, dt, phi_guess=None, max_front=40, tol_front=None):
        m = self.m
        h = m.h
        t1 = self.t + dt
        tol_front = self.tol_front if tol_front is None else tol_front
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
            wtip[tp] = self.tip_widths(phi, tp, gx, gz, Vt[tp], self.Ep_front(phi, gz, tp))
            w_guess = self._fill_guess(w_guess, phi, ch, tp, gx, gz, Vt)
            w_new, p_new, res = self.solve_ehd(self.w, w_guess, ch, tp, wtip, dt, Qcell)
            if not self.newton_ok:
                return False, hist + [np.inf]
            # ribbon inversion
            s_old = -self.phi[rb]
            zr, nzr = m.Z[rb], gz[rb]
            s_new = self.invert_ribbon(w_new[rb], s_old, dt, self._ep_ribbon(zr, nzr))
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
        wtip[tp] = self.tip_widths(phi, tp, gx, gz, Vt[tp], self.Ep_front(phi, gz, tp))
        w_new, p_new, res = self.solve_ehd(self.w, self._fill_guess(w_new, phi, ch, tp, gx, gz, Vt),
                                           ch, tp, wtip, dt, Qcell)
        if not self.newton_ok:
            return False, hist + [np.inf]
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
        if self.energy_cb is not None:
            self.energy_cb(self, dt)
        return True, hist

    def Ep_front(self, phi, gz, mask):
        """Plane-strain modulus at the closest front point x - phi grad(phi)
        (layer containing the tip), for cells in mask."""
        zc = self.m.Z[mask]
        zf = zc - phi[mask] * gz[mask]
        if self.ep_mode == "cell":
            return self.p.Ep(zc)
        if self.ep_mode == "front":
            return self.p.Ep(zf)
        if self.ep_mode == "arith":
            return self.p.Ep_segment_arith(zc, zf)
        return self.p.Ep_segment(zc, zf)

    def _ep_ribbon(self, zr, nzr):
        if self.ep_mode == "cell":
            return lambda sv: self.p.Ep(zr)
        if self.ep_mode == "front":
            return lambda sv: self.p.Ep(zr + sv * nzr)
        if self.ep_mode == "arith":
            return lambda sv: self.p.Ep_segment_arith(zr, zr + sv * nzr)
        return lambda sv: self.p.Ep_segment(zr, zr + sv * nzr)

    STATE_KEYS = ("phi", "w", "t", "V", "p_fluid", "chan", "tipm", "rib", "Vtip")

    def get_state(self):
        st = {k: getattr(self, k) for k in self.STATE_KEYS if hasattr(self, k)}
        st["stats"] = dict(self.stats)
        return st

    def set_state(self, st):
        for k in self.STATE_KEYS:
            if k in st:
                setattr(self, k, st[k])
        self.stats = dict(st["stats"])

    def _fill_guess(self, w_guess, phi, ch, tp, gx, gz, Vt):
        """Newly active channel cells (no width yet): start from the cell-average
        asymptotic width at their distance from the trial front."""
        need = ch & (w_guess <= 0)
        if need.any():
            w_guess = w_guess.copy()
            Vn = np.maximum(Vt[need], 1e-12)
            w_guess[need] = self.tip_widths(phi, need, gx, gz, Vn, self.Ep_front(phi, gz, need))
            w_guess[need] = np.maximum(w_guess[need], 1e-3 * max(w_guess.max(), 1e-12))
        return w_guess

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
