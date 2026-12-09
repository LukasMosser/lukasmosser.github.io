"""Fracture-plane stiffness of a z-layered elastic medium by a 3D Q1 finite-
element model that is uniform in x, solved mode-by-mode in x.

On a uniform x grid with mirror symmetry at x = 0 and x = Lx, the 3D FE
stiffness couples x-node planes only through translation-invariant blocks
(K_-, K_0, K_+).  Displacements u_y, u_z even in x and u_x odd are expanded as
    u_{y,z}(x_i) = sum_m a_m cos(theta_m i),   u_x(x_i) = sum_m b_m sin(theta_m i),
theta_m = pi m / N, which block-diagonalizes the discrete operator exactly:
    K(theta) = [[K0ee + 2 cos(theta) Kp_ee,  2 sin(theta) Kp_eo],
                [2 sin(theta) Kp_eo^T,       K0oo + 2 cos(theta) Kp_oo]].
Each mode is a small 2D (y, z) problem solved directly.

Boundary conditions: u_y prescribed on y = 0 (half opening), zero shear on
y = 0, clamped at y = Ly, z = z_min, z = z_max.
"""
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from fe_layered import LayeredFE, graded_axis


def overlap_weights(node_pos, c, h, hfe):
    """Fraction of each node's dual cell [x-hfe/2, x+hfe/2] inside [c-h/2, c+h/2]."""
    lo = np.maximum(node_pos - hfe / 2, c - h / 2)
    hi = np.minimum(node_pos + hfe / 2, c + h / 2)
    return np.clip(hi - lo, 0, None) / hfe


class ModalFE:
    def __init__(self, hfe, Lx, ys, zs, layers):
        self.hfe, self.ys, self.zs = hfe, ys, zs
        self.N = int(round(Lx / hfe))
        self.ny, self.nz = len(ys), len(zs)
        fe = LayeredFE(np.array([-hfe, 0.0, hfe]), ys, zs, layers)
        ny, nz = self.ny, self.nz
        J, Kk = np.meshgrid(np.arange(ny), np.arange(nz), indexing="ij")
        n2 = (J + ny * Kk).ravel()  # 2D node id ordering (j fastest)
        order = np.argsort(n2)
        jj, kk = J.ravel()[order], Kk.ravel()[order]

        def dofs(i, c):
            return 3 * (i + 3 * (jj + ny * kk)) + c

        mid_e = np.concatenate([dofs(1, 1), dofs(1, 2)])
        mid_o = dofs(1, 0)
        rgt_e = np.concatenate([dofs(2, 1), dofs(2, 2)])
        rgt_o = dofs(2, 0)
        lft_e = np.concatenate([dofs(0, 1), dofs(0, 2)])
        lft_o = dofs(0, 0)
        K = fe.K.tocsr()
        g = lambda r, c: K[r][:, c].tocsr()
        self.K0ee, self.K0oo = g(mid_e, mid_e), g(mid_o, mid_o)
        self.Kpee, self.Kpoo, self.Kpeo = g(mid_e, rgt_e), g(mid_o, rgt_o), g(mid_e, rgt_o)
        # consistency checks of the mirror structure
        assert abs(g(mid_e, mid_o)).max() < 1e-6 * abs(self.K0ee).max()
        assert abs(self.Kpee - g(mid_e, lft_e)).max() < 1e-6 * abs(self.K0ee).max()
        assert abs(self.Kpeo + g(mid_e, lft_o)).max() < 1e-6 * abs(self.K0ee).max()
        n2d = ny * nz
        self.n2d = n2d
        # even dofs: [u_y(0..n2d), u_z(0..n2d)], odd dofs: u_x(0..n2d); node id = j + ny k
        jn = np.arange(n2d) % ny
        kn = np.arange(n2d) // ny
        boundary = (jn == ny - 1) | (kn == 0) | (kn == nz - 1)
        plane = jn == 0
        fixed_e = np.concatenate([boundary | plane, boundary])  # u_y on plane + clamp
        fixed_o = boundary.copy()
        self.free_e = np.where(~fixed_e)[0]
        self.free_o = np.where(~fixed_o)[0]
        self.plane_nodes = np.where(plane)[0]  # u_y dof index == node id (first block)
        self.plane_k = kn[self.plane_nodes]  # z index of plane nodes

    def mode_matrix(self, theta, with_odd):
        c, s = np.cos(theta), np.sin(theta)
        Aee = self.K0ee + 2 * c * self.Kpee
        if not with_odd:
            return Aee.tocsc(), None
        Aoo = self.K0oo + 2 * c * self.Kpoo
        Aeo = 2 * s * self.Kpeo
        return sp.bmat([[Aee, Aeo], [Aeo.T, Aoo]], format="csc"), Aee.shape[0]

    def responses(self, src_profiles_z, x_profile, n_rec_x, verbose=True, nproc=4):
        """src_profiles_z: (S, nz_plane) prescribed u_y on plane nodes (z order of
        self.plane_k) for each source, with common x profile x_profile[i], i=0..N
        (even mirror).  Returns F[s, i, kz] plane normal forces for i < n_rec_x."""
        N = self.N
        S = src_profiles_z.shape[0]
        idx = np.arange(N + 1)
        theta = np.pi * idx / N
        # DCT-I synthesis matrix C[i, m] = cos(theta_m i); analysis by solve
        C = np.cos(np.outer(idx, theta))
        alpha = np.linalg.solve(C, x_profile)
        global _CTX
        _CTX = (self, theta, src_profiles_z, C[:n_rec_x] * alpha[None, :])
        import multiprocessing as mp
        chunks = [list(range(k, N + 1, nproc)) for k in range(nproc)]
        t0 = time.time()
        with mp.get_context("fork").Pool(nproc) as pool:
            parts = pool.map(_solve_modes, chunks)
        Fx = sum(parts)
        if verbose:
            print(f"    {N+1} modes, {S} sources: {time.time()-t0:.1f}s", flush=True)
        return Fx


def cell_kernel(mfe, h, zc_cells, n_rec_cells, verbose=True):
    """BEM-consistent cell kernel from the FE model: unit opening on the cell
    [-h/2, h/2] x [z'-h/2, z'+h/2]; traction at receiver cell centres
    (i h, z_c).  Returns T[s, i, k] (Pa per m of opening)."""
    hfe = mfe.hfe
    r = int(round(h / hfe))
    xn = np.arange(mfe.N + 1) * hfe
    xw = overlap_weights(xn, 0.0, h, hfe)  # even profile; mirror implied
    zp = mfe.zs[mfe.plane_k]
    prof = np.array([overlap_weights(zp, zc, h, hfe) for zc in zc_cells]) * 0.5
    n_rec_x = n_rec_cells * r + r
    F = mfe.responses(prof, xw * 1.0, n_rec_x, verbose)  # (S, ix, kz)
    # receivers: point collocation at the cell-centre node (consistent with
    # the BEM collocation; cell averaging of a hypersingular traction diverges)
    zcn = np.array([np.argmin(np.abs(zp - zc)) for zc in zc_cells])
    assert np.allclose(zp[zcn], zc_cells), "cell centres must be FE nodes"
    T = F[:, ::r, :][:, :n_rec_cells, :][:, :, zcn] / hfe ** 2
    return T


_CTX = None


def _solve_modes(ms):
    self, theta, prof, Cw = _CTX
    N = self.N
    n2d = self.n2d
    S = prof.shape[0]
    Fx = np.zeros((S, Cw.shape[0], len(self.plane_nodes)))
    for m in ms:
        with_odd = 0 < m < N
        A, ne = self.mode_matrix(theta[m], with_odd)
        free = np.concatenate([self.free_e, n2d * 2 + self.free_o]) if with_odd else self.free_e
        Ud = np.zeros((A.shape[0], S))
        Ud[self.plane_nodes, :] = prof.T
        rhs = -(A[free] @ Ud)
        lu = spla.splu(A[free][:, free].tocsc())
        U = Ud.copy()
        U[free] = lu.solve(np.asarray(rhs))
        F = (A[self.plane_nodes] @ U).T  # (S, nplane)
        Fx += Cw[:, m][None, :, None] * F[:, None, :]
    return Fx
