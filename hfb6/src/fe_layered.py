"""3D finite-element computation of the fracture-plane stiffness operator of a
layered elastic medium (layers bounded by planes z = const, crack in y = 0).

By symmetry about y = 0 only the half space y >= 0 is modelled, with
  * u_y prescribed on the whole plane y = 0 (w/2 on the crack, 0 elsewhere),
  * zero shear traction on y = 0 (u_x, u_z free),
so the nodal reaction forces on y = 0 give the normal traction produced by an
opening distribution.  The medium is invariant in x, hence the response to a
unit nodal opening at (0, z') only depends on (x - x', z, z'); the source is
placed on the plane x = 0 and the model uses mirror symmetry (u_x = 0 on
x = 0).  Far boundaries are clamped.

Structured tensor-product mesh of trilinear (Q1) hexahedra.  Elements that
straddle a material interface are integrated exactly over each sub-box.
"""
import time
import numpy as np
import numba as nb
import scipy.sparse as sp

GP = np.array([-1.0, 1.0]) / np.sqrt(3.0)


def graded_axis(core, h_core, far, ratio):
    """Append geometrically growing spacings beyond the core nodes up to `far`."""
    out = list(core)
    s = h_core
    x = core[-1]
    while x < far:
        s *= ratio
        x += s
        out.append(x)
    return np.array(out)


def iso_D(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * mu
    D[3, 3] = D[4, 4] = D[5, 5] = mu
    return D


def box_stiffness(dx, dy, dz, zsplits):
    """Element stiffness of a box [0,dx]x[0,dy]x[0,dz].
    zsplits: list of (zeta0, zeta1, D) sub-intervals in reference coordinate
    zeta in [-1, 1] with their constitutive matrices."""
    Ke = np.zeros((24, 24))
    sgn = np.array([[ix * 2 - 1, iy * 2 - 1, iz * 2 - 1]
                    for iz in (0, 1) for iy in (0, 1) for ix in (0, 1)], float)
    for (z0, z1, D) in zsplits:
        zc, zh = 0.5 * (z0 + z1), 0.5 * (z1 - z0)
        for xi in GP:
            for eta in GP:
                for g in GP:
                    zeta = zc + zh * g
                    w = zh  # weights 1*1*1 times sub-interval jacobian
                    dN = np.empty((8, 3))
                    dN[:, 0] = sgn[:, 0] * (1 + eta * sgn[:, 1]) * (1 + zeta * sgn[:, 2]) / 8 * 2 / dx
                    dN[:, 1] = sgn[:, 1] * (1 + xi * sgn[:, 0]) * (1 + zeta * sgn[:, 2]) / 8 * 2 / dy
                    dN[:, 2] = sgn[:, 2] * (1 + xi * sgn[:, 0]) * (1 + eta * sgn[:, 1]) / 8 * 2 / dz
                    B = np.zeros((6, 24))
                    for a in range(8):
                        B[0, 3 * a] = dN[a, 0]
                        B[1, 3 * a + 1] = dN[a, 1]
                        B[2, 3 * a + 2] = dN[a, 2]
                        B[3, 3 * a] = dN[a, 1]; B[3, 3 * a + 1] = dN[a, 0]
                        B[4, 3 * a + 1] = dN[a, 2]; B[4, 3 * a + 2] = dN[a, 1]
                        B[5, 3 * a] = dN[a, 2]; B[5, 3 * a + 2] = dN[a, 0]
                    Ke += B.T @ D @ B * w * (dx * dy * dz / 8)
    return Ke


@nb.njit(cache=True)
def csr_pattern(nx, ny, nz):
    nn = nx * ny * nz
    counts = np.zeros(3 * nn + 1, np.int64)
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = 0
                for dk in range(-1, 2):
                    for dj in range(-1, 2):
                        for di in range(-1, 2):
                            if 0 <= i + di < nx and 0 <= j + dj < ny and 0 <= k + dk < nz:
                                c += 1
                n = i + nx * (j + ny * k)
                for cc in range(3):
                    counts[3 * n + cc + 1] = 3 * c
    indptr = np.cumsum(counts)
    indices = np.empty(indptr[-1], np.int64)
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                n = i + nx * (j + ny * k)
                pos = 0
                cols = np.empty(81, np.int64)
                for dk in range(-1, 2):
                    for dj in range(-1, 2):
                        for di in range(-1, 2):
                            if 0 <= i + di < nx and 0 <= j + dj < ny and 0 <= k + dk < nz:
                                m = (i + di) + nx * ((j + dj) + ny * (k + dk))
                                for cc in range(3):
                                    cols[pos] = 3 * m + cc
                                    pos += 1
                for cc in range(3):
                    r = 3 * n + cc
                    indices[indptr[r]:indptr[r + 1]] = cols[:pos]
    return indptr, indices


@nb.njit(cache=True)
def assemble(nx, ny, nz, indptr, indices, etype, Kes):
    data = np.zeros(indices.shape[0])
    loc = np.empty(8, np.int64)
    for k in range(nz - 1):
        for j in range(ny - 1):
            for i in range(nx - 1):
                e = i + (nx - 1) * (j + (ny - 1) * k)
                Ke = Kes[etype[e]]
                a = 0
                for iz in range(2):
                    for iy in range(2):
                        for ix in range(2):
                            loc[a] = (i + ix) + nx * ((j + iy) + ny * (k + iz))
                            a += 1
                for a in range(8):
                    for ca in range(3):
                        r = 3 * loc[a] + ca
                        s0 = indptr[r]
                        s1 = indptr[r + 1]
                        for b in range(8):
                            for cb in range(3):
                                col = 3 * loc[b] + cb
                                lo = s0
                                hi = s1 - 1
                                while lo < hi:
                                    mid = (lo + hi) // 2
                                    if indices[mid] < col:
                                        lo = mid + 1
                                    else:
                                        hi = mid
                                data[lo] += Ke[3 * a + ca, 3 * b + cb]
    return data


class LayeredFE:
    def __init__(self, xs, ys, zs, layers):
        """layers: list of (zlo, zhi, E, nu) covering the z range."""
        self.xs, self.ys, self.zs = xs, ys, zs
        self.nx, self.ny, self.nz = len(xs), len(ys), len(zs)
        self.layers = layers
        dxs, dys, dzs = np.diff(xs), np.diff(ys), np.diff(zs)
        # element types: unique (dx, dy, dz, material split) combos
        keys = {}
        Kes = []
        ne = (self.nx - 1) * (self.ny - 1) * (self.nz - 1)
        etype = np.empty(ne, np.int64)
        # per z-slab split description
        slab = []
        for k in range(self.nz - 1):
            z0, z1 = zs[k], zs[k + 1]
            parts = []
            for (zlo, zhi, E, nu) in layers:
                a, b = max(z0, zlo), min(z1, zhi)
                if b > a + 1e-12:
                    parts.append((round(2 * (a - z0) / (z1 - z0) - 1, 12),
                                  round(2 * (b - z0) / (z1 - z0) - 1, 12), E, nu))
            slab.append(tuple(parts))
        idx = np.arange(ne)
        I = idx % (self.nx - 1)
        J = (idx // (self.nx - 1)) % (self.ny - 1)
        Kz = idx // ((self.nx - 1) * (self.ny - 1))
        # unique combos
        dxr = np.round(dxs, 9); dyr = np.round(dys, 9); dzr = np.round(dzs, 9)
        combo = {}
        for e in range(ne):
            key = (dxr[I[e]], dyr[J[e]], dzr[Kz[e]], slab[Kz[e]])
            t = combo.get(key)
            if t is None:
                t = len(Kes)
                combo[key] = t
                parts = [(p0, p1, iso_D(E, nu)) for (p0, p1, E, nu) in key[3]]
                Kes.append(box_stiffness(key[0], key[1], key[2], parts))
            etype[e] = t
        self.Kes = np.array(Kes)
        self.etype = etype
        t0 = time.time()
        indptr, indices = csr_pattern(self.nx, self.ny, self.nz)
        data = assemble(self.nx, self.ny, self.nz, indptr, indices, etype, self.Kes)
        nd = 3 * self.nx * self.ny * self.nz
        self.K = sp.csr_matrix((data, indices, indptr), shape=(nd, nd))
        self.t_assemble = time.time() - t0

    def node(self, i, j, k):
        return i + self.nx * (j + self.ny * k)


def plane_response(fe, src_k, x_core_n, z_core_k, verbose=True):
    """Unit nodal opening (u_y = 1/2) at plane node (i=0, j=0, k) for k in
    src_k.  Returns R[s, i, kk] = full-model normal force (N per unit opening,
    E in Pa) at plane node (i, 0, z_core_k[kk]), i < x_core_n."""
    import pypardiso
    nx, ny, nz = fe.nx, fe.ny, fe.nz
    nd = 3 * nx * ny * nz
    fixed = np.zeros(nd, bool)
    I, J, Kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    nodes = (I + nx * (J + ny * Kk))
    # plane y=0: u_y prescribed
    fixed[3 * nodes[:, 0, :].ravel() + 1] = True
    # symmetry x=0: u_x = 0
    fixed[3 * nodes[0, :, :].ravel() + 0] = True
    # clamped far boundaries
    for far in (nodes[-1, :, :], nodes[:, -1, :], nodes[:, :, 0], nodes[:, :, -1]):
        for c in range(3):
            fixed[3 * far.ravel() + c] = True
    free = np.where(~fixed)[0]
    K = fe.K
    t0 = time.time()
    Kff = K[free][:, free]
    Kff_u = sp.triu(Kff, format="csr")
    solver = pypardiso.PyPardisoSolver(mtype=2)
    solver.set_iparm(2, 3)  # parallel nested dissection
    solver.factorize(Kff_u)
    if verbose:
        print(f"  factorized {len(free)} dofs in {time.time()-t0:.1f}s", flush=True)
    # receiver dofs: plane u_y in core
    rec_nodes = nodes[:x_core_n, 0, :][:, z_core_k]  # (x_core_n, nzc)
    rec_dofs = 3 * rec_nodes + 1
    Kr = K[rec_dofs.ravel()]  # rows
    Krf = Kr[:, free]
    src_dofs = 3 * nodes[0, 0, src_k] + 1
    R = np.zeros((len(src_k), x_core_n, len(z_core_k)))
    chunk = 32
    for c0 in range(0, len(src_k), chunk):
        sd = src_dofs[c0:c0 + chunk]
        Bf = -(K[free][:, sd].toarray()) * 0.5
        Uf = solver.solve(Kff_u, Bf)
        if Uf.ndim == 1:
            Uf = Uf[:, None]
        F = Krf @ Uf + Kr[:, sd].toarray() * 0.5
        R[c0:c0 + len(sd)] = F.T.reshape(len(sd), x_core_n, len(z_core_k))
        if verbose:
            print(f"  solved sources {c0}-{c0+len(sd)} t={time.time()-t0:.1f}s", flush=True)
    # half model -> full model: nodes on x=0 carry half the tributary area
    R[:, 0, :] *= 2.0
    solver.free_memory(everything=True)
    return R
