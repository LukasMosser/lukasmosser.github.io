"""Independent check of the hybrid layered elasticity operator in plane strain.

A crack x-invariant (plane strain), occupying z in [za, zb] across both
interfaces, loaded by uniform net pressure p0.  Compare openings from
  (A) the hybrid operator used by the simulator, restricted to its x-uniform
      mode: E'(receiver) * analytic 2D constant-DD kernel + FE correction from
      the same Q1 modal FE code (theta = 0 mode), at cell size h and FE size h/2,
  (B) an independent fine P2 finite-element solution (scikit-fem), with the
      crack faces loaded by p0 and u_y = 0 on the symmetry plane outside the crack.
Also (A0): analytic kernel with receiver-scaled E' but without FE correction.
Homogeneous versions of A and B isolate the constant-DD discretization error.

usage: plane_strain_check.py h [za zb]
"""
import sys
import os
import numpy as np
import scipy.sparse.linalg as spla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from fe25d import ModalFE, overlap_weights
from fe_layered import graded_axis

H = 10.0
LAY = [(-1e9, -H / 2, 15e9, 0.18), (-H / 2, H / 2, 25e9, 0.20), (H / 2, 1e9, 50e9, 0.25)]
HOM = [(-1e9, 1e9, 25e9, 0.20)]
p0 = 1e6
h = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
za, zb = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (-12.0, 15.0)
nc = int(round((zb - za) / h))
zc = za + (np.arange(nc) + 0.5) * h


def Ep_of(z, lay):
    for a, b, E, nu in lay:
        if a <= z < b:
            return E / (1 - nu ** 2)


# ------------------------------------------------ (A) hybrid operator, plane strain
def fe_theta0_table(lay, hfe, far=1000.0, ratio=1.3):
    """Mode-0 (plane-strain) FE traction table; far/ratio as in production (run_fe25d.py)."""
    r = int(round(h / hfe))
    core = za + hfe * np.arange(-6 * r, nc * r + 6 * r + 1)
    zs = np.concatenate([-graded_axis(-core[::-1], hfe, far, ratio)[::-1][:-len(core)],
                         graded_axis(core, hfe, far, ratio)])
    ys = graded_axis(np.arange(0, 3 * hfe + hfe / 2, hfe), hfe, far, ratio)
    m = ModalFE(hfe, 2 * hfe, ys, zs, lay)
    A, _ = m.mode_matrix(0.0, False)
    A = A.tocsr()
    zp = m.zs[m.plane_k]
    prof = np.array([overlap_weights(zp, c, h, hfe) for c in zc]) * 0.5   # half opening
    fr = m.free_e
    lu = spla.splu(A[fr][:, fr].tocsc())
    U = np.zeros((A.shape[0], nc))
    U[m.plane_nodes] = prof.T
    U[fr] = lu.solve(-(A[fr] @ U))
    F = (A[m.plane_nodes] @ U).T      # (src, plane node)
    zcn = np.array([np.argmin(np.abs(zp - c)) for c in zc])
    return F[:, zcn] / hfe / hfe      # traction (Pa per m opening), [src, rec]


def analytic2d(Ep_rows):
    d = zc[:, None] - zc[None, :]
    a = h / 2
    return Ep_rows[:, None] / (4 * np.pi) * (1 / (d + a) - 1 / (d - a))


hfe = h / int(os.environ.get("HFE_R", 2))
Tl = fe_theta0_table(LAY, hfe)
Th = {E: fe_theta0_table([(-1e9, 1e9, E, nu)], hfe) for (_, _, E, nu) in LAY}
Ep_rows = np.array([Ep_of(z, LAY) for z in zc])
E_rows = np.array([[E for a, b, E, nu in LAY if a <= z < b][0] for z in zc])
K0 = analytic2d(Ep_rows)
C = np.array([(Tl - Th[E_rows[k]])[:, k] for k in range(nc)])     # [rec, src]
Khyb = K0 + C
Ksym = 0.5 * (Khyb + Khyb.T)
asym = np.abs(Khyb - Khyb.T).max() / np.abs(np.diag(Khyb)).max()
w_hyb = np.linalg.solve(Ksym, np.full(nc, p0))
w_hyb_ns = np.linalg.solve(Khyb, np.full(nc, p0))
w_rowonly = np.linalg.solve(K0, np.full(nc, p0))
Ep_pay = 25e9 / (1 - 0.04)
w_hom_bem = np.linalg.solve(analytic2d(np.full(nc, Ep_pay)), np.full(nc, p0))


# ------------------------------------------------ (B) independent P2 FE (scikit-fem)
HF = float(os.environ.get("SKFEM_H", 0.05))


def skfem_opening(lay, hf=HF):
    from skfem import MeshTri, ElementVector, ElementTriP2, Basis, FacetBasis, \
        BilinearForm, LinearForm, asm, condense, solve
    from skfem.helpers import ddot, sym_grad, trace
    zcore = np.arange(za - 3, zb + 3 + hf / 2, hf)
    zs = np.concatenate([-graded_axis(-zcore[::-1], hf, 2000, 1.15)[::-1][:-len(zcore)],
                         graded_axis(zcore, hf, 2000, 1.15)])
    ys = graded_axis(np.arange(0, 2 + hf / 2, hf), hf, 2000, 1.15)
    for zi in (-H / 2, H / 2, za, zb):   # interfaces and crack tips must be mesh lines
        assert np.min(np.abs(zs - zi)) < 1e-9
    m = MeshTri.init_tensor(ys, zs)    # coordinate 0 = y, coordinate 1 = z
    e = ElementVector(ElementTriP2())
    ib = Basis(m, e, intorder=4)

    def lame(z):
        E = np.select([z < -H / 2, z < H / 2], [lay[0][2], lay[min(1, len(lay) - 1)][2]],
                      lay[-1][2]) if len(lay) == 3 else np.full(z.shape, lay[0][2])
        nu = np.select([z < -H / 2, z < H / 2], [lay[0][3], lay[1][3]], lay[2][3]) \
            if len(lay) == 3 else np.full(z.shape, lay[0][3])
        return E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))

    @BilinearForm
    def a(u, v, w):
        lam, mu = lame(w.x[1])
        eu, ev = sym_grad(u), sym_grad(v)
        return 2 * mu * ddot(eu, ev) + lam * trace(eu) * trace(ev)

    crack = m.facets_satisfying(lambda x: (np.abs(x[0]) < 1e-9) & (x[1] > za - 1e-9) & (x[1] < zb + 1e-9))
    fb = FacetBasis(m, e, facets=crack, intorder=4)

    @LinearForm
    def load(v, w):
        return p0 * v[0]

    K = asm(a, ib)
    f = asm(load, fb)
    sym = ib.get_dofs(lambda x: (np.abs(x[0]) < 1e-9) & ((x[1] < za - 1e-9) | (x[1] > zb + 1e-9)))
    far = ib.get_dofs(lambda x: (x[0] > ys[-1] - 1e-6) | (np.abs(x[1]) > zs[-1] - 1e-6))
    D = np.unique(np.concatenate([sym.all("u^1"), far.all()]))
    u = solve(*condense(K, f, D=D))
    P = ib.probes(np.array([np.zeros(nc), zc]))
    return 2 * (P @ u)[:nc], ib.N   # probes: first nc rows are u_y (coordinate 0)


if __name__ == "__main__":
    from skfem import ElementVector, ElementTriP2  # noqa: F401  (import check)
    w_ref, nd = skfem_opening(LAY)
    w_ref_h, _ = skfem_opening(HOM)
    print(f"h={h} hfe={hfe} cells={nc} crack z in [{za},{zb}]   skfem dofs={nd}")
    print(f"hybrid operator max |K-K^T|/max diag = {asym:.3e}")
    print(" z_c     w_ref(mm) w_hyb   err%   w_hybNS err%  w_rowonly err%   | hom: w_ref  w_bem  err%  | layering ratio ref/hyb")
    for k in range(nc):
        e1 = (w_hyb[k] / w_ref[k] - 1) * 100
        e2 = (w_hyb_ns[k] / w_ref[k] - 1) * 100
        e3 = (w_rowonly[k] / w_ref[k] - 1) * 100
        e4 = (w_hom_bem[k] / w_ref_h[k] - 1) * 100
        print(f"{zc[k]:6.2f} {w_ref[k]*1e3:9.5f} {w_hyb[k]*1e3:8.5f} {e1:6.2f} {e2:7.2f} {w_rowonly[k]*1e3:9.5f} {e3:6.2f}"
              f"   | {w_ref_h[k]*1e3:8.5f} {w_hom_bem[k]*1e3:8.5f} {e4:6.2f} | {w_ref[k]/w_ref_h[k]:.4f} {w_hyb[k]/w_hom_bem[k]:.4f}")
    rel = lambda a, b: np.sqrt(np.mean((a / b - 1) ** 2)) * 100
    print(f"RMS rel err: hybrid {rel(w_hyb, w_ref):.2f}%  rowonly {rel(w_rowonly, w_ref):.2f}%  "
          f"hom BEM {rel(w_hom_bem, w_ref_h):.2f}%  layering-ratio {rel(w_hyb/w_hom_bem, w_ref/w_ref_h):.2f}%")
    np.savez(f"runs/ref/plane_strain_h{h}_sk{HF}_r{int(round(h/hfe))}.npz", zc=zc, w_ref=w_ref, w_ref_h=w_ref_h, w_hyb=w_hyb,
             w_hyb_ns=w_hyb_ns, w_rowonly=w_rowonly, w_hom_bem=w_hom_bem, asym=asym)
