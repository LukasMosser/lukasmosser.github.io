"""Piecewise-constant rectangular displacement-discontinuity (DD) kernel for a
planar crack in an infinite, homogeneous, isotropic elastic medium.

Only the normal opening / normal traction component is needed for a planar
mode-I fracture.  The net pressure at a collocation point (x, z) produced by a
uniform opening w on the rectangle [x1, x2] x [z1, z2] is

    p(x, z) = E'/(8 pi) * w * sum_corners (+-) sqrt(a^2 + b^2) / (a b),

with a = x - x', b = z - z' evaluated at the rectangle corners (finite-part
integral of the hypersingular 1/r^3 kernel).  The kernel depends on the
elastic constants only through the plane-strain modulus E' = E / (1 - nu^2).
"""
import numpy as np


def _corner(a, b):
    return np.sqrt(a * a + b * b) / (a * b)


def rect_kernel_unit(dx, dz, hx, hz):
    """Net pressure at offset (dx, dz) from the centre of a hx-by-hz element
    carrying unit opening, for E' = 1.  Offsets are arrays (broadcast)."""
    au = dx + hx / 2.0  # x - x'_1   (x'_1 = -hx/2)
    al = dx - hx / 2.0  # x - x'_2
    bu = dz + hz / 2.0
    bl = dz - hz / 2.0
    s = _corner(au, bu) - _corner(al, bu) - _corner(au, bl) + _corner(al, bl)
    return s / (8.0 * np.pi)


def kernel_table(nx_off, nz_off, hx, hz):
    """Translation-invariant table T[ix, iz] = unit kernel at offset
    (ix*hx, iz*hz) for ix in [0, nx_off), iz in (-nz_off, nz_off).
    Returned with iz index shifted by nz_off - 1.  Symmetric in ix."""
    ix = np.arange(nx_off)[:, None] * hx
    iz = np.arange(-nz_off + 1, nz_off)[None, :] * hz
    return rect_kernel_unit(ix, iz, hx, hz)


def assemble_folded(xc, zc, hx, hz):
    """Dense unit kernel (E'=1) for cells with centres (xc, zc) in the half
    plane x > 0, folded about x = 0 (mirror-symmetric opening).
    K[i, j] = k(x_i - x_j, z_i - z_j) + k(x_i + x_j, z_i - z_j)."""
    xc = np.asarray(xc)
    zc = np.asarray(zc)
    dxm = xc[:, None] - xc[None, :]
    dxp = xc[:, None] + xc[None, :]
    dz = zc[:, None] - zc[None, :]
    return rect_kernel_unit(dxm, dz, hx, hz) + rect_kernel_unit(dxp, dz, hx, hz)


if __name__ == "__main__":
    # Sneddon check: penny crack radius R under uniform net pressure p.
    # w(r) = 8 p R / (pi E') sqrt(1 - r^2/R^2)
    h = 1.0
    R = 20.0
    n = int(np.ceil(R / h)) + 2
    xs = (np.arange(n) + 0.5) * h
    zs = (np.arange(-n, n) + 0.5) * h
    X, Z = np.meshgrid(xs, zs, indexing="ij")
    inside = X ** 2 + Z ** 2 < R ** 2
    xc, zc = X[inside], Z[inside]
    K = assemble_folded(xc, zc, h, h)
    Ep = 1.0
    p = 1.0
    w = np.linalg.solve(Ep * K, p * np.ones(len(xc)))
    r = np.sqrt(xc ** 2 + zc ** 2)
    wex = 8 * p * R / (np.pi * Ep) * np.sqrt(1 - r ** 2 / R ** 2)
    V = w.sum() * h * h * 2
    Vex = 16 * p * R ** 3 / (3 * Ep)
    print("cells", len(xc), "w(0) num/exact", w[np.argmin(r)], wex[np.argmin(r)])
    print("volume num/exact", V / Vex)
