"""First-order fast marching for |grad phi| = 1 on a uniform 2D grid.
Known values are given on a subset of cells; values are propagated in the
direction of increasing phi.  Mirror symmetry about the left boundary
(column 0) is implied by simply ignoring the missing neighbour."""
import heapq
import numpy as np
import numba as nb


@nb.njit(cache=True)
def _update(phi, state, i, k, nx, nz, h):
    # smallest accepted neighbour in each direction
    a = np.inf
    if i > 0 and state[i - 1, k] == 2:
        a = min(a, phi[i - 1, k])
    if i < nx - 1 and state[i + 1, k] == 2:
        a = min(a, phi[i + 1, k])
    b = np.inf
    if k > 0 and state[i, k - 1] == 2:
        b = min(b, phi[i, k - 1])
    if k < nz - 1 and state[i, k + 1] == 2:
        b = min(b, phi[i, k + 1])
    if a == np.inf and b == np.inf:
        return np.inf
    if a == np.inf:
        return b + h
    if b == np.inf:
        return a + h
    if abs(a - b) >= h:
        return min(a, b) + h
    return 0.5 * (a + b + np.sqrt(2 * h * h - (a - b) ** 2))


@nb.njit(cache=True)
def fmm(phi0, known, allowed, h):
    """phi0: values at known cells; allowed: cells that may be computed.
    Returns phi (inf where not reached)."""
    nx, nz = phi0.shape
    phi = np.full((nx, nz), np.inf)
    state = np.zeros((nx, nz), np.int8)  # 0 far, 1 trial, 2 accepted
    heap = [(0.0, 0, 0)]
    heap.pop()
    for i in range(nx):
        for k in range(nz):
            if known[i, k]:
                phi[i, k] = phi0[i, k]
                state[i, k] = 2
    for i in range(nx):
        for k in range(nz):
            if state[i, k] == 2:
                for (di, dk) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    ii, kk = i + di, k + dk
                    if 0 <= ii < nx and 0 <= kk < nz and state[ii, kk] == 0 and allowed[ii, kk]:
                        v = _update(phi, state, ii, kk, nx, nz, h)
                        if v < phi[ii, kk]:
                            phi[ii, kk] = v
                            state[ii, kk] = 1
                            heapq.heappush(heap, (v, ii, kk))
    while len(heap) > 0:
        v, i, k = heapq.heappop(heap)
        if state[i, k] == 2 or v > phi[i, k]:
            continue
        state[i, k] = 2
        for (di, dk) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ii, kk = i + di, k + dk
            if 0 <= ii < nx and 0 <= kk < nz and state[ii, kk] != 2 and allowed[ii, kk]:
                v2 = _update(phi, state, ii, kk, nx, nz, h)
                if v2 < phi[ii, kk]:
                    phi[ii, kk] = v2
                    state[ii, kk] = 1
                    heapq.heappush(heap, (v2, ii, kk))
    return phi


def signed_distance_from(known_mask, values, inside_mask, h):
    """Rebuild a signed distance (negative inside) from known values on
    `known_mask` cells: march outward (+) over cells not in inside_mask and
    inward (-) over inside cells."""
    out = fmm(np.where(known_mask, values, 0.0), known_mask, ~inside_mask | known_mask, h)
    inn = fmm(np.where(known_mask, -values, 0.0), known_mask, inside_mask | known_mask, h)
    phi = np.where(inside_mask & ~known_mask, -inn, out)
    phi = np.where(known_mask, values, phi)
    return phi
