"""Toughness-viscosity (K-M) tip asymptote of a steadily moving, fluid-driven
semi-infinite crack without lag or leak-off, solved numerically.

Scaling (s = distance from the tip, V = tip velocity):
    l = (K'^3 / (E'^2 mu' V))^2,  w = (K'/E') sqrt(l) * W(s/l)
The universal function W solves the non-singular integral equation

    W(x) = sqrt(x) - (4/pi) int_0^inf H(x, a) W(a)^-2 da
    H(x, a) = (a - x) ln|(sqrt a + sqrt x)/(sqrt a - sqrt x)| - 2 sqrt(a x)

obtained from the semi-infinite crack Green function and the lubrication
relation dp/ds = mu' V / w^2.  Limits: W -> sqrt(x) (K vertex) for x -> 0,
W -> beta_m x^(2/3) (M vertex), beta_m = 2^(1/3) 3^(5/6), for x -> inf.
"""
import os
import numpy as np

BETA_M = 2 ** (1 / 3) * 3 ** (5 / 6)
_TABLE = os.path.join(os.path.dirname(__file__), "tip_table.npz")


def Hk(x, a):
    sx, sa = np.sqrt(x), np.sqrt(a)
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log(np.abs((sa + sx) / (sa - sx)))
        out = (a - x) * L - 2 * sa * sx
    return np.where(np.isfinite(out), out, -2 * sa * sx)


def _quad_matrix(grid, ng=8, ng_sing=48):
    """W[i, j]: int H(x_i, a) phi_j(a) da with hat functions phi_j on `grid`
    (piecewise linear in log a)."""
    n = len(grid)
    lg = np.log(grid)
    W = np.zeros((n, n))
    gx, gw = np.polynomial.legendre.leggauss(ng)
    sx, sw = np.polynomial.legendre.leggauss(ng_sing)
    for k in range(n - 1):  # interval [grid[k], grid[k+1]] in log space
        a0, a1 = lg[k], lg[k + 1]
        for i in range(n):
            if i == k or i == k + 1:
                nodes, wts = sx, sw
            else:
                nodes, wts = gx, gw
            t = 0.5 * (nodes + 1)
            la = a0 + (a1 - a0) * t
            a = np.exp(la)
            jac = (a1 - a0) * 0.5 * wts * a  # da = a dla
            h = Hk(grid[i], a)
            W[i, k] += np.sum(h * (1 - t) * jac)
            W[i, k + 1] += np.sum(h * t * jac)
    return W


def solve_universal(xmin=1e-9, xmax=1e11, per_decade=24, verbose=True):
    lg = np.linspace(np.log(xmin), np.log(xmax), int(per_decade * np.log10(xmax / xmin)) + 1)
    x = np.exp(lg)
    W = _quad_matrix(x)
    # tails: a < xmin with W = sqrt(a): int_0^xmin H(x,a)/a da ~ -8 sqrt(x xmin)
    tail_lo = -8 * np.sqrt(x * xmin)
    # a > xmax with W = beta a^(2/3) (plus K correction negligible)
    # H ~ -(4/3) x^1.5 a^-0.5 for a >> x
    tail_hi = -(4 / 3) * x ** 1.5 * BETA_M ** -2 * (6 / 5) * xmax ** (-5 / 6)
    w = np.maximum(np.sqrt(x), BETA_M * x ** (2 / 3))  # initial guess
    for it in range(500):
        g = w ** -2
        rhs = np.sqrt(x) - (4 / np.pi) * (W @ g + tail_lo + tail_hi)
        # Newton on F(w) = w - sqrt(x) + 4/pi (W w^-2 + tails)
        F = w - rhs
        J = np.eye(len(x)) + (4 / np.pi) * W * (-2 * w ** -3)[None, :]
        dw = np.linalg.solve(J, -F)
        lam = 1.0
        while np.any(w + lam * dw <= 0):
            lam *= 0.5
        w = w + lam * dw
        err = np.max(np.abs(dw / w))
        if verbose and it % 1 == 0:
            print(f"  newton {it}: max rel update {err:.2e}")
        if err < 1e-12:
            break
    return x, w


def build_table(path=_TABLE):
    x, w = solve_universal()
    # cumulative integrals W1 = int_0^x W, W2 = int_0^x W1 (trapezoid in log space
    # with analytic K-vertex start)
    W1 = np.zeros_like(x)
    W2 = np.zeros_like(x)
    W1[0] = (2 / 3) * x[0] ** 1.5
    W2[0] = (4 / 15) * x[0] ** 2.5
    for k in range(1, len(x)):
        # integrate on fine sub-grid with log-log interpolation of w
        ls = np.linspace(np.log(x[k - 1]), np.log(x[k]), 9)
        ws = np.exp(np.interp(ls, np.log(x), np.log(w)))
        xs = np.exp(ls)
        W1[k] = W1[k - 1] + np.trapezoid(ws, xs)
    for k in range(1, len(x)):
        ls = np.linspace(np.log(x[k - 1]), np.log(x[k]), 9)
        w1s = np.exp(np.interp(ls, np.log(x), np.log(W1)))
        W2[k] = W2[k - 1] + np.trapezoid(w1s, np.exp(ls))
    np.savez(path, x=x, w=w, W1=W1, W2=W2)
    return x, w, W1, W2


class TipAsymptote:
    """Universal K-M asymptote with tabulated scaling function."""

    def __init__(self, path=_TABLE):
        if not os.path.exists(path):
            build_table(path)
        d = np.load(path)
        self.lx = np.log(d["x"])
        self.lw = np.log(d["w"])
        self.lW1 = np.log(d["W1"])
        self.lW2 = np.log(d["W2"])
        self.xmin, self.xmax = d["x"][0], d["x"][-1]
        # log-log slopes at the ends for extrapolation
        self.sl = [(t[1] - t[0]) / (self.lx[1] - self.lx[0]) for t in (self.lw, self.lW1, self.lW2)]
        self.sh = [(t[-1] - t[-2]) / (self.lx[-1] - self.lx[-2]) for t in (self.lw, self.lW1, self.lW2)]

    def _f(self, x, which):
        tab = (self.lw, self.lW1, self.lW2)[which]
        lx = np.log(np.maximum(x, 1e-300))
        y = np.interp(lx, self.lx, tab)
        lo = lx < self.lx[0]
        hi = lx > self.lx[-1]
        y = np.where(lo, tab[0] + self.sl[which] * (lx - self.lx[0]), y)
        y = np.where(hi, tab[-1] + self.sh[which] * (lx - self.lx[-1]), y)
        return np.where(x > 0, np.exp(y), 0.0)

    @staticmethod
    def length(V, Kp, Ep, mup):
        V = np.maximum(V, 1e-30)
        return (Kp ** 3 / (Ep ** 2 * mup * V)) ** 2

    def width(self, s, V, Kp, Ep, mup):
        l = self.length(V, Kp, Ep, mup)
        return Kp / Ep * np.sqrt(l) * self._f(s / l, 0)

    def W2(self, s, V, Kp, Ep, mup):
        """Second antiderivative int_0^s int_0^s' w, zero for s <= 0."""
        l = self.length(V, Kp, Ep, mup)
        return Kp / Ep * l ** 2.5 * self._f(np.maximum(s, 0) / l, 2)

    def W1(self, s, V, Kp, Ep, mup):
        l = self.length(V, Kp, Ep, mup)
        return Kp / Ep * l ** 1.5 * self._f(np.maximum(s, 0) / l, 1)


if __name__ == "__main__":
    # M-vertex check: beta^3 = -(4/pi) int h(t) t^(-4/3) dt
    from scipy.integrate import quad
    f = lambda t: Hk(1.0, t) * t ** (-4 / 3)
    I = quad(f, 0, 1, limit=200)[0] + quad(f, 1, np.inf, limit=200)[0]
    print("M-vertex beta from integral:", (-(4 / np.pi) * I) ** (1 / 3), "expected", BETA_M)
    x, w, W1, W2 = build_table()
    for xv in [1e-6, 1e-3, 1, 1e3, 1e6, 1e9]:
        wi = np.exp(np.interp(np.log(xv), np.log(x), np.log(w)))
        print(f"x={xv:.0e}  W/sqrt(x)={wi/np.sqrt(xv):.5f}  W/(beta x^2/3)={wi/(BETA_M*xv**(2/3)):.5f}")
