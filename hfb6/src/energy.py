"""Global energy audit for the planar ILSA solver (verification diagnostic).

Net-pressure energy identity (the confining-stress work sigma*V cancels exactly
because V = Q t without leak-off):

    int p_inj Q dt  =  dU_el  +  int D dt  +  sum_L G_L dA_L

  U_el = 1/2 int (p - sigma) w dA           (elastic strain energy, from K w)
  D    = int w^3/mu' |grad p|^2 dA           (viscous dissipation resolved on the grid)
  G_L  = K_Ic^2 / E'_L                       (fracture energy per unit area, layer L)

Viscous dissipation in the sub-grid tip region is carried implicitly by the tip
asymptote and is not in D, so the residual measures unresolved tip
dissipation plus time-discretization error.
"""
import numpy as np
from shapely.geometry import Polygon, box

from sampling import Recorder


class _Holder:
    def __init__(self, sim):
        self.sim = sim


class EnergyAudit:
    def __init__(self, prob):
        self.p = prob
        self.G = prob.KIc ** 2 / prob.Ep_layers
        self.rows = []
        self.W = 0.0
        self.D = 0.0
        self.A0 = None
        self.U0 = None
        self.N = 0.0          # implicit-Euler numerical dissipation 1/2 dw K dw
        self.Tip = 0.0        # work of (p_tip - (Kw)_tip) on tip-cell width change
        self.wprev = None
        self.Asym = 0.0

    def areas(self, sim):
        poly = Recorder.front_polygon(_Holder(sim))
        P = Polygon(poly).buffer(0)
        edges = np.concatenate([[-1e4], self.p.zif, [1e4]])
        return np.array([P.intersection(box(-1e4, edges[k], 1e4, edges[k + 1])).area
                         for k in range(len(edges) - 1)])

    def elastic(self, sim):
        A = np.where(sim.chan | sim.tipm)[0]
        w = sim.w[A]
        return sim.m.h ** 2 * w @ (sim.Kmat[np.ix_(A, A)] @ w)  # 2 halves x 1/2 (symmetric part of K)

    def __call__(self, sim, dt):
        m = sim.m
        h = m.h
        if self.A0 is None:     # state before the first step is not stored; start here
            self.A0, self.U0, self.t0 = self.areas(sim), self.elastic(sim), sim.t
            self.rows.append((sim.t, 0, 0, 0, 0, 0, 0, 0, *self.A0))
            self.wprev = sim.w.copy()
            return
        Q = (sim.injected(sim.t) - sim.injected(sim.t - dt)) / dt
        pinj = np.mean(sim.p_fluid[sim.src_cells])
        self.W += dt * Q * pinj
        act = sim.chan | sim.tipm
        e = m.edges
        ok = act[e[:, 0]] & act[e[:, 1]]
        a, b = e[ok, 0], e[ok, 1]
        we = 0.5 * (sim.w[a] + sim.w[b])
        dp = sim.p_fluid[b] - sim.p_fluid[a]
        self.D += dt * 2 * np.sum(we ** 3 / sim.p.mup * dp ** 2)
        U = self.elastic(sim)
        dw = sim.w - self.wprev
        nz = np.where((np.abs(dw) > 0) | act)[0]
        Kdw = sim.Kmat[np.ix_(nz, nz)] @ dw[nz]
        self.N += h ** 2 * dw[nz] @ Kdw              # 2 halves x 1/2
        # non-conservative work of the antisymmetric part of a collocation operator
        w0, w1 = self.wprev[nz], sim.w[nz]
        Kn = sim.Kmat[np.ix_(nz, nz)]
        self.Asym += h ** 2 * (w1 @ (Kn @ w0) - w0 @ (Kn @ w1))
        tp = np.where(sim.tipm)[0]
        pel = sim.Kmat[tp][:, act] @ sim.w[act]
        self.Tip += 2 * h ** 2 * np.sum((sim.p_fluid[tp] - pel) * dw[tp])
        self.wprev = sim.w.copy()
        A = self.areas(sim)
        Gam = np.sum(self.G * (A - self.A0))
        self.rows.append((sim.t, self.W, U - self.U0, self.D, Gam, self.N, self.Tip, self.Asym, *A))

    def save(self, path):
        r = np.array(self.rows)
        np.savez(path, t=r[:, 0], W=r[:, 1], dU=r[:, 2], D=r[:, 3], Gam=r[:, 4], N=r[:, 5],
                 Tip=r[:, 6], Asym=r[:, 7], A=r[:, 8:])
        t, W, dU, D, G, N, T, As = r[-1, :8]
        res = W - dU - D - G
        print(f"ENERGY t={t:.1f}: W_in={W:.4e} dU={dU:.4e} D={D:.4e} Gamma={G:.4e} "
              f"N_dt={N:.3e} tipwork={T:.4e} | residual={res/W*100:.2f}% "
              f"asym={As/W*100:.3f}% (discrete identity W-dU-D-N-tipwork-asym={(W-dU-D-N-T-As)/W*100:.3f}%; "
              f"tipwork/Gamma={T/G:.4f}; residual-N={(res-N)/W*100:.2f}%)", flush=True)
