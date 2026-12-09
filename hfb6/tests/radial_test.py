"""Radial fracture in a homogeneous medium vs. M- and K-vertex solutions.
usage: radial_test.py M|K h t_end"""
import sys
import numpy as np
sys.path.insert(0, '/home/user/lukasmosser.github.io/hfb6/src')
from ilsa import Problem, Mesh, ILSA, build_elasticity
from driver import run

case, h, t_end = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
E, nu = 25e9, 0.2
if case == 'M':   # HFB1a parameters (viscosity dominated)
    KIc, mu, Q = 0.5e6, 0.1, 0.01
else:             # HFB1b parameters (toughness dominated)
    KIc, mu, Q = 2e6, 1e-3, 1e-5
prob = Problem([E], [nu], [], KIc, mu, 0.0, lambda t: Q)
Ep, mup, Kp = prob.Ep_layers[0], prob.mup, prob.Kp


def ref(t):
    if case == 'M':
        R = 0.6955 * (Ep * Q ** 3 * t ** 4 / mup) ** (1 / 9)
        w0 = 1.1901 * (mup ** 2 * Q ** 3 * t / Ep ** 2) ** (1 / 9)
    else:
        R = (3 / (np.sqrt(2) * np.pi)) ** 0.4 * (Ep * Q * t / Kp) ** 0.4
        w0 = np.sqrt(R) * Kp / (np.sqrt(2) * Ep)
    return R, w0


Rend = ref(t_end)[0]
n = int(np.ceil(1.25 * Rend / h)) + 2
mesh = Mesh(h, n, -n * h, 2 * n)
K = build_elasticity(mesh, prob)
src = np.where((mesh.I == 0) & (np.abs(mesh.Z) < h))[0]
sim = ILSA(mesh, prob, K, src, cfl=0.5)
R0 = 4.5 * h
# time at which the reference radius equals R0
ts = np.logspace(-6, 6, 4000)
t0 = ts[np.searchsorted([ref(t)[0] for t in ts], R0)]
alpha = 2 / 3 if case == 'M' else 0.5
sim.init_radial(R0, t0, lambda r: np.clip(1 - (r / R0) ** 2, 0, None) ** alpha)
print(f"init t0={t0:.4g}s R0={R0}")


def report(s):
    R_ref, w0_ref = ref(s.t)
    # front radius along axes from level set (zero crossing at x=h/2 column, z>0)
    g = s.m.grid(s.phi)
    zc = s.m.zc
    col = g[0]
    kk = np.where((col[:-1] < 0) & (col[1:] >= 0) & (zc[:-1] > 0))[0][0]
    zf = zc[kk] + (zc[kk + 1] - zc[kk]) * (-col[kk]) / (col[kk + 1] - col[kk])
    Rz = np.sqrt(zf ** 2 + (h / 2) ** 2)
    row = g[:, np.argmin(np.abs(zc - h / 2))]
    ii = np.where((row[:-1] < 0) & (row[1:] >= 0))[0][0]
    xc = s.m.xc
    xf = xc[ii] + h * (-row[ii]) / (row[ii + 1] - row[ii])
    Rx = np.sqrt(xf ** 2 + (h / 2) ** 2)
    # opening at origin: average of the 2 cells around origin
    w0 = s.w[src].mean()
    V = 2 * h * h * s.w.sum()
    print(f"  REPORT t={s.t:.4g} R_z/R_ref={Rz/R_ref:.4f} R_x/R_ref={Rx/R_ref:.4f} "
          f"w0/w0_ref={w0/w0_ref:.4f} V/Qt={V/(Q*s.t):.5f}", flush=True)


outs = list(t0 * np.array([2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]))
outs = [t for t in outs if t < t_end] + [t_end]
run(sim, t_end, outs, report, dt0=0.05 * t0)
print(sim.stats)
