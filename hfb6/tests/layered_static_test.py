"""Static penny crack (R=12 m, uniform net pressure) crossing both HFB6
interfaces: compare openings with FE layering corrections computed at two FE
resolutions, and against homogeneous media.
usage: layered_static_test.py fe_a.npz fe_b.npz"""
import sys
import numpy as np
sys.path.insert(0, '/home/user/lukasmosser.github.io/hfb6/src')
from ilsa import Problem, Mesh, build_elasticity

H = 10.0
E, NU = [15e9, 25e9, 50e9], [0.18, 0.20, 0.25]
R, p = 12.0, 1e6
fe_a, fe_b = np.load(sys.argv[1]), np.load(sys.argv[2])
zlo = float(fe_a["zc"][0] - 0.5)
nz = len(fe_a["zc"])
mesh = Mesh(1.0, 25, zlo, nz)
inside = np.hypot(mesh.X, mesh.Z) < R
res = {}
for name, fe, e, nu in [("hybrid hfe=%g" % fe_a["hfe"], fe_a, E, NU),
                        ("hybrid hfe=%g" % fe_b["hfe"], fe_b, E, NU),
                        ("homogeneous E2", None, [25e9] * 3, [0.2] * 3),
                        ("rows-only (no FE corr.)", None, E, NU)]:
    prob = Problem(e, nu, [-H / 2, H / 2], 1e6, 1e-3, 0, lambda t: 0)
    K = build_elasticity(mesh, prob, fe, verbose=False)
    Ki = K[np.ix_(inside, inside)]
    w = np.linalg.solve(Ki, p * np.ones(inside.sum()))
    W = np.zeros(mesh.N); W[inside] = w
    g = mesh.grid(W)
    kz = lambda z: np.argmin(np.abs(mesh.zc - z))
    res[name] = dict(V=2 * W.sum(), w0=g[0, kz(0.5)], wtop=g[0, kz(8.5)], wbot=g[0, kz(-8.5)],
                     wif_up=g[0, kz(4.5)], wif_up2=g[0, kz(5.5)], wx=g[8, kz(0.5)])
    print(f"{name:26s} " + " ".join(f"{k}={v*1e3:.4f}" for k, v in res[name].items()) + "  (mm / m^3 x1e3)")
a, b = list(res)[:2]
print("relative difference between FE resolutions:",
      {k: f"{(res[a][k]-res[b][k])/res[b][k]*100:.2f}%" for k in res[a]})
