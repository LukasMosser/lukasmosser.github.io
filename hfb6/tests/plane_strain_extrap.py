"""Plane-strain test of Richardson extrapolation of the FE layering correction in
the FE size: C_ext = 2 C(h/(2r)) - C(h/r).  usage: plane_strain_extrap.py h"""
import os, sys
import numpy as np
os.environ.setdefault("HFE_R", "2")
sys.argv = [sys.argv[0], sys.argv[1] if len(sys.argv) > 1 else "1.25", "-12.5", "15"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plane_strain_check as P   # builds the r = HFE_R tables at import (cheap in 2D)

def corr(r):
    hfe = P.h / r
    Tl = P.fe_theta0_table(P.LAY, hfe)
    Th = {E: P.fe_theta0_table([(-1e9, 1e9, E, nu)], hfe) for (_, _, E, nu) in P.LAY}
    return np.array([(Tl - Th[P.E_rows[k]])[:, k] for k in range(P.nc)])

C = {r: corr(r) for r in (1, 2, 4, 8, 16)}
f = np.full(P.nc, P.p0)
W = {r: np.linalg.solve(P.K0 + C[r], f) for r in C}
W["ext(1,2)"] = np.linalg.solve(P.K0 + 2 * C[2] - C[1], f)
W["ext(2,4)"] = np.linalg.solve(P.K0 + 2 * C[4] - C[2], f)
W["ext(4,8)"] = np.linalg.solve(P.K0 + 2 * C[8] - C[4], f)
W["ext(8,16)"] = np.linalg.solve(P.K0 + 2 * C[16] - C[8], f)
ref = W["ext(8,16)"]
inner = slice(1, -1)
print(f"h={P.h}: deviation from ext(8,16) over interior cells (max / mean %)")
for k, w in W.items():
    d = np.abs(w / ref - 1)[inner] * 100
    print(f"  {str(k):10s} max {d.max():.3f}  mean {d.mean():.3f}")
