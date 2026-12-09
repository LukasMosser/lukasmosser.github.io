"""Sensitivity of the FE layering correction to the FE mesh grading ratio and to the
distance of the clamped far boundary (production: ratio 1.3, boundary at 1000 m).
Plane strain (mode 0), crack across both interfaces, uniform pressure.
usage: fe_grading_check.py [h] [r]"""
import os, sys
import numpy as np
h_arg = sys.argv[1] if len(sys.argv) > 1 else "1.25"
r = int(sys.argv[2]) if len(sys.argv) > 2 else 4
os.environ.setdefault("HFE_R", "2")
sys.argv = [sys.argv[0], h_arg, "-12.5", "15"]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plane_strain_check as P


def corr(hfe, far, ratio):
    Tl = P.fe_theta0_table(P.LAY, hfe, far, ratio)
    Th = {E: P.fe_theta0_table([(-1e9, 1e9, E, nu)], hfe, far, ratio) for (_, _, E, nu) in P.LAY}
    return np.array([(Tl - Th[P.E_rows[k]])[:, k] for k in range(P.nc)])


f = np.full(P.nc, P.p0)
hfe = P.h / r
cases = [(1000.0, 1.3), (1000.0, 1.15), (1000.0, 1.07), (2000.0, 1.3), (4000.0, 1.3), (500.0, 1.3)]
W = {c: np.linalg.solve(P.K0 + corr(hfe, *c), f) for c in cases}
ref = W[(1000.0, 1.3)]
inner = slice(1, -1)
print(f"h={P.h} r={r}: opening change relative to production FE mesh (far 1000 m, ratio 1.3), interior cells")
for c, w in W.items():
    d = (w / ref - 1)[inner] * 100
    print(f"  far {c[0]:6.0f} m  ratio {c[1]:.2f}:  max |d| {np.abs(d).max():.3f}%  mean {d.mean():+.3f}%")
