"""Internal-consistency checks of a result JSON (beyond the organisers' format checker).
usage: output_consistency.py result.json"""
import sys
import json
import numpy as np
from shapely.geometry import Polygon, Point

d = json.load(open(sys.argv[1]))
pts = d["spatial_fields"]["points"]
X = np.array([p["x_m"] for p in pts])
Z = np.array([p["z_m"] for p in pts])
fronts = d["fracture_fronts"]
hist = d["time_histories"]
dims = np.array(hist["fracture_dimensions"]["values"])
vol = np.array(hist["fracture_volume"]["values"])
ok_all = True


def report(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'OK' if ok else 'FAIL'}] {name} {detail}")


xs, zs = np.unique(X), np.unique(Z)
dx, dz = xs[1] - xs[0], zs[1] - zs[0]
prev = None
for k, f in enumerate(fronts):
    t = f["time_s"]
    P = np.array(f["front_xz_m"])
    poly = Polygon(P)
    w = np.array([p["values"][k][1] for p in pts]) * 1e-3
    pr = np.array([np.nan if p["values"][k][2] is None else p["values"][k][2] for p in pts])
    # 1. history points at snapshot time == grid values
    j = [i for i, r in enumerate(hist["points"][0]["values"]) if abs(r[0] - t) < 1e-9]
    errs = []
    for hp in hist["points"]:
        n = np.where((np.abs(X - hp["x_m"]) < 1e-9) & (np.abs(Z - hp["z_m"]) < 1e-9))[0]
        if len(n) and j:
            hv = hp["values"][j[0]]
            errs.append(abs(hv[1] - pts[n[0]]["values"][k][1]))
            if (hv[2] is None) != (pts[n[0]]["values"][k][2] is None):
                errs.append(np.inf)
            elif hv[2] is not None:
                errs.append(abs(hv[2] - pts[n[0]]["values"][k][2]))
    report(f"t={t:6.0f}: history == grid at P-points", max(errs) < 1e-9, f"(max diff {max(errs):.1e})")
    # 2. polygon valid, symmetric about x = 0
    mir = Polygon(np.c_[-P[:, 0], P[:, 1]])
    sym = poly.symmetric_difference(mir).area / poly.area
    report(f"t={t:6.0f}: front valid & x-symmetric", poly.is_valid and sym < 1e-6, f"(asym area {sym:.1e})")
    # 3. dims consistent with polygon
    jd = np.argmin(np.abs(dims[:, 0] - t))
    b = poly.bounds
    dd = max(abs(-b[1] - dims[jd, 1]), abs(b[3] - dims[jd, 2]), abs(0.5 * (b[2] - b[0]) - dims[jd, 3]))
    report(f"t={t:6.0f}: dimensions == front extents", dd < 1e-9, f"(max diff {dd:.1e} m)")
    # 4. front nesting (no recession under constant injection)
    if prev is not None:
        out = prev.difference(poly.buffer(1e-6)).area
        report(f"t={t:6.0f}: previous front contained", out < 1e-3 * prev.area, f"(area outside {out:.2e} m2)")
    prev = poly
    # 5. gridded volume vs reported (midpoint rule on the 2 m grid; O(dx^2) + tip error)
    Vg = np.sum(w) * dx * dz
    Vr = vol[np.argmin(np.abs(vol[:, 0] - t)), 1]
    report(f"t={t:6.0f}: grid volume vs reported", abs(Vg / Vr - 1) < 0.05 or Vr < 0.2,
           f"(grid {Vg:.4f} vs {Vr:.4f} m3, {100*(Vg/Vr-1):+.2f}%)")
    # 6. signs
    inside = np.array([poly.contains(Point(a, c)) for a, c in zip(X, Z)])
    report(f"t={t:6.0f}: w>0 inside, p finite inside", np.all(w[inside] > 0) and np.all(np.isfinite(pr[inside])),
           f"(min w in {w[inside].min()*1e3:.4f} mm, net p range {np.nanmin(pr)-10:.4f}..{np.nanmax(pr)-10:.4f} MPa)")
# 7. volume history equals injected volume (no leak-off)
Q = 2e-3
report("volume == Q t", np.max(np.abs(vol[:, 1] - Q * vol[:, 0])) < 1e-6 * Q * vol[-1, 0],
       f"(max diff {np.max(np.abs(vol[:, 1] - Q * vol[:, 0])):.2e} m3)")
print("ALL OK" if ok_all else "SOME CHECKS FAILED")
