"""Grid-convergence analysis (Celik et al. 2008, J. Fluids Eng. 130:078001):
observed order p, Richardson extrapolation and GCI for every reported scalar.

usage: convergence.py fine.npz:h1 medium.npz:h2 coarse.npz:h3 [label]
"""
import sys
import numpy as np


def load(spec):
    f, h = spec.rsplit(":", 1)
    return np.load(f, allow_pickle=True), float(h)


def celik(phi1, phi2, phi3, h1, h2, h3):
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = phi2 - phi1, phi3 - phi2
    if abs(e21) < 1e-14 * max(1, abs(phi1)) or abs(e32) < 1e-14 * max(1, abs(phi1)):
        return np.nan, phi1, 0.0, "exact"
    s = np.sign(e32 / e21)
    p = 1.0
    for _ in range(100):
        q = np.log(max((r21 ** p - s) / (r32 ** p - s), 1e-12))
        pn = abs(np.log(abs(e32 / e21)) + q) / np.log(r21)
        if abs(pn - p) < 1e-10:
            break
        p = pn
    p = min(max(p, 0.5), 4.0)  # bounded, as recommended when the ratio is noisy
    ext = (r21 ** p * phi1 - phi2) / (r21 ** p - 1)
    gci = 1.25 * abs((phi1 - phi2) / phi1) / (r21 ** p - 1) * 100
    kind = "monotone" if s > 0 else "oscillatory"
    return p, ext, gci, kind


runs = [load(a) for a in sys.argv[1:4]]
(d1, h1), (d2, h2), (d3, h3) = runs
snap = [30, 60, 120, 180, 300, 450, 600, 900, 1200]
pid = ["P01", "P02", "P03", "P04", "P05", "P06", "P07", "P08"]
rows = []


def at(d, key, t, col):
    tt = d["dims"][:, 0] if key == "dims" else d["hist_t"]
    k = np.argmin(np.abs(tt - t))
    assert abs(tt[k] - t) < 1e-6
    return d[key][k, col]


for t in snap:
    for name, key, col, scale in [("h_bot", "dims", 1, 1), ("h_top", "dims", 2, 1), ("L_max", "dims", 3, 1)]:
        v = [at(d, key, t, col) * scale for d, _ in runs]
        rows.append((t, name, *v, *celik(*v, h1, h2, h3)))
    for j, pp in enumerate(pid):
        w = [at(d, "hist_w", t, j) * 1e3 for d, _ in runs]
        if min(w) > 0.05:  # point well inside in all runs
            rows.append((t, f"w({pp}) mm", *w, *celik(*w, h1, h2, h3)))
        p = [(at(d, "hist_p", t, j) - 10e6) / 1e6 for d, _ in runs]
        if np.all(np.isfinite(p)) and min(w) > 0.05:
            rows.append((t, f"pnet({pp}) MPa", *p, *celik(*p, h1, h2, h3)))

print(f"levels h = {h1}, {h2}, {h3}")
print(f"{'t':>5} {'quantity':16} {'fine':>9} {'medium':>9} {'coarse':>9} {'p_obs':>6} {'extrap':>9} {'GCI%':>6} {'fine-ext %':>9} kind")
for t, n, a, b, c, p, e, g, k in rows:
    fe = (a / e - 1) * 100 if e not in (0,) and np.isfinite(e) else np.nan
    print(f"{t:5.0f} {n:16} {a:9.4f} {b:9.4f} {c:9.4f} {p:6.2f} {e:9.4f} {g:6.2f} {fe:9.3f} {k}")
g = np.array([r[7] for r in rows])
dif = np.array([abs(r[2] / r[3] - 1) * 100 for r in rows])
print(f"SUMMARY: {len(rows)} quantities; median GCI {np.nanmedian(g):.2f}%, 90th pct {np.nanpercentile(g, 90):.2f}%, "
      f"max {np.nanmax(g):.2f}%; median |fine/medium-1| {np.median(dif):.2f}%, max {np.max(dif):.2f}%")
np.save(sys.argv[4] if len(sys.argv) > 4 else "/dev/null", np.array(rows, dtype=object), allow_pickle=True)
