"""Sampling of simulation states onto the ARMA reporting grid / points and
export to the benchmark JSON format."""
import json
import numpy as np
import contourpy

REG = "/tmp/claude-0/s/633757150622/scratchpad/arma/repo/tools/export_cases.json"


def load_case(name, reg_path=REG):
    c = json.load(open(reg_path))[name]
    f = 60.0 if c["snapshot_times"]["unit"] == "min" else 1.0
    snaps = [round(v * f, 6) for v in c["snapshot_times"]["values"]]
    ht = c["history_times"]
    hist = list(np.arange(ht["start"], ht["stop"] + 1e-9, ht["step"]).astype(float))
    gx = np.arange(c["grid_x_m"][0], c["grid_x_m"][1] + 1e-9, c["grid_x_m"][2]).astype(float)
    gz = np.arange(c["grid_z_m"][0], c["grid_z_m"][1] + 1e-9, c["grid_z_m"][2]).astype(float)
    pts = [(p[0], float(p[1]), float(p[2])) for p in c["observation_points"]]
    return snaps, hist, gx, gz, pts


class Recorder:
    def __init__(self, sim, case):
        self.sim = sim
        self.snaps, self.hist, self.gx, self.gz, self.pts = load_case(case)
        self.fronts, self.fields, self.histories, self.volume, self.dims = [], [], [], [], []

    # ---------------------------------------------------------- sampling
    def _bilinear_setup(self, x, z):
        m = self.sim.m
        h = m.h
        ax = np.abs(x)
        fx = ax / h - 0.5
        fz = (z - m.zlo) / h - 0.5
        i0 = np.floor(fx).astype(int)
        k0 = np.floor(fz).astype(int)
        tx, tz = fx - i0, fz - k0
        cells, wts = [], []
        for di, wx in ((0, 1 - tx), (1, tx)):
            for dk, wz in ((0, 1 - tz), (1, tz)):
                i = i0 + di
                i = np.where(i < 0, -i - 1, i)  # mirror about x = 0
                k = np.clip(k0 + dk, 0, m.nz - 1)
                i = np.clip(i, 0, m.nx - 1)
                cells.append(i * m.nz + k)
                wts.append(wx * wz)
        return np.array(cells), np.array(wts)

    def sample(self, x, z):
        s = self.sim
        m = s.m
        x = np.atleast_1d(np.asarray(x, float))
        z = np.atleast_1d(np.asarray(z, float))
        cells, wts = self._bilinear_setup(x, z)
        phi = (s.phi[cells] * wts).sum(0)
        chan = s.chan[cells].all(0)
        active = s.chan | s.tipm
        w = np.zeros(len(x))
        p = np.full(len(x), np.nan)
        inside = phi < 0
        # interior: bilinear widths of channel cells
        wi = (s.w[cells] * wts).sum(0)
        # near tip: asymptote with local velocity and modulus
        nt = inside & ~chan
        if nt.any():
            tipcells = np.where(s.tipm)[0]
            Vt = np.zeros(len(x))
            for n in np.where(nt)[0]:
                d = (m.X[tipcells] - abs(x[n])) ** 2 + (m.Z[tipcells] - z[n]) ** 2
                Vt[n] = s.Vtip[tipcells[np.argmin(d)]]
            Ep = s.p.Ep(z)
            wa = s.tip.width(-phi, Vt, s.p.Kp, Ep, s.p.mup)
            w = np.where(nt, wa, w)
        w = np.where(inside & chan, wi, w)
        # pressure: weighted average over active neighbouring cells
        act = active[cells]
        pv = np.where(act, s.p_fluid[cells], 0.0)
        ww = np.where(act, wts, 0.0)
        ws = ww.sum(0)
        pa = np.where(ws > 0, (pv * ww).sum(0) / np.maximum(ws, 1e-300), np.nan)
        p = np.where(inside & (ws > 0), pa + s.p.sigma, np.nan)
        return w, p

    def front_polygon(self):
        s = self.sim
        m = s.m
        g = m.grid(s.phi)
        xf = np.concatenate([-m.xc[::-1], m.xc])
        G = np.concatenate([g[::-1], g], 0)
        cg = contourpy.contour_generator(xf, m.zc, G.T, name="serial")
        lines = cg.lines(0.0)
        best, area = None, -1
        for L in lines:
            if len(L) < 3:
                continue
            a = 0.5 * abs(np.dot(L[:-1, 0], L[1:, 1]) - np.dot(L[1:, 0], L[:-1, 1]))
            if a > area:
                best, area = L, a
        if best is None:
            return np.zeros((0, 2))
        if np.allclose(best[0], best[-1]):
            best = best[:-1]
        return best

    # ----------------------------------------------------------- record
    def record(self, sim):
        t = round(sim.t, 6)
        poly = self.front_polygon()
        V = 2 * sim.m.h ** 2 * sim.w.sum()
        self.volume.append((t, V))
        if len(poly):
            self.dims.append((t, -poly[:, 1].min(), poly[:, 1].max(),
                              0.5 * (poly[:, 0].max() - poly[:, 0].min())))
        px = [p[1] for p in self.pts]
        pz = [p[2] for p in self.pts]
        w, p = self.sample(px, pz)
        self.histories.append((t, w, p))
        if any(abs(t - s) < 1e-6 for s in self.snaps):
            self.fronts.append((t, poly))
            X, Z = np.meshgrid(self.gx, self.gz)  # x fastest, as in the examples
            wg, pg = self.sample(X.ravel(), Z.ravel())
            self.fields.append((t, wg, pg))
        print(f"  [rec] t={t} V={V:.4f} dims={self.dims[-1][1:] if self.dims else None} "
              f"w(P01)={w[0]*1e3:.4f}mm p(P01)={p[0]/1e6:.4f}MPa", flush=True)

    def save_npz(self, path):
        np.savez(path, volume=np.array(self.volume), dims=np.array(self.dims),
                 hist_t=np.array([h[0] for h in self.histories]),
                 hist_w=np.array([h[1] for h in self.histories]),
                 hist_p=np.array([h[2] for h in self.histories]),
                 field_t=np.array([f[0] for f in self.fields]),
                 field_w=np.array([f[1] for f in self.fields]),
                 field_p=np.array([f[2] for f in self.fields]),
                 gx=self.gx, gz=self.gz,
                 fronts=np.array([f[1] for f in self.fronts], dtype=object), allow_pickle=True)

    def write_json(self, path, meta):
        num = lambda v: None if not np.isfinite(v) else float(v)
        fronts = [{"time_s": t, "front_xz_m": [[float(a), float(b)] for a, b in poly]}
                  for t, poly in self.fronts]
        X, Z = np.meshgrid(self.gx, self.gz)  # x fastest, as in the examples
        pts = []
        for n in range(X.size):
            vals = [[t, float(wg[n] * 1e3), num(pg[n] / 1e6)] for (t, wg, pg) in self.fields]
            pts.append({"x_m": float(X.ravel()[n]), "z_m": float(Z.ravel()[n]), "values": vals})
        hpts = []
        for j, (pid, x, z) in enumerate(self.pts):
            vals = [[t, float(w[j] * 1e3), num(p[j] / 1e6)] for (t, w, p) in self.histories]
            hpts.append({"id": pid, "x_m": x, "z_m": z, "values": vals})
        out = {
            "metadata": meta,
            "fracture_fronts": fronts,
            "spatial_fields": {"columns": ["time_s", "opening_mm", "fluid_pressure_MPa"], "points": pts},
            "time_histories": {
                "point_columns": ["time_s", "opening_mm", "fluid_pressure_MPa"],
                "points": hpts,
                "fracture_volume": {"columns": ["time_s", "fracture_volume_m3"],
                                    "values": [[t, float(v)] for t, v in self.volume]},
                "fracture_dimensions": {"columns": ["time_s", "h_bot_m", "h_top_m", "L_max_m"],
                                        "values": [[t, float(a), float(b), float(c)] for t, a, b, c in self.dims]},
            },
        }
        enforce_front_consistency(out)
        json.dump(out, open(path, "w"), allow_nan=False)


def enforce_front_consistency(out, tol=1e-6):
    """Grid points not strictly inside the reported front polygon (or within tol of
    it) get zero opening, and pressure null outside.  The sampled level set and the
    contoured polygon can disagree by round-off for points lying on the front."""
    from matplotlib.path import Path
    pts = out["spatial_fields"]["points"]
    xy = np.array([[q["x_m"], q["z_m"]] for q in pts])
    nfix = 0
    for k, f in enumerate(out["fracture_fronts"]):
        poly = np.array(f["front_xz_m"])
        path = Path(poly)
        inside = path.contains_points(xy, radius=-tol) & path.contains_points(xy, radius=tol)
        for n, q in enumerate(pts):
            v = q["values"][k]
            assert abs(v[0] - f["time_s"]) < 1e-9
            if not inside[n] and (v[1] != 0.0 or v[2] is not None):
                nfix += v[1] != 0.0
                v[1], v[2] = 0.0, None
    return nfix


if __name__ == "__main__":       # re-apply to an existing result file
    import sys
    d = json.load(open(sys.argv[1]))
    print("points fixed:", enforce_front_consistency(d))
    json.dump(d, open(sys.argv[1], "w"), allow_nan=False)
