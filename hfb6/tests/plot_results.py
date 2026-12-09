"""Plot HFB6 results from one or more JSON files.
usage: plot_results.py out.png label1=file1.json [label2=file2.json ...]"""
import sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
runs = [a.split("=", 1) for a in sys.argv[2:]]
data = [(lab, json.load(open(f))) for lab, f in runs]
colors = plt.cm.tab10.colors
fig = plt.figure(figsize=(16, 10), constrained_layout=True)
gs = fig.add_gridspec(2, 3)

# fronts
ax = fig.add_subplot(gs[:, 0])
for c, (lab, d) in enumerate(data):
    for k, fr in enumerate(d["fracture_fronts"]):
        P = np.array(fr["front_xz_m"])
        if len(P):
            P = np.vstack([P, P[:1]])
            ax.plot(P[:, 0], P[:, 1], color=colors[c], lw=1.0,
                    label=lab if k == 0 else None)
ax.axhspan(-5, 5, color="0.9", zorder=-1)
ax.axhline(5, color="0.5", lw=0.6); ax.axhline(-5, color="0.5", lw=0.6)
ax.text(-48, 7, "upper stiff E=50 GPa", fontsize=8)
ax.text(-48, -8, "lower compliant E=15 GPa", fontsize=8)
ax.set_aspect("equal"); ax.set_xlim(-50, 50); ax.set_ylim(-60, 50)
ax.set_xlabel("x (m)"); ax.set_ylabel("z (m)")
ax.set_title("fracture fronts at snapshot times"); ax.legend(fontsize=8)

# dimensions
ax = fig.add_subplot(gs[0, 1])
for c, (lab, d) in enumerate(data):
    v = np.array(d["time_histories"]["fracture_dimensions"]["values"])
    ax.plot(v[:, 0], v[:, 1], "-", color=colors[c], label=f"{lab} h_bot")
    ax.plot(v[:, 0], v[:, 2], "--", color=colors[c], label=f"{lab} h_top")
    ax.plot(v[:, 0], v[:, 3], ":", color=colors[c], label=f"{lab} L_max")
ax.set_xlabel("t (s)"); ax.set_ylabel("m"); ax.legend(fontsize=7); ax.set_title("fracture dimensions")

# openings at points
ax = fig.add_subplot(gs[0, 2])
for c, (lab, d) in enumerate(data):
    for j, p in enumerate(d["time_histories"]["points"]):
        v = np.array(p["values"], dtype=float)
        ax.plot(v[:, 0], v[:, 1], color=plt.cm.viridis(j / 8), ls=["-", "--", ":", "-."][c % 4],
                label=f"{p['id']} ({p['x_m']:g},{p['z_m']:g})" if c == 0 else None)
ax.set_xlabel("t (s)"); ax.set_ylabel("opening (mm)"); ax.legend(fontsize=7, ncol=2)
ax.set_title("opening histories (line style = run)")

# pressure at P01 and volume
ax = fig.add_subplot(gs[1, 1])
for c, (lab, d) in enumerate(data):
    v = np.array(d["time_histories"]["points"][0]["values"], dtype=float)
    ax.plot(v[:, 0], v[:, 2], color=colors[c], label=lab)
ax.set_xlabel("t (s)"); ax.set_ylabel("fluid pressure at P01 (MPa)"); ax.legend(fontsize=8)

# final opening map of first run
ax = fig.add_subplot(gs[1, 2])
lab, d = data[0]
pts = d["spatial_fields"]["points"]
x = np.array([p["x_m"] for p in pts]); z = np.array([p["z_m"] for p in pts])
w = np.array([p["values"][-1][1] for p in pts])
gx, gz = np.unique(x), np.unique(z)
W = w.reshape(len(gz), len(gx))
im = ax.pcolormesh(gx, gz, W, shading="nearest", cmap="magma")
fig.colorbar(im, ax=ax, label="opening (mm)")
ax.axhline(5, color="w", lw=0.6); ax.axhline(-5, color="w", lw=0.6)
ax.set_aspect("equal"); ax.set_title(f"{lab}: opening at t={pts[0]['values'][-1][0]:g}s")
fig.savefig(out, dpi=110)
print("saved", out)
