"""Figures for VERIFICATION.md.  usage: verification_figures.py rundir outdir"""
import sys
import os
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
S = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]   # categorical slots 1-5 (fixed order)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
                     "legend.frameon": False, "figure.dpi": 150})


def L(name):
    f = f"{RUN}/{name}.npz"
    return np.load(f, allow_pickle=True) if os.path.exists(f) else None


# ---------------------------------------------------------------- V1 mesh convergence
levels = [(h, L(f"L_h{h}")) for h in ["1.25", "1", "0.833", "0.625"]]
levels = [(h, d) for h, d in levels if d is not None]
fine = levels[-1][1]
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
for a, (col, name) in zip(ax, [(1, "h_bot (downward)"), (2, "h_top (upward)"), (3, "L_max (half-length)")]):
    for (h, d), c in zip(levels[:-1], S):
        a.plot(d["dims"][:, 0] / 60, (d["dims"][:, col] / fine["dims"][:, col] - 1) * 100, color=c, label=f"h = {h} m")
    a.axhline(0, color=INK2, lw=1)
    a.set_title(name, color=INK, fontsize=10, loc="left")
    a.set_xlabel("time (min)")
ax[0].set_ylabel(f"difference from h = {levels[-1][0]} m (%)")
ax[0].legend(loc="upper right")
fig.suptitle("Mesh convergence of fracture dimensions (layered HFB6)", x=0.01, ha="left", color=INK)
fig.tight_layout()
fig.savefig(f"{OUT}/v1_mesh_dims.png")
plt.close(fig)

# convergence in h at fixed times: r = 2 sequence (FE size h/2), with a first-order fit to h = 0,
# and the sequence with the Richardson-extrapolated FE correction
ext = [(float(h), L(f"L_h{h}_ext")) for h in ["1.25", "1"]]
ext = [(h, d) for h, d in ext if d is not None]
hv = np.array([float(h) for h, _ in levels])
fig, ax = plt.subplots(2, 3, figsize=(12, 6.4))
for row, tsnap in enumerate([300.0, 1200.0]):
    for a, (col, name) in zip(ax[row], [(1, "h_bot"), (2, "h_top"), (3, "L_max")]):
        k = int(np.argmin(abs(fine["dims"][:, 0] - tsnap)))
        y = np.array([d["dims"][k, col] for _, d in levels])
        A = np.vstack([np.ones_like(hv), hv]).T
        c0, c1 = np.linalg.lstsq(A, y, rcond=None)[0]
        hh = np.linspace(0, 1.3, 50)
        a.plot(hh, c0 + c1 * hh, color=S[0], lw=1, ls="--")
        a.plot(hv, y, "o", color=S[0], ms=8, mec="white", mew=2, label="FE size h/2")
        a.plot([0], [c0], "o", color=S[0], ms=8, mfc="white", mew=2, label="first-order fit, h → 0")
        if ext:
            a.plot([h for h, _ in ext], [d["dims"][k, col] for _, d in ext], "s", color=S[1], ms=8, mec="white",
                   mew=2, label="extrapolated FE correction")
        a.set_title(f"{name} at {tsnap / 60:.0f} min (m)", color=INK, fontsize=10, loc="left")
        a.set_xlim(-0.05, 1.35)
        if row == 1:
            a.set_xlabel("cell size h (m)")
ax[0, 0].legend(loc="best", fontsize=8)
fig.suptitle("Fracture dimensions against cell size (layered HFB6)", x=0.01, ha="left", color=INK)
fig.tight_layout()
fig.savefig(f"{OUT}/v1_h_convergence.png")
plt.close(fig)

# time-step convergence
dts = [(c, L(n)) for c, n in [("0.5", "L_h1"), ("0.25", "L_h1_cfl0.25"), ("0.125", "L_h1_cfl0.125")]]
dts = [(c, d) for c, d in dts if d is not None]
if len(dts) >= 2:
    ref = dts[-1][1]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    for a, (col, name) in zip(ax, [(1, "h_bot"), (2, "h_top"), (3, "L_max")]):
        for (c, d), cc in zip(dts[:-1], S):
            a.plot(d["dims"][:, 0] / 60, (d["dims"][:, col] / ref["dims"][:, col] - 1) * 100, color=cc,
                   label=f"CFL {c}")
        a.axhline(0, color=INK2, lw=1)
        a.set_title(name, color=INK, fontsize=10, loc="left")
        a.set_xlabel("time (min)")
    ax[0].set_ylabel(f"difference from CFL {dts[-1][0]} (%)")
    ax[0].legend(loc="upper right")
    fig.suptitle("Time-step convergence (layered HFB6, h = 1 m)", x=0.01, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(f"{OUT}/v1_dt_dims.png")
    plt.close(fig)

# ---------------------------------------------------------------- V2 radial reference
ref = np.load("runs/ref/r_N400_dt0.005.npz")
hs = [(h, L(f"H_h{h}")) for h in ["1.25", "1", "0.833", "0.625"]]
hs = [(h, d) for h, d in hs if d is not None]
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for (h, d), c in zip(hs, S):
    t = d["hist_t"]
    k = [np.argmin(abs(ref["t"] - x)) for x in t]
    R = 0.5 * (d["dims"][:, 2] + d["dims"][:, 1])
    kd = [np.argmin(abs(d["dims"][:, 0] - x)) for x in t]
    ax[0].plot(t / 60, (R[kd] / ref["R"][k] - 1) * 100, color=c, label=f"h = {h} m")
    ax[1].plot(t / 60, (d["hist_w"][:, 0] / ref["w0"][k] - 1) * 100, color=c)
    pn = d["hist_p"][:, 3] - 10e6
    ok = np.isfinite(pn) & (ref["P"][k, 1] > 0)
    ax[2].plot(t[ok] / 60, (pn[ok] / ref["P"][k, 1][ok] - 1) * 100, color=c)
for a, n in zip(ax, ["radius", "opening at injection point", "net pressure at r = 10 m"]):
    a.axhline(0, color=INK2, lw=1)
    a.set_title(n, color=INK, fontsize=10, loc="left")
    a.set_xlabel("time (min)")
ax[0].set_ylabel("error vs. axisymmetric reference (%)")
ax[0].legend(loc="lower right")
fig.suptitle("Homogeneous limit vs. independent axisymmetric solver (same HFB6 injection/fluid/toughness)",
             x=0.01, ha="left", color=INK)
fig.tight_layout()
fig.savefig(f"{OUT}/v2_radial.png")
plt.close(fig)

# ---------------------------------------------------------------- V3 plane strain
for hh in ["1.0", "0.5"]:
    f = glob.glob(f"runs/ref/plane_strain_h{hh}_sk0.1.npz")
    if not f:
        continue
    d = np.load(f[0])
    sym = np.load(f[0])["w_hyb"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    z = d["zc"]
    ax[0].plot(z, d["w_ref"] * 1e3, color=INK, lw=2, label="independent P2 FE (scikit-fem)")
    ax[0].plot(z, d["w_hyb_ns"] * 1e3, "o", ms=4, color=S[0], label="hybrid, one-sided (used)")
    ax[0].plot(z, d["w_rowonly"] * 1e3, "s", ms=4, color=S[1], label="no FE correction")
    ax[0].set_xlabel("z (m)")
    ax[0].set_ylabel("opening (mm)")
    ax[0].legend(loc="lower center", fontsize=8)
    inner = slice(1, -1)
    for y, c, lab in [(d["w_hyb_ns"], S[0], "hybrid, one-sided (used)"), (sym, S[2], "hybrid, symmetrized (dropped)"),
                      (d["w_rowonly"], S[1], "no FE correction")]:
        ax[1].plot(z[inner], ((y / d["w_ref"] - 1) * 100)[inner], color=c, marker="o", ms=3, label=lab)
    ax[1].plot(z[inner], ((d["w_hom_bem"] / d["w_ref_h"] - 1) * 100)[inner], color=INK2, ls="--", lw=1.5,
               label="homogeneous DD baseline")
    for a in ax:
        for zi in (-5, 5):
            a.axvline(zi, color=INK2, lw=1, ls=":")
    ax[1].set_xlabel("z (m)")
    ax[1].set_ylabel("opening error (%)")
    ax[1].legend(fontsize=8, loc="upper center")
    fig.suptitle(f"Plane-strain check of the layered operator, h = {hh} m (tip cells omitted on the right)",
                 x=0.01, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(f"{OUT}/v3_plane_strain_h{hh}.png")
    plt.close(fig)

# ---------------------------------------------------------------- V5 sensitivities
base = L("L_h1")
var = [("L_h1_tight", "tighter tolerances (front 1e-4, Newton 1e-11)"), ("L_h1_cfl0.25", "CFL 0.25"),
       ("L_h1_R3.5", "initial R0 = 3.5 m"), ("L_h1_R6", "initial R0 = 6 m"),
       ("L_h1_eparith", "tip E' arithmetic (stiffness) average"),
       ("L_h1_sym", "symmetrized operator (superseded)"), ("L_h1_nofe", "no FE layering correction")]
var = [(n, l, L(n)) for n, l in var if L(n) is not None]
if base is not None and var:
    fig, ax = plt.subplots(1, 3, figsize=(12, 0.45 * len(var) + 1.6), sharey=True)
    for a, (col, name) in zip(ax, [(1, "h_bot"), (2, "h_top"), (3, "L_max")]):
        vals = [(d["dims"][-1, col] / base["dims"][-1, col] - 1) * 100 for _, _, d in var]
        y = np.arange(len(var))
        a.barh(y, vals, color=S[0], height=0.6)
        lim = max(1.0, 1.35 * max(abs(v) for v in vals))
        for yy, v in zip(y, vals):
            if abs(v) > 0.3 * lim:   # long bar: label inside, on the surface ink
                a.text(v / 2, yy, f"{v:+.2f}%", va="center", ha="center", fontsize=8, color="white")
            else:
                a.text(v + (0.02 if v >= 0 else -0.02) * lim, yy, f"{v:+.2f}%", va="center",
                       ha="left" if v >= 0 else "right", fontsize=8, color=INK)
        a.axvline(0, color=INK2, lw=1)
        a.set_title(f"{name} at 20 min", color=INK, fontsize=10, loc="left")
        a.set_xlabel("change vs. baseline (%)")
        a.grid(axis="y", visible=False)
        a.set_xlim(-lim, lim)
    ax[0].set_yticks(np.arange(len(var)))
    ax[0].set_yticklabels([l for _, l, _ in var])
    ax[0].invert_yaxis()
    fig.suptitle("Sensitivity of final dimensions (h = 1 m baseline)", x=0.01, ha="left", color=INK)
    fig.tight_layout()
    fig.savefig(f"{OUT}/v5_sensitivity.png")
    plt.close(fig)

# ---------------------------------------------------------------- V4 energy
e = f"{RUN}/L_h1_energy.npz"
if os.path.exists(e):
    d = np.load(e)
    t = d["t"] / 60
    W = d["W"]
    parts = [(d["dU"], "elastic energy"), (d["Gam"], "fracture energy (G_c ΔA)"), (d["D"], "viscous dissipation (grid)"),
             (W - d["dU"] - d["Gam"] - d["D"], "remainder (sub-grid tip + time discretization)")]
    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.stackplot(t[1:], *[p[1:] / W[1:] * 100 for p, _ in parts], colors=S[:4], edgecolor="white", linewidth=1,
                 labels=[l for _, l in parts])
    ax.set_xlabel("time (min)")
    ax.set_ylabel("share of injected net work (%)")
    ax.set_ylim(0, 100)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
    ax.set_title("Energy partition (layered HFB6, h = 1 m)", color=INK, fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(f"{OUT}/v4_energy.png")
    plt.close(fig)
print("figures in", OUT)
