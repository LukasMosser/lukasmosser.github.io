"""HFB6: planar fracture growth across elastic contrasts.
usage: hfb6_run.py fe_correction.npz out_prefix [--homogeneous]"""
import sys, json, time, platform, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ilsa import Problem, Mesh, ILSA, build_elasticity
from driver import run
from sampling import Recorder

fe_path, out = sys.argv[1], sys.argv[2]
homog = "--homogeneous" in sys.argv
nofe = "--nofe" in sys.argv          # layered moduli, but no FE layering correction


def opt(name, default, cast=float):
    return cast(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default
H = 10.0
E = [15e9, 25e9, 50e9]       # lower, payzone, upper
NU = [0.18, 0.20, 0.25]
if homog:
    E, NU = [25e9] * 3, [0.2] * 3
KIC, MU, SIGMA, Q = 1.2e6, 1e-3, 10e6, 2e-3
T_END = 1200.0
T_STOP = float(sys.argv[sys.argv.index("--tend") + 1]) if "--tend" in sys.argv else T_END
prob = Problem(E, NU, [-H / 2, H / 2], KIC, MU, SIGMA, lambda t: Q if t <= T_END else 0.0)

h = float(sys.argv[sys.argv.index("--h") + 1]) if "--h" in sys.argv else 1.0
nx, zlo, nz = int(round(60 / h)), -70.0, int(round(130 / h))
mesh = Mesh(h, nx, zlo, nz)
fe = None if (homog or nofe) else np.load(fe_path)
Kmat = build_elasticity(mesh, prob, fe, symmetrize="--sym" in sys.argv)
FE_EXTRAP = opt("--fe-extrap", None, str)   # FE table at half the FE size of fe_path
if FE_EXTRAP:
    # Richardson extrapolation of the FE layering correction in the FE size
    # (first order, verified in tests/plane_strain_extrap.py):  C = 2 C(hfe/2) - C(hfe)
    fe_fine = np.load(FE_EXTRAP)
    assert abs(float(fe_fine["hfe"]) - 0.5 * float(fe["hfe"])) < 1e-9 and np.allclose(fe_fine["zc"], fe["zc"])
    Kmat = 2.0 * build_elasticity(mesh, prob, fe_fine) - Kmat
    del fe_fine
src = np.where((mesh.I == 0) & (np.abs(mesh.Z) < h))[0]
assert len(src) == 2
sim = ILSA(mesh, prob, Kmat, src, cfl=opt("--cfl", 0.5))
sim.tol_front = opt("--ftol", 1e-3)
sim.newton_tol = opt("--ntol", 1e-9)
sim.ep_mode = opt("--epmode", "segment", str)
if "--energy" in sys.argv:
    from energy import EnergyAudit
    audit = EnergyAudit(prob)
    sim.energy_cb = audit

# initial radial fracture inside the payzone (homogeneous payzone moduli)
Ep2, Kp, mup = prob.Ep_layers[1], prob.Kp, prob.mup
R0 = opt("--R0", 4.5 if h <= 1.0 else 3.6 * h)
RK = lambda t: (3 / (np.sqrt(2) * np.pi)) ** 0.4 * (Ep2 * Q * t / Kp) ** 0.4
RM = lambda t: 0.6955 * (Ep2 * Q ** 3 * t ** 4 / mup) ** (1 / 9)
ts = np.logspace(-3, 3, 6000)
t0 = ts[np.searchsorted(0.5 * (RK(ts) + RM(ts)), R0)]
sim.init_radial(R0, t0, lambda r: np.clip(1 - (r / R0) ** 2, 0, None) ** 0.55)
print(f"init: t0={t0:.3f}s R0={R0}m (R_K={RK(t0):.2f}, R_M={RM(t0):.2f})", flush=True)

rec = Recorder(sim, "HFB6")
hist_times = [30.0 * n for n in range(1, 41) if 30.0 * n <= T_STOP]
run(sim, T_STOP, hist_times, rec.record, dt0=0.05 * t0)
rec.save_npz(out + ".npz")
if "--energy" in sys.argv:
    audit.save(out + "_energy.npz")

meta = {
    "code_name": "planar3d-layered-ilsa (prototype)",
    "code_version": "0.1-dev",
    "code_availability": "other",
    "modeler": "No information",
    "hardware": f"{os.cpu_count()} vCPU cloud container ({platform.processor() or platform.machine()})",
    "wall_time_s": round(sim.stats["wall"], 1),
    "spatial_unknowns_final": int((sim.chan | sim.tipm).sum()),
    "mesh_size_min_m": h,
    "mesh_size_max_m": h,
    "time_step_count": int(sim.stats["steps"]),
    "time_step_min_s": float(sim.stats["dt_min"]),
    "time_step_max_s": float(sim.stats["dt_max"]),
    "simulation_complete": bool(sim.t >= T_END - 1e-9),
    "final_time_s": float(sim.t),
    "model_initialization": f"Radial fracture R0={R0} m in the payzone at t0={t0:.3f} s, opening ~ (1-r^2/R0^2)^0.55 scaled to the injected volume.",
    "domain_dimensions_m": f"fracture-plane grid x in [0, {nx*h}] (mirror symmetry about x=0), z in [{zlo}, {zlo+nz*h}]; square cells h={h} m",
    "solver_tolerances": {"newton_rel_width_residual": sim.newton_tol, "front_level_set_change_over_h": sim.tol_front, "cfl": sim.cfl},
    "operating_system": platform.platform(),
    "comments": ("Planar 3D ILSA (implicit level set) with universal K-M tip asymptote solved numerically; "
                 "rectangular DD elasticity with a layering correction computed by a 3D Q1 FE model "
                 + (f"(x-modal decomposition, FE sizes {float(fe['hfe']):g} and {float(fe['hfe'])/2:g} m, Richardson-extrapolated in the FE size) as" if FE_EXTRAP else f"(x-modal decomposition, FE size {float(fe['hfe']) if fe is not None else h / 2:g} m) as")
                 + " (layered - homogeneous) FE operators added to "
                 "the analytical homogeneous kernel scaled by the receiver-layer plane-strain modulus. "
                 "Tip asymptote uses the compliance (harmonic) average of E' along the segment from the tip-cell centre to the front. "
                 "wall_time_s excludes the one-off FE precompute of the layering correction (4 cores: about 10 min at h = 1 m, 1 h at h = 0.625 m). "
                 "Spatial unknowns = channel-cell openings + tip-cell pressures in the half domain. "
                 + ("HOMOGENEOUS REFERENCE RUN (payzone moduli everywhere)." if homog else "")
                 + ("SENSITIVITY RUN WITHOUT FE LAYERING CORRECTION." if nofe else "")
                 + (f" ep_mode={sim.ep_mode}." if sim.ep_mode != "segment" else "")
                 + (" SYMMETRIZED OPERATOR (superseded)." if "--sym" in sys.argv else "")),
}
rec.write_json(out + ".json", meta)
print("done", sim.stats)
