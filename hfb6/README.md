# HFB6 prototype: planar hydraulic fracture across elastic contrasts

Self-written simulator for ARMA benchmark **HFB6**: a planar fracture in the
plane y = 0 crossing a payzone (|z| < 5 m, E = 25 GPa, ν = 0.2) bounded by a
stiffer upper layer (E = 50 GPa, ν = 0.25) and a more compliant lower layer
(E = 15 GPa, ν = 0.18). Toughness, confining stress and injection are uniform.
No third-party hydraulic-fracture code is used. Only numpy, scipy, numba,
pypardiso/SuperLU and contourpy are used, as supporting libraries.

## Method

| Component | Treatment | File |
|---|---|---|
| Fracture-plane grid | Uniform square cells *h*. Half domain x ≥ 0 with mirror symmetry. Cell edges lie on the interfaces z = ±5 m | `src/ilsa.py` |
| Elasticity, homogeneous part | Piecewise-constant rectangular displacement discontinuities (hypersingular kernel, collocation at cell centres), scaled row-wise by the receiver layer's plane-strain modulus E′ | `src/dd_kernel.py` |
| Elasticity, layering | Correction = (layered − homogeneous) plane-stiffness operator from a 3D Q1 finite-element model of the half space y ≥ 0. Layers are invariant in x, so (i) responses depend only on x − x′, and (ii) on a uniform-in-x mesh with mirror ends the discrete 3D operator is diagonalised exactly by cosine/sine modes in x, giving independent 2D (y, z) solves. FE size h/2. Cell-constant sources, centre-point receivers. The matrix is not symmetrized: see VERIFICATION.md | `src/fe25d.py`, `src/fe_layered.py` |
| Tip asymptote | Universal toughness–viscosity (K–M) asymptote of a steadily moving semi-infinite crack without lag, from the non-singular integral equation W(x) = √x − (4/π)∫H(x,a)W(a)⁻²da, solved by Newton and tabulated. Near interfaces the asymptote uses the compliance-averaged E′ between cell and front | `src/tip.py` |
| Front tracking | Implicit level set algorithm (ILSA). Tip-cell volumes come from exact area integrals of the asymptote over the cut cell. The front distance is inverted at ribbon cells, and the level set is rebuilt by first-order fast marching. The front is iterated to a fixed point each step | `src/ilsa.py`, `src/fmm.py` |
| Flow and coupling | Finite-volume lubrication (w³/12μ, arithmetic edge widths). Implicit Euler. Fully coupled Newton on (channel openings, tip pressures) with exact Jacobian, column equilibration and backtracking line search | `src/ilsa.py` |
| Time stepping | Δt = 0.5 h / V_max, growth ≤ 1.5×, landing exactly on output times. Steps with failed convergence are halved | `src/driver.py` |
| Output | Front = zero contour of the level set. Openings in near-tip cells come from the asymptote, interior openings from bilinear interpolation. JSON in the ARMA format | `src/sampling.py` |

## Result and verification

The submitted result is `results/hfb6_h0.625.json` (h = 0.625 m, FE size 0.3125 m). It passes the organisers' checker. The full verification is in **[VERIFICATION.md](VERIFICATION.md)**: an independent axisymmetric reference, an independent finite-element check of the layered operator, mesh, time-step and tolerance convergence, an energy audit, model-form sensitivities and output-consistency checks.

Converged fracture dimensions at 20 min (h → 0 limit) are h_bot ≈ 43.8 m, h_top ≈ 36.2 m and L_max ≈ 40.1 m, each to about ±1%. The submitted file is within −1.7 / +2.3 / +0.7% of these values.

## Early validation (prototype stage)

* **Kernel.** Sneddon penny crack: correct sign and scale (staircase error only).
* **Modal FE.** Identical to a direct 3D FE solve on the same mesh. Far-field kernel within 0.2% of analytical at h_fe = h/4.
* **Tip asymptote.** Viscosity limit reproduces β_m = 2^{1/3}3^{5/6} to 10 digits. Smooth transition to the K vertex.
* **Radial toughness-dominated fracture** (HFB1b parameters, h = 0.5 m, R ≈ 15 cells): radius −0.9%, opening at the injection point +2.0%, exact mass balance.
* **Radial viscosity-dominated fracture** (HFB1a parameters, h = 1 m, R ≈ 20 cells): radius +0.5–0.8%, opening −0.6–0.9% for t = 2–64 t₀.
* **Layering correction convergence.** Static crack across both interfaces: FE size 0.5 → 0.25 m changes openings by 0.1–0.5% (3% in the cell row touching an interface). The correction itself changes openings by 5–17%.
* **Physics sanity.** Static cracks reproduce Cook–Erdogan shielding (stiff layer ahead) and anti-shielding (soft layer ahead) at the interfaces. Once past them, the tip in the stiff layer has K ≈ 1.12 × homogeneous, close to the edge-crack factor 1.12.

## Running

```bash
python src/tip.py                                    # build tip table
python src/run_fe25d.py 0.5 runs/fe25_hfb6_hfe0.5.npz  # FE layering correction, h = 1 m (~10 min, 4 cores)
python src/hfb6_run.py runs/fe25_hfb6_hfe0.5.npz runs/hfb6_h1   # HFB6 at h = 1 m
python tests/run_checker.py runs/hfb6_h1.json runs/check_h1    # ARMA checker notebook

# submitted run: h = 0.625 m, FE size 0.3125 m (FE ~1 h, run ~35 min, ~6 GB)
python src/run_fe25d.py 0.3125 runs/fe25_hfb6_h0.625.npz -70 60 193 400 0.625
python src/hfb6_run.py runs/fe25_hfb6_h0.625.npz runs/v/L_h0.625 --h 0.625 --energy

# extrapolated FE correction (second FE table at half the FE size)
python src/run_fe25d.py 0.25 runs/fe25_hfb6_h1_r4.npz
python src/hfb6_run.py runs/fe25_hfb6_hfe0.5.npz runs/v/L_h1_ext --fe-extrap runs/fe25_hfb6_h1_r4.npz

python tests/convergence.py runs/v/L_h0.625.npz:0.625 runs/v/L_h0.833.npz:0.8333 runs/v/L_h1.npz:1
python tests/verification_figures.py runs/v docs/verification
```
