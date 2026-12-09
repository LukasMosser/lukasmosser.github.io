# HFB6 verification report

This report lists the checks applied to the HFB6 simulator and what they found. HFB6 has no reference solution. Confidence therefore has to come from six sources:

1. **Independent solutions** for every ingredient that has one.
2. **Convergence studies** in every discretisation parameter.
3. **Conservation and consistency checks** on the discrete system.
4. **Sensitivity runs** for every modelling choice that the benchmark does not fix.
5. **Checks of the delivered file**, beyond the organisers' format checker.
6. **An audit of the robustness of the solver.**

Two defects were found and fixed during this process: the operator symmetrisation (V3) and the Newton line-search fallback (V7). Every layered result reported here was regenerated afterwards.

Scripts are in `tests/`; figures are in `docs/verification/`.

## Summary

| # | Check | Result |
|---|---|---|
| V1 | Mesh convergence, layered case (h = 1.25, 1, 0.833, 0.625 m) | First-order convergence. A straight line in h fits all four levels to 0.01–0.35% at every output time. At 20 min the delivered h = 0.625 m run lies −1.7 / +2.3 / +0.7% (h_bot / h_top / L_max) from the h → 0 limit. A second route to the limit, using the extrapolated FE correction, agrees within 0.3–0.9%. **This is the dominant numerical error.** |
| V1 | Time step (CFL 0.5 / 0.25 / 0.125) | At 20 min, dimensions change by ≤ 0.12%. During the first minute they change by up to 0.65%. The time step is a minor error source. |
| V1 | Solver tolerances (front 1e-3 → 1e-4, Newton 1e-9 → 1e-11) | ≤ 0.14% at all snapshots. |
| V2 | Homogeneous limit against an **independent axisymmetric solver** | See V2: errors at 20 min are 0.2–0.5% at h = 1 and ≤ 0.24% at h = 0.625, and converge with h. |
| V3 | Layered elasticity operator against an **independent P2 finite-element solution** (plane strain) | The operator is as accurate as the homogeneous displacement-discontinuity discretisation. The FE correction converges at first order in the FE size and is the largest single contributor to the error of the FE-size-h/2 runs; Richardson extrapolation in the FE size removes most of it. FE mesh grading, far boundary and x-period are negligible (≤ 0.08%). The finite-element correction is essential: without it the opening errors reach 18%. **Defect found and fixed:** the Betti symmetrisation created 4–7% errors next to the interfaces. |
| V3 | Operator spectrum | Re(λ) > 0 and the symmetric part is positive definite. The asymmetry is 2.7% of the diagonal. |
| V3 | Tip asymptote (the universal toughness–viscosity solution) | Doubling the quadrature changes it by 3.4e-4. The viscosity limit β_m holds to 10 digits. It is checked again, in the transition regime, by V2. |
| V4 | Global energy balance | The discrete identity closes to 0.000%. The physical residual is 2.7–5.2%. It decreases with h and Δt, roughly linearly in h towards about 0.4%. |
| V5 | Model-form sensitivity: E′ used in the tip asymptote near an interface | Harmonic versus arithmetic averaging changes the final dimensions by ≤ 0.9%. A sharp switch at the interface is ill-posed: the time step collapses. |
| V5 | Initialisation (R₀ = 3.5 / 4.5 / 6 m) | ≤ 2.6% at 30 s, ≤ 0.75% from 1 min, ≤ 0.13% at 20 min: the memory of the start decays. |
| V6 | Organisers' checker plus 7 additional internal-consistency checks per snapshot | All pass. |
| V6 | Reproducibility | Bit-identical when re-run. |
| V7 | Newton robustness | **Defect found and fixed.** Fewer than 1 rejected step per 30 steps after the fix, against up to 1 in 3 before it. |

## V1 Discretisation convergence

![mesh](docs/verification/v1_mesh_dims.png)
![dt](docs/verification/v1_dt_dims.png)

The layered case was run at four cell sizes, h = 1.25, 1, 0.833 and 0.625 m, each with an FE size of h/2 (FE ratio r = 2) and the same CFL number. Two further runs, at h = 1.25 and 1 m, use the FE correction Richardson-extrapolated in the FE size (V3).

![h convergence](docs/verification/v1_h_convergence.png)

**The sequence is in the asymptotic range, at first order.**
* A straight line Q = Q₀ + A·h fits the four r = 2 levels to an rms residual of 0.01–0.35% of Q at every recorded time (every 30 s).
* First order is what the method predicts. Piecewise-constant collocation is O(h). The FE correction is O(h_fe) (V3), and h_fe is tied to h. The energy residual (V4) also falls linearly in h.
* The three-level Celik GCI (`tests/convergence.py`) gives a median GCI of 0.9%. However, its observed orders scatter (0.5 to the cap of 4) because successive differences are only a few times larger than the jitter of the front sampling. **The four-level fit at fixed order is the more robust estimator**, and it is used below.

**Two independent routes to the limit.**
* *Route A:* the four-level linear fit of the r = 2 sequence. It removes the fracture-plane error and the FE error together.
* *Route B:* linear extrapolation of the two runs with the extrapolated FE correction, which contain only the fracture-plane error.

At 20 min the routes give:

| | Route A | Route B | Difference |
|---|---|---|---|
| h_bot | 43.78 m | 44.05 m | 0.6% |
| h_top | 36.18 m | 36.52 m | 0.9% |
| L_max | 40.09 m | 39.98 m | 0.3% |

Route B amplifies the front-sampling jitter fivefold, because it extrapolates from two close levels. At intermediate times it therefore scatters by up to ±3%, but it shows no systematic offset from route A.

The 4-level Route A fit also predicted the h = 1 m extrapolated-correction run before it was computed. The prediction was (43.28, 37.13, 40.28) m and the run gave (43.33, 37.20, 40.26) m. This checks the split of the error into a fracture-plane part and an FE part.

**Time step and tolerances** (h = 1 m) are minor error sources: CFL 0.5 → 0.25 → 0.125 changes the dimensions by ≤ 0.12% at 20 min (≤ 0.65% in the first minute). Tightening the front tolerance to 1e-4 and the Newton tolerance to 1e-11 changes them by ≤ 0.14%.

## V2 Homogeneous limit against an independent axisymmetric solver

`tests/radial_reference.py` shares no code with the planar solver. Its formulation:

* Pressure-form elasticity from Sneddon's integrals, evaluated in closed form for piecewise-linear pressure.
* Cumulative finite volumes on faces that move with the radius.
* LEFM propagation, K_I = K_Ic, **without a tip asymptote**.
* A mesh graded towards the tip; the tip cell is 6e-5 R wide at N = 200.
* Variable-step BDF2 in time.

The reference is converged to about 1e-5 in its mesh (N = 100 → 800) and time step (Δt/t = 0.02 → 0.005). The start-up time (t₀ = 0.005 to 0.5 s) makes no difference by 30 s. Its maps reproduce Sneddon's closed forms to machine precision.

The comparison uses the HFB6 injection rate, fluid and toughness with E = 25 GPa and ν = 0.2 everywhere. At 20 min the dimensionless toughness is K_m ≈ 2.4, the transition regime. This exercises every part of the planar code except the layering.

| h | radius, max all t / after 2 min | opening at source | net pressure at r = 10 m | at 20 min: R, w₀, p |
|---|---|---|---|---|
| 1.25 m | 1.88 / 0.79 % | 0.91 / 0.72 % | 4.7 / 3.0 % | −0.45, +0.35, +0.84 % |
| 1 m | 0.57 / 0.55 % | 0.72 / 0.40 % | 3.0 / 2.1 % | +0.21, +0.18, +0.51 % |
| 0.833 m | 0.73 / 0.41 % | 0.52 / 0.29 % | 4.4 / 1.4 % | +0.18, +0.08, +0.32 % |
| 0.625 m | 0.35 / 0.33 % | 0.16 / 0.16 % | 2.1 / 1.0 % | +0.24, −0.04, +0.09 % |

![radial](docs/verification/v2_radial.png)

The radius error is at the ±0.3% level set by sampling the front from the level set. The opening and pressure errors decrease monotonically with h. The largest pressure errors occur at r = 10 m just after the front passes that point (around 1 min), where the net pressure varies steeply.

**Note for code comparison.** For a point source, the pressure at the injection point is logarithmically singular. A code's reported P01 pressure therefore depends on how it regularises the source; here P01 is the average over the source cells. The variation is of order (μ′Q / 2πw³)·Δln r, about 0.01 MPa on a net pressure of about 0.25 MPa. Differences of a few percent in P01 pressure between codes are expected even when every code is converged.

## V3 Layered elasticity operator

Layered elastic Green's functions have no closed form, so the operator is a hybrid. Each row has two parts:

* the analytical rectangular-dislocation kernel, scaled by the receiver layer's plane-strain modulus E′;
* a correction, T_layered − T_homogeneous(receiver layer), from a 3D Q1 finite-element model. The model is diagonalised in x by cosine and sine modes.

`tests/plane_strain_check.py` tests this construction on its x-invariant mode (plane strain). The crack spans z ∈ [−12, 15] m, across both interfaces, under uniform pressure. The reference is an independent P2 finite-element solution (scikit-fem) on a 2 km domain. Halving its mesh changes it by ≤ 0.6%.

![plane strain](docs/verification/v3_plane_strain_h1.0.png)

The opening errors are given in %, at interior cells.

| Operator | h = 1 m | h = 0.5 m |
|---|---|---|
| Homogeneous displacement-discontinuity baseline (same crack, E′ of the payzone) | 2.0–3.5 | 1.0–1.6 |
| **Hybrid, one-sided (used)** | 2.1–3.5, interface cells 2.4–2.9 | 1.2–1.6 |
| Hybrid, Betti-symmetrised (dropped) | interface cells 5.6 / 0.7 / 6.8 / 0.3 | 4.3 / −0.4 / 5.8 / −0.8 |
| No finite-element correction | up to 18 | up to 14 |

The one-sided hybrid is exactly as accurate as the homogeneous discretisation. Its error is the ordinary O(h) error of piecewise-constant collocation. It converges, and in the dynamic problem the tip asymptote removes most of it (V2).

Symmetrising the operator was intended to enforce Betti reciprocity. However, reciprocity holds for Galerkin operators, not for centre-point collocation across a modulus jump. Symmetrising creates alternating errors in the two cell rows next to each interface, and those errors do not shrink with h. It was removed. In the dynamic problem it had changed the final dimensions by ≤ 0.9% (V5).

**Finite-element resolution.** The correction is computed with elements of size h/2. In a 3D static test (a penny crack of radius 12 m at h = 1), halving the element size to h/4 changes:

| Location | Change |
|---|---|
| The two cell rows next to the stiff interface | +1.0% |
| Elsewhere | 0.1–0.5% |
| Volume | 0.36% |

**This turned out to be the dominant numerical error in the layered case.**

* *Plane strain, h = 1.25 m* (`tests/plane_strain_extrap.py`, FE ratio r = h/h_fe). The openings are compared with the converged correction, i.e. the extrapolation from r = 8 and 16. Values are max / mean over interior cells, in %.

  | r = 2 | r = 4 | r = 8 | r = 16 | extrapolated from r = 2, 4 | from r = 4, 8 |
  |---|---|---|---|---|---|
  | 2.40 / 1.28 | 1.47 / 0.79 | 0.77 / 0.41 | 0.38 / 0.21 | 0.58 / 0.30 | 0.08 / 0.04 |

  From r = 4 upwards the error halves with each doubling of r, i.e. it is first order in h_fe and largest at the stiff interface. Richardson extrapolation of the correction tables, C = 2C(h_fe/2) − C(h_fe), therefore removes most of it.
* *3D dynamics, h = 1.25 m.* Final dimensions (h_bot, h_top, L_max) relative to r = 2:

  | Correction | Final dimensions | Largest change at any snapshot |
  |---|---|---|
  | r = 4 | +1.1, −0.5, −0.4 % | up to +2.7% (h_bot, 1 min) |
  | Extrapolated from r = 2, 4 | +1.75, −1.1, −0.75 % | up to +3.2% |

  The shifts have the same sign and size as the h-trend of the r = 2 mesh sequence in V1. That sequence ties the FE size to h/2, so its slow, first-order "mesh" convergence is mostly this FE error, not the fracture-plane discretisation. This is consistent with V2, where the fracture-plane discretisation alone gives 0.2–0.5%.

The extrapolated correction is available as `--fe-extrap`. It provides the second, independent route to the converged limit in V1.

**Finite-element truncation.** Three other parameters of the FE model were checked and are negligible:

| Parameter (production value) | Variation | Effect |
|---|---|---|
| Mesh grading ratio away from the crack plane (1.3) | 1.15, 1.07 | ≤ 0.08% in opening (`tests/fe_grading_check.py`, plane strain, h = 1.25, r = 4) |
| Distance of the clamped far boundary (1000 m) | 500, 2000, 4000 m | ≤ 0.008% in opening (same test) |
| Period of the cosine/sine expansion in x (Lx = 400 m) | 200, 800 m | 5e-8 of the kernel (3D tables, h = 2, h_fe = 1) |

The truncation largely cancels because T_layered and T_homogeneous are computed on the same mesh.

## V4 Energy balance

`src/energy.py` accumulates every term of the net-pressure energy identity at each step:

  ∫ p_inj Q dt = ΔU_el + ∫D dt + Σ_L G_c,L ΔA_L + residual,

where G_c,L = K_Ic² / E′_L takes a different value in each layer, and ΔA_L is the area gained in layer L, from clipping the front polygon by layer.

![energy](docs/verification/v4_energy.png)

* **The discrete identity holds exactly** (0.000%): W − ΔU − D − N_Δt − W_tip − W_asym = 0. Here:
  * N_Δt = ½ΔwᵀKΔw is the dissipation of the implicit time step;
  * W_tip is the work done in the tip cells;
  * W_asym is the work of the non-symmetric part of the operator.

  So the flux, the source, the elasticity and the time stepping are mutually consistent. W_asym is 0.02% of the input, so the collocation operator is conservative in practice.
* **Physical residual** W − ΔU − D − Γ: this is energy the grid does not resolve, namely viscous dissipation in the sub-grid tip region (carried implicitly by the asymptote) and time-discretisation error.

| Layered h | Residual | Homogeneous h | Residual |
|---|---|---|---|
| 1.25 m | 5.1% | 1.25 m | 4.5% |
| 1 m | 4.2% | 1 m | 3.6% |
| 0.833 m | 3.5% | 0.833 m | 3.1% |
| 0.625 m | 2.7% | | |
| 1 m, CFL 0.25 | 3.5% | | |
| 1.25 m, extrapolated FE correction | 5.2% | | |

  It decreases with h and Δt, as expected; a linear fit in h extrapolates to about 0.4% at h = 0. The extrapolated FE correction leaves it unchanged (5.2% against 5.1% at h = 1.25), so the residual measures the fracture-plane discretisation, not the layering correction. At late times the partition is about 31% elastic, 39% fracture energy and 26% viscous. This is consistent with K_m ≈ 2.4, the toughness–viscosity transition.

## V5 Model-form and numerical sensitivities

![sensitivity](docs/verification/v5_sensitivity.png)

* **Tip asymptote at an interface.** The universal asymptote assumes a homogeneous medium. Near an interface the code uses the compliance-weighted (harmonic) mean of E′ along the segment from the cell to the front.
  * Using the stiffness-weighted (arithmetic) mean changes the final dimensions by ≤ 0.9% (≤ 1.1% at any snapshot).
  * Using the E′ of the tip cell, or of the front point, makes the inversion of the front position ill-posed. The front flips between layers and Δt collapses at t ≈ 80 s, when the front reaches the stiff interface. The averaging is a necessary regularisation, not merely a choice.
  * This is a modelling assumption. Every planar code with a tip asymptote has to make some version of it, and it is the main model-form uncertainty specific to HFB6.
* **Initialisation.** The radial K–M solution starts at R₀ = 4.5 m. Starting at R₀ = 3.5 m changes h_bot by 2.6% at 30 s, but by ≤ 0.12% at 20 min. Starting at R₀ = 6 m, which already reaches past both interfaces, changes h_bot by −1.1% and h_top by +1.35% at 30 s, and by ≤ 0.08% at 20 min. The 30 s snapshot therefore carries an initialisation uncertainty of about 1–2.5%.
* **The finite-element correction is essential.** Without it, h_bot changes by −12%, h_top by +14% and L by +6%. A row-scaled homogeneous kernel is not an acceptable approximation for this contrast.

## V6 Delivered file

* The organisers' checker (`tests/run_checker.py`) reports 0 issues and an injection efficiency of 1.
* `tests/output_consistency.py` checks each of the 9 snapshots for:
  * history values equal to the grid values at every observation point;
  * a valid front polygon, symmetric in x;
  * dimensions equal to the polygon extents;
  * each front contained in the next, so no recession;
  * a gridded volume within 2.4% of the reported volume (0.1% at 20 min; the 2 m output grid is coarse early on);
  * positive opening and finite pressure inside the front, null outside;
  * V = Q t to round-off.

  All pass.
* **Reproducibility:** a repeated run gives bit-identical output.

## V7 Solver robustness

The Newton backtracking accepted the last trial step even when no halving reduced the residual. With reused (chord) factors this occasionally diverged to 1e28. Each such step was retried at Δt/2, so no wrong step was ever accepted, but about a third of the layered steps were rejected. That made the result depend on the rejection history at the 0.3–0.5% level.

The fix: refactor the Jacobian when the factors are stale; with a fresh Jacobian, allow only a bounded non-monotone step, and otherwise declare failure. Newton failures in the h = 1.25 run fell from 37 to 1. The radial toughness and viscosity regression tests are unchanged.

## Results and uncertainty

**Delivered file:** the h = 0.625 m run with FE size 0.3125 m (`results/hfb6_h0.625.json`). Over all recorded times it is the run closest to the converged limit: rms deviation 2.1 / 2.5 / 1.6% (h_bot / h_top / L_max), against 2.3 / 2.9 / 1.9% for the h = 1 m run with the extrapolated correction. It passes the organisers' checker (0 issues, efficiency 1) and all checks in V6.

**Fracture dimensions** (m) at the output times. The columns are:
* *file:* the value in the delivered file.
* *limit A / B:* the h → 0 estimates from V1.
* *disc.:* the delivered value's deviation from limit A, which is the estimated discretisation error of the file.
* *tip E′:* the change when the tip modulus is averaged arithmetically instead of harmonically (V5); a model-form sensitivity, not an error.

| t (min) | h_bot: file | limit A / B | disc. | tip E′ | h_top: file | limit A / B | disc. | tip E′ | L_max: file | limit A / B | disc. | tip E′ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 8.44 | 8.92 / 9.43 | −5.5% | −0.2% | 8.35 | 8.17 / 8.11 | +2.1% | +0.6% | 8.86 | 8.80 / 8.40 | +0.7% | −0.6% |
| 1 | 11.76 | 12.29 / 12.11 | −4.3% | −0.3% | 10.81 | 10.52 / 10.24 | +2.8% | −0.0% | 11.74 | 11.66 / 11.62 | +0.7% | +0.0% |
| 2 | 16.38 | 16.86 / 17.21 | −2.9% | −0.2% | 14.04 | 13.60 / 13.27 | +3.3% | −0.2% | 15.46 | 15.43 / 15.67 | +0.2% | +0.5% |
| 3 | 19.68 | 20.05 / 20.26 | −1.8% | −0.3% | 16.47 | 15.99 / 16.14 | +3.0% | −0.5% | 18.07 | 17.96 / 17.42 | +0.6% | +0.6% |
| 5 | 24.59 | 25.01 / 25.09 | −1.7% | −0.4% | 20.19 | 19.71 / 19.68 | +2.5% | −0.1% | 22.08 | 21.94 / 21.44 | +0.6% | +0.2% |
| 7.5 | 29.12 | 29.68 / 28.30 | −1.9% | −0.2% | 23.96 | 23.42 / 23.14 | +2.3% | +0.1% | 25.96 | 25.06 / 26.05 | +3.6% | +0.3% |
| 10 | 32.84 | 33.41 / 33.68 | −1.7% | −0.2% | 27.12 | 26.46 / 27.10 | +2.5% | −0.0% | 29.54 | 28.90 / 27.97 | +2.2% | +1.1% |
| 15 | 38.56 | 38.88 / 39.42 | −0.8% | −0.9% | 32.40 | 31.61 / 31.63 | +2.5% | −0.0% | 35.41 | 35.08 / 35.11 | +1.0% | +1.0% |
| 20 | 43.04 | 43.78 / 44.05 | −1.7% | −0.3% | 37.00 | 36.18 / 36.52 | +2.3% | +0.0% | 40.36 | 40.09 / 39.98 | +0.7% | +0.9% |

**Observation points at 20 min.** The file value is followed by the route-A limit:

| Point | Opening | Net pressure |
|---|---|---|
| P01 | 0.715 → 0.708 mm | 0.237 → 0.242 MPa |
| P02–P08 | within 0.3–3.0% of the limit (largest at P03 and P07, nearest the fronts) | within 1.1–1.6% of the limit |

P01 is the injection point, where the pressure is log-singular and depends on the regularisation (V2).

**Uncertainty statement.**
* From 2 min onwards, the delivered dimensions are within 3.6% of the converged solution of this model; at 20 min, within 2.5%.
* The bias is systematic and known. The file underestimates downward growth into the compliant layer and overestimates upward growth into the stiff layer, by 1–3.5%. In other words, the file is slightly less asymmetric than the converged solution.
* The converged dimensions themselves are known to about ±1% (routes A and B).
* The 30 s snapshot carries an additional initialisation uncertainty of 1–2.5% (V5).
* The main model-form choice, the tip modulus near an interface, contributes ≤ 1.1%.
* Everything else (time step, tolerances, FE truncation, operator asymmetry) is below 0.2%.

**Possible improvement.** An h = 0.625 m run with the extrapolated correction would need an FE table at h_fe = 0.156 m (about 6 h on 4 cores). From the V1 error split, it would reduce the discretisation error of the file by a quarter (h_top) to a half (h_bot, L_max). It was not run; route A already quantifies the remaining error.
