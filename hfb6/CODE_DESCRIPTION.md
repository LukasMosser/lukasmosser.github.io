# Code description: planar3d-layered-ilsa

This is a one-page description of the code used for the HFB6 submission.

## Formulation

* **Fracture.** A single planar fracture in the plane y = 0 of an infinite, piecewise-homogeneous, isotropic linear-elastic medium. The medium has three layers bounded by the planes z = ±5 m, with perfectly bonded interfaces.
* **Fluid.** A Newtonian fluid with Poiseuille flow between the faces: q = −w³/μ′ ∇p, where μ′ = 12μ. There is no fluid lag and no leak-off.
* **Propagation.** Quasi-static. The criterion is K_I = K_Ic everywhere along the front (LEFM).
* **Elasticity.** The relation between net pressure and opening is p(x) − σ_y = ∫ G(x, x′) w(x′) dA′. Here G is the traction Green's function of the layered medium for an opening displacement discontinuity in the plane y = 0.
* **Hybrid operator.** G is not known in closed form, so a hybrid operator is used. It is the sum of two parts:
  * the homogeneous full-space hypersingular kernel, scaled by the plane-strain modulus E′ of the receiver's layer;
  * a correction equal to the difference between the layered and homogeneous traction responses, computed with 3D finite elements.

## Spatial discretization

* **Mesh.** Uniform Cartesian cells of size h (0.625 m in the submitted run) in the fracture plane, aligned with the layer interfaces. Mirror symmetry about x = 0 is exploited.
* **Homogeneous part.** Piecewise-constant rectangular displacement discontinuities with centre-point collocation.
* **Layered correction, mesh.** 3D trilinear-hexahedral finite elements on the half space y ≥ 0 (by symmetry), with element size h/2 (0.3125 m in the submitted run). The mesh is graded (ratio 1.3) to a clamped boundary at 1 km in y and z. Optionally, the correction is Richardson-extrapolated from element sizes h/2 and h/4, C = 2C(h/4) − C(h/2), which removes most of its first-order FE error. The fracture plane carries a prescribed normal displacement and zero shear traction.
* **Layered correction, solution.** The layers are invariant in x and the mesh is uniform in x, so the discrete operator is block-diagonalised exactly by discrete cosine/sine transforms in x. One sparse 2D (y, z) factorisation per mode gives the full translation-invariant influence table.
* **No symmetrization.** The operator is used as assembled, row by row for each receiver. A collocation operator across a modulus jump is not symmetric, and enforcing Betti symmetry was found to cause 4–7% errors next to the interfaces (verified against an independent finite-element solution).
* **Tip region.** Tip and ribbon cells follow the implicit level set algorithm (ILSA; Peirce and Detournay 2008).
  * The tip asymptote is the universal toughness–viscosity solution for a steadily moving semi-infinite crack (Garagash, Detournay and Adachi 2011). It is computed in-house from its non-singular integral equation and tabulated.
  * Tip-cell volumes are exact area integrals of the asymptote over the partially filled cell.
  * Near an interface, the asymptote uses the compliance-averaged E′ along the segment from the cell to the front.
* **Front reconstruction.** First-order fast marching. The reported front is the zero contour of the level set.
* **Flow.** Finite volumes on the same grid, with arithmetic-mean edge openings.

## Time stepping

* **Time integration.** Implicit Euler for the lubrication equation. Each step solves the coupled elasticity–lubrication system, with unknowns channel openings and tip-cell pressures.
* **Solver.** Newton's method with an exact Jacobian, column equilibration, backtracking line search and reuse of the LU factors (chord iterations).
* **Front iteration.** The front position is found by fixed-point iteration on the ribbon-cell asymptote inversion, with tolerance 10⁻³ h.
* **Step size.** Δt = 0.5 h / V_max, limited to a growth of 1.5× per step and landing exactly on output times. A step that fails to converge is halved.
* **Initial condition.** The radial K–M solution at R₀ = 4.5 m (t₀ ≈ 5 s), which lies inside the payzone.

## Accuracy

Verification is reported in VERIFICATION.md. Convergence is first order in h. At 20 min the submitted run differs from the h → 0 limit by −1.7% (h_bot), +2.3% (h_top) and +0.7% (L_max). The time step, tolerances and FE truncation each contribute ≤ 0.2%.

## Code

* **Language and libraries.** Python, with numpy, scipy (dense LU and SuperLU), numba and contourpy.
* **Origin.** All fracture-mechanics code was written for this benchmark. No other hydraulic-fracture simulator was used.

## References

* Peirce, A. and Detournay, E. (2008). An implicit level set method for modeling hydraulically driven fractures. *Comput. Methods Appl. Mech. Engrg.* 197, 2858–2885.
* Garagash, D. I., Detournay, E. and Adachi, J. I. (2011). Multiscale tip asymptotics in hydraulic fracture with leak-off. *J. Fluid Mech.* 669, 260–297.
* Crouch, S. L. and Starfield, A. M. (1983). *Boundary Element Methods in Solid Mechanics.* Allen & Unwin.
