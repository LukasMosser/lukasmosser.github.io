# HFB6 in the literature: what is known, how others solve it, and how this code compares

This review answers three questions:

1. What does the literature say about a hydraulic fracture growing across a contrast in elastic moduli, with no stress contrast?
2. Which numerical methods exist for planar 3D fractures in layered elastic media?
3. How does this code compare with them?

Section 4 also checks the submission against the official HFB6 description.

**How the search was done.** Web searches covered the hydraulic-fracture, fracture-mechanics and geomechanics literature up to December 2026. The official HFB6 description (Kanin and Lecampion, ARMA TCHF) and the closest methods papers were read in full; the others only from abstracts or citing papers. The last column of the reference list says which. The search found no paper that solves HFB6's exact configuration: a fluid-driven planar fracture in a three-layer medium with modulus contrast only, uniform stress and uniform toughness.

## 1 Conclusion

* **Physics.** The literature agrees that modulus contrast alone is a secondary containment mechanism next to stress contrast [5, 6, 7, 8]. It does not agree on the direction of the effect. Interface fracture mechanics [9], hydrogel experiments [10] and a 3D FE study [11] say that a fracture prefers the compliant layer. Some field-oriented numerical studies report that stiff neighbours promote height growth [12]. Our converged result is consistent with the first group. The fracture grows about 21% further into the compliant layer than into the stiff one: 43.8 m against 36.2 m at 20 min. It is clearly asymmetric, but not contained.
* **Methods.** Only one published planar 3D method treats bonded multi-layer elasticity rigorously: Siebrits and Peirce's Fourier-transform Green's function, with uniform asymptotic subtraction of the singular part [1, 2]. Their 2002 paper did not couple fluid flow. The modern multiscale level-set codes (ILSA, PyFrac) assume one elastic medium [13–18]. Their layered extensions cover stress layers [16, 17] and toughness layers [19], not modulus layers. Volume methods (FEM, XFEM, phase field) handle layering naturally, but they need very fine tip meshes [21–24].
* **Where this code sits.** It uses the same "analytical singular part plus numerical smooth part" idea as Siebrits and Peirce, but computes the numerical part with an x-modal finite-element model rather than Fourier transforms. It couples this to fluid flow and a multiscale tip asymptote. Two consequences follow, both quantified in VERIFICATION.md:
  * The interface effect sits in the numerical part, so it carries a first-order FE error at the interfaces.
  * The tip modulus near an interface is a modelling choice the literature does not settle.
* **The genuinely open question in HFB6** is the tip asymptote at a modulus interface in a coupled simulation. For the analogous stress-layer problem, Valov and Dontsov show that the standard asymptote loses accuracy as the front crosses the layer [16, 17]. No equivalent analysis exists for modulus layers.

## 2 Physics: does modulus contrast alone shape the fracture?

| Source | Method | Finding | Agreement with our HFB6 result |
|---|---|---|---|
| Cook and Erdogan 1972 [9] | Elasticity, crack ending at a bimaterial interface | The stress singularity at the interface is stronger or weaker than r^-1/2 depending on the moduli: a crack is drawn into a softer material and held back by a stiffer one. | Yes: more growth into the 15 GPa layer than into the 50 GPa layer. |
| Simonson, Abou-Sayed and Clifton 1978 [5] | LEFM | Containment depends on in-situ stress and on the layers' shear moduli. | Consistent. Our case isolates the modulus term. |
| van Eekelen 1982 [6] | Analysis | Modulus mainly affects width; its effect on containment is limited. | Partly. The asymmetry is moderate (about 21%), but the fracture is not contained. |
| Smith et al. 2001 [7] | 3D FE compared with industry approximations | Modulus contrast is "probably not an important parameter in terms of direct control of fracture height"; its main effect is on width, and some industry layered-modulus approximations give incorrect results. | Agrees on both points. Our run without the FE correction, a modulus-scaled shortcut, gets the asymmetry backwards. |
| Fung et al. 1987; Gu and Siebrits 2008 [8] | Numerical (cited second-hand) | Stiffness contrast alone has limited effect on height. A stiff pay zone works against containment. | Not directly comparable: in HFB6 the pay zone is intermediate in stiffness. |
| Tanikella, Sigallon and Dressaire 2024 [10] | Hydrogel experiments, two layers | Fractures started in the stiffer layer rapidly invade the softer one. Fractures started in the softer layer stay there. | Same direction: preference for the compliant side. |
| 3D FE study of layered formations, 2021 [11] | 3D FE | Fractures propagate mainly in lower-modulus layers. | Same direction. |
| Bedding-plane study, 2024 [12] | Numerical, with bedding planes | Stiff neighbours promote height growth; soft ones inhibit it. | Opposite. That study adds weak interfaces and stress effects that HFB6 excludes. |

**Reading.** HFB6 removes every other mechanism: stress, toughness and interface slip. It therefore measures the pure elastic-contrast effect that this literature argues about. Our converged answer: a moderate asymmetry towards the compliant layer, with the largest opening (0.96 mm) inside the compliant layer, 16 m below the injection point. This supports the fracture-mechanics view [9] and the experiments [10], and is consistent with the "secondary but not negligible" consensus [5–7].

## 3 Methods: planar 3D fractures in layered elastic media

| Method family | Layered elasticity | Near-interface accuracy | Tip and front | Fluid coupling | Typical verification |
|---|---|---|---|---|---|
| Single averaged modulus (most simulators, per [1]) | None | Errors grow with the modulus contrast and with thinner layers [1] | Any | Yes | Radial solutions |
| Stacked single-interface analytical solutions ("most rigorous" industry approach in 2002, per [1]) | Approximate | "can lead to significant errors in fracture width prediction" [1] | Any | Yes | Not reported |
| **Siebrits and Peirce 2002, MLAYER3D** [1], with uniform asymptotic solutions [2] | Exact for bonded layers: numerical Green's function from Fourier transforms, any number of layers | The singular high-wavenumber part, including the interface images, is subtracted analytically with a three-layer uniform asymptotic solution, so elements can touch interfaces [2] | Fixed mesh with partially fractured tip elements and correction factors. K_I is computed from the width using the **local** layer's G and ν (their Eq. 38) | None in that paper; growth by a K-based rule | Penny crack; penny crack across three layers; penny crack near a bimaterial interface |
| Peirce, Gu and Siebrits 2009 [3] | Layer-spring Green's functions (interfacial slip) | Analytical | Pseudo-3D | Yes | Comparisons |
| ILSA family: Peirce and Detournay 2008; Peirce 2015; Dontsov and Peirce 2017; Peirce 2016 and 2023 reviews [13–15, 18] | Homogeneous (a single E′) | Not applicable | Multiscale tip asymptote; accurate on coarse meshes | Yes | Radial and stress-layer solutions |
| ILSA with stress-layer asymptote: Valov, Dontsov et al. 2023 [16, 17] | Homogeneous; stress layers only | Not applicable | The standard asymptote "introduces significant errors when the fracture front crosses a stress layer"; a layer-corrected asymptote fixes this | Yes | Height-contained fracture |
| PyFrac (Zia and Lecampion 2020) [20]; transversely isotropic extension (Moukhtari, Lecampion and Zia 2020) [21] | Homogeneous isotropic or transversely isotropic | Not applicable | ILSA. The near-tip modulus depends on the propagation direction in the transversely isotropic case [21], the closest precedent to a position-dependent E′ in the asymptote | Yes | Radial and anisotropic solutions; open source |
| Toughness-layer studies, Peruzzo and Lecampion [19] | Homogeneous | Not applicable | ILSA with layered toughness | Yes | Scaling laws |
| Rectangular "ultrafast" model, Peshcherenko and Chuprakov 2021 [25] | Layered, with approximations | Approximate | Rectangular footprint only | Yes | Against commercial models |
| Volume methods: GEOS FE/FV [22], 3D XFEM for layered rock [23], phase field [24] | Natural: any layering | Limited by the mesh at the tip | Front along element faces, enrichment or regularised | Yes | Radial and laterally contained fractures; phase field needs very fine 3D meshes [24] |
| **This code** | Analytical rectangular-dislocation kernel × E′ of the receiver layer, plus an FE correction (T_layered − T_hom) that is exact in x (modal) and finite-element in (y, z) | Interface effects sit in the FE part: first-order error in the FE size at the stiff interface, removable by Richardson extrapolation (V3) | ILSA with the universal toughness–viscosity asymptote [26]. Near an interface, E′ is the compliance (harmonic) average between the cell and the front | Fully coupled Newton solve | Independent axisymmetric solver; independent P2 FE check of the operator; energy audit; 4-level convergence with error bars |

**Comparison with the closest method [1, 2].**
* *Same principle.* Both split the operator into an analytical singular part and a numerically computed smooth remainder. Both exploit translation invariance along the layers: [1] stores one influence set per layer-parallel offset; we use modes in x.
* *What differs in the analytical part.* Siebrits and Peirce put the interface images into the analytical part (the uniform asymptotic solution). Their remainder is therefore smooth even for elements touching an interface. Our analytical part is the homogeneous kernel of the receiver layer only, so the interface effect sits in the FE correction. That is why our FE error is first order and largest at the stiff interface (V3: 2.4% at h_fe = h/2 in plane strain). Their construction avoids that error by design; we remove it numerically by Richardson extrapolation.
* *What ours gains.* No layered propagator matrices or asymptotic solutions need to be derived. Any layering in z, or a graded modulus, is handled by the same FE model. The cost is about 1 h of precompute per mesh.
* *The tip.* [1] uses the local layer's modulus in K_I. It does not couple fluid flow and does not invert an asymptote for the front position. In our coupled ILSA, using the local or the front layer's modulus made the front inversion ill-posed and the time step collapsed (V5). Averaging is needed. A different average (arithmetic instead of harmonic) changes the dimensions by ≤ 1.1%.

**What no published method covers.** A fluid-coupled multiscale tip asymptote that accounts for a modulus interface ahead of or behind the tip. Valov and Dontsov's stress-layer analysis [16, 17] shows the standard asymptote causes "horn" artefacts and about one element of overshoot at stress layers. A similar mesh-scale error at modulus interfaces is plausible, and is consistent with our first-order convergence. We bound it empirically (four-level fit, two independent routes to the limit), not analytically.

**Implications for the HFB6 cross-code comparison.** Submissions will likely differ for four reasons:
1. *How they treat layered elasticity.* An averaged or modulus-scaled operator can reverse the asymmetry: −12% / +14% in our test.
2. *Which tip modulus they use near interfaces.* About 1% here; potentially unstable with a sharp switch.
3. *First-order mesh error at interfaces.* 2–3% at h ≈ 0.6 m here.
4. *How they regularise the point source,* for the P01 pressure.

Volume-method codes will avoid (1) and (2), but will need very fine meshes to control (3).

## 4 The submission against the official HFB6 description

Requirements are taken from the HFB6 PDF and the repository README (ARMA TCHF, 2026–27 benchmarks; deadline January 15, 2027).

| Requirement | Status |
|---|---|
| File named HFB6.JSON (Sec. 5.1) | **Fixed:** `results/HFB6.JSON` (it was `hfb6_h0.625.json`). |
| Snapshots at 0.5, 1, 2, 3, 5, 7.5, 10, 15, 20 min; 51 × 56 grid at 2 m; P01–P08 histories every 30 s; volume and dimensions | Pass (checker and `tests/output_consistency.py`). |
| Front closing node not repeated; no NaN or Infinity; null for undefined pressure; zero opening outside | Pass (checked). |
| Mandatory metadata (14 fields, typed) | Present. **Open:** `modeler` must be names and affiliations; it is still "No information". |
| `hardware`: CPU model and core count | **Fixed:** Intel Xeon @ 2.30 GHz, 4 vCPUs. |
| `wall_time_s` includes numerical initialisation | **Fixed:** now 5684 s, the FE precompute (3738 s) plus the run (1947 s), stated in comments. The FE precompute is problem-specific, so it is counted. If the organisers treat it as separate pre-processing, the run alone is 1947 s. |
| `mesh_size_*`: smallest and largest edges over all computational meshes, or a defined length | Fracture-plane cell size, with the FE mesh defined in comments, as Sec. 5.2.1 allows. |
| `code_availability` "other" needs an explanation in comments | **Fixed.** |
| Optional `git_commit` | **Added.** |
| Participation restricted to codes "with a published description"; a code description of at most one page, with at least one reference describing the code | **Open, and the largest gap.** No published description of this code exists yet. `CODE_DESCRIPTION.md` is longer than one page. Options: a short preprint (for example on arXiv) before January 15, 2027, or asking the organisers whether a public report (code description plus VERIFICATION.md) qualifies. |
| Registration through the organisers' form; upload to the OneDrive folder they provide | Open: a step for you. |

## References

The last column records how much of each source was read: **F** full text read, **P** partly read, **A** abstract, catalogue or citing papers only.

| # | Reference | Read |
|---|---|---|
| 1 | E. Siebrits, A. P. Peirce. An efficient multi-layer planar 3D fracture growth algorithm using a fixed mesh approach. *Int. J. Numer. Meth. Engng* 53:691–717, 2002. [pdf](https://personal.math.ubc.ca/~peirce/Siebrits_Peirce_Multilayer_IJNME2002post.pdf) | F |
| 2 | A. P. Peirce, E. Siebrits. Uniform asymptotic approximations for accurate modeling of cracks in layered elastic media. *Int. J. Fracture* 110:205–239, 2001. [pdf](https://personal.math.ubc.ca/~peirce/peirce%20siebrits%20FRAC%20Paper%20post.pdf) | P |
| 3 | A. P. Peirce, H. Gu, E. Siebrits. Uniform asymptotic Green's functions for efficient modeling of cracks in elastic layers with relative shear deformation controlled by linear springs. *Int. J. Numer. Anal. Meth. Geomech.* 33:285–308, 2009. [pdf](https://personal.math.ubc.ca/~peirce/IJNAME_Peirce_Gu_Siebrits_V33_pp285_308_2009.pdf) | A |
| 4 | E. Kanin, B. Lecampion. ARMA Hydraulic Fracture Benchmark HFB6: Hydraulic fracture growth across contrasts in elastic properties. ARMA TCHF, 2026. [repo](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks) | F |
| 5 | E. R. Simonson, A. S. Abou-Sayed, R. J. Clifton. Containment of massive hydraulic fractures. *SPE J.* 18(1):27–32, 1978. [record](https://www.osti.gov/biblio/7322008) | A |
| 6 | H. A. M. van Eekelen. Hydraulic fracture geometry: fracture containment in layered formations. *SPE J.* 22(3):341ff, 1982 (doi 10.2118/9261-PA). [record](https://www.osti.gov/biblio/6751426) | A |
| 7 | M. B. Smith et al. Layered modulus effects on fracture propagation, proppant placement, and fracture modeling. SPE paper, 2001. [abstract](https://www.researchgate.net/publication/254512102_Layered_Modulus_Effects_on_Fracture_Propagation_Proppant_Placement_and_Fracture_Modeling) | A |
| 8 | Fung, Vijayakumar, Cormack (1987); Gu, Siebrits (2008), *Effect of formation modulus contrast on hydraulic fracture height containment*. Both known only through citing papers, e.g. [OSTI 1513105](https://www.osti.gov/pages/servlets/purl/1513105). | A |
| 9 | T. S. Cook, F. Erdogan. Stresses in bonded materials with a crack perpendicular to the interface. *Int. J. Eng. Sci.* 10:677ff, 1972. [NASA record](https://ntrs.nasa.gov/citations/19720057730) | A |
| 10 | S. S. Tanikella, M. C. Sigallon, E. Dressaire. Dynamics of fluid-driven fractures across material heterogeneities. arXiv:2407.10298, 2024. [arXiv](https://arxiv.org/abs/2407.10298) | A |
| 11 | Three-dimensional simulation of hydraulic fracture propagation height in layered formations. *Environ. Earth Sci.*, 2021. [link](https://link.springer.com/article/10.1007/s12665-021-09728-x) | A |
| 12 | Numerical simulation study of fracture height growth considering the influence of bedding planes. *Comput. Geotech.*, 2024. [link](https://www.sciencedirect.com/science/article/abs/pii/S0266352X24000806) | A |
| 13 | A. Peirce, E. Detournay. An implicit level set method for modeling hydraulically driven fractures. *CMAME* 197:2858–2885, 2008. [pdf](https://personal.math.ubc.ca/~peirce/Peirce_Detournay_ILSA_CMAME_197_2858to2885.pdf) | A |
| 14 | A. Peirce. Modeling multi-scale processes in hydraulic fracture propagation using the implicit level set algorithm. *CMAME* 283:881–908, 2015. [pdf](https://personal.math.ubc.ca/~peirce/Peirce_CMAME_283_p881_908_2015.pdf) | A |
| 15 | E. V. Dontsov, A. P. Peirce. Multiscale implicit level set algorithm (ILSA) for hydraulic fracture propagation with viscous, toughness and leak-off asymptotics. *CMAME* 313, 2017. [pdf](https://personal.math.ubc.ca/~peirce/Dontsov_Peirce_ILSA_MKC_CMAME_313_2017.pdf) | A |
| 16 | A. V. Valov, E. V. Dontsov. On the layer crossing problem for a semi-infinite hydraulic fracture. arXiv:2305.13176, 2023. [arXiv](https://arxiv.org/abs/2305.13176) | P |
| 17 | A. V. Valov, E. V. Dontsov, A. N. Baykin, S. V. Golovin. An implicit level set algorithm for hydraulic fracturing with a stress-layer asymptote. arXiv:2305.13714, 2023. [arXiv](https://arxiv.org/abs/2305.13714) | P |
| 18 | A. Peirce. The tipping point: how tip asymptotics can enhance numerical modeling of hydraulic fracture evolution. In *Mechanics of Hydraulic Fracturing*, Wiley/AGU, 2023. [pdf](https://personal.math.ubc.ca/~peirce/Peirce_AGU_Chapter.pdf) | P |
| 19 | C. Peruzzo, B. Lecampion. How contained hydraulic fractures emerge from layers of alternating fracture toughness. 85th EAGE Annual Conference, 2024 (doi 10.3997/2214-4609.2024101771). | A |
| 20 | H. Zia, B. Lecampion. PyFrac: a planar 3D hydraulic fracturing simulator. *Comput. Phys. Commun.* 255:107368, 2020. [arXiv](https://arxiv.org/abs/1908.10788) | A |
| 21 | F.-E. Moukhtari, B. Lecampion, H. Zia. Planar hydraulic fracture growth perpendicular to the isotropy plane in a transversely isotropic material. *J. Mech. Phys. Solids*, 2020 (doi 10.1016/j.jmps.2020.103878). | A |
| 22 | R. R. Settgast et al. A fully coupled method for massively parallel simulation of hydraulically driven fractures in 3-dimensions. *Int. J. Numer. Anal. Meth. Geomech.*, 2017. [link](https://onlinelibrary.wiley.com/doi/10.1002/nag.2557) | A |
| 23 | 3D XFEM for fluid-driven fracturing of layered anisotropic rock. *CMAME*, 2025. [link](https://www.sciencedirect.com/science/article/abs/pii/S004578252500235X) | A |
| 24 | On the hydraulic fracturing in naturally-layered porous media using the phase field method. arXiv:2307.11168, 2023. [arXiv](https://arxiv.org/abs/2307.11168) | A |
| 25 | Peshcherenko, Chuprakov. An ultrafast simulator for 3D propagation of a hydraulic fracture with rectangular shape. *Eng. Fract. Mech.* 243, 2021. | A |
| 26 | D. I. Garagash, E. Detournay, J. I. Adachi. Multiscale tip asymptotics in hydraulic fracture with leak-off. *J. Fluid Mech.* 669:260–297, 2011. | A |
| 27 | B. Lecampion, A. Bunger, X. Zhang. Numerical methods for hydraulic fracture propagation: a review of recent trends. *J. Nat. Gas Sci. Eng.* 49:66–83, 2018. [pdf](https://infoscience.epfl.ch/record/232396) | A |
| 28 | V. I. Shukalo, A. V. Valov, A. N. Baykin. Acceleration methods for the planar 3D ILSA hydraulic fracturing model. arXiv:2606.20025, 2026. [arXiv](https://arxiv.org/abs/2606.20025) | A |

Entries marked A were not read in full. Their details (page ranges, author lists for [11], [12], [23], [24]) should be checked before formal citation.
