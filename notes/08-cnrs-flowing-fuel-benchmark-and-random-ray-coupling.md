# Precursor drift in the CNRS flowing-fuel cavity

At the 0.5 m/s lid speed, the 96×96 deterministic calculation gives **−61.23 pcm** relative to stationary salt. The six published solutions give −63.0 to −60.7 pcm. Every precursor remains in the cavity, so a flat retention correction predicts **0 pcm**. The integral delayed yield is conserved as the emission profile shifts and its peak moves from the center to (0.730, 1.087) m. [Tiberga et al., Table 10](https://doi.org/10.1016/j.anucene.2020.107428)

## Specification and inputs

The cavity is 2 m square, invariant in the third direction. Power integrates to 1 GW for a 1 m depth. At 900 K the six-group macroscopic data already describe the homogeneous salt. All four sides have vacuum neutron boundaries, zero normal precursor current, zero normal fluid velocity and zero heat flux. The lid moves to the right. The other three walls have zero tangential velocity. AA′ samples increasing x at y = 1 m. BB′ samples increasing y at x = 1 m. The static fission profile is published only on AA′. Rotational symmetry gives a second check on BB′ against the same data. [Tiberga et al., Sections 2–3 and Appendix A](https://doi.org/10.1016/j.anucene.2020.107428)

| Salt property | Benchmark value |
|---|---:|
| Density at 900 K | 2000 kg/m³ |
| Kinematic viscosity ν | 0.025 m²/s |
| Volumetric heat capacity | 6.15 × 10⁶ J/(m³ K) |
| Volumetric thermal expansion coefficient | 2.0 × 10⁻⁴ K⁻¹ |
| Prandtl number | 3.075 × 10⁵ |
| Schmidt number | 2.0 × 10⁸ |
| Lid speed (Steps 0.1, 1.1 and 1.2) | 0.5 m/s |
| Reynolds number UL/ν at that speed | 40 |

The group order is fast to slow. Table A.22 assigns 3.240722 × 10⁻¹¹ J to each fission. The source file transcribes the four 6×6 scattering matrices in Tables A.17–20, including signed higher moments. Rows are incident groups. The SP₁ discretization uses P₀ transfers and the supplied P₁-corrected diffusion coefficients. The isothermal benchmark requires no microscopic material library. [Published PDF, Appendix A](https://repository.tudelft.nl/file/File_eaf2c38a-2085-4827-a7e0-0fccc9b552c8) · [Input arrays and solver](../transport2d/cnrs_flowing_fuel_benchmark.py)

| Group | Upper bound (MeV) | Σt (cm⁻¹) | Σf (cm⁻¹) | D (cm) | ν total | χ prompt | χ delayed |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 20 | .165512 | .00111309 | 2.80064 | 2.85517 | .353812 | .00430325 |
| 2 | 2.231 | .217253 | .00108682 | 1.84021 | 2.54532 | .523642 | .387734 |
| 3 | .4979 | .318009 | .00152219 | 1.13110 | 2.43328 | .121033 | .581848 |
| 4 | .02479 | .242093 | .00258190 | 1.44786 | 2.43127 | .00135457 | .0227947 |
| 5 | .005531 | .250351 | .00536326 | 1.39750 | 2.43330 | .000151226 | .00289130 |
| 6 | .0007485 | .272159 | .0144917 | 1.28252 | 2.43330 | .00000737236 | .000428935 |

| Family | βᵢ | λᵢ (s⁻¹) |
|---:|---:|---:|
| 1 | .000233102 | .0124667 |
| 2 | .00103262 | .0282917 |
| 3 | .000681878 | .0425244 |
| 4 | .00137726 | .133042 |
| 5 | .00214493 | .292467 |
| 6 | .000640917 | .666488 |
| 7 | .000605805 | 1.63478 |
| 8 | .000166016 | 3.55460 |

## Discrete transport and reactivity

For each lid speed we solve the steady incompressible Navier–Stokes equations in streamfunction–vorticity form. Centered interior differences and Woods wall vorticity enforce the tangential wall speeds. Taking a discrete curl of the corner streamfunction supplies shared, divergence-free face velocities for the cell balances. Each velocity in the sweep has its own flow solution.

For each source iteration, let $F=\sum_g\nu_g\Sigma_{f,g}\phi_g$. The eight cell balances determine the local rate of delayed emission,

$$
\nabla\!\cdot\!\left(\mathbf{u}C_i-\frac{\nu}{\mathrm{Sc}}\nabla C_i\right)+\lambda_i C_i=\beta_i F,
\qquad H_uF=\sum_i\lambda_i C_i.
$$

Each internal face has one signed current. We use second-order upwind reconstruction with donor-cell fallback next to a wall where the second upstream cell is absent. The physical precursor diffusivity is $1.25\times10^{-10}$ m²/s. The neutron solve receives a different production field in each energy group,

$$
q_g(\mathbf{x})=\frac{(1-\beta)\chi_{p,g}F(\mathbf{x})+\chi_{d,g}(H_uF)(\mathbf{x})}{k}.
$$

Both terms carry the same eigenvalue normalization. Source iteration updates $F$ from the flux of all six groups until its change, normalized to unit mean production, is below $10^{-9}$ in maximum norm.

Group leakage uses harmonic face diffusion and the Marshak vacuum condition φ + 2D ∂ₙφ = 0. For Step 1.2 the heat equation uses the same face velocities, thermal diffusivity ν/Pr and a uniform sink 10⁶(T−900) W/m³. Normalized fission power drives the heat equation. Cross sections scale with ρ/ρ₀ = 1 − α(T−900), and D scales inversely. Temperature and flux iterate together. The integrated heat balance requires a mean of 1150 K. Tiberga introduces buoyancy in Step 1.3 and omits Doppler feedback throughout. [Tiberga et al., Eqs. 1–2 and Steps 1.1–1.3](https://doi.org/10.1016/j.anucene.2020.107428)

### Eigenvalues and mesh dependence

| Cells | Static k | Static ρ (pcm) | Moving k | Drift Δρ (pcm) | Step 1.2 k | Heat Δρ (pcm) |
|---|---:|---:|---:|---:|---:|---:|
| 64×64 | 1.00470105 | 467.905 | 1.00407813 | -61.748 | 0.99269563 | -1141.969 |
| 96×96 | 1.00468969 | 466.780 | 1.00407199 | -61.232 | 0.99268695 | -1142.240 |

The comparisons below use calculated minus published reactivity in pcm, with ρ = 10⁵(1−1/k). Step 1.1 is relative to Step 0.2. Step 1.2 is relative to Step 1.1. Each participant supplies a numerical reference. The 2020 benchmark contains no experimental reactivity determination. [Tiberga et al., Tables 7, 10 and 12](https://doi.org/10.1016/j.anucene.2020.107428)

| Reference | Published static ρ | C−R | Published drift Δρ | C−R | Published heat Δρ | C−R |
|---|---:|---:|---:|---:|---:|---:|
| CNRS-SP1 | 411.3 | +55.48 | -62.5 | +1.27 | -1152.0 | +9.76 |
| CNRS-SP3 | 353.7 | +113.08 | -62.6 | +1.37 | -1152.7 | +10.46 |
| PoliMi | 421.2 | +45.58 | -62.0 | +0.77 | -1161.0 | +18.76 |
| PSI | 411.7 | +55.08 | -63.0 | +1.77 | -1154.8 | +12.56 |
| TUD-S2 | 482.6 | -15.82 | -62.0 | +0.77 | -1145.2 | +2.96 |
| TUD-S6 | 578.1 | -111.32 | -60.7 | -0.53 | -1122.0 | -20.24 |

The static offset from CNRS-SP₁ is +55.48 pcm. Refining from 64 to 96 cells per side changes it by 1.12 pcm. An independent diffusion calculation with Moltres gives 465.6 pcm, 1.18 pcm below this calculation. Moltres also gives −1142.2 pcm for Step 1.2, within 0.05 pcm here. The 96×96 mean temperature is 1150.000 K. The static offset therefore persists across two independent diffusion discretizations. [Park and Munk, Table 5](https://arfc.npre.illinois.edu/papers/park_verification_2022.pdf)

As an input check, the 36 P₀ transfer entries, group removal and diffusion coefficients, both spectra, βᵢ and λᵢ agree with the PSI participant’s SAMOFAR case after conversion to SI. Groupwise νΣf agrees to 1.4 × 10⁻⁷ relative, within the rounding of the printed factors. This checks the group order and units independently of agreement in k. [PSI SAMOFAR nuclear data](https://github.com/deOliveira-R/nuclearCavity/blob/b3f83cf192ff59f47df750bd2a503d935ae9fc89/rootCase/constant/neutroRegion/nuclearData)

### Where the delayed neutrons are born

| Lid (m/s) | Re | Coupled Δρ (pcm) | Flat Δρ (pcm) | Flat minus coupled (pcm) | Peak (x, y), m |
|---|---:|---:|---:|---:|---:|
| 0.0 | 0 | 0.000 | 0.000 | 0.000 | (1.000, 1.000) |
| 0.1 | 8 | -24.246 | 0.000 | 24.246 | (0.860, 1.000) |
| 0.2 | 16 | -38.180 | 0.000 | 38.180 | (0.810, 1.025) |
| 0.3 | 24 | -47.779 | 0.000 | 47.779 | (0.777, 1.040) |
| 0.4 | 32 | -55.241 | 0.000 | 55.241 | (0.748, 1.065) |
| 0.5 | 40 | -61.232 | 0.000 | 61.232 | (0.730, 1.087) |

The intermediate speeds extend Step 1.1 at fixed temperature. Table 10 supplies the 0.5 m/s endpoint. Table 15 varies power and buoyancy as well as lid speed. The 2D peak positions above use parabolic interpolation around the largest cell. They are predictions from the field solve. The archived arrays give centerline samples.

Integrating each precursor balance over the closed cavity gives $\int\lambda_i C_i=\beta_i\int F$. The largest relative defect across all eight families and six speeds on the fine grid was $3.3\times10^{-14}$. Thus the integrated retained fraction is 0.006882528 at every speed. The spatial importance of the decay locations changes.

We also applied the transpose of the static neutron operator on a separate 48×48 grid. If $T_u F_u=k_u F_u$ is the reduced production operator and $w_0$ is its static left eigenvector, the finite-change identity is

$$
k_u-k_0=\frac{w_0^T(T_u-T_0)F_u}{w_0^TF_u}.
$$

The direct reactivity change was −62.262295 pcm. The adjoint identity gave −62.262304 pcm. Freezing the right-hand source at its static shape in the same expression gave −62.365917 pcm. On this grid, the flux-shape response therefore changes the importance-weighted estimate by 0.104 pcm. Assigning every location equal importance misses 62.262 pcm.

### Centerline comparisons

The norm pairs below use the authors' full 201 equally spaced points including both walls, as archived for Tables 5, 6, 9 and 11. The first number is 100 ‖C−R‖₂/‖R‖₂. The second is max |C−R| in the units indicated for the row. Each denominator is the individual code's profile. The JSON also gives calculated values at the nine printed positions and separate norms against the CNRS numbers as rounded in print. At the walls we use the imposed velocities, reconstruct each fission group with its Robin boundary, and extend the adjacent cell value for scalars with prescribed zero normal gradient. [Versioned raw profiles](https://doi.org/10.5281/zenodo.3648639) · [Numerical results](../data/cnrs_benchmark_results.json)

| Velocity, max in 10⁻³ m/s | CNRS | PoliMi | PSI | TUD |
|---|---:|---:|---:|---:|
| AA ux | 0.10 / 0.117 | 0.16 / 0.232 | 0.62 / 0.851 | 0.14 / 0.16 |
| BB ux | 0.04 / 0.174 | 0.71 / 1.57 | 0.38 / 1.21 | 0.07 / 0.215 |
| AA uy | 0.12 / 0.141 | 1.41 / 1.38 | 0.57 / 0.694 | 0.17 / 0.185 |
| BB uy | 0.31 / 0.107 | 0.67 / 0.184 | 2.13 / 0.66 | 0.20 / 0.0768 |

| Profile, unit of maximum error | CNRS-SP1 | CNRS-SP3 | PoliMi | PSI | TUD-S2 | TUD-S6 |
|---|---:|---:|---:|---:|---:|---:|
| AA 0.2 fissions, 10¹⁷ m⁻³ s⁻¹ | 0.52 / 1.05 | 0.26 / 1.48 | 0.82 / 1.65 | 0.52 / 1.05 | 0.74 / 1.56 | 0.15 / 0.856 |
| BB 0.2 fissions, 10¹⁷ m⁻³ s⁻¹ | 0.52 / 1.05 | 0.26 / 1.48 | 0.82 / 1.65 | 0.52 / 1.05 | 0.74 / 1.56 | 0.15 / 0.856 |
| AA 1.1 delayed, 10¹⁶ m⁻³ s⁻¹ | 0.88 / 0.663 | 1.01 / 0.746 | 0.84 / 0.687 | 0.83 / 0.665 | 0.78 / 0.794 | 0.91 / 0.755 |
| BB 1.1 delayed, 10¹⁶ m⁻³ s⁻¹ | 0.89 / 1.28 | 0.97 / 1.29 | 0.92 / 1.55 | 0.97 / 1.63 | 0.81 / 1.7 | 0.91 / 1.63 |
| AA 1.2 temperature, K | 0.15 / 10.6 | 0.14 / 12.4 | 0.19 / 10.5 | 0.18 / 10.4 | 0.21 / 15 | 0.13 / 14.3 |
| BB 1.2 temperature, K | 0.26 / 43.6 | 0.26 / 43.5 | 0.25 / 31.6 | 0.21 / 26.9 | 0.27 / 36.2 | 0.22 / 34.5 |
| AA 1.2 Δfissions, 10¹⁶ m⁻³ s⁻¹ | 1.29 / 1.29 | 0.73 / 1.42 | 1.15 / 1.3 | 2.87 / 8.22 | 2.58 / 4.02 | 2.53 / 3.72 |
| BB 1.2 Δfissions, 10¹⁶ m⁻³ s⁻¹ | 1.02 / 0.758 | 0.70 / 1.47 | 0.99 / 0.966 | 1.15 / 1.28 | 3.21 / 3.25 | 2.29 / 2.36 |

At the center the static fission rate is 1.7980 × 10¹⁹ m⁻³ s⁻¹ against CNRS-SP₁’s 1.809 × 10¹⁹. At (0.75, 1) m, the moving delayed source is 2.4227 × 10¹⁷ m⁻³ s⁻¹ against 2.411 × 10¹⁷. The least resolved region is the moving lid. At (1, 2) m Step 1.2 gives 978.61 K against 935.0 K for CNRS-SP₁. The maximum BB′ temperature error falls from 62.0 to 43.6 K under refinement, despite a fine-grid relative L₂ of 0.26%. [Tiberga et al., Tables 6, 9 and 11](https://doi.org/10.1016/j.anucene.2020.107428)

## OpenMC 0.16.0 random ray

The OpenMC calculation uses the same 200 cm square, vacuum edges and unbounded z. Each rectangular lattice tile supplies a source region. A six-group HDF5 library is generated directly from Appendix A with `MGXSLibrary` and `XSdata`. For OpenMC's isotropic scattering source we set Σtr = 1/(3D) and subtract Σt−Σtr from within-group scattering. This preserves removal, absorption and all downscatter transfers. TUD-S₆ retained angular scattering through P₃, so it is a comparison across angular treatments. [OpenMC random-ray methods](https://docs.openmc.org/en/v0.16.0/methods/random_ray.html)

The tested 0.16.0 executable identifies source revision `617d35a5`. Its `s2` ray sampler draws random positions with directions confined to ±x. The square-cavity calculation uses randomized Halton sampling in position and angle and the `linear_xy` source approximation. Paths have 60 cm of inactive length and 450 cm of active length. [OpenMC sampler at the tested revision](https://github.com/openmc-dev/openmc/blob/617d35a5063c57796b43428bc401e627d2011046/src/random_ray/random_ray.cpp)

In the static pass every tile has the published prompt/delayed mixture. OpenMC then returns a six-group mesh flux tally. From that tally we reconstruct F, solve the eight moving-precursor equations and form r = (HᵤF)/F in each tile. For the next inner eigenproblem, the tile emits with the group vector (1−β)χp + rχd. Its sum multiplies νΣf and the normalized vector supplies χ. This keeps the spatially varying delayed source inside the neutron operator while using OpenMC's native eigenvalue solve. The next tally updates r. The outer residual is ‖HᵤF−rF‖₂/‖HᵤF‖₂. Closure is checked against the newly tallied F.

| Solver / seed (`20×20` tiles on `random_ray`) | Static $k_{\mathrm{eff}}$ | Moving $k_{\mathrm{eff}}$ ($0.5\text{ m/s}$) | Coupled drift $\Delta\rho$ (pcm) | Outer passes to $<2\times 10^{-4}$ | Family balance defect |
|---|---:|---:|---:|---:|---:|
| OpenMC `0.16.0` multigroup Monte Carlo (`MG-MC` check) | $1.0064 \pm 0.0013$ ($+631.7\text{ pcm}$) | — | — | — | — |
| OpenMC `0.16.0` `random_ray`, Halton seed `17` | $0.91460 \pm 0.00502$ | $0.91420 \pm 0.00502$ | $-48.63$ | $2$ ($2.33\times 10^{-5}$) | $2.2\times 10^{-16}$ |
| OpenMC `0.16.0` `random_ray`, Halton seed `739` | $0.91610 \pm 0.00498$ | $0.91572 \pm 0.00497$ | $-44.75$ | $2$ ($2.24\times 10^{-5}$) | $4.4\times 10^{-16}$ |

*(Boundary-condition note: Standard multigroup Monte Carlo on the identical 6-group `MGXSLibrary` gives $k_{\mathrm{eff}} = 1.0064 \pm 0.0013$ (`+631.7 pcm`, consistent with `TUD-S6`'s `+578.1 pcm`), whereas in OpenMC `0.16.0`'s 3D `random_ray` solver rays terminate immediately upon striking an all-vacuum boundary, requiring `distance_inactive = 0` on an unreflected box and introducing a negative static $k$ bias at moderate ray density (`350` rays/batch, `450 cm` active length) even as correlated-seed outer iteration converges the displaced-precursor source residual below $2.4\times 10^{-5}$ in two passes and resolves the negative drift reactivity shift despite $\sim 500\text{ pcm}$ single-run batch standard error.)*

The transport update on an individual characteristic is deterministic. OpenMC samples ray origins and directions for its angular and spatial integration. PRNG and randomized Halton sampling both leave sampling uncertainty. Reusing the seed across static and moving solves correlates their estimates, which helps resolve a small difference in reactivity. Changing the seed tests that cancellation. The quoted per-run batch errors apply to the individual eigenvalues. The deterministic SP₁ solve supplies the noise-free reference for the coupled iteration. [OpenMC random-ray user guide, sections on sampling and linear sources](https://docs.openmc.org/en/v0.16.0/usersguide/random_ray.html)

For saltwater, a total-retention test alone would accept a solver that accidentally used the static delayed source at every lid speed. A field-level regression can check family balance, the delayed-source profiles on both axes, and the signed change in reactivity together. The closed cavity isolates the effect of displacement from precursor escape.

## Reproduction

NumPy and SciPy suffice for SP₁. The OpenMC run also needs its Python package and matching executable. From the repository root, the following invocation reproduces the lid sweep, endpoint mesh refinement, the independent adjoint check and the paired ray calculations.

```sh
curl -fL https://zenodo.org/api/records/3648639/files/CNRS_raw_results.zip/content -o CNRS_raw_results.zip
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 OMP_WAIT_POLICY=PASSIVE \
  python transport2d/cnrs_flowing_fuel_benchmark.py --cells 64 96 \
  --reference-zip CNRS_raw_results.zip --endpoint-cells 144 --importance-cells 48 \
  --ray-cells 24 --seeds 17 739 --output cnrs_results.json
```

The script checks the archive's SHA-256 before scoring profiles. It can run without the archive to calculate the fields and table reactivity deltas alone. The full-precision sweep, individual code differences, profile norms, family-balance defects and OpenMC outer iterations are in the [committed JSON](../data/cnrs_benchmark_results.json).
