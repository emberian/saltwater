# What Still Feels Like Horseshit

An honest audit of what is broken, hand-waved, or unphysical—first in the published nuclear salt-water rocket (NSWR) literature, and second inside our own current solvers (`cambridge1d/` and `transport2d/`).

---

## 1. Horseshit in the published literature (already refuted here)

1. **One-group diffusion in a 6.15 cm pipe (Zubrin 1991).**
   Zubrin's plenum column has radius $R = 3.075\text{ cm}$—smaller than a single fast-neutron mean free path in water ($3\text{--}5\text{ cm}$). Applying one-group diffusion with a guessed material buckling $B^2 = 0.6136\text{ cm}^{-2}$ overpredicts criticality by two orders of magnitude: continuous-energy 3D Monte Carlo (`OpenMC 0.16.0` + `ENDF/B-VIII.0`) gives $k_{\mathrm{eff}} = 0.00766 \pm 0.00003$ at $\rho = 1.00\text{ g/cm}^3$ and $0.03069 \pm 0.00010$ at $\rho = 1.46\text{ g/cm}^3$ (and still $0.3948$ inside a $30\text{ cm}$ radial $\mathrm{BeO}$ reflector).

2. **Treating $2\text{ mol}\%\ \mathrm{UBr}_4$ as "dilute pure water" (Kraus, Read, & Shwageraus 2024).**
   Because $M(\mathrm{UBr}_4) = 555\text{ g/mol}$ vs. $M(\mathrm{H}_2\mathrm{O}) = 18.015\text{ g/mol}$, a $2\text{ mol}\%\ \mathrm{UBr}_4$ solution ($1.133\text{ mol/kg H}_2\mathrm{O}$) is **$38.6\text{ wt}\%$ heavy halide salt**. Feeding `IAPWS-IF97` pure-water density ($\approx 1.00\text{ g/cm}^3$) into Serpent reduces every macroscopic cross section by $\sim 31\%$ relative to physical solution density ($\sim 1.46\text{ g/cm}^3$), overestimates liquid partial water density vs. real brine specific heat by $\sim 30\%$, and ignores boiling-point elevation and vapor-liquid salt partitioning.

3. **Three internal inconsistencies in the 2024 1D baseline (Kraus et al. Tables II, V, VI).**
   - *Table II vs. Eq. (13):* Table II prints diffusion coefficient $D = 1.3386\text{ cm}$ ($B_m^2 = 0.002515\text{ cm}^{-2}$, $244\times$ smaller than Zubrin's buckling), while Eq. (13) substitutes $1.3386$ as $\Sigma_t\ [\mathrm{cm}^{-1}]$ in $R_e = R + \frac{2}{3\Sigma_t}$.
   - *Eq. (22) vs. Table V:* Kraus et al. write down the full Le Martelot–Saurel–Le Métayer (2013) equilibrium flashing sound speed in Eq. (22), which chokes the nozzle throat at $64.45\text{ bar}$ and $249.5\text{ m/s}$, but their Table V (`49.1 bar, 322.2 m/s, 37.7% steam`) actually evaluates Wood's *frozen* two-phase sound speed (omitting phase-change mass transfer in the sonic derivative).
   - *Eq. (19) burnup:* Table VI's single-pass $^{235}\mathrm{U}$ fission yield ($0.0025\%$) omits a core-volume factor and is $40.6\times$ larger than true single-pass burnup ($6.16 \times 10^{-5}\%$ at $1.67\text{ MJ/kg}$).

4. **Calling a bare boiling core a "salt-water rocket" when 76–93% of its heating is a subcooled water kettle.**
   Across $p_0 = 5 \to 200\text{ bar}$ in a $3\text{ m}$ bare core, boiling onset is geometrically pinned near $z_{\mathrm{boil}} \approx 0.54\text{--}0.63\text{ m}$ (the critical slab thickness of dense liquid solution), and $75.7\%\text{--}92.5\%$ of total energy deposition $E_{\mathrm{dep}}$ is single-phase sensible heating $\Delta h_{\mathrm{sub}}(p_0)$ prior to boiling. Once boiling starts, the downstream $2.4\text{ m}$ two-phase zone is a passive subcritical tail driven solely by neutron leakage from the upstream liquid plug.

5. **Assuming aqueous $\mathrm{UBr}_4$ or $\mathrm{UO}_2\mathrm{SO}_4$ stays dissolved to $584\text{ K}$ ($311\ ^\circ\mathrm{C}$).**
   Primary actinide hydrothermal data show that hydrated uranyl/uranium bromides hydrolyze and thermally decompose to solid $\mathrm{UO}_3\cdot\mathrm{H}_2\mathrm{O}$ / $\mathrm{UO}_3$ at $200\text{--}350\ ^\circ\mathrm{C}$ while evolving volatile $\mathrm{HBr}$ (Peterson 1961), and aqueous $\mathrm{UO}_2\mathrm{SO}_4$ undergoes liquid–liquid demixing above $286\ ^\circ\mathrm{C}$ (Secoy 1950). Precipitating solid fissile oxide onto chamber or reflector walls creates a localized stationary criticality and wall-burnout hazard while stripping fuel from the propellant stream.

---

## 2. What is STILL horseshit inside our own code right now

We should hold `cambridge1d/` and `transport2d/` to the same bar we just applied to Zubrin and Kraus et al. Five approximations in our current code are still placeholders for real physics:

1. **Scaled pure-water `CoolProp` EOS pretending to be a concentrated hydrothermal electrolyte (`transport2d/coupled_rz.py`).**
   Even with exact separated-flow mass conservation and salt heat-capacity corrections, our thermal-hydraulics still queries `CoolProp` (`IAPWS-IF97` / `IAPWS-95`) pure-water phase boundaries. A $1.13\text{ mol/kg}$ $1{:}4$ or $1{:}2$ electrolyte brine at $250\text{--}400\text{ bar}$ and $600\text{--}900\text{ K}$ does **not** follow pure water's critical point ($647.1\text{ K}, 220.64\text{ bar}$): just as in $\mathrm{NaCl}\text{--}\mathrm{H}_2\mathrm{O}$ (Driesner 2007), high-temperature electrolyte solutions exhibit a wide **vapor + hypersaline liquid immiscibility dome** extending well above $300\text{ bar}$ and $800\text{ K}$, plus $\mathrm{HF}/\mathrm{HBr}$ acid volatility. Calling $300\text{ bar}, 750\text{ K}$ uranium-salt solution "single-phase supercritical fluid" without an electrolyte EOS is thermodynamically wrong.

2. **Uncoupled 1D axial streamtubes pretending to be 2D $(r, z)$ hydrodynamics (`transport2d/coupled_rz.py`).**
   `solve_streamtube_th` marches $N_r$ concentric equal-area streamtubes independently with zero transverse pressure equilibration ($\partial p / \partial r \ne 0$, $u_r = 0$). In an externally moderated cylinder ($\mathrm{BeO}$ or $\mathrm{D}_2\mathrm{O}$ reflector), returning thermal neutrons peak fission power sharply near the outer wall ($r \to R$). In real 2D two-phase flow, peripheral boiling generates a radial pressure gradient that drives inward liquid/vapor crossflow (and risks a vapor blanket detaching liquid from the reflector wall). Independent 1D streamtubes cannot represent radial momentum exchange, recirculation, or wall dryout.

3. **Post-hoc scalar precursor retention (`keff * (1 - beta + beta_ret)`) instead of displaced-source moving-fuel transport.**
   `coupled_rz.py` runs static-eigenvalue OpenMC and adjusts $k_{\mathrm{eff}}$ afterward using streamtube precursor decay integrals (flat and $S_{\mathrm{fiss}}$-weighted). While $\beta \approx 650\text{ pcm}$ makes the static eigenvalue shift small at low inlet velocity, delayed neutrons decaying downstream in the boiling/steam tail have **different spatial and spectral adjoint importance** than prompt neutrons born in the upstream liquid plug, and at throat/nozzle velocities ($u \sim 300\text{--}1000\text{ m/s}$) prompt-neutron material advection ($u / v_{\mathrm{th}} \sim 0.1\text{--}0.4$) enters the streaming operator directly (Wienke 2005).

4. **Equilibrium flashing (`HEM`) and algebraic Zivi slip instead of finite-rate non-equilibrium two-fluid dynamics.**
   In a $0.5\text{--}3\text{ m}$ chamber with $10\text{--}400\text{ ms}$ transit time, bubble nucleation delay (metastable superheated liquid), finite interfacial heat transfer, and droplet Weber-number breakup govern void fraction and sonic choking. Neither instantaneous equilibrium (`HEM`) nor an algebraic cube-root slip correlation ($S = (\rho_L / \rho_V)^{1/3}$) captures flashing inception lag or dispersed mist transport.

5. **Static derivatives instead of true space-time boiling-neutronic eigenmodes, and missing radiative transfer above $1800\text{ K}$.**
   `photon_and_stability.py` computes exact steady Ledinegg slopes ($\partial \Delta p / \partial u_0 < 0$), reactivity partials, and choked-nozzle mass-flow sensitivities, pointing to $\tau_{\mathrm{transit}}$-delayed density-wave oscillations (~$1\text{ Hz}$). It does **not** yet integrate the time-dependent coupled PDEs or solve the linearized complex eigenvalue problem $\det(sI - \mathcal{J}(s)) = 0$ for the Hopf bifurcation boundary. And if any externally moderated cavity configuration were driven above $2000\text{ K}$, molecular dissociation ($\mathrm{H}_2\mathrm{O} \rightleftharpoons \mathrm{H}_2 + \mathrm{OH} + \mathrm{H} + \mathrm{O}$) and thermal radiation transport would dominate `IAPWS-95` enthalpy.

---

## 3. External libraries and solvers worth pulling in next

Rather than writing ad-hoc approximations from scratch, four mature external ecosystems map directly onto the gaps above:

| Physical gap | Recommended external tool / crate | Why it is the right tool |
|---|---|---|
| High-$P, T$ aqueous actinide speciation, hydrolysis, solid $\mathrm{UO}_3/\mathrm{UO}_2$ precipitation, and Pitzer/HKF brine thermodynamics | **`Reaktoro`** (C++/Python, HKF + Pitzer + SUPCRT/NEA-TDB uranium data) & **Driesner-style hydrothermal brine EOS** | Replaces scaled pure-water `CoolProp` with real vapor–brine immiscibility domes, boiling-point elevation, and oxide precipitation thresholds up to $1000\ ^\circ\mathrm{C}, 5\text{ kbar}$ |
| True 2D axisymmetric $(r, z)$ compressible non-equilibrium two-phase flow with radial crossflow | **Rust (`faer` + `rayon`)** or **`PyClaw` (`Clawpack`)** implementing the **Kapila / Le Martelot–Saurel–Le Métayer (2013) 5-equation / 6-equation hyperbolic two-fluid system** | Resolves $\partial p/\partial r$, radial crossflow away from reflector-heated walls, acoustic wavespeeds, and finite-rate flashing relaxation without 1D streamtube artifacts |
| Noise-free 2D $(r, z)$ moving-fuel transport, displaced delayed-neutron sources, and linear stability eigenvalues | **OpenMC `mgxs` (12–16 group $P_2$ collapse)** $\to$ **deterministic 2D $(r, z)$ $S_N$ transport + precursor PDE solver in Rust (`faer`) / Python (`scipy.sparse.linalg.eigs`)** | Eliminates Monte Carlo noise when computing exact Frechet Jacobians and complex Hopf stability eigenvalues $\lambda = \sigma + i\omega$ of coupled boiling-neutronic chugging, benchmarked point-by-point against continuous-energy OpenMC |
| High-temperature steam dissociation ($>2000\text{ K}$) and radiative heat transfer in gas-core / cavity regimes | **`Cantera`** ($\mathrm{H}\text{--}\mathrm{O}\text{--}\mathrm{F}\text{--}\mathrm{Br}\text{--}\mathrm{U}$ gas thermochemistry) + **`RADIS` / `HITEMP`** ($\mathrm{H}_2\mathrm{O}$ spectral/Planck/Rosseland opacities) | Covers the dissociation and radiative-cooling regime where undissociated `IAPWS-95` stops |

---

## 4. Concrete links to sibling repositories (where verification helps and where it does not)

Nuclear cross sections (`ENDF/B-VIII.0`) and water/brine equations of state belong to experiment, not pure deduction—dressing empirical reactor physics in formal jargon would be theater. Where our sibling repositories genuinely connect is **eliminating silent solver/discretization bugs** and **anchoring numerical claims in checkable receipts**:

- **[`obend`](https://github.com/emberian/obend)** (*Objective Bend*):
  - `obend`'s balance-law compiler (`#pde_solver` / `EndToEndPdeCert`), summation-by-parts weak-residual auditor (`laxWendroffWeakJudge`), and steady residual checker pattern (`devsim-dd1d@1`) directly address the class of bugs we found in Kraus et al. (2024) (computing frozen Wood sound speed instead of declared equilibrium Eq. 22, $3.5\%$ core-to-nozzle stagnation enthalpy drift) and in our own first root-finder draft. A standalone rational residual judge over exported 1D/2D steady states can mechanically verify cell-by-cell mass, momentum, stagnation-enthalpy, sonic-throat, and sign-change bracket invariants (`residualExceedsTolerance`, `sonicConditionViolated`, `unbracketedRoot`).
  - Once the coupled boiling + 6-group precursor system is linearized around an operating point, `obend`'s rational Hurwitz / Lyapunov / control-barrier judges (`sos-lyapunov-cbf@1`, `SymmetricHyperbolicEnergy`) can certify linear stability margins or check an explicit unstable density-wave eigenmode witness.
- **[`minidregg`](https://github.com/emberian/minidregg)** & **[`dregg`](https://github.com/emberian/dregg)**:
  - Model how multi-step engineering and scientific claims carry reproducible receipts rather than uncheckable prose: binding exact nuclear-data digests, geometry specs, Monte Carlo tally uncertainties, and conservation-audit verdicts into content-addressed evidence records (`Oracle` / evidence cells) where an invalid run is refused with the exact violated clause.
- **[`whatember`](https://github.com/emberian/whatember)** & **[`nextember`](https://github.com/emberian/nextember)**:
  - Workshop map and literature-survey provenance from which this study started.
