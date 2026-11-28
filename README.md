# saltwater

Does Zubrin's nuclear salt-water rocket reach a steady reaction zone? A coupled steady-state reactor-physics and two-phase compressible-flow study.

Zubrin's concept (AIAA 90-2371, 1990; JBIS 44, 371-376, 1991) runs an aqueous uranium-salt solution out of an absorbing tube bundle and lets it go critical in an open plenum. His own calculation is a one-group, constant-density diffusion estimate whose fission yield and specific impulse are assumed rather than solved. A 2024 Cambridge study (Kraus, Read, and Shwageraus, ANS NETS 2024, doi `10.13182/NETS24-43974`) couples 1D one-group moving-fuel diffusion to pure-water `IAPWS-IF97` thermal hydraulics and finds that Zubrin's column is deeply subcritical, while meter-scale bare cores hit a boiling-induced power ceiling around $1.67\text{ MJ/kg}$ ($12.7\text{ MN}$ thrust at $91.5\text{ s}$ specific impulse). Their model omits delayed-neutron precursor drift, external radial reflectors, non-local gamma heating, electrolyte brine thermodynamics, 2D $(r, z)$ transport, and hydrodynamic/neutronic stability.

**The central transport question:** *does a flowing fissile solution keep fissioning after it boils?* Useful rocket performance requires depositing substantial fission energy into propellant that has already expanded into low-density vapor or supercritical fluid. Answering that requires 2D/3D continuous-energy neutron-photon transport, separated-flow / non-equilibrium multiphase thermodynamics, and coupled stability analysis.

Scope: steady and quasi-steady coupled neutronics, radiation heating, and compressible multiphase thermal hydraulics, as for liquid- and vapor-core nuclear rockets. Not in scope: transient radiation hydrodynamics of prompt-supercritical assemblies.

---

## Key findings so far

1. **Primary-source recovery and audit of Kraus, Read, & Shwageraus (2024)** (`notes/01-cambridge-text-and-buckling-check.md`, `cambridge1d/`):
   - All corrupted Cambria Math PUA glyphs in the NETS 2024 proceedings PDF were deterministically decoded, recovering Table II and Eqs. (1)–(22) in full. Table II prints diffusion coefficient $D = 1.3386\text{ cm}$ ($M^2 = 59.40\text{ cm}^2$, $B_m^2 = 0.002515\text{ cm}^{-2}$—**$244\times$** smaller than Zubrin's assumed $0.6136\text{ cm}^{-2}$), whereas Eq. (13) uses $1.3386$ as $\Sigma_t\ [\mathrm{cm}^{-1}]$.
   - Continuous-energy `OpenMC 0.16.0` (`ENDF/B-VIII.0`) reproduces Table II's $\Sigma_a = 0.02250\text{ cm}^{-1}$ to $0.15\%$ at $\rho = 1.0027\text{ g/cm}^3$, proving the 2024 Serpent model used pure-water density for a $38.6\text{ wt}\%\ \mathrm{UBr}_4$ solution whose physical liquid density is $\sim 1.46\text{ g/cm}^3$.
   - Our 1D coupled solver (`cambridge1d/`) reproduces every benchmark and parametric sweep in Kraus et al. ($E_{\mathrm{dep}} = 1.702\text{ MJ/kg}$ vs. $1.67\text{ MJ/kg}$ on the $3\text{ m}$ core) and isolates three internal discrepancies in their Tables V–VI: Wood frozen throat sound speed ($49.15\text{ bar}, 322.2\text{ m/s}$) vs. full equilibrium Eq. (22) ($64.45\text{ bar}, 249.5\text{ m/s}$), a $3.5\%$ stagnation-enthalpy offset at nozzle entry, and a missing core-volume factor ($40.6\times$) in Eq. (19)'s burnup.

2. **Benchmark qualification and direct 3D Monte Carlo on Zubrin's column** (`notes/02-1d-reproduction-and-validation.md`):
   - `OpenMC 0.16.0` + `ENDF/B-VIII.0` is qualified against Oak Ridge `HEU-SOL-THERM-013` Case 1 ($k_{\mathrm{calc}} = 0.9979 \pm 0.0004$ vs. $1.0012 \pm 0.0026$) and JAERI STACY `LEU-SOL-THERM-004` Case 1 ($0.9998 \pm 0.0004$ vs. $0.9996 \pm 0.0009$), plus the NRTS spherical $\mathrm{UF}_6/\mathrm{D}_2\mathrm{O}$ gas-core cavity experiments of Kunze et al. (1972) (`transport2d/cavity_benchmark.py`).
   - Direct 3D continuous-energy Monte Carlo on Zubrin's $R = 3.075\text{ cm}, L = 65\text{ cm}$ column gives **$k_{\mathrm{eff}} = 0.00766 \pm 0.00003$** bare at $\rho = 1.0027\text{ g/cm}^3$ ($5.4\times$ below 1D diffusion's $0.0415$), **$0.03069 \pm 0.00010$** bare at $\rho = 1.46\text{ g/cm}^3$, **$0.1187$** with a $2\text{ cm}$ radial water film, and **$0.3948$** inside a $30\text{ cm}$ solid $\mathrm{BeO}$ reflector.

3. **Physical mechanism of the bare boiling ceiling & Ledinegg instability** (`transport2d/photon_and_stability.py`):
   - Across $p_0 = 5 \to 200\text{ bar}$ in the $3\text{ m}$ bare core, boiling onset is geometrically pinned at $z_{\mathrm{boil}} \approx 0.54\text{--}0.63\text{ m}$ (the critical slab thickness of the liquid), and **$75.7\%\text{--}92.5\%$** of total $E_{\mathrm{dep}}$ is single-phase liquid sensible heating $\Delta h_{\mathrm{sub}}(p_0)$ before a single bubble forms.
   - At fixed critical power $P^* = 24.13\text{ GW}$, the unthrottled boiling channel sits on a **negative-slope Ledinegg branch** ($\partial \Delta p / \partial u_0 = -0.206\text{ bar/(m/s)} < 0$), requiring upstream feed-bundle orifice throttling, while two-phase vapor choking at a fixed nozzle throat doubles static negative power feedback at zero frequency but introduces a $\tau_{\mathrm{transit}} \approx 0.44\text{ s}$ phase-lagged density-wave feedback path.

---

## Repository layout

- `START.md`: initial problem sequence and framing.
- `TERMINAL.md`: session rules and primary-source standards.
- `HORSESHIT.md`: candid register of unphysical assumptions—both in the published NSWR literature and in our own current solvers—plus concrete external libraries (`Reaktoro`, 2D axisymmetric Kapila two-fluid CFD, deterministic multigroup $S_N$ stability solvers, `Cantera`/`HITEMP`) to replace them.
- `sources/`: initial literature survey (`00-survey-2026-11-27.md`) and scoping notes from [`nextember`](https://github.com/emberian/nextember).
- `notes/`:
  - `01-cambridge-text-and-buckling-check.md`: decoded 2024 Cambridge equations/tables and re-evaluated buckling check.
  - `02-1d-reproduction-and-validation.md`: uranyl-solution criticality benchmarks, measured salt densities, Zubrin 3D transport results, and complete 1D coupled reproduction.
  - `03-static-density-and-frozen-2d-transport.md`: static density/salt/reflector Monte Carlo sweeps, 2D axisymmetric frozen-field transport (`B4C` inlet, `BeO`/`D2O` reflectors, Zivi slip, `UO2F2`), `#tooth` conservation/EOS audits, and generalized-inertia dynamic stability spectra.
- `cambridge1d/`: 1D $P_1$ FEM moving-fuel diffusion + `CoolProp`/`IAPWS-IF97` Rayleigh FVM + equilibrium/frozen flashing de Laval nozzle solver.
- `transport2d/`:
  - `cavity_benchmark.py`: Kunze et al. (1972) spherical $\mathrm{UF}_6/\mathrm{D}_2\mathrm{O}$ cavity validation and NSWR steam substitution.
  - `density_sweep.py`: continuous-energy infinite-medium and reflected-cylinder sweeps across density, salt anion ($\mathrm{UBr}_4$, $\mathrm{UO}_2\mathrm{SO}_4$, $\mathrm{UO}_2\mathrm{F}_2$, $\mathrm{UO}_2(\mathrm{NO}_3)_2$), and radial moderators ($\mathrm{BeO}$, $\mathrm{D}_2\mathrm{O}$, graphite, $\mathrm{H}_2\mathrm{O}$), plus exact separated-flow salt/water stoichiometry under phase slip.
  - `frozen_field.py`: 2D axisymmetric $(r, z)$ continuous-energy OpenMC on frozen 1D boiling profiles (bare, upstream $\mathrm{B}_4\mathrm{C}$ feed bundle, radial $\mathrm{BeO}/\mathrm{D}_2\mathrm{O}$ reflectors, and Zivi slip).
  - `coupled_rz.py`: coupled 2D $(r, z)$ OpenMC + `IAPWS-95` subcritical/supercritical streamtube solver with 6-group delayed-neutron precursor advection.
  - `photon_and_stability.py`: coupled neutron-photon non-local reflector heating partition and 1D boiling stability / nozzle-choking analysis.

---

## Next directions and sibling repositories

1. **Finish the continuous-energy 2D $(r, z)$ frozen-field, coupled neutron-photon heating, and supercritical ($300\text{ bar}$) sweeps** (`transport2d/`), quantifying whether external $\mathrm{BeO}/\mathrm{D}_2\mathrm{O}$ moderation with low-capture $\mathrm{UO}_2\mathrm{F}_2$ can sustain fission past boiling/pseudocritical expansion without overheating the solid moderator via prompt gamma leakage.
2. **Replace scaled pure-water EOS with hydrothermal actinide-electrolyte thermodynamics (`Reaktoro` Pitzer/HKF)** to resolve vapor–brine immiscibility domes, $\mathrm{HF}/\mathrm{HBr}$ volatility, and $\mathrm{UO}_3/\mathrm{UO}_2$ wall-precipitation limits.
3. **Move from 1D streamtubes + noisy Monte Carlo to 2D $(r, z)$ non-equilibrium two-fluid CFD + deterministic multigroup $S_N$ linear stability**, using OpenMC-collapsed `mgxs` tables to solve true 2D radial crossflow, displaced delayed-neutron sources, and the complex Hopf eigenvalue spectrum of coupled boiling-neutronic chugging.
4. **Cross-link solver verification and evidence provenance with sibling repositories** (where machine-checked certificates catch real numerical bugs rather than dressing empirical cross sections in formalist jargon):
   - **[`obend`](https://github.com/emberian/obend)**: hyperbolic balance-law compilation (`#pde_solver` / `EndToEndPdeCert`), summation-by-parts weak-form residual judges (`laxWendroffWeakJudge`), steady conservation/residual checkers (`devsim-dd1d@1`), and rational Lyapunov/Hurwitz stability certificates (`sos-lyapunov-cbf@1`)—directly applicable to certifying two-phase nozzle/core conservation residuals, sonic-throat conditions, and linearized boiling-reactor stability matrices.
   - **[`minidregg`](https://github.com/emberian/minidregg)** and **[`dregg`](https://github.com/emberian/dregg)**: capability- and law-governed world state, evidence ledgers, and receipted `Oracle` queries—modeling how quantitative engineering claims bind nuclear-data digests, solver inputs, and residual-judge verdicts into auditable receipts.
   - **[`whatember`](https://github.com/emberian/whatember)** and **[`nextember`](https://github.com/emberian/nextember)**: workshop map, cross-repository assurance register, and the primary-source survey that seeded this repository.
