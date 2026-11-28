# 9. The salt-water rocket as a steady-state reactor problem

Survey date 2026-11-27. Scope: steady and quasi-steady coupled neutronics and thermal hydraulics of a flowing aqueous fissile solution, and delayed-neutron kinetics with moving fuel. Zubrin's own framing of the engine is a prompt-supercritical one; this survey notes that and does not follow it.

## What was read, and how

| Source | Read | Note |
|---|---|---|
| Zubrin, "Nuclear Salt Water Rockets: High Thrust at 10,000 sec Isp", JBIS 44, 371-376 (1991) | In full | PDF and text saved: `/Users/ember/paperbin/zubrin1991-nuclear-salt-water-rockets-high-thrust-jbis.pdf` |
| Kraus, Read, Shwageraus, NETS 2024, pp. 351-358, doi 10.13182/NETS24-43974 | Full body text, with losses | Only an archived ResearchGate HTML rendering was reachable. Prose, tables III-VII and references are intact. Every number typeset in a maths font is missing: all k-eff values, the chosen design values, and the row labels of Table II. Figures not seen. Text saved: `/Users/ember/paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt` |
| Dunkle, Moss, Reisinger, Chvala, ANS Trans. 127(1), 32-35 (2022), doi 10.13182/T130-39896 | Not obtained | Paywalled at ANS, no open copy, no abstract in OpenAlex. Two indexed sentences only (below) |
| Usenet, 1991-2011 (sci.space, sci.space.tech, rec.arts.sf.science) | Posts in full | Via the Scry Usenet archive |
| Horner, Stanek, Hogue, O'Brien, NETS 2026 pp. 396-403; Raju, Michigan thesis 2022; Kulkarni, Zenodo 2026 | Title or abstract only | |

The task brief cites the paper as "AIAA-91-3513". I could not tie that number to it. The conference version is AIAA 90-2371 (26th Joint Propulsion Conference, Orlando, July 1990, doi 10.2514/6.1990-2371); the journal version is JBIS 44 (1991).

Statements below marked **[mine]** are my own arithmetic or inference, not something a source says. Statements marked **[memory]** are from general knowledge of the literature and were not checked against a document in this session.

## 1. What has been written

### 1.1 Zubrin 1991

**Specified.** A bundle of boron-carbide-coated storage pipes feeding one cylindrical plenum that ends in a nozzle. Fuel: "2% by number uranium bromide salt solution in water", uranium at 20% U-235. Plenum radius 3.075 cm, length 65 cm. Fluid velocity 66 m/s, mass flow about 196 kg/s. A film of plain water along the wall is proposed as a moving reflector and wall coolant, and is left out of the calculation.

**Calculated.** One thing only: a one-group diffusion equation with a convective term, constant density, velocity and buckling, solved by separation of variables. Radial solution J0(Ar) with zero flux at the column edge. Axial solution e^(kz)·sin(Mz) or e^(kz)·sinh(Mz), with k = U/2D and U the fluid speed over the thermal neutron speed (2200 m/s). He quotes material buckling B² = 0.6136 cm⁻² and D = 0.2433 cm from "the standard techniques of diffusion theory", which with his radius gives radial buckling A² = 0.6117 cm⁻² and an axial remainder L² = 0.0019 cm⁻². The velocity and length are then chosen to make the axial profile exponential (k² = 2L², kz = 4 at the exit).

**Assumed, not calculated.** The fission yield of 0.1% ("If it is assumed..."), hence 3.4×10⁹ J/kg. Nozzle efficiency 0.8. From these follow 66 km/s, 6,730 s, 12.9 MN and 427 GW of jet power (about 670 GW thermal **[mine]**). There is no energy equation, no density change, no equation of state, no criticality search and no delayed neutrons. He says so: a full treatment needs "the coupled multi-group neutron transport equation, hydrodynamic equation of motion, and heat transfer equation as a single system", and "the time and resources required to write this were not available". The conclusion asks for "sophisticated computational fluid dynamics and multi-group neutronics codes".

**Framing.** The abstract describes the plenum going "prompt supercritical" and a "steady-state condition of a moving detonating fluid". That is outside this survey; noted and left there.

**A check on the buckling [mine].** Zubrin's B² uses 2200 m/s cross sections in a single thermal group, which leaves out leakage during slowing down. Table II of the Cambridge paper gives Serpent-collapsed one-group constants for the same mixture: 2.2534×10⁻², 1.0615×10⁻², 1.3386 cm⁻¹ and ν = 2.44. Read as absorption, fission and transport (the labels were lost, but no other reading is physical), these give k∞ ≈ 1.15, D ≈ 0.249 cm (matching Zubrin's D) and B² ≈ 0.0135 cm⁻², about 45 times smaller than Zubrin's. A bare infinite cylinder then needs a radius near 20 cm, against his 3.075 cm, and his geometry sits near k ≈ 0.15. The 6 cm column was sized against a buckling that is too large by that factor.

### 1.2 Dunkle, Moss, Reisinger, Chvala 2022 (Tennessee)

Not read. The only text recovered is two indexed sentences: "Particularly discussed in this work is the Nuclear Salt Water Rocket (NSWR) concept, which is a simple and feasible open-cycle engine that possesses high..." and "Discussed in this paper is the Nuclear Salt Water Rocket concept, how it operates, engineering considerations for its design, and ideas concerning a future...". The title says "Design Considerations and Analysis Methodology". It is a four-page summary with zero citations. The secondary claim that it "set out the moving-fuel kinetics" is **unconfirmed**; the visible wording suggests a concept description and a plan of analysis, and calls the engine "feasible". The Cambridge paper does not cite it.

### 1.3 Kraus, Read, Shwageraus 2024 (Cambridge)

**Model.** Steady-state, one-group, one-dimensional diffusion with neutron advection terms (after Wienke 2005), finite elements in Python, Marshak (zero incoming current) boundaries at both ends, k found by power iteration. Cross sections from a homogeneous Serpent model of H2O(98%)-UBr4(2%), 20% enriched. Radial leakage enters as a D·B² term added to absorption. Thermal hydraulics: finite-volume mass, momentum and energy balances; no friction, viscosity or shocks; water properties from pyXSteam (IAPWS-IF97). Feedback: each cross section is corrected linearly for density and temperature from a reference state. Coupling: Picard iteration between the two, then a secant search on power for the power at which k = 1. A separate de Laval nozzle calculation follows Le Martelot, Saurel and Le Métayer (2013).

**Stated assumptions.** "a homogeneous salt concentration in the liquid water and steam phase is assumed". No reflector. They flag that diffusion "might not be an entirely adequate method" because phase change makes cross sections vary sharply along the axis.

**Not in the model.** Delayed neutrons and precursors are never mentioned. There is no stability analysis: the steady state is searched for, and the feedback "is assumed to eventually lead to a steady state".

**Findings.**
- Uncoupled, 2 m slab, no radial leakage: at 66 m/s the flux is nearly the static sine shape. Reaching Zubrin's exponential regime took 3,300 m/s, where k fell markedly because the flow carries neutrons out.
- Zubrin's configuration (100 bar, 293 K inlet): three k values are given, bare 1D, with radial leakage, and with feedback at 1 MW. The numbers are lost in my copy. Conclusion as written: "the specified NSWR configuration according to Ref. 1 does not reach criticality." The 427 GW case could not be evaluated at all, because "the thermal hydraulic properties for such high enthalpies lie outside the available data of the pyXSteam package".
- Design sweep around a much larger core (reference: 2 m long, diameter equal to length, 100 bar, 1 m/s; ranges 5-100 bar, 1.5-3 m, D/L 0.5-2, 0.1-20 m/s). Critical steady states exist here, each with a maximum power. Higher pressure and larger size raise the energy deposited; velocity has little effect and slightly lowers it.
- The limiter: "The phase change from liquid water to steam is found to be the main limiter". Boiling starts about a fifth of the way along (region 19 of 100) and the flux falls to almost zero at the outlet. The flux peak is upstream, "the opposite of what is expected from the purely neutronic analyses". Temperature sits at saturation; dry steam is never produced.
- Best case, 20% enrichment: energy deposition 1.67 (MJ/kg, unit inferred from the enthalpy table **[mine]**), thrust 12.72 MN, specific impulse 91.49 s, exit steam quality 45%. Flow area 7.1 m², so a 3 m diameter chamber **[mine]**. At 95% enrichment: 15.6 MN and 112.2 s.
- Steam at the inlet: no critical state at any power, at either enrichment, even for an "unreasonably large core".

**Left open, in their words.** Performance "might be improved through an optimised core and nozzle design such that the fission reaction can be sustained for longer"; higher inlet velocities should be studied; and "these analyses should be carried out using dedicated thermal hydraulic codes and high-fidelity neutron transport methods, e.g. multi-group discrete ordinate solvers or Monte Carlo simulations."

### 1.4 Usenet

- **Henry Spencer**, sci.space.tech, 1996-02-29, reporting Zubrin: "A couple of years ago I asked him if anything had happened on the NSWR. His answer was (approximately): 'I took it as far as I could. To do serious work on it, you'd need the sort of simulation programs that the nuclear-weapons labs have. They don't seem to be interested, although if they were, they might not say so.'" In 2003-01-20 he gives near-term NSWR performance as "6,000-7,000s" and adds "(And the engineering very difficult.)". He repeats Zubrin's figures and does not analyse them.
- **George William Herbert**, sci.space.tech, 2000-11-26: "bare critical mass calculations *do not* suffice for adequately understanding an operational NSWR." His list of what is missing: "moderation cross section changes due to temperature effects; prompt vs delayed neutron emissions; time factors in moderation and reflection; ... the effects of the boiloff rate at the end of the column, in three dimentions no less". And: "it's not yet clear at all if you can in fact tune a stable reaction flow such that you get effective thrust out of it without premature fizzle... Bob Zubrin asserted so, but also apparently did so without a complete time/geometry numerical model in place... Someone at Los Alamos reportedly has stated off the record that it doesn't work, but also hasn't as far as I know put forth a whole technical description." He considered a NIAC proposal to build the model: "It's a hell of a lot harder than reactor or bomb design."
- **Herbert**, rec.arts.sf.science, 2001-05-29: "a number of experts at LANL have apparently off the record stated they're not sure if NSWR will 'work' as Zubrin proposed; it apparently is hard to keep the flow sufficiently critical to get high energy yields out of it." The rest of that thread turns to pulsed operation and is outside this survey.
- **Carey Sublette**, same thread, 2001-06-07: "I had trouble visualizing how this would work efficiently... water is fairly lousy propellant... so very high temps are necessary to make it worthwhile."
- **Frank Crary**, 1991-08-31 and 1996: first summary of the paper on sci.space, later calling the chamber design "just an engineering detail". **Derek Lyons**, 2011: "last I heard nobody has even done any serious simulations to test the theory behind the rocket."

No Usenet post contains a calculation. The record is hearsay from Los Alamos plus a correct list of missing physics.

### 1.5 Other

- A physics.stackexchange question from 2013 asks for any follow-up simulation and found none.
- R. McNutt's NIAC interstellar-probe report is quoted on space.stackexchange as saying "Whether fast criticality can be controlled in a rocket engine remains an open question" (secondary quotation, report not read).
- Horner et al., NETS 2026, "A Critical Re-Evaluation of Open-Cycle Liquid-Fueled Nuclear Thermal Concepts in Light of Challenges Yet to be Addressed" (Center for Space Nuclear Research): title only. Worth obtaining.
- Raju, Michigan 2022 thesis on liquid- and gas-core rocket criticality (open on Deep Blue): abstract only; gas-core cavity criticality, not the NSWR.
- Kulkarni, Zenodo 2026: a non-technical overview by its abstract. J. Cramer's 1992 Analog column and a 2025 NextBigFuture piece exist; not read.
- I found no thesis on the NSWR, and no follow-up from Cambridge. Kraus's 2025 work is on the time-dependent random ray method.

## 2. The physics, in plain terms

**Moderation loss.** Fission in this mixture depends on hydrogen slowing neutrons down. Slowing-down and diffusion distances scale as one over density, so the area a neutron wanders before absorption (the migration area) scales as one over density squared. Halve the density and the same vessel leaks four times as readily. Steam at 100 bar is about 13 times less dense than the liquid; at 1 bar, over a thousand times.

**Leakage from the low-density zone.** Criticality is set by density times size. A zone of steam needs dimensions larger by the density ratio to do what the liquid does. This is why the Cambridge steam-inlet cases never went critical.

**What that means for the engine.** In the Cambridge solution the chain reaction lives in the liquid at the inlet and regulates itself to produce only enough heat to start boiling, about 1.7 MJ/kg. Zubrin's assumed figure is 3,400 MJ/kg. The ratio is about 2,000 **[mine]**. Converting ideally, 900 s of specific impulse needs 39 MJ/kg and 6,730 s needs about 2,200 MJ/kg **[mine]**. Full vaporisation of water absorbs under 3 MJ/kg. So almost all of the useful energy would have to be deposited after the fluid is already steam. The question is whether fission can continue in fluid that has lost its moderator.

**The downstream zone need not be critical by itself.** A low-density region next to a critical dense region is fed by neutrons leaking from it and multiplies them. How much energy lands downstream is a transport question about coupling between two zones. A one-dimensional diffusion model with a buckling term is the weakest possible tool for that.

**Reflector.** A thick external moderator (beryllium, graphite, heavy water) slows neutrons outside the fluid and returns them thermal. Fuel in the cavity then no longer needs its own moderator. Cavity-reactor critical experiments in the 1960s and 70s ran with low-density uranium gas inside such reflectors **[memory]**. This is the most plausible route to fission in the steam zone, and it turns the engine into a liquid-fed cavity reactor. Neutrons returning from a reflector also arrive late, by milliseconds, which matters for stability.

**Neutron convection is negligible [mine].** With the Cambridge constants a neutron lives about 60 microseconds. At 66 m/s the fluid moves 4 mm in that time, against a diffusion length of about 3 cm. The flow does not carry the neutron population downstream. Zubrin's exponential profile arose only because he had tuned the axial buckling to nearly zero. The Cambridge paper needed 3,300 m/s to see it.

**Delayed neutrons.** About 0.65% of fission neutrons come from precursors with half-lives from 0.2 to 56 seconds. In a once-through flow these are carried out of the nozzle. Residence time is 10 ms in Zubrin's plenum and around 2 s in the Cambridge reference core **[mine]**. So the stationary state runs on prompt neutrons, wholly or mostly. That is a legitimate steady state: the balance closes at k = 1 counting only the neutrons actually emitted inside. But the usual slow time constant of reactor control is absent, and stability rests entirely on the fluid's own density feedback, acting over the transit time. Molten-salt reactor practice treats exactly this loss, at small magnitude.

**What "steady" means here.** Time-independent fields in the engine frame: a fixed flux shape, a boiling front standing at a fixed station, and mass, momentum, energy and neutron balances all closed. Then a second, separate requirement: small disturbances decay. A front that moves upstream shortens the critical liquid zone and cuts power, which is restoring, but with a transit-time lag, the recipe for density-wave oscillation as in boiling-water reactors. "Quasi-steady" would be a bounded oscillation about the mean.

**What the 1D model could not represent.**
1. Radial structure, a reflector, or the water film: only a single buckling number.
2. Transport effects: streaming through low-density fluid, and the coupling between the dense and dilute zones.
3. Spectrum change: one group, with linear corrections from a reference state, across a thirteen-fold density change.
4. Delayed-neutron precursors.
5. Where the salt goes. It is not volatile, so it stays in the liquid droplets and film. The model spread it evenly through the steam.
6. Two-phase mechanics: slip, flashing out of equilibrium, friction, choking, pressure waves. Radiolytic gas.
7. Water above the IF97 range, including dissociation.
8. The upstream boundary. The absorber-clad feed bundle was a vacuum boundary.
9. Stability and multiplicity of solutions.

## 3. Open tools

| Tool | Licence | Can do | Cannot do here |
|---|---|---|---|
| **OpenMC** (ANL/MIT) | MIT, open | Continuous-energy Monte Carlo, cylindrical mesh tallies, per-cell density and temperature, multigroup cross-section generation, a random-ray solver | No native precursor drift; eigenvalue mode only for this use. GPU port lives on a separate branch (exasmr/openmc); as of late 2025 the developers said it was unmerged with new funding to merge it |
| **Serpent 2** (VTT) | Closed source; free academic licence via NEA Data Bank or RSICC | Multiphysics interface reads density and temperature fields on OpenFOAM-style meshes; used for molten-salt precursor studies; what Cambridge used for constants | Not open; cannot be redistributed or modified freely |
| **MOOSE** (INL) | LGPL-2.1, open | Finite-element and finite-volume framework; open Navier-Stokes, 1D thermal-hydraulics and subchannel modules | Open modules have no boiling two-phase flow with volumetric heating |
| **Cardinal** (ANL) | Open on GitHub (licence file not checked) | Wraps OpenMC and NekRS in MOOSE; Picard coupling with mesh-based transfers. A 2025 arXiv paper (2507.04129) models the Molten Salt Fast Reactor with OpenMC, NekRS and transported precursors | Fluid side is single-phase |
| **Griffin, Pronghorn, SAM** (INL, ANL) | Controlled; licensed through INL's NCRC, export-controlled | Griffin: multigroup transport with precursor advection. Pronghorn: porous-medium flow. SAM: system code. The reference US stack for molten-salt reactors | Not open; not available to an unaffiliated individual |
| **Moltres** (UIUC) | LGPL-2.1, open, MOOSE-based | Multigroup diffusion with advected precursors, coupled to flow; built for molten-salt reactors | Diffusion only; single-phase |
| **GeN-Foam** (EPFL/PSI, now also TAMU) | GPLv3, open, OpenFOAM-based | Multigroup diffusion, SP3 and discrete ordinates; precursor transport for circulating fuel; one- and two-phase porous-medium flow | Two-phase model was built for sodium boiling in rod bundles; constants must come from a Monte Carlo code |
| **Other OpenFOAM molten-salt solvers** (PoliMi, TU Delft, CNRS) | Mostly open or by request | Compressible and bubbly-flow coupled solvers for the fast-spectrum salt reactor | Research codes; diffusion or SP3 |
| **Nek5000 / NekRS** | BSD-3, open | High-order single-phase turbulence, GPU | No phase change, no strong compressibility. Wrong tool for this problem |
| **Shift** (ORNL) | Distributed with SCALE under RSICC licence | GPU continuous-energy Monte Carlo at scale | Not open |
| **WARP** (Berkeley) | Open research code | Early GPU continuous-energy Monte Carlo | Unmaintained for years **[memory]** |
| **MC/DC** (CEMeNT) | BSD-3, open | Python/Numba time-dependent Monte Carlo, CPU and GPU | Young; not needed for a steady-state study |
| **SCONE** (Cambridge) | Open on GitHub | Monte Carlo and random ray; written by the people thanked in the Cambridge paper | Smaller user base |
| **iMC** (Korea) | Not open as far as I found | Monte Carlo with precursor tracking along a CFD velocity field, coupled to OpenFOAM (Frontiers 2025) | |

Water properties: CoolProp (MIT) and the Python `iapws` package implement IAPWS-95 and IF97. pyXSteam is IF97 only.

**How they couple.** All of the above use operator splitting with Picard iteration: neutronics yields a heat source; the fluid solver yields density and temperature; repeat with under-relaxation. Monte Carlo adds statistical noise to the loop, usually handled by growing the particle count as iterations proceed.

**The gap in tooling.** No open stack offers, together: Monte Carlo neutronics; precursor advection in once-through flow; compressible flashing two-phase flow with volumetric heating; and a solute that stays in the liquid phase. GeN-Foam is the nearest single code, with deterministic neutronics. For a 2D axisymmetric steady state the realistic open route is OpenMC plus a purpose-written homogeneous-equilibrium flow solver, glued in Python.

**A first reproduction of the Cambridge 1D result.** A few hundred lines of Python. (a) Infinite-medium OpenMC model of the solution, collapsed to one group, to regenerate Table II, plus two perturbed runs for the density and temperature coefficients. (b) 1D diffusion with the advection term, Marshak boundaries, power iteration. (c) Finite-volume mass, momentum and energy with IF97. (d) Picard loop and secant search on power. Targets: the Table II constants, the two uncoupled flux shapes, and Table VI (12.72 MN, 91.49 s, 1.67 MJ/kg). Two obstacles. The k values and chosen design point are missing from my copy, so the actual PDF or a note to the authors is needed. And OpenMC needs a nuclear data library: the full set is several gigabytes, which matters on this disk; a subset for H, O, U-235, U-238 and the two bromine isotopes with the water scattering kernel is a few hundred megabytes **[memory]**. Nothing was downloaded.

## 4. Validation data

**Criticality of uranyl solutions (ICSBEP handbook).** Confirmed from the NEA index: IEU-SOL-THERM-001, Kurchatov, "graphite-reflected uranyl sulphate (20.9% 235U) solutions", 4 cases, the closest match to Zubrin's enrichment; IEU-SOL-THERM-002, Dounreay spheres and hemispheres; IEU-SOL-THERM-004, the Los Alamos Water Boiler, beryllium-oxide-reflected, 14.7%; IEU-SOL-THERM-005, Oak Ridge, U(37%)O2F2 sphere; HEU-SOL-THERM-001, Rocky Flats uranyl nitrate cylinders, the first of a long series. The LEU-SOL-THERM series covers STACY (10% uranyl nitrate) and SHEBA **[memory]**. All are cold, full-density, static. None contains bromide; bromine absorbs neutrons appreciably and its data are untested in this setting. A real study should switch to nitrate, sulphate or fluoride, where benchmarks exist.

**Aqueous homogeneous reactors [memory].** HRE-1 at Oak Ridge (uranyl sulphate in light water, about 250 °C and 1000 psi, megawatt scale) and HRE-2 (heavy water, 300 °C, 2000 psi, 5 MW) are the only circulating-solution power reactors. They showed stable self-regulation by density feedback, and also the chemistry trouble: phase separation of uranyl sulphate near 300 °C and uranium depositing on walls. The collected account is Lane, MacPherson and Maslan, *Fluid Fuel Reactors* (1958). SUPO at Los Alamos ran for decades at 25 kW with radiolytic-gas voids at steady state. KEWB, SILENE and CRAC are mainly excursion experiments; use only their steady and slow-transient void-feedback data. Current solution-reactor modelling for isotope production (SHINE, Los Alamos) is the living descendant.

**Molten-salt reactors.** The MSRE zero-power benchmark is in the IRPhEP handbook (MSRE-MSR-EXP-001, Berkeley/ORNL, 2019) **[memory]**; codes overpredict k by one to two percent. MSRE pump start and coast-down tests measured the reactivity lost to precursor drift and are the standard check on moving-fuel kinetics **[memory]**. The CNRS numerical benchmark (Tiberga et al., Annals of Nuclear Energy 2020) is a 2D lid-driven-cavity problem for exactly this class of coupled code, stepwise, with published results from four groups **[memory]**. It is the right verification ladder for any new solver.

**Water properties.** IAPWS-95 is the reference formulation, valid to 1273 K and 1000 MPa. IF97 is the fast industrial one; its high-temperature region stops at 2273 K and 50 MPa **[memory]**. Above roughly 2500 K steam dissociates and no steam table applies; equilibrium-chemistry tools take over. This is where the Cambridge model stopped. Zubrin's operating point lies far beyond any of it.

**Two-phase flow [memory].** Boiling in heated channels: the OECD/NRC BFBT and PSBT bundle benchmarks, DEBORA, Bartolomei. Flashing and critical flow: Edwards pipe blowdown, Super Moby Dick, Marviken, the Brookhaven flashing-nozzle tests. Coupled void-neutronics stability: the Ringhals-1 and Oskarshamn-2 boiling-water reactor stability benchmarks. Supercritical-water reactor studies are the nearest analogue for a fluid whose density changes several-fold with no phase boundary. There is no standard benchmark for boiling driven by volumetric heating at high power density.

**Externally moderated cavities [memory].** The NASA/Idaho and Los Alamos cavity critical experiments with gaseous uranium fuel are the only data on criticality with dilute fuel inside a thick reflector. They need locating and reading before step 4 below.

## 5. A careful steady-state study

1. **Pin the baseline.** Get the two primary PDFs properly. Recover the Cambridge k values and design point.
2. **Static Monte Carlo on uniform fluid.** k∞ and migration area of the solution against density (1 down to 0.001 g/cm³) and temperature. Critical radius of bare and reflected cylinders against density. Validate on IEU-SOL-THERM-001 and neighbours. This alone settles Zubrin's buckling and tests Table II.
3. **Reproduce the 1D result**, as in section 3.
4. **Frozen-field transport.** Take the 1D density profile, build it in 2D axisymmetric geometry, and run Monte Carlo on it without coupling. Compare flux and heating to the diffusion answer, with and without a reflector. This is cheap and isolates the transport and reflector questions from the coupling.
5. **Improve the 1D model one item at a time**: two or more energy groups; precursors with drift; salt confined to the liquid; slip between phases; IAPWS-95; friction and choking. Record how much each moves the energy deposition.
6. **Coupled 2D axisymmetric steady state.** OpenMC on an r-z mesh with a homogeneous-equilibrium compressible flow solver, Picard iteration, power search for k = 1. Verify the coupling machinery first on the CNRS benchmark.
7. **Stability, slowly.** Linear stability of the steady solution with a 1D drift-flux model and point or 1D kinetics with precursors, checked against the boiling-water stability benchmarks. Stop there.

**Sweeps.** Pressure, including above the 221 bar critical pressure, where there is no phase boundary and density falls smoothly. Chamber radius and length. Reflector material and thickness, including the water film. Enrichment (20%, 93%). Concentration. Anion. Inlet velocity and temperature. Absorber at the inlet plane.

**Output.** One number per case: specific energy deposited at k = 1, in MJ/kg, and the fraction of it deposited downstream of the boiling front.

**What a no looks like.** With transport, reflectors and supercritical pressure all tried, deposition stays in the range of 1 to 3 MJ/kg and the flux still dies at the front. The engine is a steam rocket near 100 to 200 s, and the Cambridge result stands on firmer ground.

**What a yes looks like.** A stationary solution with deposition above about 40 MJ/kg, which beats a solid-core nuclear thermal rocket, sustained by fission in the low-density zone, and linearly stable. Zubrin's baseline needs 2,200.

**The likely middle.** A thick external moderator at high pressure gives tens of MJ/kg. That is a liquid-fed gas-core reactor with its own long literature, and a different engine from the one in the paper.

**Unanswered afterwards.** Whether any found state can be reached from start-up. Wall heat flux and whether a water film survives. Solution chemistry at temperature: hydrolysis, precipitation, radiolysis. Fluid properties above dissociation. Large-amplitude dynamics. And the non-steady regime Zubrin actually described, which this survey does not address.

## 6. People and groups

- **Cambridge Nuclear Energy Centre**: M. Kraus (PhD student), N. Read, E. Shwageraus; P. Cosgrove and M. Kowalski (SCONE). The only group with a published NSWR calculation. No follow-up found.
- **Tennessee**: N. Dunkle, C. E. Moss, H. Reisinger, O. Chvala. Chvala is listed at UT Austin in 2025. Molten-salt reactor neutronics is the group's main line.
- **Center for Space Nuclear Research** (Idaho): L. Horner, J. Stanek, A. Hogue, R. O'Brien, with the NETS 2026 re-evaluation of open-cycle liquid-fuelled concepts.
- **Centrifugal Nuclear Thermal Rocket**: Alabama in Huntsville (L. D. Thomas, R. Frederick, J. Cassibry) and collaborators. Liquid uranium with hydrogen bubbled through. Their 2026 Acta Astronautica review reports void fractions "which violate neutronics assumptions", the same coupled-void problem in another fluid.
- **Gas core**: Michigan (J. Foster, E. Mowery; R. Raju's 2022 thesis).
- **Moving-fuel multiphysics**: C. Fiorina (GeN-Foam, Texas A&M and PSI/EPFL); TU Delft; Politecnico di Milano; CNRS Grenoble; Illinois (K. Huff, M. Munk; Moltres); Argonne (A. Novak, P. Romano, P. Shriwise, J. Tramm; Cardinal and OpenMC); UT Austin (K. Clarno, B. Collins); CEA (M. Caprais, with D. Tomatis: Monte Carlo precursor transport, M&C 2025); KIT (A. Rineiski).
- **Aqueous solution reactors today**: SHINE Technologies and the Los Alamos solution-reactor modelling effort **[memory]**.

## The gap

Nobody has computed whether a flowing fissile solution can keep fissioning after it boils. One paper says it stops, using the crudest model that can say anything, and its authors ask for transport and proper thermal hydraulics. Steps 2 and 4 above are a few weeks of work with open tools and would already show whether a reflector changes the answer.
