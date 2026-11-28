# Blind Thermodynamic & Evidentiary Review (Devin)

## Main conclusion

**The supplied facts do not establish a closed steady operating point, numerical maximum \(E_{\rm dep}\), maximum \(I_{\rm sp}\), or unique first-binding constraint.** They constrain particular material distributions and geometries—not the full architecture space.

### 1. What the homogeneous cold-feed assumption hides

A homogeneous single-stream model implicitly equates:

- Feed composition, reacting-phase composition, and exhaust composition.
- Liquid, droplet, and vapor residence times.
- Fuel temperature and propellant temperature.
- Fuel throughput and reflector-coolant throughput.
- Cold solution properties and hot, phase-separated properties.

These assumptions can **underestimate** performance by excluding independent propellant heating and coolant circuits. They can also **overestimate** it by preserving a fictitious homogeneous salt distribution after the water vaporizes.

Separating brine from water changes the problem rather than automatically solving it. It introduces independent phase inventories, interphase heat transfer, salt deposition, entrainment, and composition feedback. A separate water coolant also changes the neutron environment; the quoted hydrogen-coolant measurement is evidence that this coupling cannot simply be neglected.

Longer fissile-phase residence time is not free additional heating. At steady state, constituent inventory equals constituent throughput times mean residence time. Residence time, inventory, local heating, and total reactor power must be mutually consistent.

### 2. Defensible general bounds

**Energy and specific impulse.** Let \(e_{\rm use}\) be energy per kilogram of total discharged mass available for conversion into directed exhaust kinetic energy. With no additional energy source,

\[
e_{\rm use}\le \frac{P_{\rm nuclear}}{\dot m_{\rm total}},
\qquad
I_{\rm sp,ideal}\le\frac{\sqrt{2e_{\rm use}}}{g_0}.
\]

Thus,

\[
I_{\rm sp,ideal}\le
144.2\sqrt{e_{\rm use}\,[{\rm MJ/kg}]}\ {\rm s}.
\]

This is an energy-conversion ceiling, **not a performance prediction**. Deposited nuclear energy, retained fluid enthalpy, and useful exhaust energy are different quantities.

**Reflector cooling.** A necessary steady heat balance is

\[
Q_{\rm reflector}\le
\dot m_{\rm coolant}\Delta h_{\rm allowable}
+Q_{\rm other\,removal}.
\]

Regeneration can recover some reflector heat into the exhaust, but cannot remove the requirements for adequate heat transfer, acceptable wall temperature, pressure containment, and stable coolant flow. Coolant outlet enthalpy alone does not establish those conditions.

The quoted **7.2% deposition fraction applies to the specified calculation**. It is not a universal constant for different cavity sizes, spectra, material distributions, or coolant layouts. Therefore it cannot, by itself, produce a universal MJ/kg ceiling.

**Vapor/mist heating.** Local reaction-rate expressions must integrate to the same total power used in the global balance. Multiplying a prescribed flux by a longer residence time while independently fixing power and phase inventory risks double-counting the supposed benefit. The inputs do not supply a self-consistent steady multiphase state.

**Fragment heating.** Energy deposited outside droplets can preferentially heat surrounding vapor, but does not create additional energy. Sustaining \(T_{\rm vapor}>T_{\rm droplet}\) requires an interphase energy balance, including heat transfer, evaporation, radiation, and changing droplet size. The supplied facts do not establish that temperature ordering or its magnitude.

**Phase separation and stability.** Salt immiscibility and low steam solubility invalidate a uniform-equilibrium solution model in relevant regimes. They do not alone prove either operability or impossibility. Likewise, a choked nozzle constrains downstream acoustic communication; it does **not** establish stability of upstream inventory, phase-change, thermal, and reactivity feedbacks. Linear stability requires a defined base state and the derivatives and response times of those coupled processes.

### 3. What can be concluded about enrichment and closure?

Taking the supplied results as given:

- The stated **20% cases are subcritical** in their specified steam configurations.
- The stated **93.2% cavity calculation exceeds unity**, but that does not demonstrate a controllable, thermally viable, hydrodynamically stable operating point.
- Neither result determines a maximum steady energy deposition or specific impulse.
- The cold-solution \(k_\infty\) value does not establish hot-system criticality.
- The reflector heating result identifies a substantial engineering burden, but does not prove it binds before phase behavior, criticality, materials limits, or instability.

**There is no defensible “design that actually closes” or single binding constraint demonstrated by these inputs.** The appropriate independent finding is underdetermination—not a numerical ceiling inferred by combining results from unlike configurations.
