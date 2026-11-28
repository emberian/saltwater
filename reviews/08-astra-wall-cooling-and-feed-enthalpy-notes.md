# GPT-6.2 Astra Pass-1 Notes: Reflector Heat-Removal Bounds and Isobaric Feed Enthalpy

*(Archived from GPT-6.2 Astra Pass-1 analytical branches before continuous-energy OpenMC extensions landed in `notes/05` and `notes/06`.)*

---

# Reflector heat removal and the steady energy ceiling

At 300 bar, pure water entering at 293 K can remove at most **0.8723 MJ/kg of coolant** by passive heat exchange with a wall held at 500 K. If 80% of the total flow cools the wall and the wall receives 7% of deposited power, this gives **9.97 MJ/kg of total flow**, or **997 MW at 100 kg/s**. The 7% is a sensitivity assumption for the hot wall. The available transport measurements are for a 300 K reflector. The temperature limit applies at any source power and precedes the proposed 900–1500 K coolant outlet temperatures.

## What the existing transport results measure

The two applicable Wave-1 coupled neutron–photon cases used UO₂F₂ at 0.075 g/cm³ with a 300 K radial reflector. Let $H_c$ and $H_w$ be the integrated cavity and reflector heating, and $K$ the integrated core `kappa-fission` score, all on the same source normalization. The choice of denominator changes the power against which the cooling limit can be quoted. [Wave-1 geometry and heating results](04-cavity-validation-photon-heating-and-coupled-2d.md)

| Reflector | Wall heat (MeV/fission) | $H_w/(H_c+H_w)$ | $H_w/K$ | Upper estimate of statistical SE of deposited share (percentage points) |
|---|---:|---:|---:|---:|
| BeO | 13.817 | 7.1687% | 7.1439% | 0.0201 |
| D₂O | 10.704 | 5.6555% | 5.5345% | 0.0159 |

Capture can release additional energy, threshold reactions can consume energy, and neutrons and photons can escape the modeled volume. Consequently $K-(H_c+H_w)$ cannot measure leakage on its own. For total recoverable **fission** power defined using $K$, use the fourth column. For power **deposited inside these two regions**, use the third. A denominator covering all nuclear energy released would also require the net non-fission release. OpenMC's coupled heating already includes reaction energy through the evaluated heating data. Adding a capture or Be(n,2n) Q-value to the resulting deposition would count its contribution twice. The unfiltered tallies give only the sum over particles. A capture photon may deposit far from the neutron capture site. The neutron-only local-photon-deposition convention (`heating-local`) is a separate comparison. [OpenMC energy deposition](https://docs.openmc.org/en/stable/methods/energy_deposition.html)

The uncertainties above use first-order error propagation. For $f=H_w/(H_c+H_w)$ with unknown score covariance, the upper estimate is $f(1-f)(s_w/H_w+s_c/H_c)$, where $s$ denotes each reported standard error. This covers the effect of the unknown correlation on the linearized error. It does not quantify model bias. The archive has a single density for fluoride, no sulfate heating measurement, and no particle split. Neither a slope with density nor a reflector-temperature correction can be inferred from the pair.

Kunze et al. compared configurations with a hydrocarbon-filled gap and with a nominally empty gap. The reported hydrogen number density corresponds to 0.0169 g/cm³ of pure H₂O on an equal-hydrogen basis. The experiment used solid hydrocarbons, and the authors explicitly discuss sensitivity to their scattering kernels. The activation measurements were normalized to total fission power. A steam heat fraction, a thermal flux at operating power, and a fixed-charge steam reactivity coefficient cannot be read off that experiment. [Kunze et al., *Benchmark Gas Core Critical Experiment*](https://doi.org/10.13182/NSE72-A28420)

## Steady wall and exhaust balances

Use $P_d$ for the thermal power deposited within the control volume, $f_w=H_w/(H_c+H_w)$, $E_d=P_d/\dot m$, and $q_r=\dot Q_{\rm rad}/\dot m$. With negligible wall energy storage, the heat entering the wall leaves through its coolant and radiator. At fixed coolant pressure, inlet state and flow fraction $\alpha=\dot m_{\rm cool}/\dot m$,

$$
 f_w E_d = \alpha(h_{\rm out}-h_{\rm in})+q_r,
 \qquad
 E_{d,\max}=\frac{\alpha\Delta h_{\max}+q_r}{f_w}\quad(f_w>0).
$$

The radiator credit in the **deposited-power** ceiling is $q_r/f_w$. When all coolant rejoins the exhaust, the heat delivered to the combined stream is at most $E_d-q_r$. With zero coolant flow, radiation alone must carry the wall load. With zero wall deposition this balance places no ceiling on power. Heat added to the coolant after it leaves the wall cannot be credited to the wall.

The tables give the ideal specific impulse equivalent of the added exhaust heat, $\sqrt{2(E_d-q_r)}/g_0$ with energies in J/kg. This assumes full conversion into directed kinetic energy, with inlet energy taken as the baseline. A vacuum nozzle prediction also needs the inlet stagnation state, exit enthalpy, phase evolution, losses and pressure thrust. Criticality alone supplies no absolute power normalization.

## Water enthalpy available to the coolant

All entries are $h(p,T)-h(p,293\,\mathrm{K})$ in MJ/kg of **pure H₂O**, with pressure held fixed along the path. The 1500 K row uses IF97 region 5, which covers all three pressures. IAPWS-95 is validated up to 1273 K. Its extrapolation at 1500 K differs from the tabulated rises by 0.00006–0.00012 MJ/kg. Both calculations are retained in the data. [IAPWS-95](https://iapws.org/technical-guidance/release/IAPWS-95) · [IAPWS-IF97](https://iapws.org/technical-guidance/release/IF97-Rev)

| Outlet (K) | 100 bar | 200 bar | 300 bar |
|---:|---:|---:|---:|
| 300 | 0.0291 | 0.0289 | 0.0287 |
| 450 | 0.6613 | 0.6575 | 0.6539 |
| 500 | 0.8845 | 0.8781 | 0.8723 |
| 559 | 1.1731 | 1.1590 | 1.1471 |
| 590 | 2.6714 | 1.3253 | 1.3055 |
| 620 | 2.8186 | 1.5193 | 1.4778 |
| 900 | 3.5989 | 3.5108 | 3.4189 |
| 1200 | 4.3365 | 4.2928 | 4.2493 |
| 1500 | 5.1100 | 5.0828 | 5.0561 |

At 100 bar pure water boils at 584.15 K, accounting for the jump between the 559 and 590 K rows. At 200 bar it boils at 638.90 K. Both paths to 900 K produce superheated steam. At 300 bar the path crosses the critical temperature above the critical pressure and has no boiling discontinuity. Applying either 100 bar vapor enthalpy at 590 or 620 K to a homogeneous liquid solution would silently count vaporization as liquid cooling capacity. [IAPWS-95](https://iapws.org/technical-guidance/release/IAPWS-95)

## Cooling constraints at a common pressure and flow

The following comparison holds $p=300$ bar, $\dot m=100$ kg/s and $q_r=0$ fixed. Each hot-wall row assumes $f_w=0.07$. The fluid outlet shown is the limiting temperature. A passive heat exchanger needs a positive local wall-to-fluid temperature difference to transfer finite heat flux. An isothermal wall can approach its own temperature at the coolant outlet only in the limit of ideal heat exchange. A representative scattering temperature alone does not establish the maximum wall temperature.

| Coolant path and limiting assumption | Outlet (K) | $\alpha$ | $\Delta h$ per kg coolant (MJ/kg) | $E_{d,\max}$ (MJ/kg) | $P_{d,\max}$ (GW) | Ideal added-heat $I_{sp}$ (s) |
|---|---:|---:|---:|---:|---:|---:|
| Pure water, 300 K BeO wall at archived heat fraction | 300 | 1.00 | 0.0287 | 0.401 | 0.040 | 91 |
| Pure water, 300 K D₂O wall at archived heat fraction | 300 | 1.00 | 0.0287 | 0.508 | 0.051 | 103 |
| Pure water, 450 K wall | 450 | 0.80 | 0.654 | 7.47 | 0.747 | 394 |
| Pure water, 500 K wall | 500 | 0.80 | 0.872 | 9.97 | 0.997 | 455 |
| UO₂SO₄ solution, 500 K wall, liquid model | 500 | 1.00 | 0.633 | 9.04 | 0.904 | 434 |
| UO₂F₂ solution, 500 K wall, liquid model | 500 | 1.00 | 0.661 | 9.44 | 0.944 | 443 |
| UO₂SO₄ solution, imposed chemistry cutoff, hotter wall | 559 | 1.00 | 0.831 | 11.88 | 1.188 | 497 |
| UO₂F₂ solution, lower trial cutoff, hotter wall | 590 | 1.00 | 0.988 | 14.12 | 1.412 | 542 |
| UO₂F₂ solution, upper trial cutoff, hotter wall | 620 | 1.00 | 1.118 | 15.97 | 1.597 | 576 |
| Pure water, exchanger able to sustain 900 K discharge | 900 | 0.80 | 3.419 | 39.07 | 3.907 | 901 |
| Pure water, exchanger able to sustain 1200 K discharge | 1200 | 0.80 | 4.249 | 48.56 | 4.856 | 1005 |
| Pure water, exchanger able to sustain 1500 K discharge | 1500 | 0.80 | 5.056 | 57.78 | 5.778 | 1096 |

The two 300 K rows illustrate the consequence of taking the archived material temperature literally as an isothermal wall. For a hot wall the heat fraction must be supplied independently. At $q_r=0$, energy scales as $\alpha/f_w$ and ideal added-heat impulse as $\sqrt{\alpha/f_w}$. Bypass specifies a coolant fraction only if that stream actually cools the reflector. For a 2 mol% feed, routing all feed water through a separate loop would give $\alpha=0.7417$ for fluoride and $0.7072$ for sulfate under the reference molar masses. With a 500 K wall these give **9.24** and **8.81 MJ/kg**, respectively. The 80% example assumes enough separately supplied pure water to make up that share of the total flow.

The solution estimates use the Wave-1 mixture model at 2 mol% salt, $\Delta h_{\rm sol}=(1-w_s)\Delta h_{\rm water}+w_s c_{p,s}\Delta T$, with $c_{p,s}=0.260$ kJ/(kg K). This omits excess enthalpy of mixing, hydrolysis, and any phase transition. A hard brine ceiling requires a measured or validated solution enthalpy and phase boundary at the actual composition and pressure. Oak Ridge's sulfate heat-capacity compilation itself identifies the elevated-temperature values as estimates. [Wave-1 mixture model](../transport2d/coupled_rz.py) · [Oak Ridge, *Properties of Aqueous Fuel Solutions*, §3-4.4](https://fluidfuelreactors.com/1958-ffr-ch03-properties-of-aqueous-fuel-solutions.php)

The sulfate experiments place the onset near 286 °C for some compositions at their vapor pressure. Marshall and Gill measured an upward shift with applied pressure. The binary fluoride feed has a measured lower two-liquid temperature near 320 °C and a four-phase point near 333 °C in the stoichiometric study. A solid phase also appeared in dilute mixtures above about 200 °C. Thus the trial temperatures in the table specify an energy calculation. Phase stability at 300 bar depends on composition along the coolant path. [Marshall and Gill, sulfate pressure measurements](https://doi.org/10.1016/0022-1902(74)80274-5) · [Marshall, Gill and Secoy, fluoride phase equilibria](https://doi.org/10.1021/ja01646a007)

## Radiative rejection at high mass flow

For a grey emitter with unit view factor to a 3 K sink, $\dot Q_{\rm rad}=\epsilon\sigma A(T_e^4-T_{\rm sink}^4)$. Take $A=100$ m² of total emitting surface and $\epsilon=0.9$. A passive radiator attached to a 500 K wall has an emitting temperature at most 500 K.

| Emitter (K) | Rejected (MW) | $q_r$ at 100 kg/s (MJ/kg) | $q_r$ at 1000 kg/s (MJ/kg) |
|---:|---:|---:|---:|
| 450 | 0.209 | 0.00209 | 0.000209 |
| 500 | 0.319 | 0.00319 | 0.000319 |
| 900 | 3.348 | 0.03348 | 0.003348 |

At 500 K and 100 kg/s, the radiator raises the deposited-power limit by **0.0456 MJ/kg** for $f_w=0.07$. After the radiated heat leaves the vehicle, the increase available to the jet is **0.0424 MJ/kg**. At 1 kg/s the same surface rejects 0.319 MJ/kg directly. Rejecting 1 MJ/kg at 100 kg/s would require about **31,400 m²** at 500 K. The governing ratio is emitting area to flow at a given temperature. Mass flow alone sets no universal thrust threshold.

## Residence time and specific energy

For a uniform zone with a specified volumetric heat deposition rate $q'''_{\rm dep}$, the steady contribution per kilogram of total throughflow is

$$
 E_v = \frac{\int_V q'''_{\rm dep}\,dV}{\dot m}
     = \frac{q'''_{\rm dep} V}{\dot m}
     = \frac{q'''_{\rm dep}}{\rho_{\rm bulk}}\tau_{\rm bulk},
 \qquad \tau_{\rm bulk}=\frac{M_{\rm zone}}{\dot m}.
$$

For example, 1 MW/m³ deposited throughout 1 m³ at 100 kg/s contributes **0.010 MJ/kg**. The product $\phi\bar\sigma_f n E_f\tau$ with number density in atoms/cm³ and $E_f$ in joules has units **J/cm³**. It counts fission energy produced per unit volume over the selected interval. An energy-group average requires flux and cross section over the same group. A thermal flux multiplied by an all-energy average cannot recover an all-energy reaction rate. Local heat deposition also requires accounting for energy transported into and out of the zone.

In separated flow, the mean inventory residence time of a conserved component $i$ is $M_i/\dot m_i$. If the number density used for the heating rate already comes from the retained inventory, multiplying the steady power-to-flow ratio by a further slip factor counts the same holdup twice. A dimensional check fixes the normalization but supplies neither a flux magnitude nor a power at criticality. The tables above are heat-removal bounds. They establish no operating point at $k_{\rm eff}=1$.

## Calculation and checks

Run `python -m transport2d.critical_surfaces_and_ceiling` from the repository root. The module prints the water-property grid, archived tally ratios, coolant examples, and radiative terms as JSON. [Calculation](../transport2d/critical_surfaces_and_ceiling.py) · [Numerical output](../data/critical_surfaces_and_ceiling.json)

CoolProp 8.0.0 reproduced the IF97 Table 42 enthalpy at 1500 K and 30 MPa, **5167.23514 kJ/kg**. The maximum difference between IF97 and IAPWS-95 enthalpy rises over the 27 pressure/temperature pairs was **0.271 kJ/kg**. The two printed-tally ratios for each material and their linearized uncertainty estimates reproduced the full-precision statepoint calculations within 8 parts per million relative. Wall heat removal, exhaust energy and kinetic-energy conversion closed at all three pressures for zero and nonzero radiated heat. [IAPWS-IF97, Table 42](https://iapws.org/public/documents/UWTF-/IF97-Rev.pdf)

---

# Pure-water feed enthalpy and the expansion-front diagnostic

At 100 bar, preheating pure water from 293.6 K to 582 K supplies 1.29988 MJ/kg. It takes a further 0.01304 MJ/kg to reach saturated liquid at 584.147 K. This is about 1% of the enthalpy the cold feed would need. Translating that residual into a boiling location in centimetres requires the local pressure and the energy absorbed per unit mass along the channel.

## Isobaric feed reference

Both columns below have a mass basis of one kilogram of pure water. At each pressure, the preheat column is $h(p,T_0)-h(p,293.6\,\mathrm{K})$. The subcooling column is $h_f(p)-h(p,T_0)$, where $h_f$ is the specific enthalpy of saturated liquid. At 200 bar, the saturation temperature is 638.899 K. At 300 bar the isobar has no liquid–vapor coexistence temperature, so the subcooling column is undefined. CoolProp 8.0.0 supplies the IAPWS-95 water equation of state used for the table. [IAPWS-95 release](https://iapws.org/technical-guidance/release/IAPWS-95) · [CoolProp water formulation](https://coolprop.org/fluid_properties/fluids/Water.html)

| Pressure (bar) | Feed temperature (K) | Preheat (MJ/kg water) | Remaining subcooling (MJ/kg water) |
|---:|---:|---:|---:|
| 100 | 293.6 | 0.00000 | 1.31291 |
| 100 | 373.15 | 0.33147 | 0.98145 |
| 100 | 450 | 0.65879 | 0.65412 |
| 100 | 520 | 0.97560 | 0.33731 |
| 100 | 555 | 1.14952 | 0.16339 |
| 100 | 559 | 1.17060 | 0.14231 |
| 100 | 575 | 1.25875 | 0.05416 |
| 100 | 582 | 1.29988 | 0.01304 |
| 200 | 293.6 | 0.00000 | 1.72279 |
| 200 | 373.15 | 0.32975 | 1.39305 |
| 200 | 450 | 0.65498 | 1.06781 |
| 200 | 520 | 0.96752 | 0.75527 |
| 200 | 559 | 1.15652 | 0.56627 |
| 200 | 575 | 1.23982 | 0.48297 |
| 200 | 582 | 1.27784 | 0.44495 |
| 200 | 630 | 1.60231 | 0.12049 |
| 300 | 293.6 | 0.00000 | — |
| 300 | 580 | 1.25041 | — |

The subcritical rows conserve the cold-feed-to-saturation enthalpy increment to within $2.3\times 10^{-16}$ MJ/kg before rounding. Repeating the state evaluations with CoolProp's IF97 backend gave a maximum difference of 0.330 kJ/kg in either enthalpy increment and 0.00335 K in saturation temperature. Agreement between the water formulations checks the units and states used here. Applying the table to a solution would require its specific enthalpy per kilogram of solution and its bubble point at the local pressure and composition.

## Reading the existing expansion diagnostic

Below the critical pressure, the current axisymmetric solver counts all the heat in a cell when its midpoint water vapor mass fraction exceeds 0.01. A front inside a cell can therefore move without changing the reported share until the midpoint crosses the threshold. The published share cannot resolve the position of first boiling within that cell. [Flow field and heat-fraction calculation](../transport2d/coupled_rz.py)

Above the critical pressure, the same array stores a binary flag for water density below 322 kg/m³. Vapor quality is undefined along the 300 bar isobar. The flag changes at **675.808 K** on that isobar, while the isobaric heat capacity peaks at **675.064 K**. A downstream fraction based on the density threshold and one based on the heat-capacity maximum can therefore count different cells.

The feed table gives the upstream term in a cold-referenced energy balance. Determining downstream heat uptake requires an independent energy balance along the flow. The table contains no in-core deposition measurements or steady critical operating points.

Run `python -m transport2d.feed_and_loading_sweep` in the project environment to print the table as JSON. [Machine-readable feed states](../data/feed_sweep_and_stability.json)
