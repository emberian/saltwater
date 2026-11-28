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
