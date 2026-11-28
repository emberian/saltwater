*Final report of the GPT-6.2 Astra Wave-2 worker `astra-surfaces-ceiling` (Pass 1), copied from the coordinating session's scratch. Its commits `1272c85` and `faa3824` were not merged into `dev` (they add-conflict with the later Gemini `carbon-surfaces-ceiling` solver); they are on the `astra-surfaces-ceiling` branch, where `notes/05`, the module and the data file it links to live. The analytical part is archived on `dev` as `reviews/08-astra-wall-cooling-and-feed-enthalpy-notes.md`.*

**A 500 K reflector limits passive coolant heating to 0.8723 MJ/kg of water** at 300 bar with a 293 K inlet. If 80% of the flow cools the reflector and the wall receives 7% of deposited power, the ceiling is **9.97 MJ/kg of total flow**, or **997 MW at 100 kg/s**. Full conversion of that added heat to directed kinetic energy gives an ideal specific-impulse equivalent of **455 s**. The 7% hot-wall fraction is an assumption. A 900–1500 K coolant outlet requires a hotter heat source.

| Coolant at 300 bar, 500 K wall | Coolant fraction | Deposited-energy ceiling | Ideal added-heat \(I_{sp}\) |
|---|---:|---:|---:|
| Pure water | 0.80 | 9.97 MJ/kg | 455 s |
| UO₂SO₄ solution, 2 mol% | 1.00 | 9.04 MJ/kg | 434 s |
| UO₂F₂ solution, 2 mol% | 1.00 | 9.44 MJ/kg | 443 s |

Wall temperature binds in all three examples under the assumed single-phase conditions. The solution rows use the repository’s approximate brine heat capacities. IAPWS supplies the pure-water enthalpy.

Three other results affect the interpretation:

- **Reflector heating.** At the one archived UO₂F₂ density, 0.075 g/cm³, the 300 K BeO and D₂O reflectors received **7.1687%** and **5.6555%** of deposited heat. Relative to recoverable fission energy, the corresponding ratios were **7.1439%** and **5.5345%**. The archive contains no sulfate point or neutron/photon split.
- **Radiation.** The steady balance gives \(E_{d,\max}=(\alpha\Delta h+\dot Q_{\rm rad}/\dot m)/f_w\). A 100 m² emitter at 500 K and emissivity 0.9 rejects **0.319 MW**. At 100 kg/s and \(f_w=0.07\), this adds only **0.0456 MJ/kg** to the deposited-power ceiling.
- **Residence.** The proposed flux–cross-section–number-density–energy–time product has units of **J/cm³**. The steady vapor-zone contribution in J/kg is its volume-integrated **deposited power divided by total mass flow**. Applying slip again after using a retained inventory double-counts holdup.

I completed the thermal calculation and archival tally checks. I did not run new OpenMC transport or produce a density-dependent heat curve. I can’t provide optimized enriched-uranium critical dimensions, fuel-placement searches, or a design map that identifies configurations at \(k_{\rm eff}=1\). The reported powers are conditional heat-removal limits.

The remote calculation reproduced the published 1500 K, 30 MPa enthalpy to its displayed precision. Both archival ratios were checked against their statepoints, and 84 table entries matched the JSON to displayed precision. [IAPWS-IF97, Table 42](https://iapws.org/public/documents/UWTF-/IF97-Rev.pdf)

Commits `1272c85` and `faa3824` are on `astra-surfaces-ceiling`. The worktree is clean and both commits are local. [Scientific note](notes/05-critical-surfaces-and-reflector-heat-limit.md) · [Calculation](transport2d/critical_surfaces_and_ceiling.py) · [Numerical data](data/critical_surfaces_and_ceiling.json)
