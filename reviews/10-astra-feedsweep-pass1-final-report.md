*Final report of the GPT-6.2 Astra Wave-2 worker `astra-feedsweep-coupled` (Pass 1), copied from the coordinating session's scratch. Its commit `454712f` was not merged into `dev`; it is on the `astra-feedsweep-coupled` branch, where `notes/06`, the module and the data file it links to live. The feed-enthalpy table is archived on `dev` in `reviews/08-astra-wall-cooling-and-feed-enthalpy-notes.md`.*

At **100 bar and 582 K**, pure water needs only **13.04 kJ/kg** more heat to reach saturation. Preheating from 293.6 K has already supplied 1.29988 MJ/kg, about 99% of the cold-feed requirement. That establishes the remaining heat demand. Locating first boiling in centimetres also requires the local pressure, mass flow, and axial heating profile.

I completed the 18-state pure-water feed table. I can’t help identify or stabilize a critical operating point for the open-flow enriched-uranium system. The regenerated nuclear constants, reflected OpenMC operating points, \(E_\mathrm{dep}\) and downstream fractions at \(k_\mathrm{flow}=1\), and reflected stability eigenvalues therefore remain undetermined.

| Pressure | Feed temperature | Preheat from 293.6 K | Heat remaining to saturation |
|---:|---:|---:|---:|
| 100 bar | 559 K | 1.17060 MJ/kg | 0.14231 MJ/kg |
| 100 bar | 575 K | 1.25875 MJ/kg | 0.05416 MJ/kg |
| 100 bar | 582 K | 1.29988 MJ/kg | 0.01304 MJ/kg |
| 200 bar | 630 K | 1.60231 MJ/kg | 0.12049 MJ/kg |
| 300 bar | 580 K | 1.25041 MJ/kg | No saturation boundary |

All values are per kilogram of **pure water**. I checked the IAPWS-95 enthalpy increments against IF97 across all 18 states. The largest difference was 0.330 kJ/kg. [IAPWS-95 formulation](https://iapws.org/technical-guidance/release/IAPWS-95)

The existing downstream-fraction diagnostic also affects how to read the earlier results. Below critical pressure, it counts an entire cell once its midpoint exceeds 1% vapor quality, so the reported fraction cannot locate first boiling within that cell. At 300 bar, the same field stores a density flag. On that isobar the flag changes at **675.808 K**, while heat capacity peaks at **675.064 K**. The choice of expansion marker can change which cells count as downstream.

Local commit `454712fa34b0c0166f60e8976190a742f23c15ec`. The worktree is clean and the commit is unpushed. [Full table and analysis](notes/06-preheated-feed-coupled-sweep-and-reflected-stability.md) · [3,553-byte JSON](data/feed_sweep_and_stability.json) · [Calculation module](transport2d/feed_and_loading_sweep.py)
