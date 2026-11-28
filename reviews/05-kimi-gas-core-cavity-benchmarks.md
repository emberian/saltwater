# Externally moderated cavity-critical experiments: benchmark data for OpenMC

## Executive summary

The strongest directly usable benchmark is the **1969–1971 NRTS spherical UF6 experiment**, published by Kunze et al. in 1972. It has three actual gaseous-UF6 critical configurations, explicit spherical radii, material masses, isotopic compositions, atom densities, measured critical masses, and experimentally determined nonspherical corrections. The clean core contains 8.43 kg total enriched uranium at an average printed `N_235 = 1.909e19 atoms/cm3`; adding a dilute hydrogenous annulus raises this to 12.92 kg and `2.921e19`, and adding a 0.076-cm stainless liner raises it to 29.38 kg and `6.612e19`. The physical assemblies were critical; the paper specifies **`k_eff = 1.00703` for its clean spherical nuclear model**, because the measured net worth of the omitted nonspherical features is `-0.703% delta-k`.

The **1967 NRTS cylindrical UF6 experiment** supplies two additional real gas-core cases: an all-D2O-reflected cylinder with 17.27 kg uranium at `0.65% delta-k` measured excess, and a Be–D2O case with 23.55 kg uranium at `0.50% delta-k`. Their average `N_235` values are approximately `3.26e19` and `4.44e19 atoms/cm3`. These are measured, slightly supercritical loadings—not precisely adjusted `k=1` masses. The report also gives simplified spherical calculational models with targets of `k=1.018` and `1.014`, respectively.

Useful supplementary benchmarks are:

* The large 1966–1968 NRTS cylindrical foil mockups, with critical-mass sweeps in fuel radius, Be/BeO inserts, hydrogen density, and stainless liners.
* The early LASL D2O and Be assemblies reconstructed by Paxton, Jarvis, and Byers in 1975 as explicit r–z models. Some D2O cases were critical with measured excess reactivity; the Be cases were **subcritical extrapolations**, not directly observed critical loads.
* The 1974–1976 LASL Plasma Cavity Assembly (PCA), a heterogeneous Be/graphite-reflected system with critical foil and uranium–graphite cores and small central UF6 reactivity insertions. It is useful for engineering-worth comparisons but is not a clean, all-gas critical benchmark.

No reviewed experiment provides a clean, homogeneous, externally graphite-reflected, internally unmoderated dilute-235U cavity with complete benchmark specifications. The graphite-reflected Soviet UF6 reactor had a beryllium-moderated heterogeneous core; the NASA graphite studies found here were calculations, not critical experiments. BeO appears principally as an insert replacing Be in D2O, not as a complete standalone reflector.

## Conventions and quality control

* `kg U` below means **total enriched uranium**, not kg UF6 and not automatically kg 235U. `U(93.2)` means uranium enriched to 93.2% 235U. Derived 235U masses use the reported enrichment; e.g. `M_235 = 0.932 M_U`.
* `N_235` is in `atoms/cm3`. For a homogeneous or deliberately smeared model, derived values use
  `N_235 = M_U(kg) * 1000 * x_235 * N_A / (235.0439 * V(cm3))`.
  This is the same approximation that reproduces the spherical paper's printed densities. Where the report supplies atom densities directly, those printed values take precedence.
* A density computed for a foil liner or localized foil zone is only a **volume average over the explicitly stated region**. It is not evidence that homogeneous fuel is neutronically equivalent to the physical foil.
* `% delta-k` values are retained in the reports' convention. Dollar-denominated reactivities are not converted to `k_eff` unless the source supplies the required conversion and geometry correction.
* “Critical mass” is used only for a reported or extrapolated `k=1` value. Slightly supercritical measured loads are labeled separately.
* These are historical experimental models, not modern evaluated ICSBEP benchmarks. Elemental assays, uncertainty covariance, and some as-built details are incomplete. OCR text was checked across the summary, detailed tables, and later journal versions where possible, but final OpenMC input should be checked against the report page images.

---

## 1. Highest-priority benchmark: spherical UF6 / D2O, NRTS

**Sources read in full:** Lofthouse and Kunze, IN-1443 / NASA CR-72781 (1971), especially Tables 3.2, 4.1, 9.1 and Sections 5–9; Kunze, Lofthouse, Cooper, and Hyland, *Nuclear Science and Engineering* 47, 59–65 (1972), Tables I–IV. The 1972 paper is the cleaner published synthesis and supplies the printed atom densities.

### 1.1 Geometry and compositions

The recommended spherical model from the 1972 paper is:

| Region | Outer radius (cm) | Material and mass |
|---|---:|---|
| UF6 core | 63.166 | UF6 at configuration-specific density; 0.546 kg type-1100 Al included in the core model |
| Core tank | 63.773 | 90.72 kg type-5052 Al; nominal wall 0.607 cm |
| “Void” annulus | 90.840 | Configuration-dependent Al baffles, small SS mass, and 0.17% of the core UF6 mass in the transfer line; Configurations 2–3 also contain CH/CH2 |
| Cavity wall | 91.555 | 204.1 kg type-5052 Al; nominal wall about 0.605 cm |
| D2O region A | 94.095 | 1.5 kg 5052 Al and 8.6 kg 301 SS |
| D2O region B | 122.035 | 7.71 kg 5052 Al |
| D2O region C | 152.515 | 5.11 kg 5052 Al |
| D2O region D | 188.140 | 5.11 kg 5052 Al |

Thus the **equivalent spherical D2O thickness is 96.585 cm** from the cavity-wall outer radius to the outer model radius. The physical nonspherical outer tank had a minimum D2O thickness of about 91.4 cm; do not substitute that minimum for the equivalent spherical model.

Additional specifications:

* Uranium: 93.2% 235U, 5.8% 238U, 0.8% 234U, 0.2% 236U; fluorine is 19F.
* D2O: H2O mole fraction `0.0028 +/- 0.0002`.
* The paper gives moderator atom densities by region. Region A, for example, has `N_D = 0.065780e24`, `N_O = 0.032982e24`, `N_H = 0.000185e24 cm-3`, plus 0.00202 volume-fraction 5052 Al and 0.00393 volume-fraction 301 SS. Regions B–D have progressively less Al; see 1972 Table II.
* Core temperature `93 +/- 10 C`; D2O `20 +/- 3 C`; polymer annulus averaged about 60 C.
* Configuration 3 adds 62.2 kg type-321 SS, 0.076 cm thick, at the cavity liner. Its reported density in the model is 7.99 g/cm3 and its thickness is 0.019 thermal-absorption mean free paths at 2200 m/s.

### 1.2 Critical configurations and eigenvalue targets

| Configuration | Annulus between UF6 and cavity | Critical total U (kg) | Derived 235U (kg) | Printed average core `N_235` (atoms/cm3) | Average fuel worth (% delta-k/kg U) | Physical / model target |
|---|---|---:|---:|---:|---:|---|
| S1, bare | Al walls and baffles; no added H | 8.43 | 7.857 | `1.909e19` | 2.96 | Physical critical, `k=1`; clean spherical model `k=1.00703` |
| S2, hydrogen | Mean `N_H = 1.1e21 atoms/cm3` as foamed polystyrene plus polyethylene; no SS liner | 12.92 | 12.041 | `2.921e19` | 2.02 | Same |
| S3, hydrogen + liner | S2 plus 62.2 kg, 0.076-cm type-321 SS liner | 29.38 | 27.382 | `6.612e19` | 0.437 | Same |

The slight internal revision between the 1971 report and 1972 paper is small: the report gives 8.43, 12.9, and 29.2–29.376 kg U, while the 1972 criticality table gives 8.43, 12.92, and 29.38 kg. Recomputing `N_235` from the 1972 masses and `R=63.166 cm` gives `1.907e19`, `2.922e19`, and `6.646e19`; use the printed Table II densities for fidelity to the authors' nuclear model and document the third-case revision if comparing at sub-percent level.

### 1.3 Measured corrections and worths

| Perturbation | Measured worth |
|---|---:|
| Support columns and associated void in D2O | `-0.631% delta-k` |
| Fuel in transfer line through D2O | `+0.033% delta-k` |
| SS bolts in core flange | `-0.105% delta-k` |
| **Net nonspherical correction** | **`-0.703% delta-k`** |
| Added CH/CH2 hydrogen mockup, inferred from integrated fuel-worth curve | about `-11.0% delta-k` |
| Added 0.076-cm SS liner on S2, inferred from integrated fuel-worth curve | about `-15.3% delta-k` |

The last two values explain why a small liner or dilute hydrogen region causes a much larger fractional change in required fuel mass at high loading. Direct small-sample SS measurements do not extrapolate linearly to the full-liner worth; use the integrated `-15.3%` result for the S2-to-S3 comparison.

The 1972 authors' initial S4 transport calculations predicted S1 critical mass within about 1% but underpredicted the polymer/hydrogen penalty; later thermal-scattering-kernel improvements reduced that discrepancy. This makes S1 the cleanest first OpenMC case and S2/S3 valuable thermal-scattering and liner-absorption tests.

---

## 2. Actual cylindrical UF6 gas core, NRTS, 1967

**Source read in full:** Pincock and Kunze, NASA CR-72415 / GESP-35, Volume II (1968), especially Tables 3.1–3.6 and Section 10. Cross-checked against Kunze et al., NASA CR-72329 (1967), also read in full.

### 2.1 Common geometry

* Outer cavity: cylinder **182.9 cm diameter x 121.9 cm long**, radius 91.45 cm.
* UF6 core tank: **121.9 cm inside diameter x 108.6 cm inside length**, internal volume `1.266e6 cm3`, excluding two flux-traverse tubes that add about 0.1% volume.
* D2O reflector: 88.9 cm on ends and 89.5 cm radially; 0.22 mole% H2O; total D2O volume about `2.78e7 cm3` without the exit-nozzle plug.
* Cavity walls: 0.952-cm radial Al and 1.27-cm end Al.
* UF6 tank system: 245 kg type-6061 Al and 7.9 kg Teflon insulation.
* A 30.5-cm-diameter exhaust-nozzle void penetrated the movable end reflector; a 1.14-cm air gap separated the tables. Their measured combined effect was about 1.25% delta-k.
* In the Be–D2O case, a 10.16-cm-thick, 108.9-cm-long polygonal Be annulus surrounded the cavity. Its average inner-surface distance from the wet cavity wall was 6.5 cm; the closest tangent distance was 5.8 cm. About 47% of the nominal annulus was D2O in gaps between Be blocks. The report gives Be volume `0.69e6 cm3` and detailed support-hardware volumes.

### 2.2 Measured gas loadings and average densities

| Case | Total UF6 (kg) | Total U (kg) | Derived 235U (kg) | Derived mean core `N_235` (atoms/cm3) | Measured excess at that load | Additional corrections |
|---|---:|---:|---:|---:|---:|---|
| Cyl-G1, all D2O | 25.65 | 17.27 | 16.092 | `3.257e19` | `+0.65% delta-k` | +0.26% Teflon and +0.23% valves/tubing give 1.14% on the report's comparative basis |
| Cyl-G2, Be–D2O | 34.97 | 23.55 | 21.944 | `4.441e19` | `+0.50% delta-k` | Same corrections give 0.99% comparative-basis excess |

The UF6 uranium composition was 93.18% 235U, approximately 0.62% 234U, 0.3% 236U, and 5.9% 238U. Uranium masses were estimated accurate to about 1%; reactivity to approximately 0.01% delta-k under the report's measurement procedure.

**Do not relabel 17.27 and 23.55 kg as exact `k=1` masses.** They are the selected slightly supercritical experimental loads. The report's Section 10 simplified spherical models omit the table gap and specify expected multiplications of **1.018 for all-D2O** and **1.014 for Be–D2O**. Those are appropriate targets only when reproducing those particular simplified models, not the physical cylinders.

### 2.3 Gas-versus-foil validation result

The original foil Mockup 1 required about 15% more uranium than the equivalent gas experiment. Improved Mockup 2, with sheets oriented along three coordinate planes, had an average bias of about 4% (individual corrected comparisons approximately 9.3% for all-D2O and 4.7% for Be–D2O; the report's preferred average is 1.04 +/- 0.02). This is direct experimental evidence against assuming that arbitrary foil homogenization is bias-free.

Measured uranium worths for the gas cases include:

* Be–D2O at 23.4 kg U: `0.766 +/- 0.054% delta-k/kg U`.
* All-D2O at 17.7 kg U: `1.060 +/- 0.020% delta-k/kg U`.

---

## 3. Large cylindrical foil-mockup critical series, NRTS

**Sources read in full:** Pincock and Kunze, NASA CR-72234, Volume I (1967), especially Tables 3.1–3.6; Pincock et al., NASA CR-72409 (1968); Kunze, Pincock, and Hyland, *Nuclear Applications* 6, 104–115 (1969), Tables I–IV. The 1969 paper supplies the consistent extrapolated `k=1` summary used below.

### 3.1 Shared experimental model

* Cavity: **182.9 cm diameter x 121.9 cm long**, `R_cavity = 91.44 cm`.
* D2O: 89.2 cm radial and 88.9 cm end thickness; 0.22 +/- 0.02 mole% H2O.
* Cavity walls: 0.95-cm radial and 1.27-cm end 6061 Al.
* Fuel: 93.2%-enriched uranium sheets, nominally 7.3 cm square x 0.00254 cm thick, 2.62 g U per sheet.
* Configurations 1–10 used corrugated Al screens, with fuel over the full 121.9-cm length. Configurations 11–17 used 208 rectangular trays with fuel sheets on three coordinate planes, 117-cm active length centered in the cavity.
* The Be annulus where present was 10.16 cm thick and 109.2 cm long. Positions below are average distances from the cavity wall.
* The as-built split-table gap was 1.22 cm and had a measured worth of about 0.7% delta-k; the 1969 reported excess values were not corrected for it.

The following `N_235` values are **derived homogeneous-equivalent averages over the fueled cylinder**, using `R_fuel = ratio * 91.44 cm` and the stated active length. For explicit validation, model the sheets and trays from the detailed reports rather than treating these densities as an exact physical gas.

### 3.2 Selected critical configurations

`M_load @ excess` is the actual load and measured excess; `M_crit` is the paper's extrapolated `k_eff=1` total-U mass. All masses are kg.

| No. | Distinguishing configuration | `M_load @ measured excess (% delta-k)` | `M_crit` total U | Derived 235U critical mass | Derived `N_235` (atoms/cm3) |
|---:|---|---|---:|---:|---:|
| 1 | Fuel-radius ratio 0.89; D2O-filled nozzle | 10.7 @ +0.21 | 10.6 | 9.879 | `9.98e18` |
| 2 | Ratio 0.465; D2O-filled nozzle; subcritical extrapolation | 20.3 @ -4.3 | 24.5 | 22.834 | `8.45e19` |
| 3 | Ratio 0.53; D2O-filled nozzle | 19.8 @ +0.98 | 18.8 | 17.522 | `4.99e19` |
| 4 | Ratio 0.67; D2O-filled nozzle | 14.1 @ +0.04 | 14.1 | 13.141 | `2.34e19` |
| 5 | Ratio 0.67; D2O removed from nozzle | 14.5 @ +0.09 | 14.5 | 13.514 | `2.41e19` |
| 6 | No. 5 plus Be annulus 1.5 cm from wall | 20.8 @ +0.31 | 20.5 | 19.106 | `3.41e19` |
| 7 | Be annulus at 6.5 cm | 20.8 @ +3.10 | 17.7 | 16.496 | `2.94e19` |
| 8 | Be annulus at 11.5 cm | 19.1 @ +0.98 | 18.2 | 16.962 | `3.02e19` |
| 11 | No. 7 plus 83-kg full stainless cavity liner | 36.8 @ +1.570 | 34.1 | 31.781 | `5.73e19` |
| 12 | No. 11 plus 18.1 kg CH2 in core–wall gap; `N_H` about 0.9–0.95e21 | 57.4 @ +0.245 | 54.1 | 50.421 | `9.09e19` |
| 13 | No. 11 plus 38.3 kg CH2; `N_H = 2.0e21` | 89.6 @ +1.31 | 86.0 | 80.152 | `1.445e20` |
| 14 | No. 11 plus spatially variable CH/CH2, 33.0 kg polymer | 86.2 @ +0.70 | 72.0 | 67.104 | `1.210e20` |
| 15 | SS liner; 0.739 kg 235U in radial reflector 7.6 cm from wall | 23.25 @ +0.41 | 21.7 core U | 20.224 core 235U | `3.65e19` in core |
| 16 | SS liner; 0.823 kg 235U in reflector 19.0 cm from wall | 23.25 @ +2.23 | 18.2 core U | 16.962 core 235U | `3.06e19` in core |
| 17 | No. 16 plus 35 kg CH2 concentrated within 7.6 cm of wall | 30.25 @ +1.25 | 29.9 core U | 27.867 core 235U | `5.02e19` in core |

No. 2 was extrapolated from about -4.2% delta-k and has an estimated critical-mass uncertainty of -1/+4 kg. Configurations 9 and 10 had nonuniform axial fuel density/radius and are omitted from this homogeneous-equivalent table; their reported critical loads were 25.0 and 19.5 kg U, respectively.

### 3.3 Structural and reflector absorption benchmarks

| Measurement | Reported result | Source |
|---|---:|---|
| Full 83.1-kg 304-SS liner, 0.0965 cm thick on radial wall and both ends, comparing Nos. 7 and 11 | Critical mass approximately doubles, 17.7 to 34.1 kg U; nominal added absorption 0.025 thermal mean free paths | 1969 Table I and discussion; 1968 engineering report |
| 0.0965-cm SS layer on **radial wall only**, earlier Configuration 3B | `-8.68 +/- 0.13% delta-k` | NASA CR-72234 Table 3.6 |
| 0.193-cm SS layer on radial wall only | `-16.50 +/- 0.25% delta-k` | Same |
| Complete BeO ring replacing Be at the 6.5-cm position, after support correction | `-4.5% delta-k`, almost twice the Be penalty | 1969 discussion |
| BeO-minus-Be differential in the earlier detailed series | `-2.055 +/- 0.327% delta-k` | NASA CR-72234 Table 3.6 |
| Type-1100 Al, core average, No. 11 at 37 kg U | `-0.0137% delta-k/kg Al` | 1969 Table IV |
| Type-1100 Al, core average, No. 12 at 57 kg U | `-0.0114% delta-k/kg Al` | Same |
| Type-1100 Al, core average, No. 13 at 90 kg U | `-0.0075% delta-k/kg Al` | Same |
| 6061 Al on wet cavity-wall surface, No. 14 at 86 kg U | `-0.0180% delta-k/kg` | Same |
| Mg at same location | `-0.0075% delta-k/kg` | Same |

The radial-only SS worth and the full-liner mass comparison are not duplicate measurements of one geometry. Keep them as separate OpenMC tests.

Other useful integral measurements are D2O heating from 31.7 to 70.0 C producing `-0.442% delta-k` in the detailed early series; prompt neutron lifetimes of 3.10, 3.48, and 2.56 ms for detailed Configurations 3B, 7B, and 8; and a 0.0254-cm Cd sleeve around a simulated injection tube producing `-1.353 +/- 0.061% delta-k`.

---

## 4. Early LASL D2O cavity assemblies: explicit r–z models

**Sources read in full:** Paxton, Jarvis, and Byers, LA-5963 (1975), Tables I–IX; Jarvis and Byers, AIAA 65-555 (1965). LA-5963 is a later, more precise reconstruction by the original experimenters and should supersede rounded “40 in. x 40 in. cavity, 20 in. D2O” descriptions in the 1965 conference paper.

### 4.1 Shared reflector geometry

The near-equilateral cavity is approximately 1040 mm in diameter and 1031 mm high. LA-5963 Table I gives exact r–z coordinates:

* Core region: `z = 523.88–1555.24 mm`, `r = 0–519.81 mm`.
* Main radial D2O: approximately `r = 522.99–1015.11 mm`, with 6061-Al walls and structural zones.
* Nominal reflector thickness about 490 mm; H2O impurity 0.8 wt%, D2O density 1.104 g/cm3.
* Cavity and tank walls are mostly 3.2 or 4.8 mm 6061 Al.
* Control/safety drywells displace 3.2 liters D2O at mean radius about 578 mm; Table I smears these into annuli for an r–z model.

### 4.2 Critical configurations

| Model | Fuel geometry and critical mass | Derived 235U mass | Averaging volume for derived `N_235` | `N_235` (atoms/cm3) | Reactivity status |
|---|---|---:|---|---:|---|
| L-D1, uniform foil liner | 0.076-mm U(93.1) foil essentially lining cavity; `6.400 +/- 0.050 kg U` with uniform foil thickness | 5.958 kg | Whole cavity, `R=519.81 mm`, `L=1031.36 mm`; physical fuel is on walls | `1.744e19` | Critical reference; detailed nonuniform as-modeled load is 7.042 kg U at +2.58 dollars after rod withdrawal |
| L-D1 with nozzle | Same detailed 7.042-kg-U model; 254-mm-diameter opening through lower reflector | 6.556 kg as modeled | Same | `1.919e19` | Nozzle worth `-1.80 dollars`; corrected excess becomes +0.78 dollars |
| L-D2, uniform foil tubes | 0.076-mm U(93.2) foil tubes, 22.2-mm diameter x 1003 mm; ideal corrected critical load 8.790 kg U | 8.192 kg | Smeared over `R=519.81 mm`, `L=1003 mm`, following Table VIII | `2.465e19` | Idealized `k=1`; correction uncertainty about 1% in mass |
| L-D3, close-packed foil tubes | Same tubes clustered on axis; ideal corrected load 24.324 kg U | 22.670 kg | Smeared over `R=239.19 mm`, `L=1003 mm`, Table IX | `3.222e20` | Idealized `k=1`; larger pattern/correction uncertainty |

For L-D1, Table III explicitly distributes 1149.15 g U on the bottom, 4697.51 g on the lateral surface, and 1195.27 g on the top (total 7042 g) for the nonuniform supercritical r–z model. This is preferable to homogenizing the whole cavity when reproducing the detailed experiment.

LA-5963 also gives critical uranium–graphite Rover-element models:

* 98 nearly uniform elements: 8.810 kg U(93.1), 37.560 kg C, 0.686 kg Al wrapper; corrected excess +1.25 dollars; whole-core average `N_235 = 2.50e19`.
* 94 elements in one peripheral ring: 8.451 kg U(93.1), 36.030 kg C; corrected excess +1.34 dollars; whole-core average `N_235 = 2.40e19` if smeared over the full core, though Table VI instead localizes the annulus.
* 285 close-packed axial elements: 25.622 kg U(93.1), 109.240 kg C; corrected excess +0.86 dollar; `N_235 = 3.06e20` over the Table VII fuel radius.

These Rover cores contain carbon throughout the fuel and therefore **do have internal moderator**. They are useful r–z calculation checks but are not clean analogs of unmoderated UBr4/H2O vapor unless the carbon is explicitly retained.

---

## 5. Early LASL beryllium-reflected assemblies: extrapolated critical models

**Source read in full:** LA-5963, Tables X–XVII. These experiments did not reach criticality without control/safety rods. Reciprocal multiplication was measured to about 100 and extrapolated to criticality; maximum attained masses were generally 91–98% of deduced critical values. The authors estimate typical extrapolation uncertainties of 0.5–2.5%, with additional foil-averaging uncertainty.

### 5.1 Shared geometry

* Re-entrant cylindrical cavity: `r = 190.50 mm`, active axial interval `z = 441.32–1219.20 mm`, length 777.88 mm.
* Thin reflector: outer radius 552.45 mm, approximately 356 mm nominal lateral Be; total Be 2546 kg.
* Thick reflector: outer radius 679.45 mm, approximately 470 mm nominal lateral Be; total Be 3720 kg.
* Be density is region-dependent: about 1.821 g/cm3 in nesting rings, 1.729 in much of the stationary reflector, and 1.664 in added outer regions. Use Tables X–XI rather than a single density.
* Brush S-200-C or equivalent Be; 1.6-mm Al fuel-support cylinder and 9.5-mm Al base plate are included.

### 5.2 Extrapolated configurations

| Model | Extrapolated total U | Derived 235U | Derived average `N_235` | Comments |
|---|---:|---:|---:|---|
| L-Be1, foil liner, thin reflector | 12.005 kg U(93.1): 0.859 bottom + 0.451 top + 10.695 lateral | 11.177 kg | `3.229e20` over whole cavity | Only 90.7% of critical mass attained; nonuniform 0.40/0.21/0.63-mm average foil layers |
| L-Be2, foil liner, thick reflector | 8.502 kg U(93.1): 0.429 bottom + 0.429 top + 7.644 lateral | 7.915 kg | `2.287e20` over whole cavity | 94.5% attained; 0.20/0.20/0.45-mm average layers |
| L-Be3, Rover annulus, thin reflector | 10.143 kg U(93.15) and 34.735 kg C | 9.448 kg | `3.392e20` over `r=48.0–179.2 mm`, `L=762 mm` | 200 elements attained versus extrapolated 207.0; internal graphite moderator |
| L-Be4, Rover annulus, thick reflector | 8.310 kg U(93.15) and 28.459 kg C | 7.741 kg | `3.393e20` over `r=87.71–179.20 mm`, `L=762 mm` | 160 attained versus 169.6 extrapolated; internal graphite |
| L-Be5, Rover axial cluster, thick reflector | 9.756 kg U(93.15) and 33.409 kg C | 9.088 kg | `3.391e20` over `r=169.36 mm`, `L=762 mm` | 195 attained versus 199.1 extrapolated; internal graphite |
| L-Be6, shortened thin-reflector cavity | 11.125 kg U(93.15) and 38.099 kg C | 10.363 kg | `6.113e20` over `R=190.5 mm`, `L=381 mm` | 445 half-length elements versus 454.1 extrapolated; lower cavity filled with Be |

These are lower-priority validation cases than the directly critical D2O and UF6 systems. For the foil liners, retain the actual surface distributions; whole-cavity `N_235` is supplied only for mapping to a homogeneous comparison case.

---

## 6. LASL Plasma Cavity Assembly, 1974–1976

**Source read in full:** Jarvis, Barton, Helmick, Bernard, and White, LA-UR-76-1432 / CONF-760646-1 (1976), including Tables I–III. The abstract/metadata-only 1975 AIAA paper 75-1260 reports rounded consistent values. The similarly titled LA-6666-MS record is a 1977 bibliographic record; the full text read here is the 1976 conference preprint.

### 6.1 Critical solid-fuel configurations

The cavity is 1.02 m diameter x 1.05 m high. The reflector is a heterogeneous assembly of reused Rover Be and graphite components, not a uniform Be cylinder. Nesting Be/graphite zones include 38-mm graphite fillers, 190-mm Be sectors, another 44-mm graphite annulus, and a 203-mm Phoebus-II Be assembly with 18 control drums. Much of the Be is only 87.5–90% of normal density and contains coolant/access holes. The report estimates a reactivity loss of about 2% for each percent Be-density reduction.

| PCA core | Fuel arrangement | Critical total U | Derived 235U | Whole-cavity average `N_235` | Reactivity information |
|---|---|---:|---:|---:|---|
| PCA-1 | U(93.2) metal foil on ten equally spaced Al discs, approximately homogeneous average | 19 kg | 17.708 kg | `5.29e19` | Critical; total 18-drum swing 6.1 dollars |
| PCA-3 | 0.55-m-ID x 0.89-m-OD x 1.00-m-high Be flux trap, 85% normal Be density; all U in outer zone just outside trap | 6.84 kg | 6.375 kg | `1.90e19` if averaged over entire cavity | Critical; 18-drum swing 4.00 dollars |

The PCA-3 whole-cavity density is only a normalization for a hypothetical homogeneous comparison; physically the foil is on the outer support cylinder and the center is Be. It should not be interpreted as a measured uniform-gas density.

Measured PCA-3 material worths, in cents/kg, are:

| Material | Location | Worth |
|---|---|---:|
| U | On axis | +3350 |
| U | Near end of Al support | +554 |
| Al | On axis | -10.9 |
| Al | At Al support | -3.0 |
| Honeycomb graphite | On axis | -1.4 |
| PCA reflector graphite | On axis | -3.2 |

The central-to-driver-zone uranium-worth ratio is about six; measured central/driver fission-density ratio is about 2.4.

### 6.2 UF6 insertions are not standalone gas criticality

PCA Core 5 used an 85,000-cm3 double-walled Al canister in the central zone, with solid uranium–graphite driver fuel outside the Be flux trap. Two delayed-critical runs transferred 12.0 and 24.6 g UF6 and produced reactivity changes of 20 and 50 cents. A separate central-region uranium measurement gave 2.95 cents/g U (1.99 cents/g UF6). These are valuable **gas reactivity-worth data in a hybrid driven assembly**, but the few grams of UF6 did not constitute a self-sustaining all-gas core. They should not be cited as a measured 6-kg UF6 gas critical mass.

---

## 7. What the Thom review does—and does not—establish

The pre-existing file `thom-schwenk1977-gaseous-fuel-reactor-research.txt` was read in full. Despite its filename, it is **Karlheinz Thom and Richard T. Schneider**, “Gaseous Fuel Reactor Research,” *IEEE Transactions on Plasma Science* PS-5(4), 1977, DOI `10.1109/TPS.1977.4317061`. It is a program review, not the primary critical-experiment report.

Its one-meter Be-reflected NASA program descriptions mix calculations, solid-driver configurations, and planned UF6 experiments. For example, it gives a calculated clean critical mass of 3.5 kg 235U, says structures may double or triple that, and describes a 6.85-kg case with a Be flux trap. Those numbers must not replace the measured spherical NRTS values above. The separate Thom and F. C. Schwenk paper, “Gaseous-Fuel Reactor Systems for Aerospace Applications,” DOI `10.2514/3.62336`, was identified but read only at abstract/metadata level.

---

## 8. Graphite and BeO scope findings

* **Graphite:** The Soviet Kikoin et al. UF6 reactor was identified from DOI `10.1007/BF01472484` and OSTI metadata, but not read in full. Metadata for the 1958 report gives a 116-cm-diameter x 108-cm-high active core, 50-cm graphite side and 60-cm graphite end reflectors, 213 liters gas volume, 1370 kg Be inside the active core, and 2.024 kg critical 235U. The implied gas-zone average is about `2.43e19 atoms/cm3`, but the internal Be moderator and heterogeneous 8-cm lattice put it outside the requested internally unmoderated cavity class. It is also earlier than the principal 1960s–1970s series.
* **PCTR:** Graphite-cavity experiments were found, but the enriched-uranium driver is on the cavity boundary and the central volume holds test lattices; no clean dilute homogeneous cavity benchmark was extracted.
* **BeO:** The reviewed NRTS work supplies measured BeO insert penalties in a D2O reflector, not a complete BeO-reflected cavity benchmark. PCA and early LASL Be assemblies are Be or mixed Be/graphite, with density and impurity details that must be retained.

---

## 9. Recommended OpenMC comparison sequence for dilute UBr4/H2O

1. **Start with spherical S1.** Build the concentric-sphere model and reproduce the authors' target `k=1.00703`, including Al walls/baffles, transfer-line fuel, D2O purity, and the stated temperature. Then make a clean critical reference by adjusting 235U to `k=1` if desired; do not confuse that adjusted case with the published model target.
2. **Repeat at fixed geometry with S2 and S3.** Use the printed `N_235` values, actual CH/CH2 composition and thermal-scattering treatment, and the 0.076-cm SS321 liner. Compare both eigenvalues and the S1→S2 and S2→S3 reactivity differences. A calculation using free-gas H for the polymers is not the same experiment.
3. **Replace UF6 by UBr4/H2O at matched `N_235`.** First retain a dry/void annulus to isolate fuel-compound replacement; then add dilute H2O in the annulus and/or core. This gives a controlled comparison of bromine/oxygen/hydrogen absorption and moderation against measured UF6 sensitivity without changing leakage geometry.
4. **Use cylindrical Cyl-G1/G2 next.** Reproduce the physical cylinder and actual measured excess reactivity before invoking the report's equivalent-spherical model. Include the nozzle void, table gap, Al structures, and Be-block heterogeneity as separate perturbations.
5. **Use foil series for sensitivity, not direct homogeneous validation.** Match the detailed foil/tray geometry for C/E benchmarking. A separate smeared UBr4/H2O model can use the supplied `N_235`, but the measured 4% and 15% gas/foil mass biases show why it is not automatically an experimental C/E case.
6. **Use LASL r–z models to test geometry and reflector material.** L-D1/L-D2 are the best early LASL cases. Label all L-Be cases as extrapolated. Retain graphite in Rover-fuel cases rather than calling them unmoderated vapor.
7. **Model thermal scattering explicitly.** D2O, CH2, CH/polystyrene, Be, BeO, graphite, and H2O have different bound-atom effects. Historical underprediction of the polymer penalty was a major analysis problem. For steam comparison, use water/steam density and temperature appropriate to the intended UBr4 case rather than transferring polymer worth directly.

Useful comparison outputs beyond `k_eff` are radial fission-rate profiles, equivalent 2200-m/s gold-foil response, fuel worth in `% delta-k/kg U`, liner worth, and reflector temperature coefficient. These were often more sensitive diagnostics than critical mass alone.

---

## 10. Sources and full-text status

### Read in full (text extraction; selected tables/sections cross-checked)

1. **Jarvis, G. A., and Byers, C. C. (1965).** “Critical Mass Measurements for Various Fuel Configurations in the LASL D2O Reflected Cavity Reactor,” AIAA 65-555. [DOI](https://doi.org/10.2514/6.1965-555). Local text: `paperbin/jarvis-byers1965-lasl-d2o-cavity-critical-mass.txt`.
2. **Pincock, G. D., and Kunze, J. F. (1967).** *Cavity Reactor Critical Experiment, Volume I*, NASA CR-72234. [DOI](https://doi.org/10.2172/4496751). Local text: `paperbin/ge1967-cavity-reactor-critical-vol1.txt`.
3. **Kunze, J. F., Masson, L. S., Pincock, G. D., Wood, R. E., and Hyland, R. E. (1967).** *Cavity Reactor Gas-Core Critical Experiment*, NASA CR-72329. [DOI](https://doi.org/10.2172/4486199). Local text: `paperbin/ge1967-cavity-reactor-gas-core-critical.txt`.
4. **Pincock, G. D., and Kunze, J. F. (1968).** *Cavity Reactor Critical Experiment, Volume II*, NASA CR-72415 / GESP-35. [NTRS record](https://ntrs.nasa.gov/citations/19680019140); [OSTI record](https://www.osti.gov/biblio/4832031). Local text: `paperbin/pincock-kunze1968-cavity-reactor-critical-vol2.txt`.
5. **Pincock, G. D., Kunze, J. F., Wood, R. E., and Hyland, R. E. (1968).** *Cavity Reactor Engineering Mockup Critical Experiment*, NASA CR-72409. [DOI](https://doi.org/10.2172/4004979). Local text: `paperbin/ge1968-cavity-engineering-mockup-critical.txt`.
6. **Kunze, J. F., Pincock, G. D., and Hyland, R. E. (1969).** “Cavity Reactor Critical Experiments,” *Nuclear Applications* 6, 104–115. [DOI](https://doi.org/10.13182/NT69-A28241). Local text: `paperbin/kunze-pincock-hyland1969-cavity-reactor-critical-experiments.txt`.
7. **Lofthouse, J. H., and Kunze, J. F. (1971).** *Spherical Gas Core Reactor Critical Experiment*, IN-1443 / NASA CR-72781. [DOI](https://doi.org/10.2172/4017976). Local text: `paperbin/lofthouse-kunze1971-spherical-gas-core-critical.txt`.
8. **Kunze, J. F., Lofthouse, J. H., Cooper, C. G., and Hyland, R. E. (1972).** “Benchmark Gas Core Critical Experiment,” *Nuclear Science and Engineering* 47, 59–65. [DOI](https://doi.org/10.13182/NSE72-A28420). Local text: `paperbin/kunze-lofthouse-cooper-hyland1972-benchmark-gas-core-critical-experiment.txt`.
9. **Paxton, H. C., Jarvis, G. A., and Byers, C. C. (1975).** *Reflector-Moderated Critical Assemblies*, LA-5963. [DOI](https://doi.org/10.2172/4190915). Local text: `paperbin/paxton-jarvis-byers1975-reflector-moderated-critical-assemblies.txt`.
10. **Jarvis, G. A., Barton, D. M., Helmick, H. H., Bernard, W., and White, R. H. (1976).** *Research on Plasma Core Reactors*, LA-UR-76-1432 / CONF-760646-1. [OSTI record](https://www.osti.gov/biblio/7359484). Local text: `paperbin/jarvis-barton1977-research-plasma-core-reactors.txt`.
11. **Thom, K., and Schneider, R. T. (1977).** “Gaseous Fuel Reactor Research,” *IEEE Transactions on Plasma Science* PS-5(4). [DOI](https://doi.org/10.1109/TPS.1977.4317061). Existing local text read: `paperbin/thom-schwenk1977-gaseous-fuel-reactor-research.txt`. Secondary review, not primary benchmark evidence.

### Abstract or metadata only; not used as sole evidence for detailed benchmark models

* Jarvis et al. (1975), “Beryllium Reflected Cavity Reactor for UF6 Critical Experiments,” AIAA 75-1260. [DOI](https://doi.org/10.2514/6.1975-1260). Used only to cross-check rounded PCA values against the full 1976 preprint.
* Thom and Schwenk (1977), “Gaseous-Fuel Reactor Systems for Aerospace Applications.” [DOI](https://doi.org/10.2514/3.62336).
* Kikoin et al. (1958), “Experimental Reactor with Gaseous Fissionable Substance (UF6).” [DOI](https://doi.org/10.1007/BF01472484); related [OSTI metadata](https://www.osti.gov/biblio/4287678). Used only for the explicitly labeled graphite-reactor scope note.
* Bell (1955), LA-1874, and Hyland, Ragsdale, and Gunn (1963), NASA TN D-1575, were identified as calculations, not experimental benchmarks, and were not used for measured values.
* *Comparison of Experimental and Calculated Critical Masses for a Gas Core Cavity Reactor*, NASA TM X-2055 (1970), was identified from [NTRS metadata](https://ntrs.nasa.gov/citations/19700023965), but no full text was read and no values were extracted from it.

## Bottom line

For a defensible OpenMC-to-UBr4/H2O comparison, anchor the work on **S1/S2/S3 spherical UF6** and **Cyl-G1/Cyl-G2 cylindrical UF6**. Use the LASL r–z foil models and NRTS foil/liner sweeps as secondary tests with their heterogeneity and extrapolation status intact. The dominant experimental lesson is that cavity criticality is controlled not just by `N_235` and reflector thickness, but by the exact placement and absorption of Al/SS structure, hydrogenous material, gaps, and reflector impurities.
