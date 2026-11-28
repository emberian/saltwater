# Continuous-Energy Benchmark Validation, Zubrin 3D Transport Check, and 1D Coupled Reproduction

## 1. Primary sources read in full for this stage

In addition to the sources listed in `notes/01-cambridge-text-and-buckling-check.md`, the following primary experimental papers were retrieved and read in full:

| Source | Scope checked |
|---|---|
| A. Staub, D. R. Harris, M. Goldsmith, *Analysis of a Set of Critical Homogeneous U-H2O Spheres*, Nucl. Sci. Eng. 34(3), 263-274 (1968), doi `10.13182/NSE68-A21091` | Gwin and Magnuson Oak Ridge unreflected uranyl-nitrate critical spheres (Experiment 1 = ICSBEP `HEU-SOL-THERM-013` Case 1), exact atom densities, shell/room-return corrections, and fission-age sensitivity |
| Y. Miyoshi, T. Yamamoto, S. Watanabe, *Benchmark Evaluation on Single Core System Composed of 10% Enriched Uranyl Nitrate Solution at STACY*, J. Nucl. Sci. Technol. 39(sup2), 971-973 (2002), doi `10.1080/00223131.2002.10875262` | JAERI STACY 60 cm cylindrical tank water-reflected and unreflected 10%-enriched uranyl-nitrate critical experiments (`LEU-SOL-THERM-004` / `007`) and experimental uncertainty budget |
| J. S. Johnson, K. A. Kraus, *Density and Refractive Index of Uranyl Fluoride Solutions*, J. Am. Chem. Soc. 75, 4594-4595 (1953), doi `10.1021/ja01114a516` | Oak Ridge pycnometric density correlation for aqueous $\mathrm{UO}_2\mathrm{F}_2$ from $1\text{ wt}\%$ to $61.6\text{ wt}\%$ at $25\ ^\circ\mathrm{C}$ and $30\ ^\circ\mathrm{C}$ |
| E. Orban, M. K. Barnett, J. S. Boyle, J. R. Heiks, L. V. Jones, *Physical Properties of Aqueous Uranyl Sulfate Solutions from 20 to 90°*, J. Phys. Chem. 60, 413-415 (1956), doi `10.1021/j150538a007` | Mound/AEC hydrostatic density, viscosity, surface tension, and hydrolysis measurements of $\mathrm{UO}_2\mathrm{SO}_4$ up to $4\text{ mol/kg}$ |
| S. Peterson, *Uranyl Bromides Obtained from Aqueous Solution*, J. Inorg. Nucl. Chem. 17, 135-137 (1961), doi `10.1016/0022-1902(61)80198-X` | Oak Ridge preparation, saturated solution density ($3.36\text{ g/mL}$ at $6.51\text{ M}$), hydrolysis to basic bromide $\mathrm{UO}_2(\mathrm{OH})\mathrm{Br}\cdot 2\mathrm{H}_2\mathrm{O}$, and thermal decomposition of hydrated uranyl bromide to $\mathrm{UO}_3\cdot\mathrm{H}_2\mathrm{O}$ at $200\ ^\circ\mathrm{C}$ and $\mathrm{UO}_3$ at $350\ ^\circ\mathrm{C}$ |

Additional primary phase-equilibrium papers consulted via full text (`Kapustinsky & Lipilina 1956` for $\mathrm{UO}_2(\mathrm{NO}_3)_2$ density; `Secoy 1950` and selected tables/sections of `Marshall & Gill 1974` and `Wang et al. 2016` for $\mathrm{UO}_2\mathrm{SO}_4$ liquid-liquid immiscibility above $286\ ^\circ\mathrm{C}$) are summarized in Section 2.2.

---

## 2. Continuous-energy Monte Carlo validation and audit of Table II

### 2.1 Validation of OpenMC 0.16.0 + ENDF/B-VIII.0 on aqueous uranyl-solution critical experiments

Continuous-energy Monte Carlo runs (`OpenMC 0.16.0`, official `ENDF/B-VIII.0` HDF5 library with `c_H_in_H2O` bound thermal scattering, $200$ active batches $\times\ 20{,}000$ particles = $4 \times 10^6$ active histories) were checked against two benchmarked aqueous uranyl-solution critical assemblies:

| Benchmark | Geometry and fuel | Experimental $k_{\mathrm{eff}}$ | OpenMC + ENDF/B-VIII.0 $k_{\mathrm{eff}}$ | Bias ($k_{\mathrm{calc}} - k_{\mathrm{exp}}$) |
|---|---|---:|---:|---:|
| `HEU-SOL-THERM-013` Case 1 (Oak Ridge, Gwin & Magnuson Exp. 1) | Unreflected $69.19\text{ cm}$ ID Al-1100 sphere, dilute uranyl nitrate ($\mathrm{H}/{}^{235}\mathrm{U} = 1378$) | $1.0012 \pm 0.0026$ | $0.9979 \pm 0.0004$ | $-330\text{ pcm}$ ($-1.2\sigma$) |
| `LEU-SOL-THERM-004` Case 1 (JAERI STACY) | Water-reflected $59.0\text{ cm}$ ID SUS304L cylinder ($H_c = 41.53\text{ cm}$), 10%-enriched uranyl nitrate | $0.9996 \pm 0.0009$ | $0.9998 \pm 0.0004$ | $+20\text{ pcm}$ ($+0.2\sigma$) |

Both benchmarks agree with experiment within experimental uncertainty, validating both low-enriched water-reflected cylindrical solution criticality and unreflected high-leakage light-water fast-age transport.

### 2.2 Solution density bias and continuous-energy check of Kraus et al. Table II

A $2\text{ mol}\%$ anhydrous salt + $98\text{ mol}\%\ \mathrm{H}_2\mathrm{O}$ solution corresponds to a molality of $m = \frac{0.02}{0.98 \times 0.01801528} = 1.132825\text{ mol/kg H}_2\mathrm{O}$. For $\mathrm{UBr}_4$ ($M = 555.0\text{ g/mol}$ at 20% $^{235}\mathrm{U}$), the solute is **$38.6\text{ wt}\%$** of the liquid mass.

Primary experimental liquid densities at $25\ ^\circ\mathrm{C}$ and $m = 1.1328\text{ mol/kg H}_2\mathrm{O}$:
- $\mathrm{UO}_2\mathrm{SO}_4$ ($29.3\text{ wt}\%$): **$\rho_{\mathrm{sol}} = 1.3356\text{ g/cm}^3$** (interpolated between $1.049$ and $1.321\text{ mol/kg}$ at $20\ ^\circ\mathrm{C}$ and $30\ ^\circ\mathrm{C}$ in Orban et al. 1956, Table I).
- $\mathrm{UO}_2\mathrm{F}_2$ ($25.9\text{ wt}\%$): **$\rho_{\mathrm{sol}} = 1.2973\text{ g/cm}^3$** (Johnson & Kraus 1953, Eq. 1: $\rho^{-1} = \rho_w^{-1} - 0.9120\,w + 0.0567\,w^2$).
- $\mathrm{UO}_2(\mathrm{NO}_3)_2$ ($30.9\text{ wt}\%$): **$\rho_{\mathrm{sol}} = 1.3345\text{ g/cm}^3$** (Kapustinsky & Lipilina 1956, apparent molar volume $V_\phi = 65.9 + 5.23\sqrt{m}\text{ cm}^3/\text{mol}$).
- $\mathrm{UBr}_4$ ($38.6\text{ wt}\%$): no concentration-series density measurement for $\mathrm{U(IV)}$ bromide in water was found in the chemical literature (Peterson 1961 measured saturated $\mathrm{UO}_2\mathrm{Br}_2\cdot 3\mathrm{H}_2\mathrm{O}$ at $3.36\text{ g/mL}$, and showed that hydrated uranyl bromide decomposes to solid $\mathrm{UO}_3\cdot\mathrm{H}_2\mathrm{O}$ / $\mathrm{UO}_3$ at $200\text{--}350\ ^\circ\mathrm{C}$). Standard apparent molar volumes ($V_\phi \approx 60\text{--}100\text{ cm}^3/\text{mol}$) give an **unmeasured apparent-molar-volume estimate** of $\rho_{\mathrm{sol}} \approx 1.46\text{--}1.52\text{ g/cm}^3$ for $1.133\text{ mol/kg}\ \mathrm{UBr}_4$ (as opposed to the primary pycnometric measurements above for $\mathrm{UO}_2\mathrm{F}_2$, $\mathrm{UO}_2\mathrm{SO}_4$, and $\mathrm{UO}_2(\mathrm{NO}_3)_2$).

Substituting pure-water `IAPWS-IF97` density ($\rho_w = 1.0027\text{ g/cm}^3$ at $100\text{ bar}, 293\text{ K}$) for the bulk density of a $38.6\text{ wt}\%\ \mathrm{UBr}_4$ solution reduces every nuclide number density by $\sim 31\%$ relative to a $\sim 1.46\text{ g/cm}^3$ apparent-molar-volume estimate and lowers partial water density in the liquid to $0.615\text{ g/cm}^3$. Infinite-medium OpenMC (`ENDF/B-VIII.0`) provides strong evidence that Kraus et al.'s Serpent model used $\rho \approx 1.00\text{ g/cm}^3$:

| Infinite-medium case (`H2O(98%)-UBr4(2%)`) | $k_\infty$ | $\Sigma_a\ [\mathrm{cm}^{-1}]$ | $\Sigma_f\ [\mathrm{cm}^{-1}]$ | $\Sigma_t\ [\mathrm{cm}^{-1}]$ | $\Sigma_{\mathrm{tr},P_0}\ [\mathrm{cm}^{-1}]$ | $D_{P_0}\ [\mathrm{cm}]$ | $v\ [\mathrm{cm/s}]$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Kraus et al. (2024) Table II (Serpent) | $1.1494$ | $0.022534$ | $0.010615$ | — | ($0.2490$ from $D$) | $1.3386$ | $7.011 \times 10^5$ |
| OpenMC, 20 wt% $^{235}\mathrm{U}$, $\rho = 1.0027\text{ g/cm}^3$, $293.6\text{ K}$ | $1.2256 \pm 0.0005$ | $0.022500$ | $0.011343$ | $0.9349$ | $0.5930$ | $0.5621$ | $9.424 \times 10^5$ |
| OpenMC, 20 at% $^{235}\mathrm{U}$, $\rho = 1.0027\text{ g/cm}^3$, $293.6\text{ K}$ | $1.2216 \pm 0.0004$ | $0.022446$ | $0.011281$ | $0.9365$ | $0.5945$ | $0.5607$ | $9.381 \times 10^5$ |
| OpenMC, 20 wt% $^{235}\mathrm{U}$, $\rho = 1.0027\text{ g/cm}^3$, $600.0\text{ K}$ | $1.2005 \pm 0.0005$ | $0.020563$ | $0.010148$ | $0.9333$ | $0.5677$ | $0.5871$ | $1.020 \times 10^6$ |
| OpenMC, 20 wt% $^{235}\mathrm{U}$, $\rho = 1.4600\text{ g/cm}^3$ (est.), $293.6\text{ K}$ | $1.2259 \pm 0.0004$ | $0.032753$ | $0.016517$ | $1.3612$ | $0.8634$ | $0.3861$ | $9.424 \times 10^5$ |

Key physical findings from this comparison:
1. **$\Sigma_a = 0.02250\text{ cm}^{-1}$ matches Table II's $0.022534\text{ cm}^{-1}$ within $0.15\%$**, which is strong evidence that Kraus et al. ran Serpent at pure-water mass density ($\approx 1.00\text{ g/cm}^3$) rather than concentrated brine density ($\Sigma_a = 0.03275\text{ cm}^{-1}$ at $1.46\text{ g/cm}^3$). However, $\Sigma_f$ still differs by $6.9\%$ ($0.011343$ vs. $0.010615\text{ cm}^{-1}$) and zero-buckling $k_\infty$ is $1.2256$ vs. Table II's $1.1494$.
2. **Hypothesis on why $k_\infty = 1.1494$ and $D = 1.3386\text{ cm}$ in Serpent's Table II differ from zero-buckling $k_\infty = 1.2256$ and $D_{P_0} = 0.5621\text{ cm}$:** Because Kraus et al.'s Serpent input deck is not published, the exact cause of the $6.9\%$ $\Sigma_f$ / $k_\infty$ difference is an **unverified hypothesis**. One plausible mechanism is Serpent 2's default fundamental-mode $B_1$ critical-spectrum search (hardening the spectrum until $k(B_1^2)=1$, which lowers one-group $\Sigma_f$ relative to $\Sigma_a$, or cumulative-migration diffusion $D_{\mathrm{CMM}}$ in $0.615\text{ g/cm}^3$ partial water density where $\tau \approx 27 / 0.615^2 \approx 71\text{ cm}^2$), contrasted against zero-buckling $P_0$ out-scatter transport weighting ($D_{P_0} = 0.562\text{ cm}$, $M^2_{P_0} = 25.0\text{ cm}^2$). Whatever the Serpent option, 1-group diffusion constants generated at a single reference spectrum cannot stay accurate across a $20\times$ boiling density drop, motivating continuous-energy finite-geometry Monte Carlo.

---

## 3. Direct 3D continuous-energy Monte Carlo on Zubrin's 1991 column

Running 3D continuous-energy OpenMC directly on Zubrin's specified plenum cylinder ($R = 3.075\text{ cm}$, $L = 65\text{ cm}$, 20%-enriched $2\text{ mol}\%\ \mathrm{UBr}_4$ in $\mathrm{H}_2\mathrm{O}$ at $293.6\text{ K}$) settles its static reactivity without any buckling or extrapolation-length approximation:

| 3D geometry and density | Multiplication factor $k_{\mathrm{eff}}$ | Notes |
|---|---:|---|
| Bare cylinder, $\rho = 1.0027\text{ g/cm}^3$ (pure-water EOS density) | $0.00766 \pm 0.00003$ | $5.4\times$ lower than Cambridge 1D diffusion ($0.0415$); $20\times$ lower than survey estimate ($0.15$) |
| Bare cylinder, $\rho = 1.4600\text{ g/cm}^3$ (estimated $\mathrm{UBr}_4$ liquid density) | $0.03069 \pm 0.00010$ | Still $>32\times$ below criticality |
| With $2\text{ cm}$ radial $\mathrm{H}_2\mathrm{O}$ film reflector ($R_{\mathrm{out}} = 5.075\text{ cm}$), $\rho_{\mathrm{fuel}} = 1.46\text{ g/cm}^3$ | $0.11872 \pm 0.00021$ | Tests Zubrin's proposed wall water layer |
| With $30\text{ cm}$ radial solid $\mathrm{BeO}$ reflector ($R_{\mathrm{out}} = 33.075\text{ cm}$), $\rho_{\mathrm{fuel}} = 1.46\text{ g/cm}^3$ | $0.39477 \pm 0.00036$ | Deeply subcritical even inside a $66\text{ cm}$ OD beryllium-oxide moderator |

In a $3.075\text{ cm}$-radius cylinder, the fast-neutron mean free path ($3\text{--}5\text{ cm}$) exceeds the column radius, so almost every fission neutron escapes radially before moderating. One-group diffusion with linear extrapolation length ($R_e = 3.57\text{ cm}$) overpredicts $k_{\mathrm{eff}}$ by a factor of $5.4$.

---

## 4. Reproduction of Kraus, Read, and Shwageraus (2024) in `cambridge1d`

`cambridge1d` (`cambridge1d/model.py`, `cambridge1d/reproduce.py`) implements the 100-region $P_1$ linear finite-element moving-fuel diffusion solver with Marshak boundary conditions, coupled via damped Picard iteration and guarded critical-power root search to the 1D Rayleigh-momentum / stagnation-enthalpy `IAPWS-IF97` finite-volume solver and isentropic de Laval flashing nozzle.

### 4.1 Eigenvalue and coupled core comparison against all reported benchmarks

| Case in Kraus et al. (2024) | Quantity | Kraus et al. | `cambridge1d` |
|---|---|---:|---:|
| Sec. II.B Case 1 ($L=2\text{ m}$, $u=66\text{ m/s}$, bare 1D) | $k_{\mathrm{eff}}$ | $1.13$ | $1.1328$ |
| Sec. II.B Case 2 ($L=2\text{ m}$, $u=3300\text{ m/s}$, bare 1D) | $k_{\mathrm{eff}}$ | $0.44$ | $0.4388$ |
| Sec. III.B Zubrin 1D slab ($L=0.65\text{ m}$, $u=66\text{ m/s}$, no radial leakage) | $k_{\mathrm{eff}}$ | $1.0261$ | $1.0269$ |
| Sec. III.B Zubrin + radial leakage ($R=3.075\text{ cm}$) | $k_{\mathrm{eff}}$ | $0.0415$ | $0.0410$ |
| Sec. III.B Zubrin coupled at $P=1\text{ MW}$ | $k_{\mathrm{eff}}$ | $0.0417$ | $0.0410$ |
| Sec. III.C.3 Selected 3 m core ($p_0=100\text{ bar}$, $u_0=2\text{ m/s}$, $L=D=3\text{ m}$) | $E_{\mathrm{dep}}\ [\mathrm{MJ/kg}]$ | $1.67$ | $1.702$ |
| Sec. III.C.3 Selected 3 m core | Boiling onset region (of 100) | $19$ | $20$ (face $19$) |
| Sec. III.D Steam inlet ($p_0=100\text{ bar}$, $T_0=623\text{ K}$, $L=D=2\text{ m}$, $1\text{ MW}$) | $k_{\mathrm{eff}}$ | $0.0597$ | $0.0587$ |
| Sec. III.D Steam inlet ($p_0=100\text{ bar}$, $T_0=623\text{ K}$, $L=D=10\text{ m}$, $1\text{ MW}$) | $k_{\mathrm{eff}}$ | $0.5839$ | $0.5813$ |

Parametric sweeps around the $2\text{ m}$ reference core (`cambridge1d/reproduce.py`) reproduce every trend in Fig. 3 of Kraus et al.:
- **Inlet pressure ($5 \to 100\text{ bar}$):** $E_{\mathrm{dep}}$ rises monotonically from $0.592$ to $1.533\text{ MJ/kg}$ as higher saturation temperature delays boiling.
- **Core size ($L = D = 1.5 \to 3.0\text{ m}$):** $E_{\mathrm{dep}}$ rises from $1.403$ to $1.695\text{ MJ/kg}$ ($P = 2.49 \to 12.01\text{ GW}$ at $u_0 = 1\text{ m/s}$).
- **Aspect ratio ($D/L = 0.5 \to 2.0$ at $L = 2\text{ m}$):** at $D/L = 0.5$ ($D = 1.0\text{ m}$, just above the $0.96\text{ m}$ bare critical diameter), radial leakage restricts deposition to $0.036\text{ MJ/kg}$ with **zero steam generation** ($x_{\mathrm{max}} = 0\%$), matching the paper's statement that the propellant remains single-phase liquid across the entire core; at $D/L = 2.0$, $E_{\mathrm{dep}}$ reaches $1.735\text{ MJ/kg}$ ($x_{\mathrm{max}} = 31.9\%$).
- **Inlet velocity ($u_0 = 0.1 \to 20\text{ m/s}$):** $E_{\mathrm{dep}}$ is nearly invariant at low speed ($1.533\text{ MJ/kg}$ at $0.1\text{--}5\text{ m/s}$) and dips slightly to $1.493\text{ MJ/kg}$ at $20\text{ m/s}$ as downstream boiling shifts flux marginally toward the boundary.

### 4.2 Three internal discrepancies identified in Kraus et al.'s Tables V and VI

1. **Frozen Wood acoustics vs. equilibrium flashing acoustics at the nozzle throat (Eq. 22 vs. Table V):**
   Evaluating `IAPWS-IF97` directly at Table V's nozzle entry ($p = 99.8\text{ bar}$, $h = 1821.2\text{ kJ/kg}$, $u = 13.4\text{ m/s}$) gives two distinct sonic throats depending on whether the phase-change entropy-derivative term in Eq. (22) (Le Martelot et al. 2013, Eq. 5.9) is included:
   - **Full equilibrium Eq. (22) (`hem_landau`):** sonic throat at **$p^* = 64.45\text{ bar}$, $u^* = 249.5\text{ m/s}$, $x^* = 35.8\%$, $A^* = 0.659\text{ m}^2$**.
   - **Wood's frozen first sum alone (`wood_frozen`):** sonic throat at **$p^* = 49.15\text{ bar}$, $u^* = 322.15\text{ m/s}$, $x^* = 37.69\%$, $A^* = 0.702\text{ m}^2$** — matching Table V's **$49.1\text{ bar}$, $322.2\text{ m/s}$, $37.7\%$, $0.7\text{ m}^2$** to four significant figures.
   Thus Kraus et al.'s nozzle code omitted or unit-suppressed (e.g. `bar` vs `Pa` in $\partial S/\partial p$) the thermal phase-change compressibility term in Eq. (22). Because the supersonic exit is solved at fixed area $A_{\mathrm{out}} = A_{\mathrm{core}}$ for the imposed core mass flow rate $\dot{m}$, the exit state ($p_e = 2.03\text{ bar}$, $u_e = 796.4\text{ m/s}$, $T_e = 393.8\text{ K}$, $x_e = 45.3\%$), vacuum thrust ($12.72\text{ MN}$), and specific impulse ($91.49\text{ s}$) are unaffected by the throat condition and are reproduced identically ($12.63\text{ MN}$, $90.8\text{ s}$ end-to-end from our coupled core; $12.723\text{ MN}$, $91.49\text{ s}$ from Table V's entry state).
2. **Core energy-balance offset ($1.67\text{ MJ/kg}$ vs. $1.729\text{ MJ/kg}$):**
   At $100\text{ bar}, 293\text{ K}$, `IAPWS-IF97` gives $h_0 = 92.66\text{ kJ/kg}$. Reaching Table V's nozzle entry ($h = 1821.2\text{ kJ/kg}$, $u = 13.4\text{ m/s}$) requires $\Delta H = 1.7286\text{ MJ/kg}$, $3.5\%$ above Table VI's $E_{\mathrm{dep}} = 1.67\text{ MJ/kg}$. Our coupled cell-midpoint solver gives $E_{\mathrm{dep}} = 1.702\text{ MJ/kg}$ ($h_{\mathrm{out}} = 1794.7\text{ kJ/kg}$), sitting within $1.6\%$ of both numbers while satisfying exact stagnation-enthalpy conservation.
3. **Fission burnup definition in Eq. (19) ($\eta = 0.0025\%$):**
   At $E_{\mathrm{dep}} = 1.67\text{ MJ/kg}$ and $E_{\mathrm{fiss}} = 202.28\text{ MeV}$, the true single-pass fraction of $^{235}\mathrm{U}$ atoms fissioned is $\eta_{\mathrm{flow}} = \frac{E_{\mathrm{dep}} / E_{\mathrm{fiss}}}{n_{235}} = 6.16 \times 10^{-5}\%$ ($0.0000616\%$), about $40.6\times$ smaller than Table VI's $0.0025\%$; Eq. (19) in Kraus et al. divides a line integral $\int (\phi\Sigma_f/u)\,dx$ $[\mathrm{cm}^{-3}]$ by total core $^{235}\mathrm{U}$ atom inventory without a volume factor.
