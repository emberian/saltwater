# Static Density Sweeps, 2D Frozen-Field Transport, and Boiling-Channel Stability

This note completes the two static continuous-energy Monte Carlo calculations specified in `START.md`—sweeping criticality across solution density, salt anion, and external radial moderators (`transport2d/density_sweep.py`), then evaluating 2D axisymmetric $(r, z)$ continuous-energy transport on the frozen 100-zone 1D boiling profile (`transport2d/frozen_field.py`)—together with the subcooled-plug enthalpy decomposition, independent `#tooth` conservation/realizability audits (`cambridge1d/verify_certificates.py`), and generalized-inertia space-time linear stability spectra (`cambridge1d/dynamic_stability.py`).

All Monte Carlo runs use `OpenMC 0.16.0` with official `ENDF/B-VIII.0` continuous-energy cross sections and thermal scattering tables (`c_H_in_H2O`, `c_Be_in_BeO` + `c_O_in_BeO`, `c_D_in_D2O` + `c_O_in_D2O`, `c_Graphite`).

---

## 1. Infinite-medium sweep across solution density and vapor scattering kernel

For $2\text{ mol}\%\ \mathrm{UBr}_4 + 98\text{ mol}\%\ \mathrm{H}_2\mathrm{O}$ at $20\text{ wt}\%\ ^{235}\mathrm{U}$ ($20.204\text{ at}\%\ ^{235}\mathrm{U}$), holding stoichiometry fixed while varying bulk density from concentrated room-temperature brine ($\rho = 1.46\text{ g/cm}^3$) down to dilute superheated vapor ($\rho = 0.001\text{ g/cm}^3$) separates intrinsic neutron multiplication $k_\infty$ from spatial migration area $M^2 = D_{P_0} / \Sigma_a$:

| Regime | $\rho\ [\mathrm{g/cm^3}]$ | $T\ [\mathrm{K}]$ | Bound `c_H_in_H2O` | $k_\infty$ | $\Sigma_a\ [\mathrm{cm}^{-1}]$ | $D_{P_0}\ [\mathrm{cm}]$ | $M^2\ [\mathrm{cm}^2]$ | $B_m^2\ [\mathrm{cm}^{-2}]$ | Thermal $\nu\Sigma_f$ share ($<0.625\text{ eV}$) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| Estimated liquid brine (apparent $V_\phi$) | $1.4600$ | $293.6$ | Yes | $1.2268 \pm 0.0010$ | $0.03277$ | $0.3860$ | $11.78$ | $1.923 \times 10^{-2}$ | $94.84\%$ |
| Pure-water EOS liquid | $1.0027$ | $293.6$ | Yes | $1.2256 \pm 0.0011$ | $0.02248$ | $0.5626$ | $25.03$ | $9.028 \times 10^{-3}$ | $94.83\%$ |
| Mid-void two-phase | $0.5000$ | $584.0$ | Yes | $1.1995 \pm 0.0012$ | $0.01028$ | $1.1769$ | $114.5$ | $1.749 \times 10^{-3}$ | $94.70\%$ |
| High-void two-phase | $0.2000$ | $584.0$ | Yes | $1.1994 \pm 0.0011$ | $0.00411$ | $2.9434$ | $716.3$ | $2.807 \times 10^{-4}$ | $94.71\%$ |
| Saturated $100\text{ bar}$ steam (free gas) | $0.0550$ | $584.0$ | **No** | $1.2023 \pm 0.0011$ | $0.00114$ | $13.558$ | $11{,}938$ | $1.692 \times 10^{-5}$ | $94.78\%$ |
| Saturated $100\text{ bar}$ steam (liquid $S(\alpha,\beta)$ check) | $0.0550$ | $584.0$ | **Yes** | $1.2013 \pm 0.0011$ | $0.00113$ | $10.693$ | $9{,}448$ | $2.129 \times 10^{-5}$ | $94.73\%$ |
| Superheated steam | $0.0150$ | $623.0$ | No | $1.1987 \pm 0.0012$ | $0.00031$ | $49.166$ | $1.600 \times 10^5$ | $1.242 \times 10^{-6}$ | $94.78\%$ |
| Dilute vapor | $0.0010$ | $800.0$ | No | $1.1907 \pm 0.0012$ | $1.97 \times 10^{-5}$ | $712.08$ | $3.623 \times 10^7$ | $5.245 \times 10^{-9}$ | $94.68\%$ |

Two physical points stand out:
1. **Boiling kills criticality through $M^2 \propto \rho^{-2}$, not $k_\infty$:** Because $\mathrm{H}/{}^{235}\mathrm{U} = 97.0$ is invariant when liquid and salt expand homogeneously, $k_\infty$ remains near $1.19\text{--}1.23$ and $>94.6\%$ of fissions stay thermal even at $0.001\text{ g/cm}^3$. What changes by **six orders of magnitude** is the migration area $M^2$, which jumps from $11.8\text{ cm}^2$ in concentrated liquid to $11{,}938\text{ cm}^2$ ($M = 109.3\text{ cm}$) in $100\text{ bar}$ dry steam—requiring a bare equilateral cylinder $> 15\text{ m}$ in diameter to go critical in $100\text{ bar}$ steam alone.
2. **Liquid $S(\alpha,\beta)$ vs. vapor scattering at $584\text{ K}$:** `ENDF/B-VIII.0`'s `c_H_in_H2O` evaluation represents hydrogen-bonded liquid water (with $650\text{ K}$ and $800\text{ K}$ points extrapolated from the liquid model). Applying `c_H_in_H2O` to $584\text{ K}$ steam artificially increases the transport cross section and **underpredicts $D$ and $M^2$ by $26.4\%$** ($9{,}448$ vs. $11{,}938\text{ cm}^2$) relative to free-gas vapor scattering. In two-phase cells below $T_c = 647.1\text{ K}$, weighting `c_H_in_H2O` by the exact liquid-phase hydrogen fraction $f_{\mathrm{H,liq}}$ avoids assigning liquid intermolecular modes to dry vapor.

---

## 2. Salt-anion comparison: quantifying the bromine capture penalty

Comparing Zubrin's $\mathrm{UBr}_4$ against benchmarked uranyl salts at $2\text{ mol}\%$ salt ($1.1328\text{ mol/kg H}_2\mathrm{O}$, $20\text{ wt}\%\ ^{235}\mathrm{U}$, $293.6\text{ K}$) at primary measured $25\ ^\circ\mathrm{C}$ solution densities isolates the neutronic cost of four bromine atoms per uranium atom:

| Salt formula ($2\text{ mol}\%$) | Liquid density $\rho\ [\mathrm{g/cm^3}]$ | $k_\infty$ | $\Sigma_a\ [\mathrm{cm}^{-1}]$ | $\Sigma_f\ [\mathrm{cm}^{-1}]$ | $D_{P_0}\ [\mathrm{cm}]$ | $M^2\ [\mathrm{cm}^2]$ | $B_m^2\ [\mathrm{cm}^{-2}]$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{UBr}_4$ (pure-water EOS) | $1.0027$ | $1.2256 \pm 0.0011$ | $0.02248$ | $0.01133$ | $0.5626$ | $25.03$ | $0.00903$ |
| $\mathrm{UBr}_4$ (estimated from apparent $V_\phi$; unmeasured) | $1.4600$ | $1.2268 \pm 0.0010$ | $0.03277$ | $0.01653$ | $0.3860$ | $11.78$ | $0.01923$ |
| $\mathrm{UO}_2(\mathrm{NO}_3)_2$ (Kapustinsky 1956) | $1.3345$ | $1.5168 \pm 0.0010$ | $0.03121$ | $0.01947$ | $0.3417$ | $10.95$ | $0.04717$ |
| $\mathrm{UO}_2\mathrm{SO}_4$ (Orban 1956) | $1.3356$ | $1.5455 \pm 0.0009$ | $0.03162$ | $0.02012$ | $0.3359$ | $10.62$ | $0.05144$ |
| $\mathrm{UO}_2\mathrm{F}_2$ (Johnson & Kraus 1953) | $1.2973$ | **$1.5538 \pm 0.0010$** | $0.03218$ | $0.02056$ | $0.3305$ | **$10.27$** | **$0.05384$** |

Parasitic thermal and epithermal resonance capture in $^{79}\mathrm{Br}$ and $^{81}\mathrm{Br}$ costs **$+32{,}700\text{ pcm}$ ($0.327\ \Delta k_\infty$)** relative to $\mathrm{UO}_2\mathrm{F}_2$. Replacing $\mathrm{UBr}_4$ with $\mathrm{UO}_2\mathrm{F}_2$ increases material buckling $B_m^2$ by **$2.80\times$** over concentrated $\mathrm{UBr}_4$ ($5.96\times$ over pure-water-density $\mathrm{UBr}_4$), while still remaining **$11.4\times$ below** Zubrin's assumed $0.6136\text{ cm}^{-2}$.

---

## 3. Finite-cylinder criticality vs. density and external radial reflectors

Continuous-energy $k_{\mathrm{eff}}$ across bare and radially reflected finite cylinders (with external reflectors maintained at $300\text{ K}$) directly tests whether an external moderator can keep $20\%$-enriched $2\text{ mol}\%$ salt steam critical after dryout:

| Cylinder $(R, L)$ | Salt ($20\%$ $^{235}\mathrm{U}$) | $\rho\ [\mathrm{g/cm^3}]$ | $T_{\mathrm{core}}\ [\mathrm{K}]$ | Radial reflector | $k_{\mathrm{eff}}$ | Thermal $\nu\Sigma_f$ share |
|---|---|---:|---:|---|---:|---:|
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $1.0027$ | $293.6$ | Bare | $1.1696 \pm 0.0009$ | $94.8\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $1.4600$ | $293.6$ | Bare | $1.1971 \pm 0.0011$ | $94.8\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.2000$ | $584.0$ | Bare | $0.5427 \pm 0.0011$ | $93.3\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | **Bare** | **$0.0204 \pm 0.0002$** | $71.9\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | $20\text{ cm}\ \mathrm{H}_2\mathrm{O}$ | $0.1883 \pm 0.0006$ | $94.8\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | $30\text{ cm}\ \text{Graphite}$ | $0.2290 \pm 0.0007$ | $92.3\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | $30\text{ cm}\ \mathrm{D}_2\mathrm{O}$ | $0.3051 \pm 0.0007$ | $94.7\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | **$30\text{ cm}\ \mathrm{BeO}$** | **$0.3123 \pm 0.0008$** | $94.1\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ (full mist in $100\text{ bar}$ steam) | $0.0903$ | $584.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.5173 \pm 0.0009$ | $94.6\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0200$ | $623.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.0864 \pm 0.0003$ | $93.0\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UO}_2\mathrm{F}_2$ | $0.0550$ | $584.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.4447 \pm 0.0011$ | $94.8\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UO}_2\mathrm{F}_2$ (full mist in $100\text{ bar}$ steam) | $0.0748$ | $584.0$ | **$30\text{ cm}\ \mathrm{BeO}$** | **$0.6133 \pm 0.0011$** | $95.1\%$ |
| $R=100\text{ cm}, L=200\text{ cm}$ | $\mathrm{UO}_2\mathrm{F}_2$ | $0.0200$ | $623.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.1167 \pm 0.0004$ | $93.2\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $\mathrm{UBr}_4$ | $1.0027$ | $293.6$ | Bare | $0.9584 \pm 0.0010$ | $94.5\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $\mathrm{UBr}_4$ | $1.4600$ | $293.6$ | Bare | $1.0768 \pm 0.0012$ | $94.7\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $\mathrm{UBr}_4$ | $1.4600$ | $293.6$ | $30\text{ cm}\ \mathrm{BeO}$ | $1.1549 \pm 0.0011$ | $95.0\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $\mathrm{UBr}_4$ | $0.0550$ | $584.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.2346 \pm 0.0006$ | $95.2\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $\mathrm{UO}_2\mathrm{F}_2$ (full mist) | $0.0748$ | $584.0$ | $30\text{ cm}\ \mathrm{BeO}$ | $0.4257 \pm 0.0008$ | $95.6\%$ |

**Primary finding of the static sweep:**
- In a bare $2\text{ m} \times 2\text{ m}$ cylinder of $100\text{ bar}$ $\mathrm{UBr}_4$ steam ($\rho = 0.055\text{ g/cm}^3$), continuous-energy $k_{\mathrm{eff}}$ is **$0.0204 \pm 0.0002$**—nearly $3\times$ lower than Kraus et al.'s 1D diffusion value ($0.0597$), because diffusion breaks down when $L_{\mathrm{core}} \sim M$.
- Adding a $30\text{ cm}$ external $\mathrm{BeO}$ reflector boosts steam multiplication by **$15.3\times$** ($0.0204 \to 0.3123$), and retaining the full non-volatile salt load in steam while switching to $\mathrm{UO}_2\mathrm{F}_2$ raises it to **$0.6133$**—**still subcritical by $-38{,}700\text{ pcm}$**. At $20\text{ wt}\%\ ^{235}\mathrm{U}$ and $2\text{ mol}\%$ salt, dry $100\text{ bar}$ steam cannot form a self-sustaining critical zone even inside a $30\text{ cm}$ $\mathrm{BeO}$ moderator.
- Conversely, in liquid phase, correcting $\mathrm{UBr}_4$ density from $1.0027$ to $1.46\text{ g/cm}^3$ flips a compact $70\text{ cm}$-diameter bare cylinder ($R = 35\text{ cm}, L = 150\text{ cm}$) from subcritical ($0.9584$) to critical ($1.0768$, or $1.1549$ with $\mathrm{BeO}$).

---

## 4. 2D axisymmetric $(r, z)$ Monte Carlo on the frozen 1D boiling profile

Mapping the 100-region axial profile of the selected $3\text{ m}$ core (`cambridge1d_reproduction.json`, boiling onset at region 20, $z = 0.57\text{ m}$, exit steam quality $29.4\%$) into 100 axial OpenMC cells with a 15-ring equal-area cylindrical mesh tally (`transport2d/frozen_field.py`) directly tests Cambridge's 1D diffusion physics in 2D $(r, z)$ transport:

| Case | Geometry & physics on frozen boiling profile | $k_{\mathrm{eff}}$ | Post-boiling fission share | Post-boiling epithermal share ($>0.625\text{ eV}$) | Peak heating $z\ [\mathrm{m}]$ | Steam-zone edge/center ratio |
|---|---|---:|---:|---:|---:|---:|
| `1D baseline` | Kraus Table II 1D diffusion ($R=150\text{ cm}, L=300\text{ cm}$) | $1.0001$ | $21.44\%$ | — | $0.285$ | — |
| `A` | 2D OpenMC, bare $3\text{ m}$, $\mathrm{UBr}_4$ ($\rho_0 = 1.003\text{ g/cm}^3$) | $1.0776 \pm 0.0011$ | $33.99\%$ | $5.38\%$ | $0.285$ | $0.063$ |
| `A2` | 2D OpenMC, bare $3\text{ m}$, $\mathrm{UBr}_4$ ($\rho_0 = 1.460\text{ g/cm}^3$) | $1.1338 \pm 0.0009$ | $24.00\%$ | $5.30\%$ | $0.285$ | $0.059$ |
| `B` | Case `A` + upstream $20\text{ cm}$ $\mathrm{B}_4\mathrm{C}$ tube bundle ($35\text{ vol}\%\ \mathrm{B}_4\mathrm{C}$) | $1.0852 \pm 0.0010$ | $32.07\%$ | $5.37\%$ | $0.285$ | $0.063$ |
| `C` | Case `A` + $30\text{ cm}$ radial $\mathrm{BeO}$ reflector ($300\text{ K}$) | $1.1173 \pm 0.0009$ | $52.10\%$ | $5.05\%$ | $0.375$ | **$1.048$** |
| `C2` | Case `A` + $30\text{ cm}$ radial $\mathrm{D}_2\mathrm{O}$ reflector ($300\text{ K}$) | $1.1061 \pm 0.0008$ | $47.59\%$ | $5.01\%$ | $0.315$ | $0.922$ |
| `D` | Case `C` + separated-flow Zivi slip ($S = (\rho_L/\rho_V)^{1/3}$) | $1.1419 \pm 0.0010$ | **$65.55\%$** | $5.67\%$ | $0.375$ | $0.960$ |
| `E` | $3\text{ m}$ core + $30\text{ cm}$ $\mathrm{BeO}$ + Zivi slip + $\mathrm{UO}_2\mathrm{F}_2$ ($\rho_0 = 1.297$) | $1.4955 \pm 0.0009$ | $59.76\%$ | $4.86\%$ | $0.375$ | $0.683$ |
| `F` | $R=35\text{ cm}, L=200\text{ cm}$ (using 3 m axial profile) + $30\text{ cm}$ $\mathrm{BeO}$ + Zivi slip + $\mathrm{UO}_2\mathrm{F}_2$ | $1.3391 \pm 0.0009$ | $49.42\%$ | $4.59\%$ | $0.230$ | **$1.237$** |

Key conclusions and caveats from the 2D frozen-field suite:
1. **Frozen-field caveats ($3\text{ m}$ profile & $k_{\mathrm{eff}} \ne 1$):** Every case `A`–`F` evaluates OpenMC on the **fixed 100-zone axial boiling profile of the $3\text{ m}$ bare core** (including Case `F`, which rescales/pastes that $3\text{ m}$ profile into an $R = 35\text{ cm}, L = 200\text{ cm}$ cylinder rather than solving a $35\text{ cm}$ flow field), and every post-boiling fission share above is reported at **$k_{\mathrm{eff}} \in [1.08, 1.50] \ne 1$**. Thus Case `F` does not by itself establish critical core dimensions or $k = 1$ post-boiling shares; at $k = 1$ with thermal-hydraulic feedback, the boiling front shifts and the shares change (see `notes/04`).
2. **Bare 2D transport confirms the upstream liquid plug on cold feed:** On the exact 1D density profile (`A`), continuous-energy OpenMC peaks at the identical axial cell ($z = 0.285\text{ m}$), yields $k_{\mathrm{eff}} = 1.0776$ (due to Table II's $k_\infty = 1.1494$ vs. zero-buckling $1.2256$), and deposits $34.0\%$ of fission site energy (`kappa-fission`) in the $2.43\text{ m}$ boiling tail ($24.0\%$ at the estimated $1.46\text{ g/cm}^3$ $\mathrm{UBr}_4$ density `A2`). Over $94\%$ of boiling-zone fission remains thermal ($<0.625\text{ eV}$).
3. **Upstream $\mathrm{B}_4\mathrm{C}$ manifold isolation works (`B`):** Placing a $20\text{ cm}$-thick homogenized feed-tube bundle ($35\text{ vol}\%\ \mathrm{B}_4\mathrm{C} + 65\text{ vol}\%$ fissile solution) upstream of $z = 0$ limits parasitic fission in the feed manifold to **$0.0294\%$** of core fission power while slightly raising core $k_{\mathrm{eff}}$ ($+766\text{ pcm}$) via fast-neutron albedo.
4. **External radial reflectors + phase slip invert the radial steam profile (`C`–`F`):** Adding a $30\text{ cm}$ radial $\mathrm{BeO}$ reflector flips the boiling-zone radial edge-to-center ratio from $0.063$ (steeply center-peaked Bessel falloff) to $1.048$ ($1.237$ in `F`), raising the *frozen-profile* post-boiling fission share to $52.1\%$ (`C`) and $65.5\%$ under separated-flow Zivi liquid/solute holdup (`D`). How much of that downstream share survives **coupled** thermal-hydraulic feedback at $k = 1$ is tested by the coupled $(r, z)$ solver in `notes/04`.

---

## 5. Cold-feed subcooled-plug mechanism, `#tooth` verification, and 1D bare-core stability

### 5.1 Why cold-fed ($293\text{ K}$) bare boiling cores saturate near $\Delta h_{\mathrm{sub}}(p_0)$
Decomposing total critical energy deposition $E_{\mathrm{dep}}(p_0)$ of Cambridge's **cold-fed ($T_0 = 293\text{ K}$)** $3\text{ m}$ bare core ($u_0 = 2\text{ m/s}$, using `NuclearData1G.kraus_table_ii()`) against the single-phase subcooled sensible enthalpy rise $\Delta h_{\mathrm{sub}}(p_0) = h_f(p_0) - h(p_0, T_0)$ (`transport2d/photon_and_stability.py`) explains the 1D power ceiling of a cold-fed bare core across a $40\times$ pressure span:

| Inlet pressure $p_0\ [\mathrm{bar}]$ | $T_{\mathrm{sat}}\ [\mathrm{K}]$ | $\Delta h_{\mathrm{sub}}\ [\mathrm{MJ/kg}]$ | Total $E_{\mathrm{dep}}\ [\mathrm{MJ/kg}]$ | Sensible liquid share $\Delta h_{\mathrm{sub}} / E_{\mathrm{dep}}$ | Boiling onset $z_{\mathrm{boil}}\ [\mathrm{m}]$ | Exit steam quality $x_{\mathrm{out}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| $5.0$ | $425.0$ | $0.556$ | $0.602$ | **$92.5\%$** | $0.57$ | $2.9\%$ |
| $25.0$ | $497.1$ | $0.876$ | $1.037$ | **$84.5\%$** | $0.54$ | $8.9\%$ |
| $50.0$ | $537.1$ | $1.067$ | $1.319$ | **$80.9\%$** | $0.54$ | $15.5\%$ |
| $100.0$ | $584.1$ | $1.315$ | $1.702$ | **$77.3\%$** | $0.57$ | $29.4\%$ |
| $150.0$ | $615.3$ | $1.513$ | $1.998$ | **$75.7\%$** | $0.57$ | $48.4\%$ |
| $200.0$ | $638.9$ | $1.725$ | $2.258$ | **$76.4\%$** | $0.63$ | $91.0\%$ |

Across $5 \to 200\text{ bar}$ **for a cold $293\text{ K}$ inlet**, the boiling front is geometrically pinned at $z_{\mathrm{boil}} \approx 0.54\text{--}0.63\text{ m}$—the axial thickness needed for a single-phase liquid slab of radius $R = 1.5\text{ m}$ to reach $k_{\mathrm{eff}} = 1$. Between $75.7\%$ and $92.5\%$ of all deposited energy in this cold-fed bare core simply heats $293\text{ K}$ liquid to $T_{\mathrm{sat}}(p_0)$; the remaining $2.4\text{ m}$ of boiling channel is a subcritical leakage tail. **This kettle fraction is specifically a property of cold $293\text{ K}$ feed:** if the incoming propellant first regeneratively cools an external reflector and enters near $T_{\mathrm{sat}}$ (or up to the brine hydrolysis/demixing temperature limit), $\Delta h_{\mathrm{sub}} \to 0$ by construction and every fission in the liquid driver immediately generates vapor. Around $p_0 = 100\text{ bar}, u_0 = 2\text{ m/s}, T_0 = 293\text{ K}$ ($P^* = 24.13\text{ GW}$), the steady coupled partials are $(\partial k / \partial P)_{u_0} = -3.76\text{ pcm/MW}$ and $(\partial k / \partial u_0)_P = +45{,}474\text{ pcm/(m/s)}$, giving critical power–velocity elasticity $d\ln P^* / d\ln u_0 = 1.0027$.

### 5.2 Independent `#tooth` conservation and realizability verification
`cambridge1d/verify_certificates.py` checks exported 1D steady profiles and nozzle tables against mass flux ($\rho u = G_0$), momentum flux ($p + \rho u^2 = P_0$), midpoint stagnation enthalpy, cell-by-cell `IAPWS-IF97` density realizability, 3-station nozzle conservation, sonic throat Mach $= 1$, and $^{235}\mathrm{U}$ single-pass burnup (`max_rel_mass_residual = 3.32e-12`, `max_momentum_error_Pa = 8.20e-8`, `max_enthalpy_error_J_kg = 1.56e-5`, `throat_mach = 1.000000` on `cambridge1d`'s $3\text{ m}$ baseline, while reproducing the three Table V–VI discrepancies documented in `notes/02` §4.2).

### 5.3 Linearized 1D bare-core stability scoping and model limitations
Linearizing the $3\text{ m}$ bare boiling channel (`NuclearData1G.kraus_table_ii()`) around the washout-compensated equilibrium state ($k_0 = 1.00556$, compensating delayed-neutron precursor washout from $\beta_{\mathrm{static}} = 650\text{ pcm}$ down to $\beta_{\mathrm{eff,flow}} = 97.0\text{ pcm}$ at $\tau_{\mathrm{res}} = 0.496\text{ s}$) and enforcing trapezoidal channel-average momentum inertia $\frac{d}{dt}\int_0^L G(z, t)\,dz$ via $A v = \lambda M v$ (`cambridge1d/dynamic_stability.py`, evaluated at $N_z = 50$ and $N_z = 100$) yields:

| Inlet orifice loss $K_{\mathrm{in}}$ ($\Delta p_{\mathrm{in}}$ at $2\text{ m/s}$) | Clamped-power density-wave $\max\operatorname{Re}\lambda\ [\mathrm{s}^{-1}]$ ($N_z=50 / 100$) | Coupled, constant exit $p$ $\max\operatorname{Re}\lambda\ [\mathrm{s}^{-1}]$ ($N_z=50 / 100$) | Coupled, lumped choked nozzle $\max\operatorname{Re}\lambda\ [\mathrm{s}^{-1}]$ ($N_z=50 / 100$) | Lumped choked-nozzle freq. $f\ [\mathrm{Hz}]$ |
|---|---:|---:|---:|---:|
| $K_{\mathrm{in}} = 0$ ($0.00\text{ bar}$) | $+27.12\ /\ +34.77$ | **$+2.65\ /\ +3.97$** | **$+43.08\ /\ +43.97$** | $17.67\text{ Hz}$ |
| $K_{\mathrm{in}} = 5$ ($0.10\text{ bar}$) | $+20.27\ /\ —$ | **$-0.34\ /\ —$** | $+39.96\ /\ —$ | $17.48\text{ Hz}$ |
| $K_{\mathrm{in}} = 25$ ($0.50\text{ bar}$) | $+1.32\ /\ +3.16$ | **$-2.03\ /\ -2.03$** | $+30.60\ /\ +30.33$ | $16.62\text{ Hz}$ |
| $K_{\mathrm{in}} = 50$ ($1.00\text{ bar}$) | $-2.99\ /\ —$ | $-2.03\ /\ —$ | $+23.77\ /\ —$ | $15.69\text{ Hz}$ |
| $K_{\mathrm{in}} = 100$ ($2.01\text{ bar}$) | $-6.38\ /\ -5.59$ | $-2.03\ /\ -2.03$ | **$+16.57\ /\ +16.41$** | $14.57\text{ Hz}$ |
| $K_{\mathrm{in}} = 200$ ($4.01\text{ bar}$) | $-8.94\ /\ —$ | $-2.03\ /\ —$ | $+9.64\ /\ —$ | $13.65\text{ Hz}$ |

Important physical identifications and caveats on this bare-core 1D model:
1. **Oscillatory density-wave mode & mesh sensitivity:** In the clamped-power column, the leading unstable mode oscillates at $1\text{--}4\text{ Hz}$—it is an **oscillatory boiling density-wave mode**, not a real-eigenvalue static Ledinegg excursion—and its growth rate shifts considerably between $N_z = 50$ and $N_z = 100$ ($+27.1$ vs. $+34.8\text{ s}^{-1}$ at $K_{\mathrm{in}} = 0$, and $+1.32$ vs. $+3.16\text{ s}^{-1}$ at $K_{\mathrm{in}} = 25$, a $2.4\times$ mesh sensitivity due to the sharp boiling boundary on a cell-piecewise grid), so those growth rates are **not mesh-converged**.
2. **Distributed channel inertia & the $-2.03\text{ s}^{-1}$ transport washout floor:** Approximating channel momentum inertia by inlet flux alone ($L\dot{G}_0$) predicts $\max\operatorname{Re}\lambda = -1.32\text{ s}^{-1}$ at $K_{\mathrm{in}} = 0$, whereas channel-average momentum inertia $\int_0^L \dot{G}\,dz$ gives an unthrottled instability ($\sigma = +2.65\text{ to }+3.97\text{ s}^{-1}$) that is damped once $K_{\mathrm{in}} \ge 10$. For $K_{\mathrm{in}} \ge 25$, the constant-exit-pressure spectrum sits on a flat floor at **$-2.03\text{ s}^{-1} \approx -1 / \tau_{\mathrm{res}}$** ($\tau_{\mathrm{res}} = 0.496\text{ s}$), which is the **advective transport washout mode** of perturbations sweeping out of the channel.
3. **Hypothesis status of the lumped choked-nozzle instability:** In the third column, a zero-dimensional uniform-pressure compressible chamber behind a choked flashing nozzle exhibits positive void-collapse pressure feedback ($\partial r / \partial p_{\mathrm{ch}} = +102.7\text{ pcm/bar}$, so a $\sim 1\text{ bar}$ chamber pressure rise adds reactivity exceeding the entire flow-washed delayed margin $\beta_{\mathrm{eff,flow}} = 97.0\text{ pcm}$) coupled to vapor-quality nozzle blockage ($\partial G_{\mathrm{noz}} / \partial h_N < 0$), producing $+43\text{ s}^{-1}$ at $14\text{--}18\text{ Hz}$. Because this rests on a single lumped chamber pressure with no acoustic transit delay and uses `kraus_table_ii()` constants on the dead $3\text{ m}$ bare core, it should be read as a **mechanistic coupling hypothesis**, not a settled prediction; stability must be re-evaluated with regenerated constants on a closing reflected configuration.
