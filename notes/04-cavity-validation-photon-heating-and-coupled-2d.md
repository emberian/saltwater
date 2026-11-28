# Gas-Core Cavity Validation, Coupled Neutron-Photon Reflector Heating, and 2D (r, z) Subcritical/Supercritical Flow

This note completes the coupled transport and cavity-reactor analyses:
1. Qualifying `OpenMC 0.16.0` + `ENDF/B-VIII.0` directly against the 1969–1971 NRTS spherical gaseous-$\mathrm{UF}_6$ / $\mathrm{D}_2\mathrm{O}$ cavity critical experiments of Kunze, Lofthouse, Cooper, and Hyland (1972), then substituting $100\text{ bar}$ $\mathrm{UBr}_4$ and $\mathrm{UO}_2\mathrm{F}_2$ steam into the exact benchmark cavity (`transport2d/cavity_benchmark.py`);
2. Partitioning recoverable nuclear energy between flowing propellant and external solid/liquid moderators via continuous-energy coupled neutron-photon transport (`transport2d/photon_and_stability.py`);
3. Solving coupled 2D axisymmetric $(r, z)$ continuous-energy OpenMC transport and compressible `IAPWS-95` streamtube flow with 6-group delayed-neutron precursor advection across subcritical boiling ($100\text{ bar}$) and supercritical fluid expansion ($300\text{ bar}$) (`transport2d/coupled_rz.py`).

---

## 1. Primary gas-core cavity source read in full and OpenMC validation

| Primary source read in full | Experimental scope |
|---|---|
| J. F. Kunze, J. H. Lofthouse, C. G. Cooper, R. E. Hyland, *Benchmark Gas Core Critical Experiment*, Nucl. Sci. Eng. 47(1), 59–65 (1972), doi `10.13182/NSE72-A28420` | Concentric spherical gaseous $\mathrm{UF}_6$ ($93.2\%$ $^{235}\mathrm{U}$, $R_{\mathrm{core}} = 63.166\text{ cm}$ at $366\text{ K}$) surrounded by an Al-5052 core tank, void or $(\mathrm{CH})_n + (\mathrm{CH}_2)_n$ coolant mockup annulus ($90.840\text{ cm}$), optional $0.076\text{ cm}$ SS-321 wall liner, Al-5052 cavity wall ($91.555\text{ cm}$), and $96.585\text{ cm}$ of $\mathrm{D}_2\mathrm{O}$ moderator ($R_{\mathrm{out}} = 188.140\text{ cm}$ at $293\text{ K}$). |

All three physical assemblies were delayed critical ($k_{\mathrm{measured}} = 1.0000$); subtracting the experimentally measured reactivity worth of nonspherical support columns, flange bolts, and transfer-line penetrations ($-0.703\%\ \Delta k$, Table IV) yields a clean 1D spherical benchmark target of **$k_{\mathrm{eff}} = 1.00703$**.

### 1.1 Validation on Kunze et al. (1972) Configurations S1–S3

| Benchmark case | Cavity annulus / liner | Critical U mass | Core $N_{235}\ [\mathrm{atoms/cm^3}]$ | Target $k_{\mathrm{eff}}$ | OpenMC $k_{\mathrm{eff}}$ | Thermal fission share |
|---|---|---:|---:|---:|---:|---:|
| `S1_clean_void` | Al baffles only (no H, no SS) | $8.43\text{ kg}$ | $1.909 \times 10^{19}$ | $1.0070$ | $1.0221 \pm 0.0012$ | $96.7\%$ |
| `S2_hydrocarbon_annulus` | $1.13 \times 10^{21}\ \mathrm{H/cm^3}$ ($(\mathrm{CH})_n + (\mathrm{CH}_2)_n$) | $12.92\text{ kg}$ | $2.921 \times 10^{19}$ | $1.0070$ | $0.9854 \pm 0.0011$ | $95.3\%$ |
| `S3_hydrocarbon_plus_SS321` | `S2` + $0.076\text{ cm}$ ($62.2\text{ kg}$) SS-321 liner | $29.38\text{ kg}$ | $6.612 \times 10^{19}$ | $1.0070$ | $0.9752 \pm 0.0011$ | $90.7\%$ |

- On the clean gaseous $\mathrm{UF}_6$ benchmark (`S1`), OpenMC + `ENDF/B-VIII.0` (`c_D_in_D2O` + `c_O_in_D2O`) predicts $k_{\mathrm{eff}} = 1.0221 \pm 0.0012$ ($+1.5\%\ \Delta k$, corresponding to $\approx 0.5\text{ kg U}$ at the measured fuel worth of $2.96\%\ \Delta k/\mathrm{kg}$).
- On `S2` and `S3`, modeling all polymer hydrogen with pure polyethylene `c_H_in_CH2` shifts $k_{\mathrm{eff}}$ by $-2.2\%$ to $-3.2\%$—reproducing Kunze et al.'s Footnote 14 observation on polystyrene $(\mathrm{CH})_n$ vs. $(\mathrm{CH}_2)_n$ scattering kernels—while capturing the massive **$-15.3\%\ \Delta k$** stainless-steel liner penalty between `S2` ($12.92\text{ kg U}$) and `S3` ($29.38\text{ kg U}$) within $1.0\%\ \Delta k$.
- Crucially, Kunze et al.'s experiment proves directly that adding dilute hydrogen ($1.13 \times 10^{21}\ \mathrm{H/cm^3}$, equivalent to pure steam at $\rho = 0.017\text{ g/cm}^3$) inside an externally moderated cavity **penalizes reactivity by $-11\%\ \Delta k$** by acting as a thermal-neutron scattering/absorption barrier between the $\mathrm{D}_2\mathrm{O}$ moderator and the core.

### 1.2 Controlled substitution of $100\text{ bar}$ NSWR steam into the Kunze S1 cavity

Replacing the gaseous $\mathrm{UF}_6$ core ($R = 63.166\text{ cm}$) inside the exact Kunze `S1` $96.6\text{ cm}$-$\mathrm{D}_2\mathrm{O}$ spherical cavity with $584\text{ K}$ ($100\text{ bar}$) steam + $2\text{ mol}\%$ uranium salt isolates enrichment and anion capture in a proven gas-core geometry:

| Vapor composition in Kunze S1 cavity ($584\text{ K}$) | $^{235}\mathrm{U}$ enrichment | Mixture $\rho\ [\mathrm{g/cm^3}]$ | OpenMC $k_{\mathrm{eff}}$ | Thermal fission share |
|---|---:|---:|---:|---:|
| $2\text{ mol}\%\ \mathrm{UBr}_4$ (total steam $\rho = 0.05545$) | $20.0\text{ wt}\%$ | $0.0555$ | $0.4416 \pm 0.0006$ | $97.9\%$ |
| $2\text{ mol}\%\ \mathrm{UBr}_4$ (full salt suspended in $100\text{ bar}$ steam) | $20.0\text{ wt}\%$ | $0.0903$ | $0.5501 \pm 0.0007$ | $97.4\%$ |
| $2\text{ mol}\%\ \mathrm{UO}_2\mathrm{F}_2$ (full salt suspended in $100\text{ bar}$ steam) | $20.0\text{ wt}\%$ | $0.0748$ | $0.6182 \pm 0.0008$ | $97.6\%$ |
| $2\text{ mol}\%\ \mathrm{UBr}_4$ (full salt suspended in $100\text{ bar}$ steam) | **$93.2\text{ wt}\%$** | $0.0903$ | **$1.0305 \pm 0.0011$** | $94.4\%$ |
| $2\text{ mol}\%\ \mathrm{UO}_2\mathrm{F}_2$ (full salt suspended in $100\text{ bar}$ steam) | **$93.2\text{ wt}\%$** | $0.0748$ | **$1.0933 \pm 0.0011$** | $94.4\%$ |

At $20\text{ wt}\%\ ^{235}\mathrm{U}$, even inside a $28\text{ m}^3$ heavy-water cavity moderator, $100\text{ bar}$ salt-bearing steam reaches only $k_{\mathrm{eff}} = 0.442\text{--}0.618$. **True vapor-phase criticality at $100\text{ bar}$ ($k_{\mathrm{eff}} = 1.0305$ for $\mathrm{UBr}_4$ and $1.0933$ for $\mathrm{UO}_2\mathrm{F}_2$) requires raising enrichment to HEU ($\sim 90\text{--}93\%\ ^{235}\mathrm{U}$) inside an external cavity moderator.**

---

## 2. Coupled neutron-photon transport and the moderator regenerative-cooling ceiling

Enabling coupled neutron-photon transport in OpenMC (`settings.photon_transport = True`, scoring `heating`, `kappa-fission`, and `fission` in core and reflector; `transport2d/photon_and_stability.py`) quantifies non-local prompt gamma and fast-neutron energy escape into external moderators:

| Cylinder $(R, L)$ | Core density $\rho\ [\mathrm{g/cm^3}]$ | Salt | Reflector ($30\text{ cm}$) | $k_{\mathrm{eff}}$ | Core `kappa-fission` $[\mathrm{MeV/fiss}]$ | Coupled $n\text{--}\gamma$ core heat $[\mathrm{MeV/fiss}]$ | Coupled $n\text{--}\gamma$ reflector heat $[\mathrm{MeV/fiss}]$ | Propellant share of deposited heat |
|---|---:|---|---|---:|---:|---:|---:|---:|
| $R=150\text{ cm}, L=300\text{ cm}$ | $1.460$ | $\mathrm{UBr}_4$ | Bare | $1.2120$ | $193.42$ | $200.26$ | $0.00$ | $100.0\%$ |
| $R=150\text{ cm}, L=300\text{ cm}$ | $0.200$ | $\mathrm{UBr}_4$ | $\mathrm{BeO}$ | $0.9919$ | $193.42$ | $191.95$ | $5.86$ | $97.0\%$ |
| $R=150\text{ cm}, L=300\text{ cm}$ | $0.055$ | $\mathrm{UBr}_4$ | $\mathrm{BeO}$ | $0.4863$ | $193.42$ | $183.29$ | $9.63$ | $95.0\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $1.460$ | $\mathrm{UBr}_4$ | $\mathrm{BeO}$ | $1.1554$ | $193.42$ | $196.02$ | $3.97$ | $98.0\%$ |
| $R=35\text{ cm}, L=150\text{ cm}$ | $0.055$ | $\mathrm{UBr}_4$ | $\mathrm{BeO}$ | $0.2352$ | $193.42$ | $178.81$ | **$14.02$** | **$92.7\%$** |
| $R=35\text{ cm}, L=150\text{ cm}$ | $0.075$ | $\mathrm{UO}_2\mathrm{F}_2$ | $\mathrm{BeO}$ | $0.4274$ | $193.41$ | $178.93$ | **$13.82$** | **$92.8\%$** |
| $R=35\text{ cm}, L=150\text{ cm}$ | $0.075$ | $\mathrm{UO}_2\mathrm{F}_2$ | $\mathrm{D}_2\mathrm{O}$ | $0.3661$ | $193.41$ | $178.57$ | $10.70$ | $94.3\%$ |

1. **Radiative capture Q-value vs. `kappa-fission`:** In dense liquid ($R = 150\text{ cm}$), coupled neutron-photon heating deposits $200.26\text{ MeV/fission}$ ($+6.84\text{ MeV}$ above `ENDF/B-VIII.0`'s $193.42\text{ MeV}$ `kappa-fission`) due to $(n, \gamma)$ radiative capture binding energy in $\mathrm{Br}$, $^{238}\mathrm{U}$, and $\mathrm{H}$.
2. **Hard regenerative-cooling ceiling for externally moderated cavities:** Because fission fragments ($169\text{ MeV}$) stop within $< 1\text{ mm}$ of $100\text{ bar}$ steam while prompt fission/capture gammas have $\sim 3\text{ m}$ mean free paths in low-density steam, **$13.8\text{--}14.0\text{ MeV/fission}$ ($7.2\%$ of total deposited heat)** streams into the external $30\text{ cm}$ $\mathrm{BeO}$ moderator in a compact $R = 35\text{ cm}$ vapor cavity ($5.0\%$ in a $3\text{ m}$-diameter cavity).
   - At $E_{\mathrm{dep}} \approx 2.2\text{--}2.8\text{ MJ/kg}$, $7.2\%$ moderator heating deposits only $0.16\text{--}0.20\text{ MJ/kg}$ into the incoming cold liquid propellant ($\Delta T_{\mathrm{regen}} \approx 38\text{--}48\text{ K}$), easily cooled regeneratively without boiling inside the moderator.
   - However, even in a $93\%$-enriched HEU vapor cavity where criticality is sustained in dry steam, **single-loop regenerative cooling by the incoming $100\text{ bar}$ propellant boils inside the solid moderator once $f_{\gamma,\mathrm{ref}}\,E_{\mathrm{dep}} \ge \Delta h_{\mathrm{sub}}(100\text{ bar}) = 1.315\text{ MJ/kg}$—imposing a hard gamma-heating ceiling near $E_{\mathrm{dep,max}}^{\mathrm{regen}} \approx 18\text{ MJ/kg}$ ($I_{\mathrm{sp}} \lesssim 600\text{ s}$)** unless a separate radiator or moderator coolant loop rejects tens of megawatts to gigawatts of gamma heat.

---

## 3. Self-consistent coupled 2D $(r, z)$ transport and compressible flow (`100 bar` vs. `300 bar`)

`transport2d/coupled_rz.py` couples 2D axisymmetric $(r, z)$ OpenMC (`5` equal-area radial rings $\times\ 25$ axial cells = $125$ material zones) to compressible `IAPWS-95` streamtube hydraulics and 6-group delayed-neutron precursor advection, searching for stationary flow criticality $k_{\mathrm{flow}}(P^*) = k_{\mathrm{static}}(1 - \beta_{\mathrm{static}} + \beta_{\mathrm{retained,imp}}) = 1.000$ ($u_0 = 2.0\text{ m/s}$, $T_0 = 293.6\text{ K}$, $20\text{ wt}\%\ ^{235}\mathrm{U}$):

| Case | Core $(R, L)$ & reflector | Salt & $p_0$ | Power $P^*\ [\mathrm{GW}]$ | $k_{\mathrm{static}}$ | $\beta_{\mathrm{ret,imp}}\ [\mathrm{pcm}]$ | $k_{\mathrm{flow}}$ | $E_{\mathrm{dep}}\ [\mathrm{MJ/kg}]$ | Post-boil / post-$T_{pc}$ heat share | Mean exit $T\ [\mathrm{K}]$ & $\rho\ [\mathrm{kg/m^3}]$ | Vacuum $I_{\mathrm{sp}}$ ($2\text{ bar}$ / $0.1\text{ bar}$) |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| `1` | $150 \times 300\text{ cm}$, bare | $\mathrm{UBr}_4$ ($\rho_0=1.00$), $100\text{ bar}$ | $31.64$ | $1.0042 \pm 0.0012$ | $31.1$ | $0.9979$ | $2.233$ | $23.6\%$ | $583.9\text{ K}$, $130.0$ | $111.5\text{ s}$ / $133.3\text{ s}$ |
| `2` | $150 \times 300\text{ cm}$, bare | $\mathrm{UBr}_4$ ($\rho_0=1.46$), $100\text{ bar}$ | $31.88$ | $1.0080 \pm 0.0012$ | $21.0$ | $1.0016$ | **$1.545$** | $24.0\%$ | $583.6\text{ K}$, $101.0$ | **$95.8\text{ s}$** / $113.8\text{ s}$ |
| `3` | $35 \times 150\text{ cm}$, $30\text{ cm}\ \mathrm{BeO}$ + slip | $\mathrm{UBr}_4$ ($\rho_0=1.46$), $100\text{ bar}$ | $1.60$ | $1.0060 \pm 0.0012$ | $23.4$ | $0.9996$ | $1.424$ | $31.8\%$ | $583.8\text{ K}$, $199.2$ | $90.7\text{ s}$ / $108.2\text{ s}$ |
| `4` | $35 \times 150\text{ cm}$, $30\text{ cm}\ \mathrm{BeO}$ + slip | $\mathrm{UO}_2\mathrm{F}_2$ ($\rho_0=1.30$), $100\text{ bar}$ | $2.21$ | $1.0084 \pm 0.0011$ | $11.3$ | $1.0019$ | **$2.216$** | $37.6\%$ | **$657.6\text{ K}$**, $50.8$ | $118.3\text{ s}$ / $138.6\text{ s}$ |
| `5` | $35 \times 150\text{ cm}$, $30\text{ cm}\ \mathrm{BeO}$ | $\mathrm{UO}_2\mathrm{F}_2$ ($\rho_0=1.31$), **$300\text{ bar}$** | $2.86$ | $1.0045 \pm 0.0011$ | $10.8$ | $0.9981$ | **$2.838$** | $32.2\%$ | **$1{,}018.9\text{ K}$**, $88.7$ | **$155.3\text{ s}$** / **$172.9\text{ s}$** |

*(Methodological caveats on these initial cold-fed ($T_0 = 293.6\text{ K}$, $2\text{ mol}\%$) runs:
1. All five cases above are pinned to cold feed $T_0 = 293.6\text{ K}$ and $2\text{ mol}\%$ salt, and Cases `2`–`3` use the unmeasured apparent-molar-volume density estimate $\rho_0 \approx 1.46\text{ g/cm}^3$ for $\mathrm{UBr}_4$ (whereas Cases `4`–`5` use the measured Johnson & Kraus 1953 density $\rho_0 = 1.30\text{ g/cm}^3$ for $\mathrm{UO}_2\mathrm{F}_2$).
2. In the Wave-1 run that generated `coupled_rz_results.json`, `_single_phase_solution_density_kg_m3` scaled single-phase density by `scale0` ($1.294$ for $\mathrm{UO}_2\mathrm{F}_2$, $1.456$ for $\mathrm{UBr}_4$) instead of relaxing to `rho_water / (1 - w_s0)` ($1.349$ for $\mathrm{UO}_2\mathrm{F}_2$, $1.629$ for $\mathrm{UBr}_4$) in dry superheated steam and low-density supercritical fluid (`Case 4` post-dryout cells and `Case 5` expanded cells, a $\sim 4.1\%$ fissile-density underestimate in dry $\mathrm{UO}_2\mathrm{F}_2$ vapor). That function has now been fixed in `transport2d/coupled_rz.py` to enforce exact partial-specific-volume conservation across single-phase expansion.
3. Because boiling causes a $13\times$ density jump across the boiling boundary cell on a 25-slice grid, Monte Carlo tally noise shifts the transition cell between Picard steps (`picard_max_rel_drho = 0.37–0.78`), while integral $k_{\mathrm{flow}}$ and $E_{\mathrm{dep}}$ stabilize within $\pm 0.002$ on the dedicated fixed-field verification pass. Independent 1D axial streamtubes also omit radial crossflow $\partial p/\partial r$ and approximate high-pressure brine by scaled `IAPWS-95`, where real salts above $300\text{ bar}$ demix into low-density vapor + dense fissile brine.)*

### 3.1 Synthesis of initial cold-fed coupled 2D findings

1. **Estimated concentrated $\mathrm{UBr}_4$ density lowers cold-fed bare-core $E_{\mathrm{dep}}$ (`Case 1` vs. `Case 2`):**
   Using continuous-energy cross sections at pure-water density (`Case 1`) raises $E_{\mathrm{dep}}$ from Cambridge's $1.70\text{ MJ/kg}$ to $2.23\text{ MJ/kg}$ ($k_\infty = 1.2256$ vs. Table II's $1.1494$), while using the $\sim 1.46\text{ g/cm}^3$ $\mathrm{UBr}_4$ density estimate and heat-capacity dilution (`Case 2`) **reduces $E_{\mathrm{dep}}$ back down to $1.545\text{ MJ/kg}$** ($I_{\mathrm{sp}} = 95.8\text{ s}$ at $2\text{ bar}$), with $76.0\%$ of fission heating confined to the cold-fed subcooled liquid plug.
2. **Why frozen-field post-boiling shares ($52\text{--}66\%$) collapse back to $32\text{--}38\%$ under coupled feedback (`Case 3` & `Case 4`):**
   In `notes/03`, freezing the 1D density profile and adding a $30\text{ cm}$ $\mathrm{BeO}$ reflector + Zivi slip gave $65.5\%$ post-boiling power. When the thermal-hydraulic loop is closed (`Case 3`), that extra downstream heating boils fluid earlier, shifting the boiling front upstream until the core re-equilibrates at $E_{\mathrm{dep}} = 1.42\text{ MJ/kg}$ ($31.8\%$ post-boiling share), achieving the same $\sim 91\text{ s}$ $I_{\mathrm{sp}}$ in a **$19\times$ smaller core cross-section** ($1.6\text{ GW}$ vs. $31.9\text{ GW}$). Replacing $\mathrm{UBr}_4$ with low-capture $\mathrm{UO}_2\mathrm{F}_2$ (`Case 4`, zero-power $k_{\mathrm{flow}} = 1.456$) pushes the exit past complete dryout into **$657.6\text{ K}$ superheated steam** ($E_{\mathrm{dep}} = 2.22\text{ MJ/kg}$, $37.6\%$ post-boiling share), yet attempting $3.97\text{ MJ/kg}$ ($1{,}540\text{ K}$) boils away the upstream liquid driver and collapses $k_{\mathrm{flow}}$ to **$0.270$**.
3. **Supercritical $300\text{ bar}$ operation (`Case 5`) reaches $1{,}019\text{ K}$ ($I_{\mathrm{sp}} \approx 155\text{--}173\text{ s}$), then self-quenches by continuous expansion:**
   Operating above water's critical pressure ($p_0 = 300\text{ bar}$) eliminates first-order boiling and raises the pseudocritical enthalpy knee, allowing the compact $\mathrm{BeO}$-moderated $\mathrm{UO}_2\mathrm{F}_2$ core to reach **$E_{\mathrm{dep}} = 2.84\text{ MJ/kg}$** and **$T_{\mathrm{exit}} = 1{,}019\text{ K}$** ($\rho_{\mathrm{exit}} = 88.7\text{ kg/m}^3$, vacuum $I_{\mathrm{sp}} = 155.3\text{ s}$ at $2\text{ bar}$ or $172.9\text{ s}$ in a $0.1\text{ bar}$ bell—nearly double Cambridge's $91.5\text{ s}$, though still below chemical propulsion and subject to hydrothermal brine phase separation above $300\ ^\circ\mathrm{C}$). Pushing power to $3.89\text{ MJ/kg}$ ($1{,}528\text{ K}$, $\rho_{\mathrm{exit}} = 54.8\text{ kg/m}^3$) drives $k_{\mathrm{flow}}$ down to **$0.623$**.
4. **Delayed-neutron precursor washout reduces $\beta_{\mathrm{eff,flow}}$ to $11\text{--}31\text{ pcm}$:**
   Across all five coupled 2D cases, precursor washout plus low downstream fission importance cuts effective delayed-neutron retention from $\beta_{\mathrm{static}} = 655\text{ pcm}$ down to **$10.8\text{--}31.1\text{ pcm}$** ($95\text{--}98\%$ loss of delayed-neutron margin).
