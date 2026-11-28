# Recovery of the Cambridge 2024 Numbers and Re-evaluation of Zubrin's Buckling

## 1. Primary sources checked

| Source | Status | What was checked |
|---|---|---|
| R. Zubrin, *Nuclear Salt Water Rockets: High Thrust at 10,000 sec Isp*, AIAA 90-2371 (1990) | Read in full | Complete conference text, equations (1)-(12), sample configuration, and Table 1 |
| R. Zubrin, *Nuclear Salt Water Rockets: High Thrust at 10,000 sec Isp*, JBIS 44, 371-376 (1991) | Read in full | Complete journal PDF and OCR text, Figures 1-4, equations (1)-(12), sample configuration |
| M. Kraus, N. Read, E. Shwageraus, *Studies on the Nuclear Salt Water Rocket Concept by Means of One-Dimensional Neutronic Modelling with Thermal Hydraulic Coupling*, ANS NETS 2024, pp. 351-358, doi `10.13182/NETS24-43974` | Full text, equations, and tables recovered; figures not seen | All 181 Unicode Private Use Area (Cambria Math) codepoints in the archived ResearchGate HTML text decoded deterministically with zero unmapped glyphs; original typeset PDF and bitmap Figures 1-5 remain behind the ANS proceedings paywall |
| B. R. Wienke, *Transport Equations in Moving Material Part I: Neutrons and Photons*, Prog. Nucl. Energy 46(1), 13-55 (2005), doi `10.1016/j.pnucene.2004.09.016` | Read in full | Moving-material Boltzmann equation, Legendre expansion of relative speed $q = |\mathbf{v} - \mathbf{u}|$, and $P_1$/diffusion reduction |
| S. Le Martelot, R. Saurel, O. Le Métayer, *Steady one-dimensional nozzle flow solutions of liquid-gas mixtures*, J. Fluid Mech. 737, 146-175 (2013), doi `10.1017/jfm.2013.550` | Read in full | Homogeneous equilibrium model (Section 5), flashing mixture sound speed Eq. (5.9), and throat/outlet root-finding procedure |
| M. Tiberga et al., *Results from a multi-physics numerical benchmark for codes dedicated to molten salt fast reactors*, Ann. Nucl. Energy 142, 107428 (2020), doi `10.1016/j.anucene.2020.107428` | Read in full | Stepwise verification benchmark specification, six-group constants, and reference tables across four coupled codes |
| N. Dunkle, C. E. Moss, H. Reisinger, O. Chvala, ANS Trans. 127(1), 32-35 (2022), doi `10.13182/T130-39896` | Not obtained | Paywalled at ANS; not held in open repositories |

Comparing AIAA 90-2371 (1990) against JBIS 44 (1991) confirms that the reactor physics model, equations (1)-(12), and the 20%-enriched $\mathrm{UBr}_4/\mathrm{H}_2\mathrm{O}$ sample configuration ($r_0 = 3.075\text{ cm}$, $L = 65\text{ cm}$, $u = 66\text{ m/s}$, $B^2 = 0.6136\text{ cm}^{-2}$, $D = 0.2433\text{ cm}$) are identical between the two versions; the only numerical change in the journal text is the speculative interstellar example in Section 7, which switches from 90% $^{235}\mathrm{U}$ in 1990 to 90% $^{233}\mathrm{U}$ in 1991 at the same assumed yield and specific impulse.

---

## 2. Complete recovered values from Kraus, Read, and Shwageraus (2024)

In `sources/00-survey-2026-11-27.md`, all inline equations, row labels of Table II, $k_{\mathrm{eff}}$ values, and selected core dimensions in the archived ResearchGate HTML extract appeared blank because Microsoft Word's Cambria Math font mapped math glyphs into Unicode Private Use Area blocks (`U+E603` to `U+F3E8` and `U+F01D7` to `U+F01E8`), where upright/italic Latin alphabets and digits sit at fixed affine offsets (`0..9` at `U+E972..U+E97B`, superscript digits at `U+F134..U+F13D`, upright uppercase at `U+E604 + (c - 'A')`, upright lowercase at `U+E683 + (c - 'a')`, italic uppercase at `U+ED23 + (c - 'A')`, italic lowercase at `U+ED3D + (c - 'a')`). Decoding all 181 non-ASCII codepoints recovers every equation and table without ambiguity.

### 2.1 Recovered Table II: Serpent one-group nuclear data for $\mathrm{H}_2\mathrm{O}(98\%)-\mathrm{UBr}_4(2\%)$ at 20% $^{235}\mathrm{U}$

| Quantity | Symbol and unit in Table II | Value |
|---|---|---|
| Macroscopic absorption cross section | $\Sigma_a\ [\mathrm{cm}^{-1}]$ | $2.2534 \times 10^{-2}$ |
| Macroscopic fission cross section | $\Sigma_f\ [\mathrm{cm}^{-1}]$ | $1.0615 \times 10^{-2}$ |
| Diffusion coefficient | $D\ [\mathrm{cm}]$ | $1.3386$ |
| Neutrons per fission | $\nu\ [-]$ | $2.44$ |
| Energy per fission | $E_{\mathrm{fiss}}\ [\mathrm{MeV}]$ | $202.28$ |
| One-group neutron speed | $v\ [\mathrm{cm\,s}^{-1}]$ | $7.0113 \times 10^{5}$ |
| Doppler absorption coefficient | $\Delta\Sigma_a\ [\mathrm{cm}^{-1}]$ | $-3.7021 \times 10^{-3}$ |
| Doppler fission coefficient | $\Delta\Sigma_f\ [\mathrm{cm}^{-1}]$ | $-1.9475 \times 10^{-3}$ |
| Doppler transport coefficient | $\Delta\Sigma_{\mathrm{tr}}\ [\mathrm{cm}^{-1}]$ | $3.1680 \times 10^{-2}$ |

Temperature and density feedback are applied in Eq. (17) of Kraus et al. as

$$\Sigma_R(\rho, T) = \left[\Sigma_R(\rho_{\mathrm{ref}}, T_{\mathrm{ref}}) + \Delta\Sigma_R \ln\!\left(\frac{T}{T_{\mathrm{ref}}}\right)\right] \frac{\rho}{\rho_{\mathrm{ref}}},$$

with $D = \frac{1}{3\Sigma_{\mathrm{tr}}}$ stated in the text above Table II so that $\Sigma_{\mathrm{tr}}$ can be updated via Eq. (17).

### 2.2 Recovered governing equations and radial-leakage prescription

Steady 1D moving-fuel diffusion (Eq. 2 of Kraus et al., simplified from Wienke 2005):

$$\frac{u}{q}\frac{d\phi}{dx} - \frac{d}{dx}\!\left[D\left(\frac{d\phi}{dx} - \frac{\phi}{q}\frac{du}{dx}\right)\right] + \Sigma_{a,\mathrm{corr}}\,\phi = \frac{\nu\Sigma_f}{k_{\mathrm{eff}}}\,\phi,$$

where the zeroth-order Legendre moment of relative neutron speed $q = |\mathbf{v} - \mathbf{u}|$ (Eqs. 3-4, matching Wienke 2005 p. 19) is

$$q = \begin{cases} v + \dfrac{u^2}{3v}, & v > u, \\[6pt] u + \dfrac{v^2}{3u}, & v < u. \end{cases}$$

Note a minor typographical slip in Eq. (4) of Kraus et al., which prints $q = v + \frac{v^2}{3u}$ instead of Wienke's $q = u + \frac{v^2}{3u}$ for $v < u$; because $v = 7011.3\text{ m/s}$ exceeds every fluid velocity tested in their paper ($u \le 3300\text{ m/s}$), only Eq. (3) ($v > u$) is ever evaluated.

Radial leakage is added as pseudo-absorption (Eqs. 11-13 of Kraus et al.):

$$\Sigma_{a,\mathrm{corr}} = (1 + \alpha)\Sigma_a, \qquad \alpha = \frac{D}{\Sigma_a}\left(\frac{2.405}{R_e}\right)^2, \qquad R_e = R + \frac{2}{3}\frac{1}{\Sigma_t}.$$

In the de Laval nozzle (Section III.C.3, Eq. 22), the homogeneous-equilibrium mixture sound speed matches Eq. (5.9) of Le Martelot, Saurel, and Le Métayer (2013):

$$\left(\frac{1}{\rho c}\right)^2 = x_{\mathrm{st}}\left(\frac{1}{\rho_V c_V}\right)^2 + (1 - x_{\mathrm{st}})\left(\frac{1}{\rho_L c_L}\right)^2 + T_{\mathrm{sat}}(p)\left[\frac{x_{\mathrm{st}}}{C_{p,V}}\left(\frac{\partial S_V}{\partial p}\right)^2 + \frac{1 - x_{\mathrm{st}}}{C_{p,L}}\left(\frac{\partial S_L}{\partial p}\right)^2\right].$$

### 2.3 All recovered $k_{\mathrm{eff}}$ values and selected design parameters

1. **Uncoupled 1D slab, $L = 2\text{ m}$, Marshak boundaries, no radial leakage (Section II.B):**
   - **Case 1 ($u = 66\text{ m/s}$):** $K^2 - B_m^2 = -0.002\text{ cm}^{-2}$, $k_{\mathrm{eff}} = 1.13$.
   - **Case 2 ($u = 3300\text{ m/s}$):** $K^2 - B_m^2 = +0.02\text{ cm}^{-2}$, $k_{\mathrm{eff}} = 0.44$.
2. **Zubrin 1991 configuration ($R = 3.075\text{ cm}$, $L = 65\text{ cm}$, $u_0 = 66\text{ m/s}$, $p_0 = 100\text{ bar}$, $T_0 = 293\text{ K}$; Section III.B):**
   - Purely neutronic 1D (no radial leakage, no thermal-hydraulic feedback): $k_{\mathrm{eff}} = 1.0261$.
   - Purely neutronic with radial leakage: $k_{\mathrm{eff}} = 0.0415$.
   - Coupled neutronics and thermal hydraulics at $P = 1\text{ MW}$: $k_{\mathrm{eff}} = 0.0417$ (slightly above $0.0415$ only if $\Delta\Sigma_a < 0$ or rounding; see Section 3.3 below).
3. **Parametric study ranges and reference core (Table IV, Section III.C):**
   - $p_0 \in [5, 100]\text{ bar}$ (ref $100\text{ bar}$), $L \in [1.5, 3]\text{ m}$ (ref $2\text{ m}$), $D_{\mathrm{core}}/L \in [0.5, 2]$ (ref $1$), $u_0 \in [0.1, 20]\text{ m/s}$ (ref $1\text{ m/s}$).
   - Definitions (Eqs. 18-19): $E_{\mathrm{dep}} = \int_0^L \frac{P'(x)}{\dot{m}}\,dx = \frac{P}{\dot{m}}$, and fission burnup fraction $\eta = \frac{\int \phi\Sigma_f\,dV}{\dot{N}_{\mathrm{U\text{-}235}}}$ (printed as $N_{\mathrm{U\text{-}235,tot}}$).
4. **Selected core for nozzle analysis (Section III.C.3, Tables V-VII):**
   - Chosen parameters: $p_0 = 100\text{ bar}$, $u_0 = 2\text{ m/s}$, $L = 3\text{ m}$, $D_{\mathrm{core}}/L = 1$ ($D_{\mathrm{core}} = 3\text{ m}$, $A_{\mathrm{core}} = \pi (1.5\text{ m})^2 = 7.069\text{ m}^2$, rounded to $7.1\text{ m}^2$ in Table V).
   - At 20% enrichment (Tables V-VI): plenum exit $u = 13.4\text{ m/s}$, $h = 1821.2\text{ kJ/kg}$, $T = 584.0\text{ K}$, $p = 99.8\text{ bar}$, $x_{\mathrm{st}} = 31.4\%$; throat $u = 322.2\text{ m/s}$, $h = 1769.4\text{ kJ/kg}$, $T = 536.0\text{ K}$, $p = 49.1\text{ bar}$, $A^* = 0.7\text{ m}^2$, $x_{\mathrm{st}} = 37.7\%$; nozzle exit ($A_{\mathrm{out}} = A_{\mathrm{core}}$) $u = 796.4\text{ m/s}$, $h = 1504.1\text{ kJ/kg}$, $T = 393.8\text{ K}$, $p = 2.0\text{ bar}$, $x_{\mathrm{st}} = 45.3\%$; $E_{\mathrm{dep}} = 1.67\text{ MJ/kg}$, $\eta = 0.0025\%$, $F_{\mathrm{thrust}} = 12.72\text{ MN}$, $I_{\mathrm{sp}} = 91.49\text{ s}$.
   - At 95% enrichment (Table VII): $E_{\mathrm{dep}} = 2.16\text{ MJ/kg}$, $\eta = 0.0032\%$, $F_{\mathrm{thrust}} = 15.6\text{ MN}$, $I_{\mathrm{sp}} = 112.2\text{ s}$, $x_{\mathrm{st,out}} = 62.78\%$.
5. **Single-phase steam inlet ($p_0 = 100\text{ bar}$, $T_0 = 623\text{ K}$, $u_0 = 1\text{ m/s}$, $P = 1\text{ MW}$; Section III.D):**
   - 20% enrichment, $L = D_{\mathrm{core}} = 2\text{ m}$: $k_{\mathrm{eff}} = 0.0597$.
   - 20% enrichment, $L = D_{\mathrm{core}} = 10\text{ m}$: $k_{\mathrm{eff}} = 0.5839$.
   - 95% enrichment, $L = D_{\mathrm{core}} = 2\text{ m}$: $k_{\mathrm{eff}} = 0.1033$.
   - 95% enrichment, $L = D_{\mathrm{core}} = 10\text{ m}$: $k_{\mathrm{eff}} = 0.9012$.

---

## 3. Re-evaluating the buckling check and a $D$ vs. $\Sigma_{\mathrm{tr}}$ inconsistency in Kraus et al.

### 3.1 Why Zubrin's $B^2 = 0.6136\text{ cm}^{-2}$ is unphysical

Zubrin (1991, Section 3-4) states that $D = 0.2433\text{ cm}$ and $B^2 = (\nu\Sigma_f - \Sigma_a)/D = 0.6136\text{ cm}^{-2}$ were computed "in the normal way using diffusion theory and thermal cross sections". Using $2200\text{ m/s}$ microscopic cross sections alone treats fission neutrons as if they were born directly at $0.0253\text{ eV}$ without having to slow down from $\sim 2\text{ MeV}$ through the epithermal resonance and fast-leakage range.

In reality:
1. Even in pure light water, the Fermi age from fission to thermal is $\tau \approx 27\text{ cm}^2$, whereas a thermal diffusion coefficient $D_{\mathrm{th}} \approx 0.24\text{ cm}$ divided by $\Sigma_{a,\mathrm{th}} \approx 0.15\text{ cm}^{-1}$ gives a thermal diffusion area $L_{\mathrm{th}}^2 = D_{\mathrm{th}}/\Sigma_{a,\mathrm{th}} \approx 1.6\text{ cm}^2$. Neglecting slowing-down area $\tau$ underestimates the migration area $M^2 = \tau + L_{\mathrm{th}}^2$ by roughly an order of magnitude, and simultaneously overestimates $k_\infty$ by omitting epithermal $^{238}\mathrm{U}$ and $^{79,81}\mathrm{Br}$ resonance capture.
2. In a $3.075\text{ cm}$ radius cylinder, the geometric radial buckling is $A^2 \approx (2.405/3.075)^2 = 0.6117\text{ cm}^{-2}$. For $M^2 \approx 30\text{ cm}^2$, the non-leakage probability $(1 + M^2 B_g^2)^{-1}$ is roughly $(1 + 30 \times 0.61)^{-1} \approx 0.052$, so $>94\%$ of fission neutrons leak radially while still fast/epithermal before reaching thermal energies.

### 3.2 Correction to the survey's back-of-envelope check

In `sources/00-survey-2026-11-27.md` (Section 1.1), the row labels of Table II were unreadable, so the third entry `1.3386` was assumed to be $\Sigma_{\mathrm{tr}}\ [\mathrm{cm}^{-1}]$, giving $D_{\mathrm{survey}} = \frac{1}{3 \times 1.3386} = 0.2490\text{ cm}$, $B_m^2 = 0.01352\text{ cm}^{-2}$ (45.4 times smaller than Zubrin's $0.6136\text{ cm}^{-2}$), bare critical cylinder radius $\sim 20\text{ cm}$, and $k_{\mathrm{eff}} \approx 0.15$ for Zubrin's column.

Decoding Table II shows that Row 3 is actually labeled **$D\ [\mathrm{cm}] = 1.3386$** (corresponding to $\Sigma_{\mathrm{tr}} = \frac{1}{3D} = 0.2490\text{ cm}^{-1}$). Using the constants printed in Table II ($\Sigma_a = 2.2534 \times 10^{-2}\text{ cm}^{-1}$, $\Sigma_f = 1.0615 \times 10^{-2}\text{ cm}^{-1}$, $\nu = 2.44$, $D = 1.3386\text{ cm}$):

$$k_\infty = \frac{\nu\Sigma_f}{\Sigma_a} = \frac{0.0259006}{0.022534} = 1.14940,$$

$$M^2 = \frac{D}{\Sigma_a} = 59.404\text{ cm}^2, \qquad B_m^2 = \frac{\nu\Sigma_f - \Sigma_a}{D} = 0.0025148\text{ cm}^{-2}.$$

Under Kraus et al.'s Table II constants:
- Material buckling $B_m^2$ is **244 times smaller** than Zubrin's $0.6136\text{ cm}^{-2}$ (not 45 times).
- A bare infinite cylinder requires $R_e = 2.405 / \sqrt{0.002515} = 47.96\text{ cm}$ (diameter $\approx 96\text{ cm}$, which is why Kraus et al.'s $L = 2\text{ m}$, $D_{\mathrm{core}}/L = 0.5 \implies D_{\mathrm{core}} = 1.0\text{ m}$ case in Section III.C.2 barely reaches criticality at near-zero power without boiling).

### 3.3 Internal audit of Kraus et al.'s $1.3386$ value across Equations (2), (6), and (13)

Solving Kraus et al.'s 1D linear finite-element diffusion eigenvalue problem (100 uniform elements, Marshak zero-incoming-current boundary conditions at $x = 0$ and $x = L$) directly tests which value of $D$ and $R_e$ their code actually used:

| Test case in Kraus et al. | Kraus et al. reported | 100-element FEM with $D = 1.3386\text{ cm}$ | 100-element FEM with $D = 0.2490\text{ cm}$ |
|---|---|---|---|
| Section II.B Case 1 ($L = 200\text{ cm}$, $u = 66\text{ m/s}$), $K^2 - B_m^2\ [\mathrm{cm}^{-2}]$ | $-0.002$ | $-0.00250$ | $-0.01351$ |
| Section II.B Case 1 ($L = 200\text{ cm}$, $u = 66\text{ m/s}$), $k_{\mathrm{eff}}$ | $1.13$ | $1.1328$ | $1.1418$ |
| Section II.B Case 2 ($L = 200\text{ cm}$, $u = 3300\text{ m/s}$), $K^2 - B_m^2\ [\mathrm{cm}^{-2}]$ | $0.02$ | $+0.02429$ | $+0.7610$ |
| Section II.B Case 2 ($L = 200\text{ cm}$, $u = 3300\text{ m/s}$), $k_{\mathrm{eff}}$ | $0.44$ | $0.4387$ | $0.0688$ |
| Section III.B Zubrin 1D slab ($L = 65\text{ cm}$, $u = 66\text{ m/s}$, no radial leakage), $k_{\mathrm{eff}}$ | $1.0261$ | $1.0269$ | $1.1170$ |
| Section III.B Zubrin + radial leakage ($R = 3.075\text{ cm}$), with $R_e = R + 2D = 5.752\text{ cm}$ | $0.0415$ | $0.0999$ | $0.1904$ (with $R_e = 3.573\text{ cm}$) |
| Section III.B Zubrin + radial leakage ($R = 3.075\text{ cm}$), with $R_e = R + \frac{2}{3\times 1.3386} = 3.573\text{ cm}$ | $0.0415$ | $0.0410$ | $0.1904$ |

Two conclusions follow immediately from this audit:

1. **In Equations (2), (6), and (12), Kraus et al.'s code unambiguously used $D = 1.3386\text{ cm}$.** Only $D = 1.3386\text{ cm}$ reproduces $K^2 - B_m^2 = -0.002$ and $+0.02$, $k_{\mathrm{eff}} = 1.13$ and $0.44$, and the 1D $L = 65\text{ cm}$ eigenvalue $k_{\mathrm{eff}} = 1.0261$.
2. **However, there is a suspect factor-of-5 question in the nuclear data itself that must be settled by independent continuous-energy Monte Carlo:**
   - Notice that in Eq. (13), $R_e = R + \frac{2}{3\Sigma_t}$ produces $k_{\mathrm{eff}} \approx 0.041$ *only* if $\Sigma_t \approx 1.3386\text{ cm}^{-1}$ while simultaneously $D = 1.3386\text{ cm}$ is used in $\alpha = \frac{D}{\Sigma_a}(2.405/R_e)^2$! Physically, $D = \frac{1}{3\Sigma_{\mathrm{tr}}}$ cannot equal $1.3386\text{ cm}$ if $\Sigma_t \approx 1.34\text{ cm}^{-1}$ unless forward hydrogen scattering reduces $\Sigma_{\mathrm{tr}}$ more than fivefold below $\Sigma_t$ (in pure $\mathrm{H}_2\mathrm{O}$, $\bar{\mu}_0 \approx 2/3$ on free $\mathrm{H}$, giving $\Sigma_{\mathrm{tr}} / \Sigma_s \approx 1/3$ in the epithermal range, not $1/5.4$ across the thermalized spectrum).
   - Conversely, if Serpent's infinite-medium output had $\Sigma_{\mathrm{tr}} = 1.3386\text{ cm}^{-1}$ (so physical $D = 0.2490\text{ cm}$ and $M^2 = 11.05\text{ cm}^2$, or an intermediate fast+thermal value $D \approx 0.7\text{--}1.0\text{ cm}$, $M^2 \approx 30\text{--}45\text{ cm}^2$) and `1.3386` was mistakenly entered as $D\ [\mathrm{cm}]$ in Table II, then Kraus et al.'s leakage would be overstated by up to $5.4\times$ in $M^2$.
   - Furthermore, diffusion theory with $R_e = R + 2D$ breaks down completely when cylinder radius $R = 3.075\text{ cm}$ is comparable to the fast transport mean free path $\lambda_{\mathrm{tr}}$, where linear extrapolation distance $d \approx 0.7104\,\lambda_{\mathrm{tr}}$ artificially inflates the effective radius from $3.075\text{ cm}$ to nearly $6\text{ cm}$.

Running continuous-energy Monte Carlo (`OpenMC` with ENDF/B-VIII.0 cross sections and $S(\alpha,\beta)$ bound-water thermal scattering) on both the infinite homogeneous $\mathrm{H}_2\mathrm{O}(98\%)-\mathrm{UBr}_4(2\%)$ mixture and the exact 3D finite cylinder ($R = 3.075\text{ cm}$, $L = 65\text{ cm}$) will settle both the physical one-group constants ($k_\infty$, $\Sigma_a$, $\Sigma_f$, $\Sigma_{\mathrm{tr}}$, $D$, $M^2$) and the true transport $k_{\mathrm{eff}}$ directly.
