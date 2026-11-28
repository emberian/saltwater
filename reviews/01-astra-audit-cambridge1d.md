# Independent audit of Kraus, Read & Shwageraus (2024) and cambridge1d

**Table V's throat agrees with frozen Wood acoustics.** At the printed 49.1 bar and 37.7% steam by mass, the Wood terms give **322.19 m/s**. Including the entropy-derivative terms printed in Eq. (22) gives **261.70 m/s** at that same state. Starting independently from the nozzle entry, the full equilibrium calculation places the sonic throat at **64.45 bar and 249.49 m/s**. The difference is much larger than table rounding.

**Two other discrepancies survive independent arithmetic.** The flow-based yield implemented in Python gives **0.00006160%** at Table VI's specific energy deposition, about 41 times smaller than the printed **0.0025%**. The paper's Eq. (19) has a different numerator and an unresolved volume normalization. Also, the reported plenum inlet and nozzle entry require **1.729 MJ/kg** of heat under Eqs. (14)–(16). Table VI gives **1.67 MJ/kg**.

This review includes a source transcription of the reported multiplication factors, a dimensional and discretization review, and independent pure-water calculations. Numerical validation of a fissile-flow critical operating geometry and calibration of a composition-specific neutron data set are outside its scope. The computed comparisons below concern thermodynamics and mathematical identities. The 2024 paper itself distinguishes its steady critical calculation from Zubrin's proposed prompt-supercritical process. A steady eigenvalue does not establish the time-dependent behavior of that process.

## 1. Reading the archived equations

The NETS text contains its own decoding key. The decimal digits occupy U+E972 through U+E97B. U+E7E4 is a point, U+E7E1 a comma, U+F34C equality, U+F345 addition, U+F346 subtraction, and U+F347 plus-or-minus. The smaller digits starting at U+F134 and still smaller forms starting at U+F22C recur in limits and powers. For example, the sequence U+E972 E7E4 E972 E976 E973 E977 decodes to 0.0415. U+ED51 is $u$, U+ED4D is $q$, U+EDF6 is $\phi$, U+EDD1 is $\Sigma$, U+EDDB is $\eta$, and U+EBEC is an integral. Fraction bars and vertical placement were largely lost. The smaller glyphs, the surrounding prose and the units distinguish a denominator from a multiplier. Eq. (22) appears before (20)–(21) in reading order. Its repeated left-hand side in the archive belongs to a line continuation. [Kraus et al., archived text](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:5)

| NETS location | Values read from the paper, in printed order | What the driver covers |
|---|---|---|
| II.B, slab comparisons | $k_\mathrm{eff}=1.13,\ 0.44$ | Both numbers appear as expected values. The driver calculates a nodal peak and an eigenvalue. It does not calculate the analytic curves in Figs. 1–2. |
| III.B, historical example | $1.0261$ axial only, $0.0415$ with radial leakage, $0.0417$ with thermal coupling at the specified test power | All three expected values are transcribed correctly. The last two actually increase by 0.0002 in this sequence. The text's extrapolation to much higher power was never a computed result. |
| III.D, steam inlet | $0.0597,\ 0.5839$ for the first enrichment, $0.1033,\ 0.9012$ for the higher enrichment | Only the first pair appears. The paper expressly withholds the adjusted cross sections for the second pair. |
| III.C.3, selected example | The pressure, inlet speed, length and **diameter**-to-length ratio in line 54 of the driver agree with the four entries in the prose. The claimed boiling onset is region **19**. | The reference point in the preceding parameter study is a different case. The inlet temperature used in line 54 is carried forward from the prior setup. |

In the JSON schema, a value named `paper_keff` is a literal. A computed value is stored beside it without an accuracy assertion. [Kraus et al., II.B–III.D](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:6) · [reproduce.py](cambridge1d/reproduce.py:23)

**Eqs. (1)–(4).** Eq. (1) contains a time derivative divided by relative speed $q$, a material streaming term, a divergence containing the velocity-gradient correction, total removal, scattering and production, and a final relative-speed derivative proportional to the material velocity gradient. Eq. (2) is the steady, one-dimensional, one-group model. Dropping a speed derivative is a group-closure assumption. Steadiness alone only eliminates the time derivative. Wienke distinguishes the laboratory and material frames, defines the relative velocity as a vector difference, and develops an angular-moment closure. Several displayed equations are missing from the supplied Wienke text. Its discussion on pp. 19 and 30–32 survives. [Wienke, pp. 18–19, 29–32](paperbin/wienke2005-transport-equations-moving-material-part1-neutrons-photons.txt:197)

The angular average can be checked without a material model. For positive speed magnitudes $v,u$,

$$
\frac12\int_{-1}^{1}\sqrt{v^2+u^2-2vu\mu}\,d\mu
=\frac{(v+u)^3-|v-u|^3}{6vu}.
$$

Eq. (3) reads $v+u^2/(3v)$ for $v>u$. The Eq. (4) glyphs read $v+v^3/(3u^2)$ for $v<u$. The actual average in the latter case is $u+v^2/(3u)$, as implemented in Python. For $v=1,u=2$ in common speed units the printed expression gives $13/12$, whereas the integral gives $13/6$. At equality the common limit is $4v/3$. At $u=0$ the average is $v$. NumPy eagerly evaluates the unused division by $u$ in the second branch of the code's `where`. That can issue a warning or raise under strict floating-point settings even when the selected answer is finite. [Kraus et al., Eqs. (3)–(4)](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:5) · [model.py](cambridge1d/model.py:345)

**Eqs. (5)–(10).** The exponential ansatz $\phi=e^{\lambda x}$ is for constant coefficients and uniform velocity. The source-minus-loss term in the printed characteristic equation (6) omits the $1/k_\mathrm{eff}$ that multiplies production in Eq. (2). This is the unit-multiplication specialization. In (7) the roots have the form $K\pm\sqrt{K^2-B_m^2}$. Eqs. (8)–(10) give $C e^{Kx}\sin(Mx)$, $C e^{Kx}\sinh(Mx)$, and $Cx e^{Kx}$ after setting the inlet flux to zero. The archive explicitly prints absolute-value bars, with no radical, in its definition of $M$. Since $Mx$ must be dimensionless, the oscillation or growth rate is $\sqrt{|K^2-B_m^2|}$. For example, a characteristic discriminant of $-4$ in inverse-length-squared units gives a wavenumber of 2. A second zero at a finite outlet can occur for the sine branch. It forces the hyperbolic-sine branch to vanish identically. The paper acknowledges the different outlet conditions. Overlaying these curves on a two-ended Marshak solution is a shape comparison across different boundary problems. [Kraus et al., II.A–B](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:5)

## 2. What Table II determines

The nine rows are macroscopic absorption, macroscopic fission, diffusion coefficient, mean neutrons per fission, energy per fission, group speed, and three logarithmic-temperature coefficients for absorption, fission and **transport**. The diffusion row explicitly says $D$ **[cm]**, 1.3386. The cross sections and all three temperature coefficients have units cm$^{-1}$. The coefficients multiply $\ln(T/T_\mathrm{ref})$, so they are changes per unit log temperature. They are not fractional temperature coefficients. The table supplies neither a total cross section $\Sigma_t$ nor a temperature coefficient for it. [Kraus et al., Table II and Eq. (17)](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:5)

| Equations | Role of the quantity | Finding |
|---|---|---|
| (2), (6) | $D$ multiplies a flux gradient in (2) and occurs as a length in the characteristic roots in (6). In (2), total removal minus in-scattering reduces to absorption under the paper's one-group balance. | A transport coefficient and a collision total have distinct physical definitions. Their units alone distinguish both from $D$. |
| (11), (12) | $\Sigma_{a,\mathrm{corr}}=(1+\alpha)\Sigma_a$, with $\alpha=(D/\Sigma_a)(2.405/R_e)^2$. | The additive loss has units cm$^{-1}$. The factor $\alpha$ is dimensionless. |
| (13) | The extrapolation distance added to $R$ is $2/(3\Sigma_t)$. The subscript is a single $t$. | The code assigns the numerical value of the printed diffusion length to a separate inverse-length field for this expression. The paper does not supply that number as $\Sigma_t$. |
| (17) | At the reference state the log term vanishes and the density ratio is unity. The authors describe deriving $D=1/(3\Sigma_\mathrm{tr})$ after updating transport. | The printed length implies $\Sigma_{\mathrm{tr,ref}}=0.24902\ \mathrm{cm}^{-1}$ to five significant figures. It does not also determine $\Sigma_t$ or its slope. |

The code calls one constructor “exact” and another “corrected”. Both names claim more than the source establishes. The former invents the missing Eq. (13) input and reuses the transport slope for its temperature dependence. The latter reinterprets the units of the printed length and identifies the total with transport. In the usual one-group transport correction, the scattering first moment distinguishes total from transport. Equality would require an additional assumption about angular scattering. The tabulated fission cross section is smaller than absorption and the diffusion coefficient is positive. Those necessary checks pass. A physical validation for this particular mixture would also require the density, spectrum, scattering moments, group-collapse conventions and nuclear data used for the Serpent calculation. Composition percentages cannot establish those quantities, or prove a typographical swap. [model.py, material constructors and regional update](cambridge1d/model.py:129) · [Wienke, diffusion expansion](paperbin/wienke2005-transport-equations-moving-material-part1-neutrons-photons.txt:503)

There is a separate material assumption. Kraus specifies 2 mol% salt and uses a pure-water equation of state with uniform salt concentration even through boiling. The bookkeeping in `default_u235_per_kg` interprets enrichment as an atom fraction. With its molecular weights, the mixture is 28.7963 g per mole of constituent molecules and about 38.7% salt by mass. Applying pure-water properties to such a mixture is a substantial approximation. Zubrin's abstract says “2 atoms” per 100 water molecules, a ratio equivalent to 1.961 mol% among all constituents, while the body calls it 2% by number. For this review the 2024 paper's explicit molar convention governs. [Zubrin, abstract and §4](paperbin/zubrin1991-nuclear-salt-water-rockets-high-thrust-jbis.txt:1) · [Kraus et al., III.A](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:7)

## 3. Eq. (2) in the finite-element code

Let $F=D(\phi'-(\phi/q)u')$ denote the bracket under the derivative. For a test function $w$, integration by parts gives

$$
\int_0^L w(-F')\,dx=\int_0^L w'F\,dx-[wF]_0^L .
$$

The four entries in the element matrix put the minus sign for the velocity-gradient term on **test-function derivative times trial-function value**. The streaming term $(u/q)\phi'$ is left in its printed, nonconservative form with the derivative on the trial function. Two-point Gauss integration is exact for these products of linear basis functions with the code's elementwise constant coefficients. Replacing the streaming term by $((u/q)\phi)'$ would change the equation for variable $u/q$. [model.py, element assembly](cambridge1d/model.py:394)

**The two positive half-diagonals are conditional on the definition of current.** Put $J=-F$. Then the surface contribution is $w(L)J(L)-w(0)J(0)$. An outward current of $\phi/2$ gives $J(0)=-\phi(0)/2$ and $J(L)=+\phi(L)/2$, hence a positive term at each end. With $u'\ne0$ this Robin condition acts on the entire bracket. Imposing it on $-D\phi'$ alone would leave an extra surface contribution. Positive $u$ does not reverse the inlet normal or generate another boundary term in the stated integration. Material-frame incoming directions and directions crossing a fixed laboratory face need different half-range definitions when the medium moves. Kraus says “zero incoming neutron current” and supplies no moving-face angular boundary operator. The code's signs are internally consistent with its chosen current. Equivalence to the authors' implementation or to laboratory-frame vacuum remains unestablished. [model.py, boundary assembly](cambridge1d/model.py:431) · [Wienke, moving-frame convention](paperbin/wienke2005-transport-equations-moving-material-part1-neutrons-photons.txt:67)

Velocity reconstruction affects this distinction. Copying the two endpoint cell values onto the boundary faces and averaging neighboring values on interior faces gives half the true slope in each end element for a linear profile sampled at cell centers. The coupled caller actually supplies downstream-face velocities. The two constant-speed slab cases exercise neither issue. The matrix uses three diagonals, with CSC storage for the loss operator and CSR for production. Inner iteration checks the change in $k$ and the maximum **absolute** change of a unit-norm shape. Exhausting the iteration budget returns the last iterate. Subsequent clipping of negative entries can change the returned eigenvector after $k$ has been calculated. No residual or inner convergence flag accompanies that pair. [model.py, reconstruction and iteration](cambridge1d/model.py:374)

## 4. Eqs. (14)–(18), face locations and region 19

For steady constant-area flow let $G=\rho u$, $H=h+u^2/2$, and $\dot q'''$ be the volumetric heat source. In one consistent unit system the printed balances are

$$
(\rho u)'=0,\qquad G u'+p'=0,\qquad G h'=u p'+\dot q''' .
$$

They imply $p+Gu=\mathrm{constant}$ and $G H'=\dot q'''$. The pressure-work sign matters. Acceleration reduces static pressure even in frictionless flow. For a cell with uniform source, the exact face increment in $H$ is $\dot q'''_i\Delta x/G$. Eq. (18) prints $\int_0^L P/(\dot m L)\,dx=P/\dot m$ for total power $P$. Equivalently the specific deposition is the integrated local source divided by mass flow. [Kraus et al., Eqs. (14)–(18)](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:7)

| Code location | What the calculation actually stores or tests |
|---|---|
| model.py 464–535 | Computes $G$ and $p+Gu$ once. Accumulates the **full** cell heat before solving for $u,p,h$. The value named `q_mid` is unused. The arrays hold downstream-face states, and the last element is the physical outlet. The midpoint claim in the docstring is wrong. |
| model.py 538–601 | Gives all $N$ entries coordinates $(i+1/2)\Delta x$. The $N+1$ flux nodes and their $N$ element averages have the stated locations. The $N$ face values of $u,p,h,T,\rho,x_\mathrm{steam}$ are displaced upstream by half a cell when plotted, and downstream-face feedback represents the entire cell. In a uniform source the difference between face and midpoint enthalpy is exactly half a cell's heat increment in $H$. |
| model.py 603–645 | Relaxes $u,p,h,T,\rho$ separately but adopts unrelaxed quality. Intermediate states can violate the EOS and mass balance. The final heat field uses the refreshed coefficients with the preceding flux normalization. These effects matter particularly if the outer loop stops at its cap. A zero-power return also initializes quality to zero regardless of the inlet phase. |
| model.py 642–644 and reproduce.py 79–82, 105–116 | Reports the first one-based index satisfying $x_\mathrm{steam}>10^{-6}$ and $T<647.096$ K. Dry steam below the critical temperature can satisfy this test too. The flag does not establish a liquid-to-wet transition. The JSON exports the face and center quantities against one common coordinate array. |

Region 19 of 100 spans $0.18L$ to $0.19L$. Its center is $0.185L$. A positive quality on its downstream face can correspond to boiling beginning anywhere inside the interval, given a liquid upstream face. The paper supplies the region number and says it used finite volumes. It does not specify a sampling convention or a quality threshold. Line 80 of the driver stores the integer 19 as a comparison value. The publication does not establish the precise onset coordinate or the computed Python index. [Kraus et al., III.C.3](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:9) · [model.py, finite-volume update](cambridge1d/model.py:495)

**Pressure check.** IF97 gives $\rho_0=1002.7223\ \mathrm{kg/m^3}$ at 100 bar and 293 K. The published speed change from 2.0 to 13.4 m/s gives $G=2005.445\ \mathrm{kg/(m^2\,s)}$ and $\Delta p=-G(13.4-2.0)=-0.22862$ bar. The resulting **99.7714 bar** rounds to Table V's **99.8 bar**. This is an acceleration pressure drop. The code's low-pressure guard at 10,000 Pa and its 30-iteration limit can each raise a choking exception. Neither condition directly tests whether $u=c$. [model.py, pressure solve](cambridge1d/model.py:503) · [IAPWS-IF97 release](https://iapws.org/technical-guidance/release/IF97-Rev)

**Energy check.** The same cold inlet has $h_0=92.6632\ \mathrm{kJ/kg}$. The Table V nozzle entry has $h=1821.2\ \mathrm{kJ/kg}$. The required heat addition is $(1821.2-92.6632)+(13.4^2-2.0^2)/2000=1728.625\ \mathrm{kJ/kg}$. The difference from Table VI is **58.6 kJ/kg**, or **3.51%** of its reported deposition. Rounding the printed entries cannot close this balance. The IF97 reference enthalpy cancels in a difference if the same convention is used at both ends. Separately, Zubrin calls the historical 427 GW **jet power**. His quoted mass flow and exhaust speed give $\dot m u_e^2/2=426.9$ GW, whereas multiplying his quoted deposited energy per kilogram by mass flow gives 666.4 GW. Treating these two powers as interchangeable changes the comparison. [Kraus et al., Tables V–VI](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:10) · [Zubrin, §4](paperbin/zubrin1991-nuclear-salt-water-rockets-high-thrust-jbis.txt:192)

## 5. Eq. (19) and the meaning of 0.0025%

The numerator in the archive is a **line integral with $u$ in the denominator**. The prose explicitly defines the denominator as the *total number of U-235 atoms in the core*. With the paper's scalar flux convention, the literal expression reads

$$
\eta_\mathrm{printed}=
\frac{\displaystyle\int_0^L \frac{\Sigma_f(x)\phi(x)}{u(x)}\,dx}
     {N_{\mathrm{U\text{-}235,tot}}}.
$$

$\Sigma_f\phi$ counts fissions per volume per time. The measure $dx/u$ has units of time, leaving fissions per volume above the bar. Division by a total atom count leaves an inverse volume. No parcel volume, reference atom density, or equivalent normalization is specified. A core inventory and a number density are materially different denominators. The group fission source also counts all contributing fissions. Interpreting it as destruction of U-235 requires attributing the fissions to that isotope. [Kraus et al., Eq. (19) and following sentence](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:8)

| Python result | Definition | Units and comparison |
|---|---|---|
| flow percentage | $100(P/E_f)/(\dot m n_{235})$, where $n_{235}$ is feed atoms per kg | A dimensionless single-pass percentage with the isotope-attribution assumption above. At the paper's 1.67 MJ/kg, $E_f=3.24088\times10^{-11}$ J and $n_{235}=8.36516\times10^{22}$ atoms/kg give **0.00006160%**. |
| inventory percentage rate | $100(P/E_f)/\sum_i \rho_i n_{235}A\Delta x$ | **Percent per second.** The driver also computes $\tau=\sum_i\Delta x/u_i$. For a mass-conserving steady flow its inventory sum equals $\dot m n_{235}\tau$, using the same sample locations. Multiplying this rate by $\tau$ recovers the flow percentage. |
| paper comparison field | literal $0.0025$ in a field labeled percent | The stored number agrees with the printed characters. Neither computed quantity implements the printed integral. No comparison or assertion in the driver establishes agreement with Table VI. |

The factor of 40.6 is evaluated at the paper's deposition, independent of any inferred power or core size. Table VI's fraction is $2.5\times10^{-5}$ before converting to percent. A percent/fraction conversion by itself does not explain the discrepancy. The available text leaves the numerical convention used by the authors undetermined. [model.py, flow calculation](cambridge1d/model.py:634) · [reproduce.py, inventory calculation](cambridge1d/reproduce.py:60)

## 6. Nozzle, Eqs. (20)–(22) and Tables V–VI

For steam **mass** fraction $x$, let $Y_V=x,\ Y_L=1-x$, $v_j=1/\rho_j$, and $v=\sum_jY_jv_j$. The broken continuation in the archive can be read from Le Martelot et al. (5.9).

$$
\left(\frac{v}{c}\right)^2
=\sum_{j=L,V}Y_j\left(\frac{v_j}{c_j}\right)^2+
T_\mathrm{sat}\sum_{j=L,V}\frac{Y_j}{c_{p,j}}
\left(\frac{ds_j^\mathrm{sat}}{dp}\right)^2 .
$$

The derivatives follow each **saturation branch** as pressure changes. They are not derivatives at constant temperature. With $s$ and $c_p$ in J/(kg K) and $p$ in Pa, the two sums have the same units. The first sum is Wood's mechanically equilibrated, frozen result in mass-fraction variables. The positive second sum increases compressibility and lowers the sound speed. The Python `hem_landau` branch implements the complete expression, including the kJ-to-J and MPa-to-Pa conversions. The `wood_frozen` branch retains only the first sum. Both branches evolve quality along an equilibrium mixture isentrope. The latter choice changes the local acoustic criterion only. [Le Martelot et al., Eqs. (5.9)–(5.18)](paperbin/lemartelot-saurel-lemetayer2013-steady-1d-nozzle-flow-liquid-gas-mixtures.txt:1355) · [model.py, acoustic calculation](cambridge1d/model.py:770)

| Table V quantity | Nozzle entry | Throat | Exit |
|---|---:|---:|---:|
| $u$, m/s | 13.4 | 322.2 | 796.4 |
| $h$, kJ/kg | 1821.2 | 1769.4 | 1504.1 |
| $T$, K | 584.0 | 536.0 | 393.8 |
| $p$, bar | 99.8 | 49.1 | 2.0 |
| $A$, m² | 7.1 | 0.7 | 7.1 |
| $100x$, % | 31.4 | 37.7 | 45.3 |
| $h+u^2/2000$, kJ/kg, calculated | 1821.290 | 1821.306 | 1821.226 |

The stagnation enthalpies agree within 0.081 kJ/kg across all stations. This explains how the printed velocities follow from the enthalpy drops. It cannot identify the sonic pressure. For that, the inlet entropy fixes $x(p)=(s_\mathrm{in}-s_L)/(s_V-s_L)$, stagnation enthalpy fixes $u(p)=\sqrt{2(H_\mathrm{in}-h(p))}$ in SI units, and the throat requires $u(p)=c(p)$. [Kraus et al., Table V](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:10) · [Le Martelot et al., sonic state](paperbin/lemartelot-saurel-lemetayer2013-steady-1d-nozzle-flow-liquid-gas-mixtures.txt:1419)

**Independent property calculation.** I evaluated the published IF97 Gibbs equations for liquid and vapor and the saturation-temperature equation, using Tables 2, 10, 11 and 34. Checks against IF97's own reference states gave $h(3\,\mathrm{MPa},300\,\mathrm K)=115.33127$ kJ/kg for liquid, $c(0.0035\,\mathrm{MPa},300\,\mathrm K)=427.92017$ m/s for vapor, and $T_\mathrm{sat}(10\,\mathrm{MPa})=584.14949$ K. This calculation used the coefficient tables directly and did not import either project module. [IAPWS, official formulation and reference tables](https://iapws.org/public/documents/UWTF-/IF97-Rev.pdf)

At 49.1 bar, $T_\mathrm{sat}=535.9601$ K. The liquid and vapor specific volumes are respectively 0.00128341 and 0.0402099 m³/kg, their sound speeds are 1093.47 and 498.53 m/s, and their $c_p$ values are 5017.0 and 4399.7 J/(kg K). Centered pressure differences with relative step $10^{-4}$ give $ds_L/dp=+1.15836\times10^{-4}$ and $ds_V/dp=-9.00386\times10^{-5}$ J/(kg K Pa). At $x=0.377$ the mixture specific volume is 0.0159587 m³/kg. The Wood contribution to $(v/c)^2$ is $2.45347\times10^{-9}$. The thermal contribution is $1.26533\times10^{-9}$, over half as large. This gives $c_\mathrm{Wood}=322.186$ m/s and $c_\mathrm{eq}=261.695$ m/s. The printed velocity has equilibrium Mach number **1.231**. [IF97, regions 1, 2 and 4](https://iapws.org/technical-guidance/release/IF97-Rev)

| Independent sonic solve from Table V entry $p,h,u$ | Pressure, bar | Velocity, m/s | Steam mass fraction |
|---|---:|---:|---:|
| Full Eq. (22) | 64.450 | 249.488 | 0.35812 |
| Wood terms on the same isentrope | 49.152 | 322.147 | 0.37687 |

A separate centered derivative of mixture volume along that isentrope, $c=v/\sqrt{-(\partial v/\partial p)_s}$, gives **249.489 m/s** at the equilibrium root. The last printed digit of the Wood root is sensitive to entry rounding. For example, inlet values within the rounding intervals give 49.13 bar and 322.17 m/s, which round to both published throat numbers. At fixed mass flow and equal inlet/exit areas, the downstream isentropic root from the nominal entry gives **2.030 bar, 393.83 K, 796.30 m/s, and 45.34% steam**. The two acoustic choices affect the inferred throat area, but the exit equation depends only on the common mass flow, entry state, and exit area. Agreement at the exit cannot distinguish the acoustic choices. The throat identifies the Wood numerical result. Without the authors' nozzle code we cannot distinguish an omitted thermal contribution from a units error that suppresses it. [Le Martelot et al., §5.3](paperbin/lemartelot-saurel-lemetayer2013-steady-1d-nozzle-flow-liquid-gas-mixtures.txt:1419) · [model.py, nozzle roots](cambridge1d/model.py:836)

**Eqs. (20)–(21).** The printed thrust is $F=\dot m u_e+(p_e-p_a)A_e$, with $I_\mathrm{sp}=F/(\dot m g)$. Table VI's 12.72 MN and 91.49 s at the code's $g=9.81$ m/s² imply 14,172 kg/s. The momentum term using 796.4 m/s is 11.287 MN. The rounded 2.0 bar and 7.1 m² add 1.420 MN in vacuum, giving 12.707 MN. Using the exit pressure before rounding accounts for the difference. At the tabulated throat density, the same mass flow and 322.2 m/s imply 0.702 m². Vacuum ambient is explicit in Python and consistent with the table to its precision. Table VII lists 2.16 MJ/kg, 0.0032%, 15.6 MN, 112.2 s and 62.78% outlet steam for the other enrichment. The driver contains no Table VII case. [Kraus et al., Tables VI–VII](paperbin/kraus-read-shwageraus2024-nuclear-salt-water-rocket-1d-neutronic-thermal-hydraulic-nets.txt:10) · [model.py, thrust calculation](cambridge1d/model.py:875)

## 7. Remaining implementation and reproduction limits

| Source lines in the audited revision | Consequence for interpreting the output |
|---|---|
| model.py 67–201 | The uncoupled driver consumes the stored $D_0$ directly. The regional evaluator reconstructs $D$ from a separate transport field. The data class does not enforce consistency of those two inputs. Zero fission is allowed by the positivity check, while positive-power normalization requires a nonzero integrated fission rate. |
| model.py 204–342 | The flow data structures use SI while the neutron arrays use cm. Pressure/enthalpy conversions in the IF97 wrappers are consistent. The CoolProp path uses an IF97 backend despite the header's HEOS reference. Its fallback for an out-of-range quality uses a fixed 2600 kJ/kg cutoff, although saturated-vapor enthalpy varies with pressure. The nozzle and parts of the power search still call the separate iapws package directly. |
| model.py 538–669 | Table III's nominal region count and tolerances appear in the defaults. Tolerances on changes of iterates do not bound physical error. Zero power returns an arbitrarily normalized flux shape and zero heat. Positive power fixes the heat integral on normalization, so recovery of the input power in that operation is an identity. |
| model.py 672–767 | The outer search accepts fields without requiring their convergence flag. On iteration exhaustion it can return the last trial without meeting the stated tolerance. The revised search groups EOS failures and failed Rayleigh iterations as one inadmissible state. Its choking diagnostic cannot distinguish those causes. If all 30 expansion steps finish with a positive residual, the subsequent search can start without a sign-changing bracket. A returned field object alone certifies neither convergence nor agreement with the paper. |
| model.py 770–884 | The wet-steam helper always calls both saturation phases. Passing a superheated or subcooled entry can mix its actual enthalpy with saturated temperature and density. Trial quality is unbounded, and negative available kinetic energy is clipped to zero. Both roots assume fixed sign-changing brackets. Ambient pressure affects only reported thrust, and the implementation has no back-pressure selection of a shock or wholly subsonic branch. The published wet-steam example lies within the two-phase regime. |
| reproduce.py 19–103 | Uses expected constants beside computed fields. The selected case assertion tests only that a field object exists. Both nozzle variants are run. A match to the Wood throat and a mismatch to Eq. (22) are compatible outcomes. |
| reproduce.py 105–158 | Saves 100-element profiles with mixed spatial locations. The parameter sweeps omit fission yield, although Fig. 3 reports it, and contain no digitized reference curves. The archived figure captions do not identify all intermediate sweep samples. Two higher-enrichment steam cases are absent. |
| reproduce.py 161–167 | Running the module writes a JSON file relative to the working directory. Printing a summary excludes the full profile only from stdout. The entry point was read statically. |

The code changed during the review. Line references use the 884-line version of model.py, SHA-256 b0374645d9a66975016d5979b09f77755c3813f3f97687a214833b156ae0a76b, and the 167-line reproduce.py, SHA-256 16ccc092c5ef254c098784f785be7e484d9fe0bdfca2881fc2fcc37c62d073cf. The numerical nozzle results above use the published Table V entry. A run starting from a separately computed plenum outlet can produce different numbers. All arithmetic was done in memory, with no package installs, builds or project writes. The four requested paper archives and these two Python files were the review materials. The private-use glyphs were decoded directly from the named archive.
