# Aqueous uranium salts, hydrothermal phase separation, and residence-time limits

At 25 °C and 1.1328 mol of anhydrous salt per kg of water, primary measurements support liquid densities of **1.336 g/cm³ for uranyl sulfate, 1.297 g/cm³ for uranyl fluoride, and 1.334 g/cm³ for uranyl nitrate**. These are interpolations or evaluations of experimental fits for the salt–light-water systems the authors measured. For the two bromides, the evidence is different. A measurement exists for *saturated* uranyl bromide, but I found no concentration series establishing the density of either bromide at the specified molality.

Two other findings change the interpretation of the brief. Uranyl sulfate has a measured liquid–liquid miscibility gap. One optical study observed the salt-rich phase up to 420 °C without seeing a precipitate. And even perfect knowledge of the inlet-to-outlet transit time does not determine the fraction of an internally produced species that decays before exit. Its point of production matters.

This report covers ambient solution properties, hydrothermal measurements, and conservation of a decaying tracer. I have omitted assembly-specific neutron material tables, phase-resolved fissile inventories, and reactivity calculations for the proposed open fissile discharge.

## 1. What 2 mol% specifies

Count anhydrous formula units before dissolution. For each mole of salt there are 49 mol of water. Taking the water molar mass as 18.01528 g/mol gives 882.74872 g of water per mole of salt and a **molality of 1.132825 mol/kg water** for every row. This statement is independent of ion pairing or dissociation. Molarity additionally requires the final solution volume. If weighing a crystalline hydrate, its water of crystallization counts toward the 49 mol.

| Nominal anhydrous salt | Uranium oxidation state | Anhydrous mass % at 1:49 | Liquid density at 25 °C (g/cm³) | Basis |
|---|---:|---:|---:|---|
| UBr₄ | IV | 38.71 | Undetermined | No applicable U(IV) bromide solution-density series located |
| UO₂Br₂ | VI | 32.75 | Undetermined | Peterson measured the saturated solution at 26–27 °C |
| UO₂SO₄ | VI | 29.31 | 1.336 | Interpolated in molality and temperature, Orban et al., Table I |
| UO₂F₂ | VI | 25.87 | 1.297 | Johnson and Kraus, Eq. 1, with anhydrous mass fraction |
| UO₂(NO₃)₂ | VI | 30.86 | 1.334 | Kapustinsky and Lipilina, Eq. 5, with apparent molar volume |

The mass percentages use conventional chemical formula masses, including 238.029 g/mol for uranium. The published density measurements have no verified 20%-enrichment specification here. The digits shown reflect the interpolation and the original chemistry. Acidified stocks, heavy water, and different oxidation states require their own composition balances.

**Sulfate.** Orban et al. measured densities by hydrostatic weighing. At 1.049 mol/kg they found 1.3141 and 1.3098 g/cm³ at 20 and 30 °C. At 1.321 mol/kg they found 1.3911 and 1.3865 g/cm³. Linear interpolation in molality gives 1.33783 and 1.33344 g/cm³, respectively. Their midpoint gives 1.33563 g/cm³ at 25 °C. All four observations bracket the requested state. The later precision study by Manzurola and Apelblat only reaches 0.3815 mol/kg for sulfate. Its dilute-solution fit would require a substantial extrapolation. [Orban et al. (1956), Table I](https://doi.org/10.1021/j150538a007) · [Manzurola and Apelblat (1985), Table 1](https://doi.org/10.1016/0021-9614%2885%2990056-4)

**Fluoride.** Johnson and Kraus fitted the specific volume at 25 °C as

$$
\frac{1}{\rho}=\frac{1}{\rho_w}-0.9120\,w+0.0567\,w^2,
$$

where both specific volumes and the two coefficients are in cm³/g, and $w$ is the anhydrous UO₂F₂ mass fraction on a 0–1 scale. At $w=0.25868$ and $\rho_w=0.997047$ g/cm³ the result is 1.29728 g/cm³. The concentration lies inside their measurements. The authors identified uncertainty in uranium assay, about 0.2% of concentration, as a limitation at high concentration. [Johnson and Kraus (1953), Eq. 1 and Table I](https://doi.org/10.1021/ja01114a516)

**Nitrate.** Kapustinsky and Lipilina measured the binary solution at 25 °C over 0.7–52.4 mass %. Their apparent molar volume is $V_\phi=65.9+5.23\sqrt m$ in cm³/mol, with the numerical molality $m$ in mol/kg. On a 1 kg water basis, the definition of apparent molar volume gives

$$
\rho=\frac{1000+mM_s}{1000/\rho_w+mV_\phi}.
$$

Using their $M_s=394.086$ g/mol and $\rho_w=0.99707$ g/cm³ gives $V_\phi=71.47$ cm³/mol and $\rho=1.33447$ g/cm³. This is inside the authors’ calibration range. A correlation for uranyl nitrate in free nitric acid would answer a different composition question. [Kapustinsky and Lipilina (1956), Table 2 and Eq. 5](https://doi.org/10.1007/BF01178925)

**Bromides.** Dissolution of UBr₄ into hydrated ions leaves uranium in oxidation state IV. Hydrolysis can then produce species such as $\mathrm{UOH^{3+}}$ and acid. Formation of uranyl $\mathrm{UO_2^{2+}}$ requires oxidation of U(IV) to U(VI). Substituting UO₂Br₂ also changes the analytical Br:U ratio from 4 to 2 unless the other bromide is accounted for. Grenthe et al. measured U(IV) hydrolysis in dilute uranium solutions in perchlorate medium. Their results establish the chemical distinction but give no concentrated bromide density. [Grenthe, Bidoglio and Omenetto (1989)](https://doi.org/10.1021/ic00300a016)

Peterson measured **3.36 ± 0.01 g/mL** and **6.51 ± 0.06 mol U/L** for solution saturated with uranyl bromide trihydrate at 26–27 °C. The quoted spreads are average deviations. His **4.32 g/mL** value is the *solid trihydrate* density measured by displacement. A separate liquid measurement, 1.87 g/mL, was for a bromide-deficient solution in contact with basic bromide and hydrated oxide. None gives a defensible interpolation for stoichiometric UO₂Br₂ at 1.1328 mol/kg. A density interpolated between pure water and the saturated end point would introduce an unmeasured concentration dependence of apparent molar volume. [Peterson (1961), pp. 135–137](https://doi.org/10.1016/0022-1902%2861%2980198-X)

### How the pure-water substitution biases concentrations

For any constituent with a known amount $b_j$ per gram of bulk solution, its concentration per unit volume is $c_j=\rho_{\rm sol}b_j$. If the composition is held fixed and only the total density is replaced, the **fractional error, relative to the actual concentration**, is exactly

$$
\frac{\widehat c_j-c_j}{c_j}=\frac{\rho_w}{\rho_{\rm sol}}-1.
$$

The relative error is identical for hydrogen and uranium. Their ratio stays fixed. At 25 °C, using 0.99705 g/cm³ gives biases of **−25.4% for sulfate, −23.1% for fluoride, and −25.3% for nitrate** (rounding to 0.1 percentage point). The 38.7 mass % for UBr₄ fixes the component masses, but leaves the mixture volume undetermined. Consequently it cannot establish a numerical bromide bias.

Assigning *neat water’s hydrogen concentration* is a separate substitution. For these nominal binary solutions, the water mass per unit volume is $\rho_{\rm sol}(1-w)$. Assigning neat water’s hydrogen concentration therefore scales the true value by $\rho_w/[\rho_{\rm sol}(1-w)]$. This distinction explains how two calculations that both say “use water density” can even give hydrogen errors of opposite sign. IF97 supplies a pure-water property, with no salt-composition argument. [Wagner et al. (2000), IAPWS-IF97](https://doi.org/10.1115/1.483186)

## 2. Boiling, liquid demixing, and precipitation

### A wet steam sample can contain solute in droplets

In a boiling electrolyte one can measure dissolved solute per mass of residual liquid, solute in the molecular vapor, or solute recovered after condensing a stream that carried droplets. A total condensate assay combines the last two and can also include entrained solids. In steam-generator measurements, Fournier et al. used a salt tracer selected for negligible vapor transport to infer droplet carryover from the tracer recovered in condensate. This illustrates why detecting salt at a steam outlet does not establish its vapor-phase concentration. Conversely, a weak or undetected vapor signal needs a detection limit before it can establish a quantitative partition coefficient. [Fournier, Thibodeau and French (2009)](https://doi.org/10.1115/ICONE17-75567)

Slip addresses a different question. In a co-current two-phase section, let $q$ be the vapor fraction of the *flowing mass*, $\alpha$ the vapor area fraction, and $S=u_V/u_L$ the ratio of phase-mean axial velocities. Dividing the phase mass flows $\rho_V\alpha A u_V$ and $\rho_L(1-\alpha)A u_L$ gives

$$
\alpha=\left[1+S\,\frac{\rho_V}{\rho_L}\frac{1-q}{q}\right]^{-1},
\qquad 0<q<1.
$$

At fixed $q$ and phase densities, faster vapor occupies less of the section. The identity relates flowing quality to holdup. It contains no equilibrium partition coefficient, entrainment rate, or deposition rate. If some liquid is in a slow wall film and some in fast droplets, a single liquid velocity loses the distinction relevant to sampling.

### Sulfate can form a second liquid before any solid appears

| Primary observation | Condition and interpretation |
|---|---|
| Secoy, Oak Ridge (1950) | Sealed tubes showed a lower critical solution temperature near 295 °C at about 28 mass % UO₂SO₄. Secoy explicitly reported *total tube composition*. Evaporation into the headspace changes the hot liquid composition. The two-liquid region occurred while the liquid was unsaturated with respect to the solid. [Paper, Table I and Fig. 1](https://doi.org/10.1021/ja01164a005) |
| Marshall and Gill, Oak Ridge (1974) | At vapor saturation they found an onset near 286 °C at 0.58 and 1.14 mol/kg. At fixed composition, imposed hydrostatic pressure raised the onset temperature. Added sulfuric acid shifted the boundary as well. [Paper, Table 3 and pressure study](https://doi.org/10.1016/0022-1902%2874%2980274-5) |
| Wang et al. (2016) | Direct microscopy and Raman spectroscopy gave a minimum of **285.8 ± 0.5 °C** at 0.54 mol/kg and an onset of **287.2 °C** at 1.04 mol/kg under vapor-saturated conditions. The salt-rich liquid grew more concentrated on heating. The authors observed **no precipitate in their samples through 420 °C**. Their Raman intensities tracked relative changes and lacked calibration for absolute concentrations in each coexisting liquid. [Paper, Table 1 and results](https://doi.org/10.1016/j.supflu.2016.03.005) |

The two later experiments agree near 286 °C. A rule that converts all dissolved sulfate to particles at 280–300 °C would misidentify the phase these investigators observed. Plant observations answer another question. The Oak Ridge HRT chemical-plant report for run 17 records removal of 200 g of uranium in a solid phase. That observation establishes recovery of solids in that run. It supplies neither a binary liquid–liquid boundary nor a universal boiling temperature for precipitation. I found no primary operating record establishing a common demixing temperature for both HRE-1 and HRE-2. [Yarbro (1959), HRT chemical plant run 17 summary](https://doi.org/10.2172/4275976)

A solid saturation ceiling has to identify the solid, temperature, pressure, and solution composition. For a specified dissolution reaction, let $Q=\prod_j a_j^{\nu_j}$ be the activity product and $K(T,P)$ its equilibrium constant, with solvent activity included when required by hydrate stoichiometry. Equilibrium with that solid requires $Q=K$. The solution can be supersaturated while nucleation is delayed. A liquid–liquid boundary instead requires equality of the chemical potentials of each independent component in the two liquids. Secoy identified the stable trihydrate and monohydrate and a metastable dihydrate. For example, at 287 °C Table I reports 7.75 mol/kg in equilibrium with the monohydrate. This concentrated solid-saturation point and Wang’s onset of liquid demixing at 1.04 mol/kg near the same temperature illustrate how much the identity of the coexisting phase matters. No single constant $x_{\rm crit}$, whether interpreted as steam quality or as a salt mass fraction, represents these different boundaries across 5–200 bar. [Secoy (1948), Table I](https://doi.org/10.1021/ja01190a068) · [Secoy (1950)](https://doi.org/10.1021/ja01164a005)

### What crossing the water pseudocritical line establishes

Pure water has a critical point at 647.096 K and 22.064 MPa. Above the critical pressure, the temperature $T_{\rm pc}(P)$ usually quoted for an isobar is the location of the maximum in $c_p$. Representative pure-water values are **658.1 K at 250 bar, 675.1 K at 300 bar, and 689.9 K at 350 bar**. The tabulation used here ends at 350 bar. Pressure above 221 bar alone does not specify where the fluid lies relative to that maximum. The dielectric response also depends on temperature and density. Neither the heat-capacity maximum nor pure-water permittivity determines the saturation activity of a particular salt. [Pioro and Mokry, Table 2](https://doi.org/10.5772/13790) · [Wagner and Pruß, water equation of state](https://doi.org/10.1063/1.1461829) · [Fernández et al., water permittivity formulation](https://doi.org/10.1063/1.555997)

Schubert, Regler and Vogel demonstrated two outcomes in a continuous hydrothermal separator. In the Type 1 systems a concentrated liquid brine could be collected. Binary Type 2 salts including Na₂SO₄ and K₂SO₄ formed solids and left deposits in the apparatus. They also recovered brine from a mixture of two salts classed individually as Type 2. Separately, Rogak and Teshima measured a roughly thousandfold decrease in **sodium sulfate** solubility between 380 and 400 °C at 25 MPa and reported wall deposition. These observations support strong changes in solubility and multiple destinations for the salt. They do not supply a uranium-salt solubility curve or a fraction that leaves as an aerosol. A salt-rich aqueous liquid, a molten salt, a suspended solid, and a wall deposit are distinct physical claims. [Schubert et al. (2010), Part 1](https://doi.org/10.1016/j.supflu.2009.10.002) · [Part 2](https://doi.org/10.1016/j.supflu.2009.10.003) · [Rogak and Teshima (1999)](https://doi.org/10.1002/aic.690450204)

## 3. Decay in compressible flow and the meaning of an effective fraction

For a passive tracer carried by one fluid, let $C$ be number per *fluid volume*, $s$ the volumetric production rate, and $\lambda$ a constant first-order decay rate. Production minus decay balances net outward tracer flux. For a fixed control volume $V$ at steady state,

$$
\int_{\partial V} C\,\mathbf u\cdot\mathbf n\,dA+
\int_V\lambda C\,dV=\int_V s\,dV .
$$

With advection as the only transport mechanism the local form is $\nabla\cdot(\mathbf u C)+\lambda C=s$. Two useful forms are

$$
\frac{1}{A}\frac{d(AuC)}{dz}+\lambda C=s,\qquad
\frac{1}{r}\frac{\partial(r u_r C)}{\partial r}
+\frac{\partial(u_zC)}{\partial z}+\lambda C=s .
$$

The first expression assumes uniform cross-sectional fields or that the flux $uC$ represents the actual cross-sectional mean product. The second assumes axisymmetry and regularity on the axis. Both retain the expansion term $C\nabla\cdot\mathbf u$. For a fluid satisfying steady mass continuity, the concentration per unit mass $Y=C/\rho$ obeys $\mathbf u\cdot\nabla Y+\lambda Y=s/\rho$. This makes explicit how expansion can lower concentration per unit volume even if no particles decay. A zero value on an inflow boundary describes the inventory of the entering material. A neutron absorber on a pipe wall does not by itself remove radioactive species already carried by the feed.

For an individual tracer atom with remaining time $t$ before first exit and no re-entry, the probability of decay inside is $1-\exp(-\lambda t)$. Consider production arbitrarily close to the outlet, then production near the inlet in the same plug flow. The first population has almost zero time to decay. The second has nearly the entire transit time. The inlet-to-outlet transit time is identical in the two cases. More generally, even the *mean* remaining time is insufficient because the exponential is nonlinear. What must be averaged is the decay probability over the distribution of **remaining time from production**, with each production event counted once. Recirculation, stagnation, and transfer to another carrier phase can all change that distribution. [Danckwerts (1958), local residence times](https://doi.org/10.1016/0009-2509%2858%2987011-6)

The nuclear delayed yield fraction counts delayed neutrons among all neutrons born. The in-volume retention fraction counts decays inside a chosen boundary among all the delayed emitters produced there. The effective delayed fraction weights emitted neutrons by their contribution to subsequent generations. Both place of emission and emitted energy matter. Prompt and delayed spectra are separate normalized energy distributions. Each requires energy information beyond the decay-group population. The kinetic group abundances, when normalized among delayed emissions, sum to one, while fractions relative to *all* neutrons sum to the total delayed yield fraction. [Peng et al. (2019), adjoint-weighted kinetics parameters](https://doi.org/10.1016/j.anucene.2019.01.007) · [Charlton et al. (1998), delayed-spectrum measurements](https://www.osti.gov/biblio/1756)

There is also a definitional issue with the proposed reactivity difference. With $\rho(k)=1-1/k$, the difference between the *static* all-neutron and prompt-only eigenvalues describes suppression of the entire delayed source in that comparison. A finite-flow drift shift instead compares flowing and stationary precursor transport on otherwise identical material fields. The prompt-only and static eigenvalues alone contain no information about the intermediate moving source. A residence-time sweep from 10 ms to 2 s therefore has no unique exact $\beta_{\rm eff,flow}$ or $\Delta\rho_{\rm drift}$ implied by the brief, even given an evaluated isotope file.

## Source access and reading depth

I read the project README and the 2026-11-27 survey in full. They supplied project context. Literature searches and text retrieval used Scry. The primary-source reading record below distinguishes complete article text from inspected sections. A saved Scry text is an extraction. Older scans have OCR errors and sometimes include the beginning or end of an adjacent article. I did not inspect page images.

| Reading depth | Sources |
|---|---|
| Complete article text read | Johnson and Kraus (1953), fluoride density. Kapustinsky and Lipilina (1956), nitrate density. Orban et al. (1956), sulfate properties. Manzurola and Apelblat (1985), apparent molar volumes. Peterson (1961), uranyl bromides. Secoy (1950), sulfate above 250 °C. |
| Selected primary text, tables, or sections read | Secoy (1948), Table I, hydrate observations and summary. Marshall and Gill (1974), abstract, phase-boundary data and discussion. Wang et al. (2016), methods, Table 1, phase observations and Raman interpretation. Schubert et al. (2010), Parts 1 and 2, abstracts and introductory phase classification, with the figure context for Part 1. Peng et al. (2019), abstract and opening discussion. |
| Other partial text | Danckwerts (1958), available short extraction with visibly missing text. Pioro and Mokry, definitions, calculated water-property tables and figure context. Their values are tabulated property calculations. |
| Abstract or bibliographic description only | Grenthe et al. (1989), U(IV) hydrolysis. Yarbro (1959), HRT run 17. Fournier et al. (2009), steam moisture carryover. Rogak and Teshima (1999), sodium sulfate. Fernández et al. (1997), Wagner et al. (2000), and Wagner and Pruß (2002), water formulations. Charlton et al. (1998), delayed spectra. |

No density values here are attributed to Söhnel and Novotný or ICSBEP. No ENDF/B-VIII.0 isotope data were evaluated. The retained texts have author-led filenames ending in `.scry.txt`. [Paper archive](paperbin)
