# Independent audit of the boiling-channel stability and residual modules

**Verdict.** The compressible two-pass solve implements the simultaneous discrete enthalpy, continuity and nozzle equations to roundoff. The coefficient on the neutron-amplitude perturbation also has the correct sign and magnitude for a washout-compensated steady state. The main failures concern the physical state being linearized, the inertia assigned to the inlet flux, and what the certificate verdicts actually establish. In particular, a single change to the momentum quadrature reversed a reported stability classification.

Audited on 2026-11-28 at working-tree revision `6c931219390e0d392ce3a0c7be2dd786dd4b323a`. Line references below apply to this revision. In this source, `dynamic_stability.py:206` assigns the flux array. The neutron equation is at **line 227**. The tests used a temporary directory outside the checkout with Python bytecode writes disabled. [Dynamic spectrum](cambridge1d/dynamic_stability.py) · [Certificates](cambridge1d/verify_certificates.py) · [Photon and static analysis](transport2d/photon_and_stability.py) · [Steady model](cambridge1d/model.py)

| Question | Finding |
|---|---|
| Which flux advects the base enthalpy gradient? | The incoming face flux, including its pressure-rate response. Lines 181 and 193 contribute its two components. |
| Does a simultaneous solve change the spectrum? | With the same equations and boundary conditions, no. Across all 59 eigenvalues of the default compressible discretization at zero inlet loss, the largest matched change was $1.01\times10^{-10}\ \mathrm{s^{-1}}$. |
| What is `dp_ch`? | The **channel exit / nozzle entry** pressure perturbation in the momentum and nozzle boundaries, also imposed as a uniform thermodynamic pressure perturbation throughout the channel. The supply-pressure perturbation is zero. |
| Is $L\dot G_0$ the integrated inertia? | Only under an extra restriction on the evolving flux profile. In the 50-cell constant-exit-pressure test, integrating the face fluxes changed the leading real part from $-0.6202$ to $+12.7356\ \mathrm{s^{-1}}$. |
| Is the six-group equilibrium consistent? | The amplitude row assumes a compensating base reactivity. The steady solver searches for $k=1$ and supplies no such compensation. |
| Do the certificates establish conservation and bracketing? | The steady core integrals work under the producer's assumptions. A NaN can suppress a genuine violation. For finite data, root acceptance depends only on the smallest residual anywhere in the trace. |
| Are the heating units right? | Yes. Dividing a cell-integrated heating score by core fissions and multiplying by $10^{-6}$ gives MeV per core fission. The resulting shares partition scored deposition. They do not measure the fraction of all fission energy retained or identify leakage. |

## 1. Dynamic stability

### Thermodynamics, source terms and reference state

**Lines 1–17, 36–50, 67–94.** Write $a=(\partial\rho/\partial h)_p$, $b=(\partial\rho/\partial p)_h$. The property calls take $(h,p)$ in J/kg and Pa. The centered differences have units $(\mathrm{kg/m^3})/(\mathrm{J/kg})$ and $\mathrm{s^2/m^2}$ respectively. From $dh=T\,ds+dp/\rho$,

$$
(\partial\rho/\partial p)_s=b+a/\rho=1/c_s^2.
$$

This holds for the chosen equilibrium EOS where differentiable. Fixed-enthalpy density response, isentropic density response, and the usual relative compressibility $(1/\rho)(\partial\rho/\partial p)$ are three different quantities. Line 13 calls the fixed-enthalpy integral acoustic. Line 91 computes the isentropic integral, in $\mathrm{s^2/m}$. The integrated mass equation in the docstring using $b$ is valid under its uniform pressure assumption when $\dot h$ is still an unknown. [IF97 release](https://mail.iapws.org/relguide/IF97-Rev.pdf) · [CoolProp IF97 backend](https://coolprop.org/fluid_properties/IF97.html)

Line 50 imposes a lower bound on $b$. This changes an EOS derivative if activated. A positive integrated isentropic derivative does not guarantee that each cell has a positive value or that the pressure solve is well-conditioned. In the default 50-cell run the floor activated in **zero cells**. Halving both property increments changed $a$ by at most $4.0\times10^{-6}$ relative and $b$ by $1.2\times10^{-7}$. Neither the EOS stencil nor the larger enthalpy/pressure feedback stencil straddled the liquid–two-phase boundary at these cell centers. These results apply to this grid. A phase boundary has distinct one-sided responses.

**Lines 53–89, 169–184.** The steady producer stores center states obtained from *stagnation* enthalpy and a frictionless Rayleigh momentum balance. It solves a separate outlet face. The dynamic model uses *static* enthalpy, an upstream difference, and Darcy losses. Its homogeneous right-hand side vanishes by construction at zero perturbation. That supplies no test of the nonlinear base residual. The steady solver also can return its last iterate. The stability driver only asserts that an object exists. It does not check `st.converged`, `st.keff` against a dynamic target, or a dynamic residual. [Steady discretization](cambridge1d/model.py:486) · [Power search](cambridge1d/model.py:695)

For a constant-area channel with no shaft work, negligible potential energy, and applied volumetric heating, the conservative total-energy equation is

$$
\partial_t(\rho H-p)+\partial_z(GH)=q''',\qquad H=h+u^2/2.
$$

Continuity gives $\rho\partial_tH+G\partial_z H=q'''+\partial_t p$. For inviscid *static* enthalpy the pressure work is $Dp/Dt=\partial_t p+u\partial_zp$. Viscous dissipation, where modeled, enters the internal-energy balance. Thus the user's static-enthalpy equation is a pressure-work/low-kinetic-energy approximation. In particular, uniform **perturbation** pressure eliminates $\bar u\,\partial_z\delta p$ in the interior but leaves $\delta u\,\partial_z\bar p$ when the base has an axial pressure drop. The positive sign of $\partial_t p$ in the code is correct.

Even within its reduced equation, the default 50-cell base gives

$$
r_i=\bar q_i-\bar G(\bar h_i-\bar h_{i-1})/\Delta z,\qquad
\max |r_i|=9.4423\times10^8\ \mathrm{W/m^3},
$$

or **15.35% of the peak volumetric heat source**. The largest residual is the first cell. Its center is half a cell from the prescribed inlet, while line 181 divides by a whole cell. Interior center differences also integrate half of each neighboring heat source. The signed sum of the residuals divided by the sum of the sources is only $1.30\times10^{-4}$, illustrating how cancellation hides the mismatch. The steady certificate and this dynamic base test can therefore give quite different answers on exactly the same field.

**Lines 94–134, 177–182, 226.** The FEM uses cm, cm/s and inverse cm consistently. The heating shape $w_i=(\Sigma_f\phi)_i/\sum(\Sigma_f\phi)$ has unit sum on equal-volume cells. Multiplying $\delta w_i$ by $\sum\bar q_i$ gives a redistribution in W/m³. Summing the shape derivatives gives zero in exact arithmetic. The amplitude term $\bar q_i\delta n$ supplies the change in total heating. The clamped mode sets the entire *local* source perturbation to zero. The coupled modes allow instantaneous fundamental-mode shape changes with $h,p$. Each FEM probe holds the mass flux fixed. It includes the velocity change from density but omits the direct $\delta G/\bar\rho$ contribution to $\delta u$ in the transport operator, hence to both $k$ and power shape. The producer's steady, fixed-total-power velocity sweep allows shape to change, so it implements a different clamp. The pressure coefficient's sign is computed, not guaranteed by its comment. These are quasi-static sensitivities with fixed finite-difference steps and a finite-tolerance eigenvector solve.

### Simultaneous equations and the two marches

**Lines 152–206.** For cell $i$, let $y_i=\delta\dot h_i$, $g_i=\delta G$ on its **outgoing** face, $s=\delta\dot p_\mathrm{ch}$, and $B_i=(\bar h_i-\bar h_{i-1})/\Delta z$. Index $-1$ denotes the inlet face/ghost value, with $g_{-1}=\delta G_0$, $\delta h_{-1}=0$. The implemented local equations are

$$
\begin{aligned}
\bar\rho_i y_i+B_i g_{i-1}-s
 &= \delta q_i-\bar G(\delta h_i-\delta h_{i-1})/\Delta z,\\
g_i-g_{i-1}+\Delta z(a_i y_i+b_i s)&=0 .
\end{aligned}
$$

Each term in the first row has units W/m³. The second has units kg/(m² s). Positive density accumulation reduces outgoing mass flux, as it should. Using the incoming face in the first row is also what results from subtracting $h_i$ times discrete continuity from a first-order upwind conservative enthalpy-flux balance. This sign/index check presumes positive base flow.

| Mode | Unknowns and boundary conditions |
|---|---|
| `clamped_power_ledinegg` | $N+1$ differential states. Prescribed inlet enthalpy, evolving inlet flux, zero source perturbation, fixed exit pressure, and zero thermodynamic pressure perturbation in all cells. Continuity determines outlet flux. |
| `coupled_constant_exit_pressure` | $N+8$ states. Same hydraulic boundaries, one amplitude and six lumped precursor perturbations. The fixed outlet leaves outlet flux free. Holding pressure fixed throughout the EOS is an additional closure. |
| `coupled_compressible_choked_nozzle` | $N+9$ states. Same inlet enthalpy prescription. One common pressure perturbation evolves to match the last face flux to the quasi-steady nozzle demand. |

The first march evaluates $(y^{(0)},g^{(0)})$ at $s=0$ with all state forcing present. The second evaluates the coefficient $(y^{(1)},g^{(1)})$ for a unit pressure rate and zero inlet-flux perturbation. **Line 193 includes $B_i g^{(1)}_{i-1}$.** Line 201 therefore advects with $g^{(0)}_{i-1}+s g^{(1)}_{i-1}$ after superposition, even though the variable at line 181 alone contains only $g^{(0)}_{i-1}$. Line 200 solves the last boundary row,

$$
s=(g_\mathrm{noz}-g^{(0)}_{N-1})/g^{(1)}_{N-1}.
$$

This is scalar elimination of the simultaneous equations. A second calculation that simply adds $s/\bar\rho_i$ to $y_i^{(0)}$ would omit the advected response.

The relevant denominator is the last unit-response flux. In the 50-cell check, $\sum b_i\Delta z=8.78038\times10^{-5}$, $\sum (b_i+a_i/\bar\rho_i)\Delta z=8.14849\times10^{-5}$, and $-g^{(1)}_{N-1}=5.93152\times10^{-5}$, all in $\mathrm{s^2/m}$. The difference comes from advection of the base enthalpy gradient. Only in the zero-gradient limit does the last expression reduce to the isentropic integral. Line 92 tests an integral that does not appear in the division at line 200. A zero or nearly zero exit response needs its own singularity or conditioning diagnosis. A positive inlet imbalance gives a pressure rise when this effective capacitance is positive.

**Independent numerical test.** I assembled all $2N+1$ hydraulic unknowns $(y,g,s)$ in one dense matrix. The last row imposed $s=0$ or $g_{N-1}=g_\mathrm{noz}$ according to mode. I solved for every state-basis right-hand side at once, rebuilt the momentum and kinetics rows, and compared against the actual matrix passed to `scipy.linalg.eig`. Both calculations used the same frozen EOS, FEM and nozzle coefficients. Spectra were paired by minimum-total-distance assignment. The comparison below uses $N=50$ and zero inlet loss.

| Mode | $\lVert A_\mathrm{direct}-A_\mathrm{code}\rVert_\infty/\lVert A_\mathrm{code}\rVert_\infty$ | Largest matched eigenvalue difference (s⁻¹) | Leading real part, both (s⁻¹) |
|---|---:|---:|---:|
| Clamped | $4.28\times10^{-16}$ | $4.20\times10^{-10}$ | $+9.414371$ |
| Constant exit | $2.32\times10^{-16}$ | $5.53\times10^{-9}$ | $-0.620187$ |
| Compressible nozzle | $2.61\times10^{-16}$ | $1.01\times10^{-10}$ | $+44.728613$ |

I repeated the comparison at the module's $K_\mathrm{in}=25$ sample. The compressible maximum matched difference was $7.44\times10^{-11}\ \mathrm{s^{-1}}$. The two solves agree on decay or growth in all six comparisons. This tests elimination and sign assembly for the implemented operator. It leaves the physical closures to the following checks.

### Momentum and pressure boundaries

**Lines 136–150, 198, 208–218.** For positive flow the inviscid momentum flux is $G^2/\rho$. Integrating axial momentum per unit area with a constant Darcy factor gives

$$
\frac{d}{dt}\int_0^L G\,dz
=p_\mathrm{sup}-p_\mathrm{out}-\Delta p_\mathrm{in}
-[G^2/\rho]_0^L-\int_0^L\frac{f_D G^2}{2D\rho}\,dz .
$$

The inlet orifice loss is $K G_0^2/(2\rho_\mathrm{in})$. With inlet density held fixed, its perturbation is $K\bar G\,\delta G_0/\rho_\mathrm{in}$. In the acceleration and friction terms the derivative is $2\bar G\,\delta G/\bar\rho-\bar G^2\delta\rho/\bar\rho^2$. The signs of the outlet-minus-inlet term and the three resisting drops in line 218 follow from this identity. Each numerator term is Pa, so division by $L$ gives kg/(m² s²). The friction quadrature uses an outgoing face flux with a center density, and the acceleration term uses a face flux with last-center density and enthalpy. The base density perturbation at the inlet is suppressed. This is a frozen-inlet approximation.

**The inertia substitution matters.** Define $\langle G\rangle=L^{-1}\int G\,dz$. Continuity gives

$$
L\,\delta\dot{\langle G\rangle}
=L\,\delta\dot G_0-\int_0^L(L-z)\,\partial_t^2\delta\rho(z)\,dz .
$$

The last term can survive even with a positive, spatially uniform *steady* flux. Line 218 silently drops it in all modes. An elementary counterexample is $\delta\rho(z,t)=a t^2/2$ and a fixed inlet flux. The integrated inertia is $-aL^2/2$ while $L\delta\dot G_0=0$.

For a discrete sensitivity test I retained every other row and the nozzle law. If $g_i=F_i x$, I formed the average of the face fluxes with trapezoidal weights including both physical ends. I replaced only the inlet-flux row of the identity mass matrix by that average-flux row and solved $A v=\lambda M v$. The table gives the leading real parts in s⁻¹ at $N=50$ and zero inlet loss.

| Inertia assigned to | Clamped | Constant exit | Compressible nozzle |
|---|---:|---:|---:|
| Inlet flux, as implemented | $+9.4144$ | $-0.6202$ | $+44.7286$ |
| Trapezoidal channel-average flux | $+58.4232$ | **$+12.7356$** | $+48.1548$ |

The second row is one explicit quadrature for the existing face representation. Its role is to expose sensitivity to line 218. A physical growth-rate prediction would also require consistent energy, pressure, outlet and steady-state equations.

**Which pressure?** The minus sign on `dp_ch` means positive *downstream* static pressure opposes acceleration at fixed supply pressure. The same scalar sets the pressure perturbation at the inlet of the **nozzle**, upstream of its throat. It is distinct from the nozzle exhaust/ambient pressure. A perturbed supply pressure would enter the channel momentum equation with a plus sign. The assumed channel entrance pressure downstream of an idealized orifice follows the supply minus the inlet drop. Its perturbation generally differs from the exit perturbation. The model nevertheless adds `dp_ch` to **every cell's local base pressure** for the EOS and neutronics. It has no independent distributed pressure field or separate downstream chamber inventory. Reading all these pressures as exact local static pressures would overconstrain the boundaries. One can interpret the common thermodynamic component and unresolved hydraulic pressure differences as a low-Mach approximation, but the code establishes no error bound for it.

For a spatial pressure perturbation the local law is $\delta\rho_i=a_i\delta h_i+b_i\delta p_i$. The derivatives are correctly evaluated at the *local base* $(\bar p_i,\bar h_i)$. The approximation is in the multiplier $\delta p_i=\delta p_\mathrm{ch}$ and thus in which spatial pressure modes can store mass. For a specified pressure shape $\delta p_i=\chi_i\delta p_\mathrm{out}$, even the fixed-enthalpy inventory term would be $\sum b_i\chi_i\Delta z$. Distributed perturbations also enter advection, momentum and feedback. The first two modes suppress all thermodynamic pressure perturbations. In the compressible mode, fixed inlet enthalpy and density require an explicit reservoir/entrance approximation if pressure also varies there. Fixed inlet *temperature* alone would generally imply $\delta h_\mathrm{in}=(\partial h/\partial p)_T\delta p_\mathrm{in}$.

The static producer solves a frictionless channel at prescribed **channel inlet** pressure. The linearization adds distributed friction and varies $K$ while reusing that same state. At the default point the steady Darcy loss computed from the fields is about 141 Pa, versus a frictionless acceleration drop of 21,541 Pa. The fixed-flow comparisons across $K$ implicitly require adjusted steady supply heads or reference forcing. Changing a supply head alone cannot recover a missing distributed steady pressure profile.

**Nozzle boundary.** The area ratio $A_*/A_\mathrm{core}$ maps throat mass flux to channel mass flux correctly, and the two centered-difference denominators equal their full spans. The underlying nozzle uses *face* $p,h,u$ and $H=h+u^2/2$. The probes perturb $p$ or $h$ while holding `outlet_u_m_s` fixed. The imposed perturbation then uses $\delta h_{N-1}$ from the *last center*. At 50 cells that center differed from the outlet by $-141.69$ J/kg in $h$ and $+7.21$ Pa in $p$. A full moving-entry perturbation would include $\bar u\,\delta u$ in $\delta H$. A reservoir approximation must justify dropping it. The fixed throat area and quasi-steady choke remove nozzle transit dynamics. The code computes the nozzle and its sensitivities before branching, even for modes whose physics never uses them. `G_th_0` is unused. [Nozzle inputs and throat area](cambridge1d/model.py:837)

### Point kinetics and precursor washout

**Lines 32–33, 131–134, 226–241.** Let $r$ denote reactivity, $w=\lambda_\mathrm{outflow}$, and $\beta_m=\beta\alpha_m$. The six $\alpha_m$ sum to one. Under the stated one-pass, well-mixed loss law with zero incoming precursor source,

$$
\dot n=(r-\beta)n/\Lambda+\sum_m\lambda_m C_m,\qquad
\dot C_m=\beta_m n/\Lambda-(\lambda_m+w)C_m.
$$

For $\bar n=1$, stationarity requires

$$
\bar C_m=\frac{\beta_m}{\Lambda(\lambda_m+w)},\qquad
\beta_f=\sum_m\frac{\lambda_m\beta_m}{\lambda_m+w},\qquad
\boxed{r_0=\beta-\beta_f}.
$$

Under the question's convention $r=k-1$, this is exactly $k_0-1=\beta_\mathrm{tot}-\beta_\mathrm{eff,flow}$. Under exact reactor reactivity $r=1-1/k$, the same result applies to $r_0$, giving $k_0=1/(1-r_0)$ and $\delta r=\delta k/k_0^2$. The code uses $\delta k$ directly. That is a near-unity approximation or a definition of its feedback coordinate.

Substituting the steady identity before linearizing gives

$$
\delta\dot n=\delta r/\Lambda-\beta_f\delta n/\Lambda+\sum_m\lambda_m\delta C_m,\qquad
\delta\dot C_m=\beta_m\delta n/\Lambda-(\lambda_m+w)\delta C_m-\bar C_m\delta w.
$$

**Line 227 is correct for the compensated base.** Replacing $\beta_f$ there with $\beta_\mathrm{tot}$ while keeping this operating point introduces spurious damping. As an independent sign check, with fixed feedback and washout, the perturbation $\delta C_m=\bar C_m\delta n$ represents a rescaling of the stationary solution and both right-hand sides vanish. An uncompensated $k=1$ gives the coefficient $-\beta/\Lambda$ but has no stationary positive-power solution with these washed-out precursor concentrations. [Kinetics implementation](cambridge1d/dynamic_stability.py:226)

**The operating-point discrepancy is measurable.** The default 50-cell steady solver returned `converged=True` and $k=0.999915389$. With $\beta=0.0065$, $\beta_f=0.000954522$, $\Lambda=5.50670\times10^{-5}$ s and $w=2.06386\ \mathrm{s^{-1}}$, the required reference reactivity in this lumped model is $0.00554548$. Inserting the returned $k-1$ and $\bar C_m$ into the **unshifted** nonlinear neutron equation gives $\dot n=-102.24\ \mathrm{s^{-1}}$ at $n=1$. This number measures the missing steady neutron balance. The Jacobian is mathematically interpretable if the nonlinear reactivity has an explicit constant bias and the supplied profile defines the origin of its feedback. There is no such term in the steady root search, or evidence that the unshifted flowing system is at that equilibrium. With $w=0$ this discrepancy due to washout disappears.

$\Lambda$ has units of time because $v\nu\Sigma_f$ has units of inverse seconds. It is a reference-material estimate, with no adjoint weighting over this nonuniform core. The input $\beta$ and group proportions are likewise prescribed. The quantity named `beta_eff_flow` is the retained precursor contribution in this particular loss model. Six lumped concentrations with a common first-order removal rate produce exponential residence times. They have no axial precursor advection, inlet concentration field, group-dependent spatial production, or return path. A transit time $\tau=\sum \Delta z/\bar u_i$ has the correct units and gives $w=1/\tau$ at the base. Line 232 uses only $\delta w=w\,\delta G_0/\bar G_0$. If one actually differentiates that transit-time definition,

$$
\delta w=w^2\sum_i\frac{\Delta z}{\bar u_i}\frac{\delta u_i}{\bar u_i},
\qquad
\frac{\delta u_i}{\bar u_i}=\frac{\delta G_i}{\bar G}-\frac{\delta\rho_i}{\bar\rho_i}.
$$

The implemented expression follows for a common fractional velocity change with frozen density. Its negative sign in the precursor equation is correct. [Comparison of lumped and spatial precursor treatments](https://www.sciencedirect.com/science/article/pii/S1738573326000483)

### Eigenvalues, resolution and output

**Lines 244–287.** The state indexing and dimensions are consistent. Because `_rhs` is linear in the perturbations, evaluating it at positive and negative scaled basis vectors simply extracts columns. The column steps are not convergence tests on the upstream EOS/FEM/nozzle sensitivities. Real parts have units s⁻¹ and $|\operatorname{Im}\lambda|/(2\pi)$ is Hz. The orifice display correctly converts Pa to bar. The pressure-feedback display converts $\delta k$/Pa to $10^5\delta k$/bar using $10^{10}$, exact as a $\Delta k$ convention. The displayed nozzle derivatives have units s/m and (kg/m²/s)/(J/kg). Line 253 takes six eigenvalues, while line 265 returns four. The oscillation field discards roots with $|\operatorname{Im}\lambda|\le0.05$ or $\operatorname{Re}\lambda\le-25$ and represents an empty set as a zero-frequency, zero-growth root. Positive real part establishes growth in the discrete linear system. A root's physical attribution as an excursion or density wave requires mode structure or parameter continuation.

With the released equations, default inputs and $K_\mathrm{in}=0$, the spectral abscissae depend on the mesh as shown below.

| Axial cells | Clamped | Constant exit | Compressible nozzle |
|---:|---:|---:|---:|
| 25 | $+8.5774$ | **$+0.02133$** | $+44.1758$ |
| 50 | $+9.4144$ | **$-0.62019$** | $+44.7286$ |
| 100 | $+8.5732$ | **$-2.07683$** | $+42.2210$ |

Each grid regenerates its own reference state. Both discretization and base-state changes enter this test. The constant-exit branch changes classification, and the data do not supply a converged physical stability margin. Line 261 uses a strict zero cutoff, with no resolution or uncertainty margin. The sign change in the separate inertia experiment occurred at *fixed* grid and reference state.

## 2. Conservation and search certificates

**Core profile, lines 38–92.** For constant area, uniform cell widths, a fixed positive inlet flow, no wall force or elevation term, and piecewise-constant cell heating, define $G_0=\rho_0u_0$, $P_0=p_0+G_0u_0$, and $H_0=h_0+u_0^2/2$. The independent invariants are

$$
\rho_i u_i=G_0,\qquad p_i+\rho_i u_i^2=P_0,\qquad
H_i=H_0+\frac{\Delta z}{G_0}\left(\sum_{j<i}q_j+\tfrac12 q_i\right).
$$

The implemented momentum formula substitutes $G_0u_i$ for $\rho_i u_i^2$. The difference is $u_i(\rho_i u_i-G_0)$, so interpreting it as flux conservation depends on the separate mass check. The midpoint heat integral and signs agree with the actual steady producer. Pressure in bar is multiplied by $10^5$, kJ/kg by $10^3$, and MW/m³ by $10^6$. $q\Delta z$ is W/m² and $q\Delta z/G_0$ is J/kg. The kinetic term also has units J/kg. No cross-sectional area factor belongs in that expression.

The pressure residual divides by inlet **absolute** momentum flux. At 100 bar, tolerance $10^{-5}$ permits about 100 Pa, which is appreciable on the scale of some channel losses. The enthalpy denominator `max(1e5,H_expected)` sets a J/kg floor and depends on enthalpy datum. This is a mixed absolute/relative criterion on cumulative center values. It supplies neither an independent local face-energy residual nor a total source-power check against the declared run power. There is no outlet-face residual, EOS check at each recorded $(p,h)$, coordinate check, or validation of the equal-volume assumptions. On a fresh 100-cell steady profile the reported maximum relative mass, momentum and enthalpy residuals were $3.32\times10^{-12}$, $3.72\times10^{-16}$ and $1.32\times10^{-11}$.

**Two executed false acceptances.**

1. I doubled one center enthalpy in a passing 50-cell profile and set a different center enthalpy to NaN. `np.max` returned NaN and `NaN > tol` was false. The verdict was `ok=True`, with the NaN visible in the diagnostics. An unrelated bad cell can erase a finite violation in the same clause.
2. I submitted a two-cell unheated profile with `u_m_s=[4.0]`, $\rho_i=\rho_0/2$, $p_i=p_0+G_0(u_0-4)$ and $h_i=H_0-4^2/2$. NumPy broadcast the singleton velocity. **All three residuals were exactly zero** although the declared density was $501.36$ kg/m³ and the EOS at the recorded $(p,h)$ gave $1002.72$ kg/m³. This distinguishes the algebraic invariants from thermodynamic realizability.

Lines 59–81 assume compatible one-dimensional nonempty arrays, positive inlet flux, positive scales and finite data/tolerances. Empty input can raise during division or reduction, and zero/negative flow breaks the intended normalization. Equal lengths, finite quantities, admissibility and a well-defined grid are prerequisites for these numbers to be usable as a certificate. [Core verdict](cambridge1d/verify_certificates.py:59)

**Nozzle and table, lines 95–162.** The first check uses inlet-to-entry $\Delta H$ in MJ/kg. It correctly converts entry kJ/kg to J/kg before adding kinetic energy, then uses $10^{-6}$ for MJ/kg. Its $10^{-6}$ denominator floor is in MJ/kg. It tests the sign and magnitude of deposited heat for a positive deposit. Line 120 correctly converts bar to MPa by $0.1$ and steam mass percent to quality by $0.01$. The throat residual $|u/c-1|$ is an *absolute* Mach error. Lines 129–131 pass MPa and kJ/kg to IAPWS97 and compare two specific entropies in kJ/(kg K). The hard-coded 1% relative tolerance depends on the entropy datum. Equality of entropy differences is the physical invariant. Invalid property inputs may raise, and NaNs in quantities used solely by comparisons can pass.

The throat speed routine is shared with the nozzle producer. It tests the table against the selected convention, and the positive-control comparison alone cannot detect an error common to both. For an independent equilibrium check I held the calculated 50-cell throat entropy fixed and differenced density at $p(1\pm10^{-5})$ through the $p,s$ property interface. I obtained $c_s=242.5731$ m/s versus $u_*=242.5720$ m/s. The small difference is well within the declared sonic tolerance. The frozen and equilibrium acoustic laws represent different responses. Agreement with a frozen sonic speed at a point does not by itself establish equilibrium critical mass flux along the expansion. An unrecognized mode string falls through the helper to frozen acoustics. I reproduced that behavior with `"typo"`. The helper also assumes saturated two-phase constituents without validating the reported quality domain. [Sound-speed helper](cambridge1d/model.py:793)

The burnup calculation uses $E_\mathrm{dep}\,10^6/(E_f\,1.602176634\times10^{-13})$ in fissions/kg, then divides by inlet U-235 atoms/kg of **mixture** and multiplies by 100. This is single-pass fissions per incoming U-235 atom when the deposited energy equals the modeled energy release and all fissions are attributed to U-235. It counts fissions, not all isotope destruction by absorption. A static inventory divided into a fission rate has units s⁻¹ and would require a transit-time treatment. Energy escaping into the reflector, capture heating, or fission of another isotope breaks the isotope-specific inference from deposited heat alone. The auditor imports the same composition and energy constants as the producer. The 1D inventory helper uses an atom-enrichment argument. The 2D material builder takes a weight enrichment. Equal numeric inputs do not mean identical isotope fractions. At zero energy and nonzero declared yield the refusal message itself divides by zero. I reproduced `ZeroDivisionError` at line 147.

**What the nozzle verdict covers.** Only entry stagnation-energy rise, one throat Mach, entry-to-exit entropy and the conditional yield enter acceptance. The throat need not lie on the entry isentrope or have the same $H$. The three stations need not have the same $\rho u A$. Reported temperature, most quality information, throat/exit areas, exit velocity and nozzle thrust are not checked. I changed a passing generated nozzle exit to $u=-300{,}000$ m/s and $A=-1$ m² while retaining $(p,h)$. The verdict and all diagnostics stayed identical. An independent nozzle balance would evaluate $\rho u A,\ h+u^2/2,\ s$ at **all three stations**, with rounding allowances for a printed table. [Nozzle verdict](cambridge1d/verify_certificates.py:109)

**Published tables and suite, lines 185–248.** Using the printed values, the inlet-to-entry rise is $1.728625$ MJ/kg versus $1.67$ reported (3.510% relative). The reported throat gives Mach 1.23120 under equilibrium acoustics and 1.000043 under Wood frozen acoustics. The printed yield is 40.58 times the single-pass value under the assumptions above. The entry-to-exit entropy drift is $6.63\times10^{-4}$ relative. These reproduce the reported clause pattern. They identify inconsistencies under the declared interpretation. A ratio alone does not establish which step produced a discrepancy in the authors' calculation. In fact, the entry, throat and exit stagnation enthalpies *within Table V* are 1821.290, 1821.306 and 1821.226 kJ/kg, respectively. The energy mismatch is between inlet-to-entry rise and Table VI's deposit. [Kraus, Read and Shwageraus, Tables V–VI](https://doi.org/10.13182/NETS24-43974)

The suite hard-codes inlet conditions and dataset keys. It checks that the count of published-table refusals is three, without checking their identities. Its frozen-law test checks only that the sonic complaint disappears. The single planted root test has all samples far from the target on the same side. No positive root-history check for the selected steady solution is invoked. `assert` checks disappear under `python -O`. Lines 242–248 return individual verdicts without an aggregate cross-check binding core power, profile, nozzle entry and root-selected state. `AuditVerdict` is frozen only at the attribute level. Lists and dictionaries it holds remain mutable.

**Root trace, lines 165–182.** For a nonempty finite trace the effective acceptance rule is exactly $\min_i |k_i-1|\le\text{tol}_k$. If this holds, neither refusal can fire. If it fails, the residual refusal always fires. Thus the sign test only adds a *description* to some already-failing traces. Zero is counted as negative. A justified exact root can be reported separately from a strict two-sided bracket. The code never reads the power coordinate, continuity interval, solver convergence, or which point was returned. It silently discards choked or missing evaluations. Opposite signs separated by a failed branch or attached to the same power do not prove a bracket. Its default $0.004$ is 400 units of $10^{-5}\Delta k$, 40 times the steady root solver's default $10^{-4}$.

| Actual input $k$ values, in order | Actual verdict | Fact exposed |
|---|---|---|
| $[1.003]$ | pass | No negative side or exact root. |
| $[1.003,1.2]$ | pass | Last point is far outside tolerance. |
| $[1.003,0.99]$ at the same power | pass | There is no nonzero-width power interval. |
| $[1.02,0.98]$ | fail, residual only | A sign change alone cannot force acceptance. |
| $[\mathrm{NaN}]$ | pass | Both flags are false and the minimum residual is NaN. |
| $[1.0]$ | pass, `has_negative=1` | An exact hit is labeled as negative. |

A strict bracket requires valid distinct powers with opposite residual signs on a continuous branch. Convergence requires the returned state to meet the tolerance. An exact hit can be recorded separately if the chosen policy permits it. The current predicate verifies neither conjunction nor returned-state identity. [Root predicate](cambridge1d/verify_certificates.py:165)

## 3. Photon heating and steady hydraulic diagnostics

### OpenMC score normalization

**Lines 38–110.** The two cells cover the fuel and optional radial reflector with vacuum at the exterior and on both axial ends. With no reflector the exterior of the core is vacuum. Coordinates are in cm, density is in g/cm³, and temperatures are in K. These are uniform material cases. Toggling thermal scattering at a density threshold is a material-model assumption. It assigns a different bound-hydrogen treatment on either side of the threshold and does not resolve liquid and vapor volumes. The source's radial PDF proportional to $r$ is uniform in area over the seeded interior disk. The source seeds an eigenvalue iteration. The heating tallies estimate the converged eigenmode distribution. The defaults give 25 inactive and 95 active batches. The module reports no source-convergence diagnostic. [OpenMC eigenvalue method](https://docs.openmc.org/en/stable/methods/eigenvalue.html)

Let $F_c$ be mean core `fission` in fissions per source particle, $K_c$ mean core `kappa-fission` in eV per source particle, and $H_c,H_r$ the mean `heating` scores in the two cells, also in eV per source particle. They are integrated cell tallies. The default total-material nuclide bin includes all fissioning isotopes. A cell filter selects *where energy is deposited*. It imposes no condition on where the ancestor was produced. [OpenMC tally scores and normalization](https://docs.openmc.org/en/stable/usersguide/tallies.html)

| Lines | Computation | Meaning |
|---|---|---|
| 125–128 | $10^{-6}K_c/F_c$ | Mean recoverable fission-energy production per core fission, in MeV according to the data's fission Q values. |
| 128–134 | $10^{-6}H_c/F_c$, $10^{-6}H_r/F_c$ | Mean modeled heating in each region per core fission, in MeV. Using the same **core** fission denominator for reflector heat is correct. |
| 134, 146–147 | $H_c/(H_c+H_r)$, $H_r/(H_c+H_r)$ | Fractions conditional on deposition in the scored regions. For finite positive total heat the sum is one by algebra. A bare core can report a propellant share of one even with substantial escape. |
| 148 | $H_c/K_c$ | Core heating relative to core recoverable fission-energy production. This does not isolate photon leakage or the fraction of fission-born energy retained. |

There is **no missing volume, joule conversion, $\nu$, $k_\mathrm{eff}$, particle count, or source-rate multiplier** in these ratios. A conversion to absolute power would require a physical source normalization. `fission` counts reactions per source, while `nu-fission` would count neutron production and give a different denominator. The $10^{-6}$ is eV to MeV. It would be wrong to add `kappa-fission` to `heating` as another heat source. OpenMC 0.16 gets `kappa-fission` from the Q value of the fission cross section, weighted across reacting nuclides; `fission-q-recoverable` is a different score using energy-release data. [OpenMC scoring implementation](https://github.com/openmc-dev/openmc/blob/v0.16.0/src/tallies/tally_scoring.cpp) · [OpenMC tally definitions](https://docs.openmc.org/en/stable/usersguide/tallies.html)

For coupled neutron–photon transport, `heating` uses neutron heating data that move transported photon energy out of the local neutron term, plus modeled deposition by photons and charged particles. `heating-local` is the neutron-only local-photon-deposition convention. Adding it to the coupled total would double-count energy. With no particle filter the heating score covers relevant particle types. Filtering *only* neutrons on this tally would discard some deposition. OpenMC chooses a collision-compatible estimator for coupled heating. Its general warning about an unfiltered fission score does not imply a second photon fission count in the ordinary neutron/atomic-photon physics used here. OpenMC's default delayed-photon scaling also means that these tallies cannot be labeled prompt-gamma-only. Decay-product motion with the flowing fuel is outside this static calculation. [OpenMC energy deposition](https://docs.openmc.org/en/stable/methods/energy_deposition.html) · [OpenMC tally selection](https://github.com/openmc-dev/openmc/blob/v0.16.0/src/tallies/tally.cpp) · [Delayed-photon setting](https://docs.openmc.org/en/stable/io_formats/settings.html#delayed-photon-scaling)

**Energy closure and statistics.** $K_c-(H_c+H_r)$ need not equal escaping energy. Non-fission reactions, including capture, also release energy. Particles can carry energy across the vacuum boundary. A conservation residual needs consistent production and transported-energy accounting, including energy leakage, over the same modeled domain and source convention. No leakage-energy tally is present. Region-only total heating also cannot partition reflector heat by incoming prompt gamma, fast neutron, or a reaction in the reflector. In eigenvalue mode OpenMC 0.16 internally weights the non-fission part of neutron KERMA by $k_\mathrm{eff}$. Especially away from $k=1$, these estimates describe the code's eigenmode normalization. An externally driven experiment requires its own source model. This internal convention calls for no extra multiplicative correction to the tally ratios. [OpenMC neutron-heating implementation](https://github.com/openmc-dev/openmc/blob/v0.16.0/src/tallies/tally_scoring.cpp#L251-L289)

The use of a ratio of sample means is appropriate for these estimates but incurs finite-sample uncertainty and generally some ratio bias. Reporting `keff_std` says nothing about heating-ratio uncertainty. For $R=H/F$ the leading sampling variance is

$$
\operatorname{Var}(\hat R)\simeq
\frac{\operatorname{Var}(\hat H)+R^2\operatorname{Var}(\hat F)-2R\,\operatorname{Cov}(\hat H,\hat F)}
{F^2}.
$$

The variance terms are for the **means**, including batch dependence where relevant. Correlated batch records or independent replicated ratio estimates would distinguish small differences. The total-deposition shares also have correlated numerators.

I also executed lines 125–149 against synthetic tally arrays. With $F_c=0.4$ and $(K_c,H_c,H_r)=(80,60,8)$ million eV per source particle, the code returned $(200,150,20)$ MeV per core fission, deposited shares $(0.882353,0.117647)$ and a core-to-kappa ratio of $0.75$. With the same heat and zero fissions it still reported $6.0\times10^{31}$ MeV per fission.

Floors such as `max(1e-30,fiss_rate)` mask undefined zero/negative denominators and can produce arbitrary magnitudes. Zero total heating does not define a partition. The current statepoint indexing is consistent with the declared single filter bin, single total-material bin and score order. It relies on those positions. Score-name lookup and checks for finite positive denominators would bind the quantities more securely. [Tally postprocessing](transport2d/photon_and_stability.py:125)

**Lines 112–123, 135–149, 287–332.** `shutil.rmtree(work_dir)` deletes a caller-supplied existing tree. The procedure changes process-global working directory, restores it in `finally`, and opens the statepoint before restoring it. The statepoint has no explicit close/context manager. Concurrent runs sharing a process or a work path can interfere. The outer driver computes the entire 1D section, then writes and rewrites the same JSON after successive transport cases. Interruption can leave a partial set or a truncated file. The CLI creates the output parent. A direct function caller must supply an existing parent. The returned cases omit the fuel temperature, reflector thickness, tally uncertainties and nuclear-data identity. The suite mixes geometry, material state and reflector choice in several comparisons. Differences between those cases alone cannot attribute an effect to just one of the changed inputs. I did not invoke the destructive run-directory path.

### Steady pressure, power and nozzle sweeps

**Lines 152–186.** $h_{f,\mathrm{sat}}(p_0)-h(p_0,T_0)$ is the isobaric sensible enthalpy rise to saturated liquid at *inlet pressure*. J/kg to MJ/kg uses $10^{-6}$. Subtracting this value from $P/\dot m$ defines the remaining specific energy. The heat deposited downstream of first boiling requires a separate integral. Local saturation pressure, kinetic-energy change and a partially boiling onset cell distinguish the two. The independent heat-source mask sums whole cells with $x>10^{-6}$. Equal cell volumes make its ratio dimensionally correct. It includes superheated cells when the producer represents them as $x=1$. The producer's onset index instead looks for the first *wet* cell. The output places onset at that cell's left edge, and uses $L$ as a sentinel for no onset that meets the producer's criterion. The last-center steam quality is also labeled exit quality. At 100 bar the reported sensible fraction was 0.772688 and the power-mask fraction was 0.214360. Their sum, 0.987047, demonstrates empirically that these are different partitions. Zero total power would make the percentage expressions undefined. [Pressure decomposition](transport2d/photon_and_stability.py:157)

**Lines 188–205, 263–274.** The central differences compute changes in the *steady* $k(P,u)$, allowing the coupled heat and flow fields to readjust. They are not prompt feedback coefficients at a frozen density field. In the reported units $dk/d\mathrm{GW}=10^9\,dk/d\mathrm W$, $10^5\Delta k/\mathrm{MW}=100\,dk/d\mathrm{GW}$ and the per-velocity conversion is $10^5$. Exact reactivity sensitivities carry the additional $1/k^2$ factor. The logarithmic elasticity $-(u/P)k_u/k_P$ follows by differentiating $k(P_*(u),u)=1$, provided the root is simple and the local branch smooth. The power-denominator conversion to GW in line 273 is consistent. The default steps are finite ($\pm2\%$ of power and $\pm0.05$ m/s). The code does not test step dependence, branch changes or a near-zero $k_P$. The default 100-cell check reproduced $dk/dP=-0.0375932$ per GW and $-3.75932$ in $10^{-5}\Delta k$ per MW. The sampled reference returned $k=1.00005447$ within its stated search tolerance.

**Lines 207–240, 275–279.** For frictionless Rayleigh flow, $p_0-p_L=\bar G(u_L-u_0)$, with a positive pressure drop when the stream accelerates. The added Darcy term $f_D\sum(\Delta z/D)\rho u^2/2$ is positive for forward flow and has units Pa. Both drops are multiplied by $10^{-5}$ for bar. As in the dynamics, the friction loss is postprocessed on a frictionless steady profile. The acceleration drop uses the **last cell center** even though the model supplies an outlet face. The output labels last-center $u$ and $x$ as exit values. The use of fixed numerical inlet pressure and diameter agrees with the local fixed-spec call, though those constants are duplicated.

The grid does not include exactly 2 m/s. The reported secant is centered on 1.960526 m/s, using 1.757895 and 2.163158 m/s. I reran the complete static 1D analysis and evaluated the pressure drop on finer symmetric velocity intervals around 2 m/s.

| Evaluation | $d\Delta p/du$ in bar/(m/s) |
|---|---:|
| Original grid, last-center pressure | $-0.205942$ |
| Centered at 2, $\delta u=\pm0.050$ m/s, outlet face | $-0.218900$ |
| Centered at 2, $\delta u=\pm0.025$ m/s, outlet face | $-0.218904$ |
| Same fine interval, original last-center pressure | $-0.218901$ |

All 20 original grid points were unchoked. The roughly 5.9% difference in magnitude here is predominantly the velocity stencil. In other cases filtering choked points first can bridge disconnected branches. The endpoint fallback uses the secant across the *whole surviving range*. Zero surviving points break `argmin` and a single point gives a zero denominator. Only `RayleighChokingError` is caught in the sweep. Property or nozzle failures in the other sweeps can terminate the analysis. Returned finite states are not systematically checked for convergence by the module.

The static excursion criterion compares the slope of channel pressure **demand** with that of external pressure **supply**. With a flat supply curve, a negative channel slope has the stated local interpretation. A different pump, plenum or inlet characteristic can change the outcome. The Boolean does not establish oscillatory stability. The header advertises a minimum inlet-orifice coefficient, but this function returns a slope and a flag. It never calculates that coefficient. [Static stability experiment and slope criterion](https://www.sciencedirect.com/science/article/pii/S0017931024009323)

**Lines 242–261, 280–284.** The relation $G_*=\dot m_s/A_{*,s}$ gives the mass capacity of a fixed area as $A_{*,0}\dot m_s/A_{*,s}$. Here each steady sample fixes inlet pressure, temperature, velocity and area, hence $\dot m_s=\dot m_0$ and the code's use of base mass flow is valid. The units are kg/(m² s) and kg/s. The modeled nozzle sees the Rayleigh *outlet* pressure, enthalpy and velocity, all of which change with power. The stated 100 bar is the channel inlet setting. The sweep follows steady states at fixed feed conditions, so changes in nozzle entry pressure contribute to its slope. The five-point output contains capacity samples and no evaluated derivative. The `Isp_hem_s` field comes from the separately solved nozzle with the area required to pass each sample's original mass flow. It is not recomputed for a self-consistent fixed-throat operating flow. The heat partition is also not fed back into the 1D calculation. The two sections of the JSON describe separate models. [Fixed-area postprocessing](transport2d/photon_and_stability.py:242)

## Scope of the evidence

The numerical checks used Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, CoolProp 8.1.0 and iapws 1.5.5. I ran the actual dynamic driver at 25, 50 and 100 cells, the direct matrix comparison and the single-row inertia test at 50 cells, the 100-cell static 1D function, and the certificate predicates on both generated and deliberately inconsistent inputs. The audit of the static function loaded its source directly because package initialization imports OpenMC even when only the 1D function is requested. The photon analysis is an audit of tally definitions, normalization and OpenMC 0.16.0 implementation. I did not generate transport histories or verify measured MeV/fission values from a statepoint. No repository files were edited, and no files under `~/paperbin` were accessed.

The reproduced two-pass spectrum, steady conservation residuals, table discrepancies and score units can be used under their stated assumptions. The negative spectral abscissa in the constant-exit-pressure model cannot support a physical stability claim with the demonstrated inertia and grid dependence. Likewise, a successful certificate cannot establish thermodynamic realizability, a bracketed returned root, or a global transport energy balance.

