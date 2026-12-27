# PC-012756 · What heat of transport would give 2.5-fold deuterium permeation through 316L?

## 1. Conditional result

**A 2.5-fold ratio can require either sign of the heat of transport.** The sign depends on the reference temperature, face temperatures and material parameters. For example, consider a 1 mm wall at **270/330 °C** (cold/hot), with the hot face loaded at 10⁴ Pa, zero downstream pressure and the Forcey bulk parameters. Relative to an isothermal wall at 270 °C, the diffusion-limited calculation needs $Q^{\ast}=+2.22$ kJ/mol. With matched oxidised surfaces the ratio is already 3.0515 at $Q^{\ast}=0$, and the root is **−6.53 kJ/mol**. Changing just the isothermal reference to 300 °C gives **+28.46 kJ/mol** for the same oxidised case.

Throughout, positive $Q^{\ast}$ drives the **thermal contribution** from hot to cold. I use 2.5 as an exact numerical target for an approximate reported enhancement. For a given loading direction I calculate
$$
\mathcal E_r(Q^{\ast}) =
\frac{J(T_0,T_d,p_1,p_2;Q^{\ast})}{J(T_r,T_r,p_1,p_2;Q^{\ast})},
\qquad T_r\in\{T_c,\bar T,T_h\},\quad \bar T=(T_c+T_h)/2 .
$$
Each denominator uses the same wall, gas pressures and material laws, with **both** faces at $T_r$. The isothermal flux is independent of $Q^{\ast}$. The mean is the arithmetic mean of the face temperatures. Temperature pairs are always written **cold/hot**, irrespective of loading.

For hot loading the table gives the constant $Q^{\ast}$ in **kJ/mol** for $\mathcal E_r=2.5$ at $p_2=0$ and a 60 K drop. DLR denotes the diffusion-limited regime with surface equilibrium. Ox denotes finite oxidised surface rates matched separately to each bulk (§4.1).

| Cold/hot (°C) | Cases | Cold reference | Mean reference | Hot reference |
|---|---|---:|---:|---:|
| 210/270 | DLR | **−11.3 to +4.4** | +52.3 to +64.0 | +132.5 to +138.9 |
| 210/270 | Ox | −11.54 to +4.49 | +17.47 to +39.78 | +100.15 to +117.58 (6 of 12) |
| 270/330 | DLR | +2.2 to +18.7 | +70.2 to +82.4 | **+153.4 to +159.8** |
| 270/330 | Ox | **−7.58 to +11.37** | +25.73 to +52.17 | +114.49 to +127.93 (6 of 12) |
| 340/400 | DLR | **+22.2 to +39.6** | +94.7 to +107.3 | +180.6 to +187.0 |
| 340/400 | Ox | −0.87 to +21.83 | +38.92 to +69.32 | +133.34 to +155.32 (6 of 12) |

The table shows the smallest and largest roots in $[-300,+400]$ kJ/mol across four bulk parameter sets. Ox uses three discrete upstream pressures, 10², 10⁴ and 10⁵ Pa. Each Ox hot-reference interval covers only the six cases that attain the target. The ranges describe this grid only. The DLR ratios at $p_2=0$ are independent of $p_1>0$. At 270/330 °C all four DLR roots for each reference are positive. On the Ox grid at that pair, only Forcey has negative cold-reference roots, at all three pressures. All mean-reference roots and all attained hot-reference roots there are positive (§5.1). Loading the cold face reverses the dependence on $Q^{\ast}$ (§§3.4, 5.2).

![Cold-reference heats for each bulk. The negative cases include all three oxidised Forcey pressures at 270/330 °C and three diffusion-limited bulks at 210/270 °C.](results/cold_reference_sign.png)

The shaded region marks negative heats. The diamonds show the same 270/330 °C DLR values in both panels. The left panel changes the surface regime and pressure at fixed face temperatures. The right panel changes the face temperatures at fixed 60 K separation in DLR.

**Scope.** This is a partial answer concerning model sensitivity. The calculations do not fit individual combined-gradient or isolated-gradient measurements. In the matched model at equal positive pressures the sign of the net flux in the thermal-gradient experiment is set by $Q^{\ast}+E_S$, where $E_S$ is the solution enthalpy. Thus even a negative $Q^{\ast}$ can give net hot-to-cold flux in that test. The measured $Q^{\ast}$ of the specimens, the accuracy of the predicted fluxes and agreement between the two experiments remain open.

## 2. What the reported enhancement compares

[Tijssen, *Fusion Engineering and Design* 220, 115351 (2025), §4.2, p. 8](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-CP2516.PDF#page=12) (page 12 of the combined PDF, reference 58) describes roughly 2.5-fold permeation at about 60 °C/mm with the **heated side** at 270–400 °C. The discussion continues that “cooling seems to enhance the permeation, contrary to what may be expected from the theoretical dependency of permeation on temperature”.

Cooling one face while maintaining the heated face would naturally invite comparison with a wall initially isothermal at the **heated-side temperature**. Under this reading with the hot face loaded at 330 °C and the other at 270 °C, the DLR ratio at zero Soret coupling is only 0.548–0.594 against 330 °C. Raising this ratio to 2.5 needs about **+153 to +160 kJ/mol**. Against 270 °C the corresponding zero-coupling ratios are already 1.990–2.432. The cooling remark suggests the first comparison but leaves the denominator and gas-loading direction unspecified. I retain all three references and both directions.

For the 1 mm wall I take $T_c=T_h-60$ K, so the heated-side endpoints give **210/270** and **340/400 °C**. These are model scenarios. The earlier 270/330 and 330/390 °C pairs are interior examples. The retained 400/460 °C pair is a sensitivity check **outside** the review's heated-side range.

The [Malo et al. 2017 publication summary and excerpts](https://www.sciencedirect.com/science/article/abs/pii/S0920379617300224) describe annealed, polished 1 mm 316L, a broad test range of 300–500 °C and about 1 bar of D₂, and report a permeability increase of roughly 150%. That broad range and Tijssen's heated-side interval are distinct descriptions. I do not assign each trial the same ratio, or infer in-service surface rates from initial polishing. At equal thickness and pressure drop, a permeability based on the usual common pressure factor has the same ratio as the flux. The calculations explicitly target a **flux ratio**. The 10⁵ Pa cases correspond to the approximate 1 bar scale. Lower pressures probe surface limitation.

The [Malo et al. 2025 abstract and data statement](https://www.sciencedirect.com/science/article/pii/S0022311525000248) describe isolated thermal driving in 316L and Eurofer97-3 over 0.1–1000 mbar (10–10⁵ Pa), 300–500 °C and gradients up to 100 °C/mm, with data available on request. I use the summaries for context. No run-by-run measurements from either paper enter the inversions. In particular, equal pressure below is a specified model test, without assuming it reproduces every step of the isolation protocol.

## 3. Flux model and inversion

### 3.1 Wall and boundary conditions

The coordinate $x$ runs from the gas-loaded face $0$ to face $d$ with $d=10^{-3}$ m. The D₂ partial pressures are $p_0=p_1$ and $p_d=p_2$. HC means $(T_0,T_d)=(T_h,T_c)$, CH means $(T_c,T_h)$. Positive $J$ points from $0$ to $d$. The labels specify loading even if flux reverses. Temperatures in equations are in kelvin, energies in J/mol unless labelled otherwise, and $C$ and $J$ count moles of D atoms per m³ and per m² per second, respectively.

Following the dilute, stress-free flux convention in [Long et al., comparison following Eq. (6)](https://arxiv.org/pdf/2508.05327v2), the steady model is
$$
J=-D(T)\left(\frac{dC}{dx}+\frac{Q^{\ast} C}{RT^2}\frac{dT}{dx}\right),
\qquad \frac{dJ}{dx}=0,\qquad
J=k_{d,0}p_0-k_{r,0}C_0^2=k_{r,d}C_d^2-k_{d,d}p_d .
$$
Here $R=8.31446261815324$ J mol⁻¹ K⁻¹. The parameters obey $D=D_0 e^{-E_D/(RT)}$, $S=K_S=S_0 e^{-E_S/(RT)}$, $P=DS$. The finite surface model uses local dissociation/uptake rates $k_d$ and recombination rates $k_r$ with $k_d/k_r=S^2$. The thermal term includes $C$ so both terms inside the parentheses have concentration-gradient units.

The main calculations use steady conduction without internal sources. For solid 316L take $k(T)=k_0+k_1T=9.248+0.01571T$ in W m⁻¹ K⁻¹ ([Kim, ANL-75-55, Eq. (30), p. 18](https://www.osti.gov/servlets/purl/4152287)). With $\xi=x/d$, $K(T)=k_0T+k_1T^2/2$, and $\bar k=k(\bar T)$, constant heat flux gives
$$
K(T(\xi))=(1-\xi)K(T_0)+\xi K(T_d),\qquad
d\xi=\frac{k(T)\,dT}{\bar k(T_d-T_0)}
$$
for unequal face temperatures. A constant conductivity gives a linear profile. The isothermal case uses $T(x)=T_r$ directly.

### 3.2 Steady solution

Let $\psi$ be any primitive of $Q^{\ast}(T)/(RT^2)$. For constant $Q^{\ast}$ choose $\psi=-Q^{\ast}/(RT)$. Since $(C e^\psi)'=-Je^\psi/D$ with the derivative taken along $x$,
$$
\mathcal R_b=\int_0^d\frac{e^{\psi(T(x))}}{D(T(x))}\,dx,\qquad
J\mathcal R_b=C_0 e^{\psi_0}-C_d e^{\psi_d},
\qquad C(x)=e^{-\psi(T(x))}\left(C_0 e^{\psi_0}-J\int_0^x\frac{e^\psi}{D}\,dx'\right).
$$
For linear $T$ and constant $Q^{\ast}$ put $A=(E_D-Q^{\ast})/R$. An alternative expression for the resistance is
$$
\mathcal R_b=\frac{d}{D_0(T_d-T_0)}
\left[ T e^{A/T}-A\,\mathrm{Ei}(A/T)\right]_{T_0}^{T_d}.
$$
The $A=0$ limit is $d/D_0$. The computation uses 64-point Gauss–Legendre quadrature with the conduction weight in §3.1.

Eliminating the nonnegative face concentrations gives a single equation
$$
g(J)=J\mathcal R_b-e^{\psi_0}S(T_0)\sqrt{p_0-J/k_{d,0}}
                  +e^{\psi_d}S(T_d)\sqrt{p_d+J/k_{d,d}}=0 .
$$
For positive finite rates, positive finite bulk resistance and nonnegative pressures the admissible interval is $[-k_{d,d}p_d,k_{d,0}p_0]$. The function is continuous and strictly increasing there, nonpositive at the lower end and nonnegative at the upper end. This gives a unique steady flux, including zero for two evacuated faces. For a face held in equilibrium use $C_i=S(T_i)\sqrt{p_i}$ directly.

Write $W_i=e^{\psi_i}S(T_i)/(\mathcal R_b k_{d,i}\sqrt{p_1})$ for $p_1>0$. Isothermally, $W_{\rm iso}(T)=P(T)/(d k_d(T)\sqrt{p_1})=\sqrt{p^\star(T)/p_1}$, with $p^\star(T)=[P(T)/(d k_d(T))]^2$. Small $W$ corresponds to fast surfaces and large $W$ to appreciable surface limitation.

### 3.3 Limiting regimes and isolated thermal driving

In DLR,
$$
J_{\rm DLR}=\frac{e^{\psi_0}S(T_0)\sqrt{p_0}-e^{\psi_d}S(T_d)\sqrt{p_d}}{\mathcal R_b},
\qquad
J_{\rm iso,DLR}(T_r)=\frac{P(T_r)}{d}(\sqrt{p_1}-\sqrt{p_2}).
$$
In the surface-limited regime (SLR limit), dropping the resistance term in $g$ and squaring the equality of nonnegative terms gives
$$
J_{\rm SLR}=\frac{k_{d,0}p_0-\alpha k_{d,d}p_d}{1+\alpha},
\qquad \alpha=\frac{k_{r,0}}{k_{r,d}}e^{2(\psi_d-\psi_0)}.
$$
For identical surface laws, isothermal SLR gives $k_d(T_r)(p_1-p_2)/2$. At $p_2=0$, HC has a limiting enhancement of 2 against $T_h$ as $Q^{\ast}\to+\infty$ **in pure SLR**. Finite bulk resistance also changes the isothermal denominator, so that ceiling need not apply at intermediate $W$.

For a temperature pair with $T_h>T_c$, define
$$
\Delta_u=T_c^{-1}-T_h^{-1}>0,\qquad
\beta=\exp[(E_S+Q^{\ast})\Delta_u/R].
$$
At $p_1=p_2=p>0$, the sign of $J$ with the hot face at $x=0$ is the sign of $\beta-1$ by $g(0)$. Thus the crossover is **$Q^{\ast}=-E_S$**, including unequal surface speeds if both faces obey the same equilibrium law. Equal gas pressures allow different equilibrium dissolved concentrations. This is why zero $Q^{\ast}$ need not mean zero net flux. More generally, for a zero-flux pair of positive pressures,
$$
\frac{p_c}{p_h}=\beta^2,\qquad
Q^{\ast}=\frac{R}{2\Delta_u}\ln(p_c/p_h)-E_S .
$$
Here $p_c,p_h$ are indexed by temperature. For variable $Q^{\ast}(T)$ replace $(E_S+Q^{\ast})\Delta_u/R$ in $\ln\beta$ by $\ln[S(T_h)/S(T_c)]+\int_{T_c}^{T_h}Q^{\ast}(T)/(RT^2)\,dT$.

### 3.4 Why an inversion can be negative or have no root in the search interval

For $p_1=p>0$, $p_2=0$ define $B_i=k_d(T_i)p$, $L=P(T_0)\sqrt p/d$, $u(\xi)=1/T(\xi)-1/T_0$ and $u_d=u(1)$. Dividing the flux equation by $e^{\psi_0}S(T_0)\sqrt p$ gives
$$
F(J,Q^{\ast})=
\frac{J}{L}\int_0^1 e^{(E_D-Q^{\ast})u(\xi)/R}\,d\xi
+e^{-(E_S+Q^{\ast})u_d/R}\sqrt{J/B_d}
-\sqrt{1-J/B_0}=0 .
$$
In DLR use $1/B_i=0$. In pure SLR omit the integral term. For HC, $u(\xi)>0$ away from the inlet. At fixed $J>0$, $F$ decreases strictly with $Q^{\ast}$, and at fixed $Q^{\ast}$ it increases strictly with $J$. Thus the root $J$ and the ratio $\mathcal E_r$ increase strictly with $Q^{\ast}$. For CH the signs of $u$ and the dependence of the ratio on $Q^{\ast}$ reverse. In particular, **for HC a root is negative exactly when the zero-Soret ratio exceeds 2.5**, provided the root is in the interval.

For HC in DLR against $T_h$, $\mathcal E_h$ is the reciprocal of the integral in $F$. It equals 1 at $Q^{\ast}=E_D$ and exceeds 1 only for $Q^{\ast}>E_D$. This condition is specific to that reference, regime and loading.

The code tests **[−300, +400] kJ/mol** for each inversion. For finite kinetics Brent's method solves $g(J)=0$ on the physical flux interval. When the endpoint ratios bracket 2.5, a second Brent solve in $Q^{\ast}$ uses absolute tolerance $10^{-10}$ kJ/mol and relative tolerance $10^{-13}$. The maximum in the bracket is at +400 for HC and −300 for CH. A dash in the tables or `no_root_in_range` in the CSV means the endpoint ratios exclude 2.5. It makes no extrapolation in $Q^{\ast}$. For finite rates $J\le B_0$ also gives $\mathcal E_r\le B_0/J_{\rm iso}(T_r)$. [The audit table](results/inversion_checks.csv) records both endpoints, the rate bound, absolute fluxes and errors after reinserting the printed roots. An out-of-bracket target and a failed numerical solve are handled separately. A solver failure raises an error.

[An independent check](CERTIFICATE.md) recomputes all 600 inversions using the normalized equation, Simpson quadrature in position and bisection. For the 351 reported roots the largest absolute error in the ratio is $5.01\times10^{-10}$. For the other 249 entries, outward-rounded bounds certify the exclusions. The inlet bound suffices in 220 cases and a lower sum for the resistance integral in the other 29.

## 4. Inputs and numerical checks

### 4.1 Material parameters and extrapolation

The calculations retain the four submitted parameter sets. These inputs are from [the archived 316L file of h-transport-materials (HTM)](https://github.com/IAEA-NDS/h-transport-materials/blob/6cc3b71451bcb5f2872faa84b3b36459e0eb83c8/h_transport_materials/property_database/steel_316L/steel_316L.py), before isotope scaling. Energies are in kJ/mol, $D_0$ in m²/s and $S_0$ in $\mathrm{mol\,m^{-3}\,Pa^{-1/2}}$. The names below label these specific parameter choices.

| Bulk set | Isotope | $D_0$ | $E_D$ | $S_0$ | $E_S$ | Range and origin |
|---|---|---:|---:|---:|---:|---|
| `houben_2019` | D | 6.00×10⁻⁷ | 51.00 | 0.1000 | 7.00 | 400–500 °C for $D,S$ |
| `reiter_1996` | H | 3.70×10⁻⁷ | 51.90 | 0.8209 | 13.10 | 500–1200 K, compilation |
| `forcey_1988` | H | 3.82×10⁻⁷ | 45.50 | 1.5000 | 18.51 | 250–600 °C, printed law |
| `xiukui_1989` | H | 4.79×10⁻⁷ | 51.59 | 0.8142 | 12.47 | 200–430 °C, $S=P/D$ |

The solver retains the unrounded $S_0$ values $46.4/56.52$ (Reiter, converted from an atomic fraction using the metal molar density) and $3.90/4.79$ (Xiukui). It uses $D_0 S_0$ for the permeability prefactor. Its ratio to the separately tabulated prefactor is 0.750 for Houben and **3.183 for Forcey**. A [subsequent HTM revision](https://github.com/IAEA-NDS/h-transport-materials/commit/f54e65ae69ba7f39b94d93a91598438823b0b9f0) flags the discrepancy between the printed Forcey solubility and the plotted data. I use the printed parameters throughout the four-set comparison. The Forcey result is a counterexample within that model. It is sensitive to the choice of solubility through both the equilibrium concentrations and the surface kinetics.

For the Perujo tritium data (`perujo_low_1996`, 450–620 K), $k_r=k_{r0}e^{-E_{k_r}/(RT)}$. Before scaling, $(k_{r0},E_{k_r})$ is $(5.5\times10^{-6},41.2)$ for oxidised surfaces and $(6.8\times10^{-3},20.4)$ for clean surfaces, with $k_{r0}$ in m⁴ mol⁻¹ s⁻¹ and energies in kJ/mol. The standard calculations multiply the H diffusivity prefactors by $\sqrt{m_H/m_D}$ and tritium recombination prefactors by $\sqrt{m_T/m_D}$, leaving $S$ fixed. The solver uses isotope masses 1.007825, 2.014102 and 3.016049 in atomic mass units. This classical scaling is an assumption (see Tijssen §2.3).

On **each** face, keep the scaled $k_r(T)$ and set
$$
k_d(T)=k_r(T)\,S(T)^2
\quad\Longrightarrow\quad
k_{d0}=k_{r0} S_0^2,\qquad E_{k_d}=E_{k_r}+2E_S .
$$
Thus each bulk has its own absorption law. [The parameter table](results/htm_parameters.csv) also records the original dissociation coefficients for comparison. The paired rates are not independent measurements on the Malo samples. Extrapolation is especially relevant at **210 °C** (483.15 K), below the Houben, Reiter and Forcey bulk ranges. At **400 °C** (673.15 K) the surface fit is extrapolated. Even the 270/330 °C example extrapolates Houben $D,S$.

### 4.2 Numerical accuracy

The steady calculation and the transient check solve the same physical model by different numerical methods. A centered, cell-based finite-volume scheme discretizes the original flux, solves the two surface quadratics at each step and advances $\partial_t C=-\partial_x J$ with BDF from an initially empty wall. The following [grid study](results/pde_convergence.csv) gives relative exit-flux errors against the steady solution for Houben at 270/330 °C. The upstream pressure is 10⁴ Pa and $p_2=0$ except in the equal-pressure row. The thermal profile is linear or uses Kim's conductivity. The order is $\log_2(e_{400}/e_{800})$.

| Loading and $Q^{\ast}$ (kJ/mol) | Profile | 50 cells | 200 | 400 | 800 | Order |
|---|---|---:|---:|---:|---:|---:|
| HC, DLR, +30 | Linear | 4.98×10⁻⁵ | 3.12×10⁻⁶ | 7.80×10⁻⁷ | 1.95×10⁻⁷ | 2.00 |
| HC, Ox, +30 | Linear | 1.98×10⁻⁷ | 1.63×10⁻⁸ | 4.23×10⁻⁹ | 1.08×10⁻⁹ | 1.97 |
| CH, Ox, −20 | Kim | 3.34×10⁻⁶ | 2.08×10⁻⁷ | 5.21×10⁻⁸ | 1.30×10⁻⁸ | 2.00 |
| Equal pressures, hot at $x=0$, Ox, +20 | Kim | 1.38×10⁻⁶ | 8.32×10⁻⁸ | 2.07×10⁻⁸ | 5.15×10⁻⁹ | 2.00 |

With $\tau_D=d^2/D(\bar T)$, the final times are $3\tau_D$ for DLR and $120\tau_D$ for Ox. The [time study](results/pde_time_convergence.csv) separates time integration tolerance (centered, 400 cells) from run duration (Scharfetter–Gummel, 200 cells). For HC, Ox, +30, the latter error drops from about 0.377 at $3\tau_D$ to $3.21\times10^{-6}$ at $20\tau_D$ and about $3.39\times10^{-7}$ by $40\tau_D$. An isothermal DLR time-lag check at 300 °C gives 12,347 s to the nearest second, compared with $d^2/(6D)=12{,}346.57$ s. The [summary](results/summary.json) also checks the linear-profile integral, limiting fluxes, loading asymmetries and equal-pressure crossover. **Numerical agreement does not quantify experimental error.**

![Exit-flux convergence and the approach to steady flux for the two loading directions](results/fig1_verification_convergence.png)

## 5. Inversion results and interpretation

### 5.1 All four bulk sets with oxidised surfaces

The table is for **hot loading at 330 °C**, a 270 °C downstream face and $p_2=0$. All $Q^{\ast}$ entries are in **kJ/mol**. $\mathcal E_c(0)$ is the ratio with the Soret term switched off. The last column gives the maximum hot-reference ratio in the search interval, evaluated at $Q^{\ast}=+400$ kJ/mol. The [inversions](results/qstar_2p5x_inversion.csv) include the zero-coupling ratios for every reference and the CH results too.

| Bulk | $p_1$ (Pa) | $\mathcal E_c(0)$ | $Q^{\ast}$ vs cold | vs mean | vs hot | $\mathcal E_h(+400)$ |
|---|---:|---:|---:|---:|---:|---:|
| Houben | 10² | 1.9352 | +8.71 | +40.31 | — | 2.028 |
| Houben | 10⁴ | 1.9057 | +9.76 | +42.14 | — | 2.275 |
| Houben | 10⁵ | 1.8758 | +11.37 | +45.93 | +127.93 | 2.844 |
| Reiter | 10² | 2.4779 | +0.30 | +33.50 | — | 2.184 |
| Reiter | 10⁴ | 2.3031 | +3.42 | +43.51 | +114.49 | 3.669 |
| Reiter | 10⁵ | 2.2523 | +5.22 | +52.17 | +120.30 | 5.775 |
| Forcey | 10² | **3.2001** | **−7.58** | +25.73 | — | 2.031 |
| Forcey | 10⁴ | **3.0515** | **−6.53** | +28.46 | — | 2.308 |
| Forcey | 10⁵ | **2.8500** | **−4.79** | +33.22 | +120.58 | 2.941 |
| Xiukui | 10² | 2.4213 | +1.06 | +33.92 | — | 2.150 |
| Xiukui | 10⁴ | 2.2647 | +4.02 | +42.78 | +115.50 | 3.397 |
| Xiukui | 10⁵ | 2.2109 | +5.98 | +51.26 | +118.21 | 5.381 |

The next table groups the same results first by bulk across three pressures, then by pressure across four bulk sets. Each range in kJ/mol includes only attained roots.

| Group | Cold reference | Mean reference | Hot reference | Hot roots |
|---|---:|---:|---:|---:|
| Houben | +8.71 to +11.37 | +40.31 to +45.93 | +127.93 | 1/3 |
| Reiter | +0.30 to +5.22 | +33.50 to +52.17 | +114.49 to +120.30 | 2/3 |
| Forcey | −7.58 to −4.79 | +25.73 to +33.22 | +120.58 | 1/3 |
| Xiukui | +1.06 to +5.98 | +33.92 to +51.26 | +115.50 to +118.21 | 2/3 |
| 10² Pa | −7.58 to +8.71 | +25.73 to +40.31 | — | 0/4 |
| 10⁴ Pa | −6.53 to +9.76 | +28.46 to +43.51 | +114.49 to +115.50 | 2/4 |
| 10⁵ Pa | −4.79 to +11.37 | +33.22 to +52.17 | +118.21 to +127.93 | 4/4 |

The six missing HC roots against $T_h$ have a simple physical check. At 10² Pa the four bounds $k_d(T_h)p_1/J_{\rm iso}(T_h)$ are about 2.028, 2.185, 2.031 and 2.151 in table order. At 10⁴ Pa they are 2.277 for Houben and 2.310 for Forcey. All six bounds are below 2.5. These inlet rates are too low even before accounting for recombination on the loaded side. In general the dashes concern only the specified search interval (§3.4).

**Why the sign changes for Forcey.** At 10⁴ Pa and $Q^{\ast}=0$, the DLR calculation gives $J_{\rm HC}=68.89$ and $J_{\rm iso}(T_c)=28.32$ nmol m⁻² s⁻¹. With oxidised kinetics the same fluxes fall to 6.234 and 2.043 nmol m⁻² s⁻¹. The isothermal flux falls by a larger factor, so the ratio rises from 2.4325 to 3.0515 and crosses the target. By §3.4 the heat needed to bring this higher ratio back to 2.5 is negative.

**Houben controls.** At 10⁴ Pa, retaining unscaled tritium rates before matching gives +9.57 and +41.77 kJ/mol against cold and mean. Doubling both matched rates gives +10.62 and +44.02. For the clean Houben case at 10² Pa the cold, mean and hot roots are +18.54, +80.65 and +155.41. The pure Houben SLR limit gives +8.57 and +40.11 against cold and mean, with the hot-reference ceiling of 2.

### 5.2 Temperature endpoints and reversing the loading

For hot loading in DLR, the cold-reference heat changes sign for three of the four bulk sets between the two heated-side endpoints. The two columns in each pair give the HC enhancement at $Q^{\ast}=0$ and the HC heat in kJ/mol giving 2.5. The Forcey DLR baseline at 210/270 °C already exceeds 3. At 340/400 °C even the largest DLR cold-reference baseline is only about 2.04. The positive DLR roots at this upper endpoint do not extend to the full Ox grid. For example, Forcey with Ox at 10² Pa gives a baseline of 2.551 and a root of −0.87 kJ/mol.

| Bulk | 210/270 ratio | $Q^{\ast}$ | 270/330 ratio | $Q^{\ast}$ | 340/400 ratio | $Q^{\ast}$ |
|---|---:|---:|---:|---:|---:|---:|
| Houben | 2.330 | +4.36 | 1.990 | +18.70 | 1.738 | +39.56 |
| Reiter | 2.784 | −6.51 | 2.295 | +6.85 | 1.947 | +26.65 |
| Forcey | 3.003 | −11.28 | 2.432 | +2.22 | 2.035 | +22.17 |
| Xiukui | 2.726 | −5.27 | 2.257 | +8.22 | 1.921 | +28.17 |

For **cold loading** the thermal term for positive $Q^{\ast}$ opposes the concentration-driven flux when $p_2=0$. The table gives the CH roots for the same DLR ensemble. Dashes indicate exclusions in the search interval.

| Cold/hot (°C) | CH vs cold (kJ/mol) | CH vs mean (kJ/mol) | CH vs hot |
|---|---:|---:|---:|
| 210/270 | −30.5 to −24.1 | −163.4 to −140.8 | — |
| 270/330 | −49.9 to −43.5 | −172.8 to −152.6 | — |
| 340/400 | −75.4 to −69.0 | −191.2 to −172.7 | — |

At 270/330 °C with Ox and CH loading, none of the 10² Pa cases reaches 2.5 in the bracket. At 10⁴ Pa the cold-reference roots are −38.72 for Reiter and −42.35 for Xiukui. At 10⁵ Pa all four have cold-reference roots (−73.08 to −30.51 kJ/mol) and two have mean-reference roots (Reiter −198.95, Xiukui −240.77). There is no CH hot-reference root in that grid and search interval. All cases, including the additional 330/390 and 400/460 °C pairs, are in [the comparison table](results/qstar_2p5x_inversion.csv).

![DLR enhancement for hot and cold loading at 270/330 °C, with Houben lines and four-set envelopes](results/fig2_enhancement_vs_qstar_refs.png)

### 5.3 Surface exchange and comparison with a thermal-only test

At the same temperature pair the gas pressure can change the surface contribution substantially. At 300 °C the [transition pressures](results/transition_pressures.csv) for Houben are about $2.60\times10^{-5}$ Pa (clean) and $2.45\times10^5$ Pa (oxidised). For the latter, $W_{\rm iso}$ decreases from about 49.5 to 1.57 between 10² and 10⁵ Pa. The oxidised Reiter value of $p^\star$ is only $6.14\times10^3$ Pa at 300 °C. The choice of bulk therefore matters even with the same recombination law.

![Pressure dependence of the isothermal permeation number and the hot-loaded ratio for the Houben example](results/fig5_pressure_regime_sweep.png)

For $p_2=0$, identical face laws and temperature profiles related by spatial reflection, the bulk resistance is unchanged on reversing the loading. Section 3.3 gives
$$
J_{\rm HC}/J_{\rm CH}=\beta\ \text{in DLR},\qquad
J_{\rm HC}/J_{\rm CH}=\beta^2\ \text{in SLR}.
$$
Inverting a surface-limited asymmetry as if the wall were diffusion-limited thus gives $Q_{\rm app}^{\ast}=2Q^{\ast}+E_S$. Conversely, if both matched rates are taken to zero together at fixed bulk properties, the *signed* equal-pressure flux tends to zero. A DLR inversion of this flux tends to $-E_S$, the simple zero of the signed DLR flux in §3.3. The limiting biases are $+(Q^{\ast}+E_S)$ and $-(Q^{\ast}+E_S)$ respectively. A zero-flux pressure-ratio inversion under the matching assumption avoids this dependence on the absolute rate scale.

These limiting expressions need not bound the intermediate case. For example, take $Q^{\ast}=-E_S$ so both limiting asymmetries are 1 and let $B_h>B_c$, with $B_i=k_d(T_i)p_1$. For either finite-resistance solution $0<J<B_c B_h/(B_c+B_h)$ by §3.2. For a trial flux in this interval put $z=J/B_h<y=J/B_c$, so $z+y<1$. The function $h(v)=\sqrt{1-v}+\sqrt v$ increases up to $1/2$ and is symmetric about it, giving $h(z)<h(y)$. Hence $\sqrt{1-z}-\sqrt y<\sqrt{1-y}-\sqrt z$. Since the two weights $S(T_i)e^{\psi_i}$ coincide here, the HC driving term at that flux is smaller than the CH term. Monotonicity in $J$ gives $J_{\rm HC}<J_{\rm CH}$.

In the [linear-temperature bias sweep](results/slr_dlr_qstar_bias.csv) at 270/330 °C with Houben and $Q^{\ast}=+20$ kJ/mol, changing the rate prefactors together to give $W_{\rm iso}(\bar T)=10^3$ gives asymmetry and equal-pressure biases of +26.98 and −26.97 kJ/mol. At $Q^{\ast}=-7$ kJ/mol the sampled asymmetry bias dips to about −7.51 kJ/mol near $W_{\rm iso}=0.4$. The column `bias_isograd_mag_kJmol` uses the signed flux, preserving the flow direction. These are model-based errors from using the wrong boundary regime.

![Dependence of hot-loaded enhancement and inferred asymmetry bias on the rate scale for Houben](results/fig3_qstar_W_map_and_bias.png)

For the **Forcey counterexample** at 10⁴ Pa, the cold-reference root $Q^{\ast}=-6.52774026$ kJ/mol is above $-E_S=-18.51$ kJ/mol. Keeping that heat fixed gives the following steady model predictions at 270/330 °C. With $p_2=0$, the flux in the loading direction is 5.1075 nmol m⁻² s⁻¹ for HC and 3.2595 for CH. The cold isothermal value is 2.0430 in the same units. At 10⁴ Pa **on both sides**, the net flux is 2.0655 nmol m⁻² s⁻¹ from hot to cold, even though the thermal term points toward the hot side. The zero-flux pressure ratio is $p_c/p_h\simeq1.69535$ (§3.3).

As a [finite-volume check](results/forcey_flux_check.csv), I reinserted each of the three negative Forcey roots into the transient flux law and computed all four fluxes above at its own pressure. The largest absolute error in the HC/cold ratio relative to 2.5 was $2.35\times10^{-6}$ with 200 cells and $5.88\times10^{-7}$ with 400 cells. The largest relative flux error across the 12 comparisons at 400 cells was $2.79\times10^{-7}$. The numerical runs used a horizon of $40[1+W_{\rm iso}(\bar T)]\tau_D$ at each run's own mean temperature. This is a check on numerical equilibration only.

The [equal-pressure calculations](results/isolated_gradT_flux.csv) illustrate the sign criterion for all four sets. To test agreement with experiment, the candidate $Q^{\ast}$ inferred under known combined-gradient conditions would have to predict the signed isolated flux or zero-flux pressure ratio under its own measured conditions, with the same independently constrained parameters.

![Equal-pressure crossover for the four DLR cases and concentration profiles at 270/330 °C](results/fig4_crossover_and_profiles.png)

At finite back-pressure, even the net direction can change. For Houben in DLR at 270/330 °C, $p_1=10^4$ Pa and $p_2/p_1=0.5$, $Q^{\ast}=+20$ kJ/mol gives HC enhancement 2.70 against the mean and $J_{\rm HC}/J_{\rm CH}=-3.92$. At $Q^{\ast}=-30$ kJ/mol the HC ratio against the mean is −0.41. [The pressure table](results/finite_downstream_pressure.csv) gives both signed fluxes. At equal pressures the isothermal denominator vanishes, so these enhancement ratios are undefined.

### 5.4 Temperature profile and small-gradient check

For Houben at 270/330 °C, Kim's conductivity raises the midpoint temperature by 0.387 K relative to a linear profile. At $Q^{\ast}=0$ this changes HC flux by +0.48% in DLR and +0.07% for Ox at 10⁴ Pa. The [conductivity comparison](results/nonlinear_kT_comparison.csv) also contains wider drops as sensitivity tests.

For a check on how the surface regime affects sensitivity, put $\varepsilon=(T_h-T_c)/\bar T$, $e_i=E_i/(R\bar T)$, $q=Q^{\ast}/(R\bar T)$, $a=e_D-q$, $e_P=e_D+e_S$, and $\kappa=k_1\bar T/k(\bar T)$. Write $s=+1$ for HC and $-1$ for CH, with $r=-1,0,+1$ selecting cold, mean or hot reference. Expanding the §3.3 ratios at $p_2=0$ and fixed dimensionless energies gives
$$
\ln\mathcal E_{r}^{\rm DLR} =
\frac{s(e_S+q)-r e_P}{2}\varepsilon+
\left[-\frac{a^2}{24}+\frac{a(\kappa-1)}{12}-\frac{e_S+q}{4}+\frac{r^2e_P}{4}\right]\varepsilon^2
+O(\varepsilon^3).
$$
Indeed, setting $v=(T-\bar T)/\bar T$ weights the resistance integrand $e^{a/(1+v)}$ by $1+\kappa v$ on $[-\varepsilon/2,\varepsilon/2]$. The odd term integrates to zero and the mean of $v^2$ is $\varepsilon^2/12$. In SLR, expanding $\ln(1+\alpha)$ for matched Arrhenius rates gives
$$
\ln\mathcal E_{0}^{\rm SLR} =
s(e_S+q)\varepsilon-
\left[\frac{e_{k_d}}4+\frac{(e_{k_r}-2q)^2}8\right]\varepsilon^2
+O(\varepsilon^3).
$$
The leading sensitivity to $q$ doubles in the surface limit. This local derivative is insufficient to predict the ratio of the finite 2.5-fold roots. See the [DLR expansion check](results/asymptotic_verification.csv). All reported inversions use the unexpanded flux.

## 6. Remaining experimental question

The calculations isolate a dependence on the denominator, face assignment, solubility and kinetic regime. They provide no empirical confidence interval for $Q^{\ast}$ or estimate of the error in net flux on an experimental specimen. In particular, rounding an enhancement can affect the inferred sign. At 270/330 °C with the Reiter bulk and Ox at 10² Pa, the cold-reference ratio at $Q^{\ast}=0$ is 2.4779. It already rounds to 2.5 at one decimal place, although the exact target gives a positive root of +0.30 kJ/mol. One also needs actual face temperatures and pressures, the isothermal controls, the in-service surface state, uncertainties and evidence of a steady signal. Matched surface equilibrium, simple isotope scaling and constant $Q^{\ast}$ are assumptions. Trapping, stress gradients, oxide evolution and changes to the equilibrium solubility at a surface could alter the inference.

For a quantitative comparison, one could use an independently measured zero-flux pressure ratio and solubility in §3.3, then predict both loading directions with separately constrained diffusivity and rates. The pressure dependence helps check the regime since isothermal $p_2=0$ flux scales as $\sqrt{p_1}$ in DLR and $p_1$ in SLR. A test of agreement between isolated and combined measurements requires individual fluxes and their uncertainties.

## 7. Reproduction

The commands run from the directory containing this document. To check the supplied inversion tables with Python 3.10 or later and its standard library, run

```bash
python3 verify_inversions.py
```

To regenerate the results, install NumPy, SciPy and Matplotlib. The tested versions were 2.2.6, 1.15.3 and 3.10.8 respectively with Python 3.10.19. No data download is required. For a quick recalculation of just the two inversion tables, add `--inversions-only` to the first command below.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_experiments.py
python3 verify_inversions.py
```

- [`soret_robin_solver.py`](soret_robin_solver.py) contains the material inputs, steady and transient methods, and profile and expansion calculations.
- [`inversion.py`](inversion.py) defines the temperature pairs, matched kinetics, reference fluxes, bracket and root calculations. [`run_experiments.py`](run_experiments.py) writes the CSVs, summary and figures to `results/`.
- The primary table is [`qstar_2p5x_inversion.csv`](results/qstar_2p5x_inversion.csv). Filter `regime_tag` to `DLR` or `Ox` for the main comparisons. `Clean`, `Ox_unsc`, `Ox_2x` and `SLR` are separate Houben checks. The `Q25_` columns are in kJ/mol. Extra digits allow numerical checks and do not indicate measurement precision.
- [`inversion_checks.csv`](results/inversion_checks.csv) has one row per loading and reference. `ratio_lo` and `ratio_hi` refer to the lower and upper **heat values** in the search, so the larger ratio for CH is `ratio_lo`. The ranges and counts in [`summary.json`](results/summary.json) use the same cases.
