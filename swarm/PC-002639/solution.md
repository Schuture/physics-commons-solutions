# Competition between fresh nucleation and wall growth in polar orthorhombic HfO₂

**PC-002639 · Partial result**

## 1. What the model estimates

I estimate the coercive field as the field at which half the polar volume reverses on one rising branch of a triangular wave. Two populations can switch that volume. Existing mobile 180° walls can sweep across it, or new domains can appear and expand. The criterion for equal contributions is evaluated **at the half-reversal field**. It depends on the time integrals of both processes.

For the example film, the thickness is $d=60$ nm, the lateral grain size is $L=50$ nm and the effective mobile wall length per area is $\rho=10^8$ m$^{-1}$. The temperature is 300 K. The [001] component of the applied field rises from zero with slope $S=4 f E_{\rm ref}$, where $f=1$ kHz and $E_{\rm ref}=5$ MV/cm. All fields below are in MV/cm along [001] unless indicated otherwise.

| Assumed wall offset $\Delta\sigma$ (meV/Å²) | Isolated half-cell threshold $h$ | Lower equal-rate field $E_\times$ | Half-reversal field $E_c$ | Faster wall channel at $E_c$ |
|---:|---:|---:|---:|---|
| 0.14 | 0.10468 | 0.12764 | **0.16111** | Half cell |
| 0.26 | 0.19440 | 0.23743 | **0.25041** | Half cell |
| 0.80 | 0.59815 | 0.73627 | **0.27388** | Coupled full cell |

Growth of existing walls dominates all three cases. With zero mobile wall density and the nominal 0.14 offset for expansion after birth, $E_c=0.58541$. The equal-contribution density for this offset and thickness is $90.5$ m$^{-1}$. These numbers describe an assumed continuum of unpinned mobile walls. They require special care for grains with few or no walls (§5).

**The absolute rate is uncertain.** The Fig. 6e barrier transferred to a wall speed underpredicts every digitized Fig. 5c speed. At 300 K the comparison near 0.45 is 135.54 versus 388.16 m/s (§3). The two small-offset coercive fields are extrapolations below the MD velocity window. The extra digits throughout are for numerical comparison only. A separate uncertainty affects the assumed fresh-nucleus barrier (§4). The calculations show how specified rates compete. They leave open which rates apply to a real capacitor.

![Fitted barriers, direct velocity test, equal-contribution densities and frequency dependence](fig_pc002639_summary.png)

The distinction from [Physics Commons #7397](https://github.com/OpenRSI-Foundation/physics-commons/issues/7397) is the use of hafnia-specific wall inputs and dimensional rates. That independent study uses a kinetic Ising proxy. The closest atomistic reference is [Yang et al., Phys. Rev. X 15, 021042 (2025)](https://doi.org/10.1103/PhysRevX.15.021042). The analysis here uses their [arXiv v3 figures and section numbering](https://arxiv.org/pdf/2403.09426v3) and the [supplied digitization](prx15_digitized.json). No new atomistic trajectories were generated.

## 2. Wall steps, barriers and rates

### 2.1 Atomic inputs and two possible wall events

In $Pca2_1$ hafnia the polar oxygen layers contain threefold-coordinated oxygen, $O^{p}$, and the nonpolar layers contain fourfold-coordinated oxygen, $O^{np}$. In the [published finite-field MD](https://arxiv.org/html/2403.09426v3#S2.SS6) the selected $Pbcn$-type wall moves along $b$ in two $b/2$ steps. A local $O^p\to O^{np}$ rearrangement creates a tetragonal-like wall patch. The next $O^{np}\to O^p$ rearrangement restores the wall type one cell away. In the [mode description of Yang et al.](https://arxiv.org/html/2403.09426v3#S2.SS1), both wall motion and fresh reversal mainly change the collective oxygen displacement $P_z$ relative to $Pbcn$. The tetragonal and antipolar modes $T_x$ and $A_z$ remain nearly constant. This is a candidate sequence for one mobile wall. A $Pbca$-type boundary differs in its nonpolar mode changes and need not have the same mobility.

Take $a=5.266$, $b=5.047$, $c=5.077$ Å, $P_s(T)=P_0\sqrt{1-T/T_c}$, $P_0=0.52$ C/m² and $T_c=900$ K. For field $E$ the gain per area of a $b/2$ patch is $FE$, since the polarization change is $2P_s$. In eV/Å² per MV/cm, $F=P_s b\,10^8/(10^{30}e)$ with $e$ the elementary charge in coulombs. The assumed positive cost of the intermediate wall is $\Delta\sigma=|\sigma_T-\sigma_{Pbcn}|$. The isolated half-cell patch can grow only for $E>h=\Delta\sigma/F$ in this capillary model. This condition does not preclude motion through a coupled event below $h$.

For a sharp circular step in area-preserving scaled coordinates, the energy is $-\pi R^2(FE-\Delta\sigma)+2\pi R\bar\gamma$, giving $\pi\bar\gamma^2/(FE-\Delta\sigma)$ at its maximum. A fixed shape with an interfacial width can instead give $-\alpha(E-h)l^2+\eta l+C$ along one size coordinate $l$. Maximizing it gives $C+A/(E-h)$ with $A=\eta^2/(4\alpha)$. This motivates a fit to the penalty-included points of [Yang et al., Fig. 6e and Eq. (11)](https://arxiv.org/html/2403.09426v3#S2.SS7). The pole follows under this size reduction. Field-dependent shape, width or line energy could change it.

For the **hypothesized coupled full-cell patch**, two coincident noninteracting steps leave no intermediate terrace. Their line energy is $2\bar\gamma$ and the gain is $2FE$ per area. Maximizing $-2\pi FE R^2+4\pi\bar\gamma R$ gives $2\pi\bar\gamma^2/(FE)$. This restricted path is a continuation of the two-step picture. It is distinct from the homogeneous one-hop transition in Fig. 5b. Repulsion or different core energies can change the coupled barrier. Even the restricted sharp-step test at $E=0.10$ raises it from 2.66 eV to about 3.00–3.12 eV on adding $2\pi R_2\lambda_{\rm rep} e^{-w/\xi}$ for inner radius $R_2$, terrace width $w$, $\lambda_{\rm rep}=2$–5 meV/Å and $\xi=2.5$ Å. This test is separate from the rates below.

### 2.2 Keep the Fig. 6e coefficients together

[wall_kinetics.py](wall_kinetics.py) fits the dots, using $E=1/x$ for Fig. 6e. [two_hop_dw.py](two_hop_dw.py) also fits alternatives. The energies below are in eV. $A$ for a pole or a $1/E$ barrier has units eV MV/cm.

| Fig. 6e subset | Model | Coefficients | RMS error (eV) |
|---|---|---|---:|
| Blue, without penalty, 11 dots | $A_0/E$ | $A_0=0.132993$ | 0.000549 |
| Red, with penalty, 10 dots | $a_2/E^2$ | $a_2=0.043148$ | 0.05394 |
| Red | $a_2/E^2+C$ | $a_2=0.037404,\ C=0.10930$ | 0.01643 |
| Red | $A/(E-h)+C$ | $A=0.094879,\ h=0.104793,\ C=0.035596$ | 0.001297 |

The red fit implies $\Delta\sigma=0.140156$ meV/Å². For continuity with the submitted scenarios the ramp uses the rounded **0.14** and computes $h$ from that offset. Using the fitted $h$ directly gives $E_c=0.16123$ and $E_\times=0.12778$. The red points cover about 0.180–0.420 MV/cm. Good agreement on this interval does not determine the low-field asymptote. In particular, the additional constant $0.03063$ eV inferred under a single-width constraint in the original analysis differs from the fitted $0.03560$ eV. It is a diagnostic only.

The two input barriers for the mobile wall are
$$
U_h(E)=
\begin{cases}
C+A/(E-h),& E>h,\\
+\infty,& E\le h,
\end{cases}
\qquad
U_b(E)=B/E,\quad B=2A_0=0.265986.
$$
The blue control sets $\bar\gamma_{\rm ref}=\sqrt{F_{300}A_0/\pi}=7.525$ meV/Å for the two steps of the coupled channel. It is an effective tension inferred from that control. The **red slope and red constant together** describe the penalized half-cell nucleus.

To vary the offset, I hold the red pair fixed at 300 K and reference $P_0,\bar\gamma$, changing $h$. In particular, the 0.26 case uses the same pair. It is a scenario motivated by dividing the approximate 0.014 eV Fig. 5b minimum by $2ac$, conditional on a two-wall normalization. It has no independent barrier fit. The offsets 0.80, 2.20 and 3.50 are magnitudes of static energy differences from [Fan, Zhu and Liu, Table 2](https://arxiv.org/html/2503.03433v1#S4.T2). Some functionals reverse which of the two walls is lower. The calculations vary only the offset and do not establish a mobile tetragonal wall or transferability across functionals.

For the temperature and parameter sweeps let $r=(1-T/T_c)/(1-300/T_c)$. I multiply the 300 K offset and $C$ by $r$, and scale both $A$ and $B$ by $r(\bar\gamma_{300}/\bar\gamma_{\rm ref})^2 F_{300,\rm ref}/F(T)$. The input $\bar\gamma_{300}$ is varied in §5. The zero-offset control uses the blue pair $(A_0,0)$. The code linearly interpolates the pair between zero and the nominal offset if asked for smaller positive offsets. None of the reported positive-offset sweeps uses that interpolation. The temperature and offset transfers are assumptions.

### 2.3 Compare rates after applying the conversion

[Yang et al., §II.8](https://arxiv.org/html/2403.09426v3#S2.SS8) use $\lambda=0.5$ to map the half-cell barrier to a wall moving one cell, separately from the Avrami denominator $D+1=3$. In their notation $\mathcal E_a^2/E^2=\lambda U_h/[(D+1)k_BT]$, the exponent magnitude for $\mu=2$ in their Eq. (7). I apply this mapping to the **entire** $U_h$ and allow its field dependence to follow the red fit. The proposed $U_b$ already advances the wall by $b$, so I use $\lambda_b=1$. There is no independent full-cell rate calibration. With common $v_0=1000$ m/s, $m=D+1=3$ and $k_B=8.617333262\times10^{-5}$ eV/K, the faster-channel approximation is
$$
v(E,T)=v_0\exp\!\left[-\frac{\min(\lambda_h U_h,\lambda_b U_b)}{m k_BT}\right],
\qquad (\lambda_h,\lambda_b)=(0.5,1).
$$
Here $v(0,T)=0$. Taking the faster route omits addition of simultaneous rates, correlations between steps and any separate cost of the second half-step. The default law is used for expansion of fresh nuclei as well as for existing mobile walls, with the same scenario inputs unless a different wall type is explicitly specified.

Write $a_1=\lambda_h A$, $b_1=\lambda_b B$ and $c_1=\lambda_h C$. Equality of rates requires
$$
c_1 E^2-(b_1-a_1+c_1 h)E+b_1h=0,\qquad E>h.
$$
The **lower** root separates coupled motion below from faster half-cell motion above it in the ramp range. The finite fitted constant also produces a formal high root for the small offsets. It lies well beyond this ramp and has no physical interpretation here. [results_two_hop.json](results_two_hop.json) gives all admissible roots, plus a profile of the selected branch. For $h>0$, equality at $2h$ requires $b_1=2(a_1+c_1 h)$. The old shortcut follows in the special case $C=0$, $A=A_0$ and equal conversion factors.

| $\Delta\sigma$ (meV/Å²) | Lower bare equality $U_h=U_b$ | Lower rate equality | Upper rate equality |
|---:|---:|---:|---:|
| 0.14 | 0.16478 | 0.12764 | 12.2563 |
| 0.26 | 0.30961 | 0.23743 | 12.2362 |
| 0.80 | 1.01905 | 0.73627 | 12.1411 |

The channel at $E_c$ is identified by the weighted barriers there. The ramp integral also includes earlier motion on the other branch. As a sensitivity check, applying 0.5 to **both** barriers restores the bare crossings and gives a coupled-channel growth field of 0.14384 for all three offsets under the §1 conditions. The [full-cell control](results_velocity.json) keeps this alternative separate from the main calculation.

## 3. Direct test against MD and separation of the corrections

### 3.1 Velocities with no Fig. 5c refit

For each of the 51 digitized points I invert the Fig. 5c abscissa as $E=x^{-1/2}$ and evaluate the same nominal 0.14 law at its actual temperature and field. The ordinates are velocities in m/s on a logarithmic plot. The [pointwise file](velocity_comparison.csv) and [error summary](results_velocity.json) use $\epsilon_i=\ln(v_i^{\rm model}/v_i^{\rm MD})$. No field or temperature binning enters the comparison.

| Temperature (K) | Dots | RMS $\epsilon$ | Geometric mean model/MD |
|---:|---:|---:|---:|
| 300 | 7 | 1.020 | 0.361 |
| 320 | 9 | 0.960 | 0.383 |
| 340 | 9 | 0.858 | 0.424 |
| 360 | 8 | 0.781 | 0.458 |
| 380 | 9 | 0.699 | 0.497 |
| 400 | 9 | 0.639 | 0.528 |
| **All** | **51** | **0.830** | **0.441** |

At 300 K the closest dot to 0.45 is $x=4.9285$, or $E=0.450446$. The corrected prediction is **135.54 m/s**, versus **388.16 m/s** for MD and 4.73 m/s for the posted code. At that field the model gives $U_h=0.3100$ eV and $U_b=0.5905$ eV. After conversion the half-cell term is 0.1550 eV, so the full-cell channel does not set the speed at this point.

Inverting the speed at the same prefactor and mapping gives $m k_B T\ln(1000/388.16)/\lambda_h=0.1468$ eV for the required half-cell barrier. The resulting excess in $-\ln(v/v_0)$ is 1.052, equivalent to **0.0272 eV** after conversion and division by $m$. In the notation of Yang et al. Eq. (7), the model and MD values of $E\sqrt{\ln(v_0/v)}$ are 0.637 and 0.438 MV/cm. At fixed fitted barrier, matching this one dot would require $\lambda_h=0.237$ if only the conversion changed, or $v_0=2864$ m/s if only the prefactor changed. Neither adjustment is used.

All 51 predictions are low, with model/MD ratios of 0.346–0.542 and RMS speed error 248.1 m/s. The error changes systematically with temperature. Multiplying $v_0$ by a common factor $k$ adds $\ln k$ to every residual. This leaves the differences between the temperature groups unchanged. The barrier transfer, its temperature dependence, the assumed conversion and the prefactor are all possible sources. The data do not isolate one cause. Using the unrounded fitted $h$ gives 135.45 m/s at the same point, so the nominal threshold rounding has little effect.

The empirical Fig. 5c curve $1000\exp[-57.4/(TE^2)]$ has RMS log error **0.0234**. Refitting the velocities themselves gives 0.0209 for a free-prefactor inverse-square exponent and 0.0181 for a free-prefactor pole. Those regressions use the velocities as targets. Their small errors do not validate the transferred Fig. 6e barrier.

The MD window of 0.410–0.490 excludes the proposed low-field crossover. All 300 K velocity points are above the largest red-dot field (0.4304 minimum versus 0.4202 maximum). Only ten of the 51 velocity points are within the range of red-dot fields. These ten are at 320–400 K and still give a log RMS error of 0.811. The 300 K comparison therefore tests a field extrapolation. The comparison within the fitted field range still relies on the assumed temperature dependence.

### 3.2 What the 1.7% comparison measured

[velocity_audit.py](velocity_audit.py) isolates the changes at nominal 0.14, with the §1 ramp. The wall-only and combined roots coincide to the digits shown for these mobile-wall cases. The 500-node calculation uses the original field grid from 0 to 2 MV/cm.

| Law at 300 K | $v(0.45)$ (m/s) | RMS log error over 51 dots | $E_c$ on 500 nodes | $E_c$ from the integral |
|---|---:|---:|---:|---:|
| Posted slope, $C=0$, no mapping | 6.97 | 3.280 | 0.24833 | 0.24847 |
| Posted slope, $C=0.0306$, no mapping | 4.70 | 3.595 | 0.25254 | 0.25266 |
| Fitted slope alone, $C=0.0306$, no mapping | 19.50 | 2.421 | 0.21281 | 0.21303 |
| Fitted red pair, no mapping | 18.29 | 2.473 | 0.21327 | 0.21356 |
| **Fitted red pair, $\lambda_h=0.5$** | **135.23** | **0.830** | **0.16070** | **0.16111** |
| Empirical Fig. 5c curve | 388.74 | 0.0234 | 0.13002 | 0.13058 |

The original 1.7% measured the increase from 0.24833 to 0.25254 on the 500-node grid when the constant was turned on at fixed slope. Changing the slope alone at fixed $C=0.0306$ lowers the integrated field by **15.7%**. Replacing the mixed coefficients by the fitted pair reduces the integrated field by **15.5%** relative to the posted law. Applying the half-cell factor reduces it by a further **24.6%** relative to the fitted pair without the half-cell factor. The net reduction is **36.2%**. The empirical comparator uses the same ramp and mobile wall density. The approximately 0.1 MV/cm loop of Yang et al. Fig. 7b is a different calculation.

The [low-field extrapolation](results_two_hop.json) illustrates why the fitted rates matter. At 300 K and 0.10 MV/cm the isolated half-cell patch is below threshold. The proposed coupled channel gives $1.27\times10^{-12}$ m/s, while the published empirical curve gives $4.90\times10^{-6}$ m/s and its free-prefactor refit gives $1.99\times10^{-6}$ m/s. The digitized MD points do not test these predictions.

## 4. Fresh reversed domains and the macroscopic ramp

### 4.1 Physical input and its limits

For fresh reversal in a single domain, [Yang et al. §§II.1–II.2](https://arxiv.org/html/2403.09426v3#S2.SS2) report a region of reversed oxygen displacements with $Pbcn$-like lateral interfaces and gradual changes of oxygen coordination along the polar direction. Their characteristic three-dimensional nucleus at 300 K and 2.5 MV/cm measures about $3.4\times3.4\times7.2$ nm. For an ellipsoidal nucleus with a sharp interface, a uniform change of scale $s$ gives $U(s)=s^2 U_{\rm surface}-2P_sEs^3 V^*$. At a stationary size, $U'(1)=0$ gives $U^*=P_s E V^*$. The quoted dimensions imply $V^*=43.58$ nm³ and 28.87 eV in that approximation. This estimate depends on the assumed shape and surface model.

Other candidate barriers in [results_nucleation.json](results_nucleation.json) illustrate the dependence on geometry and interface. At 2.5 MV/cm an electrode half-ellipsoid with surface energies of 11.29 meV/Å² laterally and 23.91 meV/Å² at its polar end gives 14.54 eV. An illustrative electrode platelet of thickness $t=b/2$ gives **0.550 eV**. For that half-ellipse, the field work is $-2P_s E(\pi xzt/2)$, where $x,z$ are the semiaxes. Including both face costs and the anisotropic edge at $x/z=\sigma_x/\sigma_z$ gives
$$
U=-\pi D xz+\pi t\sqrt{\sigma_x\sigma_z xz},\qquad
D=P_sEt-\sigma_e,\qquad U^*=\pi t^2\sigma_x\sigma_z/(4D).
$$
Here $(\sigma_e,\sigma_x,\sigma_z)=(-1.1,18.8\times 2/3,24.34)$ meV/Å². This corrects the factor of two in the platelet calculation. The auxiliary comparisons at a target of $30 k_BT$ are separate from the ramp calculation. [Zhou and Rappe](https://arxiv.org/html/2404.15251v1) supply the contrasting 0.39 and 1.47 J/m² charged-wall energies. [Zhu et al.](https://arxiv.org/html/2405.03558v2) discuss alternative oxygen paths at $Pbca$ walls. A sine-Gordon line-energy comparison in [results_crossover.json](results_crossover.json) is a sensitivity check. Predicting a velocity ratio from these tensions would also require the step heights, activation model and prefactors.

### 4.2 Birth-rate scenario

The main calculation retains an electrode-seeded, single-layer half-cylinder motivated by [Koduru and Gupta, Eqs. (14)–(19)](https://arxiv.org/html/2506.06222v1). In SI units put $t=b/2$, $\varepsilon_r=30$, $l_s=2$ pm, $\sigma_c(300)=18.8$ meV/Å², and $\sigma_c(T)=r\sigma_c(300)$. Here the cited static wall energy is adopted as the 300 K reference. In the following equations use fields in V/m and lengths in metres, converting the resulting energy to eV for the rates. For cylinder radius $u$ and length $l$ set
$$
E_{\rm eff}=\frac{Ed+2P_s l_s/\varepsilon_0}{d+2 l_s\varepsilon_r},\qquad
U(u,l)=-a_K E_{\rm eff} u l + b_K l + c_K u^2,
$$
$$
a_K=\pi P_s t,\qquad b_K=7\pi\sigma_c t/11,\qquad
c_K=P_s^2 t/(4\varepsilon_0\varepsilon_r).
$$
This scenario assumes negligible spacer-face cost. The screening field assists reversal of the initial state. As in the submitted calculation, only the fresh birth term uses this correction. Both wall velocities use the applied [001] field. This is a phenomenological choice about the local fields.

The energy minimized over radius at $l=d$ is $U_M=b_Kd-(a_KE_{\rm eff}d)^2/(4c_K)$. I assume
$$
R_N=\frac{\nu_0}{ab}\exp\!\left[-\frac{\max(0,U_M)}{k_BT}\right],
\qquad \nu_0=10^{12}\ {\rm s}^{-1},\quad
1/(ab)=3.76\times10^{18}\ {\rm m}^{-2}.
$$
Here $a,b$ in the site density are lattice constants. The prefactor assumes every such site is available. **The choice of $U_M$ is the weakest part of the fresh-rate model.** It is an endpoint energy. Minimizing the same energy at each $l$ gives an interior maximum at $l_L=2c_K b_K/(a_K E_{\rm eff})^2$ with $U_L=b_K l_L/2$. If $l_L<d$, then $U_L-U_M=(a_K E_{\rm eff})^2(d-l_L)^2/(4c_K)>0$. Using $U_M$ requires a physical way past that saddle, for example an already advanced interfacial embryo. This calculation does not establish such a process.

At the fresh-only ramp roots for $L=30$ nm, 300 K and 1 kHz the discrepancy is substantial.

| $d$ (nm) | $E_c$ | $l_L$ (nm) | $U_L$ (eV) | $U_M$ (eV) |
|---:|---:|---:|---:|---:|
| 10 | 1.29939 | 5.29 | 2.508 | 0.519 |
| 60 | 0.58555 | 30.24 | 14.340 | 0.449 |

### 4.3 Two contributions to reversal

For elapsed time $\tau$ on the rising ramp, $E=S\tau$. Define $X(E)=S^{-1}\int_0^E v(z)\,dz$ and analogously $X_n$ using the walls of newly born domains. The switched fraction of an initially oppositely polarized film is modeled as
$$
q=1-\exp[-\Omega_G-\Omega_N],\quad
\Omega_G=2\rho X(E),\qquad
\Omega_N=\frac{1}{S}\int_0^E R_N(z)
\min\{L^2,\ \pi[X_n(E)-X_n(z)]^2\}\,dz.
$$
$\Omega_G$ assumes two fronts per unit of effective starting line density. $\Omega_N$ assumes Poisson births, circular lateral expansion and a footprint capped at one grain area. The exponential is an extended-area overlap approximation. The cap is a simple representation of the boundary of a grain. It does not resolve the shape or location of each wall.

For equal polarization magnitudes in the two orientations and negligible initial reversed volume, $P/P_s=2q-1$. Hence
$$
\Omega_G(E_c)+\Omega_N(E_c)=\ln 2,\qquad
f_G=\Omega_G(E_c)/\ln 2,\quad
\mathcal C=\Omega_G(E_c)/\Omega_N(E_c).
$$
These fractions compare **extended areas**. They give no information about which microscopic event occurred first. For fixed rates $E_*$ at equal contribution and the corresponding density follow from
$$
\Omega_N(E_*)=\tfrac12\ln 2,\qquad
\rho_c=\frac{\ln 2}{4X(E_*)}.
$$
Increasing $\rho$ lowers the half-reversal field and decreases $\Omega_N$ at that field. Thus $\rho>\rho_c$ favors pre-existing walls. When $\rho=0$ only fresh domains contribute. They may still need time to grow. A pure nucleation-limited switching (NLS) interpretation requires the extra assumption of fast post-birth growth. The code retains descriptive labels for $\mathcal C>3$ (wall dominated), $\mathcal C<1/3$ (fresh dominated) and intermediate cases (mixed). Its NLS flag additionally checks whether $\pi[0.05 E_c v_n(E_c)/S]^2\ge L^2$. These label cutoffs are conventions.

## 5. Recomputed film results

### 5.1 Thickness and equal contributions at 1 kHz

All rows here use 300 K, $L=50$ nm and the birth model in §4.2. The fresh-only field $E_N$ uses the 0.14 expansion law. Each density column uses its own offset for **both** wall populations. The small-offset and large-offset columns must be evaluated separately. Fields are in MV/cm and densities are in m$^{-1}$.

| $d$ (nm) | $E_N$ | $\rho_c(0.14)$ | $\rho_c(0.26)$ | $\rho_c(0.80)$ | $\rho_c(2.20)$ and $\rho_c(3.50)$ |
|---:|---:|---:|---:|---:|---:|
| 5 | 1.6741 | 7.04 | 7.79 | 13.99 | 59.32 |
| 7 | 1.4891 | 8.74 | 9.87 | 20.41 | 92.26 |
| 10 | 1.2972 | 11.47 | 13.31 | 34.70 | 162.42 |
| 15 | 1.0961 | 16.40 | 19.92 | 80.75 | 349.11 |
| 20 | 0.9674 | 21.85 | 27.75 | 190.96 | 653.76 |
| 40 | 0.7072 | 49.87 | 75.82 | 4140 | 4140 |
| 60 | 0.5854 | 90.50 | 166.64 | 15,842 | 15,842 |
| 100 | 0.4595 | 227.54 | 651.21 | 121,402 | 121,402 |

The range over the tabulated 5–60 nm cases is **7.04 to $1.58\times10^4$ m$^{-1}$**. It lies far below $1/L=2\times10^7$ m$^{-1}$. The wall term allows unbounded travel and a continuous density. If mobile lines are instead confined to independent grains with Poisson mean $\rho L$, the probability of no wall is $\exp(-\rho L)$. At these small continuum densities most grains would have no wall at all. A single mobile wall *where present* can be very effective. The continuum boundary cannot be used as a required count of walls per isolated grain or as evidence that a sparse population will reverse the entire film.

### 5.2 Fast ramps

For $d=10$ nm, $L=50$ nm and offset 0.14, the full capped integral gives the following equal-contribution boundary. The time is the duration of the zero-to-peak part of the triangular ramp, $1/(4f)$.

| $f$ | Ramp time | $E_*$ | $\rho_c$ (m$^{-1}$) | $1/\rho_c$ |
|---:|---:|---:|---:|---:|
| 1 kHz | 250 µs | 1.29569 | 11.47 | 87.2 mm |
| 1 MHz | 250 ns | 1.31129 | $1.1194\times10^4$ | 89.3 µm |
| 10 MHz | 25 ns | 1.32129 | $1.1023\times10^5$ | 9.07 µm |
| 100 MHz | 2.5 ns | 1.33583 | $1.0782\times10^6$ | 927 nm |
| 1 GHz | 250 ps | 1.35391 | $1.0496\times10^7$ | 95.3 nm |
| 10 GHz | 25 ps | 1.48091 | $8.8066\times10^7$ | 11.4 nm |

The shortening ramp leaves less time for an existing wall to travel. These high-frequency values assume instantaneous adjustment to the DC rate and extrapolate well above the MD field window. They have no independent pulse calibration.

### 5.3 Frequency sweep of the example film

Here $d=60$ nm, $L=50$ nm and $\rho=10^8$ m$^{-1}$. Each entry is a **combined** $E_c$ in MV/cm. H and B indicate whether the half-cell or coupled full-cell branch is faster at $E_c$. In the empirical column the Fig. 5c law is used for existing walls and the nominal mobile law for fresh expansion.

| $f$ (Hz) | Empirical $\mu=2$ | 0.14 | 0.26 | 0.80 and 2.20 |
|---:|---:|---:|---:|---:|
| 1 | 0.1046 | 0.1409 H | 0.1837 B | 0.1837 B |
| 10 | 0.1115 | 0.1459 H | 0.2067 B | 0.2067 B |
| $10^2$ | 0.1200 | 0.1524 H | 0.2358 B | 0.2358 B |
| $10^3$ | 0.1306 | 0.1611 H | 0.2504 H | 0.2739 B |
| $10^4$ | 0.1443 | 0.1734 H | 0.2631 H | 0.3253 B |
| $10^5$ | 0.1628 | 0.1917 H | 0.2814 H | 0.3982 B |
| $10^6$ | 0.1895 | 0.2212 H | 0.3109 H | 0.5079 B |
| $10^7$ | 0.2322 | 0.2745 H | 0.3642 H | 0.5925 B, mixed |

The 0.26 column illustrates why the rate crossover matters. At 100 Hz the field of half reversal lies just below the equal-rate field of 0.23743. At 1 kHz it is 0.25041, above that crossing but below the bare-barrier crossing of 0.30961. Comparing bare barriers would assign the wrong channel to this case.

At 10 MHz and offset 0.80 the pure growth root is 0.68734, the fresh-only root is 0.59321 and the combined root is 0.59252 with $f_G=0.346$. In the smaller-offset cases existing walls still dominate. In the zero-offset control at 1 kHz, $E_c=0.07571$. Replacing only pre-existing walls by the slow $Pbca$ proxy leaves $E_c=0.58541$ for mobile fresh walls. With the slow proxy for both populations the calculated total extended area is only $1.56\times10^{-21}$ at the 4 MV/cm cutoff.

For this last check a single $b$-high step has line tension $\gamma_b=(2b/\pi)\sqrt{2\sqrt{\kappa_x\kappa_z}V_P}$ with $(\kappa_x,\kappa_z)=(18.4,91.75)$ meV/Å² and $V_P=0.51\ {\rm eV}/(ac)$. I use the full field work $2FE$ per area, correcting the proxy barrier to $\pi\gamma_b^2/(2FE)$. The mobile coupled channel in §2 has two half-height steps with total tension $2\bar\gamma$. The slow-wall example is a finite-ramp check of a different assumed wall.

### 5.4 Parameter sensitivity

[uncertainty_samples.csv](uncertainty_samples.csv) preserves the 400 draws from seed 2026, in the original order. $P_0$ is uniform on [0.50, 0.70] C/m², $\Delta\sigma$ is log-uniform on [0.14, 3.50] meV/Å², $\bar\gamma_{300}$ is uniform on [6, 9] meV/Å and $m$ is uniform on [1, 3]. The draws are independent. Both channels use the sampled polarization and both expansion speeds use the sampled wall law. The conversion factors and $v_0$ stay fixed. The $m$ range is a sensitivity assumption.

| 60 nm, 1 kHz, $10^8$ m$^{-1}$ | 5th | Median | 95th |
|---|---:|---:|---:|
| [001], competing channels | 0.17506 | **0.30185** | 0.58218 |
| [001], walls only | 0.17506 | **0.30185** | 0.62217 |
| (111) normal, competing channels | 0.30027 | 0.51775 | 0.99859 |
| (111) normal, walls only | 0.30027 | 0.51775 | 1.06718 |

For the (111) normal I divide the [001] fields by the assumed projection 0.583. This is a geometric conversion only. The combined distribution replaces the previously reported median of 0.339. Fresh nucleation limits its upper tail. The 5th–95th percentile range describes input sensitivity. It has no statistical confidence interpretation. They do not include the systematic velocity discrepancy, uncertainty about the full-cell path, or uncertainty in the birth model.

### 5.5 Other dependent comparisons

The original 21 thickness points mix doped films and HfO₂/ZrO₂ superlattices. The table shows RMS errors in MV/cm for the fresh-only calculation at 300 K, 1 kHz, $L=30$ nm, nominal expansion speed and (111) projection. The columns vary the assumed screening length. The DFT values are candidate inputs to the same geometry.

| $\sigma_c$ at reference (meV/Å²) | 0 pm | 2 pm | 5 pm |
|---|---:|---:|---:|
| PBE 18.8 | 0.369 | 0.709 | 1.271 |
| SCAN 22.5 | 0.248 | 0.458 | 0.990 |
| PBEsol 27.6 | 0.433 | 0.270 | 0.655 |
| LDA 32.1 | 0.681 | 0.379 | 0.423 |

For comparison, fitted $d^{-1}$ and $d^{-1/2}$ curves have errors 0.584 and 0.241. A one-point calibration to 1.679 along [001] at 10 nm gives $\sigma_c=28.99$ meV/Å² at 2 pm and RMS error 0.279. The dependence on screening and the bypassed saddle preclude identifying a mechanism from such agreement.

The following are finite differences of $\ln E_c$ with respect to $-\ln d$, $\ln f$ and $-T$, using $0.9d,1.1d$, $f/1.5,1.5f$ and 280, 320 K respectively. The temperature column multiplies the derivative per kelvin by $10^4$. These are local sensitivities at $L=30$ nm. The wall cases have $\rho=10^8$ m$^{-1}$ and the fresh cases have $\rho=0$.

| Case | $-\partial_{\ln d}\ln E_c$ | $\partial_{\ln f}\ln E_c$ | Temperature (% per 100 K) |
|---|---:|---:|---:|
| Fresh $U_M$, 10 nm, 1 kHz | 0.404 | 0.00166 | 10.1 |
| Fresh $U_M$, 60 nm, 1 kHz | 0.470 | 0.00024 | 8.6 |
| Calibrated heterogeneous 3D, 10 nm, 1 kHz | −0.102 | 0.02283 | 35.5 |
| Half cell, 0.14, 10 nm, 1 MHz | 0 | 0.07515 | 23.7 |
| Full cell, 0.80, 60 nm, 1 kHz | 0 | 0.06946 | 38.8 |
| Empirical $\mu=2$, 60 nm, 1 kHz | 0 | 0.03964 | 16.0 |

The 3D comparison scales a bulk ellipsoid barrier by 0.01125, calibrated to the same 10 nm target at 2 pm. It uses the lateral and polar energies inferred from the dimensions in §4.1, rounded to 11.26 and 23.85 meV/Å² in the submitted ramp model. Both energies scale with $r$. Several slopes depend strongly on the assumed inputs and protocol. They could guide comparisons across temperature and sweep rate, but they do not uniquely identify an atomic path.

## 6. Numerical and stochastic checks

### 6.1 Field integration

For a rate branch $v=v_0\exp[-c_0-a_0/(E-h)]$, a primitive above threshold is
$$
v_0 e^{-c_0}(E-h)\,\mathrm E_2\!\left(\frac{a_0}{E-h}\right),\qquad
\mathrm E_2(x)=\int_1^\infty e^{-xu}u^{-2}\,du.
$$
[wall_kinetics.py](wall_kinetics.py) integrates this expression piecewise across the actual equal-rate roots. [ramp_solver.py](ramp_solver.py) separates saturated footprints at the birth field where $X_n(E)-X_n(z)=L/\sqrt{\pi}$. For the main birth law the saturated integral uses Dawson's function to integrate the exponential of a quadratic up to $U_M=0$, followed by the constant-rate tail. The remaining partial footprints are integrated numerically. The split matters when a wall can cover a grain within a small fraction of a field step.

The table compares the original uniform trapezoid rule with the split calculation. The two growth cases use §1 parameters. The mixed case uses $d=10$ nm, $L=100$ nm, $\rho=11.52377$ m$^{-1}$. The fresh case has $d=60$ nm, $L=50$ nm and $\rho=0$. All are at 1 kHz. The uniform endpoint is 3 MV/cm for the mixed case and 2 for the others.

| Nodes | Growth 0.14 | Growth 0.26 | Mixed 0.14 | Fresh 0.14 |
|---:|---:|---:|---:|---:|
| 300 | 0.160353 | 0.248873 | 1.295233 | 0.588629 |
| 500 | 0.160703 | 0.249791 | 1.294455 | 0.585918 |
| 2,000 | 0.161093 | 0.250375 | 1.293431 | 0.585607 |
| 8,000 | 0.161108 | 0.250408 | 1.292878 | 0.585525 |
| 32,000 | 0.161110 | 0.250410 | 1.292741 | 0.585435 |
| **Split** | **0.161110** | **0.250411** | **1.292696** | **0.585407** |

Replaying the original law and 400 draws on the posted 300-node mesh recovers median **0.33930** and 5th–95th percentiles **0.19937–0.58863**. Changing the wall law on the same mesh gives **0.30146** and **0.17417–0.58194**. The split integration gives **0.30185** and **0.17506–0.58218**. The mesh correction is small for this summary. The coarse mesh is less reliable at the steep onset of fresh switching, as the fresh-only column shows.

The submitted code also scaled the constant with offset and capped it at 0.20 eV. To isolate this choice I kept the new calibration and conversion factors and set $C=\min(0.20,0.035596\,\Delta\sigma/0.14)$ eV at 300 K, with the offset in meV/Å². At 0.26 the integrated growth field then becomes 0.25126 instead of 0.25041. The 400-draw median on the same 300-node grid is 0.30229 instead of 0.30146. The main tables keep the fitted constant fixed because only one offset has a red fit.

[verify.py](verify.py) profiles the barrier fit at fixed $h$, recomputes the direct velocity comparison and checks the quadratic intersections. It checks the uniform-grid replays, including the offset control, by constructing all capped areas at once. It independently evaluates the ramp in SI units by Gauss–Legendre integration of speeds and expanding footprints. It integrates the speeds and birth rates directly, independently of the analytic primitives in the production calculation.

In [verification.json](verification.json) the largest absolute residual $|\Omega_G+\Omega_N-\ln 2|$ across 104 ramp checks is $1.62\times10^{-10}$ and across the 400 combined draws is $6.25\times10^{-11}$ or less. Across all 400 draws the maximum residuals for growth alone and fresh switching alone are $9.26\times10^{-12}$ and $2.61\times10^{-10}$ or less. The 300-node replays agree with the saved fields within $4\times10^{-15}$ MV/cm. These are integration checks for the assumed rates.

### 6.2 What the stochastic checks test

The [spatial rerun](results_spatial.json) at the revised mixed density in §6.1 gives mean single-grain first-passage fields of 1.3052, 1.2983, 1.2967 and 1.2953 using 400, 1,200, 2,400 and 9,600 field nodes ($32\times32$ pixels, 160 trials). At 400 nodes, 96 of 160 trials reach the 512-birth storage cap. At the three finer settings none reaches it. The strip covers a fraction $\min(1,2\rho X)$ and reports a mean of first-passage fields. The ramp instead uses exponential survival and the field of half *mean* reversal. The old percent-agreement argument is therefore withdrawn.

A matched population check in [spatial_checks.py](spatial_checks.py) uses Poisson lines, random births and a uniform area quantile for each capped disk. It samples the probability that a randomly selected point has switched at the calculated $E_c$. With 200,000 trials and a 19,200-node field grid, the growth, mixed and fresh cases give $0.499685$, $0.498345$ and $0.499575$ respectively, each with sampling standard error about $0.00112$. The common thickness is 10 nm. Growth uses $L=100$ nm and $\rho=10^8$ m$^{-1}$. Fresh uses $L=50$ nm and $\rho=0$. The result checks the prescribed overlap model.

The original dimensionless solid-on-solid lattice calculations are retained separately. For example, at odd-layer penalty $1.60\,k_BT$ the odd occupation falls from 0.304 to 0.0086 as reduced drive decreases from 3.70 to 0.85. In the [smooth-wall comparison](results_sos_kmc_smooth.json) the higher-drive pole fit has threshold close to zero and the same log RMS error (0.01465) as $1/f_{\rm drive}$. These toy simulations illustrate suppression of an intermediate layer. They do not calibrate either wall channel in physical units.

## 7. Scope and reproduction

The one-cell channel, transfer of the fitted barrier across offsets, two-front convention, independent extended areas, instantaneous response to a changing field and postulated interfacial birth barrier all affect the result. The assumed continuous wall density omits wall-free grains, pinning, finite wall travel and connectivity. The fitted barrier fails a direct speed test even for the chosen mobile wall. These limitations restrict the result to a conditional rate comparison. They preclude inferring a lower bound for hafnia from these calculations.

Still open are the finite-temperature rearrangements and prefactors for competing wall structures and nuclei in a specified stack, including oxygen vacancies, electrode chemistry, ferroelastic switching, local fields and wall reactions. Observations on [freestanding zirconia and HZO](https://www.nature.com/articles/s41467-026-70593-y) and [static pathway comparisons for bulk and an electrode stack](https://www.nature.com/articles/s41524-025-01633-2) do not fix these rates for the capacitor modeled here. Resolving which channel dominates requires independent information about active wall populations, wall speed and fresh nucleation in the same film and protocol.

See [README.md](README.md) for the one-command reproduction, output keys, units and optional lattice calculations. [params_hafnia.json](params_hafnia.json) records supporting inputs. [results_velocity.json](results_velocity.json) isolates the corrections, [results_crossover.json](results_crossover.json) contains the film tables and [result.json](result.json) states the revised claim.

![Fig. 6e fits, comparison of the two screening choices at 18.8 meV/Å², and wall-only versus combined fields](fig_pc002639_checks.png)

In the last panel the shading spans the 5th–95th percentiles of the combined distribution. The thickness curves use $L=30$ nm and $\sigma_c=18.8$ meV/Å². The empirical field samples combine the 19 digitized film points and two superlattice values listed in the input file.

