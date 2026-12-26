# Pressure and hole doping in bilayer nickelates (PC-008365)

**Partial result.** With the inputs tested here, the minimal two-component model does not give a robust quantitative prediction of $T_c$ across the measured trajectories. Some parameter choices reach the experimental temperature scale. None of the 24 bulk calculations resolves a global maximum of either $T_{\rm pair}$ or $T_{\rm BKT}$ at the measured onset maximum near 18 GPa. This statement concerns a discrete pressure grid and a specified model for the stiffness.

We use no fit to the experimental transition temperatures. Published calculations and magnetic measurements constrain the inputs to different degrees. In particular, we extrapolate an orbital occupation from a single pressure and test **assumed** pressure dependences in strained films. These tests cannot establish whether the theory would succeed given independently determined, sample-specific $J_\perp$ and $\delta_z$ along every path. The corrected one-orbital Hund comparison increases with compressive epitaxial strain on the original grid, although its pairing temperature at $-2\%$ is much smaller than the film onset.

## 1. Relation to the open question

Let $J_\perp>0$ denote antiferromagnetic exchange between opposite-layer Ni $d_{z^2}$ orbitals, and let $\delta_z=1-n_z$ per Ni, summing both spins. Thus $\delta_z<0$ means **more** than one $d_{z^2}$ electron. Bulk pressure can change both $J_\perp$ and $\delta_z$. A total doped hole count alone does not determine $\delta_z$.

- [Wang and Yang, open question 1](https://arxiv.org/pdf/2606.15298) ask for quantitative tests. [Wang, Yuan and Yang](https://arxiv.org/pdf/2606.04821) vary $\delta_z$ on illustrative slices with $V=0.5t$, $U=7t$, and $J/t=0.1,0.2,0.3,0.5$. We instead propagate published tables, choices of convention and explicit extrapolations along experimental paths.
- The July [Chen et al. calculation](https://arxiv.org/abs/2603.14519) addresses the competing effective **one-orbital** model. Its controlling filling is $n_x$ for $d_{x^2-y^2}$. Our comparison uses a simpler direct exchange mapping (Section 5.5).
- [Osada et al.](https://arxiv.org/pdf/2608.17745) separate hydrostatic pressure on strained films from changing the rare-earth ion at ambient pressure (AP). [Liu et al., November revision](https://arxiv.org/pdf/2603.12196) separate resistive onset and 50% resistance during oxygen tuning. Oxygen removal can introduce disorder as well as change filling. Neither experimental comparison directly measures $\delta_z$ along the path.

Section 5 compares calculated temperatures with each available resistance criterion. The decomposition in Section 5.2 assigns contributions to changes in the **calculated bulk pairing temperature**. The film inputs in Sections 5.3–5.4 support scenario comparisons only.

## 2. Model and temperature criteria

### 2.1 Two-component calculation

We use the finite-$U$ bilayer $t$–$V$–$U$–$J$ model of [WY26] and the dynamical Schwinger boson (DSB) approximation in [dsb_solver.py](dsb_solver.py). Spinons $b$, holons $\chi$ and doublons $\zeta$ satisfy
$$
\langle n_b+n_\chi+n_\zeta\rangle=1,\qquad
\langle n_\chi-n_\zeta\rangle=\delta_z .
$$
The corresponding multipliers are $\lambda$ and $\mu'$. The itinerant dispersion in the main calculation is $-2t(\cos k_x+\cos k_y)-\mu$, with $t=|t_x|$. The hybridization vertex is $V\xi_{\bf k}$, with $\xi_{\bf k}=\cos k_x-\cos k_y$. The code uses the self-energy convention of [WY26] Eq. (S9), in particular $\Sigma_\zeta(\tau)=-2V^2\bar G_c(\tau)G_b(\tau)$, with $\bar G_c=\langle\xi^2G_c\rangle_{\bf k}$. The coupled equations use midpoint FFTs with high-frequency tail subtraction, symmetry folding of the square grid and depth-four Anderson mixing.

**Hybridization conventions.** A real-space $xz$ hopping of opposite signs along $x$ and $y$ gives Fourier coefficient $2t^{xz}_{\parallel}$. The bond in [WY25] Eq. (1) has magnitude $V/2$. To test the numerical mapping we use $V=t_{xz}$, $V_{\rm ren}=2\sqrt{Z_x}\,t_{xz}$ and $V=2t_{xz}$, where $t_{xz}=t^{xz}_{\parallel}$. The first matches the approximate $V/t$ used in the DSB examples, the second assumes a quasiparticle reduction, and the third uses the bare Fourier coefficient. For the second, $1/Z_x$ is interpolated through 1.65, 1.60, 1.29 at 0, 14.1, 90 GPa using [Zh26] Fig. 11 and a low-pressure extension. These are alternative hypotheses about an effective coupling.

**Temperature scales.** We keep four outputs distinct.

1. $T_\Delta$ tracks the interlayer spinon singlet amplitude on the scan. This can remain finite in a valence-bond regime without detectable superconducting pairing.
2. $T_{\rm pair}$ is the first crossing on cooling of the largest even-frequency eigenvalue of the static, uniform Bethe–Salpeter (BS) kernel through 1. We use [WY26] Eqs. (S13)–(S15) in symmetrized form $K=D^{1/2}\tilde\Gamma^0D^{1/2}$, with $D_n=2T\langle\xi^4\lvert G_c({\bf k},i\omega_n)\rvert^2\rangle_{\bf k}$ and $k_B=1$. We compare this pairing scale with resistive **onset**.
3. $0.3T_{\rm pair}$ is the heuristic phase-fluctuation estimate of [WY26]. We compare it with the bulk resistive midpoint.
4. $T_{\rm BKT}$ estimates phase coherence from the bilayer stiffness, $T=\pi\rho_s(T)/2$. We compare it separately with **midpoint** and **zero resistance**. A 2D stiffness jump need not coincide with either criterion in a crystal or an inhomogeneous film.

For the last estimate we reuse the normal-state $\Sigma_c(i\omega_n)$ array from the lower pairing bracket, at fixed frequency **index**, in a Nambu current bubble. The code includes momentum derivatives of $\xi^2\Sigma_c$ and subtracts the normal-state response. It assumes
$$
\Delta_{\bf k}(T)=\frac{r T_{\rm pair}}{2\,\max_{\rm window}\xi^2}
\,\xi_{\bf k}^2\,\tanh\!\left(1.74\sqrt{T_{\rm pair}/T-1}\right).
$$
Here $r=8$ by default, and the window uses $\lvert\epsilon_{\bf k}-\mu\rvert<0.15\max_{\bf k}\lvert\epsilon_{\bf k}-\mu\rvert$ with $\epsilon_{\bf k}$ the bare band. The normalization and assumed gap shape are sources of uncertainty. This is a stiffness estimate without a self-consistent superconducting self-energy or a treatment of vortex renormalization. The code flags an estimate from $\rho_s(0.1T_{\rm pair})$ or a cap at $0.995T_{\rm pair}$ if a sign change is missing at the lower or upper stiffness bracket. We check the method explicitly for the close bulk comparison.

### 2.2 One-orbital baseline

[hund_sbmf.py](hund_sbmf.py) implements a bilayer slave-boson mean-field (SBMF) comparison motivated by [LPYW24] Appendix C and [Ch26b]. We set $J_\parallel=t_\perp=0$, use hole density $h=1-n_x$, and take the spinon hopping and interaction prefactors to be $g_t=h$, $g_J=1$ (pure) or $g_t=2h/(1+h)$, $g_J=4/(1+h)^2$ (Gutzwiller check). The bond and pairing coefficient is $3g_JJ_\perp/8$. We solve the linearized gap equation at fixed $n_x$. Identifying the exchange input directly with the effective one-orbital exchange is a baseline assumption. It bypasses the spin-correlation mapping used by [Ch26b].

## 3. Numerical checks and resolution

### 3.1 Implementation checks

[benchmarks_convergence.json](benchmarks_convergence.json) contains the numerical comparisons. All energies here are in hopping units. The FFT comparison uses free propagators, $T=0.05$, 512 positive frequencies and direct sums with $N_{\rm ref}=4096$, reporting the largest difference over the first 32 output frequencies. The constraint checks use $V=0.5$ at $(U,J,T)=(\infty,0.14,0.021)$ and $(7,0.5,0.025)$, with $\delta_z=0.15$ in the second case.

| Test | Result | Reference or interpretation |
|---|---:|---|
| FFT vs direct sums, $\Sigma_c,\Sigma_b,\Sigma_\zeta$ | $2.47, 2.47, 4.95$ in $10^{-4}$ | Finite-cutoff comparison |
| Slave-particle sum constraint and finite-$U$ occupation difference | residuals $<10^{-10}$ | $1$ and $0.15$, respectively |
| Boson gap equation, $J=0.14$ | $7.14285714$ | $1/J$ |
| BS matrix element $\tilde\Gamma^0_{00}$ | $9.93562775$ | Same-frequency direct sum agrees to $10^{-10}$ |
| Leading eigenvector frequency-reversal overlap | $+1.000000$ | Even at this test point |
| Normal-subtracted $\rho_s$ with zero gap | $0$ to numerical precision | Cancellation check by construction |
| Free $\rho_s$ at gap coefficient 0.2, $T=0.02$ | $0.2086$ | Free $T=0$ diamagnetic scale $0.3295$ |
| Hund dimer limit, $n_x=0.9999$, $J=1$ | $T_{\rm pair}=0.18687$ | $3/16=0.1875$ |
| Hund $2\Delta_{\rm MF}/T_{\rm pair}$, $J=0.60$, $n_x=0.60$ | $3.550$ | Weak-coupling BCS value $3.528$ |

### 3.2 Grids, cutoffs and bisection

The DSB grid uses $n_k=24$ points per direction in a quadrant, 512 positive Matsubara frequencies, BS window `M_win = 64` and internal sum `M_sum = 256`. The stiffness uses 256 frequencies. The Hund comparison uses $n_k=64$. The following refinements concern individual observables at specific inputs.

| Parameter | Values Tested | Leading $\lambda_{\mathrm{BS}}$ (or $T_{\mathrm{pair}}$) | Prod. vs Finest |
|---|---|---|---|
| `nk` ($V=0.5, U=\infty, J=0.14, T=0.021$) | `16 / 24 / 32 / 48` | `0.62684 / 0.62509 / 0.62497 / 0.62486` | `0.036%` |
| `nk` ($V=1.0, U=7, J=0.50, \delta_z=0.08, T=0.030$) | `16 / 24 / 32 / 48` | `0.74426 / 0.70912 / 0.71957 / 0.71964` | `1.46%` ($\Delta$: `0.006%`) |
| `N_freq` ($V=0.5, U=7, J=0.50, \delta_z=0.15, T=0.025$) | `256 / 512 / 1024 / 2048` | `1.01902 / 1.01923 / 1.01927 / 1.01928` | `0.006%` |
| `M_win` ($V=0.5, U=7, J=0.50, \delta_z=0.40, T=0.015$) | `1 / 8 / 16 / 32 / 64 / 128` | `1.1329 / 1.5355 / 1.5401 / 1.54044 / 1.540461 / 1.540462` | `4×10⁻⁷` |
| `M_sum` (same point) | `64 / 128 / 256 / 512` | `1.54046101 / 1.54046103 / 1.54046103 / 1.54046103` | `2×10⁻¹¹` |
| Hund SBMF `nk` ($J_\perp=0.8, n_x=0.60$) | `32 / 64 / 128 / 256` | `0.014660 / 0.014924 / 0.014922 / 0.014922` | `0.015%` |

**Temperature search.** The trajectory calculation scans 12 temperatures geometrically from $0.18t$ to $0.0035t$ and bisects the first detected crossing. A **zero** in a DSB pairing table means that the scan detected no crossing. The lower scan endpoint is about 16–24 K for the bulk hoppings and 19 K for the $-2\%$ film. A subthreshold onset or a narrow reentrant interval could go undetected. A positive stiffness estimate can lie below that scan endpoint because it uses the pairing state to extrapolate to lower temperature. The Hund calculation has a separate lower search limit of $10^{-5}t$.

For the bulk curves and their Shapley calculations, the final pairing bracket $[L,H]$ satisfies $H-L\le10^{-4}L$, with the previous absolute floor removed. We use its midpoint for $T_{\rm pair}$ and the paired state at $L$ for the stiffness. The scalar stiffness root has absolute tolerance $10^{-6}T_{\rm pair}$. For the film survey we keep the original rule $H-L\le\max(2\times10^{-4}t,0.05 L)$ and stiffness tolerance $10^{-4}T_{\rm pair}$ to isolate the change of exchange. The self-consistency tolerance is $4\times10^{-6}$ in hopping units. [Bulk peak checks](bulk_peak_checks.json) separate these tolerances from momentum-grid effects (Section 5.1). A relative bracket width for $T_{\rm pair}$ is **not** an error bar on $T_{\rm BKT}$. Varying the pairing state changes the whole stiffness calculation.

### 3.3 Comparison with the published pairing calculations

For [WY25] Fig. 2(c), the BS eigenvalue at the quoted peak temperature is consistently below 1. The last two columns use the respective BS thresholds and the separate benchmark search in [run_benchmarks_and_convergence.py](run_benchmarks_and_convergence.py).

| $V$ | $J_{\rm max}$ | $T_{\rm pub}$ | $\lambda_{\rm BS}(T_{\rm pub})$ | $T_{\rm pair}(1)$ | $T_{\rm pair}(0.625)$ |
|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.04 | 0.0073 | 0.5712 | 0.0043 | 0.0067 |
| 0.50 | 0.14 | 0.0210 | 0.6251 | 0.0120 | 0.0210 |
| 0.75 | 0.25 | 0.0410 | 0.5770 | 0.0210 | 0.0377 |
| 1.00 | 0.38 | 0.0640 | 0.5505 | 0.0307 | 0.0571 |

For [WY26] Fig. 1(a) at $V=0.5$, $U=7$, $J=0.5$ and $\delta_z=(0.10,0.15,0.20)$, the digitized $0.3T_{\rm pair}$ is $(0.0118,0.0123,0.0115)$. We obtain approximately $(0.0067,0.0076,0.0079)$ at threshold 1 and $(0.0100,0.0113,0.0116)$ at 0.625. The difference remains unexplained. The 0.625 choice is a sensitivity test against a theoretical benchmark. All 24 main bulk curves use 1. This systematic disagreement limits physical conclusions even when the numerical root is well resolved.

## 4. What the input data constrain

[Datasets and interpolation rules](datasets.py) are included with the calculation. The pressure arrays are interpolated linearly. The choices below vary the physical inputs and their mapping to the effective model. They do not constitute a probability distribution or independent samples.

**Bulk.** In the main calculation, $t$ and $t_{xz}$ follow [Yi25] Table I. From 0 to 80 GPa they change from 0.397 to 0.593 eV and 0.189 to 0.310 eV, respectively. We use the $d_{z^2}$ constrained random phase approximation (cRPA) $U$ of [Zh26] Fig. 2, extending it below 14.1 GPa with scaled points from [Ve26] Fig. 3. The resulting $U$ is 3.162 eV at 0 GPa, 4.179 eV at 30 GPa and 3.897 eV at 80 GPa. The alternative $U$ is taken from [Ve26]. In the main DSB runs $\mu$ is fixed to give bare $n_c=0.56$ at $T/t=0.01$ on the production grid. This prescription does not enforce a fixed interacting $n_c$.

| Bulk exchange in eV | 0 GPa | 15 GPa | 30 GPa | 50 GPa | 80 GPa | Construction |
|---|---:|---:|---:|---:|---:|---|
| `J_yi` | 0.136 | 0.303 | 0.713 | 0.561 | 0.126 | [Yi25] Fig. 3(a) |
| `J_zh8` | 0.141 | 0.229 | 0.286 | 0.341 | 0.215 | $8\lvert J_{z^2}\rvert$ from [Zh26] Fig. 6(b) at high pressure |
| `J_zh4` | 0.141 | 0.115 | 0.143 | 0.171 | 0.107 | $4\lvert J_{z^2}\rvert$ at high pressure |
| `J_se_ve` | 0.141 | 0.150 | 0.163 | 0.180 | 0.208 | $4t_z^2/U_z$ from [Ve26] Fig. 3, normalized at 0 GPa |

The last three share a 0 GPa anchor from bulk resonant inelastic X-ray scattering (RIXS) [Cx24] in the $S=1/2$ convention. Factors four and eight test different exchange normalizations. The spread at 30 GPa is about fivefold.

**Filling.** `bilayer_tb_occupations` diagonalizes the two-orbital tight-binding (TB) Hamiltonian in the two layer-parity sectors and integrates the orbital weights ($96^2$ grid in a quadrant, 0.01 eV smearing). For bulk stoichiometry $n_x+n_z=1.5$ in this input calculation.

- `dz_ch` uses [Ch26] Table 1, extended below 21.6 GPa with assumed $\delta_z=0$ at 0 GPa and 0.01 at 10 GPa. It gives 0.048, 0.071 and 0.111 at 18, 30 and 80 GPa.
- `dz_dmft_static` shifts that path to match the **single** [Cr23] Table 1 DMFT value 0.14 at 29.5 GPa. It gives 0.117, 0.140 and 0.180 at the same three pressures. The dynamic-screening check uses the anchor 0.24. Both shifted paths are set to zero below 12 GPa. Their low-pressure behavior is imposed.
- `dz_yi` is a TB sensitivity check from [Yi25] Table I, giving $-0.015$, $0.017$, $0.063$ at 0, 30, 80 GPa.

**Film strain.** [Yi et al., Fig. 3(b)](https://arxiv.org/pdf/2505.12733) give a separate exchange curve for strain. Its digitized rows run from tensile to compressive strain. `yi_strain_exchange` sorts **paired** strain and exchange values by increasing signed strain in percent before linear interpolation. For example, $-2.00\%$ lies between $-2.05\%$ (0.288 eV) and $-1.53\%$ (0.247 eV), giving
$$
J_{\rm Yi}(-2\%)=0.288+\frac{0.05}{0.52}(0.247-0.288)=0.28405769\ {\rm eV}.
$$
The strain and doping calculations of **both** models share this function. Hydrostatic `J_yi` in bulk uses a different table, [Yi25] Fig. 3(a).

The RIXS alternative uses the bulk $0.141\pm0.007$ eV [Cx24] times the ratio of film to bulk exchange reported by [Zhong et al.](https://arxiv.org/pdf/2502.03178). At $-2\%$ this gives $0.141\times44.4/35.0=0.17887$ eV, about $0.38t$ for $t=0.468$ eV. This is a magnetic scale. Its relation to the effective $0.1t$ film coupling illustrated in [WY26] is model dependent. We take $U=3.16$ eV in the AP film DSB runs. The $U=4$ and 2 eV labels on TB tables refer to separate input band calculations.

## 5. Comparison along the experimental trajectories

The [trajectory data](trajectories_results.json) include all pressure points, the sensitivity cases, experimental arrays and the Shapley calculations. [Supplementary data](supplement_checks.json) give the film controls at TB occupations. All temperatures below are in kelvin unless indicated otherwise. Rounding describes the calculations and does not represent experimental precision.

![Bulk exchange and filling, the 24-curve range, stiffness estimates and parameter contributions](fig1_bulk_pressure_and_shapley.png)

### 5.1 Bulk $\mathrm{La_3Ni_2O_7}$ under hydrostatic pressure

[Li et al., Fig. 4 and text](https://arxiv.org/pdf/2404.11369) report an onset maximum of 83 K near 18 GPa (18.2 GPa for run 2) and 38 K at 80.2 GPa. Their midpoint uses $R_{\rm mid}=(R_{\rm onset}+R_{\rm 2K})/2$. The digitized midpoint is highest near 22 GPa (64.7 K), whereas the zero-resistance points reach 12 K at 18 GPa and fall to 3.4 K at 50 GPa. The zero-resistance data in this comparison stop there. The quoted 83 K is **onset**, not the zero-resistance target for the stiffness calculation.

**Bulk survey.** We use 24 combinations of three hybridizations, four exchanges and two fillings (`dz_ch` and `dz_dmft_static`) at `U_zh` and BS threshold 1. The grid is $P=(0,15,18,22,30,40,50,60,70,80)$ GPa. A peak here means the largest **sampled** value, including the ambient point. We cannot locate an extremum between pressure samples from this test. The [independent tabulation](revision_checks.json) compares every 18 GPa value with the largest value on its own curve.

**Why the 18 GPa assignment changed.** For `V_2txz|J_zh8|dz_dmft_static|U_zh|bs1` the earlier 5% stopping rule gave $T_{\rm BKT}=114.72$ K at zero pressure and 117.03 K at 18 GPa. The apparent advantage of 2.31 K was small enough to require a tighter pairing calculation. Repeating the bisection with $H-L\le10^{-4}L$ and no absolute floor gives **114.50 K at 0 GPa and 113.85 K at 18 GPa** on the production grid. The value at 15 GPa is 112.90 K. The maximum shifts to 0 GPa. The ambient-pressure value is spurious as a description of the experiment.

[Focused calculations](bulk_peak_checks.json) repeat the whole curve with $n_k=40$ at fixed production chemical potential. They also test the effect of recomputing $\mu$ at the finer grid's bare filling. Neither refinement resolves a maximum at 18 GPa. Mesh effects and uncertainty in the gap normalization are separate from the precision of a scalar root.

**Comparison with measured criteria.** The table uses the subset $P=(0,18,30,50,80)$ GPa for displaying temperatures. For the root-mean-square errors (RMSEs), we linearly interpolate the full theory grid to **each criterion's own** tabulated pressures at $P\ge15$ GPa. The onset datum at 80.2 GPa uses the 80 GPa theory endpoint. Each experimental point has equal weight within its criterion. The RMSEs are descriptive and do not weight the choice of inputs. Ch denotes the TB path, S the static-DMFT shift, and Ve the scaled exchange from [Ve26].

### 5.2 Filling and exchange contributions to the bulk pressure change

We decompose $T_{\rm pair}(P_b)-T_{\rm pair}(P_a)$ for four input choices. For a subset $S$ of the five inputs $(\delta_z,J_\perp,t,V,U)$ let $f(S)$ be the pairing temperature with the inputs in $S$ taken from $P_b$ and all others from $P_a$. Each change in $t$ also changes the conversion to kelvin. The Shapley contribution is the average increment over all orders of switching the inputs,
$$
\phi_i=\sum_{S\subseteq N\setminus\{i\}}
\frac{\lvert S\rvert!\,(4-\lvert S\rvert)!}{5!}
\big[f(S\cup\{i\})-f(S)\big].
$$
The code evaluates all 32 subsets per interval. [Verification](verify_revision.py) independently averages the 120 permutations using the saved temperatures. The sum identity checks the arithmetic. It does not make the decomposition causal or remove the effect of undetected low-temperature crossings. In particular, the intervals are labeled by their endpoints because some calculations increase from 30 to 80 GPa.

![Hydrostatic film pressure, rare-earth substitution, oxygen tuning and the one-orbital comparison](fig2_films_doping_and_hund.png)

### 5.3 Strained films, lanthanide substitution and hydrostatic pressure

**Epitaxial strain at ambient pressure.** The table uses [Yi25] TB occupations at $n_x+n_z=1.5$, $V=t_{xz}$, the chemical potential for the tabulated bare $n_x$, and $r=8$. Each temperature pair is $T_{\rm pair}/T_{\rm BKT}$. The last column gives the separate one-orbital baseline of Section 5.5.

| Strain (%) | $\delta_z$ | $n_x$ | $J_{\rm Yi}$ (eV) | DSB, Yi (K) | DSB, RIXS (K) | Hund, Yi (K) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | −0.0146 | 0.4854 | 0.1370 | 41.0 / 38.9 | 41.0 / 38.9 | 0.124 |
| −1.2 | −0.0308 | 0.4692 | 0.2189 | 133.4 / 104.8 | 119.8 / 87.7 | 0.663 |
| −2.0 | −0.0615 | 0.4385 | 0.2841 | 135.4 / 99.8 | 124.7 / 73.2 | 1.329 |
| −4.1 | −0.1352 | 0.3648 | 0.5925 | 54.9 / 45.8 | — | 40.977 |

The Yi DSB values rise from 0 to moderate compression and fall by $-4.1\%$. We do not distinguish a unique maximum between $-1.2\%$ and $-2\%$ at this resolution. Both hopping and filling also change along the path. The similar 0% results at the two exchange values reflect the coarse temperature search. The missing RIXS entry means that we use no magnetic measurement at that strain.

[Zhong et al.](https://arxiv.org/pdf/2502.03178) discuss onsets near 12 K on LAO ($-1.2\%$) and above 40 K on SLAO ($-2\%$). For example, [Osada et al.](https://arxiv.org/pdf/2608.17745) report 41 K onset and 6 K zero resistance in the Sm film. The TB-based DSB pairing scale overshoots these onsets, and the stiffness estimate at $-2\%$ overshoots the Sm zero-resistance point. The 0% model pairing also lacks a counterpart in ambient-pressure bulk. The $-4.1\%$ calculation is a separate model point.

**Fixed-filling control.** `C_strain_and_Ln.strain` instead uses the common bare $n_c=0.56$. For $-2\%$ and $V=t_{xz}$, $\delta_z=0$ or $+0.06$ gives no detected pairing for either exchange. At $\delta_z=+0.14$ the Yi result is $129.3/66.9$ K and the RIXS result $115.5/41.1$ K. Mixing this control with the negative-$\delta_z$ TB rows above would conflate an exchange change with a filling change.

**Rare-earth substitution at ambient pressure (Fig. 2b).** For Pr, Nd, Sm, Dy, Eu, Y at similar in-plane lattice spacing, [Os26] gives decreasing $c$ (about 20.73 to 19.85 Å), with onsets 47, 42, 41, 20, 10 K and no observed transition for Y. This is a different path from changing the substrate. With the assumed law $J(c)=J_{\rm RIXS}(-2\%)(20.51\,{\rm \AA}/c)^7$, $V=t_{xz}$, and common bare $n_c=0.56$, the fixed $\delta_z=0.02,0.06$ cases have no detected pairing. At $\delta_z=0.14$, $T_{\rm pair}$ rises from 112 to 125 K. The exponent 14 check at 0.06 also gives no crossing.

[The supplement](run_supplement.py) tests a negative fixed $\delta_z=-0.06$ and an illustrative linear shift $\delta_z=-0.06+0.08(20.73-c)/0.88$ with $c$ in Å and bare $n_x=0.5+\delta_z$. The latter moves toward the suppressed pairing region near half filling. This assumed shift is not a measured occupation trajectory. A separate positive-filling control uses the interpolated $J_{\rm Yi}(-2\%)$ as the anchor for the same seventh-power law.

**Hydrostatic compression of strained films (Fig. 2a).** [Osada et al., Figs. 3–4](https://arxiv.org/pdf/2608.17745) resolve a high and, at elevated pressure, a low resistive transition. The higher feature reaches 67 K for Sm and 73 K for Nd at 16 GPa. In the distinct (La,Pr)/(La,Sr) bilayer heterostructure, [Q. Li et al., Fig. 4](https://arxiv.org/pdf/2507.10399) report onset near 35.5 K at ambient pressure, 61.5 K at 9 GPa and 55 K at 13 GPa.

Our inputs for pressurized films are scenarios. With $s=P/(20\,{\rm GPa})$ we set $t=0.468(1+0.065s)$, $t_{xz}=0.201(1+0.079s)$, $U=3.16+0.69s$ in eV, and $J=0.17887(1+\alpha s)$ eV with $\alpha=0.11,0.34,1.15$ motivated by bulk compression. Even the fastest path (`J_yi_slope`) starts at **RIXS** exchange. It has no dependence on the Yi strain interpolation.

At $\alpha=0.34$ and $V=t_{xz}$, setting $\delta_z=0.065s$ gives no crossing. The table shows what happens for $\delta_z=0.06+0.08s$. The measured high/low features are given separately. A dash indicates no second value in the comparison data.

| GPa | Sm high / low | Nd high / low | $V=t_{xz}$ pair / BKT | $V=2t_{xz}$ pair / BKT |
|---:|---:|---:|---:|---:|
| 0 | 41 / — | 42 / — | 0 / 0 | 0 / 0 |
| 8 | 53.9 / 35.2 | 61.2 / — | 110 / 69 | 85 / 74 |
| 12 | 65.9 / 31.5 | 69.6 / 50.0 | 120 / 61 | 153 / 111 |
| 16 | 67.0 / 29.7 | 73.0 / 49.1 | 128 / 58 | 195 / 86 |
| 20 | 65.0 / 28.1 | 68.9 / 49.1 | 133 / 56 | 216 / 61 |

The stiffness estimates reach tens of kelvin, but the chosen path misses the ambient-pressure transition and its pairing scales generally exceed the higher feature. There is no assumed identification of the lower film feature with a BKT transition. Neither path isolates a film exchange contribution experimentally.

### 5.4 Film hole doping

[Liu et al., Fig. 4(f)](https://arxiv.org/pdf/2603.12196) estimate the oxygen excess $\delta_O$ using two anchors. Near the optimum $\delta_O\simeq0$. The metallic end is estimated at $0.21\pm0.05$, using Ca-doped and bulk comparisons. We take added holes per Ni to be approximately $\delta_O$ and use $n_x+n_z=1.5-\delta_O$ in the TB calculation. This is a nominal conversion, especially on the oxygen-deficient side. We compare **onset** with pairing and report **50% resistance** alongside the stiffness estimate. Neither observable directly measures the orbital partition.

We use the $-2\%$ film exchange for every oxygen value. The next table uses $V=t_{xz}$, $U=3.16$ eV and the [Yi25] $U=4$ eV band table without a $\gamma$ pocket. The DSB columns give $T_{\rm pair}/T_{\rm BKT}$ in kelvin. The last column uses the alternative band offset with a $\gamma$ pocket at the Fermi level at zero doping.

| $\delta_O$ | Measured onset / 50% | TB $(\delta_z,n_x)$ | RIXS pair / BKT | Yi pair / BKT | $\gamma$ at $E_F$, RIXS pair |
|---:|---:|---:|---:|---:|---:|
| −0.16 | 48.1 / 26.0 | −0.136, 0.524 | 129.3 / 41.3 | 147.7 / 70.9 | 0 |
| −0.08 | 47.4 / 41.8 | −0.098, 0.482 | 129.3 / 68.1 | 141.6 / 93.8 | 0 |
| 0 | 44.8 / 39.2 | −0.061, 0.439 | 124.7 / 73.2 | 135.4 / 99.8 | 0 |
| +0.04 | 42.0 / 30.8 | −0.043, 0.417 | 121.6 / 82.6 | 124.7 / 100.3 | 103 |
| +0.16 | 33.0 / 14.5 | +0.014, 0.354 | 0 / 0 | 0 / 0 | 112 |
| +0.21 | 0 / 0 | +0.029, 0.319 | 0 / 0 | 0 / 0 | 112 |

- With the negative initial $\delta_z$, hole doping moves the $z$ orbital toward one electron. At either exchange the calculated onset is already lost on the sampled grid at $+0.16$ where the measured onset is still 33 K. The RIXS heuristic $0.3T_{\rm pair}$ gives 37.4 K at zero doping, close to the 39.2 K midpoint there, but the stiffness estimate increases to 82.6 K at $+0.04$ as the measured midpoint falls. A match at one point does not recover the curve.
- Lowering the TB energy offset to 0.38 eV to bring the $\gamma$ pocket to $E_F$ gives $\delta_z=+0.072$ at zero doping and $+0.208$ at $+0.21$. Pairing then appears on adding holes in the RIXS case. This alternative changes the band structure as well as the initial occupation. The two results illustrate sensitivity to the hole partition.
- The linear check $\delta_z=\delta_O$ with $J=0.1t$ gives no crossing at $\delta_O=0$ but $T_{\rm pair}=52.5$ K at $+0.21$. Negative $\delta_O$ can introduce vacancy scattering and disrupt apical exchange paths. The clean calculations omit both effects.

The data file also includes the $U=2$ eV TB occupation check, doubled hybridization, a shifted linear path and exchange dilution by $(1-\lvert\delta_z\rvert)^2$. In the TB checks the band table changes the occupations used as inputs, while the DSB energy scales remain those of the reference film. The supplemental and main film calculations now use the same scan, chemical potential prescription and bisection for the same TB point.

### 5.5 One-orbital Hund comparison

These are **pairing** temperatures in kelvin for the direct-exchange SBMF baseline, with $n_k=64$. They should be distinguished from the DSB stiffness temperatures and from a measured resistive transition.

**Epitaxial strain.** At $0,-1.2,-2.0,-4.1\%$, respectively, the corrected Yi result is $0.124,0.663,1.329,40.977$ K (Section 5.3). It **increases with compression** on this grid even though $n_x$ decreases. The exchange simultaneously increases from 0.137 to 0.593 eV. The RIXS route gives $0.132,0.298,0.368$ K for the first three strains. At $-2\%$, neither baseline reaches the observed onset above 40 K. The calculated 41 K with Yi exchange is at $-4.1\%$.

**Hole doping.** The following runs all use the same `TB_no_gamma_U4` occupations. The corrected $-2\%$ exchange is 0.28406 eV ($0.607t$). The other two exchange choices are controls.

| $\delta_O$ | −0.16 | −0.08 | 0 | +0.04 | +0.16 | +0.21 |
|---|---:|---:|---:|---:|---:|---:|
| Yi | 6.392 | 1.633 | 1.329 | 1.522 | 1.576 | 0.410 |
| RIXS | 0.814 | 0.383 | 0.368 | 0.465 | 0.623 | 0.178 |
| $0.8t$ | 27.452 | 12.787 | 6.325 | 5.942 | 3.248 | 0.889 |

The corrected Yi series falls overall but has a small rise from 0 to $+0.16$. Only the $0.8t$ row falls at every step. The equality of the $-2\%$ strain and undoped film results at the same inputs is a cross-check. Small temperatures can be sensitive to the position of the Fermi level between momentum samples. We do not interpret the small reversals as resolved physical structure.

**Other paths.** Pure SBMF in bulk gives a maximum of 529.6 K at 30 GPa with Yi exchange, versus 83 K onset near 18 GPa. The peak pairing scales are 14.3, 1.0 and 1.8 K for `J_zh8`, `J_zh4` and `J_se_ve`. The Gutzwiller check gives 1690 K for Yi and 157 K for `J_zh8`. In the separate AP lanthanide scenario, fixed $n_x=0.50$ and $J_{\rm RIXS}(c)\propto c^{-7}$ give 0.57 K for Pr and 1.46 K for Y. That change runs counter to the measured trend across the substituted films. It says nothing about the sign of the substrate-strain response.

## 6. Scope and remaining uncertainty

The comparison is conditional on the chosen Hamiltonian, numerical implementation and input paths. The 24 bulk combinations sample conventions and orbital fillings from different calculations. For films under pressure and for the lanthanide series, the calculations here lack independently specified, structure-specific input tables for $J_\perp(P)$ and $\delta_z(P)$. A direct determination of the initial $z$ occupation and its change with oxygen content would discriminate between the two TB doping scenarios.

The BS benchmark mismatch in Section 3.3, the effective hybridization convention and the gap used for the stiffness remain important even after numerical refinement. The minimal calculation omits competing density-wave order, explicit Hund and oxygen ligand degrees of freedom, vacancy disorder and fluctuation dynamics beyond the assumed stiffness criterion. A zero-pressure pairing state in the model is therefore a discrepancy with experiment. It does not constitute evidence for superconductivity in bulk at ambient pressure.

The open question is whether one consistent set of independently constrained material inputs and transition criteria can reproduce the bulk pressure maximum and decline, film hydrostatic response and calibrated doping curve together. The present tests leave that question open.

## 7. Reproduction

Use Python 3.10 or later with NumPy, SciPy and Matplotlib. Run `bash reproduce_all.sh` in this folder to regenerate the benchmarks, trajectories, supplement, focused bulk checks and figures in sequence on one CPU thread. Run `python3 verify_revision.py` for fast checks of the saved results. See [README.md](README.md) for the individual commands and interpretation of the data fields.

## 8. References

- `[WY26r]` J. Wang & Y.-f. Yang, [arXiv:2606.15298v2](https://arxiv.org/abs/2606.15298v2) (17 Sep 2026).
- `[WY26]` J. Wang, S.-Y. Yuan & Y.-f. Yang, [arXiv:2606.04821v2](https://arxiv.org/abs/2606.04821v2) (15 Jun 2026, revised 24 Aug 2026).
- `[WY25]` J. Wang & Y.-f. Yang, *Phys. Rev. B* **111**, 014512 (2025) [arXiv:2408.09774v3](https://arxiv.org/abs/2408.09774v3).
- `[QY23]` Q. Qin & Y.-f. Yang, *Phys. Rev. B* **108**, L140504 (2023) [arXiv:2308.09044v2](https://arxiv.org/abs/2308.09044v2).
- `[Ch26b]` Z. Chen, J.-H. Ji, Y.-B. Liu, M. Zhang & F. Yang, [arXiv:2603.14519v5](https://arxiv.org/abs/2603.14519v5) (15 Jul 2026).
- `[LPYW24]` C. Lu, Z. Pan, F. Yang & C. Wu, *Phys. Rev. Lett.* **132**, 146002 (2024) [arXiv:2307.14965v3](https://arxiv.org/abs/2307.14965v3).
- `[Yi25]` X.-W. Yi, W. Li, J.-Y. You, B. Gu & G. Su, *Phys. Rev. B* **112**, L140504 (2025) [arXiv:2505.12733v1](https://arxiv.org/abs/2505.12733v1).
- `[Ch26]` W.-Y. Chen, C.-Q. Chen et al., [arXiv:2511.01801v2](https://arxiv.org/abs/2511.01801v2) (1 Nov 2026).
- `[Zh26]` J. Zhou, R. Song & H. Lu, [arXiv:2608.02261v1](https://arxiv.org/abs/2608.02261v1) (3 Aug 2026).
- `[Ve26]` D. Verraes, T. Braeckevelt, N. Bultinck et al., [arXiv:2502.19501v3](https://arxiv.org/abs/2502.19501v3) (24 Feb 2026).
- `[Cr23]` V. Christiansson, F. Petocchi & P. Werner, *Phys. Rev. Lett.* **131**, 206501 (2023) [arXiv:2306.07931v2](https://arxiv.org/abs/2306.07931v2).
- `[Cx24]` X. Chen et al., *Nat. Commun.* **15**, 9597 (2024) [arXiv:2401.12657v1](https://arxiv.org/abs/2401.12657v1).
- `[Zd25]` H. Zhong et al., [arXiv:2502.03178v5](https://arxiv.org/abs/2502.03178v5) (9 Jun 2026).
- `[Cx26]` X. Chen, W. Zhang, F. Peng, T. Cui et al., [arXiv:2604.21899v2](https://arxiv.org/abs/2604.21899v2) (24 Apr 2026).
- `[Li25]` J. Li et al., *Natl. Sci. Rev.* **12**, nwaf220 (2025) [arXiv:2404.11369](https://arxiv.org/abs/2404.11369).
- `[Os26]` M. Osada et al., *Nat. Mater.* (2026), `s41563-026-02695-3` [arXiv:2608.17745](https://arxiv.org/abs/2608.17745).
- `[Lq26]` Q. Li, J. Sun, S. Bötzel et al., *Nat. Commun.* **17**, 3276 (2026) [arXiv:2507.10399](https://arxiv.org/abs/2507.10399).
- `[Lu26]` Y. Liu, B. Y. Wang, J. Li et al., *Phys. Rev. X* **16**, 041050 (2026), [arXiv:2603.12196v2](https://arxiv.org/abs/2603.12196v2).
- `[Wa26]` M. Wang, B. Hao, W. Sun et al., *Phys. Rev. Lett.* **136**, 066002 (2026) [arXiv:2508.15284](https://arxiv.org/abs/2508.15284).
