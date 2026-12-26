# PC-005953 · When laser dressing biases a field-free MgO gap fit

**Partial result.** The field samples and classification scores below apply **only when the dephasing time is known exactly**, $T_2=2.0$ fs, with assumed phase noise $\sigma_\Phi=0.10$ rad. This is a four-band tight-binding simulation on two one-dimensional momentum lines. A failure means that the absolute error of a noiseless reconstruction exceeds one local, phase-only standard error. Passes can recur at higher fields. The first failing sample is not a sharp boundary.

At $45^\circ$, even fields below $0.009$ a.u. can fail. With the original propagation and a uniform 0.010 eV trial-gap grid, $1600$ nm at $0.007$ a.u. gives a bias of $+0.0293$ eV against $0.0156$ eV. At $1300$ nm and $0.008$ a.u. the corresponding values are $+0.0293$ and $0.0127$ eV. The lower-field scan and numerical checks are in §3.

<!-- main-results -->

Removing valence–conduction feedback returns the input gap **by construction** when the control and templates match. Changing only the template $T_2$ to 1.8 or 2.2 fs produces failures even without dressing (§4). Thus an error above the phase-only uncertainty does not by itself identify dressing in an experiment.

## 1. Benchmark and relation to the open question

The target $P_0$ is the field-free direct gap at $\Gamma$. [Zhao et al., Methods](https://arxiv.org/html/2507.03791v2) report a measured MgO gap of about 7.8 eV. We set $P_0=7.800$ eV in the equilibrium Hamiltonian before calculating the harmonic spectra. Only the model input has this precision. No uncertainty of a laboratory reference is folded into the errors.

[Zhao et al.](https://arxiv.org/abs/2507.03791) relate orientation-dependent MgO emission to coupling of Floquet bands. [Pillai, Manchon and Attaccalite](https://arxiv.org/abs/2611.00354) calculate harmonic currents and quasienergies in periodic tight-binding systems. [Uzan-Narovlansky et al.](https://arxiv.org/abs/2309.13003) probe an effective separation between **conduction** bands. Here the observable is an error in the **equilibrium valence-to-conduction** gap inferred with a field-free template. Our estimator uses two-color phase information in the spirit of [Vampa et al.](https://doi.org/10.1103/PhysRevLett.115.193603) and fits a single rigid energy shift.

The contribution is a conditional map of that error and a test of one dimensionless predictor. A boundary from measurements or first-principles simulations, as sought in the problem, remains open.

## 2. What is simulated and what is fitted

### 2.1 Hamiltonian and pulse

The rocksalt basis consists of O $2p_x,2p_y,2p_z$ and Mg $3s$, with $a=4.212$ Å. The hopping integrals $(V_{pp\sigma}^{OO},V_{pp\pi}^{OO},V_{ss\sigma}^{\rm MgMg},V_{sp\sigma}^{O{\rm Mg}})$ are $(0.18,0.08,-0.48,1.90)$ eV. On-site offsets set the top valence energy to zero and the conduction energy to $P_0$ at $\Gamma$. For example, writing $c_i=\cos(k_i a/2)$ and $s_i=\sin(k_i a/2)$,
$$
\begin{aligned}
 H_{xx}&=\epsilon_p+2(V_{pp\sigma}+V_{pp\pi})c_x(c_y+c_z)+4V_{pp\pi}c_yc_z,\\
 H_{xy}&=-2(V_{pp\sigma}-V_{pp\pi})s_xs_y,\qquad
 H_{xs}=2iV_{sp\sigma}s_x,\\
 H_{ss}&=\epsilon_s+4V_{ss\sigma}(c_xc_y+c_yc_z+c_zc_x).
\end{aligned}
$$
Cyclic permutations and Hermiticity specify the rest (`mgo_sbe.c`, `params_theory.py`). The magnitude of the projected dipole at $\Gamma$ is $d_0=a V_{sp\sigma}/P_0\simeq1.939$ atomic units.

We use atomic units, including $\hbar=1$, and $\omega=45.56335/\lambda_{\rm nm}$, with 1 a.u. of field taken as $51.422067$ V/Å. The vector potential along $\hat{\mathbf e}=(\cos\varphi,\sin\varphi,0)$ is
$$
 A(t)=-\frac{F_0}{\omega}\cos^2\!\left(\frac{\pi t}{2t_m}\right)
 \left[\sin(\omega t)+\frac{0.05}{2}\sin(2\omega t+\theta)\right],
 \quad |t|\le t_m,\qquad 2t_m=16\,\frac{2\pi}{\omega}.
$$
$F_0$ is the nominal amplitude of the fundamental in the model. $F(t)=-\dot A(t)$ and $\mathbf k(t)=\mathbf k_0+A(t)\hat{\mathbf e}$. The $0^\circ$ and $45^\circ$ lines sample one period, respectively $4\pi/a$ and $4\sqrt2\pi/a$, with uniform midpoint weights. These are symmetry cuts through $\Gamma$, without a transverse Brillouin-zone integral.

### 2.2 Forward calculations

* **Full** (mode 0). Start with the filled valence projector. For each time step, rotate the density matrix to the midpoint eigenbasis, propagate each entry by $\exp\{[-i(E_i-E_j)-\gamma_{ij}]\Delta t\}$ and rotate back. $\gamma_{ij}=1/T_2$ across the valence–conduction sectors and zero otherwise. Evaluate $j=-{\rm Tr}(\rho\,\partial_{k_\parallel}H)$ at the half step and sum currents over momenta before taking the spectrum.
* **Undressed template** (mode 3). Keep the same accelerated momenta, field-free velocities and source. Project the previous coherence onto the current conduction and valence subspaces. In the midpoint basis evolve only $x_{cv}$ with
$$
 \dot x_{cv}=-[1/T_2+i(g_{cv}+\delta)]x_{cv}
             -F(t)v_{cv}/g_{cv},\qquad
 g_{cv}=E_c-E_v,\qquad v_{cv}=\langle c|\partial_{k_\parallel}H|v\rangle.
$$
  Here $\delta$ is a trial scissor shift. Occupations stay at equilibrium and the current is $-2\,{\rm Re}\sum_{cv}x_{cv}^*v_{cv}$. This definition of removing dressing drops feedback, depletion and the population current together. Transport within each subspace is retained. A full-versus-template difference therefore cannot be assigned uniquely to a Stark shift.
* **Adiabatic diagnostic** (mode 4). On either symmetry line there is one optically coupled pair. At zero scissor shift replace its transition energy $g$ by $\sqrt{g^2+4|F(t)d_\parallel|^2}$, keeping the mode-3 source and occupations, with $|d_\parallel|=|v_{cv}|/g$. This tests the effect of adding just a specified instantaneous shift. We also store the interband current from mode 0 with its populations and feedback still evolving.

### 2.3 Observable, uncertainty and decision rule

At $\theta=j\pi/4$ for $j=0,1,2,3$, integrate the windowed spectral power $|\Omega\widetilde j(\Omega)|^2$ over orders $q\pm0.35$ with seven midpoint samples. The time window is the same cosine squared as in the envelope. Use even orders from the largest even integer $\le P_0/\omega$ (at least 2) to the larger of $q_{\min}+14$ and the even part rounded down from $\lceil(P_0+16\,{\rm eV})/\omega\rceil$, capped at 50. These reference-dependent windows are part of the synthetic benchmark.

Let $A_q=\langle I_q\rangle_\theta$ and $B_q e^{-i\Phi_q}=2\langle I_q e^{-2i\theta}\rangle_\theta$. The four phases define this estimator for the finite pulse. A harmonic must satisfy $B_q\ge10^{-3}B_{\max}$ and $B_q/A_q\ge0.05$. We require at least two such harmonics in both the full and undressed data for a paired comparison. An unresolved spectrum is never counted as a pass.

For each observation, fix its own mask and weights throughout the fit. Write $\Phi_q^{(3)}(\delta,T)$ for a template phase at dephasing time $T$. Minimize
$$
 L(\delta)=2\sum_q w_q\big[1-\cos(\Phi_q^{\rm obs}-\Phi_q^{(3)}(\delta,T))\big],
 \qquad w_q^{-1}=\sigma_\Phi^2\!\left[1+(0.03 B_{\max}/B_q)^2\right].
$$
The estimate is $P=P_0+\widehat\delta$. The stated retrieval uncertainty uses the local sensitivity of that same library at the **reference** gap,
$$
 D_q=\frac{\arg\exp\{i[\Phi_q^{(3)}(+h,T)-\Phi_q^{(3)}(-h,T)]\}}{2h},
 \qquad \sigma_{\rm ret}=\left(\sum_q w_qD_q^2\right)^{-1/2},
 \qquad z=\frac{|P-P_0|}{\sigma_{\rm ret}} .
$$
**Fail if $z>1$**, using unrounded values. This is a local Fisher estimate for independent phase errors with fixed weights. The inputs are noiseless. The test compares systematic displacement with a specified noise scale. It is neither an absolute signal detectability test nor a confidence statement about a misspecified model. Weak harmonics can satisfy the relative cuts. The uncertainty excludes dephasing, field calibration, model error, numerical error and competing minima.

### 2.4 Numerical settings compared

| Label in `data/fields.csv` | $N_k$ | Steps/cycle | Trial gaps and sensitivity |
|---|---:|---:|---|
| `posted_method` | 64 | 128 | Original 0.10 eV search and local refinement, $h=0.020$ eV |
| `review` | 64 | 128 | Uniform 0.010 eV grid, $h=0.010$ eV |
| `fine` | 256 | 256 | Uniform 0.010 eV grid, $h=0.010$ eV |
| `fine_20meV` | 256 | 256 | Every second trial of `fine`, $h=0.020$ eV |

The posted fit (`run_suite12.py`, `refine_suite12.py`) pooled 0.020 eV neighborhoods of the reference, coarse full and coarse adiabatic fits. Its local search sometimes returned a sampled value without interpolation because adjacent spacings differed. We retain that calculation for direct comparison, flagging local edges with `old_edge`. The uniform scans search $\delta\in[-0.40,+0.80]$ eV. They fit a parabola through the best grid value and its two neighbors unless the loss is already zero. We report an interval endpoint separately as `edge`. A `slip` flags a difference above 0.15 eV between the fitted minimum and the one found by downhill steps starting at the reference. No field values are interpolated.

## 3. Field scan and returns to passing

The nominal scan covers 800, 1030, 1300, 1600 and 2000 nm. The original $0^\circ$ fields in $10^{-3}$ a.u. were 6, 9, 12, 15, 18, 21, 25, 30, 35 and 40. At $45^\circ$ the original list was 9, 12, 15, 18, 21, 25, 30 and 36. We added **4, 5, 6, 7 and 8** at each of the five wavelengths. The previous first failures at $45^\circ$ for 1030, 1600 and 2000 nm were at the old lower scan limit. At 1300 nm the old pass at 9 also hid a failure at 8.

On the `review` grid, 13 of the 25 added pairs pass, 5 fail and 7 are unresolved. All five 800 nm additions and the two lowest fields at 1030 nm are unresolved. For 800 nm we therefore checked an additional midpoint, 0.0085 a.u., separately. It passes with $-0.0458$ against $0.0607$ eV on `review` and $-0.0206$ against $0.1663$ eV on `fine` (`data/weak_800.json`). The large uncertainty illustrates why a pass need not indicate a precise measurement. The original local retrieval at this midpoint also passes, with a bias of $-0.04555$ eV and an error scale of 0.06099 eV (`data/weak_800_posted.json`). All extra 800 nm checks are excluded from the regular scans and aggregate scores.

<!-- pairs -->

The previously reported return to passing is real in the posted fit. At $0^\circ$ and 1030 nm it fails at 0.009 and 0.012 a.u. and passes at 0.015, 0.018 and 0.021 a.u. The 0.015 label is sensitive to fitting resolution. A second example occurs at $45^\circ$ and 1300 nm, where `review` gives $z=2.306$ at 0.008, $0.074$ at 0.009 and $1.558$ at 0.012 a.u. Both the phase projection onto a gap shift and the precision of that projection can vary nonmonotonically with field.

At 800 nm the uniform scan is especially sensitive to the cuts. With 256 momenta the first resolved regular pair at 0.008 a.u. fails. Additional samples on this mesh show a pass at 0.00786 and a failure at 0.00787 a.u. The full spectrum's $B_4/A_4$ rises from 0.04994 to 0.05024. Orders 6 and 8 are retained at both fields, and order 4 enters at the latter. The bias **decreases** from $+0.392$ to $+0.190$ eV as the quoted uncertainty drops from 0.399 to 0.085 eV. The change of label reflects the choice of observable. These two fields do not locate a physical transition to five decimals.

<!-- convergence -->

## 4. What the dressing-removed control tests

At matched $T_2$, `df_undr = mdfs[i0_exact]` in `run_suite12.py` and `df_u = mdfs[i0]` in `refine_suite12.py`. Thus $\Phi_q^{\rm obs}=\Phi_q^{(3)}(0,2\,{\rm fs})$ for every retained order. Every term in $L$ is nonnegative and $L(0)=0$. The true gap is a grid minimizer **by construction**, irrespective of the weights. This is a useful consistency check of the inverse calculation. It gives no independent evidence for the uniqueness of the fit, for the accuracy of $T_2$, or for the physical origin of all of the full-simulation bias.

All **186** originally paired rows have `fit_undr.chi2_min = fit_undr.rmse = 0`. Those diagnostics describe the grid point. The old routine could still move the estimate away from it by fitting a parabola to asymmetric losses. The original median absolute displacement was zero and the maximum was 0.005545 eV. The uniform fits preserve exact matches.

**Mismatch test.** We now hold fixed the undressed mode-3 data at $T_2=2.0$ fs, the true gap, harmonic mask and weights. Only the dephasing time of the trial library changes. $D_q$ is recomputed for the assumed library. In contrast, `suite5_convergence.json` varied the dephasing of data and templates together. For the `review` grid, $0^\circ$, 1030 nm, $F_0=0.009$ a.u., five harmonics survive.

| Template $T_2$ (fs) | $P_{\rm undr}-P_0$ (eV) | $\sigma_{\rm ret}$ (eV) | $z$ | Decision |
|---:|---:|---:|---:|:---|
| 1.8 | +0.07107 | 0.02518 | 2.822 | Fail |
| 2.0 | 0 | 0.02090 | 0 | Pass |
| 2.2 | −0.04001 | 0.02016 | 1.985 | Fail |

Across the original 186 paired settings, **49/186** undressed fits fail with 1.8 fs templates and **41/186** with 2.2 fs templates. The matched count is **0/186**. Including the added regular field samples, the counts are 59, 46 and 0 out of 204. Restricting to the 107 paired nominal MgO settings at 800–2000 nm gives 39, 29 and 0. The counts use the same observed spectra at each assumed dephasing time. See `data/t2_mismatch.csv` and `fig3_mechanisms_and_control.png`.

Repeating just this example with 256 momenta and 256 steps per cycle gives $+0.06892$ against $0.02482$ eV at 1.8 fs and $-0.04329$ against $0.02159$ eV at 2.2 fs. At 2.0 fs the error again vanishes and $\sigma_{\rm ret}=0.02185$ eV (`data/t2_mesh_check.json`).

![Loss and error for the same undressed data fitted at three assumed dephasing times](fig3_mechanisms_and_control.png)

The mismatches are sensitivity tests. They supply no probability law for $T_2$. We have **not** marginalized over $T_2$ or enlarged $\sigma_{\rm ret}$ to account for it. All reported first failing samples and classification scores assume exactly known $T_2=2.0$ fs.

## 5. Dimensionless predictor

For an isolated pair with gap $g$ and dipole $d_\parallel$, the monochromatic couplings to the two adjacent photon replicas have magnitude $F_0|d_\parallel|/2$. To second order the two levels shift in opposite directions. The gap change is
$$
 2\left(\frac{F_0|d_\parallel|}{2}\right)^2
 \left(\frac{1}{g-\omega}+\frac{1}{g+\omega}\right)
 = \frac{F_0^2|d_\parallel|^2 g}{g^2-\omega^2}.
$$
For the crystal we use the posted **trajectory-averaged AC-Stark/Bloch–Siegert estimate**. Put $\tau=\omega t$, $\mathbf k=-(F_0/\omega)\sin\tau\,\hat{\mathbf e}$ and evaluate
$$
 \Delta_{\rm AS}=\left\langle\sum_v
 \frac{2 F_0^2\cos^2\tau\,|d_{cv,\parallel}(\mathbf k)|^2\,g_{cv}(\mathbf k)}
      {g_{cv}(\mathbf k)^2-\omega^2}\right\rangle_{\tau},
 \qquad
 \chi_{\rm AS}=\frac{\Delta_{\rm AS}}{P_0},\qquad
 \boxed{\Xi_{\rm AS}=\frac{\Delta_{\rm AS}}{\sigma_{\rm ret}}}.
$$
The factor 2 gives the fixed-pair result after averaging $\cos^2\tau$. `compute_all_params` in `params_theory.py` sums over the three valence states and uses 64 midpoints over the cycle. The starting momentum, monochromatic drive and uniform time average here are approximations. The spectra themselves integrate over initial momentum and the entire two-color pulse. $\chi_{\rm AS}$ measures a relative energy change. $\Xi_{\rm AS}$ expresses it in units of the retrieval precision. The latter depends on the observation and the assumed noise.

For comparison, $\Xi_\Gamma$ uses the fixed-pair expression at $\Gamma$. In a linearized Kane pair $g/P_0=\sqrt{1+4d_0^2 k^2}$ and $|d|/d_0=(P_0/g)^2$. Freezing the frequency correction at $\Gamma$ gives a four-variable approximation
$$
 \Xi_{\rm Kane}=\frac{P_0}{\sigma_{\rm ret}}
 \frac{(F_0d_0/P_0)^2}{1-(\omega/P_0)^2}
 \frac{2}{\pi}\int_0^\pi
 \frac{\cos^2\tau\,d\tau}{[1+4(F_0d_0/\omega)^2\sin^2\tau]^{5/2}}.
$$
This separates local mixing $F_0d_0/P_0$ from excursion $F_0d_0/\omega$. It omits the full dispersion and its angular variation. We compare all three scores with unscaled $\chi_{\rm AS}$, $F_0a/\omega$, $1/\gamma_K=F_0/(\omega\sqrt{2\mu P_0})$ and inverse precision alone. $\mu$ is the reduced electron/light-hole mass at $\Gamma$.

### Which points are scored

The input set has 215 rows. In addition to the two nominal scans in §3 it includes the original ten $0^\circ$ points at 600 nm and 90 model variations. The latter use $(P_0,V_{sp\sigma})=(5.5,1.9),(7.8,1.2),(7.8,2.6),(10.5,1.9),(10.5,2.6)$ in eV, at $0^\circ$, 1030, 1300 and 1800 nm, and fields 8, 12, 16, 21, 26 and 32 in $10^{-3}$ a.u. These variants are sensitivity tests and do not enlarge the nominal MgO field map.

For continuity with the original comparison we select paired fits with $P_0/\omega\ge5.5$, final conduction population $f_c<0.25$ and no full-fit slip. This is an operational subset. Higher-order resonances can still occur. The adiabatic diagnostic is compared with the same full-spectrum $\sigma_{\rm ret}$ on the same inputs, excluding unresolved or endpoint adiabatic fits. Its own uncertainty is also tabulated. We classify by the **magnitude** of the bias. AUC is the fraction of fail/pass pairs ordered correctly by increasing score, counting a tie as half. Thresholds maximize the mean of sensitivity and specificity on the indicated set, with $\Xi\ge t$ predicting failure. They are descriptive fitted cutoffs.

<!-- scores -->

## 6. Numerical checks and scope

### 6.1 Reproducing the line dynamics

`line_sbe.c` evaluates many trial gaps on the same trajectory. At $0^\circ$ only $p_x$ couples to $s$. At $45^\circ$ the symmetric orbital $(p_x+p_y)/\sqrt2$ couples to $s$ and the antisymmetric combination decouples. Filled spectator bands have zero net current on the periodic mesh because their velocity contains only nonconstant Fourier modes of orders 1 and 2. With a fixed phase choice on $s$ the active Hamiltonian is real with diagonal entries $p,s$ and off-diagonal $b$. Its eigenbasis angle satisfies
$$
 (\cos 2\alpha,\sin 2\alpha)=(s-p,2b)/\sqrt{(s-p)^2+4b^2}.
$$
Between successive midpoint bases, mode 0 rotates $(\rho_{vv}-\rho_{cc},2\,{\rm Re}\,\rho_{cv})$ by $2\Delta\alpha$. In mode 3 the two overlaps multiplying the prior coherence give $\cos^2\Delta\alpha$. Writing $\zeta=1/T_2+i(g+\delta)$ and $x_*=-Fv_{cv}/(g\zeta)$, each half step gives $x_*+\exp(-\zeta\Delta t/2)(x-x_*)$. Thus only the scalar propagation depends on trial gap and dephasing. `line_sbe.py` applies the original Fourier convention to these currents.

`validate_solver.py` compares the original orbital solver and the reduced propagation on five local scans with 64 momenta and 128 steps per cycle, including both low-field examples and the mismatch in §4. They select the same harmonics. The largest circular phase difference over the checked harmonics is $7.24\times10^{-9}$ rad. The fitted shifts and error scales from the two implementations agree to within $10^{-7}$ eV. The comparison uses the original fitter on the original spectra (`data/orbital_examples.json`, `data/solver_comparison.json`). Agreement checks the implementation at common resolution. It does not establish resolution independence.

There is a separate check on the predictor. With $D=s-p$, the two-orbital dipole magnitude is $|\partial_k\alpha|=|D\,\partial_k b-b\,\partial_k D|/(D^2+4b^2)$. At the same 64 quadrature points, using this expression instead of differencing the four-band Hamiltonian changes $\Delta_{\rm AS}$ by less than $6\times10^{-10}$ in relative terms across the 215 settings. Increasing to 1024 points with the analytic dipole changes some shifts by as much as 2.7% over all inputs and by at most 0.30% on the `review` classifier subset. The latter full AUC remains 0.896 (`verify_revision.py`).

### 6.2 Additional diagnostics retained from the submission

These use separate protocols and do not enter the field map or its scores.

* The original 2,000-trial synthetic phase simulations at 1300 nm and $0^\circ$ used matched, undressed data. At fields 0.012, 0.018 and 0.025 a.u. the empirical nonlinear fit standard deviations divided by the local Fisher estimate are 1.031, 0.889 and 1.025 (`mc_cramer_rao.json`). This is a local check under the stipulated noise model.
* At 1300 nm and 0.018 a.u., `suite5_convergence.json` gives $+0.0049$ and $-0.0540$ eV at $16^2$ and $24^2$ momenta in the (001) plane. Phase comparisons on a $24\times32$ grid (`converged_2d_1300.json`) and the coarse $10^3$ calculation in `suite3a_2d_3d.json` provide no convergence guarantee for a retrieved bulk gap.
* In the seven-band extension adding Mg $3p$, widening the trial interval to $[-1.0,+0.6]$ eV gives $-0.2684$ and $-0.2689$ eV at 800 nm and 0.020 a.u. for the two dephasing prescriptions. At 1300 nm and 0.022 a.u. the answers differ in sign ($-0.5533$ and $+0.1176$ eV) with large grid-fit phase residuals (0.510 and 0.846 rad). See `sevenband_wide.json`. The `deph_cb=1` prescription damps all pairs separated by more than 0.01 a.u. in this model. It does not isolate a single conduction-band coherence.
* The three-active-band Kronig–Penney calculation at 1300 nm and 0.014 a.u. gives $+0.1145$ and $+0.1148$ eV for 21 and 31 plane waves (`kp_tdse_nb3_clean.json`). This different one-dimensional potential is a qualitative comparison. The short-trajectory inversion in `vampa_sc_crosscheck.json` has insufficient harmonic overlap over much of its grid.

![Auxiliary checks on the two-dimensional cut, the seven-band model and the Kronig–Penney model](fig4_multiband_kp_conv.png)

The calculation leaves open quantitative predictions for three-dimensional MgO with realistic dephasing, more bands, Coulomb and lattice dynamics, propagation and calibrated experimental noise. It addresses one gap parameter, without a reconstruction of dispersion or Berry curvature.

## 7. Reproduction

From the directory containing `solution.md`, run

```sh
bash reproduce.sh analysis
```

This recomputes the fits, scores and four figures from the archived spectra, then runs `verify_revision.py`. That audit uses complex chord lengths for the loss, rank sums for the ROC areas and direct counts for decisions and thresholds. It checks the 186 zero residuals, repeated passes, mask changes and mismatch examples. The data dictionary is in [data/README.md](data/README.md).

For a solver check, `bash reproduce.sh examples` compiles both C implementations and reproduces the five comparisons. `bash reproduce.sh revision` regenerates the low-field extension with the original program, the two full trial libraries, the independent examples and the resolution checks, then runs the analysis. The archived 190 inputs are included. To regenerate those first use `bash reproduce.sh original`. `bash reproduce.sh supplements` rebuilds the auxiliary studies in §6.2 separately. The simulation commands take substantially longer than the analysis.

The scripts use Python 3 with NumPy and Matplotlib. The historical analyses and trajectory inversion also use SciPy. The simulations use GCC and libm. The shell script sets numerical libraries to one thread and keeps compiled files and temporary data in `.tmp` in the parent directory. Floating-point differences can affect very weak phases and near-ties.
