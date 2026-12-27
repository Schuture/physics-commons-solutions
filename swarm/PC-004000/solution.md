# PC-004000 · Light–matter entanglement in photoionization under optical loss

**Partial result.** The open question is whether photoionization can prepare a state with measurable entanglement between light and matter. We study the outgoing light and a matter degree of freedom. The matter label can refer to a joint ion–electron state. Entanglement across this partition is distinct from entanglement *between* the ion and the electron.

## 1. Main results

* **Squeezed direct above-threshold ionization (ATI).** In a two-branch model with $r=10.4$ and squeezed-frame amplitudes $\pm0.6$, light–matter log-negativity falls from 0.90577 at zero loss to **0.00382768 at $10^{-6}$ intensity loss**. It remains positive at 1% and 5% loss, about $3.84806\times10^{-7}$ and $7.69612\times10^{-8}$. The quadrature and displaced-parity tests below no longer reveal that entanglement. The large suppression is model-specific.
* **Abstract two-branch Gaussian thresholds ($r\ge0$).** Treating the two-branch state as an abstract Gaussian family parameterized by dimensionless lab-frame half-displacement $b\ge0$ and squeezing $r\ge0$ (without assigning an ATI coupling or mode volume to unconstrained-$r$ points), the *mixed-state* working amplitudes near threshold are as follows. Section 3.5.1 gives the full seven-loss brackets and readout settings.

| Loss | $b$ for $E_{\mathcal N}\ge0.10$ | Working $r$ | $b$ for parity CHSH $\ge2.05$ | Working $r$ |
|---:|---:|---:|---:|---:|
| 1% | $9.9844\times10^{-3}$ | 5.397639 | $6.4059\times10^{-2}$ | 1.261109 |
| 5% | $2.2326\times10^{-2}$ | 4.613619 | $1.0603\times10^{-1}$ | 0.320428 |

* **Field-consistent strong-field ATI calibration.** Connecting $b$ to the $E_0=0.053$ a.u. two-trajectory calibration $d_0=47.32157648$ via $E=2g\sinh r$ changes the physical thresholds substantially whenever unconstrained $r$ produces weak fields. At fixed calibrated drive $E=E_0$ (and identically for field-scaled $b=d_0(E/E_0)g$ subject to $E\le E_0$), $E_{\mathcal N}\ge0.10$ stays in the bright-squeezed regime ($\bar n\ge310$) across all losses, requiring $g\simeq2.1099\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. at 1% and 5% loss ($V_{\rm eff}/\lambda^3\simeq2.33\times10^{-6}$ and $4.66\times10^{-7}$ at 800 nm) and rising to $6.6725\times10^{-4}$–$1.5054\times10^{-3}$ a.u. at 10%–50% loss. By contrast, displaced-parity CHSH $\ge2.05$ at fixed $E=E_0$ requires $g\simeq5.7040\times10^{-3}$ a.u. at 1% loss ($\bar n=21.6$) and $1.3753\times10^{-2}$ a.u. at 5% loss ($\bar n=3.71$, already few-photon), and remains strictly below 2 for all $g>0$ at 10%, 30% and 50% loss; under linear field scaling $b=(2d_0/E_0)g^2\sinh r$, it requires $g\simeq3.6996\times10^{-3}$ and $7.8864\times10^{-3}$ a.u. at 1% and 5% loss ($E/E_0=0.47$ and $0.43$, $\bar n=11.2$ and $2.13$, falling below $\bar n=1$ at $\ge10\%$ loss), leaving the semiclassical strong-field trajectory regime. See Section 3.5.2.
* **Few-photon, single-mode calculation.** In the 1D soft-core model, coherent and squeezed-vacuum inputs of nominal mean photon number 2 give similar single-photon ionization probabilities, 0.00893 and 0.00839 on the reference grid. After coherent filtering onto the ground state and a leading continuum mode, the corresponding lossless log-negativities are 0.00314 and 0.23751. Section 4 separates this filter from conditioning on ionization alone.
* **Retained idler.** A weak polarization-entangled pair source offers a conditional model for a measurement. With the transfer and readout assumptions of Section 5, the matter–idler coincidence state has CHSH **2.6243** at idler efficiency 0.005 ($P_{\rm coinc}=5.22\times10^{-8}$ per pulse). Removing its off-diagonal coherence gives **1.8558** with the same population statistics. Rotated matter readout and coherent polarization transfer are essential. This is a post-selected prediction with a detection loophole.

![Residual entanglement for fixed branches and abstract two-branch lab displacement thresholds for the two targets](data/loss_summary.svg)

*Left, loss acts on one fixed input state. Right, abstract two-branch Gaussian working lab half-displacement $b$ with squeezing allowed to vary over $r\ge0$. Both horizontal axes are logarithmic. Values, numerical checks and the separate field-consistent ATI calibration checks are in Sections 3.3 and 3.5.*

## 2. Relation to the open problem

The [Roadmap on Attosecond Science, Sec. 35, Challenge 3](https://arxiv.org/pdf/2604.15085#page=164) separates characterizing the incoming field from preparing entanglement. In xenon, [Li et al.](https://arxiv.org/html/2610.16077v1) combine measured intensity with phase-sensitive photoelectron momentum and a coherent reference to infer the bright squeezed field's Husimi distribution. Their Wigner interpretation uses the macroscopic-field limit. Such correlations alone need not establish entanglement with the outgoing field.

[Rivera-Dean et al., Fig. 6](https://arxiv.org/html/2508.01621v2) use reduced-state linear entropy for a pure light–matter state in squeezed direct ATI. Once an environment is traced out, a reduced entropy can include classical mixing. We therefore evaluate the joint partial transpose and specify joint observables. The CHSH parties here are matter and light. In the [ATI-heralding proposal of Rivera-Dean et al., Sec. III.4](https://arxiv.org/html/2605.31160v1), both parties measure optical outputs after electron heralding.

## 3. Two-branch squeezed driver with lab-frame loss

### 3.1 State, channel and observables

Take two orthogonal matter branches $|0\rangle_M,|1\rangle_M$. Let $b\ge0$ be a **real lab-frame half displacement** along the squeezed quadrature, with no common displacement. Write
$$
 |\Psi\rangle=\frac{|0\rangle_M|+b,r\rangle_L+|1\rangle_M|-b,r\rangle_L}{\sqrt2},
 \qquad |b,r\rangle=D(b)S(r)|0\rangle=S(r)|e^r b\rangle .
$$
The separation parameter used in the submission is the amplitude $\delta_{\rm sq}=e^r b$ of *one* branch. The two amplitudes differ by $2\delta_{\rm sq}$. Pure optical loss **after** the interaction mixes the light with vacuum at intensity transmittance $\eta=1-\ell$ and traces out the unused port. Denote the mixed state by $\rho$. For $[X,P]=i$ the branch position means are $\pm a$ with $a=\sqrt{2\eta}\,b$, and twice the within-branch variances are
$$
 A=\eta e^{-2r}+\ell,\qquad B=\eta e^{2r}+\ell,\qquad \nu=\sqrt{AB}.
$$

**State diagnostic.** $E_{\mathcal N}=\log_2\|\rho^{T_M}\|_1$ in bits is positive when the partial transpose has negative spectrum. It can be computed from a reconstructed state. At $\ell=0$ the two optical branches have overlap $e^{-2\delta_{\rm sq}^2}$. The reduced matter eigenvalues are $(1\pm e^{-2\delta_{\rm sq}^2})/2$, so
$$
 E_{\mathcal N}=\log_2(1+\sqrt{1-e^{-4\delta_{\rm sq}^2}}),\qquad
 S_{\rm lin}=(1-e^{-4\delta_{\rm sq}^2})/2.
$$
At $\delta_{\rm sq}=0.6$ these are 0.90576683 and 0.38153612. We use the mixed-state calculation below for $\ell>0$.

**Quadrature test.** The product
$$
 M_{\rm CVQ}=\min_{c,f}4\,{\rm Var}(X-c\sigma_z)\,{\rm Var}(P-f\sigma_y)
$$
is at least 1 for separable states. For each product component of a separable mixture, the two variances are separately at least the optical variances $V_X,V_P$. Total variance adds nonnegative between-component terms, and Cauchy–Schwarz gives $\overline{V_X}\,\overline{V_P}\ge(\overline{\sqrt{V_XV_P}})^2\ge1/4$. For this state the minima occur at $c=a$ and $f=\sqrt{2\eta}\,e^r\delta_{\rm sq} e^{-2\delta_{\rm sq}^2}$, giving $M_{\rm CVQ}=A(B-2f^2)$.

**Displaced-parity CHSH.** On the light use $\Pi(\beta)=D(\beta)(-1)^{\hat n}D^\dagger(\beta)$. Given $\mathbf v_j=\langle\boldsymbol\sigma\otimes\Pi(\beta_j)\rangle$, the best two Pauli axes on the matter side align with $\mathbf v_0\pm\mathbf v_1$, giving
$$
 \mathcal B=\|\mathbf v_0+\mathbf v_1\|+\|\mathbf v_0-\mathbf v_1\|.
$$
Values above 2 witness a CHSH violation under the stated measurement model. With only $\sigma_z$ readout, $\mathcal B_z=2\max_j|v_{j,z}|\le2$. Failure of either measurement test is inconclusive about separability. The [derivations](bounds.md) give the full $\mathbf v$ and bounds for arbitrary complex displacements.

**Channel check.** For $r=0.5$, $\eta=0.70$, $b_1=0.30+0.15i$, $b_2=-0.25+0.10i$ and $\beta=0.18-0.22i$, comparison with 36 Fock levels and vacuum-loss Kraus operators gives a maximum sampled kernel discrepancy $1.984\times10^{-9}$ and a parity discrepancy below $10^{-13}$. This checks the Gaussian formula at moderate squeezing. High-$r$ resolution needs its own test.

### 3.2 What fixes the displacement scale?

For comparison with the posted calculation, retain its real-time short-trajectory illustration with $I_p=0.5$, $E_0=0.053$, $\omega=0.057$ in atomic units, $A_{\rm cl}(t)=-(E_0/\omega)\sin\omega t$, $U_p=E_0^2/(4\omega^2)$ and $v_{\lim}=\sqrt{2U_p}$. In the large-$r$ displacement model the coefficient per $\epsilon=e^r g$ is
$$
 d(v,t_f,t_i)=-\omega^{-1}\int_{t_i}^{t_f}(v+A_{\rm cl}(t))\sin(\omega t)\,dt .
$$
The original velocity sum (36 velocities, real release times and approximate tunnelling weights and phases in `benchmark_2508_Slin`) gives the following illustrative lossless optical linear entropies.

| $\log_{10}(\epsilon/{\rm a.u.})$ | 2 cycles | 5 cycles | 10 cycles |
|---:|---:|---:|---:|
| $-4.5$ | 0.0005 | 0.0041 | 0.0319 |
| $-4.0$ | 0.0045 | 0.0387 | 0.2341 |
| $-3.5$ | 0.0419 | 0.2498 | 0.5786 |
| $-3.0$ | 0.2413 | 0.5558 | 0.7259 |
| $-2.5$ | 0.6074 | 0.8109 | 0.8807 |

[Figure 6 of Rivera-Dean et al.](https://arxiv.org/html/2508.01621v2) reports about 0.5 near $\epsilon=10^{-3.5}$ and ten cycles, with a maximum about 0.79 in their scan. The differences illustrate the limited accuracy of the simplified trajectory sum. We do not infer a two-branch separation from that entropy.

The reference trajectory coefficient $d_0=|d(+0.8v_{\lim})-d(-0.8v_{\lim})|/2$ with common $t_i=\pi/(4\omega)$ and $t_f=20\pi/\omega$ is 47.32157648 on the original 400-point trapezoidal grid (analytically $0.8v_{\lim}(1-\cos(\pi/4))/\omega^2=47.41716762$, which shifts a fixed-$b$ ratio $b/d_0$ by factor 0.997984 and the Section 3.5.2 couplings by at most 0.2%). Note two built-in assumptions of this trajectory scale:

1. Because both $v_{\lim}=E_0/(\sqrt2\,\omega)$ and $A_{\rm cl}(t)=-(E_0/\omega)\sin\omega t$ are linear in the driving field amplitude, $d_0=47.32157648$ is tied specifically to $E_0=0.053$ a.u. (Keldysh parameter $\gamma=\omega\sqrt{2I_p}/E_0=1.075$).
2. Retaining only a real lab-frame displacement along the squeezed quadrature relies on $r\gg1$: for the same two reference trajectories, the dropped antisqueezed-quadrature displacement has squeezed-frame ratio $(e^{-r}b_{\rm Im})/(e^r b_{\rm Re})=(1+\sqrt2)\,e^{-2r}$ (below 0.2% for $r\ge3.56$, but 14% at $r=1.41$ and 192% at $r=0.114$), and the classical strong-field trajectory picture itself requires a bright field ($\bar n=\sinh^2r\gg1$).

Accordingly, Section 3.3 studies the abstract fixed-separation loss test at $\delta_{\rm sq}=0.6$ and $r=10.4$ (if $b=d_0g$ were imposed there, $g=0.6e^{-10.4}/d_0=3.86\times10^{-7}$ a.u. would correspond to $E=2g\sinh r\simeq0.0127$ a.u., about $0.24E_0$). Section 3.5 separates the **abstract two-branch Gaussian state** thresholds in dimensionless $b$ (Section 3.5.1, without ATI coupling or mode-volume claims) from the **field-consistent strong-field calibration checks** linking $g$, $r$ and $E=2g\sinh r$ to $E_0$ (Section 3.5.2).

### 3.3 Fixed separation, loss and convergence at $r=10.4$

**Why the zero was spurious.** With $Y=(x+x')/2$, $Z=(x-x')/2$, the centered branch kernel is proportional to $\exp(-Y^2/A-BZ^2)$. A span based on $\sqrt A$ covers its position distribution, but the kernel also has structure on scale $1/\sqrt B$ across the diagonal. The ratio of scales is $\nu$, already 32.875 at $\ell=10^{-6}$, and about 3269 and 7162 at 1% and 5% loss. Convergence at $r=1.5$ says little about these kernels.

The table compares the old clipped result, $\log_2\max(1,\sum|\lambda_j|)$, with the trace-normalized grid result, $\log_2(1+2\sum_{\lambda_j<0}|\lambda_j|/\mathrm{Tr}\rho)$. We use Gauss–Legendre integration from the lower branch center minus $m\sqrt{A/2}$ to the upper center plus $m\sqrt{A/2}$. At $m=5.5$, $\mathrm{Tr}\rho\simeq0.99999996849$ even on fine grids. At 80 points the negative mass is too small to offset the missing trace. Renormalization alone leaves a severely under-resolved answer.

| $N_x$ | $m$ | Old rule, diagnostic only | Normalized grid $E_{\mathcal N}$ |
|---:|---:|---:|---:|
| 80 | 5.5 | 0 (clipped) | $1.53\times10^{-9}$ |
| 240 | 5.5 | 0.003744438944 | 0.003744484402 |
| 400 | 5.5 | 0.003826516320 | 0.003826561778 |
| 640 | 5.5 | 0.003827630292 | 0.003827675750 |
| 640 | 8.5 | 0.003827152506 | 0.003827152506 |
| 800 | 8.5 | 0.003827674743 | 0.003827674743 |
| 960 | 8.5 | 0.003827675761 | 0.003827675761 |
| 1120 | 8.5 | 0.003827675762 | 0.003827675762 |
| 1280 | 10 | 0.003827675762 | 0.003827675762 |

**Independent basis check.** Let $T$ be a centered Gaussian state with variances $A/2,B/2$, and let $T_L$ denote its translation in position by $L$. Put
$$
 C=\eta+\ell e^{-2r},\qquad L=a(1+1/C),\qquad k=\exp(-2\ell b^2/C).
$$
A controlled translation applied **after** the matter partial transpose gives a unitarily equivalent operator
$$
 H=\frac12\begin{pmatrix}T_L & kT\\ kT & T_{-L}\end{pmatrix}.
$$
We rescale the optical coordinates so that $T$ is thermal and use parity to split $H$ into two blocks. We project these onto oscillator levels $0,\ldots,M-1$ and sum their negative eigenvalues. A photon-tail estimate bounds the truncation error independently of the grid. The bounds exclude roundoff.

| $M$ per block | $E_{\mathcal N}$ from retained negative mass | Upper bound on omitted contribution (bits) |
|---:|---:|---:|
| 128 | 0.003826027290 | $2.52\times10^{-1}$ |
| 256 | 0.003827675093 | $7.97\times10^{-3}$ |
| 512 | 0.003827675762 | $4.83\times10^{-6}$ |
| 768 | 0.003827675762 | $2.44\times10^{-9}$ |
| 960 | 0.003827675762 | $7.91\times10^{-12}$ |
| 1152 | 0.003827675762 | $2.58\times10^{-14}$ |

The two finest grids differ from the last oscillator value by about $1.1\times10^{-13}$ bits. The grid function accepts $\eta$, so it recovers the loss as $1-(1-10^{-6})$, about $2.88\times10^{-17}$ above $10^{-6}$ in double precision. Passing that recovered loss to the oscillator calculation shifts its value by about $-1.1\times10^{-13}$ bits as well. This is a sensitivity check. The cutoff bound covers only the discarded oscillator levels.

**Percent losses.** Applying the position measurement map to the optical factor of $H$ gives a lower bound on its trace norm. This step is a mathematical operation on the partial transpose. For an upper bound we decompose each optical block into translated pure Gaussians with the same momentum variance. For $\nu>1$, writing $[u]_+=\max(u,0)$, these steps give
$$
\frac12\log_2\!\left(1+[k^2-e^{-2L^2/A}]_+\right)
\le E_{\mathcal N}\le
\log_2\!\left(1+[k-e^{-L^2/(A-1/B)}]_+\right).
$$
The [derivation and numerical checks](bounds.md) require no position grid. The endpoints below are rounded outwards.

| Loss | Interval for $E_{\mathcal N}$ |
|---:|---:|
| $10^{-6}$ | $[0.0038241180,\ 0.0038378233]$ |
| 1% | $[3.8480573,\ 3.8480587]\times10^{-7}$ |
| 5% | $[7.6961184,\ 7.6961191]\times10^{-8}$ |

**Loss sweep.** Below, $E_{\mathcal N}$ uses the thermal basis or the midpoint of a narrow analytic interval. $\mathcal B$ is the best value found with displaced parities and optimized matter axes. $\mathcal B_z$ uses only a single matter axis. The full [data](data/dati_squeezed_loss.json) include integration diagnostics, both interval endpoints and the settings.

| $r$ | Loss | $E_{\mathcal N}$ | $M_{\rm CVQ}$ | $\mathcal B$ | $\mathcal B_z$ |
|---:|---:|---:|---:|---:|---:|
| 10.4 | 0 | 0.905767 | 0.65882 | 2.49038 | 0.95112 |
| 10.4 | $10^{-8}$ | 0.256881 | 7.7725 | 0.72505 | 0.11851 |
| 10.4 | $10^{-6}$ | **0.00382768** | 712.03 | 0.075753 | 0.0013463 |
| 10.4 | $10^{-4}$ | $3.848\times10^{-5}$ | $7.1130\times10^4$ | 0.0075792 | $1.3481\times10^{-5}$ |
| 10.4 | 1% | **$3.84806\times10^{-7}$** | $7.0425\times10^6$ | 0.00076170 | $1.3482\times10^{-7}$ |
| 10.4 | 5% | **$7.69612\times10^{-8}$** | $3.3790\times10^7$ | 0.00034774 | $2.6963\times10^{-8}$ |
| 3 | 1% | 0.45008 | 3.2771 | 1.1166 | 0.26407 |
| 3 | 5% | 0.16255 | 13.222 | 0.55586 | 0.06745 |
| 2 | 1% | 0.78328 | 1.0021 | 2.0191 | 0.71054 |
| 2 | 5% | 0.53304 | 2.3066 | 1.3303 | 0.35043 |
| 1 | 5% | 0.82732 | 0.83475 | 2.2040 | 0.79946 |
| 1 | 10% | 0.76050 | 0.99396 | 2.0114 | 0.68777 |
| 0 | 5% | 0.87221 | 0.67588 | 2.3928 | 0.94422 |
| 0 | 10% | 0.83846 | 0.69294 | 2.2985 | 0.93637 |
| 1, dephased | 5% | 0 | 1.2624 | 0.79946 | 0.79946 |

The dephased control retains the same two diagonal blocks and deletes the matter coherences. It is a mixture of product states. Its log-negativity vanishes by construction. The $\sigma_z$ values use a continuous search in scaled position, which also resolves the narrow maximum at high squeezing.

At $r=10.4$, the upper bound $\mathcal B\le\sqrt{10}/\nu$ from [Section 5 of the appendix](bounds.md) is already below 2 for every nonzero loss **listed in this sweep**. Thus the failure to detect the residuals at $10^{-6}$, 1% and 5% does not depend on a local choice of parity settings. In each case $M_{\rm CVQ}>1$ as well.


### 3.4 Field contrast and the two-color geometry

For a real displacement, the transmitted mean of one branch divided by its optical standard deviation is $2d_{\rm eff}$ where
$$
 d_{\rm eff}=\frac{\sqrt\eta\, b}{\sqrt{\eta e^{-2r}+\ell}}
 \le b\sqrt{\eta/\ell}\qquad(\ell>0).
$$
At fixed $\delta_{\rm sq}$ the lab amplitude $b=e^{-r}\delta_{\rm sq}$ decreases with $r$ while the added vacuum noise stays fixed. At fixed $b$, contrast saturates. In either case the optical branch purity is $1/\nu$ and the environment changes the interbranch coherence.

For example, the $r=10.4$ state at $10^{-6}$ loss has $d_{\rm eff}\simeq0.0182510$. A **pure** equal-weight state with coherent branches at $\pm d_{\rm eff}$ has exactly the same contrast. Section 3.1 gives $E_{\mathcal N}=0.0517061$ for that pure state, compared with $0.00382768$ for the attenuated state. This difference is why Section 3.5 uses the full mixed state.

For scale only, take the [mean 1600 nm intensity reported by Li et al.](https://arxiv.org/html/2610.16077v1) of $3.5\times10^{12}\,\mathrm{W/cm^2}$ with an 800 nm coherent reference. Model each pulse by an effective mode of volume $V_{\rm eff}=\pi w_0^2 c\tau/2$. The following waists and durations are scenarios. With $V_{\rm eff}$ in $a_0^3$, $g=\sqrt{2\pi\omega/V_{\rm eff}}$, $\omega=0.028477$ a.u., $E=\sqrt{I/(3.509445\times10^{16}\,\mathrm{W/cm^2})}$, assign $\bar n=(E/2g)^2$ and $r=\operatorname{asinh}\sqrt{\bar n}$ for ideal single-mode squeezed vacuum. Define $\epsilon_{\rm contrast}=g\sqrt{\eta/A}$. Its zero-loss value is about $9.99\times10^{-3}$ a.u.

| $w_0$ ($\mu$m) | $\tau$ (fs) | $V_{\rm eff}/\lambda^3$ | $g$ (a.u.) | $\bar n$ | $r$ | $\epsilon_{\rm contrast}$ at 1% | at 5% |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 15 | 6.90 | $3.06\times10^{-8}$ | $2.66\times10^{10}$ | 12.69 | $3.05\times10^{-7}$ | $1.34\times10^{-7}$ |
| 5 | 15 | 43.1 | $1.23\times10^{-8}$ | $1.66\times10^{11}$ | 13.61 | $1.22\times10^{-7}$ | $5.34\times10^{-8}$ |
| 5 | 40 | 115 | $7.50\times10^{-9}$ | $4.43\times10^{11}$ | 14.10 | $7.47\times10^{-8}$ | $3.27\times10^{-8}$ |
| 15 | 15 | 388 | $4.08\times10^{-9}$ | $1.49\times10^{12}$ | 14.71 | $4.06\times10^{-8}$ | $1.78\times10^{-8}$ |
| 30 | 40 | 4139 | $1.25\times10^{-9}$ | $1.59\times10^{13}$ | 15.89 | $1.24\times10^{-8}$ | $5.45\times10^{-9}$ |

These numbers describe noise relative to a possible displacement. They neither measure light–matter entanglement in xenon nor transfer the 800 nm trajectory calibration to the two-color experiment.

### 3.5 Mixed-state thresholds: abstract Gaussian state and strong-field consistency

In the earlier revision, unconstrained-$r$ two-branch mixed-state thresholds were divided by the fixed constant $d_0=47.32157648$ and interpreted as ATI couplings $g=b/d_0$ and 800 nm mode volumes. Under the single-mode field relation $E=2g\sinh r$ of Section 3.4, however, $d_0$ is derived for $E_0=0.053$ a.u., whereas the unconstrained-$r$ optima for CHSH (all losses) and for $E_{\mathcal N}$ ($\ge10\%$ loss) yield fields **9.5 to 173 times weaker than $E_0$** (for example $r=0.114084$, $\bar n=0.0131$, $E_0/E=58.8$ for CHSH at 30% loss, and $r=0.149289$, $\bar n=0.0225$, $E_0/E=173.2$ for $E_{\mathcal N}$ at 50% loss; see `unconstrained_field_diagnostic` in [the main data](data/dati_squeezed_loss.json)). We therefore separate the two questions cleanly: Section 3.5.1 presents the unconstrained-$r$ brackets strictly as properties of the abstract two-branch Gaussian state in dimensionless lab amplitude $b$, with no ATI coupling or mode-volume interpretation; Section 3.5.2 evaluates the strong-field calibration consistently with $E=2g\sinh r$.

#### 3.5.1 Abstract two-branch Gaussian state (dimensionless lab amplitude $b$, $r\ge0$)

Consider the abstract state $|\Psi\rangle=(|0\rangle_M|+b,r\rangle_L+|1\rangle_M|-b,r\rangle_L)/\sqrt2$ under vacuum intensity loss $\ell$, treating $b\ge0$ and $r\ge0$ as independent dimensionless parameters. For each target separately, we bracket the infimum of $b\ge0$ for which **some** $r\ge0$ reaches $E_{\mathcal N}\ge0.10$ or unconditional displaced-parity CHSH $\mathcal B\ge2.05$ (allowing arbitrary complex displaced parities and matter Pauli axes, without post-selection).

**How the brackets are obtained.** We locate a working amplitude $b_+$ (rounded upwards to five significant digits), round $r$ and the scaled parity setting $p$ to six decimals, and evaluate the state directly at those printed parameters. For $E_{\mathcal N}$, losses up to 5% use a finite large-squeezing point with $\nu=22$, while $\ell\ge10\%$ refine local maxima over $r\in[0,1.5]$. For CHSH we optimize a symmetric pair $(0,\pm p)$ over $r$. We then certify the **entire** region $0\le b\le b_-=0.998b_+$, $r\ge0$, independently of those search heuristics: trace-norm contraction on the translated partial transpose bounds boxes in $(e^{-2r},b)$ for $E_{\mathcal N}$, while the universal ellipsoid and cylinder bounds of [bounds.md, Section 5](bounds.md) bound arbitrary complex parities over $(r,b)$ (with $\sqrt{10}/\nu$ covering the large-$r$ tail). See [feasibility.py](feasibility.py) and the `abstract` trees in [threshold_covers.json](data/threshold_covers.json). The generator uses double-precision enclosures with explicit truncation and slack margins, and [verify_revision.py](verify_revision.py) additionally certifies all 8,158 Section 3.5 exclusion boxes and all 30 working points with directed-rounding interval arithmetic (`mpmath.iv`) and IEEE-754 matrix-roundoff bounds. Left endpoints below are rounded down and right endpoints are the tested working $b_+$.

**Abstract target $E_{\mathcal N}\ge0.10$.** The last column gives the first crossing for unsqueezed coherent branches ($r=0$) under the same loss channel.

| Loss | Threshold $b$ | Working $r$ | Achieved $E_{\mathcal N}$ | $b$ at $r=0$ |
|---:|---:|---:|---:|---:|
| 0.01% | $[9.9646,\ 9.9846]\times10^{-4}$ | 7.695229 | 0.10000239 | 0.03593 |
| 0.1% | $[3.1510,\ 3.1574]\times10^{-3}$ | 6.544388 | 0.10000229 | 0.03595 |
| 1% | $[9.9644,\ 9.9844]\times10^{-3}$ | 5.397639 | 0.10000210 | 0.03612 |
| 5% | $[2.2281,\ 2.2326]\times10^{-2}$ | 4.613619 | 0.10000883 | 0.03690 |
| 10% | $[3.0354,\ 3.0415]\times10^{-2}$ | 0.651087 | 0.10000398 | 0.03796 |
| 30% | $[3.9771,\ 3.9851]\times10^{-2}$ | 0.182570 | 0.10000228 | 0.04331 |
| 50% | $[4.8232,\ 4.8329]\times10^{-2}$ | 0.149289 | 0.10000104 | 0.05183 |

**Abstract target $\mathcal B\ge2.05$.** Working optical settings are $\beta_{0,1}=\pm i p\sqrt{B/2}$ with matter axes $\sigma_x,\sigma_y$ up to sign, where $B$ is twice the within-branch momentum variance of Section 3.1.

| Loss | Threshold $b$ | Working $r$ | Achieved $\mathcal B$ | $p$ |
|---:|---:|---:|---:|---:|
| 0.01% | $[6.8814,\ 6.8952]\times10^{-3}$ | 3.649566 | 2.05000394 | 0.253829 |
| 0.1% | $[2.1619,\ 2.1663]\times10^{-2}$ | 2.491302 | 2.05001136 | 0.252385 |
| 1% | $[6.3930,\ 6.4059]\times10^{-2}$ | 1.261109 | 2.05000553 | 0.235437 |
| 5% | $[1.0581,\ 1.0603]\times10^{-1}$ | 0.320428 | 2.05000705 | 0.176401 |
| 10% | $[1.1999,\ 1.2024]\times10^{-1}$ | 0.169436 | 2.05000510 | 0.169904 |
| 30% | $[1.8615,\ 1.8653]\times10^{-1}$ | 0.114084 | 2.05000135 | 0.206453 |
| 50% | excluded | — | $\le 2$ | — |

At 50% transmission, a balanced beam splitter yields two optical outputs with identical individual matter–light marginals; measuring one optical setting on each output produces a joint distribution for their signs, forcing $\mathcal B\le2$ for any unconditional test ([bounds.md, Section 5](bounds.md)).

**Cross-checks and historical comparisons.** At 1% and 5% loss, substituting the abstract $E_{\mathcal N}$ working points into the untranslated position kernel ($m=8.5$) agrees with the thermal calculation to within $2\times10^{-11}$ at $N_x=640$ and $10^{-12}$ at $N_x=800$. At the abstract CHSH working points, an independent lab-frame Fock expansion with binomial vacuum loss (160 and 240 levels) agrees with the Gaussian parity value and thermal $E_{\mathcal N}$ to within $10^{-10}$ (see `threshold_cross_checks`). Restricting squeezing to $0\le r\le4$ at the 1% and 5% working $b_+$ gives $E_{\mathcal N}=0.099691$ and $0.099992$; slightly larger $b=0.01000224$ and $0.02232719$ reach $0.100002$ at $r=4$. For completeness, the historical pure-state-contrast displacements from the first posted version ($b=d_0 g_{\rm old}$ for $g_{\rm old}=8.31\times10^{-5}, 1.90\times10^{-4}$ a.u. for $E_{\mathcal N}$ and $2.50\times10^{-4}, 5.70\times10^{-4}$ a.u. for CHSH at 1% and 5% loss) attain mixed-state maxima over $0\le r\le4$ of only $E_{\mathcal N}=0.017419$ and $0.027971$, and $\mathcal B=2.000556$ and $2.002650$ (certified within $2\times10^{-5}$ in `old_couplings_diagnostic`).

#### 3.5.2 Field-consistent strong-field ATI calibration checks

To connect the two-branch state to the 800 nm strong-field calibration $d_0=47.32157648$ at $E_0=0.053$ a.u. without violating $E=2g\sinh r$, we examine both self-consistent prescriptions. For 800 nm mode volumes we use
$$
 \mathcal V(g)=\frac{V_{\rm eff}}{\lambda^3}
 =\frac{2\pi\omega_{800}}{g^2\lambda_{800}^3},\qquad
 \omega_{800}=0.057,\quad \lambda_{800}=\frac{800\times10^{-9}}{5.29177210543\times10^{-11}}\ \text{in bohr}.
$$

**Direct field-scaling test of the superseded CHSH points.** Replacing $b=d_0 g$ by the linearly field-scaled amplitude $b(g,r)=d_0(E/E_0)g=(2d_0/E_0)g^2\sinh r$ at the previously listed 1% and 5% CHSH working points $(g,r)=(1.3537\times10^{-3},1.261109)$ and $(2.2406\times10^{-3},0.320428)$ reduces the optimized displaced-parity CHSH from $2.0500$ to **1.9045** and **1.9802** (both below 2). At 30% loss $(3.9418\times10^{-3},0.114084)$, it falls to 1.9891.

**Prescription A: Fixed calibrated drive $E=2g\sinh r=E_0=0.053$ a.u.** Here $b=d_0 g$ is applied strictly at the drive field $E_0$ for which $d_0$ was computed, fixing $r(g)=\operatorname{asinh}(E_0/(2g))$ and $\bar n=(E_0/(2g))^2$. Each bracket below is certified by a 1D enclosure over $g\in(0,g_-]$ with $g_-=0.998g_+$ (`fixed_E0` in [threshold_covers.json](data/threshold_covers.json)).

*Target $E_{\mathcal N}\ge0.10$ at $E=E_0$ (identical under field-scaled $b=d_0(E/E_0)g$ with $E\le E_0$):*

| Loss | Threshold $g$ (a.u.) | $\mathcal V$ at threshold | $r(g_+)$ | $\bar n$ | Achieved $E_{\mathcal N}$ |
|---:|---:|---:|---:|---:|---:|
| 0.01% | $[2.1056,\ 2.1099]\times10^{-5}$ | $[2.3284,\ 2.3378]\times10^{-4}$ | 7.828822 | $1.58\times10^6$ | 0.10000414 |
| 0.1% | $[6.6586,\ 6.6720]\times10^{-5}$ | $[2.3284,\ 2.3379]\times10^{-5}$ | 6.677544 | $1.58\times10^5$ | 0.10000202 |
| 1% | $[2.1056,\ 2.1099]\times10^{-4}$ | $[2.3284,\ 2.3378]\times10^{-6}$ | 5.526252 | $1.58\times10^4$ | 0.10000636 |
| 5% | $[4.7083,\ 4.7178]\times10^{-4}$ | $[4.6570,\ 4.6758]\times10^{-7}$ | 4.721614 | $3.16\times10^3$ | 0.10000523 |
| 10% | $[6.6591,\ 6.6725]\times10^{-4}$ | $[2.3281,\ 2.3375]\times10^{-7}$ | 4.375041 | $1.58\times10^3$ | 0.10000331 |
| 30% | $[1.1556,\ 1.1580]\times10^{-3}$ | $[7.7298,\ 7.7609]\times10^{-8}$ | 3.824075 | $5.24\times10^2$ | 0.10000436 |
| 50% | $[1.5023,\ 1.5054]\times10^{-3}$ | $[4.5738,\ 4.5923]\times10^{-8}$ | 3.562039 | $3.10\times10^2$ | 0.10000219 |

All seven $E_{\mathcal N}$ rows stay in the bright-squeezed regime ($\bar n\ge310$, $r\ge3.56$). At 0.01%–5% loss the coupling thresholds agree closely with $b_+/d_0$ from Section 3.5.1 because $E_{\mathcal N}$ plateaus at large $r$, whereas at 10%, 30% and 50% loss enforcing $E=E_0$ raises $g$ substantially (eliminating the $\bar n<1$ unconstrained optima).

*Target $\mathcal B\ge2.05$ at $E=E_0$:*

| Loss | Threshold $g$ (a.u.) | $\mathcal V$ at threshold | $r(g_+)$ | $\bar n$ | $p$ | Achieved $\mathcal B$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01% | $[5.7059,\ 5.7174]\times10^{-4}$ | $[3.1709,\ 3.1837]\times10^{-7}$ | 4.529479 | $2.15\times10^3$ | 0.106474 | 2.05002426 |
| 0.1% | $[1.8035,\ 1.8072]\times10^{-3}$ | $[3.1737,\ 3.1866]\times10^{-8}$ | 3.379674 | $2.15\times10^2$ | 0.106371 | 2.05004994 |
| 1% | $[5.6925,\ 5.7040]\times10^{-3}$ | $[3.1858,\ 3.1987]\times10^{-9}$ | 2.240511 | 21.6 | 0.105376 | 2.05001025 |
| 5%* | $[1.3725,\ 1.3753]\times10^{-2}$ | $[5.4801,\ 5.5022]\times10^{-10}$ | 1.410436 | 3.71 | 0.100734 | 2.05004746 |
| 10% | excluded | — | — | — | — | $<1.86$ for all $g>0$ |
| 30% | excluded | — | — | — | — | $<1.26$ for all $g>0$ |
| 50% | excluded | — | — | — | — | $<1.05$ for all $g>0$ |

*\*At 5% loss, $\bar n=3.71$ already exits the macroscopic strong-field regime, so the listed coupling and volume are model outputs rather than a valid semiclassical ATI regime.* At 1% and 5% loss, independent lab-Fock checks (960 and 240 levels) agree with the tabulated CHSH values to within $10^{-9}$. At 10%, 30% and 50% loss, combining the small-$g$ bound $\sqrt{10}/\nu$, the large-$g$ cylinder bound $1+2e^{-2\ell(d_0g)^2}$ and 1D bisection certifies sharp all-$g$ ceilings $\mathcal B<1.86$, $<1.26$ and $<1.05$ across **all** $g>0$ ([bounds.md, Section 5](bounds.md)).

**Effect of restoring the antisqueezed quadrature displacement ($b_{\rm Im}$).** Evaluating the full complex two-trajectory integral from `dati_F` along $E=E_0$ gives $b=g(d_{\rm Re}+id_{\rm Im})$ with analytic $(d_{\rm Re},d_{\rm Im})=(47.4172,-114.4752)$ ($|d_{\rm Im}/d_{\rm Re}|=1+\sqrt2$). Using the exact unitary complex thermal-basis reduction of [bounds.md, Section 1](bounds.md) across all seven fixed-$E_0$ $E_{\mathcal N}\ge0.10$ working points ($r\ge3.56$, truncation bound $<10^{-12}$, cross-checked at 50% loss against an $N_x=600$ position grid to $1.5\times10^{-15}$), restoring $b_{\rm Im}$ shifts $E_{\mathcal N}$ by only $-3.0\times10^{-13}$ bits at 0.01% loss, $-3.0\times10^{-9}$ at 1%, $-7.5\times10^{-8}$ at 5% and $-7.6\times10^{-6}$ at 50% loss. For displaced-parity CHSH, however, the extra antisqueezed-quadrature loss dephasing $\Delta h=2\ell e^{-2r}b_{\rm Im}^2/A$ eliminates even the 5% few-photon crossing: the two-mode coherent-state Cauchy–Schwarz bound of [bounds.md, Section 5](bounds.md) certifies $\mathcal B<1.81$ at 5% loss and $\mathcal B<1.41$ at 10% loss across **all** $g>0$ (see `complex_trajectory_diagnostic` and `complex_fixed_E0_CHSH`).

**Prescription B: Linear field-scaled displacement $b(g,r)=d_0(E/E_0)g=(2d_0/E_0)g^2\sinh r$.** Here $E=2g\sinh r$ varies freely with $(g,r)$ and the trajectory amplitude scales linearly with $E$:

* For **$E_{\mathcal N}\ge0.10$**, an upper field cap is required because without one any tiny $g>0$ reaches $E_{\mathcal N}\ge0.10$ by driving $E\gg E_0$ (for example at 1% loss, $g=10^{-6}$ a.u. reaches $E_{\mathcal N}\in[0.1029,0.1108]$ at $r=16.25$, where $E=11.4$ a.u. $\simeq216E_0$, far beyond atomic tunneling scales; see `strong_field_scaled_EN_uncapped_witness`). Imposing $E\le E_0$ yields the **exact same** coupling brackets as the fixed-$E_0$ $E_{\mathcal N}$ table above, certified over the full 2D domain $(E/E_0,g)\in[0,1]\times[0,g_-]$ (`EN_scaled_E_le_E0` in [threshold_covers.json](data/threshold_covers.json)).
* For **$\mathcal B\ge2.05$**, the $1/\nu$ penalty bounds $r$ automatically and the unconstrained optimum lies at $E/E_0\in[0.29,0.48]$ (Keldysh parameter $\gamma=\omega\sqrt{2I_p}/E\in[2.25,3.74]$). Below are the 2D-certified brackets (`scaled_CHSH` in [threshold_covers.json](data/threshold_covers.json)); independent lab-Fock checks at 1% and 5% loss (560 and 240 levels) agree to within $10^{-9}$.

| Loss | Threshold $g$ (a.u.) | Working $r$ | $\bar n$ | $E/E_0$ | $\gamma$ | $b$ | $p$ | Achieved $\mathcal B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01% | $[3.7480,\ 3.7556]\times10^{-4}$ | 4.211553 | $1.14\times10^3$ | 0.478 | 2.25 | 0.00849 | 0.279602 | 2.05001784 |
| 0.1% | $[1.1836,\ 1.1860]\times10^{-3}$ | 3.061755 | $1.14\times10^2$ | 0.477 | 2.25 | 0.02677 | 0.279693 | 2.05005732 |
| 1% | $[3.6922,\ 3.6996]\times10^{-3}$ | 1.924789 | 11.2 | 0.468 | 2.30 | 0.08197 | 0.280611 | 2.05001798 |
| 5% | $[7.8706,\ 7.8864]\times10^{-3}$ | 1.172898 | 2.13 | 0.435 | 2.47 | 0.16226 | 0.283501 | 2.05000886 |
| 10% | $[1.0707,\ 1.0729]\times10^{-2}$ | 0.874930 | 0.982 | 0.401 | 2.68 | 0.20369 | 0.285270 | 2.05003533 |
| 30% | $[1.9495,\ 1.9535]\times10^{-2}$ | 0.380973 | 0.152 | 0.288 | 3.74 | 0.26594 | 0.278274 | 2.05001310 |
| 50% | excluded | — | — | — | — | — | — | $\le 2$ |

We deliberately omit ATI mode volumes from this field-scaled CHSH table: every row has $\gamma\ge2.25$ (exiting the tunneling regime), and by 5%–30% loss $\bar n$ drops from 2.13 to 0.152 photons, where a semiclassical strong-field trajectory calibration does not apply. Together, Prescriptions A and B show that in this single-mode calibration no self-consistent strong-field ATI regime reaches displaced-parity CHSH $\ge2.05$ at percent-level losses, while $E_{\mathcal N}\ge0.10$ at $E=E_0$ still requires deep subwavelength single-mode volumes ($\mathcal V\lesssim2.3\times10^{-6}$ at 1% loss). None of these model-specific estimates establishes a general no-go theorem for free-space ATI or guarantees cavity realizability.


## 4. A soft-core atom and a single quantized mode

[tdse_single_mode.py](tdse_single_mode.py) propagates the joint wavefunction in atomic units with
$$
 H(t)=\frac{\hat p^2}{2}-\frac{1}{\sqrt{\hat x^2+2}}
       +\omega a^\dagger a+g_0\sin^2(\pi t/T)\,\hat x(a+a^\dagger),\quad 0\le t\le T.
$$
The solver uses Strang splitting, FFT kinetic steps and diagonalization of the truncated $a+a^\dagger$. The simulations here do not use the trajectory approximation of Section 3. The parameter $g_0$ multiplies the dipole operator in this Hamiltonian. The two-branch calibration does not enter.

The ground energy on the reference grid is $-0.49999994$ a.u. The code forms a finite box basis of negative-energy candidates by finite differences, refines the ground state by imaginary time propagation, orthogonalizes the other candidates and screens their FFT energy expectations. It removes 10 modes in the first reference run and 15 in the second. Denote the occupation of the excited modes by $P_{\rm exc}$ and the remaining norm squared by $P_{\rm ion}$. This is a continuum **proxy**, sensitive to the box and the approximate projection. In particular, $1-P_g$ would also count excited bound states.

### 4.1 Predictions at two frequencies

The input states are coherent, displaced squeezed (half the nominal mean energy in squeezing), squeezed vacuum and $|2\rangle$. The nominal photon mean is 2. The actual initial mean $\bar n_i$ varies slightly with truncation. The reference runs use

1. $\omega=0.75>I_p$, $g_0=0.04$, $T=24$, $(N_x,L_x,\Delta t,n_{\max})=(256,80,0.08,18)$.
2. $\omega=0.35<I_p<2\omega$, $g_0=0.06$, $T=36$, $(512,180,0.08,22)$.

Here $n_{\max}$ counts Fock levels, starting at zero. $g^{(2)}=\langle n(n-1)\rangle/\langle n\rangle^2$ and $\bar n_{\rm ion}$ refer to **outgoing photons** conditioned on the indicated matter outcome. $S_{\rm vN}$ is the pure-state matter–field Schmidt entropy in bits before loss. Two distinct local filters are applied to the matter wavefunction.

* $E_{gc}$ retains the ground mode and the leading left singular vector of the continuum component. The weight $w_{gc}$ is relative to the whole state. This filter keeps coherence between ground and ionized outcomes.
* $E_{\pm}$ first selects the continuum component and then retains one leading mode in each of the $p>0$ and $p<0$ Fourier sectors. $w_\pm$ is relative to $P_{\rm ion}$. The modes depend on the input state. A momentum sign histogram by itself discards their mutual coherence.

After normalizing the filtered state, apply vacuum-loss Kraus operators $K_j=\sqrt{\ell^j/j!}\,\eta^{\hat n/2}a^j$ on the field and take the matter partial transpose. $E_{gc}$ entries below are ordered by $\eta=1,0.9,0.5$. The $E_{\pm}$ column uses $\eta=1$.

| Run and input | $\bar n_i$ | $P_{\rm ion}$ | $P_{\rm exc}$ | $g_g^{(2)}$ | $\bar n_{\rm ion}$ | $g_{\rm ion}^{(2)}$ |
|---|---:|---:|---:|---:|---:|---:|
| 1 · coherent | 2.0000 | 0.00893 | 0.00404 | 1.000 | 1.977 | 1.002 |
| 1 · displaced squeezed | 1.9948 | 0.00882 | 0.00401 | 1.497 | 2.929 | 1.797 |
| 1 · squeezed vacuum | 1.9513 | 0.00839 | 0.00400 | 3.225 | 6.049 | 1.357 |
| 1 · Fock 2 | 2.0000 | 0.00899 | 0.00412 | 0.500 | 1.001 | 0.008 |
| 2 · coherent | 2.0000 | 0.34186 | 0.37961 | 1.774 | 2.100 | 1.124 |
| 2 · displaced squeezed | 1.9987 | 0.33683 | 0.37077 | 1.828 | 3.515 | 1.887 |
| 2 · squeezed vacuum | 1.9794 | 0.25724 | 0.14909 | 20.788 | 6.316 | 1.340 |
| 2 · Fock 2 | 2.0000 | 0.39672 | 0.49662 | 0.502 | 1.980 | 1.154 |

| Run and input | $S_{\rm vN}$ | $E_{gc}(1)$ | $E_{gc}(0.9)$ | $E_{gc}(0.5)$ | $E_{\pm}(1)$ | $w_{gc}$ | $w_\pm$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 · coherent | 0.00044 | 0.0031 | 0.0030 | 0.0022 | 0.1148 | 0.996 | 1.000 |
| 1 · displaced squeezed | 0.05382 | 0.1770 | 0.0849 | 0.0235 | 0.2868 | 0.996 | 0.996 |
| 1 · squeezed vacuum | 0.09464 | 0.2375 | 0.0920 | 0.0232 | 0.4106 | 0.996 | 0.986 |
| 1 · Fock 2 | 0.09616 | 0.2493 | 0.0967 | 0.0188 | 0.1707 | 0.996 | 0.998 |
| 2 · coherent | 0.82127 | 0.5577 | 0.5132 | 0.3220 | 0.8908 | 0.520 | 0.917 |
| 2 · displaced squeezed | 1.02850 | 0.6761 | 0.5720 | 0.3065 | 0.9157 | 0.510 | 0.869 |
| 2 · squeezed vacuum | 1.72216 | 0.7764 | 0.6456 | 0.3604 | 0.9994 | 0.698 | 0.754 |
| 2 · Fock 2 | 1.67918 | 0.7395 | 0.7183 | 0.3453 | 0.9714 | 0.326 | 0.864 |

A single absorption acts approximately as $a$ at weak coupling. Coherent states are its eigenstates, while $a|2\rangle=\sqrt2|1\rangle$. Consistently, the first Fock run gives $\bar n_{\rm ion}=1.001$ and $g^{(2)}_{\rm ion}=0.008$. For squeezed vacuum the high-number components contribute disproportionately to ionization. In the same run $\bar n_{\rm ion}=6.049$ versus 1.889 conditioned on the ground state. These differences can distinguish calibrated candidate inputs with joint photon and matter measurements. Similar yields for coherent and squeezed light show why yield alone is a poor discriminator here.

### 4.2 Coupling scan for run 1

| $g_0$ | Coherent $P_{\rm ion}$ | Coherent $E_{gc}(1)$ | Squeezed vacuum $P_{\rm ion}$ | $E_{gc}(1)$ | $E_{gc}(0.5)$ |
|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.000124 | 0.000013 | 0.000121 | 0.031377 | 0.000356 |
| 0.010 | 0.000501 | 0.000019 | 0.000486 | 0.062193 | 0.001428 |
| 0.020 | 0.002056 | 0.000280 | 0.001984 | 0.122549 | 0.005754 |
| 0.040 | 0.008927 | 0.003137 | 0.008387 | 0.237512 | 0.023223 |
| 0.080 | 0.043383 | 0.038319 | 0.039590 | 0.422468 | 0.086446 |

### 4.3 Sensitivity to discretization

For squeezed vacuum at $\omega=0.75$, $g_0=0.04$, $T=24$, varying several cutoffs together gives the following results. Edge weight is the final probability at $|x|>0.42L_x$. Top weight is the final population of the highest two Fock levels.

| $N_x,L_x,\Delta t,n_{\max}$ | $P_{\rm ion}$ | $S_{\rm vN}$ | $E_{gc}(1)$ | Edge weight | Top weight |
|---|---:|---:|---:|---:|---:|
| 128, 60, 0.16, 12 | 0.0081206 | 0.0911460 | 0.2346651 | $6.2\times10^{-6}$ | $5.1\times10^{-2}$ |
| 192, 70, 0.12, 15 | 0.0094134 | 0.1052480 | 0.2485526 | $8.2\times10^{-7}$ | $2.0\times10^{-2}$ |
| 256, 80, 0.08, 18 | 0.0083871 | 0.0946377 | 0.2375118 | $1.1\times10^{-7}$ | $1.1\times10^{-2}$ |
| 384, 100, 0.05, 24 | 0.0089166 | 0.0943512 | 0.2444543 | $1.2\times10^{-8}$ | $2.7\times10^{-3}$ |
| 384, 100, 0.05, 30 | 0.0089493 | 0.0937350 | 0.2449004 | $1.2\times10^{-8}$ | $6.9\times10^{-4}$ |

At fixed $N_x=384,L_x=100,\Delta t=0.05$, increasing the Fock dimension from 24 to 30 changes $E_{gc}(1)$ by about 0.00045. The change from the reference grid to the last row is larger, about 0.0074. The reference values are finite-grid comparisons. Small edge and top weights alone do not bound all errors, particularly for higher number moments or the second frequency.

## 5. Transferring correlations to a retained idler

### 5.1 Unconditional two-mode squeezed vacuum

For a state proportional to $\sum_{n=0}^{12}\lambda^n|n\rangle_s|n\rangle_i$, let the signal couple to one matter excitation according to
$$
 |g,n\rangle\ \longmapsto\
 \cos(\theta\sqrt n)|g,n\rangle+
 \sin(\theta\sqrt n)|{\rm ion},n-1\rangle,\qquad \sin^2\theta=p_1 .
$$
The second term is absent at $n=0$. Tracing over the spent signal leaves coherences between $|g,n\rangle_{M,i}$ and $|{\rm ion},n+1\rangle_{M,i}$. Apply loss $\eta_i$ on the remaining idler. The table gives matter–idler log-negativity without heralding and the probabilities of a nonvacuum idler conditioned on ionization or survival.

| $p_1$ | $\lambda$ | $\eta_i$ | $E_{\mathcal N}$ | $P_{\rm ion}$ | $P(i\mid{\rm ion})$ | $P(i\mid g)$ | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.05 | 0.40 | 0.01885 | 0.000125 | 0.40118 | 0.00095 | 421.7 |
| 0.05 | 0.15 | 0.10 | 0.02632 | 0.001150 | 0.10406 | 0.00218 | 47.7 |
| 0.25 | 0.30 | 1.00 | 0.29566 | 0.024291 | 1.00000 | 0.06734 | 14.8 |
| 0.25 | 0.30 | 0.40 | 0.20309 | 0.024291 | 0.44063 | 0.02803 | 15.7 |
| 0.25 | 0.30 | 0.10 | 0.10018 | 0.024291 | 0.11584 | 0.00715 | 16.2 |
| 0.50 | 0.50 | 0.40 | 0.38112 | 0.146433 | 0.50379 | 0.05140 | 9.8 |

Dephasing the input in pair number preserves these click probabilities and removes the coherences. The control is diagonal in a product basis, with $E_{\mathcal N}=0$ up to roundoff. A large heralding ratio can reveal pair-number correlations but cannot certify transfer of entanglement. Accessing the off-diagonal terms in this protocol would require coherent readout across $g$ and the ionized sector.

### 5.2 Polarization transfer conditioned on coincidences

Instead, use two orthogonal **ionized** matter states $|+\rangle,|-\rangle$ and a polarization-entangled source from spontaneous parametric down-conversion (SPDC). The truncated input is
$$
 |\psi\rangle\ \propto\
 \sum_{n_H+n_V\le N_{\rm pair}}
 \lambda^{n_H+n_V}|n_H,n_V\rangle_s|n_V,n_H\rangle_i.
$$
Assume signal $H,V$ map coherently to matter $+,-$ with no residual distinguishing record in the ideal single-pair case. The retained ideal pair is $|\Psi^+\rangle=(|+V\rangle+|-H\rangle)/\sqrt2$. Polarization conversion to circular components can be included in the transfer. Which-path information in unobserved electron or recoil modes can reduce or destroy the needed coherence.

The [two-mode code](tmsv_biphoton_protocol.py) assigns each signal photon a binomial transmission $q_s=\eta_s p_1$ into the detected excitation, retaining exactly one such excitation. The idler transmission is $\eta_i$. For fixed total transmitted idler number $k\ge1$ the effective filter identifies $|k,0\rangle$ with $|H\rangle$ and $|0,k\rangle$ with $|V\rangle$, rejecting double clicks. Amplitudes add coherently for equal residual signal and idler occupations and equal $k$, then those labels are traced out. This assumes a **fixed filter before the analyzer settings**. For multiphoton events ordinary threshold detectors following variable rotations need a separate measurement model.

True coincidences get weight $(1-p_d)^2$, with $p_d$ the idler dark probability per channel. The matter depolarization map on this part is $\rho\mapsto V_{\rm pol}\rho+(1-V_{\rm pol})I_M/2\otimes\operatorname{Tr}_M\rho$. Diagonal accidentals include a single idler dark outcome with weight $p_d(1-p_d)$ per channel when the idler is absent, a random matter label with weight $p_{dm}/2$ per label when matter is absent, and their product for two absent detections. This is the specified small-dark-count model. Normalizing the resulting four-state matrix gives the conditional observables.

For $N_{\rm pair}=5$, $\eta_s=0.50$, $p_1=10^{-3}$, $p_d=10^{-5}$, $p_{dm}=0$, $V_{\rm pol}=0.95$, the fidelity $F$ is with $|\Psi^+\rangle$ and $C$ denotes concurrence. CHSH is optimized over Pauli axes on each qubit. It uses $2\sqrt{t_1+t_2}$ for the two largest eigenvalues of $T^\mathsf{T}T$ with $T_{jk}=\langle\sigma_j\otimes\sigma_k\rangle$.

| $\eta_i$ | $\lambda$ | $P_{\rm coinc}$ | $F$ | $C$ | $E_{\mathcal N}$ | CHSH |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.05 | $1.26\times10^{-6}$ | 0.9595 | 0.9191 | 0.9404 | 2.6769 |
| 0.5 | 0.20 | $2.16\times10^{-5}$ | 0.9172 | 0.8344 | 0.8753 | 2.5340 |
| 0.5 | 0.35 | $7.74\times10^{-5}$ | 0.8357 | 0.6714 | 0.7411 | 2.2645 |
| 0.1 | 0.05 | $2.52\times10^{-7}$ | 0.9589 | 0.9179 | 0.9395 | 2.6738 |
| 0.1 | 0.10 | $1.04\times10^{-6}$ | 0.9489 | 0.8977 | 0.9243 | 2.6364 |
| 0.1 | 0.35 | $1.88\times10^{-5}$ | 0.8250 | 0.6500 | 0.7224 | 2.1786 |
| 0.02 | 0.10 | $2.08\times10^{-7}$ | 0.9480 | 0.8959 | 0.9229 | 2.6324 |
| 0.005 | 0.10 | $5.22\times10^{-8}$ | 0.9459 | 0.8917 | 0.9197 | 2.6243 |
| 0.005 | 0.35 | $9.88\times10^{-7}$ | 0.8214 | 0.6427 | 0.7161 | 2.1553 |
| 0.005, dephased | 0.10 | $5.22\times10^{-8}$ | 0.4820 | 0 | 0 | 1.8558 |

The last row dephases the **same** conditional state, preserving its diagonals and coincidence rate. CHSH is optimized separately for each row. The earlier 1.9685 control used $\eta_i=0.20$, $N_{\rm pair}=3$ and $V_{\rm pol}=1$ at $\lambda=0.10$. It is retained as a separate case in `spdc_classical_control`.

**Pair cutoff.** For the $\eta_i=0.005,\lambda=0.10$ example, $N_{\rm pair}=5,6$ give CHSH 2.624334612 and 2.624334595. Adding $p_{dm}=10^{-6}$ gives 2.618271 at cutoff 5. At higher gain $\lambda=0.45$, $\eta_i=0.10$, $p_{dm}=10^{-6}$, the sequence for cutoffs 3 through 6 is 2.029820, 1.966084, 1.943181, 1.935557. A small cutoff can change the classification near 2. The [data](data/tmsv_biphoton_protocol.json) include a separate moderate-gain convergence check and a 65-point logarithmic scan of $\lambda$ from $10^{-5}$ to 0.55. At $p_d=10^{-5},p_{dm}=10^{-6},\eta_i=0.10$, the first and last sampled violations at cutoff 5 are approximately 0.000843 and 0.391. These sampled edges have no claim to threshold precision.

### 5.3 What must be measured?

Measuring the matter branch in its defining basis alone cannot distinguish the coherent pair from its matched dephasing. For the noisy $\eta_i=0.005,\lambda=0.10$ example, the joint Pauli correlations are $T=\operatorname{diag}(t,t,z)$ with $t=2\operatorname{Re}\rho_{+V,-H}\simeq0.927796$ and $z=\langle\sigma_z\otimes\sigma_z\rangle\simeq-0.927889$. Choose the two matter and two idler observables
$$
 A_0=\sigma_z,\quad A_1=\sigma_x,\qquad
 B_{0,1}=\frac{z\sigma_z\pm t\sigma_x}{\sqrt{z^2+t^2}} .
$$
Then $\langle A_0\otimes(B_0+B_1)+A_1\otimes(B_0-B_1)\rangle=2\sqrt{z^2+t^2}=2.6243$ to the precision shown. Dephasing while keeping these analyzers fixed gives $2z^2/\sqrt{z^2+t^2}=1.3123$. Optimizing both pairs of Pauli axes for the dephased state gives $2|z|=1.8558$.

Measuring $\sigma_x$ would require coherent readout of a superposition of the two matter states, for example via rotations on a resolved ion qubit followed by state-selective detection. An ion-only scheme would have to preserve coherence after tracing out the electron. The partition and the readout must be specified together.

At 100 MHz, the example probability $5.22\times10^{-8}$ corresponds to about 5.2 coincidences per second before any unmodeled duty-cycle restrictions. Conditioning on so few events requires trusted sampling. This prediction concerns the coincidence state. It does not close the detection loophole or establish violation for an unfiltered ensemble.

## 6. What remains open

The two-branch calculation omits the full continuum of trajectories, Coulomb corrections and multimode dynamics. The soft-core calculation omits three-dimensional angular momentum and species-specific channels. The transfer probability and visibility in the two-mode examples are inputs. An experimental proposal still needs a level scheme, adequate photon energy or a two-step excitation, a calculation of spin and recoil distinguishability, a calibrated multiphoton readout and control of accidental ionizations in a real target. These models leave open whether free-space strong-field ATI itself can prepare loss-robust, experimentally verifiable light–matter entanglement.

## 7. Reproduction

From the folder containing this file, use Python with NumPy and SciPy. Run sequentially with one BLAS thread.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 dati_squeezed_loss.py
python3 plot_loss.py
python3 tdse_single_mode.py
python3 tmsv_biphoton_protocol.py
python3 verify_revision.py
```

[README.md](README.md) maps the results to the JSON files. [bounds.md](bounds.md) gives the independent inequalities, the thermal cutoff estimate and the threshold verification procedure. The main loss calculation uses [mixed_loss.py](mixed_loss.py) and [feasibility.py](feasibility.py).

