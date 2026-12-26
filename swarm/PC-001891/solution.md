# Specific heat and four-point susceptibility in 3D frustration-limited domain models

**PC-001891 · Partial result**

## 1. Predictions and what they can test

In the frustration-limited domain (FLD) model, the distribution of sizes changes both contributions to the peak of $\chi_4$. For independent, Poisson-switching domains in the unshifted mosaic of Section 2, the temperature slopes of the **cooperative peak** and the **thermal peak multiplied by $c_{\rm tot}$** against $X=\ln(\tau_\alpha/\tau_\infty)$ on log–log axes are

- **KKT** with $\nu=2/3$ gives $(1/4,1/4)$.
- **Coulomb strain** with $(\nu,\eta)=(0.6301,0.0363)$ gives $(-0.135303,-0.201188)$.

These are limiting **temperature** slopes at fixed frustration within each temperature interval. To approach $T^*$ from below while retaining large barriers, one needs progressively smaller $K$. On the Coulomb branch the peak decreases slowly as $X$ increases in this regime. On the KKT branch the two terms have the same leading power of $K$. Their relative size still depends on the heat capacity and the barrier amplitudes.

[Berthier and Biroli, Sec. IV.D.2](https://arxiv.org/pdf/1011.2578#page=42) ask for tests using both thermodynamics and dynamic correlations. We give predictions conditional on a choice of free energy, overlap and dynamics. We compare the FLD predictions to a single-size random first-order transition (RFOT) estimate and to ordering in lattice models.

| Model | Heat capacity | Structure and relaxation | Four-point observable | Thermal fraction or bound |
|---|---|---|---|---|
| **RFOT, single-size estimate** ($\theta=\psi=2$) | $c_{\rm tot}=2.5$ imposed | One exponential, $\xi=(T-T_K)^{-1}$ | Cooperative peak $\propto X^{3/2}$, thermal peak $\propto X^3$ near $T_K$ | $\mathcal R=0.7253$ to $0.9968$ in Section 2.3 |
| **FLD, KKT size distribution** | Positive frustration correction to $c_{\rm bulk}$ | Exponential per domain, stretched average | $\chi_{4,\rm coop}^\star\propto X^{1/4}$, $\chi_{4,\rm therm}^\star\propto X^{1/4}/c_{\rm tot}$ | At fixed $T$ both peaks scale as $K^{-1}$ up to $c_{\rm tot}$. In the last window $\mathcal R\simeq0.503$ |
| **FLD, Coulomb size distribution** | Negative frustration correction to $c_{\rm bulk}$ | Same dynamics, different size law | $\chi_{4,\rm coop}^\star\propto X^{-0.135303}$, $\chi_{4,\rm therm}^\star\propto X^{-0.201188}/c_{\rm tot}$ | $\mathcal R=0.338$ to $0.450$ in the finite examples at $K=0.01$ |
| **Coulomb spherical model**, large $N$ | Smooth crossover, $1/2-c_v\sim Q^{1/4}\Phi_c$ | Shell at $k_0=(4\pi Q)^{1/4}$, exponential modes | Gaussian plateau $T^2 I_2$, $I_2\propto Q^{1/2}\tau^{3/2}$ in the shell | Static energy bound small relative to the large plateau |
| **Coulomb Ising and clock**, lattice simulations | E.g. Ising $c_v=0.70$ at $Q=0.02,L=20,T=3.00$ | Finite-$k$ peak, nearly exponential peak mode despite stretched local decay | Plateau versus $S_{\max}$ slopes $0.88$–$1.12$ for the Ising series of Section 4.4 | Small $\mathcal R_Q$ at the late overlap peak, $\mathcal R_P=0.468$ in the example |
| **Unfrustrated Ising**, lattice simulations | Rising $c_v$ near $T_c^0$, sensitive to magnetization constraint | Peak at $k=0$ for single-spin updates, $2\pi/L$ for swaps | Plateau slopes $0.52$–$0.53$ for swaps at $L=16,20$ | Small late $\mathcal R_Q$ also here |
| **Unfrustrated three-state Potts**, lattice simulations | $c_v=1.59$–$2.28$ at $T=1.825,L=32,24$ | Strong uniform order fluctuations near a weakly first-order transition | Persistence peak $1.36$–$1.97$, overlap peak $2.76$–$4.11$ | $\mathcal R_P=0.72$–$0.80$, $\mathcal R_Q=0.37$–$0.47$ |

The top three rows use the phenomenological thermal term of Section 2. The last four use equilibrium energy covariances. A persistence peak and a spin-overlap plateau also measure different things. In particular, a growing static structure factor can raise the latter even when a single Fourier mode relaxes almost exponentially.

**Implication for a liquid.** Heat capacity and $\chi_4(t)$ can test a specified model together, but these calculations do not identify the symmetry of local order from the two curves. One would also need structural measurements that distinguish the proposed locally preferred arrangement from crystal-compatible bond order and relate each to slow regions. The unfrustrated spins are controls for ordinary ordering. They do not implement the local geometry of a molecular crystal. The constant-pressure and microscopic 3D liquid questions remain open.

---

## 2. Level 1. Independent domains with a distribution of sizes

Set $T^*=a=k_B=\tau_\infty=1$, $E_\infty=0$. We write $\epsilon=1-T/T^*>0$ for the reduced temperature (`t` in the data), reserving $t$ for the lag. For a domain of size $L$ the free energy per unit volume and its minimum are

$$
\Phi(L,T)=\sigma/L-\phi+sL^2,\qquad
L^*=(\sigma/2s)^{1/3},\qquad
\Phi_*=\tfrac32\sigma/L^*-\phi .
$$

Following [Tarjus et al., Eqs. (30)–(31), (36)–(38)](https://arxiv.org/pdf/cond-mat/0509127#page=30), specialize to $\kappa=1$ and zero barrier shift $m_{\rm sh}=0$. Write $x=L/L^*$ and

$$
D(x)=x^2-\tfrac32 x^3+\tfrac12 x^5
     =\tfrac12 x^2(x-1)^2(x+2),\qquad
Z_n=\int_0^\infty x^n e^{-\gamma D(x)}\,dx,
$$
$$
\gamma=B_0\sigma L^{*2}/T,\qquad
\rho(x)=e^{-\gamma D(x)}/Z_0,\qquad
\ln(\tau(x)/\tau_\infty)=b\gamma x^2,\qquad
\Delta E^*/T=b\gamma .
$$

The calculation uses $b=B_0=1$ unless shown symbolically. A random volume element samples $w_v=x^3 e^{-\gamma D}/Z_3$. This choice differs from the $L^2\rho(L,T)\,dL$ measure for dielectric relaxation in Eq. (38) of Tarjus et al. The volume weighting here matches the overlap below.

### 2.1 Heat capacity at fixed frustration

Take $\xi_0=\epsilon^{-\nu}$, $\sigma=\epsilon^{2\nu}$ and $\phi=\epsilon^{3\nu}$. Write $L^*=A K^{-a_K}\epsilon^\ell$ and $\psi=2(\nu+\ell)$, so $\gamma=B_0 A^2 K^{-2a_K}\epsilon^\psi/T$. The label KKT denotes the heuristic size law $L^*\propto K^{-1/2}/\xi_0$ discussed [after Eq. (32) in Tarjus et al.](https://arxiv.org/pdf/cond-mat/0509127#page=29). The two strain prescriptions give

| Prescription | $A$ | $a_K$ | $\ell$ | $\psi$ | $p=2\nu-\ell$ |
|---|---:|---:|---:|---:|---:|
| KKT, $s=\sigma/(2L^{*3})\propto K^{3/2}\epsilon^{-\nu}$ | $1$ | $1/2$ | $\nu$ | $4\nu=8/3$ | $\nu=2/3$ |
| Coulomb, $s=Km^2=K\epsilon^{(1+\eta)\nu}$ | $2^{-1/3}$ | $1/3$ | $(1-\eta)\nu/3$ | $(8-2\eta)\nu/3\simeq1.6650$ | $(5+\eta)\nu/3\simeq1.0578$ |

In the second row, the energy of uniform order in a domain scales as $Km^2L^5$ in 3D. Balancing the frustration cost $\delta\Phi=\tfrac32\sigma/L^*$ against $\phi$ gives $\epsilon_K\sim K^{1/[(4-\eta)\nu]}$. Both models require at least $L^*\gtrsim\xi_0$ for a domain interpretation.

For the thermodynamic prescription used here, $v_1=L^{*3} Z_3/Z_0$ is the mean volume per domain. We take a size entropy contribution $f_{\rm fluct}=-T\ln(L^* Z_0)/v_1$ with size measured in the chosen microscopic unit. This is an extra phenomenological assumption. With derivatives at fixed $K$,

$$
c_{\rm bulk}=-T\Phi_*''=\frac{T}{\epsilon^2}
  \left[3\nu(3\nu-1)\epsilon^{3\nu}-p(p-1)\delta\Phi\right],\qquad
c_{\rm fluct}=-T f_{\rm fluct}'',\qquad
c_{\rm exc}=c_{\rm bulk}+c_{\rm fluct},\qquad c_{\rm tot}=1.5+c_{\rm exc}.
$$

The frustration correction to $c_{\rm bulk}$ is positive for KKT and negative for Coulomb strain. The sign of $c_{\rm fluct}$ can depend on temperature. For example, at $K=0.01$ it changes sign for Coulomb strain between $T=0.65$ and $0.55$ (Section 2.3). No extrapolation of this prescription through the domain crossover is assumed.

### 2.2 Four-point susceptibility and large-barrier exponents

**Observable.** Let $r=t/\tau(x)$, $P=\exp(-r)$, $F(t)=\langle P\rangle_v$ and $F(\tau_\alpha)=e^{-1}$, where $\langle\cdot\rangle_v$ uses $w_v$. Independent Poisson switching gives a Bernoulli variance $P(1-P)$ per domain of given size. Summing the conditional variances with squared volume weights and dividing by total volume gives

$$
\chi_{4,\rm coop}(t)=L^{*3}\langle x^3P(1-P)\rangle_v .
$$

We use an additive model for a thermal (energy or enthalpy fluctuation) contribution,

$$
\chi_T(t)=\left.\partial_T F(t)\right|_{t,K},\qquad
\chi_{4,\rm therm}(t)=\frac{T^2}{c_{\rm tot}}\chi_T(t)^2,\qquad
\chi_4(t)=\chi_{4,\rm coop}(t)+\chi_{4,\rm therm}(t).
$$

This models a fluctuating common temperature in addition to the conditional Poisson variance. The ensemble decomposition for energy-conserving dynamics motivates it ([Berthier and Biroli, Eqs. (31)–(32)](https://arxiv.org/pdf/1011.2578#page=18)). The bound alone does not imply this equality for temperature-dependent stochastic rates. At fixed volume the relevant fluctuation is energy. A constant-pressure enthalpy calculation would require the corresponding $c_p$ and response. The code retains `nvt` as a label for this model sum.

A star denotes the maximum of the indicated function of lag. Define $\mathcal R=\chi_{4,\rm therm}(t_{\rm pk})/\chi_4(t_{\rm pk})$ at the maximum of the **sum**. The individual maxima can occur at different times. Their ratio is a separate diagnostic.

**The scaling window.** We want $\epsilon\ll1$ with $K\to0$ fast enough that $\Delta E^*/T=b\gamma\gg1$ and $L^*/\xi_0=\sqrt{\gamma T/B_0}\gg1$. At any fixed $K>0$, taking $T\uparrow T^*$ eventually sends the barrier to zero. The powers below are limits of slopes
$$
s_Y=\left.\frac{d\ln Y}{d\ln X}\right|_K,\qquad X=\ln(\tau_\alpha/\tau_\infty),
$$
evaluated **within** the large-barrier window, with $\epsilon\to0$ and $\gamma\to\infty$ for the limiting values. A secant between two temperatures has one common $K$. Changing $K$ between windows lets them approach $T^*$. A slope along a path that changes $K$ as it changes $T$ would include the explicit $K$ dependence of the amplitudes.

**Spread of log lifetimes.** The two minima of $D$ are $x=0$ and $1$. Both contribute to $Z_0$, but the boundary contribution to $Z_3$ is $O(\gamma^{-2})$ compared with $O(\gamma^{-1/2})$ at $1$. Under the volume measure, $D''(1)=3$ gives a leading normal fluctuation $x-1\sim N(0,1/(3\gamma))$. Consequently

$$
\ln(\tau(x)/\tau_\infty)=b\gamma+2b\gamma(x-1)+b\gamma(x-1)^2,\qquad
W=\frac{2b}{\sqrt3}\sqrt{\gamma}.
$$

The standard deviation of $\ln\tau$ is asymptotic to $W$. In particular, even a log-lifetime offset of order $\gamma$ in the $x\simeq0$ population contributes only $O(\gamma^{1/2})$ to the variance, compared with $W^2=O(\gamma)$ from $x\simeq1$. The relative spread in size shrinks while the spread in log lifetimes grows. With $u=(\ln(t/\tau_\infty)-b\gamma)/W$ and standard normal density $\varphi$ and CDF $\mathcal N$, $F(t)\to1-\mathcal N(u)$. Thus $X=b\gamma+W\mathcal N^{-1}(1-e^{-1})+O(1)$.

**The two peak heights.** The change of variable $\lambda=b\gamma x^2$ gives the exact volume-weighted density
$$
f_v(\lambda)=\frac{x^2 e^{-\gamma D(x)}}{2b\gamma Z_3},\qquad x=\sqrt{\lambda/(b\gamma)}.
$$
At a given lag, only a band of log lifetimes of width $O(1)$ contributes appreciably to $P(1-P)$ or $rP$. For bounded $u$ the density in this band is asymptotic to $\varphi(u)/W$ and $x=1+O(\gamma^{-1/2})$. For $x\ge1/2$, $D(x)/(x^2-1)^2=x^2(x+2)/(2(x+1)^2)$ is bounded below by a positive constant, using the continuous extension at 1. Thus the tails of $Wf_v$ on this part are bounded by a Gaussian in $(\lambda-b\gamma)/W$ even with the extra powers of $x$ below. The kernel areas in $z=\ln r$ are
$$
\int_{-\infty}^{\infty}P(1-P)\,dz
=\int_0^\infty\frac{e^{-r}-e^{-2r}}{r}\,dr=\ln2,\qquad
\int_{-\infty}^{\infty}rP\,dz=1 .
$$

Differentiating the normalized distribution as well as the rates gives
$$
\chi_T(t)=\gamma'\left[b\langle x^2 rP\rangle_v
              -\operatorname{Cov}_v(D,P)\right],\qquad
\gamma'=-\gamma(\psi/\epsilon+1/T).
$$
The covariance is $O(\gamma^{-1})$ since $\langle D\rangle_v=O(\gamma^{-1})$ and $0\le P\le1$. The leading response term in brackets is $b\varphi(u)/W$. The cooperative and thermal profiles are therefore proportional to $\varphi(u)$ and $\varphi(u)^2$, respectively. Both peak at $u=0$ to leading order. Over the remaining region $x<1/2$ the total volume weight is $O(\gamma^{-3/2})$ and the conditional mean of the extra $x^3$ in the cooperative integrand is $O(\gamma^{-3/2})$. This contribution is subleading even at its own preferred lag, as is the corresponding $x^2 rP$ contribution to the response. We obtain

$$
\boxed{\ \chi_{4,\rm coop}^\star\sim
  \frac{L^{*3}\ln2}{\sqrt{2\pi}\,W},\qquad
 c_{\rm tot}\chi_{4,\rm therm}^\star\sim
  \frac{(Tb\gamma')^2}{2\pi W^2}
  =\frac{3}{8\pi}\gamma(1+\psi T/\epsilon)^2\ } .
$$

Because the two leading profiles attain their maxima at the same scaled lag, the model also predicts a time dependence for bounded $u$,
$$
\frac{\chi_4(t)}{\chi_4^\star}
=(1-\mathcal R)e^{-u^2/2}+\mathcal R e^{-u^2}+o(1).
$$
Here the center in log lag is $b\gamma$. The alpha time lies a finite distance from this center on the $u$ scale.

The single-size approximation misses a factor proportional to $X^{-1/2}$ for the cooperative peak and $X^{-1}$ for the thermal peak. The local stretching exponent $\beta_{\rm loc}=e\langle rP\rangle_v$ at $\tau_\alpha$ is itself of order $1/W$. It samples a different scaled lag, so multiplying a single-size thermal peak by $\beta_{\rm loc}^2$ does not give the exact maximum.

**Powers and ratios.** Up to smooth factors of $T$, the two quantities in the box scale as $K^{-2a_K}\epsilon^{3\ell-\psi/2}$ and $K^{-2a_K}\epsilon^{\psi-2}$. Since $X\sim b\gamma$, the fixed-$K$ slopes are

| Prescription | $s_{\chi_{4,\rm coop}^\star}=3\ell/\psi-1/2$ | $s_{c_{\rm tot}\chi_{4,\rm therm}^\star}=1-2/\psi$ |
|---|---:|---:|
| KKT | $1/4$ | $1-1/(2\nu)=1/4$ |
| Coulomb strain | $3(1-\eta)/(8-2\eta)-1/2=-0.135303$ | $1-3/[(4-\eta)\nu]=-0.201188$ |

The raw thermal slope subtracts $s_{c_{\rm tot}}$. At fixed temperature, the two explicit $K$ powers cancel in the peak ratio. In fact
$$
\frac{\chi_{4,\rm therm}^\star}{\chi_{4,\rm coop}^\star}
\sim\frac{\sqrt{3/(8\pi)}\,b B_0^{3/2}}{\ln 2}
\frac{\epsilon^{3\nu}}{T^{3/2}c_{\rm tot}}
(1+\psi T/\epsilon)^2 .
$$

For KKT, $3\nu-2=0$. The leading ratio near $T^*$ is $3.54448/c_{\rm tot}$ with the stated amplitudes. It has no $K^{-1/2}$ enhancement and does not force $\mathcal R$ to unity. For Coulomb strain both powers in the table are negative. The raw thermal and summed peaks also decrease slowly with increasing $X$ in the windows below, including the model's temperature-dependent heat capacity.

**Effect of the heat capacity.** In the windows used here $\gamma$ grows as a power of $1/\epsilon$ between successive pairs. Expanding at both minima gives $Z_0\sim(\sqrt\pi/2+\sqrt{2\pi/3})/\sqrt\gamma$ and $Z_3\sim\sqrt{2\pi/(3\gamma)}$. Thus $\ln(L^*Z_0)=\mathrm{const}-\nu\ln\epsilon+\frac12\ln T+o(1)$ and $v_1$ is asymptotic to a constant times $L^{*3}$. Taking **fixed-$K$** derivatives in Section 2.1 gives
$$
c_{\rm tot}=1.5+T\epsilon^{3\nu-2}
\left[3\nu(3\nu-1)+O(\gamma^{-1/2})+
 O\!\left((1+\lvert\ln\epsilon\rvert)\gamma^{-3/2}\right)\right].
$$
The two error terms come from $\delta\Phi$ and the size entropy, respectively. For KKT this gives $c_{\rm tot}\to3.5$ and $\mathcal R\to0.50316$, since both scaled profiles peak at $u=0$. For Coulomb strain $3\nu-2=-0.1097$. If the singular term dominates the background, the raw thermal slope tends to $1-2/\psi-(3\nu-2)/\psi=1-3\nu/\psi$, equal to the cooperative slope. The background still matters in the numerical examples.

### 2.3 Direct quadrature of the peaks

Run `python3 level1_fld_mosaic.py` from this folder. `data/level1_data.json` contains the finite parameters (`tables`) and both endpoints of every slope (`slopes` → model → `windows`). The calculation uses the following steps.

1. Integrate in $y=\sqrt{\gamma}(x-1)$ with Gauss–Legendre panels near both minima, using the factored $D$. At every trial log lag, split the panels further at fixed values of $\ln r$ to resolve the thin response region. The calculation works with $\ln(t/\tau_\infty)-b\gamma$ and never exponentiates a large barrier. Unrepresentable linear times are `null` in the data. Log times are always retained.
2. Evaluate the fixed-lag derivative in Section 2.2, including the covariance. For the heat capacity, use $(\ln Z_n)'=-\gamma'\langle D\rangle_n$ and $(\ln Z_n)''=(\gamma')^2\operatorname{Var}_n D-\gamma''\langle D\rangle_n$, where the weights are proportional to $x^n e^{-\gamma D}$. These derivatives avoid differencing across a temperature interval wider than the scaling window.
3. Solve $F=e^{-1}$ for $X$. Scan log lag in steps of $\max(1,W)/2$, including a second scan near zero log lag. Refine the highest sampled peak of each term and of their pointwise sum by finding a zero of its log-lag derivative. The numerical slopes use only the resulting `ln_tau_a`, `chi4_coop_pk`, `chi4_therm_pk`, `chi4_nvt_pk` and `c_tot`. The limiting formulas are evaluated separately.

**Window selection.** At $K=10^{-4}$, the earlier test temperatures $0.98$ and $0.99$ give $(X,L^*/\xi_0)$ of $(0.663,0.543)$ and $(0.190,0.215)$ for KKT, $(0.870,0.659)$ and $(0.389,0.370)$ for Coulomb strain. Both ratios of lengths are below one for each model. `verify_level1.py` lists these points for diagnosis only.

**Large-barrier check.** For each row, choose $K=[A^2\epsilon_0^\psi/((1-\epsilon_0)\gamma_0)]^{1/(2a_K)}$ and keep it fixed from $\epsilon_0$ to $2\epsilon_0$. Use $s_Y=\ln(Y_2/Y_1)/\ln(X_2/X_1)$. Here $C$ and $H$ are the separate cooperative and thermal peak heights. $S$ is the maximum of their pointwise sum.

| Model | $\epsilon_0$ | $\gamma_0$ | $K$ | $s_C$ | $s_{c_{\rm tot}H}$ | $s_H$ | $s_S$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| KKT | $10^{-2}$ | $10^2$ | $4.6885\,10^{-8}$ | 0.234962 | 0.246270 | 0.260898 | 0.248340 |
| KKT | $10^{-3}$ | $10^4$ | $1.0010\,10^{-12}$ | 0.249751 | 0.249991 | 0.250620 | 0.250194 |
| KKT | $10^{-4}$ | $10^6$ | $2.1547\,10^{-17}$ | 0.249990 | 0.250004 | 0.250066 | 0.250028 |
| KKT | $10^{-5}$ | $10^8$ | $4.6416\,10^{-22}$ | 0.249999 | 0.250000 | 0.250007 | 0.250003 |
| KKT | $10^{-6}$ | $10^{10}$ | $1.0000\,10^{-26}$ | 0.250000 | 0.250000 | 0.250001 | 0.250000 |
| Coulomb | $10^{-2}$ | $10^2$ | $5.1341\,10^{-9}$ | −0.157953 | −0.205111 | −0.155025 | −0.156407 |
| Coulomb | $10^{-3}$ | $10^4$ | $1.6108\,10^{-14}$ | −0.136023 | −0.201203 | −0.154793 | −0.142859 |
| Coulomb | $10^{-4}$ | $10^6$ | $5.1159\,10^{-20}$ | −0.135357 | −0.201184 | −0.151860 | −0.141636 |
| Coulomb | $10^{-5}$ | $10^8$ | $1.6268\,10^{-25}$ | −0.135308 | −0.201188 | −0.148970 | −0.140693 |
| Coulomb | $10^{-6}$ | $10^{10}$ | $5.1738\,10^{-31}$ | −0.135303 | −0.201188 | −0.146439 | −0.139820 |

All these endpoints have $X\ge103.70$ and $L^*/\xi_0\ge9.94$. In the last pair for each model, $L^*/\xi_0$ starts near $10^5$. $X$ ranges from $1.000004\times10^{10}$ to $6.349620\times10^{10}$ for KKT and to $3.171187\times10^{10}$ for Coulomb. The measured log–log slope of the volume-weighted standard deviation of $\ln\tau$ against $X$ is $0.5000002$ in each last pair. For Coulomb, $c_{\rm tot}$ changes from $9.16066$ to $8.59975$, so $s_{c_{\rm tot}}=-0.054749$ accounts for the difference between $s_{c_{\rm tot}H}$ and the raw thermal slope. These extreme windows are numerical tests of the asymptotics. They lie far beyond laboratory time scales.

**Numerical resolution.** The default rule uses 32 nodes per panel and $x_{\max}=6$. Repeating the last pair for both models with 48 nodes per panel, $x_{\max}=8$ and half the main scan step changes the tabulated slopes by less than $10^{-8}$.

For a second check, `python3 verify_level1.py` reads the saved data and integrates in log lifetime $\lambda=\gamma x^2$ with adaptive quadrature. The volume density is proportional to $\lambda\exp[-\gamma D(\sqrt{\lambda/\gamma})]$. Differentiating at fixed $\lambda$ gives $\partial_{\ln\gamma}F=\operatorname{Cov}_v(P,3\gamma x^3(x^2-1)/4)$. This avoids differentiating the rate explicitly. The script takes five-point second differences of the free energies and independently maximizes the curves without using peak derivatives. The 60 peak heights in the slope study agree within $2\times10^{-9}$ relative. Across all 60 parameter records including finite examples and ratio checks, the two heat-capacity contributions agree within $10^{-7}$ absolute. These checks separate integration and maximization errors from the appreciable finite-window offsets in the first rows.

**Fixed lag and profile checks.** The same independent code takes five-point differences of $F$ in temperature at each of the 20 stored thermal peak lags. It holds the physical lag fixed while recomputing the changing log-time center at each temperature. Using steps $0.01\epsilon/\sqrt\gamma$ and $0.005\epsilon/\sqrt\gamma$, the largest observed relative error in the reconstructed thermal height was $6.27\times10^{-8}$. At the four endpoints of the two final pairs, it also checks $u=0,\pm0.5,\pm1,\pm2$. The maximum absolute deviations of $F$ and the three peak-normalized curves (cooperative, thermal and sum) from the limiting profiles in Section 2.2 were $1.21\times10^{-6},1.03\times10^{-5},8.85\times10^{-6}$ and $8.82\times10^{-6}$, respectively. These last differences include finite-barrier effects.

**One $K$ for both models.** As a further check, the independent solver takes $K=10^{-22}$ and $\epsilon=(1,1.5,2,3,4)\times10^{-5}$ for both prescriptions. It determines $X$ and the two peaks afresh at all five temperatures. Unweighted linear fits of $\ln C$ and $\ln(c_{\rm tot} H)$ against $\ln X$ give $(0.249995,0.249997)$ for KKT and $(-0.135322,-0.201203)$ for Coulomb strain. These fits do not use the $K$ chosen from $\gamma_0$ in the table.

**Finite-parameter quadrature.** The optional `verify_grid.py` integrates directly in $x$ up to 8. It uses finite temperature differences of the free energy and $F$, then maximizes each curve without peak derivatives. Across the 36 finite grid points, the largest relative difference in any peak height was $8.3\times10^{-8}$. This direct method is used only on the finite grid. A separate rerun of the split quadrature at the finer settings above for all 60 parameter records changed $X$, the log-lifetime standard deviation, $c_{\rm tot}$, $\mathcal R$ and all three peaks by less than $10^{-8}$ relative.

At $K=0.05$, $T=0.65$ the KKT calculation gives

| Nodes per panel | $c_{\rm bulk}$ | $c_{\rm fluct}$ | $\tau_\alpha$ | $\chi_{4,\rm coop}^\star$ | $\chi_{4,\rm therm}^\star$ | $\mathcal R$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1.49642030 | 0.71202404 | 13.38189297 | 3.41073206 | 2.65554072 | 0.43781066 |
| 16 | 1.49642030 | 0.71202925 | 13.38189271 | 3.41073201 | 2.65553656 | 0.43781028 |
| 32 | 1.49642030 | 0.71202925 | 13.38189271 | 3.41073201 | 2.65553656 | 0.43781028 |
| 64 | 1.49642030 | 0.71202925 | 13.38189271 | 3.41073201 | 2.65553656 | 0.43781028 |

**Finite examples.** These are all rows of the finite-parameter grid in `tables` with $L^*\ge\xi_0$. Some barely meet this length criterion. They are excluded from the exponent check. Here $\beta_{\rm loc}=d\ln(-\ln F)/d\ln t$ at $F=1/e$ (`beta_kww`) measures local stretching.

| Model | $K$ | $T$ | $\gamma$ | $X$ | $c_{\rm bulk}$ | $c_{\rm fluct}$ | $c_{\rm exc}$ | $\chi_{4,\rm coop}^\star$ | $\chi_{4,\rm therm}^\star$ | $\chi_4^\star$ | $\beta_{\rm loc}$ | $\mathcal R$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| KKT | 0.05 | 0.65 | 1.87 | 2.59 | 1.496 | +0.712 | 2.208 | 3.41 | 2.66 | 6.06 | 0.679 | 0.4378 |
| KKT | 0.05 | 0.55 | 4.32 | 5.27 | 1.219 | +0.460 | 1.679 | 3.19 | 3.57 | 6.76 | 0.466 | 0.5286 |
| KKT | 0.01 | 0.80 | 1.71 | 2.41 | 1.828 | +1.287 | 3.115 | 13.18 | 7.43 | 20.58 | 0.702 | 0.3603 |
| KKT | 0.01 | 0.75 | 3.31 | 4.17 | 1.659 | +0.829 | 2.488 | 13.29 | 9.96 | 23.25 | 0.532 | 0.4284 |
| KKT | 0.01 | 0.70 | 5.76 | 6.79 | 1.516 | +0.578 | 2.094 | 12.88 | 11.69 | 24.57 | 0.402 | 0.4758 |
| KKT | 0.01 | 0.65 | 9.36 | 10.55 | 1.388 | +0.426 | 1.814 | 12.39 | 13.11 | 25.47 | 0.309 | 0.5143 |
| KKT | 0.01 | 0.55 | 21.62 | 23.25 | 1.153 | +0.243 | 1.396 | 11.72 | 16.49 | 28.17 | 0.197 | 0.5851 |
| Coulomb | 0.05 | 0.55 | 2.23 | 3.00 | 0.961 | −0.132 | 0.828 | 1.71 | 1.32 | 3.03 | 0.633 | 0.4361 |
| Coulomb | 0.01 | 0.75 | 1.80 | 2.51 | 1.401 | −0.180 | 1.221 | 6.88 | 3.52 | 10.38 | 0.689 | 0.3382 |
| Coulomb | 0.01 | 0.70 | 2.61 | 3.42 | 1.290 | −0.092 | 1.198 | 6.02 | 3.46 | 9.48 | 0.592 | 0.3649 |
| Coulomb | 0.01 | 0.65 | 3.64 | 4.53 | 1.184 | −0.038 | 1.146 | 5.26 | 3.39 | 8.65 | 0.508 | 0.3917 |
| Coulomb | 0.01 | 0.55 | 6.53 | 7.60 | 0.981 | +0.025 | 1.006 | 4.03 | 3.30 | 7.32 | 0.376 | 0.4503 |

![Excess heat capacity and susceptibility maxima on cooling, with time profiles for three temperatures at fixed frustration](data/mosaic_profiles.png)

**Figure 1.** At $K=0.01$, the top panels connect the finite examples above in order of cooling. The bottom panels show the full $\chi_4(t)$ from Section 2.2 at three common temperatures. Markers locate maxima of the sum. The two lower panels have different lag and susceptibility scales. Cooling from $0.75$ to $0.55$ lowers $c_{\rm exc}$ in both examples. For KKT, the log lag of the summed peak moves from $4.20$ to $22.99$ and its height grows from $23.25$ to $28.17$. For Coulomb strain, the log lag moves from $2.51$ to $7.63$ while the height falls from $10.38$ to $7.32$. The exponent check uses the much smaller $K$ values in the large-barrier table.

**Fixed-temperature ratio check.** At $\epsilon=10^{-3}$, decreasing $K$ in the KKT model from $1.001\times10^{-10}$ through $1.001\times10^{-12},1.001\times10^{-14}$ to $1.001\times10^{-16}$ gives ratios of the separate thermal and cooperative maxima of $0.96177,1.01233,1.01344,1.01353$. The fractions $\mathcal R$ at the summed peak are $0.49039,0.50307,0.50334,0.50336$ (`KKT_ratio`). The limiting magnitude depends on the model inputs.

**RFOT comparison, single size only.** With $T_K=1$, $\xi=(T-1)^{-1}$, $X=\xi^2/T$ and $c_{\rm tot}=2.5$, take a single exponential with $P=e^{-t/\tau_\alpha}$. The two separate peaks are $\xi^3/4$ and $(T\,\partial_T X/e)^2/c_{\rm tot}$. At the maximum of their pointwise sum, $\mathcal R=0.7253,0.9095,0.9772,0.9927,0.9968$ for $T=1.80,1.50,1.30,1.20,1.15$. The `rfot` rows retain the separate-maxima fraction as `R_sep` for comparison. The single-size powers do not constitute a comparison of two size-averaged mosaics.

---

## 3. Level 2. Coulomb-frustrated spherical model and a Hartree comparison

### 3.1 Avoided-criticality scaling

This calculation concerns a spin overlap. Its long-time plateau need not vanish as the persistence in Section 2 does. On a 3D cubic lattice of volume $V=L^3$ with $N$ components, suppress the zero mode and impose the spherical constraint $(NV)^{-1}\sum_i |\mathbf S_i|^2=1$. In the large-$N$ saddle with $J=1$ in the numerics, let

$$
H=\frac12\sum_{\mathbf k\ne0}\epsilon_{\mathbf k}|\hat{\mathbf S}_{\mathbf k}|^2-3JNV,\quad
\epsilon_{\mathbf k}=J\hat k^2+\frac{4\pi Q}{\hat k^2},\quad
\hat k^2=2\sum_{\mu=1}^3(1-\cos k_\mu).
$$

Define the gap $\Delta=\mu+\epsilon_{\min}>0$, $G_{\mathbf k}=1/(\Delta+\epsilon_{\mathbf k}-\epsilon_{\min})$ and $I_n=V^{-1}\sum_{\mathbf k\ne0}G_{\mathbf k}^n$. From $I_1=1/T$ we have $\mu'=1/(T^2 I_2)$, giving per site and component
$$
e=\tfrac12[(1-1/V)T-\mu]-3J,\qquad
c_v=\tfrac12[1-1/V-1/(T^2 I_2)].
$$

For small positive $Q$ the minimum is on a shell of radius $k_0=(4\pi Q/J)^{1/4}$ in the continuum approximation. Put $d=\Delta/(Jk_0^2)$ and subtract the unfrustrated critical integral $W(0)=1/T_c^0$ in the same regularization. The leading small-$k_0$ result at fixed $d$ is
$$
I_1-W(0)=\frac{k_0}{J}F(d)+o(k_0),\qquad
F(d)=\frac{1}{2\pi^2}\int_0^\infty
\left[\frac{y^4}{y^4+(d-2)y^2+1}-1\right]dy
=\frac{1-d}{4\pi\sqrt d}.
$$
The integrals of $1$ and $y^2$ divided by the quartic are equal by inversion, each $\pi/(2\sqrt d)$. Using $F'(d)=-(d+1)/(8\pi d^{3/2})$ gives $I_2\sim-F'(d)/(J^2 k_0)$. The shell divergence of $I_1$ as $d\downarrow0$ avoids a finite-temperature critical point in this thermodynamic-limit spherical model.

At $x=(4\pi J/k_0)(1/T-1/T_c^0)$ the limiting solution of $(1-d)/\sqrt d=x$ is $d(x)=[(\sqrt{x^2+4}-x)/2]^2$. With Model A decay $e^{-\Gamma t/G_{\mathbf k}}$, $\tau=(\Gamma\Delta)^{-1}$, and $\chi_4^{\rm G}(\infty)=T^2 I_2$,
$$
\frac{1/2-c_v}{Q^{1/4}}\to
\frac{4\pi J^2(4\pi/J)^{1/4}}{(T_c^0)^2}\frac{d^{3/2}}{d+1},\qquad
Q^{1/4}\chi_4^{\rm G}(\infty)\to
\frac{(T_c^0)^2}{8\pi J^2(4\pi/J)^{1/4}}\frac{d+1}{d^{3/2}},\qquad
Q^{1/2}\tau\to\frac{1}{\Gamma J(4\pi/J)^{1/2}d}.
$$

At $Q=0$ above $T_c^0$, $I_2\propto\Delta^{-1/2}\propto\tau^{1/2}$. In the thin-shell regime $\Delta\ll Jk_0^2$, $I_2\propto Q^{1/2}\tau^{3/2}$. The continuum secants in `level2_spherical.py` are $0.5025$ above $T_c^0$ using $Q=10^{-16}$ as a proxy for zero, and $1.4994$ in the shell at $Q=10^{-8}$. The fixed-$T=4.0$ check across $Q=10^{-7},10^{-8}$ gives $1.4997$ for $\chi_4^{\rm G}(\infty)/\sqrt Q$ against $\tau$.

The continuum computation uses $\Lambda=\pi$, hence $T_c^0=2\pi$ for $J=1$, distinct from the cubic lattice integral. For $x=2$, $Q=10^{-6}$ the clustered log-momentum rule at $2001,5001,10001,20001,40001$ points gives $\chi_4^{\rm G}(\infty)=374.305,391.604,394.230,394.892,395.058$ and $c_v=0.498664,0.498723,0.498732,0.498734,0.498734$. At $Q=10^{-8}$ and 20001 points the three scaled values differ from the limiting functions by up to $3.63\%$ at the five sampled $x$ from $-2$ to $2$. At $x=0$ the scaled values are $(0.29989,1.66730,0.28295)$ against the limits $(0.29966,1.66858,0.28209)$. These differences include both finite-$Q$ and quadrature effects.

To separate them, set $h=k_0/\Lambda$ and $D_u=1+(d-2)u^2+u^4$. Subtract the tail above the cutoff from the infinite-range result with $u=1/y$. At $J=1$ the same finite-cutoff integrals can then be computed from smooth, short integrals,
$$
I_1=\frac{\Lambda}{2\pi^2}+k_0\left[F(d)+\frac{1}{2\pi^2}\int_0^h\frac{d-2+u^2}{D_u}\,du\right],
\qquad
I_2=\frac{1}{k_0}\left[-F'(d)-\frac{1}{2\pi^2}\int_0^h\frac{du}{D_u^2}\right].
$$
Solving the constraint again this way gives $\chi_4^{\rm G}(\infty)=395.114$ at $x=2$, $Q=10^{-6}$. For $Q=10^{-8}$ and the five points $|x|\le2$, the maximum relative difference of the three scaled quantities on the 20001-point grid from this calculation is $0.453\%$. The maximum finite-cutoff deviation from their limiting values is $3.16\%$. At the additional point $x=4$ these figures rise to $0.952\%$ and $7.17\%$, respectively. The `cutoff_*` entries in `data/level2_data.json` use the analytic $F$ for this comparison. The grid and secant measurements integrate the original dispersion directly.

### 3.2 Two-time Gaussian fluctuations and the energy bound

For the two endpoints of a stationary Gaussian mode process, write $Q(t)=(NV)^{-1}\sum_i\mathbf S_i(0)\cdot\mathbf S_i(t)$ for the overlap, $n_t=(NV)^{-1}\sum_i|\mathbf S_i(t)|^2$ for the squared norm, and
$$
a_k=e^{-\Gamma t/G_k},\quad C(t)=\frac{T}{V}\sum_k G_k a_k,\quad
A=\frac1V\sum_k G_k^2 a_k,\qquad B=\frac1V\sum_k G_k^2 a_k^2 .
$$
The sums here exclude the zero mode. Gaussian contraction gives $NV\operatorname{Var}(Q)=T^2(I_2+B)$, $NV\operatorname{Cov}(Q,n_0)=NV\operatorname{Cov}(Q,n_t)=2T^2A$, and norm covariance matrix $2T^2\left(\begin{smallmatrix}I_2&B\\B&I_2\end{smallmatrix}\right)$ in the same normalization. This gives three distinct overlap variances, each multiplied by $NV$.

- Unconstrained Gaussian modes give $\chi_4^{\rm unc}=T^2(I_2+B)$.
- Linearizing $Q/\sqrt{n_0 n_t}$ at the mean norms gives $\chi_4^{\rm rad}=T^2[(1+C^2)(I_2+B)-4CA]$.
- Conditioning the joint fluctuations on $n_0=n_t=1$ subtracts the regression on both norms, giving $\chi_4^{\rm cond}=T^2\left[I_2+B-4A^2/(I_2+B)\right]$.

The last two expressions are leading large-$N$ results for these two-time constructions. Endpoint conditioning does not impose a spherical constraint along an entire Langevin trajectory.

For the same conditioning, use the initial energy density $e_0$ shifted by a multiple of $n_0$ so that the mode coefficient is $G_k^{-1}$. Its covariances with $(Q,n_0,n_t)$, multiplied by $NV$, are $T(C(t),1,C(2t))$. Projecting out the same two norm fluctuations gives
$$
\chi_T^{\rm stat}(t)
=\frac{NV}{T^2}\operatorname{Cov}(e_0,Q\mid n_0,n_t)
=\frac1T\left[C(t)-\frac{A(1+C(2t))}{I_2+B}\right].
$$
Conditioning on $n_0$ alone gives $NV\operatorname{Var}(e_0\mid n_0)=T^2c_v$. Also fixing $n_t$ can only decrease this variance in the Gaussian projection. Cauchy–Schwarz therefore gives $\chi_4^{\rm cond}\ge {\rm BB}=T^2(\chi_T^{\rm stat})^2/c_v$. When the transition kernel depends on temperature, this static response can differ from the full $\partial_T C$.

For $\Gamma=1$, $s=t/\tau$ means $a_k=\exp[-s/(\Delta G_k)]$. The slowest mode equals $e^{-s}$, so the positive mixture $C(t)$ reaches $1/e$ by $\tau$. The script checks both properties. The table compares 80,000 independent Gaussian endpoint pairs per lag ($L=4,Q=0.05,T=3,N=16$, seed 7) with theory in parentheses. OLS denotes residuals after linear regression on both norms. The last column uses a finite slice $\lvert n_i-1\rvert<0.008$ at both ends, with the number retained in brackets.

| $s$ | $\chi_4^{\rm unc}$ | $\chi_4^{\rm rad}$ | $\chi_4^{\rm cond}$ OLS | $\chi_T^{\rm stat}$ OLS | $\chi_4$ slice |
|---:|---:|---:|---:|---:|---:|
| 0.0 | 4.0612 (4.0497) | 0 (0) | 0 (0) | 0 (0) | 0.0214 [7930] |
| 0.3 | 2.8791 (2.8973) | 1.2929 (1.3041) | 0.7140 (0.7168) | −0.04126 (−0.04114) | 0.7323 [919] |
| 1.0 | 2.2337 (2.2296) | 1.9424 (1.9443) | 1.6612 (1.6548) | −0.03992 (−0.03981) | 1.7535 [853] |
| 3.0 | 2.0408 (2.0286) | 2.0267 (2.0236) | 2.0292 (2.0174) | −0.00566 (−0.00613) | 2.0117 [766] |

The slice has both sampling scatter and finite thickness, visible even at zero lag where $Q=n_0$. On the $L=32,Q=0.02$ grid of `data/level2_data.json`, the bound holds to roundoff. The ratio $\max_t{\rm BB}(t)/\chi_4^{\rm G}(\infty)$ on the sampled lags falls from $0.0607$ at $T=3.8$ to $0.0173$ at $2.4$. At the latter temperature $\tau_\alpha=1.2912$ and $\tau=16.9221$. This ratio normalizes by a static plateau and has a different meaning from the mosaic fraction $\mathcal R$.

### 3.3 A scalar Hartree benchmark

For the [Brazovskii](https://www.jetp.ras.ru/cgi-bin/dn/e_041_01_0085.pdf) near-shell approximation with scalar interaction $u\phi^4/4$ and dispersion $2k_0^2+4(k-k_0)^2$, use $I_1\simeq k_0^2/(4\pi\sqrt\Delta)$, $I_2\simeq k_0^2/(8\pi\Delta^{3/2})$, $\alpha=3uTk_0^2/(4\pi)$ and $x_0=(r_0+2k_0^2)/\alpha^{2/3}$. For the disordered state and a single lamellar mode $2a\cos(k_0 z)$ let $x_d=\Delta_d/\alpha^{2/3}$ and $x_1=\Delta_1/\alpha^{2/3}=3ua^2/\alpha^{2/3}$. The reduced coexistence equations used here are
$$
x_d-x_d^{-1/2}=x_0=-x_1-x_1^{-1/2},\qquad
f_d=2\sqrt{x_d}-\frac1{2x_d}= -x_1^2-\frac1{2x_1}=f_1 .
$$

To see the reduction, put $r=\sqrt{x_d/x_1}\in(0,1)$. The first equality gives $x_1^{3/2}=(1-r)/(r(1+r^2))$. The second then gives $(1-r)^2(r^4-2r^3-2r+1)=0$. Thus $r+1/r=1+\sqrt3$ and $x_1^{3/2}-x_d^{3/2}=1$. For $u_d=x_d^{3/2}$ we obtain $u_d(1+u_d)=1/(5+3\sqrt3)$, or
$$
2u_d^4+4u_d^3+12u_d^2+10u_d-1=0 .
$$
The polynomial increases for $u_d>0$. The positive solution gives $u_d=0.0899798398$, $x_d=0.2007998930$, $x_1=1.0591211569$ and $x_{0,c}=-2.0308099150$. In these reduced variables the difference $(-f_1'')-(-f_d'')=(4x_1^{3/2}-1)/(2x_1^{3/2}-1)-1/(1+2u_d)=2$.

For the leading singular contribution, keeping smooth prefactors fixed in the temperature derivatives and using the free-energy scale $\alpha^{4/3}/(6u)$, this gives the disordered-side estimates and regular branch difference
$$
\chi_4^{\rm G}(T_{DO}^+)=\frac{T_{DO}}{6u u_d},\qquad
c_v(T_{DO}^+)=\frac{T_{DO}(r_0')^2}{6u(1+2u_d)},\qquad
\Delta c_v=\frac{T_{DO}(r_0')^2}{3u}.
$$
Here $T_{DO}$ is the ordering temperature within this approximation. A latent-heat contribution at coexistence is separate. At the bare parameter choices $u=T/3$ and $r_0'=1$, the values are $5.5568$ and $0.4237$ for the plateau and disordered heat capacity, with ratio $13.1136$. The cancellation of explicit $k_0$ factors holds within the assumed shell approximation.

---

## 4. Level 3. Finite 3D lattice simulations

### 4.1 Models, sampling and observables

The supplied data comprise 151 runs with 4,436 lag points. `data/mc_summary.json` contains run summaries and `data/curves/` contains nine full lag curves (260 lag points). We distinguish calculations from the summaries from direct checks of the saved curves.

- `coulomb_mc.cpp` uses periodic cubic lattices ($N=L^3$, $J=1$, use $L\ge3$) with Ising spins $S_i=\pm1$ or five-state clock spins $\mathbf S_i=(\cos(2\pi s_i/5),\sin(2\pi s_i/5))$. Coulomb interactions use the inverse lattice Laplacian (`lap`, $4\pi/\hat k^2$) or a periodic Ewald sum (`ewald`, $\alpha=5.6/L$, reciprocal radius 7, real-image indices $-2$ through 2, zero mode omitted). The program updates local fields after accepted moves, checks the initial energy change against recomputation, and periodically recomputes the fields. Related spin models are discussed by [Grousson, Tarjus and Viot (2001)](https://arxiv.org/abs/cond-mat/0104364) and [Grousson, Tarjus and Viot (2002)](https://arxiv.org/abs/cond-mat/0111305).
- The frustrated runs exchange random distinct-state pairs (`swap`). Equal populations maintain zero magnetization without requiring local diffusion. At $Q=0$ the Ising runs include both swaps and unconstrained single-spin updates (`single`). Time is measured in sweeps of $N/2$ pair attempts or $N$ single-spin attempts.
- `potts3d.cpp` uses single-spin Metropolis updates with $H=-\sum_{\langle ij\rangle}\delta_{s_i,s_j}$, $s_i=0,1,2$. Its weakly first-order transition is near $T=1.816$ ([finite-size estimate](https://arxiv.org/abs/hep-lat/9612008)). The runs start disordered, with the lowest sampled $T=1.825$ above this transition. This is a control for unfrustrated ordering.

The heat capacity is the energy variance divided by $NT^2$. For $A=Q,P$, $\chi_4^{(A)}=N\operatorname{Var}(A)$. Here $Q(t)=N^{-1}\sum_i\mathbf S_i(0)\cdot\mathbf S_i(t)$ is the overlap, using $(3\delta_{s_i(0),s_i(t)}-1)/2$ per site in the Potts case. The persistence $P(t)$ is the fraction of sites that never changed state in $(0,t]$. The overlap can have a nonzero long-time variance after the configurations decorrelate. For translation-invariant, symmetry-restored spins with zero mean, independent endpoints give
$$
\chi_{4,\infty}^{(Q)}=\kappa_q\sum_{\mathbf r}G_2(\mathbf r)^2
=\frac{\kappa_q}{N}\sum_{\mathbf k} S(\mathbf k)^2,\qquad
\kappa_2=1,\quad\kappa_5=1/2 .
$$
This follows by factorizing the two times and using component symmetry, without requiring Gaussian spins. Here $G_2$ is the same-time spin correlator, and $S$ is its Fourier transform. The measured maximum over lags can fluctuate above or below the static estimate.

The stored `Sk_max` and `chi4Q_inf` use **nonzero modes**. For swaps the omitted mode vanishes. In `single` it matters. At $L=16,T=4.55$, the saved $S(0)=207.63$ raises the static estimate from $2.51$ to $13.03$ upon adding $S(0)^2/N$. The nonzero-mode slope for that series is reported separately from full plateau estimates.

The static energy covariance gives
$$
\chi_T^{\rm stat,A}(t)=T^{-2}\operatorname{Cov}(E(0),A(t)),\qquad
{\rm BB}_A=T^2(\chi_T^{\rm stat,A})^2/c_v,\qquad
\mathcal R_A={\rm BB}_A(t_{\rm pk}^A)/\chi_4^{(A)}(t_{\rm pk}^A).
$$
The largest stored values of $\mathrm{BB}_A-\chi_4^{(A)}$ over the summaries are $0.000000$ for persistence and $-0.236632$ for overlap. In the nine saved curves, reconstructing all 520 bounds from $\chi_T^{\rm stat,A}$ and $c_v$ reproduces them to within $1.7\times10^{-6}$ absolute, consistent with rounding. These are consistency checks. They do not validate equilibration.

The programs estimate $c_v$, dynamic variances and energy covariances within each sequential block and average over blocks. The static plateau uses the square of the structure factor averaged over the entire production run, so sampling noise in $S$ can bias the estimate upward. The reported standard errors (SE) use four to eight block estimates and can understate the uncertainty when relaxation is slow.

### 4.2 Size dependence

For each run, $k_{\rm pk}$ refers to the maximum of the sampled nonzero-mode structure factor. $\tau_k$ is the exponential fit time of the tracked shell near the dispersion minimum. $\beta_k$ is from a separate stretched fit. The tracked shell (`Ck[1]` in the saved curves) is selected from the discrete inverse-Laplacian dispersion and need not coincide exactly with the measured maximum. The Potts rows give the uniform susceptibility $\chi_0=N\langle m^2\rangle$.

| System & $(Q, T)$ | $L$ | $k_{\rm pk}$ | $c_v$ (SE) | $S_{\max}$ | $\tau_k$ ($\beta_k$) | $\chi_{4,\infty}^{(Q)}$ (SE) | $\chi_4^{(Q),\rm pk}$ | $\chi_4^{(P),\rm pk}$ ($\mathcal{R}_P$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ising $Q=0.02, T=3.60$ | 12 | 0.740 | 0.4823 (0.0120) | 16.4 | 31.9 (0.96) | 3.63 (0.06) | 3.86 | 1.27 (0.463) |
| Ising $Q=0.02, T=3.60$ | 16 | 0.680 | 0.4565 (0.0123) | 17.7 | 33.4 (0.94) | 3.51 (0.03) | 3.65 | 1.22 (0.460) |
| Ising $Q=0.02, T=3.60$ | 20 | 0.702 | 0.4628 (0.0118) | 19.1 | 32.2 (1.00) | 3.63 (0.04) | 3.81 | 1.24 (0.462) |
| Ising $Q=0.02, T=3.15$ | 12 | 0.740 | 0.6220 (0.0190) | 33.1 | 94.6 (1.01) | 8.43 (0.19) | 8.77 | 1.52 (0.461) |
| Ising $Q=0.02, T=3.15$ | 16 | 0.680 | 0.6612 (0.0234) | 45.3 | 137.8 (0.98) | 8.59 (0.21) | 8.49 | 1.66 (0.486) |
| Ising $Q=0.02, T=3.15$ | 20 | 0.702 | 0.6903 (0.0366) | 44.4 | 111.8 (1.12) | 9.00 (0.20) | 9.06 | 1.76 (0.511) |
| Ising $Q=0.02, T=3.00$ | 8 | 0.785 | 0.7509 (0.0205) | 40.8 | 134.1 (0.88) | 12.65 (0.51) | 13.89 | 1.84 (0.507) |
| Ising $Q=0.02, T=3.00$ | 12 | 0.740 | 0.6529 (0.0196) | 44.2 | 147.3 (0.98) | 11.77 (0.42) | 12.41 | 1.60 (0.442) |
| Ising $Q=0.02, T=3.00$ | 16 | 0.680 | 0.7159 (0.0385) | 72.5 | 246.7 (0.90) | 13.76 (0.51) | 13.36 | 1.76 (0.478) |
| Ising $Q=0.02, T=3.00$ | 20 | 0.702 | 0.7000 (0.0303) | 57.7 | 172.1 (1.03) | 12.69 (0.17) | 11.70 | 1.68 (0.468) |
| Ising $Q=0.02, T=2.88$ | 12 | 0.740 | 0.6474 (0.0211) | 49.7 | 219.4 (0.99) | 14.99 (0.28) | 14.23 | 1.60 (0.452) |
| Ising $Q=0.02, T=2.88$ | 16 | 0.680 | 0.6867 (0.0300) | 90.8 | 434.1 (0.97) | 19.92 (1.23) | 15.71 | 1.68 (0.468) |
| Ising $Q=0.10, T=2.15$ | 12 | 1.047 | 0.4606 (0.0106) | 20.3 | 83.8 (1.02) | 5.51 (0.05) | 5.51 | 1.24 (0.358) |
| Ising $Q=0.10, T=2.15$ | 16 | 1.178 | 0.4639 (0.0190) | 17.1 | 71.1 (0.99) | 5.25 (0.03) | 5.38 | 1.26 (0.361) |
| Ising $Q=0.10, T=2.15$ | 20 | 1.042 | 0.4793 (0.0248) | 21.4 | 66.8 (0.93) | 5.59 (0.02) | 5.77 | 1.31 (0.391) |
| Clock5 $Q=0.025, T=1.70$ | 10 | 0.628 | 0.8449 (0.0302) | 11.7 | 52.5 (0.97) | 1.71 (0.01) | 1.87 | 0.67 (0.423) |
| Clock5 $Q=0.025, T=1.70$ | 15 | 0.726 | 0.8691 (0.0144) | 16.6 | 71.6 (0.94) | 1.70 (0.02) | 1.87 | 0.66 (0.442) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 12 | 0.524 | 0.4177 (0.0094) | 19.2 | 24.0 (0.98) | 2.82 (0.05) | 3.02 | 1.20 (0.498) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 16 | 0.393 | 0.4857 (0.0061) | 29.9 | 38.9 (1.01) | 3.30 (0.04) | 3.65 | 1.38 (0.554) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 20 | 0.314 | 0.5562 (0.0086) | 44.4 | 58.3 (0.94) | 3.87 (0.02) | 4.10 | 1.56 (0.595) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 24 | 0.262 | 0.6130 (0.0146) | 61.2 | 83.3 (1.02) | 4.29 (0.10) | 4.56 | 1.68 (0.624) |
| Potts3D $T=1.840$ | 12 | 0 | 3.455 (0.317) | $\chi_0\!=\!87.3$ | — | — | 6.56 ($\mathcal{R}_Q\!=\!0.650$) | 3.08 (0.864) |
| Potts3D $T=1.840$ | 16 | 0 | 2.394 (0.500) | $\chi_0\!=\!83.9$ | — | — | 4.55 ($\mathcal{R}_Q\!=\!0.542$) | 2.11 (0.814) |
| Potts3D $T=1.840$ | 20 | 0 | 1.380 (0.090) | $\chi_0\!=\!64.4$ | — | — | 2.44 ($\mathcal{R}_Q\!=\!0.379$) | 1.18 (0.689) |
| Potts3D $T=1.840$ | 24 | 0 | 1.161 (0.041) | $\chi_0\!=\!47.1$ | — | — | 1.98 ($\mathcal{R}_Q\!=\!0.333$) | 0.98 (0.666) |
| Potts3D $T=1.825$ | 24 | 0 | 2.277 (0.239) | $\chi_0\!=\!134.1$ | — | — | 4.11 ($\mathcal{R}_Q\!=\!0.474$) | 1.97 (0.801) |
| Potts3D $T=1.825$ | 32 | 0 | 1.594 (0.037) | $\chi_0\!=\!107.9$ | — | — | 2.76 ($\mathcal{R}_Q\!=\!0.365$) | 1.36 (0.719) |

The $L=12,16,20$ results for $Q=0.02$ at $T=3.60$ have similar plateaus, but even at $T=3.00$ the mode fit times vary from about $147$ to $247$ sweeps. At $2.88$ the plateau grows from $14.99$ at $L=12$ to $19.92$ at $L=16$. Discrete shell sampling can matter. For $Q=0.02$, the continuum radius $0.708$ lies between the observed $0.680$ and $0.740$. The data do not establish thermodynamic-limit convergence.

An ordering diagnostic is the largest squared time-averaged Fourier amplitude (`Mord2_max`) relative to $S_{\max}$. Among frustrated Ising runs it exceeds $0.04$ in seven cases, including $0.131$ for $Q=0.005,L=12,T=3.50$ and $0.085$ for $Q=0.02,L=16,T=2.88$. At the former point $S_{\max}/N=0.072$. For $Q=0.02,L=8,T=3.00$ this fraction reaches $0.080$. `analyze_all.py` lists both diagnostics. Slow decorrelation and incipient ordering are hard to separate in short runs.

### 4.3 Interaction discretization

For $L=12,Q=0.02,T=3.15$ the inverse-Laplacian and Ewald runs give $c_v=0.622(0.019)$ and $0.640(0.022)$, plateau estimates $8.43$ and $8.45$, and $\tau_k=94.6$ and $98.0$. At $T=2.88$ the plateaus are $14.99$ and $14.67$. At $Q=0.10,T=2.15$ the difference is larger. The two kernels give $c_v=0.461(0.011)$ and $0.528(0.017)$, plateau estimates $5.51$ and $7.16$, and $\tau_k=83.8$ and $186.3$. The kernels should therefore be distinguished at finite $Q$.

### 4.4 Structural and dynamic comparisons

**Peak-mode fits.** We use $e^{-t/\tau_k}$ and $e^{-(t/\tau)^{\beta_k}}$ as descriptions of the normalized shell correlation. Across the frustrated `lap` series listed in `analyze_all.py` the series means of $\beta_k$ range from $0.964$ to $1.050$ for Ising and $0.974$ to $1.018$ for clock spins. Individual frustrated fits across both kernels span $0.882$–$1.130$ and $0.942$–$1.071$, respectively. The root mean square errors of the exponential fits, averaged per series, are $0.0062$–$0.0161$ and $0.0041$–$0.0086$. By comparison the lowest stored real-space stretching exponents per series range from $0.22$ to $0.49$ and from $0.33$ to $0.52$. This is consistent with a superposition of different mode times as in [Geissler and Reichman (2004)](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.69.021501). The fits do not establish exactly exponential relaxation or rule out other contributions.

**Overlap versus structure.** The fitted slopes below are unweighted least-squares slopes of $\ln\chi_{4,\infty}^{(Q)}$ against $\ln S_{\max}$ across temperature at fixed $L,Q$, using `lap`, $S_{\max}>4$ and a finite fitted $\tau_k$. Errors are regression SEs conditional on the sampled abscissae. They omit finite-size and sampling systematics.

- Unfrustrated Ising swaps give $0.526\pm0.034$ at $L=16$ and $0.522\pm0.034$ at $L=20$. For `single` at $L=16$ the slope of the **nonzero-mode part** is $0.458\pm0.018$.
- Frustrated Ising at $L=12$ gives $1.002\pm0.080$, $0.995\pm0.054$, $0.887\pm0.049$, $0.877\pm0.027$ and $0.918\pm0.024$ for $Q=0.005,0.02,0.05,0.10,0.20$. At $Q=0.02$, $L=16,20$ give $0.946\pm0.041$ and $1.118\pm0.045$. The latter fit has only three temperatures. Slopes for $\tau_k$ times the acceptance rate against $S_{\max}$ in these series span $1.00$–$1.18$.
- Clock spins at $L=10$ give $0.598\pm0.072$ at $Q=0$, $0.856\pm0.094$ at $0.00625$, $0.918\pm0.052$ at $0.025$ and $0.668\pm0.029$ at $0.10$.

The frustrated Ising slopes are generally larger than those for the swap control. These finite-range slopes are distinct from the shell power of $I_2$ versus $\tau$ in Section 3.1. In real space the first axis zero of $G_2$, by linear interpolation, is near $4.4$ for $Q=0.02,L=20,T=3.00$ and $2.9$ for $Q=0.10,L=20,T=2.15$, close to $\pi/k_{\rm pk}=4.47$ and $3.02$. The unfrustrated $L=20,T=4.55$ swap control has positive $G_2$ at distances 0 through 8 and a small negative tail at 9 and 10, consistent with the magnetization constraint.

**Time dependence.** The largest recorded $\chi_4^{(Q)}(t)-\chi_{4,\infty}^{(Q)}$ for $\langle Q(t)\rangle\ge0.03$ is $0.0466$ in the frustrated `lap` Ising series at $L=12$. It reaches $0.1791$ at $L=20,Q=0.10,T=2.15$ and $0.1625$ in the Ewald run at $L=12$ at the same $Q,T$. These summary maxima do not determine a significance level for a dynamical excess. In three saved examples, the largest absolute differences between $G_4^{(Q)}(d,t_{\rm pk}^Q)$ and $\kappa_q G_2(d)^2$ for axis distances $d=0$ through 4 are $0.0035$ and $0.0032$ for Ising at $Q=0.02,T=3.00,L=12,20$, and $0.0012$ for clock spins at $Q=0.025,T=1.70,L=15$. These are late-lag checks. They leave the spatially resolved excess at intermediate times undetermined.

**Heat capacity and ordering.** For Ising at $Q=0.10,L=20,T=2.15$, $c_v=0.479(0.025)$ and the plateau $5.59(0.02)$ give a ratio of $11.66$, compared with $13.11$ for the bare Hartree estimate. At $Q=0.02,L=20,T=3.00$ the plateau is $12.69$ with $c_v=0.70$. The overlap peak occurs at lag $888$ with $\mathcal R_Q=0.00019$, whereas persistence peaks at lag $9$ with $\mathcal R_P=0.468$.

In the Potts control at **fixed $L=24$**, cooling from $T=2.40$ to $1.825$ raises $c_v$ from $0.196$ to $2.277$, $\chi_0$ from $4.32$ to $134.09$, and the persistence peak from $0.246$ to $1.975$. The fractions at $1.825$ are $\mathcal R_P=0.801$ and $\mathcal R_Q=0.474$. The $L=32$ run at that temperature has lower $c_v=1.594$, $\chi_0=107.94$ and fractions $0.719$ and $0.365$. The size dependence and the fact that persistence and overlap peak at different times limit how far the thermal fractions alone can discriminate between mechanisms.

---

## 5. Scope and open questions

A test of this particular mosaic would measure $F(t)$, its temperature response at **fixed lag**, the heat capacity in the same ensemble and a four-point function of the same local observable. The two strain laws give different signs for the bulk frustration correction and different peak trends in the scaling window. A comparison would have to locate that window independently, constrain the background heat capacity and keep frustration fixed during a temperature scan. The large-barrier result uses the unshifted distribution, independent switching and the additive thermal model. It omits inter-domain elasticity and any low-temperature saturation of the barriers.

For ordinary 3D liquids, a simultaneous measurement of local icosahedral and crystal-compatible order would be needed to connect such a test to a microscopic mechanism. The spin models show how static correlations can affect the overlap variance. The finite-lattice results do not establish the activated mosaic or distinguish these two liquid structures. The calculations omit pressure and density coupling and do not predict experimental $c_p(T)$. Curved-space liquids such as those of [Sausset and Tarjus](https://arxiv.org/abs/0909.0201) and [Turci, Tarjus and Royall](https://arxiv.org/abs/1609.03044) provide useful context for changing frustration.

In the lattice data $G_4^{(Q)}(r,t)$ was saved at the observed peak lag only. Its connected part throughout relaxation, the sensitivity to run length near ordering and larger sizes at $Q=0.005$ remain open. The near-exponential mode fits are evidence about these spin models only.

---

## 6. Reproduction

Run the commands from the directory containing this file. The Python calculations use NumPy and SciPy. The full script also needs Bash and a C++17 compiler (`g++`). The level-1 checks alone need no compilation.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 level1_fld_mosaic.py
python3 verify_level1.py
```

- `level1_fld_mosaic.py` writes `data/level1_data.json`. To evaluate a time curve, construct `m = Mosaic(T, K, mode="KKT")` or use `mode="Coulomb"`. For a specified log lag `l` call `m.at(l - m.center)`. The keys `F`, `chiT`, `coop`, `therm` and `nvt` give the correlator, its derivative, the two susceptibility components and their sum.
- `verify_level1.py` uses a separate integration variable, heat-capacity calculation and optimizer. It also checks the slope arithmetic, widths and large-barrier amplitudes and fits a separate five-temperature scan at fixed frustration.
- `python3 verify_grid.py` optionally reoptimizes the finite examples by direct integration in $x$ and repeats the resolution check over all 60 records.
- `python3 plot_level1.py` regenerates Figure 1 from the same data and quadrature. This optional step also needs Matplotlib.
- `bash run_all.sh --smoke` compiles the two lattice programs, runs both commands above, regenerates `data/level2_data.json` with `level2_spherical.py`, runs `python3 analyze_all.py` and executes three short simulations. Omit `--smoke` to skip the short simulations.
- `analyze_all.py` computes series slopes, block-error comparisons and bound diagnostics from `data/mc_summary.json`. Missing fits in the source summaries are represented by JSON `null`. For the nine full curves it recomputes the peak values, their fractions, the bounds from the static response and the maximum bound residuals. For the seven with tracked modes it also refits the second stored shell by unweighted least squares on points with $C_k>0.05$ and checks the excess over the nonzero-mode plateau.

The summarized runs are archival data. Only the nine full curve files contain seeds and lag arrays. The short tests do not regenerate the 151-run dataset. Run `python3 replay_curves.py` to list their commands. After compilation, pass a listed name to replay a curve and compare its output to the archive, or `--all` to run all nine in sequence. Exact agreement can depend on compiler and platform. The following two examples use the parameters in the saved headers. The production sweep count is **per block**.

```bash
./coulomb_mc 2 12 0.02 3.00 2500 3000 6 302 lap swap ising_replay.json
./potts3d 24 1.825 3000 5000 8 203 potts_replay.json
```

---

## 7. References

1. L. Berthier and G. Biroli, [Theoretical perspective on the glass transition and amorphous materials](https://arxiv.org/abs/1011.2578), Rev. Mod. Phys. **83**, 587 (2011), Sec. IV.D.2 and Eqs. (31)–(32).
2. G. Tarjus, S. A. Kivelson, Z. Nussinov and P. Viot, [The frustration-based approach of supercooled liquids and the glass transition: a review and critical assessment](https://arxiv.org/abs/cond-mat/0509127), J. Phys.: Condens. Matter **17**, R1143 (2005), Eqs. (30)–(38).
3. F. Sausset and G. Tarjus, [Growing static and dynamic length scales in a glass-forming liquid](https://arxiv.org/abs/0909.0201), Phys. Rev. Lett. **104**, 065701 (2010).
4. F. Turci, G. Tarjus and C. P. Royall, [From glass formation to icosahedral ordering by curving three-dimensional space](https://arxiv.org/abs/1609.03044), Phys. Rev. Lett. **118**, 215501 (2017).
5. M. Grousson, G. Tarjus and P. Viot, [A Monte Carlo study of the three-dimensional Coulomb frustrated Ising ferromagnet](https://arxiv.org/abs/cond-mat/0104364), Phys. Rev. E **64**, 036109 (2001).
6. M. Grousson, G. Tarjus and P. Viot, [Evidence for "fragile" glass-forming behavior in the relaxation of Coulomb frustrated three-dimensional systems](https://arxiv.org/abs/cond-mat/0111305), Phys. Rev. E **65**, 065103(R) (2002).
7. I. Esterlis, S. A. Kivelson and G. Tarjus, [Avoided criticality and slow relaxation in frustrated two dimensional models](https://arxiv.org/abs/1705.03971), Phys. Rev. B **96**, 144305 (2017).
8. S. A. Brazovskii, [Phase transition of an isotropic system to a nonuniform state](https://www.jetp.ras.ru/cgi-bin/dn/e_041_01_0085.pdf), Sov. Phys. JETP **41**, 85 (1975).
9. P. L. Geissler and D. R. Reichman, [Nature of slow dynamics in a minimal model of frustration-limited domains](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.69.021501), Phys. Rev. E **69**, 021501 (2004).
10. W. Janke and R. Villanova, [Three-dimensional 3-state Potts model revisited with new techniques](https://arxiv.org/abs/hep-lat/9612008).
