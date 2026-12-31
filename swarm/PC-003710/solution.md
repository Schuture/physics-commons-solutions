# PC-003710 — Gauge-covariant complex Langevin kernels for finite-density lattice QCD

**Verdict — partial result.** The construction and transformation law address the analytic part of the problem. **Equilibration, long-time stability and correct stationary averages at $\mu a=0.30$ have not been established** for any of the four evolutions. Validation below the thermal crossover remains open.

## Executive summary

For a link $X=(x,\nu)$ we give two nonconstant holomorphic noise factors $H_X$ on $\mathrm{SL}(3,\mathbb C)^{4V}$. One is a scalar polynomial in traced loops, including an SU(3) charge-conjugation-odd term. The other also couples the adjoint components of local loops through $d^{abc}$ and $f^{abc}$. With $A_x=\mathrm{Ad}(g_x)$, both satisfy
$$H_X[U^g]=A_x H_X[U]A_x^T,\qquad K_X=H_X H_X^T,\qquad K_X[U^g]=A_x K_X[U]A_x^T.$$
The Itô divergence transforms as a color vector. Away from determinant zeros the corresponding holomorphic generator preserves gauge invariance. Its formal stationary weight does not establish convergence of the simulated process.

The tests use a coarse $4^4$ lattice with one unrooted staggered field ($N_f=4$), $\beta=4.8$ and $m_q a=0.1$, targeting a low-temperature regime. The data do not independently locate the crossover. The central numerical corrections are as follows.

* Against the **originally tabulated** reweighting estimate $1.2032\pm0.0083$, the real condensate is higher by $0.03922$ for `none` and $0.05486$ for `sc_codd, legacy` (the archived scalar run with fixed auxiliary signs). Those gaps are about **4.2 and 2.6** times the respective combined quoted errors. The unkernelled $\varepsilon=5\times10^{-4}$ control is higher by $0.06672$, about **6.0** such units. The previous claim of agreement across the four evolutions is withdrawn. These ratios check arithmetic only. Restoring the imaginary condensate on the same HMC rows changes the reference to $1.21918\pm0.01091$ and the three nominal ratios to 1.99, 1.76 and 3.86 (Sections 4.1–4.2).
* The eight main archived chains span only 2.0 or 2.4 production time units. Mean unitarity norms rise through six successive windows in every chain, with final-to-initial ratios of **9.47–24.47**. The two archived `sc_poly, legacy` plaquettes are **0.38770 and 0.41596**. Pooling does not resolve the discrepancy. All archived scalar RK2 runs (`sc_codd` and `sc_poly`) used an erroneous fixed auxiliary sign (Sections 2.4 and 4.2).
* With the scalar signs corrected, two `sc_poly` runs from distinct fields (A and B) give condensates of 1.22069 and 1.30069 over the first 2.4 units after the cut, falling to 1.16440 and 1.23022 over the next 2.4 units; full 4.8-unit means are $1.19255\pm0.01936$ (A) and $1.26546\pm0.02247$ (B) with six-block scales. Two matching corrected `sc_codd` runs from the same starting fields give full 4.8-unit means $P=0.40934\pm0.00198$, $\bar\psi\psi=1.22058\pm0.00565$ (A) and $P=0.39767\pm0.00280$, $\bar\psi\psi=1.23043\pm0.01956$ (B), with persistent plaquette separation, rapidly rising unitarity norms (up to $\mathcal N_U=0.2695$ in B), and growing late-time fermion generator residuals ($\tilde L_K\bar\psi\psi=+2.201\pm1.223$ in A and $+5.108\pm2.383$ in B). Neither corrected scalar kernel establishes a stationary regime.
* The generator tests include both kernelled and unkernelled observables. At $\mu a=0.45$ a large drift excursion substantially changes a cutoff sum even while the unitarity norm stays small. These checks can expose problems, but a few small residuals cannot select the desired Schwinger–Dyson solution.

## 1. Physical setting

### 1.1 Action and observables

Write $\mu$ for the **quark** chemical potential and $u=\mu a=\mu_B a/3$ for the dimensionless input called `mu` in the code. The direction index is $\nu$, with $\nu=0$ temporal. The lattice has $V=N_s^3N_t$ sites and periodic gauge links $U_{x,\nu}\in\mathrm{SL}(3,\mathbb C)$. All simulated extents are even. For an oriented elementary plaquette
$$U_{x,\nu\lambda}=U_{x,\nu}U_{x+\hat\nu,\lambda}U^{-1}_{x+\hat\lambda,\nu}U^{-1}_{x,\lambda},$$
the Wilson action and the staggered matrix are
$$S_g=-\frac{\beta}{6}\sum_{x,\nu<\lambda}\mathrm{Tr}(U_{x,\nu\lambda}+U^{-1}_{x,\nu\lambda}),$$
$$M_{xy}=m\delta_{xy}I_3+\frac12\sum_{\nu=0}^3
\left[\eta_{x,\nu}e^{u\delta_{\nu0}}U_{x,\nu}\delta_{y,x+\hat\nu}
-\eta_{x-\hat\nu,\nu}e^{-u\delta_{\nu0}}U^{-1}_{x-\hat\nu,\nu}\delta_{y,x-\hat\nu}\right].$$
Here $m=m_q a$, and $\eta_{x,\nu}=(-1)^{\sum_{j<\nu} x_j}$ includes an extra minus sign on temporal links crossing the time boundary. One unrooted determinant represents $N_f=4$ unimproved staggered tastes. The weight is $e^{-S_g}\det M$. We use $S=S_g-\log\det M$ locally where $\det M\ne0$. Its derivatives are single-valued there and may have poles at determinant zeros.

The oriented plaquette $P=(18V)^{-1}\sum_{x,\nu<\lambda}\mathrm{Tr}\,U_{x,\nu\lambda}$ has an inverse-orientation partner obtained by inverting each plaquette. The Polyakov observable $\mathcal P$ is the spatial average of the temporal winding trace divided by three. The condensate $\bar\psi\psi=\mathrm{Tr}(M^{-1})/V$ and number density $n_q=\mathrm{Tr}(M^{-1}\partial_u M)/V$ are denoted by `pbp` and `nq` in the data. Comparisons refer to real parts of the corresponding estimates. We use full complex observables before phase reweighting whenever both components are available.

### 1.2 Relation to the open problem

The problem record identifies the [heavy-dense kernel study of Mandl, Seiler and Sexty](https://arxiv.org/abs/2512.14153) and the [pure SU(2) real-time study of Boguslavski, Hotzy and Müller](https://arxiv.org/abs/2610.37800). Our question is whether an explicitly covariant, field-dependent factor can be used with a dynamical SU(3) determinant at low temperature and real $\mu$. The kernel construction in Section 2 and the finite-time tests in Sections 3–5 address different parts of that question. The latter do not settle the validation requirement.

## 2. Holomorphic kernels and gauge covariance

### 2.1 Conventions and derivative law

Let $t^a=\lambda_a/2$ with $\mathrm{Tr}(t^a t^b)=\delta^{ab}/2$, $[t^a,t^b]=i f^{abc}t^c$ and $\{t^a,t^b\}=\delta^{ab}I_3/3+d^{abc}t^c$. At link $X=(x,\nu)$ define $D_{Xa}F$ by differentiating $F$ at $U_X\mapsto e^{i\alpha t^a}U_X$ at $\alpha=0$. Under a fixed local $g_x\in\mathrm{SL}(3,\mathbb C)$,
$$U^g_{x,\nu}=g_x U_{x,\nu}g_{x+\hat\nu}^{-1},\qquad
A_{ab}(g_x)=2\mathrm{Tr}(t^a g_x t^b g_x^{-1}).$$
For the rest of Section 2 take $A=A(g_x)$ at the source of the link. Expanding $g_xt^b g_x^{-1}=\sum_a A_{ab}t^a$ and tracing the product of two such expansions gives
$$\tfrac12\delta^{bc}=\mathrm{Tr}(g_xt^b t^c g_x^{-1})=\tfrac12\sum_a A_{ab}A_{ac}.$$
Thus $A^TA=AA^T=I_8$. The code uses $R=A^T$. For complex $g_x$ this bilinear identity differs from unitarity. For example $g_x=\mathrm{diag}(2,1/2,1)$ multiplies $E_{12}$ by four under conjugation.

Write $G_g U=U^g$. Moving the variation of $U_X$ through $g_x$ replaces $t^a$ by $g_xt^a g_x^{-1}$. Hence
$$
D_{Xa}(F\circ G_g)(U)=\sum_c A_{ca}(D_{Xc}F)(U^g),\qquad
(D_{Xb}F)(U^g)=\sum_e A_{be}D_{Xe}(F\circ G_g)(U).
$$
The staggered matrix transforms by a site-block similarity and $S_g$ is invariant. Therefore $F_{Xa}=-D_{Xa}S$, the raw drift, transforms as $F_X(U^g)=A F_X(U)$ wherever it is defined.

### 2.2 The two families

Take the six oriented length-three staples $S_{Xj}$ returning from $x+\hat\nu$ to $x$ in the planes containing the link $X$. Define
$$W_X=\sum_{j=1}^6 U_X S_{Xj},\qquad
\widetilde W_X=\sum_{j=1}^6 S_{Xj}^{-1}U_X^{-1}.$$
The tilde denotes a sum of inverted loops. In general $\widetilde W_X\ne W_X^{-1}$. Both sums and the temporal winding matrix $T_x$ starting at $x$ transform by conjugation at $x$. Put $w=\mathrm{Tr}(W_X)/18-1$, $\tilde w=\mathrm{Tr}(\widetilde W_X)/18-1$ and $p_\pm=\mathrm{Tr}(T_x^{\pm1})/3-1$.

**Class I.** The scalar block is
$$H_X=h_X I_8,\qquad h_X=e^{i\phi_\nu}+c_1w+c_2\tilde w+
\delta_{\nu0}(c_3p_++c_4p_-).$$
The Polyakov terms occur on temporal links at any chemical potential. The diffusion block $K_X=h_X^2 I_8$ has divergence $2h_X D_{Xa}h_X$ in component $a$.

**Class II.** Let $Q_X=(W_X-\widetilde W_X)/(2i)$ and $B_X=W_X+\widetilde W_X$, with $Q_X^c=2\mathrm{Tr}(t^c Q_X)$ and similarly for $B_X^c$. Projection removes their traces. The matrix block is
$$H_X^{ab}=h_X\delta^{ab}+\sum_c\big[(\alpha_d d^{abc}+i\alpha_f f^{abc})Q_X^c
+\beta_d d^{abc}B_X^c\big].$$
Both families are block diagonal in the link index, $H_{Xa,Yb}=\delta_{XY}H_X^{ab}$. They are holomorphic on the entire complexified link manifold because each inverse is the adjugate at unit determinant. Specifying $H$ avoids taking a square root of a field-dependent diffusion tensor.

The choices used for the main $4^4$ tests have $\phi_\nu=0$.

| Name | $(c_1,c_2)$ | $(c_3,c_4)$ | $(\alpha_d,\alpha_f,\beta_d)$ |
|---|---|---|---|
| `none` | $(0,0)$ | $(0,0)$ | $(0,0,0)$ |
| `sc_codd` | $(0.25i,-0.25i)$ | $(0,0)$ | $(0,0,0)$ |
| `sc_poly` | $(0.20i,-0.20i)$ | $(0.15,0.15)$ | $(0,0,0)$ |
| `adj` | $(0.15i,-0.15i)$ | $(0,0)$ | $(-0.03,0,0.02)$ |

The screened `ferm_reg` variant involves $M^{-1}$ and is meromorphic. It is outside these two polynomial families.

At fixed $X$ the link derivatives are $D_b W=i t^bW$, $D_b\widetilde W=-i\widetilde W t^b$, and likewise for $T_x,T_x^{-1}$ on temporal links. In particular
$$D_b Q^c=\mathrm{Tr}\big[t^c(t^bW+\widetilde W t^b)\big],\qquad
D_b B^c=2i\,\mathrm{Tr}\big[t^c(t^bW-\widetilde W t^b)\big].$$
For $K_X=H_X H_X^T$, the Itô drift includes the divergence
$$
(\mathrm{div}\,K)_X^a=\sum_{b,e}\big[(D_{Xb} H_X^{ae})H_X^{be}+H_X^{ae}(D_{Xb}H_X^{be})\big].
$$
Although the factors depend on neighboring links, only the same-link derivative enters this contraction because $K$ is block diagonal.

### 2.3 Transformation law and scope of the identities

**Covariance.** The scalar traces are invariant, while $Q_X^c$ and $B_X^c$ transform as adjoint vectors. The commutator and anticommutator trace formulas defining $f$ and $d$ are invariant under simultaneous conjugation of the three generators. Thus contraction with these tensors and the identity $AA^T=I$ give
$$H_X[U^g]=A H_X[U] A^T,\qquad
K_X[U^g]=A H_X A^T A H_X^T A^T=A K_X[U] A^T.$$
There is no Hermitian conjugation in the diffusion. For the divergence, the derivative law at fixed $g$ yields
$$
\sum_b (D_{Xb}K_X^{ab})(U^g)=
\sum_{b,c,d,e}A_{be}A_{ac}A_{bd}(D_{Xe}K_X^{cd})(U)
=\sum_{c,d} A_{ac}(D_{Xd}K_X^{cd})(U).
$$
It follows that $F_X^{\rm eff}=K_X F_X+ (\mathrm{div}\,K)_X$ transforms as $A F_X^{\rm eff}$. The holomorphic backward generator, in the convention of real noise with variance $2\,dt$, is
$$
\widetilde L_K O =
\sum_{X,a}F^{\rm eff}_{Xa}D_{Xa}O+\sum_{X,a,b}K_X^{ab}D_{Xb}D_{Xa}O
=\sum_{X,a,b}(D_{Xb}-D_{Xb}S)\big[K_X^{ab}D_{Xa}O\big].
$$
Applying the derivative law twice and contracting with $A^TA=I$ proves $(\widetilde L_K O)(U^g)=(\widetilde L_K O)(U)$ for gauge-invariant holomorphic $O$, on the nonsingular domain. The same local statement holds for the meromorphic observables away from their poles. A general constant color matrix need not obey the factor law. For example, conjugation mixing the first two adjoint axes fails to preserve $\mathrm{diag}(1,2,1,\ldots,1)$. Generator covariance itself depends on $K$.

**Formal stationarity.** Under the bilinear Haar pairing, $D_{Xa}^T=-D_{Xa}$ by left invariance. Integrating the last expression twice formally gives
$$
\widetilde L_K^T\rho=\sum_{X,a,b}D_{Xa}\big[K_X^{ab}(D_{Xb}+D_{Xb}S)\rho\big].
$$
The current vanishes for $\rho=e^{-S}$ wherever $S$ is locally regular. This calculation addresses the complex weight. It does not control boundary contributions to the evolving real probability law on the noncompact space, including those near determinant zeros.

**SU(3) dependence.** For a single $U\in\mathrm{SL}(2,\mathbb C)$, Cayley–Hamilton gives $U+U^{-1}=\mathrm{Tr}(U)I_2$ and $\mathrm{Tr}(U)=\mathrm{Tr}(U^{-1})$. Also $d^{abc}=0$ for the Pauli generators. Thus the traceless sum and the trace difference vanish loop by loop in that case. In SU(3), a nonreal central element gives a nonzero trace difference, and $U=\mathrm{diag}(i,-i,1)$ gives a nonscalar $U+U^{-1}$. The term $i(w-\tilde w)$ changes sign under charge conjugation and is real on SU(3).

**Scalar bounds on the unitary manifold.** For $U\in\mathrm{SU}(3)$ write its eigenvalues as $e^{iu},e^{iv},e^{-i(u+v)}$. At an extremum of their summed real or imaginary parts the three sines or the three cosines agree, respectively. At least two phases then coincide modulo $2\pi$. Extremizing $2\cos u+\cos 2u$ and $2\sin u-\sin 2u$ gives
$$-1/2\le\mathrm{Re}(\mathrm{Tr}\,U/3)\le1,\qquad
|\mathrm{Im}(\mathrm{Tr}\,U/3)|\le\sqrt3/2.$$
The normalized staple average satisfies the same bounds and $\widetilde W=W^\dagger$ on SU(3).

* For `sc_codd`, $1-\sqrt3/4\le h_X\le1+\sqrt3/4$ (about $0.5670$ to $1.4330$).
* For `sc_poly`, $h_X=1-0.4\,\mathrm{Im}(w)+0.3\delta_{\nu0}\mathrm{Re}(p_+)$. The temporal bounds are $0.55-0.2\sqrt3$ and $1+0.2\sqrt3$ (about $0.2036$ to $1.3464$). Spatial links have lower bound $1-0.2\sqrt3$.
* With real $c_1=c_2=c$, all other coefficients and phases zero, $h_X=1+2c\,\mathrm{Re}(w)$. For $c\le0$ this is at least one. For $c>0$ the minimum is $1-3c$. To attain all intermediate values, set all links except $U_X$ to the identity and take $U_X=\mathrm{diag}(e^{iu},e^{iu},e^{-2iu})$ from $u=0$ to $2\pi/3$. Hence a zero is reachable exactly when $c\ge1/3$.

These bounds give no positive lower bound for $|h_X|$ on the full complexified manifold. A zero in one block need not separate the dynamics since other links also affect $h_X$.

**Cooling.** The code uses gauge transformations that decrease a symmetric functional $\sum_X(\|U_X\|_F^2+\|U_X^{-1}\|_F^2)$. We separately monitor
$$\mathcal N_U=(4V)^{-1}\sum_X\|U_X U_X^\dagger-I_3\|_F^2.$$
A gauge transformation leaves holomorphic gauge invariants unchanged pointwise. Since generally $A^\dagger A\ne I$, the real-noise process and its distribution can still change with cooling.

### 2.4 Two-stage integrator and the scalar correction

An increment $\alpha_X$ left multiplies $U_X$ by $\exp(i\sum_a t^a\alpha_{Xa})$, with a numerical determinant projection. For step $\varepsilon$, let $q=\sqrt{2\varepsilon}$, $F=F^{\rm eff}(U)$ and $H=H(U)$. Draw independent standard normals $z$ and independent equiprobable signs $s$ for every link and noise component. Euler–Maruyama (EM) uses $\alpha_v=\varepsilon F+qHz$. The two-stage method uses trial fields $v,v^\pm$ built from $U$ using $\alpha_v$ and $\alpha_\pm=\varepsilon F\pm qHs$. Its final increment is
$$
\alpha=\frac{\varepsilon}{2}\big[F+F^{\rm eff}(v)\big]
+\frac q4\big[H(v^+)+H(v^-)+2H\big]z
+\frac q4\big[H(v^+)-H(v^-)\big]\big[s\odot(z^2-1)\big],
$$
with componentwise square and product. The polynomial factors at $v^\pm$ require no fermion inverse.

The archived field-dependent scalar branch used $s=+1$ throughout. To see the issue, use $i,j$ for combined link and color indices and $h_i$ for the diagonal entry of $H$ in row $i$. At a regular field the leading difference is
$$
s_i\,[h_i(v^+)-h_i(v^-)]=2q\sum_j s_i s_j h_j D_jh_i+O(q^3).
$$
Averaging over the auxiliary signs at fixed $U,z$ selects $j=i$ because $\mathbb E_s[s_i s_j]=\delta_{ij}$. Using all positive signs retains cross terms. In [su3_kcl.cpp](su3_kcl.cpp), `cl_step_rk2` now draws the signs in this branch and reuses the corresponding sign in the final scalar correction. The default `--stepper rk2` applies the fix. Only the explicit `--stepper rk2-legacy` option replays the old scalar behavior. The adjoint branch already used signs. They drop out for constant factors such as `none`.

The name RK2 indicates the two stages. The sign fix leaves out off-diagonal iterated noise integrals and supplies no weak-order guarantee for a field-dependent multi-noise scheme on the group. The archived scalar results, including the zero-density controls, cannot validate the revised method. The EM data are unaffected.

## 3. Verification and zero-density checks

[verify_kernel_algebra.py](verify_kernel_algebra.py) checks symbolic Cartan and unipotent transformations, a rational complex example with arbitrary adjoint components, the contraction underlying the divergence law, a constant-matrix counterexample, the two-color identities and a one-variable formal adjoint identity. Section 2 gives the general argument.

The [C++ self-test](su3_kcl.cpp) checks the generator algebra, gauge transformations, cooling invariance of observables, and analytic derivatives on small lattices. In the build described in Section 6, all 42 checks passed. The central finite-difference errors on the drift, divergence and four generator evaluations were below $10^{-6}$, the test tolerance. Three regression checks address the scalar update. They check the random stream including the auxiliary signs, compare one `sc_poly` update to the matrix path with $\alpha_d=\alpha_f=\beta_d=0$ using the same stream, and distinguish the legacy update. The maximum link Frobenius difference between the two corrected paths was $3.68\times10^{-16}$ (tolerance $10^{-12}$). As a separate replay check, `rk2-legacy` with the original seed 503 and starting field reproduces all exported columns of `w1_mu030_sc_poly.csv` at steps 200 and 210 to CSV precision. This [short replay](data/revision/legacy_prefix.csv) does not enter any averages.

For the longer CL checks the optional `--force-schur` path reduces the cost of force-only evaluations. With even/odd site ordering $M=\left(\begin{smallmatrix}mI&E\\O&mI\end{smallmatrix}\right)$ and $X=(m^2 I-EO)^{-1}$, block elimination gives $\det M=\det(m^2 I-EO)$ and the off-diagonal blocks of $M^{-1}$ are $-XE$ and $-OX$. Only their neighboring-site entries enter the fermion force. Two tests compare these entries, log determinant and raw and effective drifts with the dense calculation on complex links at $\mu a=0.30$ on $2^3\times4$ and $4^4$. The maximum discrepancy in each test was below $10^{-10}$. HMC, CL measurements and the diagnostic meromorphic kernel still use the full dense inverse. None of the algebra or implementation tests assesses equilibration.

**Low-temperature target.** On $4^4$ at $\beta=4.8$, $m=0.1$, $\mu=0$, the 60 HMC measurements give $P=0.40283$, $\langle|\mathcal P|\rangle=0.03593$ and $\bar\psi\psi=1.25278$. The corresponding $\beta=5.4$ hot-start sample gives $P=0.50176$ and $\bar\psi\psi=0.88100$. We exclude `hmc_4x4_b54_mu0.csv`, whose acceptance column is zero throughout. The $4^3\times6$ HMC sample at $\mu=0$ shows visible drift ($P=0.311$ to $0.368$ over 18 records). At $\mu a=0.30$ only 23 records are available there, with mean $|\mathcal P|=0.02306$. These observations motivate a low-temperature test but provide neither a crossover calibration nor a finite-size study.

For comparison, the archived $4^4$ zero-density CL controls (`w2_mu000_*`, $\varepsilon=0.002$, no cooling, 80 measurements over $T=1.6$) and two matching corrected-sign scalar controls starting from `start_A.bin` (`data/revision/cl_mu0_{sc_poly,sc_codd}.csv`, verified in [audit_extended.md](audit_extended.md)) give the following real-part estimates. Scales use 20 blocks of four measurements. The recorded $\mathcal N_U$ stays below $2\times10^{-28}$ in all five runs.

| Evolution | $P$ | $\bar\psi\psi$ | $\tilde L_K P$ |
|---|---:|---:|---:|
| `none` | 0.4101 ± 0.0012 | 1.2297 ± 0.0050 | −0.0232 ± 0.0084 |
| `sc_poly`, legacy | 0.4087 ± 0.0016 | 1.2199 ± 0.0048 | +0.0090 ± 0.0114 |
| `adj` | 0.4069 ± 0.0016 | 1.2385 ± 0.0059 | −0.0311 ± 0.0111 |
| `sc_poly`, corrected | 0.4045 ± 0.0014 | 1.2587 ± 0.0038 | +0.0063 ± 0.0119 |
| `sc_codd`, corrected | 0.4154 ± 0.0012 | 1.1991 ± 0.0065 | −0.0167 ± 0.0104 |

Even at $\mu=0$ on compact SU(3) with no sign problem or unitarity drift, these two corrected 80-record chains from the same unitary start differ by $0.0109$ in $P$ and $0.0596$ in $\bar\psi\psi$ (with length-20 block scales $0.0030$ and $0.0021$ on $P$ and $0.0035$ and $0.0130$ on $\bar\psi\psi$), underscoring slow autocorrelation modes on $4^4$ at $\beta=4.8$. See [audit_controls.md](audit_controls.md) for the archived finite-run summaries, the higher-density cuts and the small-volume screening data.

## 4. Finite-density tests with dynamical staggered quarks

### 4.1 What the reweighting reference measures

The phase-quenched (PQ) HMC uses $e^{-S_g}|\det M|$ on SU(3), with a Metropolis correction. The identity for phase reweighting (RW) is exact where the denominator is nonzero,
$$
\langle O\rangle=\frac{\langle wO\rangle_{\rm PQ}}{\langle w\rangle_{\rm PQ}},
\qquad w=\det M/|\det M|=e^{i\theta}.
$$
We take the real part **after** complex division. Dense LU evaluates the determinant and inverse up to floating-point error. The ratios of sample means have sampling, initialization and finite-ratio errors.

**Reconstruction of the published table.** The $4^4$, $\mu a=0.30$ file [hmc_4x4_b48_mu030.csv](data/hmc_4x4_b48_mu030.csv) contains 90 measurements. The old Python analysis keeps the first $12\lfloor90/12\rfloor=84$ for the ratio and its scale, with 12 consecutive blocks of seven. The mean real part of the phase factor is $0.54993$ on these rows and $0.56349$ on all 90. For the reported ratio $R$, the old squared scale is $(B-1)\sum_b[\mathrm{Re}(R_{(-b)}-R)]^2/B$ with $B=12$ and each block deleted from both numerator and denominator. The centering and row selection are preserved only to audit the previous numbers.

| Original real-part estimates, 84 rows | $P$ | $\bar\psi\psi$ | $n_q$ |
|---|---:|---:|---:|
| PQ | 0.4084 ± 0.0014 | 1.2059 ± 0.0087 | 0.0270 ± 0.0026 |
| Published RW comparison | 0.4082 ± 0.0017 | 1.2032 ± 0.0083 | 0.0092 ± 0.0041 |

The old CSV contains `nq_im`, but omits `P_im` and `pbp_im`. For the oriented plaquette and the condensate the old analyzer therefore used $\mathrm{Re}\,[\sum w\,\mathrm{Re}\,O/\sum w]$. Even on unitary links $\mathrm{Tr}\,M^{-1}$ can be complex at real nonzero chemical potential. In particular $\mathrm{Re}(wO)=\cos\theta\,\mathrm{Re}\,O-\sin\theta\,\mathrm{Im}\,O$. The omission matters even when the mean imaginary part vanishes. The C++ in-memory ratio used the full observable, but only the projected columns were available for the published Python table. The revised exporter retains both components.

**Replaying the same HMC stream.** With this export fix we regenerated the initial hot-start $\mu=0$ sequence (seed 101), then the $\mu a=0.30$ stream (seed 102, labeled A). All 90 trajectory indices and acceptance flags match. The maximum absolute difference in any common numerical column is below $1.1\times10^{-10}$ (see [the replay audit](audit_extended.md)). We can therefore isolate the missing components on the **same first 84 rows** with the **same 12 blocks**. The last column uses a paired delete-block calculation of the difference.

| Observable | Published estimate | Full complex reweighting | Change from restoring the missing component |
|---|---:|---:|---:|
| $P$ | 0.40817 ± 0.00169 | 0.40888 ± 0.00178 | +0.00071 ± 0.00032 |
| $\bar\psi\psi$ | 1.20320 ± 0.00827 | 1.21918 ± 0.01091 | +0.01598 ± 0.00477 |
| $n_q$ | 0.00917 ± 0.00414 | 0.00917 ± 0.00414 | 0 (already complex) |

For $P$ the old estimator corresponds on SU(3) to the orientation-symmetrized plaquette. The full estimate uses the oriented observable of Section 1.1 consistently on both sides. For the condensate, taking the real component first changes the estimator of the trace in Section 1.1.

**Using all 90 measurements.** For stream A, the full complex calculation gives $P=0.40873\pm0.00192$, $\bar\psi\psi=1.22005\pm0.01131$ and $n_q=0.01021\pm0.00415$. Here we use nine contiguous blocks of ten and center on the mean of the delete-block estimates. The first and second 45-row condensate estimates are 1.20200 and 1.23566. The mean phase factor is $0.56349+0.32418i$, with a substantial imaginary component in this short sample. The [audit](audit_extended.md) includes block lengths 5, 10 and 15. The C++ log uses the first 80 rows for its separate 20-block ratios. We rely on the CSV for explicit control over row selection.

### 4.2 Comparison on $4^4$ at $\mu a=0.30$

The original runs used 10 gauge-cooling sweeps, 200 initial steps and measurements every 10 steps. The main step size was $\varepsilon=0.002$. The files `w1_mu030_*` and `w5_mu030_*_s2` contain 120 and 100 measurements respectively. The original scalar runs (`sc_codd`, `sc_poly`) used the fixed-sign update described in Section 2.4. None of these trajectories is relabeled as a corrected run.

**Arithmetic of the quoted errors.** For each observable use all saved CL rows within each run, then weight the two run means equally. In the main rows $C=(C_1+C_2)/2$ and $s_C=|C_1-C_2|/2$. For the single fine-step control, $C$ uses all 80 rows and $s_C$ comes from 20 contiguous blocks of four, matching [its log](data/w2_mu030_none_eps5e4.log). We compare with the published $R,s_R$ of Section 4.1 using
$$
\Delta=C-R,\qquad D=\frac{\Delta}{\sqrt{s_C^2+s_R^2}}.
$$
This is the nominal “sigma” calculation under review. It adds the quoted scales in quadrature as if independent. Neither independence nor the interpretation of $s_C$ as a stationary standard error is warranted. **$D$ has no calibrated significance here.** The entries below use unrounded inputs from [review_mu030.py](review_mu030.py). The first three columns show $C\pm s_C$.

| Evolution | $P$ | $\bar\psi\psi$ | $n_q$ | $D_P$ | $D_{\bar\psi\psi}$ | $D_{n_q}$ |
|---|---:|---:|---:|---:|---:|---:|
| `none` | 0.40352 ± 0.00151 | 1.24242 ± 0.00414 | 0.00987 ± 0.00247 | −2.05 | **+4.24** | +0.14 |
| `sc_codd`, legacy | 0.40334 ± 0.00771 | 1.25806 ± 0.01919 | 0.01043 ± 0.00330 | −0.61 | **+2.63** | +0.24 |
| `sc_poly`, legacy | 0.40183 ± 0.01413 | 1.24171 ± 0.03615 | 0.01606 ± 0.00126 | −0.45 | +1.04 | +1.59 |
| `adj` | 0.40415 ± 0.00021 | 1.22559 ± 0.01031 | 0.01684 ± 0.00885 | −2.36 | +1.69 | +0.79 |
| `none`, $\varepsilon=0.0005$ | 0.40065 ± 0.00142 | 1.26992 ± 0.00735 | 0.00907 ± 0.00499 | −3.41 | **+6.03** | −0.02 |

The condensate excesses for `none`, `sc_codd, legacy` and the fine run are $0.03922$, $0.05486$ and $0.06672$ with combined scales $0.00925$, $0.02090$ and $0.01106$. The fine run spans only $80\times10\times0.0005=0.4$ units. Its condensate rises from $1.26176$ in the first half to $1.27808$ in the second half. The different production durations and unresolved initial transients preclude a step-size extrapolation. The small values of $D_{n_q}$ alone do not demonstrate Silver-Blaze behavior or agreement of the other observables.

**Effect of the reference correction.** Keeping exactly the same CL data and the same 84 HMC measurements but restoring the full complex observables gives the following cross-check. The positive condensate gaps are smaller, while the negative plaquette gaps grow in magnitude. Neither comparison supports a blanket agreement statement.

| Evolution | $\Delta_{\bar\psi\psi}$ against full RW | $D_{\bar\psi\psi}$ | $D_P$ |
|---|---:|---:|---:|
| `none` | +0.02324 | +1.99 | −2.30 |
| `sc_codd`, legacy | +0.03888 | +1.76 | −0.70 |
| `sc_poly`, legacy | +0.02253 | +0.60 | −0.50 |
| `adj` | +0.00641 | +0.43 | −2.64 |
| `none`, $\varepsilon=0.0005$ | +0.05074 | +3.86 | −3.61 |

The density values are unchanged to the precision shown. We retain both sets of ratios to separate the original statistical overstatement from the observable-export error. Both inherit the same limitations of the CL error scales.

**Time histories.** The production duration $T$ includes the last measurement interval. The first-to-last recorded spans are 2.38 and 1.98 at the main step size. Split each sequence of $n$ measurements into six contiguous windows with edges $\lfloor j n/6\rfloor$, $j=0,\ldots,6$. Each table entry for the norm is a window mean. The ratio is computed before rounding. Both $P$ and $\tilde L_K P$ are real-part means over that individual run.

| Evolution | Run | $T$ | First $\mathcal N_U$ | Fifth | Last | Last / first | $P$ | $\tilde L_K P$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `none` | 1 | 2.4 | 0.000888 | 0.012031 | 0.021724 | 24.47 | 0.40201 | +0.02642 |
| `none` | 2 | 2.0 | 0.000948 | 0.008026 | 0.010371 | 10.94 | 0.40503 | −0.01328 |
| `sc_codd`, legacy | 1 | 2.4 | 0.000850 | 0.011463 | 0.018086 | 21.28 | 0.39563 | +0.01161 |
| `sc_codd`, legacy | 2 | 2.0 | 0.001037 | 0.007565 | 0.010162 | 9.80 | 0.41105 | −0.01675 |
| `sc_poly`, legacy | 1 | 2.4 | 0.000668 | 0.006762 | 0.009726 | 14.56 | 0.38770 | +0.02514 |
| `sc_poly`, legacy | 2 | 2.0 | 0.000586 | 0.004500 | 0.006809 | 11.62 | 0.41596 | −0.02459 |
| `adj` | 1 | 2.4 | 0.001008 | 0.012533 | 0.018087 | 17.94 | 0.40436 | +0.02598 |
| `adj` | 2 | 2.0 | 0.000837 | 0.005533 | 0.007924 | 9.47 | 0.40394 | −0.00967 |
| `none`, fine | 1 | 0.4 | 0.000110 | 0.000589 | 0.000719 | 6.53 | 0.40065 | +0.01965 |

All six norm means increase in sequence in each main chain. The norm depends on the gauge representative, so its drift alone cannot show that a particular gauge-invariant observable is biased. But the trajectories provide no convincing stationary window. In particular the archived `sc_poly, legacy` plaquettes differ by $0.02826$, the condensates by $0.07230$, and the two $\tilde L_K P$ residuals average to just $+0.00027$ by cancellation. This cancellation does not validate the generator identity at stationarity. The discrepancy also persists for the orientation-symmetrized observable. The log means of $P$ and its inverse-orientation partner give half-sums of 0.38774 and 0.41595, respectively for runs 1 and 2.

![All eight norm traces rise. The original sc_poly plaquettes stay separated while the two generator histories have opposite mean signs.](history_mu030.png)

*Figure 1. Archived runs. Upper panels show every measured norm. Lower panels show consecutive ten-measurement means at the block midpoint. The dashed lines mark the published reweighted plaquette and zero generator residual.*

**Autocorrelation and cutoffs.** With contiguous blocks of 1, 10 and 20 measurements, the standard deviation of the block means divided by the square root of their count gives plaquette scales $0.00063,0.00182,0.00232$ for `sc_poly, legacy` run 1 and $0.00041,0.00084,0.00091$ for run 2. The corresponding length-20 scales for `adj` are $0.00175$ and $0.00275$, both larger than its two-run half-spread of $0.00021$. Only six and five blocks remain at length 20. Even blocking cannot remove an initial transient or determine the uncertainty of a mode longer than the run. There is no basis for multiplying all errors by a common factor.

The [full audit](audit_mu030.md) includes split means, blocking, windowed autocorrelation estimates, both $\tilde L_K$ and $\tilde L_1$ tests and cuts as defined in Section 4.3. In particular both archived `sc_poly, legacy` samples have $N_{\rm kern}<20$ at every measurement. Raising the drift cutoff there tests no further part of the tail. **Equilibration and correct stationary averages are not established.**

#### Additional scalar (`sc_poly` and `sc_codd`) checks with corrected signs

We run both field-dependent scalar kernels (`sc_poly` and `sc_codd`) with the corrected auxiliary-sign RK2 stepper from two distinct SU(3) starting configurations so that neither scalar kernel relies solely on the legacy fixed-sign archive. A is the last HMC field of the reweighting replay, so observations from A need not be independent of that reference. For B, we use a separate hot initialization at $\mu a=0.30$, followed by 80 HMC trajectories in four successive batches (seeds 1102–1105). The first and last measured plaquettes during this preparation are 0.06099 and 0.38133. We exclude these initialization records from the reweighting calculation. Neither starting field is assumed to be an equilibrium draw.

The initial real plaquettes computed directly from the [saved links](data/revision/README.md) (`data/revision/start_A.bin` and `data/revision/start_B.bin`) are 0.41084 (A) and 0.38005 (B). We use fresh CL noise in each case. Comparing with the old runs cannot isolate the effect of the sign fix because the starting fields, noise streams and run lengths also changed.

At $\varepsilon=0.002$ we use the corrected RK2 (`--stepper rk2`) with ten cooling sweeps of parameter 0.05, and record every 20 steps, including step zero. Each run uses 200 initial steps followed by six consecutive 400-step segments, with seeds 1503–1509 (A) and 2503–2509 (B) for `sc_poly`, and 3503–3509 (A) and 4503–4509 (B) for `sc_codd`. The final gauge field of each segment passes directly to the next, where the noise stream restarts. We retain the full series in [data/revision](data/revision/), and apply the same 200-step initial cut as in the original main comparison. The cut is a convention and carries no presumption of equilibration.

**Comparing equal times.** Over the first 2.4 units after the cut (60 observations per chain):

* For corrected `sc_poly`, A gives $P=0.40725$ and $\bar\psi\psi=1.22069$, while B gives $P=0.39218$ and $\bar\psi\psi=1.30069$. The real $\tilde L_K P$ means are $+0.00775$ and $-0.00705$; their near cancellation accompanies a condensate difference of about 0.0800.
* For corrected `sc_codd`, A gives $P=0.40754$ and $\bar\psi\psi=1.22371$ ($\tilde L_K P=-0.01573$), while B gives $P=0.40023$ and $\bar\psi\psi=1.24824$ ($\tilde L_K P=-0.00126$).

**Full post-cut windows.** Each chain contributes 120 records over 4.8 production units. The table uses real parts and six nonoverlapping blocks of 20 measurements (0.8 time units) per chain. The scales use the same calculation as the archived blocking check. They reflect correlations within blocks and may miss longer correlations or systematic drift. We report each run separately.

| Kernel | Start | $T$ | $P$ | $\bar\psi\psi$ | $n_q$ | $\tilde L_K P$ | $\tilde L_1 P$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `sc_poly`, corrected | A | 4.8 | 0.40963 ± 0.00255 | 1.19255 ± 0.01936 | 0.01784 ± 0.00319 | +0.00958 ± 0.00848 | +0.01233 ± 0.01007 |
| `sc_poly`, corrected | B | 4.8 | 0.39837 ± 0.00335 | 1.26546 ± 0.02247 | 0.01360 ± 0.00450 | −0.00597 ± 0.00494 | −0.00532 ± 0.00596 |
| `sc_codd`, corrected | A | 4.8 | 0.40934 ± 0.00198 | 1.22058 ± 0.00565 | 0.01735 ± 0.00575 | −0.01889 ± 0.01034 | −0.01857 ± 0.01029 |
| `sc_codd`, corrected | B | 4.8 | 0.39767 ± 0.00280 | 1.23043 ± 0.01956 | 0.01972 ± 0.01117 | +0.00610 ± 0.01018 | +0.00622 ± 0.01009 |

**Time dependence.** In `sc_poly` A the condensate falls from 1.22069 in the first half to 1.16440 in the second; even the close match of the first half to the full 90-row reference (1.22005) does not persist. In `sc_poly` B the corresponding decrease is from 1.30069 to 1.23022, while the plaquette rises from 0.39218 to 0.40456. In `sc_codd`, the two starting fields remain separated in plaquette across all 4.8 units (A: $0.40754\to0.41115$; B: $0.40023\to0.39511$), the condensate in B drops from $1.24824$ to $1.21261$ (ending at $1.16264$ in window 6), and late-time fermion generator residuals grow sharply as $\mathcal N_U$ increases ($\tilde L_K\bar\psi\psi$ rises from $+0.684$ to $+3.718$ between halves in A, overall $+2.201\pm1.223$, and from $+0.382$ to $+9.835$ in B, overall $+5.108\pm2.383$, with $\tilde L_K n_q=-2.209\pm1.001$ in B). The table shows the mean norm in each successive 0.8-unit block and the largest measured effective drift over the post-cut window.

| Kernel | Start | 1 | 2 | 3 | 4 | 5 | 6 | Max $N_{\rm kern}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `sc_poly`, corrected | A | 0.00100 | 0.00342 | 0.00770 | 0.01751 | 0.03537 | 0.06820 | 20.33 |
| `sc_poly`, corrected | B | 0.00126 | 0.00373 | 0.00935 | 0.02041 | 0.03841 | 0.06633 | 21.36 |
| `sc_codd`, corrected | A | 0.00177 | 0.00570 | 0.01131 | 0.02082 | 0.04058 | 0.07088 | 21.23 |
| `sc_codd`, corrected | B | 0.00168 | 0.00513 | 0.01271 | 0.03321 | 0.07748 | 0.17836 | 46.47 |

A drift cut of 50 keeps every recorded state in all four corrected samples (in `sc_codd` B, $\mathcal N_U$ reaches 0.26954 and $N_{\rm kern}$ reaches 46.47). The norm cut $\mathcal N_U<0.02$ keeps 74 of 120 measurements in `sc_poly` A, 71 in `sc_poly` B, 70 in `sc_codd` A, and 60 in `sc_codd` B. It changes the real condensate generator sum per original record from $+0.791$ to $-0.083$ in `sc_poly` A, from $+0.796$ to $-0.213$ in `sc_poly` B, from $+2.201$ to $+0.373$ in `sc_codd` A, and from $+5.108$ to $+0.191$ in `sc_codd` B (Section 4.3). Since all four norms grow monotonically across the six windows, this cut preferentially selects earlier times.

**Sensitivity to serial correlation.** Treating the records as independent would give condensate scales 0.00740 and 0.00625 for `sc_poly` A and B, and 0.00625 and 0.00853 for `sc_codd` A and B. Multiplication by $\sqrt{2\hat\tau_{\rm int}}$ using estimated integrated autocorrelation times gives condensate window scales of 0.02298 ($\hat\tau_{\rm int}=4.82$) and 0.02900 ($\hat\tau_{\rm int}=10.76$, capped at lag 30) for `sc_poly` A and B, and 0.00684 ($\hat\tau_{\rm int}=0.60$) and 0.01884 ($\hat\tau_{\rm int}=2.44$) for `sc_codd` A and B (with plaquette $\hat\tau_{\rm int}=5.76$ and $4.60$ giving 0.00221 and 0.00236). The [supplementary audit](audit_extended.md) gives the rule, block-length and initial-cut checks, and the individual generator sums. Both the window and block estimates can reflect a transient. Neither gives a controlled uncertainty on a stationary average here.

![Corrected sc_poly histories for two different starting fields, including unitarity norm, maximum drift, plaquette and condensate.](history_corrected.png)

*Figure 2. Corrected `sc_poly` runs. Time is measured from the initial HMC field. Shading marks the first 200 steps. The lower panels show means of five consecutive observations at their midpoint. Dashed lines give the full complex reweighting estimates from all 90 records of A.*

![Corrected sc_codd histories for two different starting fields, including unitarity norm, maximum drift, plaquette and condensate.](history_corrected_sc_codd.png)

*Figure 3. Corrected `sc_codd` runs from the same starting fields A and B, with the same conventions as Figure 2. Note the steeper norm growth (reaching $\mathcal N_U=0.270$) and late-time drift excursion ($N_{\rm kern}=46.47$) in B.*

### 4.3 Drift and Schwinger–Dyson diagnostics at $\mu a=0.45$

For each measured state define
$$N_{\rm kern}=\max_X\sum_a (|\mathrm{Re}\,F^{\rm eff}_{Xa}|+|\mathrm{Im}\,F^{\rm eff}_{Xa}|),\qquad
B_K(Y;O)=\frac1n\sum_{i=1}^n \mathbf 1_{y_i<Y}\,\mathrm{Re}\,(\tilde L_K O)_i.$$
We use $y=\mathcal N_U$ or $N_{\rm kern}$ in the cut and retain the original denominator $n$. These finite cutoff sums test sensitivity to excursions. They do not evaluate a limiting boundary flux. On the desired integration domain, under the regularity and integration-by-parts assumptions of Section 2.3, the generator averages should vanish for both $K$ and the identity. For a meromorphic $O$ one must also control the neighborhoods of its poles.

The mean of $\cos\theta$ in the archived sample on $4^4$ at $\mu a=0.45$ is only 0.09966 (75 records), so the focus here is on diagnostics. The uncooled tests used 600 steps and 60 measurements each, beginning at step zero. The table uses the largest **recorded** values from `w3_mu045_*.csv`. The histogram in the logs reports bin centers. The cut observable is $\bar\psi\psi$. Except for the final row the step size is 0.002.

| Evolution | Mean $\mathcal N_U$ | Max $N_{\rm kern}$ | Number above 50 | $B_K(50)$ | $B_K(100)$ | Uncut |
|---|---:|---:|---:|---:|---:|---:|
| `none` 1 | 0.00475 | 127.21 | 3 | +9.83 | −36.87 | −56.62 |
| `none` 2 | 0.00767 | 604.25 | 2 | +7.70 | −0.10 | −19834.50 |
| `sc_codd`, legacy 1 | 0.00530 | 32.83 | 0 | +2.27 | +2.27 | +2.27 |
| `sc_poly`, legacy 1 | 0.00301 | 27.70 | 0 | +11.74 | +11.74 | +11.74 |
| `sc_poly`, legacy 2 | 0.00279 | 40.05 | 0 | −14.25 | −14.25 | −14.25 |
| `adj` 1 | 0.00440 | 35.19 | 0 | +20.51 | +20.51 | +20.51 |
| `none`, $\varepsilon=0.001$ | 0.00156 | 34.71 | 0 | +3.77 | +3.77 | +3.77 |

In [the second unkernelled trace](data/w3_mu045_none_cool0_s2.csv), the largest drift (log bin centered at 562.34) occurred at $\mathcal N_U=0.000592$. A norm cut of 0.02 keeps all measurements. The uncut $\mathrm{Re}\,\tilde L_K n_q$ mean is $+11460.64$. This is consistent with a singular-drift hazard. No smallest singular value was recorded, so the data do not directly identify a determinant zero. The small number of events cannot determine an asymptotic tail exponent.

The temporal `sc_poly` factor would be about 0.7 if the normalized winding trace and the imaginary part of the staple trace were both near zero. Its squared factor would then be about 0.49. The smaller-step `none` control also has a small norm and no measured drift above 50, but it covers half the Langevin time and changes the spatial step too. The cooled archive (`cl_4x4_b48_mu045_*`, 60 records each) gives mean norms 0.00308, 0.00335 and 0.00227 for `none`, `sc_codd, legacy` and `sc_poly, legacy`. These comparisons do not isolate an improvement due to a field-dependent kernel.

### 4.4 Higher density at $\mu a=0.60$

These cooled $4^4$ runs at $\varepsilon=0.002$ have 80 measurements each (`w5_mu060_*`). The archive has no reweighting comparison here. The same real condensate generator cut as in Section 4.3 gives the last two columns.

| Evolution | $P$ | $\bar\psi\psi$ | $n_q$ | Max $N_{\rm kern}$ | $B_K(50)$ | Uncut |
|---|---:|---:|---:|---:|---:|---:|
| `none` | 0.3895 | 0.3917 | 0.7770 | 136.77 | +2.00 | −5.90 |
| `sc_poly`, legacy | 0.3944 | 0.4401 | 0.7727 | 71.40 | +1.21 | −84.35 |
| `adj` | 0.3958 | 0.4034 | 0.7397 | 47.46 | +1.24 | +1.24 |

For `sc_poly, legacy`, one measurement changes the cut sum drastically. For `adj`, the cut keeps every measured state. Neither outcome determines whether boundary contributions vanish at long times. These finite runs do not establish a change of phase.

## 5. Small-volume controls on $2^3\times4$

The original [screening log](data/screen_2x4_mu035.log) and [step-size and scalar scan log](data/w4_2x4_conv_barrier.log) contain summaries only. [archive_controls.py](archive_controls.py) extracts the full set of comparisons in [audit_controls.md](audit_controls.md). The quoted scales here are the archived block estimates. There are no underlying small-volume time series in this archive for a new correlation analysis.

### 5.1 Screening

The 18 runs at $\beta=4.8$, $m=0.1$, $\mu a=0.35$ include failures. For example, the adjoint $\alpha_f=0.1$ run stopped after 11 measurements and the $\alpha_d=0.1$ and $\beta_d=0.1$ runs after 292 each. The $\alpha_d=-0.1$ run reached 300. Such screening motivates testing smaller coefficients, but reaching a stopping time says little about equilibrium.

### 5.2 Step-size check at $\mu=0$

At $\varepsilon=0.008$, `adj` gave $\mathrm{Re}\,\tilde L_K P=+0.0919\pm0.0115$ for EM and $+0.0062\pm0.0158$ for RK2. At $\varepsilon=0.004,0.002,0.001$ the RK2 plaquettes were 0.5051, 0.5257 and 0.5088, compared with the HMC estimate $0.5077\pm0.0025$. The nonmonotonicity limits any inference about convergence order. The archived `sc_poly` RK2 scan used the old scalar stepper.

### 5.3 Reachable zeros and a small generator residual

The real symmetric scalar scan crosses the compact-group threshold $c=1/3$ derived in Section 2.3. At $c=0.50$ the archived run gave $\bar\psi\psi=0.2673\pm0.0074$ compared with HMC $0.2921\pm0.0064$, even though $\mathrm{Re}\,\tilde L_K P=-0.0008\pm0.0038$ and $\mathrm{Re}\,\tilde L_1 P=-0.0008\pm0.0146$. The simulation logs do not track encounters with the zero surface. Because of finite statistics and the old scalar update, a dynamical barrier or its causal role in the offset is unestablished. This example illustrates why small plaquette residuals alone are a weak correctness test.

## 6. Scope, limitations and reproduction

### 6.1 What the result covers

The result is partial. It supplies two explicit families of nonconstant holomorphic noise factors on complexified SU(3) links, their transformation law, the Itô divergence and the gauge covariance of the holomorphic generator. Their construction applies to a gauge-invariant staggered determinant at real quark chemical potential on its nonsingular domain. The compact-group bounds concern the scalar factors on SU(3) only. They leave open both zeros away from that manifold and poles in the fermion drift.

### 6.2 What remains open

**At $\mu a=0.30$ the data do not establish equilibration, long-time stability or correct stationary averages.** The archived condensate gaps are about 4.2, 2.6 and 6.0 combined quoted errors for `none`, `sc_codd, legacy` and the fine-step control against the published reference. These are descriptive ratios. Sampling errors, autocorrelations, initial transients, discretization and the original incomplete HMC export are separate issues. The unitarity trends and the split between the two archived `sc_poly, legacy` plaquettes remain warnings even if one changes the reference. The additional 4.8-unit corrected-sign `sc_poly` and `sc_codd` runs from distinct starts A and B still show rising norms across all six windows, persistent A/B plaquette separation, and changing condensates or growing late-time fermion generator residuals.

A validation would need reproducible stationary windows from distinct starts, errors resolving the long correlation times on both sides, a step-size study at comparable Langevin times, and an independently controlled low-temperature regime. The drift cuts and identities on finitely many observables cannot exclude other Schwinger–Dyson solutions. There is no demonstrated improvement over unkernelled CL. The $4^3\times6$ archive contains HMC data only, and the $2^3\times4$ controls probe a different volume. We draw no continuum, thermodynamic-limit or physical-mass inference.

### 6.3 Reproduction

For a quick numerical check, run `bash build_and_reproduce.sh --data-only` from this folder. It uses only Python 3 and the standard library for the analyses. The three reports can also be checked individually.

```bash
python3 -B review_mu030.py --check
python3 -B review_extended.py --check
python3 -B archive_controls.py --check
```

The scripts recompute [the original comparison](audit_mu030.md), [the reweighting replay and corrected trajectories](audit_extended.md), and [the other controls](audit_controls.md). Running each with no arguments prints its report. The original CSVs and logs remain in [data](data/), and the supplied starting fields (`data/revision/start_A.bin` and `data/revision/start_B.bin`) and corrected-code records remain in [data/revision](data/revision/). The optional command `python3 -B plot_mu030.py` regenerates Figures 1–3 with Matplotlib.

Run `bash build_and_reproduce.sh` to include the symbolic checks and C++ self-tests. This needs SymPy, g++ with C++17 and OpenMP, and OpenBLAS with LAPACK. The default checks leave the trajectories untouched.

To repeat the additional simulations, use `bash build_and_reproduce.sh --full`. This writes into a fresh directory (`replay` by default, configurable via `KCL_OUTPUT_DIR`). [rerun_review.sh](rerun_review.sh) specifies the HMC commands, including the initial zero-density run and the [independent preparation of B](prepare_B.sh). [run_corrected.sh](run_corrected.sh) specifies the corrected scalar coefficients, step sizes, seeds and segment stitching. The new CSVs are reanalyzed there. [The data notes](data/revision/README.md) describe the starting fields and how to rerun just the corrected CL checks. Floating-point libraries, compiler settings and implementations of the random distributions can affect replay. The same-record comparison requires matching HMC trajectories. For the original runs, the numerical audits use the supplied records directly. The archive does not specify every original starting field or seed.
