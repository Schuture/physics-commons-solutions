**Proved, using computer-assisted (certified) inputs.** I obtain all three B1 logarithmic limits in the nearest-neighbour model on $\mathbb Z^3$ and, with additional inputs, regular variation. The main lattice step compares the susceptibility and both standard lengths on the disordered side to a critical bond response. It gives $\chi(\beta_c-t)\asymp \xi(\beta_c-t)^3 m_+(\beta_c+t)^2$ even before taking logarithmic limits. The ratio has a finite positive limit by a further argument using a field on an annulus, the two lowest nonconstant modes of spherical prediction and control of the field response averaged in temperature. I used auxiliary results of the NERV-WMY project, including work of Chang, Liu, Ma and Xu, and checked their proof terms in two empty Lean environments. The argument from those results to B1 is given here as mathematics. Using further checked inputs on the four-spin limit, I derive a positive conformal block expansion and prove $\eta>0.029$ by an exact crossing certificate. Separately, without Lean or any assumption of uniqueness of a scaling limit, I obtain the explicit two-sided spin powers below. Using the conformal four-point input also for the upper bound gives $0.029<\eta<0.4999979$. I also obtain the strict inequality $\beta_{\rm mag}<1/2$, an upper bound on the thermal scaling exponent, exponential FK cluster tails on the thermal scale, a limit for the scaled Lee–Yang gap and an Ornstein–Zernike equivalent uniform in direction on approach to criticality. I prove pure-power equivalents under a separate hypothesis excluding a spin-even, orthogonally invariant primary of dimension exactly three.

## Benchmark, definitions and scope

**Proved, published background.** For $G(x)=\langle\sigma_0\sigma_x\rangle_{\beta_c}$ the classical infrared and Messager–Miracle-Solé upper bound is $C/|x|$. Simon's lower bound is $c/|x|^2$. See [Duminil-Copin and Panis, (1.6), (1.7), Theorem 1.3 (1.13) and Theorem 1.5](https://arxiv.org/pdf/2404.05700). Their improved bound gives $\eta\le 1/2$ if it exists in the logarithmic sense. I use the limit definition for B1. Regular variation permits a slowly varying factor and need not give comparability with a single pure power.

**Scope of the prior claims.** The premises of the problem describe the status before some very recent public work. Among papers available by 25 December 2026, [Huang, Corollary 5.5](https://hexagonmath.org/pdf/2612.02399v2) already gives strict improvements at both ends with unspecified exponents. [Huang, Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2) and [Chang, Liu, Ma and Xu, Theorem 2.1](https://hexagonmath.org/pdf/2612.03251v1) claim much more about the critical field. [Goel's disordered Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1) and [ordered Theorem 1.1](https://hexagonmath.org/pdf/2612.04098v2) address the thermal exponents, as does [NERV-WMY](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1) for the magnetization. [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.07009v1) addresses the disordered scaling limit and [Theorems 1.1–1.2 of a December 25 version](https://github.com/david44hello/paper_3d-ising-ordered-phase-mass-gap/blob/v3/paper/3d_ising_ordered_phase_mass_gap_v3.tex) claim an ordered scaling limit and regular variation. I claim no priority for existence or for strictness as such. These recent sources should be distinguished from the published classical benchmark. I use specific checked declarations from the formal work. I do not assume the informal December constructions of a full conformal or massive field.

Let each unordered nearest-neighbour bond contribute $\beta\sigma_i\sigma_j$ in the exponent of the weight and each spin $h\sigma_i$. Use the infinite-volume free state at $h=0$ up to and including the critical point and the plus state for $m_+(\beta)$ at zero field. The latter is the infinite-volume limit of the central mean with the exterior fixed plus. The critical coupling is the infimum of nonnegative $\beta$ where it is positive. Let $g_r=G(r e_1)$, $Q_r=[-r,r]^3\cap\mathbb Z^3$, and $\partial Q_r$ its outer layer. Define for integer $r\ge2$
\[
 d_r=\langle \sigma_0\sigma_{e_1}\mid\sigma_{\partial Q_r}=+\rangle_{\beta_c}
            -G(e_1),\qquad v_r=r^3d_r .
\]
The critical pair is unique by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.5 and Proposition B.1](https://arxiv.org/pdf/1311.1937). Off criticality write $G_\beta(x)$ for the zero-field pair. The disordered susceptibility and lengths are
\[
 \chi=\sum_x G_\beta(x),\qquad
 \xi^{-1}=-\lim_{n\to\infty}n^{-1}\log G_\beta(n e_1),\qquad
 \xi_2^2=(6\chi)^{-1}\sum_x |x|^2G_\beta(x)
\]
with Euclidean $|x|$. Constants in $\asymp$ are independent of the scales or offsets being compared, with dependence on fixed parameters stated locally.

**Reading the labels.** In this note and the linked proofs a status applies to the argument under that heading until a new status is given. **Proved** denotes my mathematical claim, including any explicitly named premises. **Computer-assisted (certified)** denotes kernel or exact arithmetic checks within their specified scope. **Numerical** tests and **heuristic** arguments provide no implication for the limiting model. **Refuted** identifies a claim with a counterexample in the stated class of graphs. The [report](report.md) separates the dependencies and lists the steps I would check first.

## Main theorem

**Proved, with the certified inputs specified below.** There are $p,Y$ with $g_r=r^{-p+o(1)}$ and $v_r=r^{Y+o(1)}$. Uniformly in direction and as $t\downarrow0$,
\[
 \begin{aligned}
 G(x)&=|x|^{-p+o(1)},&
   \eta&=p-1,\\
 \xi(\beta_c-t),\ \xi_2(\beta_c-t)&=t^{-1/Y+o(1)},&
   \nu&=1/Y,\\
 m_+(\beta_c+t)&=t^{p/(2Y)+o(1)},&
   \beta_{\rm mag}&=p/(2Y),\\
 \chi(\beta_c-t)&=t^{-(3-p)/Y+o(1)},&
   \gamma&=(3-p)/Y.
 \end{aligned}
\]
At the level of constants, if $r$ is the first dyadic radius satisfying $t v_r\ge\epsilon$ for a sufficiently small fixed $\epsilon>0$, then
\[
 \boxed{\quad \xi\asymp\xi_2\asymp r,\qquad
    \chi\asymp r^3 g_r,\qquad m_+(\beta_c+t)^2\asymp g_r .\quad}
\]
The three disordered quantities use $\beta_c-t$. In addition,
\[
     1.029<p<1.4999979,
                 \qquad p<Y\le 2-p/3<3-p.
\]

In particular $\nu>1000/1657$, $\beta_{\rm mag}>1029/3314$ and $\beta_{\rm mag}<1/2$. The sharpest lower bound on $p$ here uses the additional check in [the positive expansion argument](bootstrap/README.md).

**Proved, stronger statement using the supplement.** The functions $g_R,d_R$ are regularly varying at infinity with indices $-p,Y-3$. The four functions of $t$ in the theorem are regularly varying at zero with the displayed indices, and
\[
              \lim_{t\downarrow0}
         \frac{\chi(\beta_c-t)}
               {\xi(\beta_c-t)^3 m_+(\beta_c+t)^2}\in (0,\infty) .
\]
That is, for regular variation at zero with index $a$ the ratio of values at $bt$ and $t$ tends to $b^a$ for each $b>0$. [The supplement](scaling/README.md) gives the proof and obtains convergence of the squared length ratio, the mixed moments of critical bonds and spins at separated positions, the joint scaled magnetization and local spin smears in thermal and magnetic fields, and leading orders for each fixed nonlinear susceptibility. The additional certificate uses the full tuple range in (B1) of [bootstrap/input.md](bootstrap/input.md). The reason for going beyond the critical result is that it does not by itself control perturbations of the coupling or the approach to the plus phase at zero field.

**Proved as a conditional strengthening only.** In the spin-generated theory constructed in the supplement, assume there is no spin-even scalar primary invariant under $O(3)$ of dimension exactly 3. Then $G(x)|x|^p,\ t^\nu \xi,\ t^\nu \xi_2,\ t^{-\beta_{\rm mag}}m_+$ and $t^\gamma \chi$ have finite strictly positive limits. [The pure-power proof](powers/README.md) uses exponential locality of an infinitesimal translation and the separated spectrum of a spherical conditional expectation. This assumption imposes no gap on any additional relevant primaries. None of the unconditional results uses it.

### Short route through the proof of existence

All parts of the proof are in this directory. The following route bypasses the more difficult quantitative spin argument.

1. **Computer-assisted (certified).** Read [the six lattice inputs](lattice-inputs.md) and [the dictionary](cert/README.md). The [verification](cert/how.md) checked the proof export from [NERV-WMY, beta-v1](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1) using 200,255 kernel submissions, starting with zero imports. A separate comparison to the pinned Mathlib matched all 3,904 standard declarations in the statement interface. The raw and readable statements and the replay commands are provided. The translation into ordinary lattice notation is part of the hand proof. For existence the weak spin powers (A1) suffice. One may use the argument from item 88 there and the classical axial and sliding inequalities (P1).
2. **Proved.** [Finite-graph estimates, F1 and F2](finite.md) through (F4) give the switching identities and positive prediction estimate. [Plane sums](layers.md) give for $H(n)=\sum_{u\in\mathbb Z^2}G_\beta(n,u)$ the estimate
   \[
       H(n)H(m)\le H(0)H(n+m)\le 2H(n)H(m).
   \]
   Consequently $\chi\asymp \xi H(0)$ and $\xi_2\asymp\xi$ near criticality. This step is independent of the archive.
3. **Proved.** [Finite FK inequalities](fk.md) include the three-point estimate of [Li, Mei and Xia, Theorem 1.4](https://arxiv.org/pdf/2612.27027) with a proof and a summation argument. The cut in K2 retains the graph with one cluster deleted.
4. **Proved.** [Periodic cooling](cooling.md) proves (C1) from A1–A4. The main estimate is (C12). Reduce the coupling only in periodically placed cubes, leaving room for critical annuli. Sum the three-point bound over both endpoints before estimating a second cluster. The resulting differential inequality has an integrable upper bound for susceptibility even starting at an arbitrarily large critical finite-volume value. The proof does not require a thermal scaling limit.
5. **Proved.** [Passage to limits, X1 and X2](exponents.md) uses A5–A6. The spin doubling limit gives $p$. For the bond exponent, the logarithms of ratios at fixed dyadic scale separation $j$ are eventually trapped within a bounded distance of a number depending on $j$, with the bound independent of $j$. Summing along residue classes gives $Y$. Bracketing by the first dyadic crossing gives all the formulas and the constant-factor comparison.

### Quantitative bounds and other consequences

* **Proved without the archive.** For every $1\le r\le R$,
  \[
    c(R/r)^{-3/2+10^{-9}}\le g_R/g_r\le C(R/r)^{-1-10^{-11}} .
  \]
  The lower bound on the ratio excludes fast decay and the upper bound excludes slow decay. Read [finite.md](finite.md), [profiles.md](profiles.md), [faster.md](faster.md), [onesided.md](onesided.md), [sharper.md](sharper.md) in order. The first estimate uses a thin separator and shifted spherical predictors on a two-point profile. The other uses a centered reflection test and a maximum principle over four-point configurations. An earlier, weaker argument is in [slower.md](slower.md). [Uniformity up to the correlation length](massive.md) gives the same powers there in the disordered model and excludes both endpoint values $3/4,1$ for the squared length ratio by an explicit amount.
* **Proved.** [Regular variation](variation.md) uses the collinear pair inputs to get the directional ratio limit with its derivatives and momentum-space versions. [Energy correlations](energy.md) give a two-scale estimate for the covariance of two spin pairs. In particular the critical bond covariance decays with logarithmic exponent $2(3-Y)$. [The localized thermal inequality](thermal.md) then gives $Y\le2-p/3$, improving the strict inequality from [X3](exponents.md). [Positive mixtures of cubes](cubes.md) gives a polarized form and represents the fourth cumulant with one slot fixed as a mixture of third tensor powers of nonnegative rows, also for finite lists of nonnegative smears in the critical scaling limit.
* **Proved with a computer-assisted (certified) exclusion.** For the stronger bound $p>1.029$, [the additional archive check](cert/four/README.md) and [passage to the continuum](bootstrap/input.md) give smooth normalized functions and spherical reflection positivity. [Decomposition by dimension modulo one](bootstrap/graded.md) and [the positive expansion](bootstrap/blocks.md) handle continuous spectrum. The lowest even dimension in the spin-pair expansion is $E=3-Y$ with a nonzero atom. Combining $E\ge1+p/3$ with [thirteen exact rational functionals](bootstrap/README.md) excludes $1\le p\le1.029$. No hypothesis about the number of relevant scalars enters this calculation. In particular for every $\epsilon>0$, $g_R/g_r\le C_\epsilon(R/r)^{-p+\epsilon}$ by (X2) for spins, so one may use $-1.029$ as exponent in this upper bound.
* **Proved with a computer-assisted (certified) calculation.** [A plane separator and many spherical predictors](mirror.md) sharpen the other side to $p<1.4999979$ using the same normalized continuum functions. Thus $c (R/r)^{-1.4999979}\le g_R/g_r\le C (R/r)^{-1.029}$ for all $R\ge r\ge1$.
* **Proved.** [The strict magnetization bound](strict.md) gives $v_R g_R\ge cR^\omega$ for some $\omega>0$, strengthening the mean-field bound to $\beta_{\rm mag}<1/2$ or $Y>p$. This goes beyond $E\le3-p$ in [Goel, Remark 1.4](https://hexagonmath.org/pdf/2612.04100v2). The argument uses [projection in a graph with holes](perforated.md), [successive field tests](ghost.md) and [transport of a loss](moving.md). Its intermediate estimate (S2) bounds correlations off a marked current with an exceptional probability smaller than any prescribed inverse power, with a loss exponent depending on that power.
* **Proved.** [Thermal derivatives](response.md) use one additional checked input (A7) to bound the error in local critical correlations through a fixed fraction of the thermal scale. This gives $\chi'(\beta_c-t)\asymp\chi(\beta_c-t)/t$, and a common sum over critical scales for disordered specific heat and energy increments on both sides.
* **Proved.** [An applied field](field.md) gives uniform magnetization comparisons on simultaneous approach in temperature and field, the isotherm exponent $(6-p)/p$, and estimates on one-arm and cluster probabilities. [The cluster tail](clusters.md) gives uniform exponential bounds at the size scale $(\xi^3\chi)^{1/2}$ and a subadditivity argument for its rate. [The Lee–Yang edge](edge.md) identifies the rate up to constants with the first imaginary-field singularity scale. Both vanish with logarithmic exponent $\beta_{\rm mag}+\gamma$.
* **Proved.** [Directional lengths](directional.md) gives asymptotic equality of the disordered exponential length in all directions and controls the logarithm of the normalized correlation uniformly beyond the correlation length. [The path estimate](path.md) gives the explicit uniform bound $c(1+|x|/\xi)^{-2}\le G_\beta(x)/(g_R e^{-\rho_\beta(x)})\le C$ for $\|x\|_\infty\ge R$ with $R$ the first crossing. [The transverse spread bound](spread.md) improves the lower prefactor to $c R/n$ at $x=n e_1$ by bounding the transverse variance at separation $n$ by $C n R$ and gives a quadratic lower bound for the directional mass as a function of small transverse slope. The [forward comparison](front.md) and [transverse first moment](bias.md) then give [two-sided bounds](diffusion.md) with the matching prefactor. More explicitly, uniformly for $n\ge R$, $G_\beta(n,u)$ is bounded below and above by
  \[
     c\,g_R(R/n)e^{-n/\xi-C D}\quad\text{and}\quad
     C\,g_R(R/n)e^{-n/\xi-c D},\qquad D=\min(|u|^2/(nR),|u|/R).
  \]
  [The mass response](mass_response.md) gives a two-sided bound even for arbitrarily small relative temperature changes. For $\mu(t)=1/\xi(\beta_c-t)$ and $0<t_1<t_2$ small, $\log(\mu(t_2)/\mu(t_1))\asymp\log(t_2/t_1)$. [The variance after deleting a current cluster](curvature.md) gives $t\,\partial_t\log\rho(t,v)\to\nu$ uniformly for the mass in every unit direction $v$, and $t\,\partial_\beta\log G_\beta(x)\sim \nu |x|/\xi$ jointly for $t\downarrow0,\ |x|/\xi\to\infty$ on the disordered side. Its proof also shows that, in the two-current law with sources $0x,\varnothing$, the expected size of the component joining the marks is comparable to $(|x|/\xi)\chi$ in that range.
* **Proved.** [The axial amplitude](axial.md) gives a related exponent. With $\beta=\beta_c-t$, the amplitude $\lim_{n\to\infty}n e^{n/\xi}G_\beta(ne_1)$ is regularly varying at $t=0$ with index $\eta\nu$. More generally for some $h_*\in(1/2,1)$ by [the strict plane bound](residue.md) and [uniformly in every direction](all.md),
  \[
          G_\beta(x)\sim\frac{h_* H(0)}{2\pi\xi |x|}
                             e^{-\rho_\beta(x)}
        \qquad (t\downarrow 0,\ |x|/\xi\to\infty).
  \]
  Here the two limits are joint and $H(0)$ uses the disordered pair. The proof uses the preceding bounds, [a cut for a change far behind the initial plane](receding.md), [a renewal equation from selecting a random patch](renewal.md) and [uniform isolation of the spin pole](pole.md). [Tilted planes](tilt.md) allow the extension from a cone to the whole sphere, also giving smooth convergence of $\xi\rho_\beta$ there. At transverse displacements of order $\sqrt{n\xi}$ from an axis the formula gives a Gaussian local limit. The exponential outside that central window retains the lattice rate.
* **Proved.** [Complex mass and pair](analytic_mass.md) gives holomorphy and nonvanishing throughout $|\beta'-(\beta_c-t)|<a_0 t$ for a constant $a_0>0$, simultaneously for all pairs $G_{\beta'}(x)$, directional masses and directional amplitudes. The last two quantities and the exponential length have Taylor radii between $a_0 t$ and $t$. For example, for every fixed positive integer $k$ and in the same joint limit,
  \[
         t^k \partial_\beta^k\log G_\beta(x)
             \ \sim\ \nu(1-\nu)\cdots(k-1-\nu)\, |x|/\xi ,
  \]
  where the product is $\nu$ when $k=1$. This uses uniform determinant errors on successive plane sums and analytic bounds on spatially localized Fourier sums.
* **Proved.** [Component sizes in two currents](currents.md) identifies another exponent. In two independent sourceless currents the component $C$ of zero has size tail $n^{-p/(3-p)+o(1)}$ at criticality. At $\beta_c-t$ the rate $-\lim_{n\to\infty}n^{-1}\log\Pr(|C|=n)$ exists and is comparable to $1/\chi$, hence has exponent $\gamma$. At $u R^3g_R$ for $u\ge1$ the tail is between $c g_R e^{-C_1u}$ and $C_1g_R e^{-cu}$ with the same $R$ as in the main theorem. [Two-layer estimates](replicas.md) also give a local exponential moment using only the weaker spin powers (A1) for equal smeared endpoints.
* **Proved.** [The scaled edge](scaling/edge.md) finds the limit of the gap times $(\chi\xi^3)^{1/2}$ by localizing derivatives of growing order. [Complex temperature](scaling/temperature.md) gives a zero-free disk of radius $ct$ in the disordered phase with a simultaneous magnetic disk, and convergence with derivatives for $\chi,\xi_2$ and fixed nonlinear susceptibilities. [The subtracted pressure](scaling/energy.md) gives a thermal and magnetic scaling function, regular variation of the two energy increments and of the disordered specific heat. The sign of $2Y-3$ remains open.

**Tests.** [Reproduction guide](tests/README.md) and [source ledger](sources/README.md) give the commands, data and literature search. The proof files identify the scripts and output for the individual checks. Exact finite computations are marked **computer-assisted (certified)** for the tested cases. Floating-point summaries, quadratures, model profiles and transfer-matrix experiments are **numerical**. There is no inference from a finite fit to a limiting exponent.

## Scope and remaining gaps

**Proved scope.** The verdict concerns B1 with logarithmic limits, disordered $\nu$ and the stated nearest-neighbour normalization. The verified inputs contain a substantial earlier proof. I have not formalized the new lattice argument. In particular the checks of the FK cuts and the finite signed-field identities test instances only. Unconditional single-power comparability for all three observables, the numerical values of $p,Y$, and identification of the lattice scaling theory with an isolated bootstrap island remain outside this result.

**Prior Physics Commons work.** I read the supplied accepted Track 2 issue records #6652 and #4312. I did not replay their certificates. The supplementary crossing proof constructs its own functionals, using the finite test of [Shmalo, Proposition 4.1](https://github.com/yspennstate/ising3d-eta-bounds/blob/a7131c3488b983094ef9381d8121e63a23334d7a/main.tex) with a different lattice restriction. I do not assume the bootstrap island or its spectrum restrictions. The B3 and B6 issue records #4785 and #5389 concern rotational error and anisotropic comparison respectively. I use the rotation principle of Qiu with the proof specified in [profiles.md](profiles.md) and work only with the isotropic model.

**Heuristic and failed routes.** Inferring convergence just from a two-sided power sandwich would allow different subsequential logarithmic slopes. Trying to sum the FK bound with one endpoint fixed lost a power of the susceptibility. This motivated (K4). Estimating the increase of an inner bond under pinning by bounding the two derivatives separately loses short-distance contributions. The last line of (A2) controls their difference. Trying to transport probes directly through modified couplings fails the intact-region hypothesis, so (C10) uses detours. A preliminary cluster-size lower bound with a small prefactor could not be extended to arbitrary multiples at the thermal cutoff by simply changing scale, since that prefactor depends on the range of radii. Section I3 and T5 handle this by plane sums. An initial attempt at the strict magnetization bound via deterministic deletion along a long cluster lacked a uniform cost for thin paths. The proof in (S1) uses information at many annuli and the integrated derivative of the fourth cumulant to address this issue.

**Refuted on finite induced subgraphs.** A possible shortcut through this last argument was to bound a product moment of two correlations after deleting the same marked cluster by a constant times their separate means. The [ladder example, S4](strict.md) gives an exponentially increasing ratio even at fixed coupling. It leaves the corresponding question for the full critical lattice open.


**Refuted on finite induced subgraphs.** In [the mirror example](excursion.md) the decrease in the probability of a two-vacuum component reaching a plane under deletion of a single reflected pair of sites can exceed the corresponding decrease in reflected correlation by an arbitrarily large factor. This holds at any fixed positive finite coupling in the one-sided deletion geometry. The original estimate for the probability itself survives. The failure concerns a possible improvement of the predictor argument, independent of the proof of the logarithmic limits.

