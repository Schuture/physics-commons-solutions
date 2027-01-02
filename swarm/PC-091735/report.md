**Proved.** The answer to I38 is yes. The supplied referee proof already suffices. I verified its argument independently and found no mathematical gap. I would withhold this as an open problem and have the proof reviewed for publication. This is an AI-generated research manuscript, with no claim of peer review or of priority over the supplied argument.

# A volume law across every macroscopic cut of a quantum spin glass

## Statement and reading guide

**Proved, Theorem 1.1.** Let $n=N$ and use exactly $n^{-1/2}$ times independent standard real Gaussians on all nine Pauli words on every pair. Put $m=\min(|A|,|A^c|)$, $c=m/n$. Multiply the terms internal to the two sides by $t$, leaving the crossing terms unchanged. For this Hamiltonian or its negative, let $E_A(t)$ be its minimum eigenvalue and $e_A(t)$ its minimum over products of the two sides. Each factor may have arbitrary internal entanglement.

With probability at least $1-C\exp(-\kappa n)$ for absolute positive $C,\kappa$, **the same realization** satisfies the following for every nontrivial cut, every $0\le t\le1$, either sign, every $\delta\ge0$ and every state $\rho$ with mean energy at most $E_A(t)+\delta n$.

$$
e_A(t)-E_A(t)\ge g c^{3/2}n,\qquad
\min\{E_{\rm R}^\infty(\rho), E_{\rm F}(\rho), 2E_{\rm sq}(\rho)\}
\ge n\,\frac{(g c^{3/2}-\delta)_+^2}{18000^2\ln2}.
$$

Here $g=10^{-57}$ for $t=1$, and $g=10^{-85}$ works for the entire path. The entanglement measures are regularized relative entropy of entanglement, entanglement of formation and squashed entanglement, in bits. The same lower bound holds for regularized formation and, for pure states, every Rényi entropy of order $0\le\alpha\le1$, including von Neumann entropy. Thus for $m\ge c_0n$ use $c_0$ in the formula. At $c_0=1/2$ only even sizes have such cuts.

One admissible pair for the original question is
$$
\delta=\frac{10^{-57}}{6\sqrt3},\qquad
s=\frac{\delta^2}{18000^2\ln2}.
$$
**Numerical values** are about $9.6225\times10^{-59}$ and $4.1229\times10^{-125}$. They quantify existence only. None of the probability estimates indicate practicality at those constants.

**Explicit failure bound, proved.** For full strength at $n\ge10^{66}$, failure is bounded by $\exp(-10^{-61}n)$ for all sizes of cuts, and by $\exp(-n)$ if one only requests balanced cuts. For the joint full-strength and path assertions one may use $n\ge10^{94}$ and the respective bounds $\exp(-10^{-89}n)$ and $\exp(-n)$. These are sufficient sizes from a worst-case union bound.

**Proof guide.** Start with the [eight-page proof](core.pdf) or its [LaTeX source](core.tex). It specializes the stronger two-spin argument to avoid any higher-order machinery. See [the manuscript](proofs.pdf) or [its source](proofs.tex). For the shortest check of the original assertion read §17, using the Gaussian rotation inequality in §3. For the explicit stronger result read §§2–5. The order-two specialization in §5 replaces the more technical Taylor bound of §3. The mixed-state conclusions use §§8 and 12. The other extensions are independent of the verdict. In particular no result about circuits, localization on small cuts, numerics, or spin-glass energy limits is needed for the target.

My strongest goals after verification were to settle the cut and entropy powers, characterize the allowed energy windows, handle non-pure inputs and all fixed interaction orders, and determine the tensor-network consequences quantitatively. The minimum milestones were S1, S2 and S3. **All three are proved.**

| Milestone | Precise gain over the requested conclusion | Proof |
|---|---|---|
| S1 | The gap at crossing only is $\Theta(m\sqrt{m/n})$ down to a single spin. In particular the uniformity covers arbitrary changes of a bisection. | §§4–5, 9–10, 15 |
| S2 | One event handles all cuts, the entire closed path and both signs, with no perturbation expansion in $t$. | §§4–5, 17 |
| S3 | One can take $f(u)=18000\sqrt{u\ln 2}$, with zero additive error. The square-root power is sharp, even for this ensemble on macroscopic cuts. | §§2, 5, 7 |

## Independent verification of the inputs

**Verified.** The rightmost column below describes the check. The detailed derivations with the referee's original constants are in §17. R numbers refer to the supplied proof. These labels all mean **correct**.

| Step | Status | Independent check |
|---|---|---|
| R1 | Correct | The signed matrix acts on the vector of one-site Pauli actions, of squared norm $3n$. A single norm event covers the path. The balanced crossing rectangle has at least $2n^2/9$ independent entries and a chi-square tail at speed $n^2$. |
| R2 | Correct | Truncating a linear sign field discards at most half its squared mean. The diagonal blocks vanish, including for the internal terms of the conditionally independent signs. |
| R3 | Correct | Closed cells in Bloch means suffice. Select internal near-minima from deterministic countable dense lists. The crossing error uses the signed rectangular norm twice. |
| R4 | Correct | With little polarization, the energy forces a negative internal contribution on an eligible side. A random split and frames retain a factor $1/18$. Commuting sine controls have both a response and bounded one-flip variation. |
| R5 | Correct | Use an **uncentered** second moment. Failure puts the measured string near a subspace of dimension at most $m/1000$. The resulting sets of size at most $2^{m/10}$ in both bases violate the mutually unbiased overlap bound even at $m=1$. |
| R6 | Correct | The support function is measurable by contraction and rational approximation before projection. The feasible set and its generator are fixed before the reserved entries. |
| R7 | Correct | Only two axes per spin flip. The fourth-moment bound controls the norm of the vector Taylor remainder, and the signed matrix norm gives $O(u^2 n)$ in energy. |
| R8 | Correct | The controlled generator commutes off its own active site. The reserved derivative uses the full second moment $R$ on the opposite side. |
| R9 | Correct | Average the two shifts at $G,-G$. The projected constraint $W=WP$ bounds the conditional Lipschitz constant independently of $n$. |
| R10 | Correct | Evaluate at the Gaussian test. Its value is a nonnegative quadratic form with linear mean and bounded variance. Markov for feasibility and Chebyshev for response suffice. The optimized lower tail then has speed $n^2$. |
| R11 | Correct | Integrate conditional failure per eligible label before intersecting common events or selecting a winner. No independence between labels is required. Both minima are Lipschitz along the grid. |
| R12 | Correct | Conditional on the ordered sampling history, the next index and axis are independent of the other record. Holevo and the chain rule charge at most the cut entropy. |
| R13 | Correct | For each fixed measured set, ignoring its outcomes preserves both untouched internal means. Terms touching it cost at most $9L\sqrt{ln}$ for $l$ measured sites. |
| R14 | Correct | The signed crossing field has square sum at most $9L^2|B|$. Conditional binary Pinsker and Cauchy–Schwarz give the claimed fourth-root error, including $S=0$. |
| Consequences | Correct | Jensen for formation, the Gibbs bound, the compactness and concentration subsequence test, the min-entropy counterexample, the crossing-only frame calculation and the recursive tree implication are rederived. |

**The two central checks.** On balanced cuts the logarithm of the union bound for the conditional tests is bounded above by
$$
-c_5 n^2+n\ln2+3n\ln(1+2/\epsilon)+\ln|\mathrm{grid}|.
$$
Both mesh choices are constants here. In the stronger proof a list only on the smaller side costs $O(m\ln(en/m))$ in log cardinality, against a conditional failure exponent $\Omega(mn)$. Thus one avoids needing a speed-$n$ rate constant exceeding $\ln2$ for an adaptive winner. The measured rounding in §17 loses at most $30Ln(S/n)^{1/4}$ in total energy. All absolute values that could discard the signs of the individual edges are taken **after** the requisite matrix contractions. The resulting error per spin vanishes with entropy density. For the referee's parameters the balanced pair is numerically about $2.0411\times10^{-74}$ and $1.3393\times10^{-306}$.

**Numerical.** The supplied script and both arXiv scan stages reproduced their saved outputs. My independent implementation uses incoming-string Pauli phases and reduced eigenvalues, and checks the response on new instances with nonzero controlled signal. The supplied singlet-pair control example has vanishing response because the partners are in the same parts of the control partition. This limits that diagnostic. No repair of the proof is required. The earlier idea file's small numerical table gives no seeds. I verified its cut counts and used fresh draws as well as the specified referee seeds. Subjective publication probabilities in a review are outside the mathematical verdict.

## Stronger results and boundaries

All affirmative mathematical claims below are **proved** in the indicated sections. Refutations are by explicit families. Constants in order estimates can depend on the fixed model. Bounds uniform in all sizes of cuts mean one event for each system size.

### Energy and entropy near the cut-product threshold

* **Deterministic witness, §§2 and 6.** For any symmetric site-axis matrix $M$ with zero on-site blocks and norm $\le L$, and any partition into blocks, take the minimum $e$ over block products. Independently measure a uniform Pauli at each spin, retaining axis and sign. With $P_\rho$ the record law and any block-separable $\omega$,
  $$(e-\operatorname{Tr}H\rho)_+\le900L\sqrt{nD(P_\rho\Vert P_\omega)},$$
  where $D$ is in nats. A Gaussian tilt implements local filters. The Pauli anticommutator makes the linear bias scalar, so it can be averaged exactly. This compares **total energies**, including internal interactions. A dephased Schmidt comparison gives S3. Disjoint copies and one-way measurement inequalities give the mixed-state versions.
* **Threshold and sharp power, §§7–9.** Put $\Delta_A=(e_A(1)-E_0)/n$ and $d_*=\liminf_n\mathbb E\min_{m\ge c_0n}\Delta_A$. For fixed pure-state orders $0\le\alpha\le1$ the simultaneous law holds exactly for $0\le\delta<d_*$ in the original model. It fails even at equality, along a subsequence with high probability. This is a variational characterization with explicit lower bounds. I have not evaluated $d_*$ or proved convergence of this sequence. On any macroscopic cut, at mean energy at most $e_A(t)-vn$ for sufficiently small fixed $v>0$, the minimum pure-state entropy per spin lies between $C_1 v^2$ and $C_2 v^2\ln(e/v)$ at orders two and three of the interaction, uniformly over Rényi orders $[0,1]$. A second independent cosine control makes the trial phase covariance independent of the controlling string. Truncation gives the matching power even for log rank.
* **Rényi transition, §§8 and 12.** Write $\Delta=(e_A(t)-E_A(t))/n\ge d_0>0$. For fixed $1<\alpha\le\infty$ and $\delta>0$ with $\ln^+(1/\delta)=o(n)$ the exact asymptotic minimum under the mean constraint is
  $$\frac{\alpha}{\alpha-1}\log_2^+(\Delta/\delta)+o(1),$$
  with prefactor one at infinity. This also holds for minimization of either mixed marginal entropy or of the pure-state convex roof. For $0\le\delta/\Delta\le q_0<1$ and arbitrary orders above one the scale is the minimum of $n$ and the displayed leading term, interpreting zero slack by continuity of the capped expression. **Refuted** for fixed positive mean slack is an extensive lower bound for any fixed order above one. A phase superposition of a ground vector and a cut optimizer gives the obstruction.
* **Spectral support, §§8 and 12.** Every state supported below the cut-product minimum by a fixed density has extensive marginal min-entropy, with an exponentially small overlap probability against vectors of sufficiently small exponential Schmidt rank. At orders two and three the exponent for the maximum product overlap probability below $e_A-vn$ is at least $b n v^2-O(1)$ and, on Gaussian macroscopic cuts, at most $C(nv^2\ln(e/v)+\ln^2 n)$ for $n^{-2}\le v\le v_0$. One round of independent Pauli measurements separates low spectral inputs from mixtures of products across varying cuts with exponentially small errors. Calibration requires an energy threshold. For merely a mean bound inside the test window the acceptance guarantee is a positive constant. At fixed inverse temperature $\beta>(\ln2)/d_0$ the Gibbs state has extensive regularized relative entropy of entanglement and extensive marginal min-entropy. Marginal entropy alone does not certify mixed-state entanglement.

### Dependence on the cut and the interactions

* **Higher order, §§3–7.** Add to any fixed regular background a full independent Gaussian component of order $k\ge2$ with fixed scale $a n^{-(k-1)/2}$, $a>0$, on every support and all $3^k$ axes. The maximum order is fixed. Regularity means the ordered, symmetric, zero-on-repeated-sites tensor at each order $q$ has real injective norm $\le L_0n^{1-q/2}$. Independent random backgrounds are allowed on that event. This covers unequal variances uniformly bounded at the stated scales and bounded below on top. The simultaneous path gap is at least $b_*c^{3/2}n$ with exponentially high probability. The deterministic entropy-to-gain power is $1/(1+r)$, where $r$ is the largest smaller-side count in any crossing word, so it is at least $1/(1+\lfloor k/2\rfloor)$. Sharpness beyond $r=1$ remains open here. **Refuted** is an unconditional extension to arbitrary Gaussian local interactions. All-$Z$ words admit a computational-basis ground vector.
* **Cut-size exponents, §9.** For independent homogeneous Gaussian models with variance $a_q^2 n^{1-q}$ at order $q$, $a_k>0$, set $W=\sqrt{\ln(en/m)}$. Given any fixed polynomial failure power, with that probability guarantee simultaneously for all $m\ge1$ and both edges at full coupling, the gap is at least $b m/W$ and at excess $\le b m/(2W)$ the entropy of formation and its regularization are at least $b'm/W^6$, improved to $b'm/W^3$ at order two. Constants can depend on the tail power. Thus
  $$b c_0/\sqrt{\ln(e/c_0)}\le d_*\le C c_0.$$
  At half the lower threshold or less the optimal guaranteed entropy density is between $b'c_0/\ln^3(e/c_0)$ and $c_0$, with log power $3/2$ in the lower bound at order two. Both exponents in $c_0$ are one up to logarithms. Ground-space mixtures have depth $n$. At small positive excess density $x$ depth is at least $n(1-Cx\sqrt{\ln(e/x)})$, matching the power from removing spins.
* **Crossing only and interpolation, §10.** For the original two-spin ensemble put $v=t+\sqrt c$ and $G=e_A(t)-E_A(t)$. Uniformly with any prescribed polynomial failure power,
  $$bmv/(1+vW)\le G\le Cmv.$$
  For $vW$ bounded and any fixed $0<\lambda<1$ the minimum von Neumann entropy at mean at most $E_A(t)+\lambda G$ has order $mv^2\ln(e/v)$, including mixed-state formation and its regularization. At $t=0$ this is $\Theta((m^2/n)\ln(en/m))$, even at $m=1$. **Refuted** is the corresponding upper bound for exact ground vectors. For even $n$ at a fixed nonempty cut and fixed $t$ there is almost surely a simple ground level. Spin reversal forces a one-spin marginal to be maximally mixed.
* **Sharp near-product law for crossing only, Theorem 15.3.** For any fixed $0<\lambda<1$, all cuts and every $0<d\le(1-\lambda)G$ at $t=0$, the minimum pure-state entropy at mean at most $e_A(0)-d$ has order $(d^2/m)\ln(\mathrm e+m/d)$. This holds even for arbitrarily fast vanishing $d$, also for minimum mixed-state formation and its regularization. The lower bound includes $d=G$. A conditional relative entropy estimate using the logarithmic mean supplies the logarithm, and a two-flip trial vector covers improvements too small for a uniform net of angles.
* **Disorder and dilution, §11.** For independent centered pure-order coefficients with variance $n^{1-k}$ and the scaled Lindeberg condition in §11, the expected minimum gap density over any deterministic list of cuts differs from the Gaussian one by $o(1)$, and concentrates. This gives the same von Neumann threshold and a positive window for the whole path on all macroscopic cuts with probability tending to one. This includes every fixed i.i.d. centered unit-variance law after rescaling. For Bernoulli dilution, per support or per word, and an i.i.d. centered unit-variance amplitude divided by $\sqrt{p_n n^{k-1}}$, the property **for each fixed fraction** $c_0>0$ holds iff $p_n n^{k-1}\to\infty$. Along a bounded-degree subsequence isolated spins give a product cut for some fixed positive fraction. For one prescribed fraction, e.g. $1/3$, sufficiently large constant degree already suffices.

### Beyond the cut-product comparison

Here the benchmark is the optimum $e_1$ over individual-spin products. A gain means a decrease of energy relative to this benchmark. The following apply in particular to the original model.

| Quantifier | Proved result | Location |
|---|---|---|
| Tree or variable-order open-boundary MPS, maximum edge entropy $\le zn$, $1/n\le z\le1$ | Gain per spin $\le C\sqrt z\ln^{3/2}(e/z)$. For fixed small $z$, a single vector of bond dimension $\le2^{zn}$ on every tree and in every ordering gains $\ge b\sqrt{z/\ln(e/z)}$ per spin. Thus subexponential bond gives $o(n)$ gain. | §13, fixed Gaussian orders. The subexponential comparison extends to the Lindeberg setting. |
| Original two-spin model with maximum tree edge or chain prefix entropy $w$ bits | For $1\le w\le n$ the optimal total gain is $\Theta(\sqrt{nw\ln(en/w)})$ on trees and $\Theta(\sqrt{nw})$ on chains. These orders hold for bond at most $2^w$ when $w\ge K\ln^2 n$. | Theorem 15.1, with lower bounds on the gain at every fixed homogeneous Gaussian order |
| Small bond dimension in the original model | For fixed $\chi\ge2$ both optimal gains are $\Theta(\ln n)$. At $\chi=n^{a+o(1)}\ge2$ they are $n^{\min(a,1/2)+o(1)}$. Rank one gives no gain. | Theorem 15.2, allowing disorder-dependent order or tree |
| Products of arbitrary blocks of size $\le b$ | The optimal total gain is $\Theta(b+\ln n)$ simultaneously for $2\le b\le n$. For a fixed partition the upper bound is $Cb$, sharp for consecutive equal-sized blocks up to a final remainder for every $b\ge2$. | §14, homogeneous Gaussian models |
| Unrestricted one- and two-qubit gates, all-zero input, width $M\ge n$ with discardable extra qubits | For any sufficiently small fixed gain density the optimal size is $\Theta(n^2/\ln n)$, and depth $\Theta(\ln n+n^2/(M\ln n))$, attained together, even at width $n$. The gates may depend on the instance. | §16, every fixed pure Gaussian order. The lower bound uses the preprint result identified below. The construction also handles homogeneous mixtures. |

For the sharper tree bounds, a preliminary local measurement controls the part of the energy predictable from earlier outcomes. The remaining term is bounded using the entropy drop and the logarithmic mean of two excitation costs. Chain prefixes permit a single information budget across many length scales. In the construction, commuting rotations at several nested scales share the entropy cap differently for a tree and a chain. At small bond dimension the rank constraint is stronger. Measuring and replacing one spin preserves all rank bounds. Optimizing the gain minus a logarithmic penalty on the total polarization deficit quantifies the resulting improvement.

These circuit bounds address a fixed small advantage over site products. They give neither efficient optimization over the disorder nor preparation of a state in the near-ground window. The exponential tree bond requirement **in** that window also follows immediately from a balanced edge and Theorem 1.1. A graph separator with product of dimensions $D$ is subject to the same $\log_2 D$ entropy bound on its cut.

## What to scrutinize

**Weakest step of the main proof.** The conditional lower tail is where adaptivity could invalidate a proof. The reserved Gaussian rectangle depends on the label, and the optimizing representative for the unreserved problem depends on the revealed data. For one label the axis on the smaller side is fixed before conditioning. All coefficients perpendicular to it on the chosen supports are independent of the optimizer. The later selection of the responding rows uses the unreserved data. The uniform estimate applies to the corresponding supremum without conditioning on the full norm or the energy of the winning label. The separate balanced proof in §17 chooses both side representatives before seeing any crossing entries. These give two checks of the conditioning issue.

**Most delicate extension.** The passage from bounds on expectations of commuting local fields to root mean square control for arbitrary vectors in §9 is technically the least routine step, especially at order above two. The proof localizes with smooth functions of the large one-flip variations, completes the sum of squares, and bounds the double commutators using both ends of the mixed finite differences. Using just a bound on the mean field here would leave a gap. The two-spin argument uses a separate fourth-moment bound. The small-cut improvement is unnecessary for the positive fixed-fraction theorem.

## Public literature screen and quantitative comparison

**Bibliographic findings, checked against primary texts.** The nearest public theorem I located is Jean-Christophe Mourrat, [*Extensive entanglement depth in the quantum two-spin glass*, v1](https://arxiv.org/pdf/2612.48408v1), Theorems 1.1, 1.2 and Corollary 1.3. The paper is dated 30 December 2026. Its Hamiltonian is $\sqrt{2n/(n-1)}$ times ours. In those units Proposition 3.4, equation (3.9), improves each site product by $n/(256\cdot24^3)$, and Theorem 1.2 bounds the block gain by $36n\sqrt{(b/n)\ln(en/b)}$ with probability at least $1-2(b/(en))^b$. The depth corollary permits two large internally entangled factors. GHZ also illustrates why even full depth by itself implies no volume law. Here one excludes **every** such macroscopic split, gives quantitative entropy even near the product threshold and obtains the simultaneous $\Theta(b+\ln n)$ law for the separate block problem. The use of commuting rotations owes a direct debt to that paper.

Omar Al-Ghattas, David Gamarnik and Bobak T. Kiani, [*Beyond Light Cones*, v2](https://arxiv.org/pdf/2610.02166v2), Theorem 1.2(ii) and Corollary 1.6, use the multiplier $n^{(k-1)/2}/\sqrt{\binom nk}$, equal to $\sqrt{2/(n-1)}$ at order two. Their no-leading-gain condition for variable-order open MPS is $\chi^2\ln(n\chi)=o(n)$. Part (i) for $\chi^2\ln(n\chi)\le Ln$ needs sufficiently large fixed order depending on $L$. Here $\ln\chi=o(n)$ suffices for comparison to site products at every fixed order even for trees, with matched powers as $\ln\chi/n$ decreases. At order two we obtain sharp orders in the regimes of Theorems 15.1 and 15.2. Their classification covers many other families. Their Corollary 1.3 with Theorem 1.2(ii) is used for the gate lower bound. Section 16 treats all fixed orders, width down to $n$ and concurrent depth.

Other comparisons and external inputs are as follows.

* [Kim and Kuwahara, Theorem 1](https://arxiv.org/pdf/2611.26430v1), prove a ground-state volume law at a prescribed cut of an engineered model. [Schindler et al., PRL 129, 220401, Fig. 3](https://doi.org/10.1103/PhysRevLett.129.220401), give variational evidence for a second Rényi law in a different glass with fields. See also the [preprint](https://arxiv.org/pdf/2204.02923).
* [Brandão and Harrow, Theorem 6 and Corollary 7](https://arxiv.org/pdf/1310.0017v2), use local conditioning. The displayed average-edge error has a block-size term constant at a bisection. The present signed estimates work at extensive scale for the inverse-square-root couplings. For foundational energy witnesses see [Dowling, Doherty and Bartlett](https://arxiv.org/abs/quant-ph/0408086).
* The earlier [Anschuetz, Gamarnik and Kiani preprint 2309.11709](https://arxiv.org/abs/2309.11709) is withdrawn and was excluded as evidence. The site-product limit and comparison literature includes [Anschuetz, Gamarnik and Kiani, Theorems 4 and 6](https://arxiv.org/pdf/2404.07231v2), [journal version](https://doi.org/10.1007/s00220-025-05412-4), [Bhattacharya, Theorem 1](https://arxiv.org/pdf/2609.20431v1), and [Al-Ghattas and Gamarnik, Lemmas 25–27](https://arxiv.org/pdf/2607.14384v2). The distribution comparison here also treats the minimum over cuts of a **difference** involving two freely entangled factors.
* For data processing and Holevo see [Preskill, chapter 10](https://arxiv.org/pdf/1604.07450v5). For squashed entanglement I used [Li and Winter, Theorem 2](https://arxiv.org/pdf/1210.3181), cross-checked against [Berta and Tomamichel, Theorem 5, equation (56)](https://doi.org/10.1007/s00220-023-04920-5). See also [Bullock, Brennen and O'Leary](https://arxiv.org/abs/quant-ph/0402051) on time reversal and [Yoshida](https://doi.org/10.1016/0375-9601(90)90092-3) on product formulas. The finite auxiliary arguments needed from the last two topics are included.

**Search coverage and limits.** I reran the six-category arXiv screen and independently parsed November and December 2026 lists in quant-ph, math-ph, math.PR, math.FA, cond-mat.dis-nn, cond-mat.stat-mech, cond-mat.str-el, cond-mat.mes-hall, cs.CC, cs.IT and hep-th. The expanded scan covered 16,189 distinct IDs and 84 title-selected abstracts. See [queries and results](code/lists.txt). Additional searches used public author names and short combinations of quantum spin glass, volume law, entanglement depth, Pauli, MPS and related terms, including separate searches on tree networks and variational bounds. Direct Google Scholar queries returned HTTP 429. I used the other scholarly indexes and web searches. See [catalog output](code/catalogs.txt) and [supplementary searches](code/extras.txt). I did not locate the full simultaneous theorem in these public sources. This is a finite search with possible indexing and keyword omissions. The supplied private proof has precedence within the materials reviewed.

## Reproduction and open questions

**Numerical.** For $n=6,8,10,12$ the independent all-balanced-cut diagonalizations give median minimum entropy densities $0.20170111,0.19830648,0.17812824,0.16321733$ at the referee seed over six draws each. These agree at the precision printed by the referee. The second seed, residuals, commutator tests, measurement identities, spectral, tree, block, network and circuit checks are in [code/README.md](code/README.md) and its linked directory. No inference about the asymptotic law uses these data.

**Computer-assisted.** The interval script checks constant inequalities. [Lean 4](lean/README.md) verifies finite mixed-difference, localization, filter and covariance identities. Both support the pencil-and-paper proofs. The main theorems are outside the formalization.

From the run root, `bash submission/code/repeat_local.sh` runs the local checks and compares saved outputs, including both rebuilt PDFs and the Lean dependencies. For separate runs of the numerical scripts and PDF builds use the following commands. The code README provides the additional public search and Lean commands.

~~~sh
export PYTHONDONTWRITEBYTECODE=1
for name in diagonalize identities scales extension_checks structure_checks network_checks circuit_checks
do
    ./files/python "submission/code/$name.py" || exit 1
done
tectonic --only-cached submission/core.tex
tectonic --only-cached submission/proofs.tex
python3 check.py submission
~~~

The checker validates format only. All work remained local apart from read-only public searches and downloads. The input material was kept private.

**Next step.** For publication, independently referee §§2, 4–5 and 17 first. The most useful further mathematical step would be to determine whether $\mathbb E\min_{m\ge c_0 n}\Delta_A$ converges and evaluate the limit by a spin-glass variational formula. Other open issues here are the remaining logarithms at full coupling in the small-cut and near-product laws, optimal entropy powers beyond order three and the sparse threshold for a *specified* fraction. No hardness assertion about these questions is intended.
