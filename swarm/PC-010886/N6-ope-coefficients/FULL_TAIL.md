# When the original witnesses fail on a relaxed spectrum

**Refuted (computer-assisted, certified).** The two functionals in [base_e.json](certificates/base_e.json) would both fail full conformal block positivity if the other odd scalar threshold were simply lowered to $5/2$. Both also fail on some new identical-pair blocks with only $\epsilon\times\epsilon$ coupling. This is a countertest for these specific witnesses. [ALL_ODD.md](ALL_ODD.md) gives other witnesses that work with the new spectra. This test is independent of the N1 proof.

**Computer-assisted (certified).** Run `python3 -B -S full_tail.py`. Use the fixed rational external point $x=.518148806$, $y=1.41262528$ in the original certificate boxes. The numbers are convenient test coordinates. The claim assumes no CFT with those precise dimensions. Divide each functional by its largest absolute entry, take unit leading radial weight in the convention of [NOTES.md](NOTES.md), and divide the evaluated block by the positive factor $(4r_*)^D$. Here are closed enclosures in units of $10^{-12}$ for the **infinite** series.

| Exchange | Lower-$u$ functional | Upper-$u$ functional |
|---|---|---|
| Unequal pair, $D=5/2$, spin 0 | $[-2480688176,-2480688175]$ | $[-11442290543,-11442290542]$ |
| $\epsilon$ pair alone, $D=1$, spin 0 | $[-21372638,-21372637]$ | $[-304971931,-304971930]$ |
| $\epsilon$ pair alone, $D=4$, spin 2 | $[-270770873,-270770872]$ | $[-617604580,-617604579]$ |

See [full_tail.log](full_tail.log). The extra exchanges are outside the spectra to which the original rows were applied. The negative entries are far larger in magnitude than the entire possible change due to the tail.

## Absolute estimate from the Casimir recurrence

**Proved.** For clarity, here is a way of bounding the complete infinite sum that allows either sign at each omitted level. Use the recurrence in [NOTES.md](NOTES.md), “Exact individual block inputs”. For the angular polynomial
$$
 V_n(\eta)=\sum_j B_{n,j} P_j(\eta)
$$
let $s_n$ be its $L^2([-1,1],d\eta/2)$ norm. We only need the three examples in the table, with $d=y-x$ for the unequal pair and $d=0$ for the other two. Then $s_0\le1$ and $s_1\le2d^2/D$, directly from the first level. For $n\ge2$ in these examples,
$$
 m_n=n(2D+n-3)-\ell(\ell+1)>0.
$$
The diagonal Casimir multiplier at this level has all eigenvalues $m_n+j(j+1)\ge m_n$ in an orthogonal basis. Write $p=n-k$. Then
$$
 s_n\ \le\ \frac4{m_n}
 \sum_{k=1}^n\left[k d^2+
 {\bf1}_{2\mid k}\big(\tfrac32(D+p)+\ell+p+1\big)\right]s_p. \tag{1}
$$
Indeed $|T_k|\le1$ and $\sqrt{1-\eta^2}\,|U_{k-1}|\le1$ by their sine and cosine formulas. For the derivative term integrate by parts in the Legendre differential equation to get
$$
 \|\sqrt{1-\eta^2}\,\partial_\eta V_p\|_2^2
 =\sum_j \frac{j(j+1)}{2j+1}|B_{p,j}|^2
 \ \le\ (\ell+p+1)^2s_p^2.
$$
Here the largest spin at level $p$ is at most $\ell+p$. The triangle inequality gives (1).

**Proved.** Evaluate (1) as an upper estimate $a_n$ recursively through $n=7$, starting with $1,2d^2/D$. Take $C=\max_{0\le n\le7}a_n/2^n$. To see that $s_n\le C2^n$ at all subsequent levels, the sufficient inequality is
$$
 m_n\ \ge\ 8d^2+2(D+n)+\tfrac43(\ell+n+1).
$$
This uses $\sum_{k\ge1} k/2^k=2$ and $\sum_{k\ge1,\,2\mid k}2^{-k}=1/3$. The script checks nonnegative slack at 8 and positive first difference there. The second difference of the slack is 2. Finally Cauchy-Schwarz gives
$$
 \sum_j |B_{n,j}|\le
 \sqrt{\sum_{j=0}^{\ell+n}(2j+1)}\,s_n
 \le(\ell+n+1)C2^n.
$$
This avoids making any assumption about positivity or actual occurrence of a generic hypothetical exchange.

## Bounding the differentiated tail

**Proved.** Regard the two variables $a,b$ in [NOTES.md](NOTES.md) as independent complex variables in the closed disks $|a|,|b|\le1/10$. Here $z=(1+a)/2$ and its partner have modulus at most $11/20$. The map $\rho(z)=(1-\sqrt{1-z})^2/z$ has nonnegative series coefficients, so $|\rho|\le\rho(11/20)<1/5$. The latter inequality and $r_*=\rho(1/2)>1/6$ follow by substituting into $z=4\rho/(1+\rho)^2$. The analytic powers are those continued from the positive center. The disks avoid zero and the branch cut. In the Legendre Fourier formula of the notes, the coefficients are positive and sum to 1. Each product of radial powers at energy $E=D+n$ has exponents $(E\pm m)/2\ge0$ with $|m|\le j$. Thus after removing $(4r_*)^D$, every state at level $n$, including the external leg of exponent $h$, is bounded there by
$$ (6/5)^{\lceil D\rceil}(11/10)^{\lceil2h\rceil} 5^{-n} . $$
This applies also to the reversed ordering or after simultaneous sign reversal of $a,b$.

**Proved.** For normalized Taylor functionals let $M$ be the sum of the absolute values of their entries weighted by $10^{i+j}$ on coefficient $(i,j)$. Use $C',F$ together for the unequal pair, or $B$ alone for the other cases, in the notation of the notes. The preceding bounds give uniform convergence and allow the two-variable Cauchy estimate on each coefficient. With $b_0=2/5$, the absolute error from ignoring levels above $K$ is at most
$$
 M C (6/5)^{\lceil D\rceil}(11/10)^{\lceil2h\rceil}
 b_0^{K+1}
 \left(\frac{\ell+K+2}{1-b_0}+\frac{b_0}{(1-b_0)^2}\right).
$$
This sums the series with the linear factor $\ell+n+1$ exactly. In the implementation both the finite evaluation and $M$ use the integer vector before the final common normalization.

**Computer-assisted (certified).** [full_tail.py](full_tail.py) sets $K=80$. For the finite part it calls [audit_exact.py](audit_exact.py), using the rational two-variable Fourier recurrence of [audit_pde.py](audit_pde.py) and the outward $2^{-640}$ matrix bounds. The formulas and the propagation of the matrix errors are in [NOTES.md](NOTES.md), “Independent diagnostics”. This time it never needs to enclose the external leading exponential, which has been divided out. All six normalized tail bounds are below $10^{-18}$. The final comparison uses the outward finite interval enlarged by the displayed absolute error, with rational arithmetic throughout.

**Checks.** [test_full_tail.py](test_full_tail.py) makes 85 exact checks on the angular estimates through level 16, including a dimension close to $1/2$. **Numerical.** It tests the auxiliary Chebyshev and disk bounds and compares six independent longer sums against the error bounds at a lower truncation. The original numerical tests at levels 16, 28 and 52 are in [past_tail.log](search/two_levels/past_tail.log).

## Rejected order-47 trial at the original spectrum

**Refuted (computer-assisted, certified).** The order-47 trial [rejected47.json](diagnostics/rejected47.json) also fails for infinite conformal blocks. It was a candidate for the N1 branch. This countertest uses the same corner, normalization, dimensions $D=\ell+1$ and coupling ratios $w=q/p$ with $p=1$ as [the finite calculation](test_cancel.log) in [NOTES.md](NOTES.md). In particular $(x,y)=(.518144,1.41257)$. Run `python3 -B -S full_cancel.py`. The following are the [closed enclosures](full_cancel.log) in units of $10^{-20}$.

| Spin | $w$ | Last level | Infinite value in units of $10^{-20}$ |
|---|---|---|---|
| 16 | $27/4$ | 192 | $[-60360144,-60360143]$ |
| 20 | $1$ | 192 | $[-1061842359765,-1061842359764]$ |
| 24 | $0$ | 196 | $[-268052082483069,-268052082483068]$ |

**Proved.** In (1) one must now retain the lower spin bound. At level $n$ the minimum allowed angular momentum is $j_*=\max(\ell-n,0)$ at the even levels used here. Invert the diagonal operator on that support, projecting the right side orthogonally if necessary. Replace $m_n$ by
$$
 m'_n=n(2D+n-3)+j_*(j_*+1)-\ell(\ell+1).
$$
For $2\le n\le\ell$ this is $2n(n-1)>0$ at $D=\ell+1$. At greater $n$ it is positive and increasing. The source at every odd level vanishes because $d=0$. Use only preceding even levels in (1). Compute the majorants through $n=\ell+2$, and start the induction for $C2^n$ at $n=\ell+4$ where $j_*=0$. The second difference test applies above this threshold. The script uses $3m'_n-6(D+n)-4(\ell+n+1)$ as slack, which is three times the sufficient inequality. The Cauchy and geometric estimates then apply exactly as before, using the three columns $A,wC,w^2 B$ at exponents $x,(x+y)/2,y$. They are all below $3/2$, so use the common exponent 3 on $11/10$. The implemented loop chooses a multiple of four for $K$ until the normalized absolute tail bound is at most $10^{-25}$.

**Computer-assisted (certified).** The finite sums in [full_cancel.py](full_cancel.py) are interval evaluations by the independent Fourier method of [audit_exact.py](audit_exact.py). Every triangular pivot used at positive even levels is checked to be nonzero. This check addresses a specific issue with using a finite-sum failure to draw a conclusion about a whole block. Even a small negative finite value could in principle be outweighed by its own positive tail. In these three cases the absolute estimate and the longer interval calculations show that the infinite value remains strictly negative.

**Checks.** [test_full_cancel.py](test_full_cancel.py) verifies the angular norm and lower spin support against 45 exact levels in the three examples. **Numerical.** It also evaluates the three signs through level 104 and compares them with the independent intervals at level 72. See [the output](test_full_cancel.log).
