# Three concrete applications

The frequency convention throughout is (1) in [Theorem L](localization.md), $f=a_{\rm cell}/\lambda_0$ and $\lambda=f^2$ for the squared energy parameter. Multiply lengths in cells by $f$ to get vacuum wavelengths. All lengths below bound **asymptotic exponential amplitude tails**, with random eigenfield-dependent prefactors. The results apply to the full pair of fields and to either sign by symmetry. Numerical checks of the constants are in [examples.py](../code/examples.py) and [its output](../data/examples.log).

## 1. Weak scalar disorder with uniform marks and a polynomial window

**Proved.** For any $\delta>0$ take $D_0$ the greatest power of two $\le\min(1,\delta)$. Run the finite selection in the [power theorem](power.md) on $D_0$. It returns $\sigma,\rho,d,F,f_c$ with
$$
 1\le\sigma\le1+D_0/4,\quad d=2^{-24}\rho^{103},\quad
 F=16\rho^{-97},\quad J=[f_c-d,f_c+d]
$$
satisfying (3). A unit corner or center convention for the voxel grid is immaterial, and we use the centered cell. Let $A=2\lceil 8\lceil\log_2(F/d)\rceil/d\rceil+1$. In each cube of side $A$ centered at $Ai$, $i\in\mathbb Z^3$, draw an independent uniform $t_i\in[0,1]$. On the central cube of side $A/4$, use
$$
        \varepsilon(r)=\sigma(r)+t_i\,\tfrac43(1+D_0/2-\sigma(r)).
$$
Everywhere else use $\sigma(r)$. This can be fabricated in the mathematical model by constant isotropic permittivities on cubes, with a grid spacing $1/(8m)$ sufficient if the returned grid uses $m$ subdivisions per axis. Random permittivities are real, frequency independent in the model, and $1\le\varepsilon\le1+D_0$. The permeability is identically one. The continuous variables specify a distribution of material values, with no requirement for infinitely many different cells in a finite sample.

This is [(F1)–(F3), Theorem D](fractional.md) with $p=1$, $w=A/2$, $V=D_0$ and the permitted sharp indicator for $\chi$. Indeed the indicator vanishes outside the concentric cube of side $A/2$. The reference has clearance $4d$, and $4d<f_c-d<f_c+d\le F-4d$ by the bound on $f_c$. The remaining hypotheses, including the crossing and the numerical bound in (F2), were checked independently of $\sigma$ in that theorem. Consequently almost surely the **entire open interval** $J^\circ$ belongs to the spectrum, its spectral subspace is pure point, every associated eigenfield has exponential decay and the uniform-in-time estimate (7) holds even with weight $\exp(\pi d |x-y|_\infty/32)$. For the last exponent use $\alpha=3\pi d/4$ in Theorem S. Individual eigenvalues do not fill an interval. Their closure does.

Here are explicit bounds and their powers as $\delta\downarrow0$. The contrast parameter in the powers is **permittivity** increment. Since $\sqrt{1+x}-1=x/(\sqrt{1+x}+1)$, using small positive index increment instead gives the same powers up to constants. These exponents follow from $\rho=D_0/1024$ at sufficiently small contrast. For arbitrary $\delta$ the middle column uses the actual returned $\rho$.

| Quantity | Value or sufficient bound | Order of that value or bound |
|:---|:---|:---|
| background period in wavelengths | $f$ | $\Theta(\delta^{-97})$ |
| spacing of independent marks in wavelengths | $Af$ | $\Theta(\delta^{-200}\log(1/\delta))$ |
| frequency width | $2d$ | $\Theta(\delta^{103})$ |
| relative frequency width | $2d/f_c$ | $\Theta(\delta^{200})$ |
| squared width $\lambda_+-\lambda_-$ | $4f_c d$ | $\Theta(\delta^{6})$ |
| Euclidean tail length in cells | $\le 8\sqrt3/(\pi d)$ | $O(\delta^{-103})$ |
| Euclidean tail length in wavelengths | $\le 8\sqrt3 f/(\pi d)$ | $O(\delta^{-200})$ |
| standard deviation on the central cube | $[1,2]\,D_0/(3\sqrt{12})$ | $\Theta(\delta)$ |
| lower bound on mean count per cell volume per unit frequency in the window | $1/(2F D_0 A^3)$ | $\Theta(\delta^{405}/\log^3(1/\delta))$ |

The last row is in the sense of measure domination on all open subintervals as in (F4), including on finite tori. The area fraction in a section can vary, but the volume fraction with random values is always $1/64$. These are sufficient disorder laws, not an identification of a critical disorder. The exponents allow enormous periods and tiny relative widths. No inference of experimental feasibility from the powers is intended.

**Proved, second law on the same background.** To have fluctuations in every conventional cell, use $\varepsilon=1+t_i(\sigma-1)$ with independent (8), one per cell, $M=1$. This time the typical component of $t_i$ has width $h=d/(4F)$, $L_0$ is given by (5) with density bound $8F/d$, and the probability of using the broad component is $1/(100 L_0^{103})$. These are of orders $\delta^{200},\delta^{-206},\delta^{21218}$ respectively, since $1/d$ dominates $\log(F/d)$. The variance of $t_i$ is
$$
       \frac{(1-p)h^2+p}{12}+\frac{p(1-p)(1-h)^2}{4}.
$$
Multiply its square root by $\sigma-1$ for the local standard deviation. This gives (7), pure point spectral subspace on the same interval, a maximum-norm tail length $\le16/d$ and the twist bound (20) by Theorem L. All positive frequencies are in the spectrum by its Section 7. This example has a particularly rare route to occupying the window. The mean density bound in the table is for the **first law**.

**Proved, independent fallback without powers.** One may omit all three parts of the power theorem and take the qualitative gap directly from PC-3620 as detailed in [the packing proof, Section 1](packing.md). In this case enumerate rational voxel patterns with $1\le\sigma\le1+D_0/4$ and rational $f_c,d,F$ satisfying the stated inequalities strictly. Seek a certificate of (3) by Section 6, (26) there, using the phase net and strict count tests. Dovetail finite search stages over all denominators, grids, Fourier sizes and precision bounds. The strict gap, voxel stability and completeness of the count tests in that proof guarantee termination. Either law of this section then works with the returned numbers. This separates the power estimate from the use of the supplied existence theorem.

## 2. A pair of smooth, finite-contrast backgrounds

**Computer-assisted (certified)** for the gaps, **proved** for the probability and localization deductions. With the explicit $\sigma=P_{n,j,c}(u)$ in the [gap certificate](../cert/certificate.md), take (8) with $M=1$, $v_i=(\sigma-1)1_i$, $s_i=1$, $F=1$ and the following parameters. $1_i$ is the indicator of the conventional unit cell at $i$. Thus the permittivity lies between one and $c$. Here $c$ is the upper permittivity, so e.g. $c=4$ allows index two. All terminating decimals in the inputs are exact.

| $(n,j,c)$ | $d$ | $J$ | width in $\lambda$ | $h=d/(4F)$ | $L_0$ | tail length in cells, max norm |
|:---|---:|:---|---:|---:|---:|---:|
| $(48,32,4)$ | $1/4000$ | $[.70835,.70965]$ | $.0018434$ | $.0000625$ | $294683091664896$ | $\le64000$ |
| $(32,21,6)$ | $1/500$ | $[.606,.618]$ | $.014688$ | $.0005$ | $7397007425536$ | $\le8000$ |

The certified gaps contain $J_{4d}$ strictly by direct comparison with the dyadic endpoints. The conventional periods at the center are $.709$ and $.612$ wavelengths. The starting test, broad probability $p=1/(100L_0^{103})$, and positive-axis spectral occupation follow exactly as above. [scales.py](../code/scales.py) also lists the more conservative physical-space bounds $64/d$.

## 3. The material used in the numerical size test

**Computer-assisted (certified)** for the deterministic spectral inputs, **proved** for the resulting statements about randomness. Use the second row above, **translate** the background to $\sigma=P_{32,21,6}(-u)$, and add centered ellipsoids with graded profile $\psi$ of Section 7 of the gap certificate. Equivalently in each cell at $i$, with $r$ relative to its center, take
$$
 r_*^2=(r_1/.32)^2+(r_2/.28)^2+(r_3/.24)^2,\qquad
 z=\min(1,\max(0,(1-r_*)/.35)),\qquad \psi=z^3(10-15z+6z^2),
$$
$$
          \varepsilon(i+r)=\sigma(r)+8 e_i t_i\psi(r)
$$
with independent $e_i\sim{\rm Bernoulli}(p)$, $t_i\sim{\rm Unif}[0,1]$. This is bounded between one and fourteen. This particular structure has **weak random fluctuations in rms at small $p$**, with local standard deviation $8\psi\sqrt{p/3-p^2/4}$, but its overall contrast is much higher than in Section 1.

For **every $p>0$** the whole interval $J$ belongs almost surely to the positive spectrum. At fixed $f$ the [certified ninth-band traversal](../cert/certificate.md) gives a common amplitude in $[0,8]$ and a Bloch eigenfield at $f$. On a large cube with every cell active and every amplitude within $\eta$ of that value, multiply the Bloch field by a smooth cutoff equal to one in a concentric cube of half side, vanishing near the outer faces, with gradient $O(1/P)$ for side $P$. Its energy grows like $P^3$ before normalization by periodicity of the energy density, and the relative residual for (1) is $O(\eta+P^{-1})$ by the product rule and bounded weights. Each finite amplitude event has positive probability and independent distant translates. Take growing cubes and shrink the tolerances, then use a countable dense subset and closedness of the spectrum. This proves the assertion and gives the positive-density-in-a-fixed-interval trial argument following (20). It uses no assumption of continuity of the microscopic fields at material changes.

For $0<p\le10^{-21}$ Theorem S proves exponential dynamical localization in its stated sense on $J^\circ$. Indeed $A=F=1$, $w=.64$, $q=.09$, $V=8$, $d=.002$. In (F2),
$$
 H_*<105,\qquad 10^8<D_*<1.02\cdot10^9,\qquad B_*^s=2000^{3/4}<300.
$$
Use $3.14<\pi<22/7$. Also $1-x>.013$ by $e^u\ge1+u$, so the bracket is below $2.2\cdot10^7$. The other exponential factor is at most one. Thus
$$
 \Lambda\le16(1.02\cdot10^9)\,300(2.2\cdot10^7)p
       \le .107712<1/8 .
$$
In particular the Euclidean tail length is below 2206 cells or 1364 wavelengths throughout this interval. The [single-site certificate](../cert/single.md), (S1)–(S2), gives the stronger occupation bound $\mathcal N(I)\ge p|I|/16$ for all open subintervals of $(.6119999,.618)$, including around the simulated $.612$. This is a bulk spectral estimate even in that very dilute regime.

**Scope of the computation.** The dilution bound is a sufficient analytical estimate. The numerical work also studies $p$ large enough to see interactions between several occupied sites on the available systems. The theorem does not certify localization at those larger densities. Neither their finite-size slopes nor a single impurity prove a bulk mobility edge. No continuum band calculation in this section is inferred from the Yee grid.
