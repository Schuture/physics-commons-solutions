# 4H. A disordered law with a band of zero Lyapunov exponent

**Proved.** There are also examples with the other answer to the one-dimensional question. Use the same host and **identical, separated** scatterers as in (2.1). The following statements hold.

* For each prescribed $0<b\le1/100$ and $-1<\lambda<\infty$, $\lambda\ne0$, there is a stationary ergodic stealthy law of centers, $K=1$, with independent continuous inputs at positive density and no periods almost surely, for which **every** $0<k<k_*$ has $\gamma(k^2)=0$, for some $k_*>0$. Transmission power in identical host leads is bounded below uniformly over those frequencies, lengths and samples, and the spectrum on this open band is purely absolutely continuous.
* For each fixed point strength $W\ne0$ there is such a law for some open positive energy band. It can be chosen inside $0<k<1/2$ for sufficiently small $|W|$. More precisely, any given compact interval in $(0,1/2)$ can be covered in the small-$|W|$ case. For layers with fixed $b$ and sufficiently small nonzero $|\lambda|$, the same is possible for any given $0<k\le k_0<1/2$.
* The sample powers in these statements refer to arbitrarily cut segments, with the appropriate powers of $k$ included in the lead coordinates. The lower bounds can depend on the fixed physical model and the chosen band.

Here the law is selected **for** the specified contrast and band, then held fixed. These are zero rates to all orders in the actual scattering problem. This does not say all Taylor coefficients at *other* contrasts vanish with the same law. Nor does bounded transmission prevent dephasing in the ensemble-averaged complex amplitude. The one-dimensional observable answered here is precisely the Lyapunov exponent in the question.

## H1. Specification of the process

Start with Section 1 at $a=1/100$. Pick an interior constant $s\in(a,2a)$, for example $s=0.015$ for layers or weak scattering. For general point strengths we specify a further generic choice below. Use the following half-separations in place of the independent ones:
$$
      A_{2j}^{\rm cell}=s+B_j,\qquad A_{2j+1}^{\rm cell}=s+A_j . \tag{4H.1}
$$
The $A_j$ on the right are independent uniform on $[-h,h]$, $h>0$ sufficiently small. The $B_j$ are given by the rule in Section 4G with the family identified below. Equivalently, choose the indicated smooth cutoffs once for the band, then any sufficiently large initial scale $N_0$ in G4, then any sufficiently small $h$ as in the proof there. No uniformization over different contrasts is intended. Recompute the centers by (1.2) with **all** these half-separations, including in the control equation at every step. Add an independent uniform origin modulo **two**.

By G1 one can keep every half-separation in $(a,2a)$. Section 1.3 gives the exact gap regardless of their dependence. Stationarity and ergodicity follow by suspending the independent shift with the uniform origin as in that section. The law is a continuous image of the full input cube before the final translation. The values at the odd cells can be read back from the intra-pair distances for a marked choice of parity. Even if the parity is unmarked, a nonzero period would shift the cluster index by a common nonzero integer, hence twice the period would repeat the independent subsequence. This has probability zero. The positions are constrained by the entire input in a two-sided way. Predictability from half-line data does not contradict the existence of the independent labels.

## H2. Finite-thickness layers

Let
$$
 m=\sqrt{1+2b\lambda},\quad p=mk,\quad
 g=b\lambda/m^2,\quad W=-g p^2,\quad \epsilon=g^2 p^3 .
$$
We give a smooth transfer family at and across $p=0$. Use $M'_n$ from (2.6), with $C$ coordinates for traveling waves. Include negative $p$ by the signed scaling $(u,u'/p)$ and use continuous limits at zero. For $|2p|<1$ the family is smooth in $p$ with all fixed numbers of derivatives, also with two sequence derivatives in the sense of G1. In particular
$$
 M'_n=D(2p)\big(1+\epsilon L_n(p)+O(\epsilon |W|)\big),\qquad
             (L_n)_{12}=B_n(p) \ \text{of (2.3)} .            \tag{4H.2}
$$
Here the $B_n(p)$ of Section 2 are matrix coefficients, distinct from the controls. The remainder divided by $\epsilon W$ extends smoothly, including in the label derivatives. Indeed the ordered integrals times $p$ in (2.2) use products of $\sin(p d)/p$ and rotations, smooth with the differentiated series bounds there. The unscaled first-order term has a removable singularity by zero mass. Equations (2.4)–(2.5) apply for both signs, with divided differences differentiated also in $p$ on compact subintervals. For the two sequence derivatives, differentiate the contraction (1.2) twice and use its summable majorants as in D1 of Section 4D. The resulting operations are continuous on coordinate cubes by truncation of summable kernels and uniform series convergence. The same reasoning gives rapid summability of the linearized translation-invariant coefficients at a constant environment, with frequency derivatives. The common sign symmetry is
$M'_n(-p)=\overline{M'_n(p)}$
in traveling coordinates. For example the real scaling by a signed $p$ interchanges the two traveling columns on reversing $p$, and the formula for $U$ has the same symmetry by $t\mapsto-t$ in its multipliers.

In the constant environment $A_n^{\rm cell}=s$ further conjugate to $D(2\theta(p))$ by a **constant in space** change $S(p)=1+O(g^2p^2)$ close to identity. We spell out the smoothness. In the real basis use $P$ and the columns of Section 4.3 on this constant transfer. Now $P/\sin p=J+O(g^2p^2)$ is smooth, and take $\beta=\sin p\sqrt{\det(P/\sin p)}$ there, with signed continuation. Then $P/\beta$ is smooth at zero, the determinant-rescaled columns give $S$, and $\theta$ from the trace and $\beta$ is smooth and odd with $\theta=p+O(g^2p^3)$. To check symmetry, reversal of $p$ conjugates the real transfer by $\operatorname{diag}(1,-1)$. The same holds for the column change since $\beta$ changes sign. Thus $S$ in traveling coordinates has the required conjugation symmetry and is itself a transfer in the sense of Section 4G.

Use the parameter and two-cell transfer
$$
       t=4\theta(p),\qquad
       M_j(B,A;t)=S^{-1} M'_{2j+1} M'_{2j} S .                 \tag{4H.3}
$$
The parameter is invertible on a neighborhood of zero, and the constant transfer in (4H.3) is $D(t)$. Since both one-cell matrices differ from their constant-environment values by a smooth multiple of $\epsilon$, the off-diagonal has the common factor $\rho(t)=i t^3$. This checks the smoothness assumptions including division by $\rho$. To obtain the symbol at zero, differentiate the two-cell transfer in an even label about constant labels. From (2.8)
$$
   \left.\partial_{A_l^{\rm cell}} B_n(0)\right|_s
                      =i(-1+4s)\mathbf1_{l=n}
$$
because the center corrections vanish there and their contribution is quadratic. All factors surrounding this derivative tend to identity in the traveling basis. Hence (4G.1) at zero is
$$
                  b_*(0)=\frac{g^2}{64}(-1+4s)\ne0.            \tag{4H.4}
$$
It remains nonzero on a neighborhood. Use (4G.3) on a smaller symmetric interval. All hypotheses of Section 4G have been checked, proving (4G.2) simultaneously for all sufficiently small $k$. In the physical coordinates with derivative scaled by $p$ all changes and their inverses are bounded uniformly through the low-frequency limit.

For clarity, the uniform extension to a prescribed band at small contrast follows from the same symbol calculation. Fix $p_0<1/2$, leaving some slack beyond $k_0$. For $|g|$ small and $0\le p\le p_0$, $\theta$ is uniformly $C^1$ close to $p$ and $4\theta<\pi$, by (4H.2) with the divisibility at zero. Uniformly after division by $\epsilon$ the derivative of the upper entry in (4H.3) has resonant sum differing by $o(1)$ as $g\to0$ from
$$
       e^{2ip}\sum_{n\in\mathbb Z}e^{-2ipn}
             \left.\partial_{A_0^{\rm cell}} B_n(p)\right|_s . \tag{4H.5}
$$
Indeed the two terms in the product derivative have phases $e^{2ip}$ for the even cell and $1$ for the odd cell, and the block weight for index $j$ is $e^{-itj}$ by (4G.1) (differentiate a control at zero, observe the output at $j$). Replacing $t$ by $4p$ in the weight costs $o(1)$ by uniform summability with first moments. The other errors use (4H.2) and $S\to1$. At constant labels the column error in (4H.5) has the same absolute sum as the row error in (2.9) by shift symmetry. Thus the modulus in (4H.5) is $\ge0.82$. Multiplication by $e^{it/2}\epsilon/\rho$ preserves nonvanishing including by extension at zero when $g\ne0$. This allows the entire prescribed interval for small enough nonzero $|\lambda|$.

## H3. Points

At small fixed $|W|\ne0$ on a prescribed compact interval in $0<k<1/2$ use $p^2=k^2-2W$ and (4H.2)–(4H.5) with $\epsilon=W^2/p$ and $\rho=1$ away from zero. Take a slightly larger compact $p$ interval in $(0,1/2)$. The resulting $t$ interval lies in $(0,\pi)$. All the estimates just used apply with $S=1+O(W^2)$ and $\theta$ uniformly $C^1$ close to $p$. We prescribe on the positive interval and use conjugation to define the family at negative $t$. This proves the small-strength assertion.

For general nonzero $W$ choose the irrational $s$ of Section 4B. Choose an interior part of a positive-energy passband of the periodic background there. Such bands at positive energies exist, for instance about arbitrarily high eigenvalues with twist $i$ on the single cell, where the trace is zero. Use the Bloch basis of that section with multipliers $e^{\pm i\theta}$, for **all** environments, on a smaller arc where $t=4\theta\bmod 2\pi$ lies in $(0,\pi)$. Such arcs exist by (B3) and the passband traversal there. Multiply the two-cell transfer by the constant sign making the background $D(t)$. The dependence and symmetry required in G1 follow as before from (1.2) and the physical cell matrices, with the negative interval defined by conjugation. To test the symbol take a single infinitesimal even label change at zero and write $V_n$ for the one-cell derivative in that fixed Bloch basis. The resonant sum of the upper-right derivative is, up to a nonvanishing factor,
$$
       \sum_j e^{-itj}\big(e^{i\theta}(V_{2j})_{12}
                           + e^{-i\theta}(V_{2j+1})_{12}\big)
       = e^{i\theta} \sum_n e^{-2in\theta}(V_n)_{12} .
$$
It is exactly the defect sum tested in (B5), with the **one-cell** folded frequency there. Section 4B proves it is nonzero off a null set of the passband. Therefore on some compact subinterval of nonempty interior it is bounded away from zero. This gives (4G.1) with $\rho=1$ and suffices for the conclusion. This last argument by itself need not put the interval in the stealth range at large strength.

## H4. Physical implications

The factors in (4G.2) telescope along the sample. The extra sign in H3 is harmless. The one-cell gauges undo by bounded endpoint factors. Arbitrary cuts cost just bounded changes since partial cell transfers are bounded with bounded inverse on the compact ranges, also as $k\downarrow0$ for layers by the scaling and $W=O(k^2)$. Equivalence with host derivative scaling holds since $k/p$ in H2 and in the small-point case stays bounded above and below. In the general point case use compactness inside the chosen positive band. This proves a uniform bound on transfer norms and their inverses. Formula (3.2) now gives the claimed positive sample power bound, and $\gamma=0$ follows directly.

Here are details for the spectral type, so this also excludes embedded localized modes. Work on any compact subinterval of the open band in energy, in physical unscaled coordinates. All solutions with unit initial data have norms of their two-component data bounded above and below at each cell boundary. By (3.4) no nontrivial such solution is square integrable on a half-line. Each energy belongs to the spectrum: multiply a nonzero solution by a smooth cutoff at scale $L$ equal to one on $[-L,L]$ and supported in $[-2L,2L]$. This preserves the point jump conditions, the norm is at least $c\sqrt L$ by (3.4), and the equation error in $L^2(w\,dx)$ is at most $C/\sqrt L$ by the first two cutoff derivatives. In the whole-line self-adjoint realization use the form from Section 3.3, with $H^1(\mathbb R)$ as domain, made closed and bounded below by summing (3.6).

For $z=E+i\eta$ with small $\eta>0$, each cell matrix changes by $O(\eta)$. Products and their inverses remain bounded uniformly over lengths up to $\eta^{-1}$: expand the product into terms with $r$ changes, bounding each by $C^{r+1}\eta^r$ using bounded undisturbed subproducts, then sum the binomial. On either Weyl ray the magnitude of the initial flux therefore dominates a fixed positive multiple of the initial squared data norm. Indeed integrate the flux identity (3.4) over the first $\lfloor\eta^{-1}\rfloor$ cells on that half-line using the lower bound in (3.4) and the sign of the flux at the far end. Thus $m_\pm$ lie in a fixed compact subset of the upper half-plane at the reference cut. The whole-line resolvent kernel on any compact spatial square is uniformly bounded: use the two decaying solutions, normalized to value one at the cut, left solution on the smaller argument, right on the larger, and the factor $-1/(m_++m_-)$. The derivative jump and decay give the inverse against $w\,dx$, as follows also by variation of constants. Consequently the imaginary part of the scalar resolvent on any compactly supported $L^2$ vector is bounded above, uniformly in this spectral range and $\eta$. By the spectral theorem this is the Poisson integral of that vector's spectral measure. Intervals of radius $\eta$ in the range have mass at most a constant times $\eta$ by the kernel lower bound there. The measures are absolutely continuous on the interior, and density of compactly supported vectors gives the assertion for the operator. This argument works for **every** allowed input sequence.

**Relation to other results.** Non-almost-periodic potentials with absolutely continuous spectrum are known. See Avila, [Theorems 2 and 4 and Remark 1.6](https://arxiv.org/pdf/1210.6325), and Damanik and Yuditskii, [Corollary 1.3](https://arxiv.org/pdf/1405.6343). The former allows weak mixing in the continuum, and the latter gives bounded continuous ergodic examples via inverse spectral theory. For predictability compare Remling's [Oracle Theorem 1.2](https://arxiv.org/pdf/0710.4128) for measure potentials. Here the constraints include the exact structure-factor gap and identical fixed-width layers or identical delta jumps, and we give the transfer construction directly. Our stationary law with the lattice reference does not claim weak mixing under all translations.

**Numerical.** [check_band.py](../scripts/check_band.py) and [output](../data/check_band.txt) use a finite-period version of the rule on 24 dimer cells with $b=0.01,\lambda=120$. The circle completion interpolates to an approximate nonzero symbol outside the physical interval and uses a smooth extension of $i g^2(t/4)^3$ instead of $it^3$. The interval with cutoff identically one is $|t|\le1.16$. At two initial resonances within it, near $t=2\pi/12,4\pi/12$, the code checks the residual stop bands at their **shifted** centers using 60-digit arithmetic applied to the resulting rounded positions. The residual gaps are tiny but nonzero. Neither these numerical parameter sizes nor any finite number of iterations is used in the existence proof.
