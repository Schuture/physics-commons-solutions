# Where a sequential sampler encounters the transition

**Proved with two integer certificates.** This extends the full-mask calculations to a prefix of any fixed positive fraction $f<1$ of the detectors. The modes can be any predetermined set of size $\lfloor fm\rfloor$. They are still part of the same lossless experiment.

* For $f\beta\le1$ there is a polynomial sampler for the entire prefix with the same TV and Haar quantifiers. For $f\beta<1$ the likelihood and TV limits have the formulas in NOTES.md with $\beta,d$ replaced by $f\beta,fd$.
* For $f\beta\ge1$ the TV distance from the independent reference tends to one. For $f\beta>1$ the prefix carries linear mutual information about the circuit, with an exponential test as in [separation.md](separation.md). The latter part and a prediction transition are proved in [forecast.md](forecast.md).

Thus in the region $\beta>1$ of PC-009841, the determinant sampler works through the fraction $1/\beta$ of the whole sample. The full sampler in [theorem.md](theorem.md) uses a different method there. We include the boundary argument since a method limited to bounded second moments would not reach that fraction.

## 1. Condition on the photon split

Use the notation of [twocopy.md](twocopy.md) at the full photon total $n$ with limiting density $\rho$. Let $C$ consist of the $h$ clicked modes in the prefix and let $B$ be the set of all $b=m-\lfloor fm\rfloor$ unread modes. Use $C,B$ for these sets in this file. Also retain the hidden total $n_c$ on the prefix and $n_b=n-n_c$ on $B$. The typical ratios satisfy
\[
 \frac{h}{m}\to f p,\quad \frac{b}{m}\to1-f,\quad
 \frac{n_c}{m}\to f\rho,\quad \frac{n_b}{m}\to(1-f)\rho,\qquad p=\rho/(1+\rho).
\]
Fixed multiples of $\sqrt m$ around the displayed centers times $m$ give tight windows under the reference or the true joint law over $U$ and the output. Indeed under Haar the split has mass $D_{n_c}(\lfloor fm\rfloor)D_{n_b}(b)/D_n(m)$ at fixed $n$, by uniform compositions. Its variance is $n\,\lfloor fm\rfloor b (n+m)/(m^2(m+1))$ by the first two factorial moments of that formula. Conditional on the totals the prefix is a uniform composition before taking its support. Use the click mean and variance of Section 4 of [sources.md](sources.md). Also, deviations of any of these counts from their centers by fixed positive multiples of $m$ have exponentially small probability. This follows by the geometric conditioning and Chernoff bounds in [sampler.md](sampler.md), including independent sums over the prefix. Widths $m^{2/3}$ likewise give errors smaller than any inverse power, allowing smaller fixed width factors in the preceding counts as necessary.

The exact likelihood at fixed split and mask $C$ is computed with a normalized measurement $M$ which is the product of the positive-composition projector on $C$ at $n_c$ and the flat state on $B$ at $n_b$, extended by vacuum. Both factors have trace one. Write $L$ for this likelihood relative to Haar with $n$ and the split retained. The Haar probability given $n$ is $\binom{n_c-1}{h-1}D_{n_b}(b)/D_n(m)$ per specified mask for positive $n_c$. Denote by $L_0$ the analogous likelihood with a flat state also on $C$, thus replacing exact support by containment with the same split. It is the conditional average of $L$ over rotations within $C$. Both have Haar mean one.

## 2. Spin calculation and the new sign check

The spin transform $f_M(\cosh z)$ in twocopy.md is the **product** of the two block transforms, since the color transformation acts on each set separately. Use the constants
\[
 A=\rho(1+\rho/\alpha),\qquad B_1=\rho(1+\rho),\qquad C_f=B_1+f\rho .
\]
Then the central mask constant is $C_f$ and the limiting normalized log transform for real $z\ge0$ is
\[
         g_f(z)= f g_M(z)+(1-f)g_F(z). \tag{1}
\]
Here $g_M$ is (12) of twocopy.md using its **full** typical mask parameters $\rho,p$, and $g_F$ is the Legendre dual of $I_1$ there, for $z\ge0$ and spin arguments $x\in[0,\rho]$. Indeed for flat modes the spin rate is $I_1$ by (2) there, and its dual follows by the largest term and (3) there. Equivalently the two-color site sum includes the axes, so it is just the first term in (8) there. At the minimizing $t$, the two geometric means with parameters $te^{\pm z/2}$ are $\rho\pm g_F'(z)$ by differentiating the saddle. This gives the same dual formula.

Here are details on the accuracy used in the spin estimates. At finite ratios take the sum of the two optimized log transforms divided by $m$, using the actual block sizes and densities. For each group use its own fixed-mean saddle in the joint sums of the two colors, subtracting the value at zero tilt. Each limiting derivative is smooth locally by positive covariance. At zero the coefficient for variance gives the finite version of $C_f$,
\[
       C_{f,m}=\frac1m\left[n_c(1+n_c/h)+n_b(1+n_b/b)\right].
\]
For the flat group the one-site law is as in Section 2 of [rates.md](rates.md) with $a,b$ there allowed to be zero. It still has three noncollinear neighboring atoms in the occupations, and type $(1,2)$ has a positive probability bounded below on compact saddle intervals. Thus the Fourier bounds, the central Gaussian integral and the tilted local limit in that proof apply without change to each group. Multiplying the two expansions adds log transforms and their second derivatives, and multiplies the local prefactors (each tends to one for $z\to0$). In particular (9)–(10) of twocopy.md hold with $C_f$ replacing its mask constant. The same ellipse bound and (5) of rates.md hold with the new transform and product prefactor. Indeed in the two Fourier inversions centered at the prescribed totals the four occupation coordinates are two independent pairs. At third frequency $u/\sqrt m$ the remaining Gaussian factor is $\exp(-g_{f,m}''(z)u^2/2)$, and for $|\theta|\le\pi$ the product has the bound $O(1)\exp(mg_{f,m}(z)-c m\theta^2)$ proved there. The input and the ambient flat state in the spin sum are unchanged.

Write $I_f$ for the Legendre transform of (1) in this file and keep $I_a^{\rm flat}$ for the functions $I_a$ in twocopy.md. We prove
\[
 I_f(x)+\tfrac12 I_\alpha^{\rm flat}(x)-I_1^{\rm flat}(x)>0
                    \quad(0<x\le\rho,\ f\beta\le1). \tag{2}
\]
The quadratic coefficient is $1/C_f+1/(2A)-1/B_1$, nonnegative precisely in that region. The quartic coefficient at equality is strictly positive.

It suffices by monotonicity in $\alpha$ to take
\[
 \alpha_f=\frac{2\rho f}{(1+\rho)^2-(1-\rho)f},
 \qquad w_f=\frac{\rho}{\rho+\alpha_f}
           =1-\frac{2f}{(1+\rho)(1+\rho+f)}.
\]
For $u=x/\rho$ let
\[
 \psi_f(u)=\operatorname{atanh}u-2\operatorname{atanh}(pu)
                         +\operatorname{atanh}(w_f u).
\]
This is the derivative at $x$ of $I_1^{\rm flat}-I_{\alpha_f}^{\rm flat}/2$. At $f=0$ use the continuous limit. It increases from zero to infinity since $w_f\ge p$. For each $z>0$ let $u_f$ solve $\psi_f(u_f)=z$. The crucial fact is that $u_f$ is concave in $f$ on $[0,1]$.

**Computer-assisted check.** Set $a=1+\rho,\ D=a(a+f),\ N=D-2f$, and
\[
 Q_0=1-u^2,\quad Q_p=a^2-\rho^2u^2,\quad Q_w=D^2-N^2 u^2,
\quad U=Q_pQ_w-2\rho aQ_0Q_w+NDQ_0Q_p,\quad V=2u a^2 Q_0Q_p.
\]
Then $\partial_u\psi_f=U/(Q_0Q_pQ_w)>0$ and $\partial_f\psi_f=-V/(Q_0Q_pQ_w)$. Thus $u_f'=V/U$ and $-U^3 u_f''=(V U_f-U V_f)U+(V U_u-U V_u)V$, where on the right the subscripts denote partial derivatives of polynomials. Substitute $u=v/(1+v),\ f=t/(1+t)$ into this last polynomial and multiply by $(1+v)^{13}(1+t)^3$. All 522 nonzero coefficients in $v,t,\rho$ are positive, as verified in integers by [fraction_certificate.py](fraction_certificate.py) with [this output](fraction_certificate.txt). Continuity gives the claim at the endpoints.

Now $g_F'(z)=\rho u_0$. By (14) of twocopy.md we have $g_M'(z)<\rho u_1$. Moreover the gap $\rho u_1-g_M'(z)$ is a positive constant times $z^3$ to leading order as $z\downarrow0$ by (2) and Section 3 of rates.md, using the positive slopes of both inverse functions at zero. Hence
\[
       g_f'(z)<\rho[(1-f)u_0+f u_1]\le\rho u_f ,
\]
with gap at least a positive multiple of $z^3$ near zero. Invert and integrate as in twocopy.md, including the endpoint limit, to prove (2) and strict positivity of the quartic term at equality. The latter uses even analyticity near zero and cancellation of the quadratic term.


Consequently the spin summation from the two files gives the following bounds. In the strict regime $f\beta<1$, for all sequences with typical limiting ratios,
\[
 \mathbb E L^2\ \to\ \frac{B_1}{C_f}
       [1-2A(1/B_1-1/C_f)]^{-1/2}
   =[(1-f\beta)(1+fd)]^{-1/2},\qquad d=1/(1+\rho).
\]
On the entire closed side $f\beta\le1$ we have $\mathbb E L^2=O(m^{1/4})$ in any fixed central $\sqrt m$ window, and the contribution from total spins $J>\eta m^{19/25}$ is $o(1)$ for every fixed $\eta>0$. Indeed on compact sets away from zero the rate gap is positive, and near zero the critical exponent at $J/m=x$ is bounded below by $c x^4-O(m^{-1/2}x^2)$ by smoothness of the finite-ratio saddles. Use the prefactors in Section 3 of rates.md. The input prefactor is $O(m^{-1/2})$ and the ratio of the other two prefactors is bounded.

In the cycle argument of [cycles.md](cycles.md) restricting the labels to the prefix multiplies each limiting variance and shift by $f^j$, since each matched $j$-cycle has that fraction of the labelings. The statistic ignores the split. Thus the strict-side second moment equals the exponential of the sum of the new cycle variances. Applying Sections 2–3 of sampler.md to the likelihood retaining the split and then conditioning down to the reported bits proves both the lognormal and TV statements above, including TV separation at equality.

## 3. A weighted determinant

Use $s=n/2$ for the pair count in this section. Write $P_C,P_B$ for coordinate projections, $G=RR^t$ for the original pair matrix with $R$ the active columns, and
\[
        W=P_C+w P_B,\qquad 0<w<1,\qquad D_W=W^{1/2}G W^{1/2}.
\]
Write $g_t(w)$ for the coefficients of $\det(1-z D_W^\dagger D_W)^{-1/2}$ as in [containment.md](containment.md). These are polynomials in $w$ with nonnegative coefficients, since every occupation in the projected squared norm with $j$ photons on $B$ receives the weight $w^j$. In the trace formula the matrices can be cycled to use $G^\dagger W G W$. Thus the split coefficient
\[
      g^0=[w^{n_b}]g_s(w),\qquad
      G^0=\mathbb E g^0=\frac{(k/2)_s}{s!}\frac{D_{n_c}(h)D_{n_b}(b)}{D_n(m)}
\]
gives $L_0=g^0/G^0$ in polynomial time.

For the analysis **evaluate** the determinant at the fixed weight
\[
             w=\rho(2+\rho)/(1+\rho)^2.
\]
Write $G_t(w)=\mathbb E g_t(w)$. The expectation is the product of $(k/2)_t/t!$ and
\[
           [z^{2t}] (1-z)^{-h}(1-wz)^{-b}/D_{2t}(m).
\]
Define $a=k/m,\ c=h/m,\ e=b/m$ and
\[
 F_m(x)=\tfrac12 D(a,x)-D(1,x)
      +\inf_{0<z<1}\{-c\log(1-z)-e\log(1-wz)-x\log z\}. \tag{3}
\]
Here $D(a,x)$ is the entropy of twocopy.md. Then $\log G_t(w)=m F_m(2t/m)+O(\log m)$ uniformly over bounded ratios. To see this, maximize the log of the split summand using Stirling. The optimal split at positive $x$ is
\[
        c d_C+e d_B=x,\qquad d_C=z/(1-z),\quad d_B=w z/(1-w z)
\]
where $z$ minimizes (3). The value at the real optimizer is the last term of (3) by substitution. Rounding the counts costs $O(\log m)$ by the modulus of continuity of $t\log t$ near zero, and there are only $O(m)$ summands. The zero-density case uses continuity. Let $F$ denote the limiting function. At $x=\rho$ the limiting solution is $z=(1+\rho)/(2+\rho)$, $d_C=1+\rho,\ d_B=\rho$, so the typical split matches this saddle. In central windows of width $O(\sqrt m)$ we have
\[
             G_s(w)/(w^{n_b}G^0)=O(\sqrt m). \tag{4}
\]
Indeed after normalizing at the minimizing $z$ the numerator uses the sum probability at $n$ for two independent blocks of geometrics of means $d_C,d_B$. This point probability is $O(m^{-1/2})$ by the maximum point probability of the first block (Stirling or two neighboring atoms and Fourier inversion). The denominator uses their two separate sum probabilities at $n_c,n_b$, each $\asymp m^{-1/2}$ by Stirling and smooth variation of the minimizing $z$.

The curvature controlling this determinant is
\[
 F_m''(x)=-\frac a{2x(a+x)}+\frac1{x(1+x)}
   -\frac1{x(1+x\chi)},\qquad
       \chi=(c d_C^2+e d_B^2)/x^2 . \tag{5}
\]
This follows by differentiating the saddle equation with respect to $\log z$. Here $\chi>1$ in the limiting parameters since $c+e<1$, and it is nondecreasing with $x$. In fact as $z$ increases the ratio $d_C/d_B$ increases above one, and $(c t^2+e)/(ct+e)^2$ increases with $t>1$.

For the sign of $F''$ multiply by $2x(\alpha+x)(1+x)(1+x\chi)$. The result is
\[
         [2(\chi-1)-\alpha\chi]x^2+\alpha(\chi-3)x-\alpha.
\]
Divide by the positive coefficient $(2-\alpha)x^2+\alpha x$ of $\chi$. This leaves $\chi(x)$ minus
\[
                   \frac{2x^2+3\alpha x+\alpha}{(2-\alpha)x^2+\alpha x}.
\]
The derivative of this fraction has numerator $\alpha(3\alpha-4)x^2-2\alpha(2-\alpha)x-\alpha^2<0$ over the squared denominator. Since $\chi(x)$ is nondecreasing and bounded at zero, there can be at most one positive zero of $F''$, with positive derivative there. At $x=\rho$ the final denominator in (5) is $C_f$. Thus $F''(\rho)$ has the sign of $f\beta-1$. In particular for $f\beta\le1$ we have $F''(x)\le-c_0(\rho-x)$ on $(0,\rho]$. The perturbation of the second derivative is $O(m^{-1/2})$ in central windows including near zero. For the latter statement $d_C/x,d_B/x$ extend smoothly there by the saddle equation, and the singular parts in (5) are parameter independent.


## 4. Transferring the critical sampler through the split

We show $\mathbb E|L-L_0|\to0$ on the closed side for every sequence in a central $\sqrt m$ window. Rotate the clicked set by an independent Haar frame. In the normalized state projected to the prescribed split, trace over $B$ and call the resulting $n_c$-particle state $\sigma$. Let $p_\sigma(j)$ denote its two-copy weights. By the rotation identity the conditional second moment of $L/L_0$ is
\[
           \sum_j p_\sigma(j) B_j,\qquad B_j=p_{M_C}(j)/p_{F_C}(j),
\]
where $M_C,F_C$ are the positive and flat states on $C$ at $n_c$. Thus the first two bounds of (3) in containment.md hold for $B_j$ at the cutoffs $J_0=\lfloor m^{7/10}\rfloor,\ J_1=\lfloor m^{19/25}\rfloor$. Indeed $h,n_c$ are of order $m$ with $n_c/h\to1+\rho$.

For the high tail, a useful exact identity is
\[
 R^{C}_j:=\mathbb E L_0^2 p_\sigma(j) B_j
    =p_{M_C}(j)\sum_{l,J}p_{F_B}(l)\,a_{jlJ}
                          \frac{p_I(J)}{p_{F_m}(J)}. \tag{6}
\]
Here $F_B$ denotes the flat state on $B$ at $n_b$, and $a_{jlJ}\ge0$ are squared projection norms of the vector of individual magnetic weights $(0,0)$ in spins $(j,l)$ onto total spin $J$. They sum to one over $J$ and vanish unless $|j-l|\le J\le j+l$. To verify the identity, before rotation average the input two-copy state over the whole network. In the equal-color sector it has density $p_I(J)/(D_n(m)^2p_{F_m}(J))$ on each total-spin space. Restrict to the two prescribed splits and trace with the spin $j$ projector on $C$. In the joint colors on each block the magnetic-weight-zero spaces have dimensions $D_{n_c}(h)^2p_{F_C}(j)$ and $D_{n_b}(b)^2p_{F_B}(l)$ in each spin. Total spin projection acts only on their two color factors and gives $a_{jlJ}$. Cancel the squared flat split probability and multiply by $B_j$ to obtain (6). Summing over $j$ gives exactly $\mathbb E L^2$. In particular the sum at fixed $J$ is its total-spin term, since the same color coupling gives $p_M(J)=\sum_{j,l}p_{M_C}(j)p_{F_B}(l)a_{jlJ}$. This last fact also follows by multiplying the two Legendre expansions.

Then $\sum_{j>J_1} R^{C}_j=o(1)$. For $J\ge\eta J_1$ use the total-spin tail in Section 2. For smaller $J$, $1/p_{F_m}(J)\le m^{O(1)}\exp(C\eta^2 J_1^2/m)$ by the flat estimate near zero, and the tail of $p_{M_C}(j)$ beyond $J_1$ is at most $m^{O(1)}e^{-c J_1^2/m}$ by (11) and (3) of twocopy.md with real argument a small multiple of $J_1/m$. Choose $\eta>0$ sufficiently small.

For the intermediate spins call a subspace configuration good if
\[
       g^0\ge m^{-6}G^0,\qquad g_i(w)\le m^6 G_i(w)\quad(0\le i\le 2s).
\]
As in (5) of containment.md, the bad part has $L_0$ mass at most
$m^{-6}+\sqrt{(\sum_j R^C_j)(2s+1)m^{-6}}$. Write
$\nu=G_s(w)/(w^{n_b}G^0)$. On a good configuration the normalized $n$-particle pair state with pair matrix $D_W$ gives the prescribed split with probability
\[
               P=w^{n_b}g^0/g_s(w)\ge(m^{12}\nu)^{-1}.
\]
Call this state before testing the split $\tau$. For the normalized reductions of order $d$ we have the positive operator inequality
\[
           P\binom{n_c}d \sigma_d
                 \ \preceq\ \binom nd (\tau_d)_{C,C}.
\]
The last block restricts all $d$ particles to $C$. Indeed the normal ordered products giving this block preserve the split, and the indicated split supplies the left hand term in a sum of positive matrices. Hence for real $z>0$,
\[
                f_\sigma(\cosh z)\le P^{-2} f_\tau(\cosh z).
\]
Use the swap expansion in prior.md with $u=\tanh^2(z/2)$ and restore the factors $\cosh(z/2)^{2n_c}$ and $\cosh(z/2)^{2n}$. The squared trace norms of the reductions in that expansion are the traces of their squares, monotone under the displayed order and bounded by the full trace of the square after compression.

Now repeat (4), (6)–(9) of containment.md on $D_W$. Use $g_i(w),G_i(w)$ there, multiplying each occurrence of $m^{12}$ in the bound $U_l$ by $\nu$ because $g_s(w)\ge m^{-6}G_s(w)/\nu$. By (4) here this changes only the constants in the logarithmic error. The negative cubic in (7) there follows from (3) and (5) here by the identical one-sided Taylor estimate. The spin estimate (8) there applies to the unconditioned pair state $\tau$. Including the extra factor $(m^{12}\nu)^2$ from $P^{-2}$ in the resulting $T_m$ gives an upper bound for $\sum_{j>J_0} p_\sigma(j)$ on good configurations. It is still $\exp(-\Omega(m^{2/25}))$. Combining the three spin ranges proves (10) there with $R^C_j,B_j$ and the modified $T_m$, hence the desired approximation.

**Finite procedure.** Propose $n$ and a uniform composition as before and retain the prefix mask and split. Use $\min(m,L_0)/m$ for acceptance. The finite test and fallback in Section 5 of containment.md apply with (6), the modified bounds above, and the stated Haar masses of the split masks including their multiplicities. Use the trivial error bound 2 outside valid sectors (one can require all group sizes and totals at least two, except the overall vacuum). In the test one can take $w$ computed from $k/m$ and the rounded physical mean in place of the limiting parameters. The resulting $O(1/m)$ perturbation preserves all central estimates. The $a_{jlJ}$ are rational and computable as the coefficients of $P_J$ in $P_j P_l$: the color matrix element on the tensor product has these coefficients by orthogonal decomposition. Thus all tables use polynomial-bit rational arithmetic and the same final root bounds. The likelihood evaluator takes a bivariate determinant series through degree at most $m^2$ in photon count and unread count. Its perturbation bound follows by projecting the tensor power onto the split, a contraction, and dividing by a probability at least $1/D_n(m)$. These observations give exactly the same worst-case polynomial guarantee. As usual fixed fractions are efficiently specified with the detector count given.

