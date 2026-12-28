# A cubic onset of information and the polynomial rejection window

**Proved.** The subspace estimates in Sections 1–2 here are analytic. The orientation upper bound in Section 3 uses the same sign certificate as [twocopy.md](twocopy.md). This result also applies to the original model with parameters approaching a fixed positive point of the transition from either side. It concerns the law of the actual mask after integrating out the total.

Let $a_m=k/m$, $r_m=a_m\sinh^2 r_{\rm phys}$ and
\[
       \beta_m=\frac{1+(2-a_m)\sinh^2 r_{\rm phys}}{(1+r_m)^2},
       \qquad \Delta_m=\beta_m-1,\qquad
       t_m=(\log m/m)^{1/3}.
\]
Here $r_m$ is a density, $r_{\rm phys}$ is the squeezing and can vary with $m$. Assume $r_m\to\rho>0$, $a_m\to2/(3+\rho)$. Use natural logarithms. Let $\ell=P_U(S)/\overline P(S)$ as in [sampler.md](sampler.md).

* If $\Delta_m/t_m\to+\infty$, then under the true experiment
\[
 \frac{\log\ell}{m\Delta_m^3}\ \to\
       C_\rho=\frac{2\rho(1+\rho)^4}{3(\rho+2)^2(2\rho+1)^2}
                   \qquad\text{in }L^1 . \tag{1}
\]
In particular $I(U;S)\sim C_\rho m\Delta_m^3$. No sampler choosing from a list of $\exp(o(m\Delta_m^3))$ masks generated independently of $U$ attains TV error bounded away from one. In fact the same holds if the log list size is below $(C_\rho-\epsilon)m\Delta_m^3$ for fixed $\epsilon>0$.
* If $(\Delta_m)_+=O(t_m)$, the full polynomial sampling conclusion holds. The exponent can depend on the constant in this bound, and the algorithm again uses capped rejection with a determinant. Thus this is a sharp scale for polynomial sampling by selection from circuit-independent candidates. For unrestricted algorithms this is a sufficient condition.
* Throughout the approach to the critical point, conditional on typical photon total and exact mask, the information in the basis of the clicked rows beyond their subspace is at most $O(1+m(\Delta_m)_+^4)$ nats. In particular the orientation can be ignored in mean TV when $m(\Delta_m)_+^4\to0$. See [orientation.md](orientation.md) for the opposite estimates.

For fixed parameters strictly on the nonsampling side of the containment method, Section 2 gives an exact positive rate for the information in the **subspace**, and a sharper form of [separation.md](separation.md). These statements do not require any prediction estimator or any conjecture about computational hardness.

## 1. A comparison using one extra direction

Fix an even photon total $n=2s$ and a particular proposed exact mask $S$ of size $h$. Use $r=n/m$, $a=k/m$, $p_0=h/m$, writing $p$ for the limiting fraction $\rho/(1+\rho)$. Write $g_j(W),G_j$ for the containment coefficient and its Haar mean in [containment.md](containment.md). The row space $W$ of the clicked block in input coordinates, with the conjugation convention of [spectrum.md](spectrum.md), has density $T_s=g_s/G_s$ against Haar under true exact support. It will be useful to work also at auxiliary pair counts $j$ and their corresponding tilts $T_j$, **always keeping $h$ fixed**. No feasibility of an exact-support event at the auxiliary counts is needed.

Set
\[
 F(x)=\tfrac12 D(a,x)+D(p_0,x)-D(1,x),\qquad
 F''(x)=-\frac{a}{2x(a+x)}+\frac{1-p_0}{(p_0+x)(1+x)},
 \qquad \eta=F''(r),
\]
using the entropy function in twocopy.md. We use the actual ratios, so $F$ depends on $m$. Uniformly for $0\le2j/m\le C$ with fixed $C$,
\[
                \log G_j=m F(2j/m)+O(\log m).
\]
At the limiting critical ratios $F''(\rho)=0$ and the limiting third derivative at $\rho$ is
\[
                    L=\frac{2\rho+1}{\rho^2(\rho+1)^2(\rho+2)^2}>0 . \tag{2}
\]
This is direct differentiation with the set fraction held fixed. In a fixed neighborhood of the limiting ratios and for $0\le y\le r$ we have
\[
             F(r-y)-F(r)+yF'(r)\le C\eta_+ y^2-c y^3 \tag{3}
\]
for fixed $C,c>0$. Use the positive third derivative near $r$, and the strict negative curvature at the critical parameters on the rest of $(0,\rho)$, with a uniform negative divergence at zero. This gives $F''(r-y)\le C\eta_+-c' y$ and then integration gives (3). For $y\ge0$ small the positive-direction remainder satisfies
\[
             F(r+y)-F(r)-yF'(r)\le C(\eta_+ y^2+y^3).
\]

For any $j$ couple $W_j$ of density $T_j$ to an unweighted independent-of-the-pilot Haar $(h-1)$-plane $W'$ by
\[
              W_j=\operatorname{span}_{\mathbb C}(W',u_j).
\]
The extra vector on the full unit sphere has density proportional to $|\sum_{i\le k}(u_j)_i^2|^{2j}$ and is independent of $W'$, by the sphere resolution in Section 3 of spectrum.md. Several $W_j$ can share the same $W'$. For each $j$, write $\lambda(W_j)$ for the largest squared singular value of the compressed pair matrix. Then for **every** $l$,
\[
 g_l(W')\le g_l(W_j)\le
        \sum_{i=0}^l \lambda(W_j)^{l-i} g_i(W'). \tag{4}
\]
The singular values after restricting to the smaller plane interlace with shift at most two, since one row and one column are deleted in an adapted basis. Equivalently, padding the smaller matrix with zeros changes the larger by rank at most two, and compression is contractive for each singular value. In the series $\prod_i(1-\lambda_i z)^{-1/2}$, dominate the first two eigenvalues by the largest and all others by the smaller-plane eigenvalues. The first two factors then have combined exponent $-1$, giving (4).

In all comparisons below, for any requested fixed power $A>0$ we may work outside exceptions of probability $O(m^{-A})$. Indeed, $\mathbb E g_i(W')\le G_i$ by monotonicity, and
\[
        \mathbb E_{T_j}\frac{g_i(W_j)}{g_j(W_j)}
                   =\frac{G_i}{G_j},\qquad
        \mathbb E_{T_j}\frac{G_j}{g_j(W_j)}=1 .
\]
The coefficients are positive almost surely (a nonzero analytic coefficient). Apply Markov to polynomially many needed indices and adjust constants in the $O(\log m)$ error. In particular, uniformly in those indices,
\[
 \begin{split}
  \log g_i(W')&\le \log G_i+O(\log m),\\
  \log g_j(W_j)&\ge \log G_j-O(\log m),\\
  \log\frac{g_i(W_j)}{g_j(W_j)}&\le\log\frac{G_i}{G_j}+O(\log m),\\
  \log\lambda(W_j)&\le
        \frac{\log G_{j+l}-\log G_j+O(\log m)}{l},\qquad l\ge1 . \tag{5}
 \end{split}
\]
The last inequality uses $g_{j+l}\ge\lambda^l g_j/(2l+1)$ by incrementing the top exponent. All uses of (5) have bounded ratios $j/m,i/m,l/m$.

As a first consequence in the critical neighborhood,
\[
              -O(\log m)\le\log T_s(W_s)
                   \le O(\log m+m\eta_+^3).                     \tag{6}
\]
Use the last line of (5) with $j=s$, $l=\lceil m t_m\rceil$. It gives $\log\lambda(W_s)\le2F'(r)+O(\eta_+t_m+t_m^2)$. Insert in (4) and bound by the largest summand times $s+1$. Writing $y=r-2i/m$, the exponent relative to $G_s$ is at most
\[
         O(\log m)+m[C\eta_+ y^2-c y^3+C(\eta_+ t_m+t_m^2)y].
\]
Its supremum is $O(\log m+m\eta_+^3)$ by rescaling $y$ by $\eta_++t_m$, which proves (6).

## 2. The sharp tangent gap

Suppose now $\eta/t_m\to+\infty$. We also allow convergence to **fixed** strictly positive curvature in the region of separation.md. Let $x_*$ be the unique positive zero of $F''$, and let $x_-$ be the solution in $(0,x_*)$ of $F'(x_-)=F'(r)$. The derivative decreases and then increases with minimum at $x_*$, by the quadratic sign formula of separation.md and continuity near the limiting ratios. Define
\[
           D_* = F(x_-)-F(r)+(r-x_-)F'(r)>0 .
\]
We claim under $T_s$
\[
          \log T_s=mD_*+o(m\eta^3)                              \tag{7}
\]
outside exceptions of order $O(m^{-A})$ for any fixed $A$. In the critical limit, Taylor expansion using (2) gives
\[
 r-x_*=(1/L+o(1))\eta,\qquad
 r-x_-=(2/L+o(1))\eta,\qquad
 D_*=(2/(3L^2)+o(1))\eta^3 .                                  \tag{8}
\]
For instance the derivative equation gives $0=-\eta(r-x_-)+(L+o(1))(r-x_-)^2/2$ and the Taylor expansion for $F$ has quadratic and cubic coefficients $\eta/2$ and $-(L+o(1))/6$. The roots approach $\rho$ by strict monotonicity at the critical ratios away from $\rho$. In the fixed strict case the quantities in (8) instead have fixed positive limits.

For the upper bound in (7), the same last line of (5) gives
\[
        \log\lambda(W_s)\le2F'(r)+o(\eta^2).
\]
Indeed $t_m=o(\eta)$ and the second derivative within $O(t_m)$ of $r$ is $O(\eta)$. Now in (4) the limiting maximum of
\[
                  F(v)-F(r)+(r-v)F'(r),\qquad 0\le v\le r        \tag{9}
\]
at these ratios is $D_*$, attained at $v=x_-$. Only $r-v=O(\eta)$ can contribute to the maximum even with the additional $o(\eta^2)(r-v)$ term, by (3) in the critical limit and compactness otherwise. This gives the upper bound.

For the converse couple $W_s$ to $W_j$ using the **same** $W'$ in (4), with $2j/m=x_-+O(1/m)=:v_j$. Since $F''(v_j)$ is negative of order $\eta$ and $t_m=o(\eta)$, (5) gives $\log\lambda(W_j)\le2F'(v_j)+o(\eta^2)$. The lower bound on $g_j(W_j)$ and (4) show that some $i\le j$ obeys
\[
     \log g_i(W')\ge m F(v_j)-m(v_j-v_i)(F'(v_j)+o(\eta^2))
                                           -O(\log m),
                     \qquad v_i=2i/m.                           \tag{10}
\]
But $\log g_i(W')\le m F(v_i)+O(\log m)$. Throughout $(0,v_j]$ the second derivative is at most $-c\eta$ by (2) locally and strict negativity away from the inflection. Comparing (10) with this strong concavity yields
\[
             c'\eta(v_j-v_i)^2\le o(\eta^2)(v_j-v_i)+O(\log m/m).
\]
Thus $v_i=x_-+o(\eta)$ and $\log g_i(W_s)\ge\log g_i(W')\ge mF(v_i)-o(m\eta^3)$. This argument gets a lower bound on an unweighted coefficient without any near-edge local law.

Take $k'=s-l$ for $l=\lceil m t_m\rceil$. It lies strictly between $i$ and $s$. With $\theta=l/(s-i)$, log-concavity of $H$ and (4) of containment.md give
\[
 \log g_{k'}(W_s)-\log g_s(W_s)\ge
             \theta(\log g_i(W_s)-\log g_s(W_s))-O(\log m).
\]
The third line of (5) bounds the left side from above by $\log G_{k'}-\log G_s+O(\log m)$. On division by $\theta$ the logarithmic error is $O((\eta/t_m)\log m)=o(m\eta^3)$. Also
\[
        (\log G_s-\log G_{k'})/\theta
                 =m(r-v_i)F'(r)+o(m\eta^3)
\]
by the same Taylor estimate at $r$. Hence $\log T_s\ge m[F(v_i)-F(r)+(r-v_i)F'(r)]-o(m\eta^3)$. Replacing $v_i$ by $x_-$ costs $o(m\eta^3)$ by the derivative equation. This proves (7). The argument only requires an event on the coupled spaces with the indicated failure bound, since its conclusion depends on $W_s$ alone.

We record two more consequences on the same events:
\[
 \log\lambda(W_s)=2F'(r)+o(\eta^2),\qquad
 \frac{N_1+N_2}{m}=r-x_-+o(\eta) .                             \tag{11}
\]
Here the second statement includes an occupation measurement in the normalized projected state on $W_s$ at total $n$, and $N_1,N_2$ refer to the first two Takagi directions. Indeed in (9) removing the region $|v-x_-|<\epsilon\eta$ for fixed $\epsilon>0$ costs at least $c_\epsilon\eta^3$ in the maximum. In the critical case use (3) for large $(r-v)/\eta$ and on bounded intervals the uniform limit of (9) divided by $\eta^3$, namely $y^2/2-Ly^3/6$ at $y=(r-v)/\eta$, whose unique maximum on $y\ge0$ is at $2/L$. In the fixed case use the unique maximum directly. This gap also implies the first equality of (11), since decreasing the allowed log top eigenvalue by any fixed multiple of $\eta^2$ would reduce the maximum in (4) by order $\eta^3$, contradicting (7). In (4) the summand at $i$ bounds the **unnormalized** probability weight of $2i$ photons on all modes after the first two. This follows from the same coefficient comparison separately at that exponent. Thus any fixed deviation $\epsilon\eta$ in the second part of (11) costs at most $\exp(-c'_\epsilon m\eta^3)$ on the good event. In the presence of exact multiplicities the same bound applies to any choice of Takagi basis.


## 3. A uniform bound on the information in the orientation

Return to sequences converging to the critical ratios. Write $L_{n,S}=T_s L_{\rm in}$ as in containment.md, and let $V$ be the Haar orientation on $W_s$. Conditional on that plane, $L_{\rm in}$ is the density for the clicked orientation and the complementary orientation remains uniform. Write $B_J,p_W(J),R_J$ as in (2) there. We show
\[
 \begin{split}
  &\mathbb E_{T_s}\mathbb E_V L_{\rm in}\log L_{\rm in}
                                    \le C(1+m\eta_+^4),\\
  &\mathbb E_{T_s}\mathbb E_V |L_{\rm in}-1|=o(1)
                              \qquad\text{if }m\eta_+^4\to0.    \tag{12}
 \end{split}
\]
Here $\mathbb E_V$ denotes the unweighted rotation average. We give finite bounds as well.

Take $M=m^{10}$ and call a plane good if $g_i/g_s\le M G_i/G_s$ for every $0\le i\le 2s$. By (5) its bad probability under $T_s$ is at most $(2s+1)/M$. Use
\[
       D_0=\left\lceil (m^2\lceil\log_2(m+1)\rceil)^{1/3}\right\rceil.
\]
In $0\le l\le s$ partition $l$ into $q$ positive parts $d_i$ equal to $D_0$ except possibly a final smaller one. As in (6)–(8) of containment.md,
\[
 \frac{g_{s+l}g_{s-l}}{g_s^2}\le
 U_l=[(4s+1)M]^{q+2}\frac{G_{s-l}}{G_s}
                              \prod_i\frac{G_{s+d_i}}{G_s},
 \qquad
 \sum_{j\ge J}p_W(j)\le
 (2n+1) u^{-J}\sum_{l=-s}^s u^{2l} U_{|l|}                     \tag{13}
\]
on a good plane, for every $u>1$. This uses only the relative ratio bounds on good planes. Apply (3) to the decreasing side and the positive-direction Taylor bound on each part of the increasing side. Since $\sum d_i^2\le l^2$, $\sum d_i^3\le lD_0^2$, and $D_0\asymp m t_m$, this gives
\[
             \log U_l\le C\log m+C t_m^2 l+
                           C\eta_+ l^2/m-c l^3/m^2.             \tag{14}
\]
In particular, with sufficiently large fixed $K$ and $J\ge K m(\eta_++t_m)$,
\[
                   \sum_{j\ge J}p_W(j)\le e^{-c_1 J^3/m^2}.      \tag{15}
\]
To see this explicitly put $\log u\sim a_0(J/m)^2$ with a sufficiently small fixed $a_0>0$. On $|l|\le J/4$, $(2l-J)\log u\le -a_0 J^3/(4m^2)$, which dominates the positive terms in (14) for large $K$. For $|l|\ge J/4$, $2|l|\log u\le 64a_0|l|^3/m^2$ (using a factor two of slack). Choose $a_0$ so this is below $c |l|^3/(2m^2)$, then $K$ so all other positive terms, including logs of the polynomial factors, are absorbed. The same proof works if $\log u$ is between half and twice its indicated value. Thus (15) can use rational $u=1+j/m^3$ with $1\le j\le m^3$, by taking $a_0$ small enough for the bounded $n/m$ range.

By the central and tilted contour estimates in [rates.md](rates.md) and Section 2 of containment.md, for a sufficiently small fixed $\epsilon_0>0$,
\[
 B_J\le C_0\exp(C_0 J^4/m^3)\quad (0\le J\le\epsilon_0 m),
 \qquad \sup_{J\le o(m^{3/4})}|B_J-1|\to0.                      \tag{16}
\]
The latter means the supremum through any cutoff of that order. Indeed the two finite quadratic coefficients are identical for the flat and positive-composition groups at actual $n,h$, and the prefactor ratio tends to one along every sequence $J=o(m)$. For the bound on a fixed small interval use the uniform contour upper bound and flat Stirling lower bound there. Also
\[
                      \sum_{J>\epsilon_0 m}R_J\le e^{-c_2 m}
\]
for sufficiently large $m$ by the limiting strict rate inequality (13) of twocopy.md away from zero, using its integer certificate.

Now $\mathbb E_V L_{\rm in}^2=\sum p_W(J)B_J$. Through $K m(\eta_++t_m)$ use (16) and $\sum p_W=1$. This part is bounded by $\exp(C(1+m\eta_+^4))$ and at most $1+o(1)$ in the TV regime in (12). The intermediate range through $\epsilon_0m$ costs $o(1)$ by (15)–(16) after decreasing $\epsilon_0$ and increasing $K$. For the final range write $Z=\sum_{J>\epsilon_0 m}p_W(J)B_J$. We have
\[
         \mathbb E_{T_s}\sqrt Z\le
           \left(\mathbb E_{\rm Haar} T_s^2 Z\right)^{1/2}
                       \le e^{-c_2m/2}
\]
by (2) of containment.md. Thus except for a negligible set including bad planes the second moment is bounded as stated for its first part. Jensen under the $L_{\rm in}$ weighting bounds relative entropy by the log second moment. On exceptions the entropy is always at most $\log D_n(h)=O(m)$ since $L_{\rm in}\le D_n(h)$, so their contribution vanishes. Likewise Cauchy–Schwarz on the variance and the bound 2 on mean absolute error on exceptions give the second part of (12).

For use in the finite error test, let $A_J$ denote the minimum of 1 and the rightmost expression in (13) over the indicated rational grid. For integers $0\le J_0\le J_1\le n$, (2) of containment.md and the two Cauchy–Schwarz steps in that proof give the finite inequality
\[
 \mathbb E_{\rm Haar}|L_{n,S}-T_s|\le
 \frac{2(2s+1)}{M}+
 \sqrt{\max_{J\le J_0}|B_J-1|
                    +\sum_{J_0<J\le J_1} B_J A_J}
                    +\sqrt{\sum_{J>J_1}R_J}.                    \tag{17}
\]
Thus taking the best upper bound over integer cutoffs gives $o(1)$ in the TV regime, since cutoffs around $K m(\eta_++t_m)$ and $\epsilon_0 m$ have the just-proved estimates.

## 4. Back to physical masks

It is enough to use a central window $|n-mr_m|+|h-m r_m/(1+r_m)|\le K\sqrt{m\log m}$ with arbitrarily high polynomial accuracy by taking $K$ fixed sufficiently large. This follows from the Chernoff and geometric conditioning bounds in sampler.md. On that window the formula for $F''$ gives
\[
 \eta=\frac{2-a_m(3+r_m)}{2(a_m+r_m)(1+r_m)(2+r_m)}
                      +O(\sqrt{\log m/m})
 =\frac{a_m(1+r_m)\Delta_m}{2 r_m(a_m+r_m)(2+r_m)}
                      +O(\sqrt{\log m/m}).                       \tag{18}
\]
The multiplier of $\Delta_m$ tends to $1/(\rho(\rho+2)^2)$. Thus (12) gives the stated orientation bounds on central sectors. Averaging over all counts gives the same information upper bound, since the positive log likelihoods $L_{n,S},T_s,L_{\rm in}$ have positive log parts bounded by $(m+n)\log 2$ in their respective experiments. More explicitly these densities are bounded by $D_n(m)$, using for $T_s$ the containment probability formula and for $L_{\rm in}$ the inner composition dimension bound. The second moment of $n$ is $O(m^2)$, so Cauchy–Schwarz on the window complement suffices. For negative log parts use $\int q(\log q)_-\le1/e$ for a density $q$.

If $\Delta_m/t_m\to+\infty$, (7)–(8), (18) give convergence in (1) first for $\log T_s$. The convergence is in $L^1$ by the arbitrary polynomial accuracy and the preceding log bounds. The argument is uniform by subsequences in the central ratios. The true conditional density on the plane is exactly $T_s$. Since $m\eta^4=o(m\Delta_m^3)$ on the window, (12) plus the negative log bound gives (1) for $\log L_{n,S}$ as well. The change to $\log\ell$ is the log ratio $\log[P(n\mid U,S)/\overline P(n\mid S)]$ subtracted from this. Its mean absolute value is at most $2H(n)=O(\log m)$ by conditional entropy and the entropy bound from comparison with a geometric law of the same mean. This proves (1), including the constant by substituting (2) and (18).

For every fixed proposed mask the Haar probability of $\ell>\exp((C_\rho-\epsilon/2)m\Delta_m^3)$ is at most the reciprocal threshold by Markov. Apply (1) and a union bound, as in separation.md. The event can also be replaced by a polynomially evaluable one using $T_s$ and the union over a central range of possible totals, at only a polynomial cost in the false positive bound. In the fixed strict case (7) gives the positive rate $D_*$ for the log subspace density divided by $m$ under the tilt, with the limiting ratios used in its formula. The same test then works with any exponent smaller than this subspace rate. The true full-mask log likelihood per mode is at least that rate up to $o_P(1)$ by the negative log and entropy bounds. For fixed strict parameters the additional rate is now identified by [entropy.md](entropy.md) as $\mathcal I(1)-D_*$. Indeed under the true law the full log likelihood per mode has this file’s subspace term plus the log orientation factor per mode up to the log cost of forgetting the photon total divided by $m$. The latter vanishes in $L^1$ by the entropy-of-total argument above. The subspace term converges also in $L^1$ by (7) with polynomially small exceptional probability, bounded positive log per mode at bounded density from the coefficient formula, and exponential tails of the total. For arbitrary total its positive log is at most $\log D_n(m)$ by the uniform-occupation containment probability. Its negative part has bounded mean by the likelihood identity.

## 5. Polynomial sampling inside the window

Assume $(\Delta_m)_+=O(t_m)$. On the central windows above, (6) and (18) bound $T_s$ by $m^B$ with probability tending to one under its own weighting, for some fixed $B$. Meanwhile $m\eta_+^4=o(1)$ so (12) gives the needed mean absolute error. Use the sampler of Section 5 of containment.md with cap $m^B$ in place of $m$ and the corresponding multiple of the trial count. The estimates imply vanishing averaged error for the unnormalized capped likelihood. We spell out a finite-size choice to make this algorithm effective even if the sequence constants are unknown.

At retained $n\le m^2$ take $l=D_0$. Define
\[
         H=\left((2l+1)M G_{s+l}/G_s\right)^{1/l}.
\]
For the proposed cap $m^B$, test
\[
        (s+1)M\,G_i H^{s-i}/G_s\le m^B
                                  \qquad(0\le i\le s).            \tag{19}
\]
By (4)–(5), using Markov separately with multiplier $M$ at $s+1$ smaller-plane coefficients and one top-eigenvalue bound, this test certifies
\[
 \mathbb E_{\rm Haar}(T_s-m^B)_+
                \le\Pr_{T_s}(T_s>m^B)\le(s+2)/M .
\]
If (19) fails use upper bound 1 on the cap error. Add the cap error to (17), clipping the sum to 2. For dimensions $m,k,h<2$ in any one position, use the trivial error bound 2 except for vacuum, with exact error zero. Weight sectors and include the omitted mass as in the finite test of containment.md. Try successive integers $1\le B\le m$, taking the first one passing the required average error test. If none pass use the finite fallback there.

The proof of (6) with $l=D_0$ gives exactly the needed polynomial bound on the left of (19), uniformly on the central windows for some fixed $B$. Thus the first passing exponent is bounded as a function of the fixed sequence and tolerances, and the fallback is used at only finitely many sizes. Everything in the tests takes polynomial time. In (19) raise to the power $l$ for rational comparisons, and use rational upward rounding to error $1/m$ on each of the two final roots of (17). The rational grid in (13) and the cutoffs have polynomial cardinality with polynomial-bit numbers by the same factorial and power bounds as in containment.md. Tightly enough rounded physical means shift the density by $O(1/m)$ and the same proof applies. With the first passing cap, choose matrix and probability accuracy as in containment.md using the new trial count, all with polynomially many bits. This proves the full TV guarantee for every size along the sequence. The [reference executable](classical_sampler.py) uses the shorter fixed-parameter test in containment.md.

In particular, if the ratio $(\Delta_m)_+/t_m$ is unbounded, then along a subsequence (1) rules out **any** fixed polynomial number of independent-of-the-circuit candidates for nontrivial fixed accuracy. Together with (19) this yields the asserted sharp scale for this class, while the unrestricted sampler of [theorem.md](theorem.md) uses the input circuit in constructing candidates.

