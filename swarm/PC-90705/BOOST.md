**Summary — proved.** For every spin in S.1, a lattice boost identity forces the spin spectrum to concentrate at the wave speed at almost all large scales on a logarithmic scale. The estimate is uniform over all thermodynamic limit points. Its proof uses the response to imaginary alternating column shifts and positivity of an energy-weighted spin spectral measure. This appendix and the next two give a sharp lower estimate at spin one. The spin-$1/2$ proof in §§1–10 of [NOTES.md](NOTES.md) is independent of them.

# Appendix Z. A boost identity for local thermodynamic limits

## Z.1. Two conserved quantities — proved

Use [FUSION.md](FUSION.md) S.1–S.5 and [HIERARCHY.md](HIERARCHY.md) T.2–T.5 with any fixed $m$. Write $h_i=h_{i,i+1}$, $\mathcal J_i=\mathrm i[h_{i-1},h_i]$, $\mathcal J=\sum_i\mathcal J_i$ and $v=\pi$. Thus $\mathrm i[H,h_i]=\mathcal J_i-\mathcal J_{i+1}$. We use the *left* shift of S.3, relative to the vacuum, to measure phase $p$. The operators $H,\mathcal J$ and this translation commute. On joint levels of excitation energy $\epsilon$, with $\mathcal J$ eigenvalue $j$, the following restrictions hold on limits of their triples $(p,\epsilon,j)$ as $N\to\infty$, for $|p|$ and $\epsilon$ sufficiently small:
\[
              v |p|\le\epsilon+C_m\epsilon^2,\qquad
              |j-v^2 p|\le C_m\epsilon^2.                       \tag{Z1}
\]
We also have, on the vacuum, for $B_i=e_\infty-h_i$, $A_i=[B_i,B_{i+1}]$,
\[
 c_N=\omega([B_i,A_{i+1}]),\qquad d_N^{\rm loc}=\omega([B_i,A_i]),\qquad
                   3 c_N+d_N^{\rm loc}\longrightarrow0.           \tag{Z2}
\]
Here and below $\omega$ on a ring is its simple ground state. The quantities in (Z2) use local commutators, with no $N$ from rescaling.

We prove these facts. Normalize the equal-spin vertex by the bulk function of S.4, using the same factorial normalization in numerator and denominator. Near zero write the logarithm of the checked vertex after this division as $zB_i+z^3 C_i+O(z^5)$. Only odd powers occur by inversion and $f(z)f(-z)=\Phi(z)$ near zero, from the boundary modulus and analytic continuation. Insert column shifts $s_i$ at site $i+1$. Write $\mathscr D$ for the logarithmic derivative of the normalized row in the uniform spectral variable at zero, with the inverse on the right. Generalizing (H4) of [STRESS.md](STRESS.md),
\[
 \mathscr D=\sum_i B_i+\sum_i s_i A_i+
   \sum_i s_i^2\big(3C_i+\tfrac12[B_i,A_i]\big)
       +\sum_i s_i s_{i+1}[B_i,A_{i+1}]+O_N(\|s\|^3).             \tag{Z3}
\]
Indeed for computing any displayed monomial including the uniform derivative keep one unused vertex at zero, possible for $N\ge4$. Move auxiliary exchanges to the right to write the row as the ordered product of the checked vertices in increasing cyclic order after that zero, followed by the shift. The left logarithmic derivative on one factor gives $B_i+3s_i^2 C_i$ conjugated by the preceding factors. Expanding the nearest and next nearest of those conjugations gives (Z3).

For uniform shifts this proves that $\sum_i A_i=-\mathrm i\mathcal J$ is the second log derivative of the row at zero. This gives commutation and $\mathcal J\Omega=0$ by simplicity and reality. With $r(z)$ the ratio of any joint row eigenvalue to the vacuum one, $g=-\log|r|$, we have
\[
 \epsilon=g_x(0),\qquad -j=\Im(\log r)''(0)=g_{xy}(0),\qquad
            (\arg r)_x=g_y .
\]
For clarity, apply the rectangle calculation of N.1 in [WAVES.md](WAVES.md) with (S4) and small $D=g(1/2)$. At any fixed positive limiting $D$ use height $Y=(2\pi)^{-1}\log(1/D)$, taking the width to infinity. The edge errors on the rectangle and in derivatives near the real segment tend to zero by (S4). There are no zeros in the middle half, since the strip-disc map has $1-|\phi|\ge c\sqrt D$ there and $|r(1/2)|=e^{-D}$. As in (L3) of [TRANSLATION.md](TRANSLATION.md), the zero-edge sine series has first term $\sin(\pi x)(a\cosh(\pi y)+b\sinh(\pi y))$ with $a=D+O(D^2)$, $|b|\le D+O(D^2)$, and all remaining terms cost $O(D^2)$ in derivatives through order two at $y=0$, in the limit. Indeed each odd boundary coefficient of index $k$ is bounded by $k$ times the first on each horizontal side by positivity, the even indices vanish by reflection, and the extra decay is $e^{-(k-1)\pi Y}$. Thus $\epsilon=\pi D+O(D^2)$, $j=-\pi^2 b+O(D^2)$ and $p=-b+O(D^2)$ modulo $\pi$, by integrating to $x=1/2$. For small $p$ the representative is fixed. At limiting $D=0$ use compact convergence with derivatives as in (Y2), giving zero limiting energy and current. By (S7) these cases suffice, proving (Z1).

For uniform shifts the second coefficient in (Z3) on the vacuum divided by $N$ gives
\[
                  3\omega(C_i)+d_N^{\rm loc}/2+c_N=o(1).            \tag{Z4}
\]
Indeed this coefficient before division is half the third derivative at zero of the normalized vacuum log eigenvalue. Its real part is bounded by $O_m(1)$ by (S6), the Poisson formula and inversion. In more detail, $\log|\Lambda_0(z)/f(z)^N|$ is bounded on the physical strip by (S6) and the Poisson formula, and extends harmonically with a uniform bound through zero onto a fixed small disc by (S4). Use interior derivative bounds and reality of the coefficients on the vacuum.

For alternating shifts $s_i=(-1)^i z$ denote by $\mathscr d(z)$ the eigenvalue of (Z3) continued from the vacuum, simple at zero. Its right eigenvector derivative with zero vacuum component is $\frac12\sum_i(-1)^i B_i\Omega$. This follows by commuting $\sum_i B_i$ through this sum, as in H.2. The first eigenvalue derivative vanishes. By stationarity under translation and reflection,
\[
   \omega([A_i,B_{i+l}])_{l=-1,0,1,2}
            =(-c_N,-d_N^{\rm loc},d_N^{\rm loc},c_N).
\]
The linear coefficient of (Z3) on the eigenvector derivative contributes $(c_N-d_N^{\rm loc})/2$ per site at second order, by reality and antisymmetry of $A_i$. Thus
\[
        N^{-1}[z^2]\mathscr d(z)=3\omega(C_i)-c_N/2 .             \tag{Z5}
\]

## Z.2. Alternating column shifts — proved

We show that (Z5) is $o(1)$, proving (Z2) by subtraction. Take $z=\mathrm i t$, $t$ real. Use the mixed rows of T.2 with the same alternating shifts. They again commute by Yang–Baxter, and the adjoint relation in the spectral variable holds because $1-\overline{u\pm\mathrm i t}=1-\bar u\pm\mathrm i t$. They therefore have the eigenline of $\mathscr d(\mathrm i t)$ near $t=0$. Write $\Lambda_r(u;t)$ for the unnormalized eigenvalues on it. For each fixed $r,N$ they stay zero free in the entire closed strip for sufficiently small $|t|$ by (T4), polynomiality and the unchanged leading term. They are even in $t$ by one-site translation. Define
\[
 h_r(y;t)=2\log|\Lambda_r(\mathrm i y;t)|
           -\tfrac N2\sum_{\pm}\log\Phi_r(\mathrm i(y\pm t)).
\]
At zero these are $h_r^N$ of (T8). Near zero the Poisson calculation (T5) uses the two bulk functions at $u\pm\mathrm i t$ with equal counts. Fusion (T6) has the same local factors, now evaluated at the shifted arguments. Thus (T7) applies separately to each of the two sets of columns. On the boundary the product of the two eigenvalues in (T6) is still the absolute square of one. The difference from the singlet term is positive at $t=0$ for $r\ne m$ or $y\ne0$. Hence for each fixed such $r,y$ near zero twist-free displacement the equation is (T8) with drive
$\tfrac12(d_N(y+t)+d_N(y-t))$, where $d_N(y)=-N\log|\tanh(\pi y/2)|$. For $r=m,y=0$ the difference vanishes to order at least $N$ in $t$ by fusion.

For $V_r=\partial_t^2 h_r|_{t=0}$ we get
\[
       V_0=0,\qquad V_r=p_r^N(\mathcal S V_r-1_{\{r=m\}}d_N''),\quad
       d_N''(y)=N\pi^2\cosh(\pi y)/\sinh^2(\pi y),               \tag{Z6}
\]
with continuous extension of the product at zero, and $p_r^N=1-e^{-h_r^N}$. All differentiations under the convolutions for fixed $r,N$ are justified by polynomiality and nonvanishing as in X.1.

For fixed $N$ the $V_r$ are bounded uniformly in $r,y$. To see this, divide each local vertex by the positive square root of its $\Phi_r$ on the imaginary line. The resulting unitaries have first two derivatives in $t$ bounded by constants depending only on $m$ from the at most $m$ factors of (T3), each with $j\ge1$. Thus the normalized row has norm and derivative norms at most $C_{m,N}(r+1)$. Its expectation on the continued unit eigenvector has the same bounds since the line is determined by an operator independent of $r,y$. At zero displacement the normalized eigenvalue has modulus at least $r+1-m$ for $r>m$ by (T9), and at least one for all $r$. This gives the claimed bound.

In (Z6) the source $p_m^N d_N''$ is uniformly bounded in $N,y$ by (T8), since $p_m^N\le C_m|\tanh(\pi y/2)|^N$. At large $|y|$ use $N e^{-\pi |y|}\exp(-2N e^{-\pi|y|})\le C$. By $p_r^N\le q_r$ of T.5 and the all-visits bound there, $\|V_r\|_\infty\le C_{r,m}$ uniformly in $N$ for every fixed $r$. In particular (Z6) gives
\[
          |V_m(y)|\le C_m |\tanh(\pi y/2)|^N(1+d_N''(y)).
\]
Now take the real part of the normalized log eigenvalue in the strip, differentiate twice in $t$ at zero, and take the boundary derivative at zero as in S.4. Its boundary value on both edges is $V_m/2$, vanishing as $O_N(|y|^{N-2})$. The last display gives a bound $O_m(1)$ on the integral against $\cosh(\pi y)/\sinh^2(\pi y)$, using four powers at zero for $N\ge4$ and the exponential decay in the kernel at infinity. The result is $\partial_t^2\Re\mathscr d(\mathrm i t)|_0$, with the bulk subtraction already included in (Z3). By reality of (Z5) this proves the desired $o(1)$ per site.

## Z.3. The boost on the infinite line — proved

Take any sequence of even rings tending locally to a state. We use the same $\omega$ for this limit and allow further subsequences in calculations of spectral measures. No purity is assumed. Local observables with the inner product $\omega(X^*Y)$ modulo its null space and completed give the vacuum Hilbert space, with vector $\Omega$ of the identity. Time evolution $\tau_t$ and spatial shifts exist there, preserving the vector. In fact (14) with the bond norm of S.1 and Duhamel give norm limits on local observables by cutting an increasing interval and comparing with larger intervals. Invariance and continuity follow by local approximation. The same applies to the evolution of the conserved current $\mathcal J$, by the identical commutator iteration with bounded three-site terms. The limiting evolutions commute by the finite-ring identities.

Put $\delta_H=\mathrm i[H,\,\cdot\,]$ and likewise for $\mathcal J$. Use also the derivation
\[
                     \delta_B X=\mathrm i\sum_l l[h_l,X] .
\]
The sum is finite on local observables and norm convergent on products of their fixed-time evolutions by (14). We claim
\[
                  \omega(\delta_B X)=0,\qquad
         \delta_B\tau_t X=\tau_t(\delta_B X-t\delta_{\mathcal J} X).       \tag{Z7}
\]
For the second identity first take $X$ local. Use a truncated sum with coefficients $l\chi(l/R)$, with $\chi$ smooth compactly supported and equal to one near zero. The commutator of $\delta_H$ with this derivation is the derivation with the current weighted by the backward differences of the coefficients, by Z.1. Differentiate $\tau_{-s}\delta_{B,R}\tau_s X$ and integrate from $0$ to $t$. The differences are uniformly bounded and converge pointwise to one. The tails on bounded time intervals go to zero by (14), giving the formula since the current evolution commutes with time.

For the first identity consider the energy smear $B(p)=N^{-1/2}\sum_l e^{ipl}B_l$. By reflection, translation and (Z2),
\[
\begin{split}
  2\omega(B(p)^*H_+ B(p))
     &=(1-e^{ip})(c_N e^{ip}+d_N^{\rm loc}
                         -d_N^{\rm loc}e^{-ip}-c_N e^{-2ip})\\
     &=(3c_N+d_N^{\rm loc})p^2+O_m(p^4).                         \tag{Z8}
\end{split}
\]
Indeed $[H,B(p)]$ is the transform of $A_l$ times $1-e^{ip}$. By (Y2) the structure factor for the **centered** bond is bounded by $o_N(1)|p|+C_m|p|^3$ near zero, with zero at zero by the eigenvector property. Thus in the limit its spatial spectral measure there is bounded by $C_m |p|^3dp/(2\pi)$. The whole measure has bounded mass, by the one-site variance of this bond. These assertions follow by testing the finite measures (grid sums with weight $1/N$) against continuous functions, first trigonometric polynomials.

Let $B_R^{\rm cut}=\sum_l l\chi(l/R)(h_l-\omega(h_l))$. The vectors $B_R^{\rm cut}\Omega$ have bounded norms since the transform of the coefficients has modulus at most $C_k R^2(1+R|p|)^{-k}$ for each $k$ by repeated differences. Their norm outside every fixed neighborhood of zero momentum tends to zero, and their projection to zero is zero by absence of an atom on these vectors. Thus they converge weakly to zero by the spectral theorem for the shift. Taking their pairings with $X\Omega,X^*\Omega$ proves the first identity in (Z7), including for fixed-time products by norm convergence of the commutators.

## Z.4. A transport equation — proved

Let $\mu$ be a joint weak limit of the measures
\[
         N^{-1}\sum_p \delta_p\otimes\mu_{N,p}(d\epsilon,dj)
\]
where $\mu_{N,p}$ is the joint spectral measure of $H_+,\mathcal J$ on $Z(p)\Omega$ from Y.2. Their mass is bounded by Fourier orthogonality. Both second moments are uniformly bounded on integration in $p$ by the same orthogonality applied to $[H,S_l^z]$ and $[\mathcal J,S_l^z]$, fixed local operators. Hence there is tightness and convergence against functions growing at most linearly in the spectral variables. On $|p|$ small the limiting measure is of the form $dp\,\mu_p/(2\pi)$, with
\[
    \int d\mu_p\le J |p|,\qquad
    \int\epsilon\,d\mu_p\le J\sigma_p^2/2
\]
almost everywhere, by (Y3),(Y4). The density can for example be obtained as in N.2 by continuous test functions on the spectral coordinates. The restriction (Z1) holds on its support near zero by subsequence compactness. In particular for small positive $p$ the energy is at least $p$. Reflection of the chain takes $(p,\epsilon,j)$ to $(-p,\epsilon,-j)$.

For $G(p,\epsilon)$ smooth with compact support in the small positive momentum interval and in energy we have
\[
          \int\left(\epsilon\,\partial_pG+j\,\partial_\epsilon G\right)
                              \frac{d\mu}{\sigma_p^2}=0 .           \tag{Z9}
\]
Here are details of the weak differentiation. Write $Z[p]$ for the formal sum $\sum_l e^{ipl}S_l^z$ on the line and use $\int g(p)Z[p]\,dp/(2\pi)$ for its smearing $Z[g]$. Smooth tests give norm convergence even with any fixed polynomial weights on the sites. All formulas (Z7) apply to such smearings by (14), since the weighted commutator bound for a translate grows at most linearly in the translation. On the lattice
\[
 \delta_B S_l^z=(l-1) I_{l-1}-l I_l,\qquad
 \delta_B Z[p]=\left(\partial_p-\frac{\cot(p/2)+\mathrm i}{2}\right)
                                                        [H,Z[p]] .
\]
In fact use the current of Y.2 and $\mathrm i[H,Z[p]]=(e^{ip}-1)I[p]$ to expand $-\mathrm i(e^{ip}-1)\partial_p I[p]$. The second equality is understood on tests away from zero. The vacuum spectral pairings of $Z[g]$ are exactly given by $\mu$. For instance $\omega(Z[g]^*\tau_t Z[g])=\int |g|^2 e^{\mathrm i t\epsilon}d\mu$ by the ring formulas and passage to the limit. Insertions of $[H,\,\cdot\,]$ and $[\mathcal J,\,\cdot\,]$ give factors $\epsilon,j$, respectively.

Apply $\omega\delta_B$ to that product and use both parts of (Z7), integrating by parts in $p$ **on the tests**. The resulting identity after a common sign is
\[
 \int e^{\mathrm i t\epsilon}
      \left\{\epsilon\big(\partial_p |g|^2+\cot(p/2)|g|^2\big)
                             +\mathrm i t j |g|^2\right\}d\mu=0 .
\]
By polarization replace $|g|^2$ by any smooth compact test on the interval. Put this test equal to $F(p)/\sigma_p^2$ to cancel the cotangent. Fourier inversion in $\epsilon$ now gives (Z9), also for general $G$ by taking its partial Fourier transform as the momentum test for each $t$. The moment bounds and rapid decay justify integration.

## Z.5. Almost all logarithmic scales — proved

For $p>0$ small put $dW_p=\epsilon\,d\mu_p/\sigma_p^2$, of mass at most $J/2$. For every $\eta>0$ and finite $D>v+\eta$ we have
\[
       \int_0^{p_0} W_p\{v+\eta\le\epsilon/p\le D\}\,\frac{dp}{p}
                                   \le C_{m,\eta,D}.              \tag{Z10}
\]
Here $p_0$ is a fixed sufficiently small constant. All such estimates are uniform over the choice of limiting state. To see this take a smooth $\psi$ on the real line which is constant near zero, zero at large positive arguments, has $\psi'\ge0$ on positive arguments, $\psi'\ge1$ on $[v+\eta,D]$ and derivative there and elsewhere on the positive half-line supported in $[v+\eta/2,2D]$. In (Z9) take $G=g(\log p)\psi(\epsilon/p)$ with compactly supported $g$ and an immaterial cutoff at negative energy. The distributional derivative in $\log p$ of $\int\psi(\epsilon/p)\,dW_p$ equals
\[
                \int (j/\epsilon-\epsilon/p)\psi'(\epsilon/p)\,dW_p .
\]
For sufficiently small $p$ the multiplier before $\psi'$ is bounded above by a strictly negative constant on the support of $\psi'$, by (Z1) and $v^2/u-u<0$ for $u>v$. The derivative is locally bounded there. Integrating between Lebesgue points gives (Z10) by the uniform bound on the primitive, adding a bounded log interval if necessary. The region $\epsilon/p<v-\eta$ disappears at small $p$ by (Z1).

We specify how scales will be selected. For a length $l$ define the quantities
\[
      \int_{a/l}^{b/l} W_p\{v+\eta\le\epsilon/p\le D\}\frac{dp}{p}
               \qquad(0<a<b,\quad D>v+\eta),                     \tag{Z11}
\]
with positive rational $a,b,\eta,D$ satisfying the indicated conditions. Call a sequence of lengths $l\to\infty$ and thermodynamic states **regular** if these quantities tend to zero for all the choices. Each fixed choice has bounded sum over lengths $l=R^j$, $j=1,2,\ldots$ with $b/l<p_0$, for each fixed $R>1$ and a single state, by bounded overlap and (Z10). The sum bound is uniform in the state. Thus out of any growing lists of such geometric lengths, using one possibly different state for each list, one can always select a regular sequence by taking a diagonal selection with increasingly many tests and increasingly small tolerances. This applies as well to any sublists of unbounded cardinality.

For a smooth compactly supported test $f$ on the line write $Q_l(f)=\sum_x f(x/l) S_x^z$ and scale time by $l/v$, denoting it by $\alpha_t^l=\tau_{lt/v}$. Put $C_t f=(f(\cdot+t)+f(\cdot-t))/2$. On any regular sequence
\[
 \begin{split}
 \|(\alpha_t^l Q_l(f)+\alpha_{-t}^l Q_l(f)-2Q_l(C_t f))\Omega\|&\longrightarrow0,\\
 \liminf\|Q_l(f)\Omega\|^2
       &\ge \frac{m}{4\pi}\int_{\mathbb R}|k||\hat f(k)|^2\,\frac{dk}{2\pi},
                 \qquad \hat f(k)=\int f(x)e^{-ikx}\,dx .           \tag{Z12}
 \end{split}
\]
For the first line the lattice Fourier sum of the weights is bounded by $C_q l(1+l|p|)^{-q}$ for each $q$, and divided by $l$ converges to $\hat f(k)$ at $p=k/l$, uniformly for bounded $k$. Use (Y3) near zero and bounded total mass elsewhere to restrict to $a\le l|p|\le b$ with arbitrarily small error. There $\epsilon>D|p|$ costs $O(1/D)$ in squared norm by the first moment. On the remaining frequencies use (Z11), reflection and $\epsilon\ge|p|$ to discard the region outside $|\epsilon/|p|-v|\le\eta$. Inside it the cosine multipliers differ by $O_{t,b}(\eta)$ in the limit. This proves the first line, also on other axes by spin invariance.

For the second line return to (Y5), this time with $r=\delta/|p|$ for fixed sufficiently small $\delta>0$. The same derivative estimate gives, for almost every small $0<p<p_\delta$,
\[
           2\int\varphi(\delta\epsilon/p)\,dW_p
                              \ge m/2-C_m\delta .                 \tag{Z13}
\]
Indeed for large finite widths the right side is first $D_N-C_m\delta-o_{r\to\infty}(1)$ by the proof of (Y3). Take $p_\delta$ small enough to absorb the last error, pass against nonnegative continuous tests on compact subintervals away from zero and use (X1). The multiplier on the original spectral measure is bounded there. On $a\le lp\le b$ the contribution to (Z13) from $\epsilon>D p$ is at most $4J/(\delta D)^2$, and from $v+\eta<\epsilon/p\le D$ tends to zero after integration in $dp/p$ by regularity. On the rest, $d\mu_p\ge\sigma_p^2\,dW_p/((v+\eta)p)$ and $\varphi\le1$. Integrate with the squared Fourier weights of $Q_l$, using reflection for negative $p$. Sending $D\to\infty$, $\delta,\eta\downarrow0$ and then exhausting the $k$-line gives the second line because $v=\pi$.

**Numerical.** [tests/boost.py](tests/boost.py) checks the alternating derivative, commutators, phases, (Z8) and the sign in (Z10) on model characteristics. See [output/boost.txt](output/boost.txt). The transport argument only asserts (Z12) at regular scales. The existence of a scaling limit at every sequence of lengths is not assumed.

