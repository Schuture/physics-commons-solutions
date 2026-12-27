# An applied field and the distribution of cluster size

**Proved.** The following estimates are consequences of the lattice bounds. Write $h$ for the coefficient of each spin in the exponent of the Gibbs weight. Use the infinite-volume plus law and write $m(\beta,h)$ for its one-spin mean. Set
\[
 K_{\beta,h}(x)=\operatorname{Cov}_{\beta,h}(\sigma_0,\sigma_x),
       \qquad \chi_{\rm tr}(\beta,h)=\sum_x K_{\beta,h}(x).
\]
For $\beta\le\beta_c$ the same results hold with free boundary. In fact the difference of extremal one-spin means in a box at any field is at most the corresponding difference at zero field by [Ding–Song–Sun, Theorem 1.1](https://arxiv.org/pdf/2107.09243). At zero field use the bound by the critical plus mean from (A2) and symmetry. This proves uniqueness, by monotone coupling and a union bound for any fixed set.

Take $T\ge0$ small. Write $R=R(T)$ for the first dyadic radius with $Tv_R\ge\epsilon$ in [X2](exponents.md), reducing $\epsilon$ if necessary so $8\epsilon\le\eta_0$ in (A2). For $h\ge0$ small use
\[
 W_j=j^3\sqrt{g_j},\quad S=S(h)=\text{first dyadic radius with } h W_S\ge 1,
       \qquad L=\min(S,R).
\]
The first radius is infinity if its argument is zero. Exclude $T=h=0$. By (A1) both first radii exist at positive arguments and $h W_L\le8$. Recall $U_j=j^3g_j$. Then
\[
 \begin{split}
 m(\beta_c-T,h)&\asymp h U_L,\qquad
     \chi_{\rm tr}(\beta_c-T,h)\asymp U_L,\\
 m(\beta_c+T,h)&\asymp\sqrt{g_L},\qquad
     \chi_{\rm tr}(\beta_c+T,h)\ge c U_L .
 \end{split}\tag{I1}
\]
Also the last susceptibility is at most $C_\delta U_L$ if $hW_L\ge\delta>0$. All constants are uniform as the two parameters vary, with this last dependence as indicated. On the axis $\beta=\beta_c$, these give
\[
  \delta_{\rm iso}=\frac{6-p}{p}\in(3,5),\qquad
  m(\beta_c,h)=h^{1/\delta_{\rm iso}+o(1)},\qquad
  \chi_{\rm tr}(\beta_c,h)=h^{1/\delta_{\rm iso}-1+o(1)} .
\]
The axis conclusions on magnetization and one-arm exponents are in [Li–Mei–Xia, Corollary 1.2, Proposition 1.3](https://arxiv.org/pdf/2612.27027) given the spin hypotheses. [Goel, (2.3), (3.2), Theorems 1.2 and 1.3](https://hexagonmath.org/pdf/2612.03270v3) gives the same axis argument and claims much more, including amplitude limits with a block normalization. We include the argument to track the joint parameter bounds and hypotheses. This part does not need (A6) until passing to logarithmic limits.

## I1. Proof of the magnetic estimates

In finite volume order in the fields and the boundary spins follows by common random-scan single-spin heat bath, since the conditional probability of a plus spin increases. Thus plus limits exist on increasing observables, hence on all local ones by expansion into indicators of sets of plus spins. They are translation invariant by exhaustion. The Griffiths inequalities for nonnegative fields follow by coupling all sites to one extra vertex with the field strengths. Conditioning that vertex to be plus leaves the expectation of each even product unchanged. Include its spin in odd products. This also gives monotonicity in couplings at nonnegative fields, including plus boundary conditions represented as fields.

For any nonnegative field vector $u$, insert $\exp(u\cdot\Sigma)$ into (F3) of [finite.md](finite.md). The result is
\[
  \operatorname{Cov}_{u}(\sigma_a,\sigma_b)
    =G(a,b)\mathbb E^{ab,0}
        \big[(\Phi_{-C_{ab}}(u)/\Phi(u))^2\big]. \tag{I2}
\]
The right side decreases in each field. Indeed the logarithmic derivative of the ratio is the one-spin mean after deletion, extended by zero, minus the original field mean. Thus the derivative is nonpositive by Griffiths. Apply this to a uniform field added to the plus boundary fields. For $h>0$, summing the covariance row in a finite box gives the derivative of the central mean, at most that mean divided by $h$ by concavity and its nonnegative value at zero. Pass to each finite partial sum before taking the full sum to obtain $h\chi_{\rm tr}\le m$. Also $K_{\beta,h}(x)$ for $\beta<\beta_c$ is bounded above by $G_\beta(x)$, by the same identity and free exhaustion. Hence $\chi_{\rm tr}\le C U_R$ for $T>0$ on the disordered side, by (X3).

In a cube with plus shell at radius $L$ the zero-field mean is at most $C\sqrt{g_L}$ by (A2), used with window radius $R$, or with $L$ when $T=0$. The field derivative there is at most the zero-field row sum in the free interior by (I2). This is at most $C U_L$ by (A2). Indeed extend the free interior to a large zero-field torus by Griffiths and condition on disjoint cubes around the two sites of radii a fixed fraction of their distance, as in [C1](cooling.md), then sum (C3). This argument works for both signs of the coupling shift. Thus $m(\beta_c\pm T,h)\le C\sqrt{g_L}$. If $R\le S$ and $T>0$ on the disordered side, integrating the finite-volume derivative bound by $\chi(\beta_c-T)$ instead and using zero spontaneous magnetization gives $m\le C h U_R$. If $S\le R$, then $\sqrt{g_L}\asymp h U_L$ already. This proves all the upper estimates.

For the lower estimate let $l=2^{-a}L$ with $a$ a sufficiently large fixed integer. Then $Tv_l\le\epsilon$ by (A1), using $T v_R\le8\epsilon$ if $T>0$. Thus (C5) and monotonicity give $\chi_l(\beta_c-T)\ge c U_l$. Take the zero-field free law there and add the field $h$ only on $Q_l$. With $D=\sum_{x\in Q_l}\sigma_x$, positivity of spin products and the Wick bound of F1 give
\[
 m(\beta_c\pm T,h)\ \ge\
 \frac{\langle\sigma_0 e^{hD}\rangle_{\beta_c-T}}{\langle e^{hD}\rangle_{\beta_c-T}}
 \ \ge\ h\chi_l(\beta_c-T)
         \exp(-h^2\langle D^2\rangle_{\beta_c-T}/2)
 \ \ge\ c_a h U_L .
\]
Indeed $\langle D^2\rangle\le C W_l^2$ by critical summation and $h W_l\le C$. For the ordered side with $R\le S$ use in addition (X3) at zero field. This proves the magnetization claims.

Finally for either sign the nontruncated pair at positive field or with plus boundary dominates the free pair at $\beta_c-T$ and zero field. Consequently
\[
 \chi_{\rm tr}(\beta_c\pm T,h)\ge c U_l-C l^3 g_L .
\]
The first constant is independent of $a$ in units of $U_l$. By (A1) increasing $a$ makes the last term smaller than half the first. This proves (I1). To pass to logarithmic limits use $\log(1/h)=(3-p/2+o(1))\log S$.

## I2. Cluster size

**Proved.** Let $\phi$ be the infinite free FK law at $\beta_c-T$ and $C_0$ its cluster at zero. Uniformly for $1\le r\le R(T)$ one has
\[
 \phi(0\leftrightarrow\partial Q_r)\asymp \sqrt{g_r},\qquad
 \phi(|C_0|\ge W_r)\asymp\sqrt{g_r}. \tag{I3}
\]
In these estimates one can take any fixed multiple of $R(T)$ on the disordered side, and any fixed positive factor in front of $W_r$, allowing constants to depend on the factors. In particular at criticality the one-arm exponent is $p/2$ and $\Pr(|C_0|\ge n)=n^{-p/(6-p)+o(1)}$.

Here are the details. In the subcritical regime the pair satisfies
$G_{\beta_c-T}(x)\asymp g_{1\vee\|x\|_\infty}$
up to any fixed multiple of $R$. The upper bound is immediate. In [C2](cooling.md) the bound at $\lfloor ar\rfloor$ holds at every large dyadic $r$ with $Tv_r\le\epsilon$. This covers every distance below a small fixed fraction of $R$ by (A1), rounding and axial comparison. For larger distances up to $D R$, use axial log convexity, which gives $G(2n e_1)/G(n e_1)\ge[G(n e_1)/G((n/2)e_1)]^2$ for even $n$. Start at a dyadic $n$ in the covered range comparable to $R$ and double a bounded number of times. At bounded distances use the positive fixed-path lower bound, uniformly for small $T$. At $T=0$ use the critical comparisons directly.

The one-arm upper bound follows by wiring the shell and increasing to critical, then applying (A2). For the other direction let $Z=|C_0\cap(Q_{2r}\setminus Q_r)|$. The pair comparison gives $\mathbb E Z\ge c U_r$. The singleton case of (K3) in [fk.md](fk.md) gives
\[
 \mathbb E Z^2\le
    2\sum_{x,y\in Q_{2r}\setminus Q_r}\sqrt{G(0,x)G(0,y)G(x,y)}
    \le C r^6 g_r^{3/2}.
\]
For the last sum use (A1) and shell summation. On $0<Z<c_0 W_r$ the contribution to $\mathbb E Z$ is at most $C c_0 U_r$ by the one-arm upper bound. Choosing $c_0$ small then applying Cauchy–Schwarz to the rest proves $\phi(Z\ge c_0 W_r)\ge c'\sqrt{g_r}$. This gives the one-arm lower bound. For the size lower bound, apply the last argument with the same $c_0$ for all $r\le R$. Increase $r$ by a large fixed factor $D$ so long as $D r\le R$, using $W_{D r}/W_r\ge c D^{3-q_+/2}$. For $T>0$ and the remaining $r$ comparable to $R$ use the stronger bound (I4) below. This last step avoids circular dependence of $c_0$ on the range of radii. For the upper size bound pay the one-arm probability, then use the first moment of $|C_0\cap Q_r|$ divided by the threshold. The logarithmic conclusion follows by first dyadic crossing as in (I1).

**Computer-assisted (certified for the finite cases).** The [field tests](tests/field.py), [output](tests/field.txt), verify (I2) by enumerating two currents for nonuniform fields, check covariance monotonicity and test the localized bounds for every support. The displayed decimals are numerical summaries. See the FK tests for (K3).


## I3. Beyond the characteristic cluster size

**Proved.** For $\beta=\beta_c-T$, $T>0$ small, and $u\ge1$,
\[
    \phi_\beta\{|C_0|\ge u W_R\}\ge c\sqrt{g_R}\,\exp(-C u^2). \tag{I4}
\]
Here we also use (A1+) for the bubble bound. The useful point for (I3) is the uniform power of $g_R$. The argument applies also with $R=\lceil\xi\rceil$ and $g_R$ replaced by $G_\beta(R e_1)$ using [massive.md](massive.md) and [layers.md](layers.md), independently of the archive. In the proof write $A=g_R$, $W=W_R$, $U=U_R$. For the second interpretation use the analogous quantities at $\beta$. We need only the spin summation estimates on cubes of size $R$, $G_\beta(x)\ge c A$ on such cubes for differences of sites, $\xi\asymp R$ and $\chi\asymp U$. In the second interpretation these follow from the subcritical powers, axial log convexity and the exponential tail. In either interpretation
\[
 H(n)\asymp R^2 A e^{-n/\xi},\qquad
    G_\beta(x)\le C A e^{-\|x\|_\infty/\xi}
        \quad(\|x\|_\infty\ge R). \tag{I5}
\]
Indeed use (W2)–(W3) for the planes and bound the axial moment by its value at $R$ times $e^{-(n-R)/\xi}$, then apply axial comparison.

Fix $k\ge4$ and put $M=\lceil D k\rceil$ with $D$ a sufficiently large fixed integer. Use half-open integer boxes. Take slabs $P,P'$ of thickness $R$ at longitudinal coordinates $[0,R)$ and $[kR,(k+1)R)$, both cut off transversally to $[-2MR,2MR)^2$. Let $B$ range over the disjoint cubes of side $R$ on the integer $R$-grid in the intervening slabs at $[jR,(j+1)R)$, $1\le j<k$, with transverse projection in $[-MR,MR)^2$. Identify each set with its spin sum. For $z\in B$,
\[
 G_\beta(P,z)\asymp U e^{-jR/\xi},\qquad
 G_\beta(P',z)\asymp U e^{-(k-j)R/\xi},\qquad G_\beta(B,z)\asymp U.
\]
For the first two estimates the omitted transverse tails by (I5) are at most $C U(M+1)e^{-MR/\xi}$, a small fraction for $D$ large. All constants are independent of $k$. For the third estimate sum on the cube using the local bounds.

Apply (F9) to $P,P',B,B$ with $w=1_B$. Its extension to nonnegative tests on the four labels follows by taking square roots, summing and applying Cauchy–Schwarz. The unsquared expression on the left is at least $c R^3 U^4 e^{-kR/\xi}$. The sum multiplying $J$ on the right is at most $C R^6 A^2 U^4 e^{-kR/\xi}$, by the bubble bound $\sum_{z,z'\in B}G(z,z')^2\le C R^6 A^2$. Thus
\[
 J(P,P',B,B)\ \ge\ c W^4 e^{-kR/\xi}.
\]
For any four sites the probability that all lie in one FK cluster dominates $J$. Indeed by assigning cluster signs this probability is $J$ plus half the sum over pairings of the covariances of the two pair-connection indicators. These are nonnegative by association. To see association in a finite graph, sequentially condition the individual edges in a fixed order. The opening probabilities increase in earlier edges by the heat bath comparison. The graph is consequently an increasing function of independent uniform inputs (open when the input is above one minus the conditional probability). Apply one-variable association successively. Free limits preserve the assertion, with connection events approximated by finite paths or by an increasing exhaustion coupling. The four-site observation is also used in [Li–Mei–Xia, Appendix A.3](https://arxiv.org/pdf/2612.27027).

Write $Z_a=|C_a\cap Q_{6MR}(a)|$, $N_a=|C_a\cap P'|$. Each cube contributes at most $\sum_{a\in P}\mathbb E[N_a |C_a\cap B|^2]$ to the last bound on $J$. There are $4 M^2(k-1)$ cubes. Their union and $P'$ are contained in $Q_{6MR}(a)$ for every $a\in P$. By disjointness and (I5),
\[
 \frac1{|P|}\sum_{a\in P}\mathbb E[N_a Z_a^2]\ \ge\
   c k W^2 U e^{-kR/\xi},\qquad
 \sup_{a\in P}\mathbb E N_a\le C U e^{-kR/\xi}.
\]
Choose $k=\lceil D' u^2\rceil$ with $D'$ a large fixed constant. Restriction to $Z_a\ge u W$ retains at least half the displayed lower bound.

We give the necessary moment bound explicitly. With $Q=Q_{6MR}(0)$ and $2Q$ the cube of twice its radius, translation gives
\[
 \mathbb E Z_0^5\le |Q|^{-1}\mathbb E\sum_C |C\cap 2Q|^6
   \le |Q|^{-1}\langle \sigma(2Q)^6\rangle
   \le 15 |Q|^{-1}(|2Q|\chi)^3
   \le C M^6\sqrt A\,W^5.
\]
The first inequality averages $\mathbb E Z_a^5$ over $a\in Q$ and counts cluster members there. The second follows by averaging independent signs at the clusters. The third uses F1. Since $N_a\le Z_a$, Hölder gives
\[
 c k W^2 U e^{-kR/\xi}
   \le \mathbb E[Z_0^3 1_{\{Z_0\ge uW\}}]
   \le (C M^6\sqrt A\, W^5)^{3/5}
             \phi_\beta(|C_0|\ge uW)^{2/5}.
\]
Using $U=\sqrt A\, W$, $M\asymp k$ proves (I4).

**Computer-assisted (certified for the finite cases).** [Slab tests](tests/slab.py), [output](tests/slab.txt), check (F9) for sums with repeated sets, the comparison to common-cluster probabilities, disjoint slab summation, the sixth moment and Hölder on paths and ladders.

