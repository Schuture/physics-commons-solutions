# Occupation estimates with a variable weight

**Proved, independently of the model-specific thermal arguments.** This supplement gives two finite inequalities for two currents. They control a conditional mean by a resolvent and bound the exponential moment of the actual occupation using a trace of degree **four** instead of the degree-two trace in (DC7). In particular the local smeared estimate at the end uses just the weak spin bounds of (A1). These inequalities are separate from the proof of (DC1). I include them since the double-current occupation is exactly the response to adding bonds between two copies of the system. The starting one- and two-visit estimates are (F1) and [Aizenman and Duminil-Copin, Proposition A.3](https://arxiv.org/pdf/1912.07973v4). For higher polynomial moments compare [Zahid (4.11)–(4.14)](https://hexagonmath.org/pdf/2612.02821v1). The estimates here do not prove a unit-coefficient chain bound for all individual lists of visits.

## RP1. Statements

For a finite ferromagnetic Ising model $F$ at zero field take site weights $r_i\ge0$, $P=\operatorname{diag} r$, $r(C)=\sum_{i\in C}r_i$, $B=\sqrt P G\sqrt P$, $\rho=\|B\|<1$. Write
\[
  \mathcal R=G+G P G+G P G P G+\cdots,\qquad
  M=\sqrt P B(1-B^2)^{-1}\sqrt P .
\]
In the double current of sources $ab,\varnothing$, reveal the component $T$ of $a$ in the **first current only**. Let $C$ be its component in the union. Then
\[
 \boxed{\displaystyle G(a,b)\mathbb E^{ab,0}
   \exp\left[\left(1-\frac{2\rho}{1-\rho^2}\right)
             \mathbb E^{ab,0}(r(C)\mid T)\right]
               \le \mathcal R(a,b).}                                  \tag{RP1}
\]
This is informative for $\rho<\sqrt2-1$. The conditional expectation is at least $r(T)$. For a nonnegative test $f$ let $\mathbb E^{ff,0}$ mix the experiments with weights $f_a f_b G(a,b)/G(f,f)$, assuming the denominator positive. For an absolute $c>0$, if $\rho\le c$,
\[
                   \mathbb E^{ff,0}e^{r(C)/2}
                       \le C_0 \exp(C_0\operatorname{tr} B^4).          \tag{RP2}
\]
As usual expressions multiplied by a zero source mass are interpreted as zero.

## RP2. A Gaussian comparison

Consider two independent layers with horizontal interaction matrices $K_1,K_2$ (each unoriented edge counted once), spin vectors $X,Y$ and zero-field matrices $G_1,G_2$. Add the vertical weight $\exp(X^T P Y)$ and let $\Psi$ be its expectation under the product law. Replacing $Y$ by a centered Gaussian with covariance $G_2$ can only **increase** the ordinary two-point functions in the $X$ layer. Equivalently the effective Ising interaction $K_1+P G_2 P$ on the first layer, ignoring the diagonal, bounds those pairs from above.

Indeed the change in log weight of $X$ is the even function
\[
   H(X)=\tfrac12 X^T P G_2 P X-\log \mathbb E_2 e^{X^TPY}.
\]
It is supermodular on spins. Its smooth extension to the cube has nonnegative mixed second derivatives at distinct indices by [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243) in the real fields $P X$. Use FK for the **original coupled model**, and tilt its joint spin and partition law by $e^H$. Conditional on the partition, this is an even weight on fair cluster signs with increasing one-site odds, since identifying sets of coordinates preserves supermodularity. Hence all conditional sign means vanish and sign pairs are nonnegative. For instance the latter follows by comparing the one-sign conditionings with monotone heat baths on the other signs. The mean weight over the independent signs can only increase on merging clusters, since the merge is conditioning on equality, whose tilted probability is at least $1/2$. Thus the weight on FK configurations is increasing. The unperturbed FK configurations are positively associated by their increasing conditional odds, using single-edge updates from zero with independent uniforms, as in [fk.md](fk.md). Therefore the tilted probability of any connection is at least its original value. The tilted spin pair is at least this tilted probability since connected signs coincide and all the other conditional pairs are nonnegative. This proves the comparison.

For use with identical initial layers, let $\Psi_F$ use $F,F$ and $\Psi_{F-D}$ use the two layers missing a vertex set $D$. We have
\[
       0\le\log(\Psi_F/\Psi_{F-D})\le M:(G-G_{F-D}),                  \tag{RP3}
\]
where $M:N=\operatorname{tr}(MN)$ on symmetric matrices. Here is a derivation. Write $S=P G P$. First weaken the horizontal bonds to isolate the vertices of $D$, one layer and one bond at a time. At an intermediate stage let $J$ denote the interaction in the layer being varied. The derivative of $\log\Psi$ in that bond equals its mean with vertical interactions minus its mean in $J$. This is nonnegative, and by the comparison it is at most the corresponding derivative of
\[
       \log \mathbb E_J e^{X^T S X/2}.
\]
Indeed the other layer without vertical bonds is dominated by $F$. For a whole weakening $J_+\to J_-$ the decrement of this last log equals
\[
 \tfrac12\int_0^1 S:(G_{J_++s S}-G_{J_-+s S})\,ds .                   \tag{RP4}
\]
Diagonals of $S$ are constants and present no problem. Put $D_s'=G_{J_++s S}-G_{J_-+s S}$, and $Q_s=G+ s G S G+\cdots$. For $\rho<1$ the series converges on $[0,1]$. Entrywise,
\[
 G_{J_\pm+s S}\le Q_s,\qquad
 (D_s')^\cdot \le Q_s S D_s'+D_s' S Q_s .
\]
For the first inequality differentiate in $s$, using (F1) to bound the derivative of a Gram matrix $A$ by $A S A$, and compare with the equality $Q_s^\cdot=Q_s S Q_s$. For the second, subtract the exact derivative equations. The contribution from the fourth cumulants is nonpositive by their monotonicity in [finite.md, F1](finite.md), and the difference of the two quadratic products gives the asserted bound. Comparison with a solution of the equality gives
\[
 D_s'\le(1-sG S)^{-1}D_0'(1-s S G)^{-1}.
\]
For either comparison the positive part of the entrywise excess has maximum bounded by a constant times its time integral, by expanding products on nonnegative bounded trajectories. This gives the inequalities directly. Integrating the two resolvents against $S$ in (RP4) gives $M=S+S G S+\cdots$ by the power series. Thus the loss in that layer is at most $M:D_0'/2$. Sum over both layers. The remaining cost of deleting the isolated vertices is $\sum_{i\in D}\log\cosh r_i\le\sum_{i\in D}r_i^2/2$, covered by the diagonal terms on $D$ in (RP3) since $M_{ii}\ge r_i^2$.

## RP3. Conditioning on one component

For any fixed set $T$ take two vacua and remove all components of the union meeting $T$, leaving a random vertex set $V'$. Define
\[
                Q_T=G-\mathbb E G_{V'},\qquad q_i=(Q_T)_{ii}.
\]
This is a positive semidefinite matrix. Expose one component at a time at the next still present member of $T$. By (F2) each conditional expected loss is a rank-one nonnegative matrix. In particular $Q_T(i,j)\le\sqrt{q_iq_j}$. By the two exposure orders, $Q_T(i,j)$ is the mass hitting $T$ for $ij,\varnothing$ as in [Zahid, Lemma 4.1](https://hexagonmath.org/pdf/2612.02821v1), since on a miss all removed components carry zero sources.

Now $T$ is the first-current component specified in RP1. Conditionally, outside $T$ the first current is a vacuum on $F-T$ and the second a full vacuum. The expectation of $G-G_{F-C}$ in this conditional law is entrywise at most $Q_T$. In fact $G(i,j)$ minus the conditional expectation of $G_{F-C}(i,j)$ is the unnormalized hit mass for a full $ij$ current with a vacuum on $F-T$. On a miss expose the union at $T$ first to see the stated complementary mass. Apply (F5) with $T$ isolated in the smaller graph. Its diagonal $b_i=\Pr(i\in C\mid T)$ satisfies $q_i\le2 b_i$ by the same comparison with repeated marks, as in the proof of (F6). Thus
\[
 \begin{aligned}
 \mathbb E[\log(\Psi_F/\Psi_{F-C})\mid T]
 &\le \sum_{i,j} M_{ij}\sqrt{q_i q_j}
 \le\frac{\rho}{1-\rho^2}\sum_i r_i q_i\\
 &\le \frac{2\rho}{1-\rho^2}\mathbb E[r(C)\mid T].
 \end{aligned}
\]
Jensen conditionally on $T$, followed by (DC9) and the entrywise resolvent bound there, proves (RP1).

## RP4. An actual occupation bound

For (RP2) use the same (DC9), now with equal smears $f$ at the endpoints. It implies
\[
 \mathbb E^{ff,0}\exp\{r(C)-M:(G-G_{F-C})\}
              \le \mathcal R(f,f)/G(f,f)\le1/(1-\rho)
\]
by (RP3), using $\|G^{1/2} P G^{1/2}\|=\rho$. For the compensating exponential, use [the quadratic estimate (PZ8)](perforated.md), with one detail concerning the smears. By (F3) and conditional Jensen the left side of
\[
       \mathbb E^{ff,0}e^{M:(G-G_{F-C})}\le C_1 e^{C_1\operatorname{tr}(MGMG)}
\]
is bounded by the mean of the centered spin exponential in that proof with multiplier $(X(f)-X'(f))^2/(2G(f,f))$. The squared multiplier has mean at most three by Wick domination. Apply Cauchy–Schwarz and the centered quadratic bound there with twice the exponent, justified for $2\|G^{1/2}MG^{1/2}\|$ sufficiently small. The positive eigenvalues of $G^{1/2}MG^{1/2}$ are $\lambda^2/(1-\lambda^2)$ for positive eigenvalues $\lambda$ of $B$, by reversing factors. Consequently both the smallness condition and $\operatorname{tr}(MGMG)\le(1-\rho^2)^{-2}\operatorname{tr} B^4$ hold for small $\rho$. One more Cauchy–Schwarz inequality proves (RP2).

**Proved application.** Suppose only the weak spin powers (A1) at criticality. Then for any cube $D$ of side $l$,
\[
             \mathbb E^{ff,0}\exp(c_2 |C\cap D|/U_l)\le C_2
\]
uniformly in the cube and any finitely supported nonnegative nonzero $f$. Use $r_i=c_3 1_D(i)/U_l$. The norm condition follows from the row sum estimate. To bound $\operatorname{tr} B^4$, let $h$ be the critical pair cut off to the cube of radius $2l$ at zero. Then
\[
 \operatorname{tr} B^4\le
    (c_3/U_l)^4\, l^3 \sum_z (h*h)(z)^2
   \le (c_3/U_l)^4\, l^3\Big(\sum_z h(z)^{4/3}\Big)^3\le C .
\]
For the middle inequality use Hölder with exponents $2,4,4$ on the convolution, splitting each factor $h=h^{2/3}h^{1/3}$ and pairing the two $2/3$ powers. The last estimate follows by shell summation since $4q_+/3<3$. The same proof starts on free subgraphs, allowing passage by exhaustion for fixed sites. This supplies a uniform local exponential-moment estimate for equal smeared endpoints without using a bubble exponent strictly below $3/2$.

**Numerical.** [replicas.py](tests/replicas.py), [output](tests/replicas.txt), enumerates component masses and spin samples on finite graphs to check both kinds of hits, positive semidefiniteness, the Gaussian comparison, the deletion cost, the conditional Jensen bound and the trace computation. No numerical assertion is used in the proof.


## RP5. A possible way to remove the trace

**Heuristic, unproved.** For a list $S$ of labelled visits, write
$W_{xy}(S)=G(x,y)\Pr^{xy,0}(S\subset C_{xy})$, with subscripts on the right specifying the original sources. I tested the stronger inequality
\[
 W_{xy}(S\sqcup\{z\})\ \stackrel{?}{\le}\
 \sum_{A\sqcup B=S} W_{xz}(A) W_{zy}(B) .                            \tag{RP5}
\]
For $S$ empty or one mark it follows from (F1). By switching, the left hand side divided by $G(x,z)G(z,y)$ counts the visits in the common component of currents with sources $xz,zy$. To justify the right hand side by cutting at $z$, one would have to charge visits using alternating excursions outside the two single-current marked components. Independence of those two single currents alone gives no such assignment.

**Proved implications.** If true, (RP5) would give the sum of chain products with coefficient one, by induction. Each ordering corresponds to the list before $z$ and the list after $z$. Summing over marks with repetitions and exponential weights would then give $G(x,y)\mathbb E^{xy,0}e^{r(C)}\le\mathcal R(x,y)$ throughout $\rho<1$. In the literature [Zahid, Lemma 4.2, (4.4)](https://hexagonmath.org/pdf/2612.02821v1) gives the unit-coefficient chain estimate for three visits.

Here is another description of the gap. On functions of free induced graphs let
$L_i f(F)=f(F)-\mathbb E^{0,0} f(F-C_{ii})$, putting $L_i=0$ if $i$ is absent. Then $L_i W_{xy}(S)=W_{xy}(S\sqcup\{i\})$ by exposing the component containing $i$ on a miss. Use zero for masses involving absent labels. Write $D_{xzy}(S)$ for the right side of (RP5) minus the left. The product rule gives
\[
 D_{xzy}(S\sqcup\{i\})= L_i D_{xzy}(S)
  +\sum_{A\sqcup B=S}\mathbb E^{0,0}
       [\Delta_i W_{xz}(A)\,\Delta_i W_{zy}(B)] ,
 \qquad \Delta_i f=f(F)-f(F-C_{ii}).
\]
Thus monotonicity under vertex restoration of **both** the visit mass and the smaller splitting defects would suffice. I do not know those monotonicities. Preservation of the sign of a function by $L_i$ cannot be used in general, as the function $-|F|+N$ on subgraphs of a graph with $N$ vertices shows.

**Computer-assisted (certified for two graphs).** [overlap.py](tests/overlap.py) checks (RP5) for all subsets of the vertices in the two examples there, with arbitrary $x,y,z$. **Numerical.** [visits.py](tests/explore/visits.py), [testInc.py](tests/explore/testInc.py) and [respective](tests/explore/visits.txt) [outputs](tests/explore/testInc.txt) look for violations on randomly weighted graphs. The first uses a relative test only on masses above $10^{-7}$. The second uses an absolute threshold and compares deletion of vertex zero by isolation, and increasing one coupling for the visit mass. These explorations have no bearing on any claimed estimate.

