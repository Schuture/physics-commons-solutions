# How far can the light travel in a noisy sorter?

**Theorem 17. Proved.** Short-range crosstalk has different phase boundaries from direct bright-to-dark leakage. With adjacent couplers and fixed accumulated power, a bounded number of independent mixing layers preserves the clean log exponent. A sufficiently deep array gives exponent **$3/2$** at fixed width. A different array with coherent propagation can have exponent **1, $3/2$ or 2** at exactly the same mean leakage out of the bright mode. The integrated coupling and its fluctuations matter. These are results about a specified graph of optical paths, without choosing a probability for a direct jump to a remote mode.

## 1. Observation and two laws

Use [THEORY](THEORY.md) on the interval or disk with no pointing error. First sort the pupil into any fixed orthonormal basis of polynomials graded by total degree. Give the modes indices $I\in\mathbb N^d$ so there is one mode at each index, with degree $|I|$. Write $\mathrm{dist}(I,J)=\sum_i|I_i-J_i|$. A local array mixes these **sorted** modes before analysis. Only the law of the error is supplied, with new hidden realizations for every photon. The observer can perform any joint measurement afterwards. The camera has no such array and its coefficient is 2.

A mode-dependent control before the noisy array, when used, is restricted to **diagonal phases**. In particular the experimenter can insert a random independent fourth root of unity on each mode at the input and undo it on the output, then ignore those marks. With the channel already invariant under such rephasings this is unnecessary. No coding into unaffected spatial paths ahead of the error is allowed. Counts include loss as before. All examples can be implemented on a finite block through degree $3m$, with the identity on the complement.

Put $a=\Delta/m$, $L_0=\log(1/a)$, $L=mL_0$, $l=\lfloor m/2\rfloor$. In each of two models below define $F_{\rm loc}$ as specified. In both geometries the worst calibrated channel in the model has cost
$$
 \boxed{\displaystyle
   \log(\eta n_{\rm loc})=2L+\log F_{\rm loc}
                                      +O(m+L_0) .}              \tag{L1}
$$
This means a uniform upper bound and an example giving the matching lower bound. The error is $o(L)$ even for arbitrarily fast shrinkage of the support. The upper bound uses only a finite list of individual projection settings. As in [CALIBRATION](CALIBRATION.md) the powers and the transfer law may be unknown with all point probes charged.

One can also include replacement by an arbitrary calibrated state after the array, with probability $f\le1/4$ and no flag. In the worst case add $f$ to $F_{\rm loc}$. For the adaptive individual detector models of [DETECTION](DETECTION.md), also add $d_{\rm eff}$ of (D1). These results allow a combination of local coupling, a nonlocal bypass and dark counts.

### Model I. Independent local layers

Use $K\ge1$ independent layers. In each, disjoint pairs at distance at most $h$ are coupled by two-port rotations with powers at most $c/K$, $0\le c\le1/16$. The range $h$ is a fixed positive integer. Pairing schedules and powers may be random, with different laws at different layers. Conditional on them in a layer, the diagonal entries of its unitary are the nonnegative cosines, untouched entries one, and the two off-diagonal amplitudes in each pair are $\omega\sin\theta,-\bar\omega\sin\theta$ with an independent uniform fourth root $\omega$. Such phases can also be implemented by independent phase averaging around each layer when that control is available. The transfer is known in a converse. The parameter $c$ bounds the sum of the per-layer power tolerances. The layer count may depend arbitrarily on $m,\Delta$.

For $i\ge0$ put
$$
   B_i=\max_{0\le q\le K} (c/m)^q\,a^{2(i-hq)_+}.
   \qquad\text{Then}\qquad F_{\rm loc}=B_l .                    \tag{L2}
$$
The zeroth power is one. A finite-depth array on a mode graph is distinct from the path factors in [CASCADE](CASCADE.md). Here the same small error can move a photon by several mode orders in a succession of layers. The exponent can **increase** with available depth even at fixed $c$.

To read the phase boundary set $u_0=\log(m/c)/L_0$ for $c>0$ and $\alpha_0=\min(K/m,1/(2h))$. Then
$$
       \frac{\log(\eta n_{\rm loc})}{L}
                   =1+(2h-u_0)_+\,\alpha_0+o(1).               \tag{L3}
$$
Indeed choose $q$ through $\lfloor l/h\rfloor$, where the log is affine, and possibly one more step. Rounding costs at most $2h L_0$ whenever the steps help. Thus $K=o(m)$ always preserves the clean coefficient. For linear or larger depths the crossover power inside the formula is $c=m a^{2h}$, with retention at any subpower excess on the $1/a$ scale. At fixed width and $c>0$, adjacent layers give coefficient $1+\min(K/m,1/2)+o(1)$. At the same fixed settings the saturated value for range $h$ is $2-1/(2h)$. With superpolynomially shrinking width and positive fixed power it can reach 2. The worst channel used below can reduce some couplings at the high end of the array. For adjacent mixing at fixed width the full-strength homogeneous construction in §4 also attains (L3).

### Model II. Coherent local propagation

Let the mixing be unitary propagation under any possibly varying bounded Hermitian generator coupling only distance at most one. Parameterize the trajectory on $[0,1]$ with integrated operator norm $T=\int_0^1\|H(t)\|\,dt$. Take piecewise continuous trajectories, or norm-integrable ones by their ordered series. The trajectories are random. For some fixed $p\in[1,\infty]$ assume
$$
       \left(\mathbb E T^{2j}\right)^{1/(2j)}
               \le A \sqrt c\, j^{1/p},\qquad 1\le j\le 2m ,
                                                                    \tag{L4}
$$
with fixed $A>0$ and $0\le c\le c_0$ sufficiently small depending on $A,p$. This implies a power tolerance $\mathbb E\|U-I\|^2\le A^2 c$. The case $p=\infty$ includes a deterministic upper bound on the integrated strength, even for arbitrarily many coherent sections. One random diagonal phase control as described above is allowed at the ends of the array, or assume the averaged channel already has the phase covariance. Then
$$
   b=\sqrt c\,m^{1/p-1},\qquad
   B_i=\max(a,b)^{2i},\qquad F_{\rm loc}=B_l .                    \tag{L5}
$$
The threshold is $c=\Delta^2/m^{2/p}$ inside the power. At fixed width and nonzero fixed power the coefficient is $1+1/p$. In particular an array with bounded integrated strength preserves the clean coefficient at fixed width. A family generating **all** these coefficients has a time-independent nearest-neighbor Hamiltonian on each photon. It is described in §5, including how to equate the bright-mode leakage. No geometric spectral envelope for dark modes is assumed.

## 2. Common measurement principle

Both models give a population transition matrix $P$ and scalar coherences,
$$
        S_{II}=\sum_J P_{IJ} R_{JJ},\qquad
        S_{IJ}=\chi_{IJ}R_{IJ}\quad(I\ne J),\quad
                           |\chi_{IJ}|\ge c'>0.                 \tag{L6}
$$
Here $R$ is the incident state in the sorter basis, $S$ the array output before possible replacement. In Model I a layer has the stated diagonal mixing by phase averaging, and each coherence retains at least $1-c/K$ of its amplitude. Multiply the layer laws by independence. In Model II the rephasing average gives $P_{IJ}=\mathbb E|U_{IJ}|^2$, $\chi_{IJ}=\mathbb E[U_{II}\bar U_{JJ}]$ for $I\ne J$ by expansion of the independent phases. Since $\|U-I\|\le T$ by integrating the evolution, the deviation of $\chi_{IJ}$ from one is at most $2A\sqrt c$. In a finite implementation it suffices to rephase all degrees through $2m$ independently. The off-diagonal formula on that block remains exact. On the diagonal the unphased higher input can contribute coherently within its own sector. Its contribution to each probability is bounded by its incident tail population by unitarity, enough for (L7). On infinite arrays the independent phase unitaries are also well-defined by strong limits on each input vector.

For any point in the support we have
$$
                S_{II}\le e^{Cm} B_i,\qquad i=|I|\le2m .          \tag{L7}
$$
Indeed the incident probability in all degrees at least $j\le2m$ is at most $e^{Cm}a^{2j}$ by removing the Taylor polynomial through degree $j-1$ from the incident wave, with $m^j/j!\le e^m$. In Model I any path with $q$ changes has start degree at least $(i-hq)_+$. The conditional probability of a change in a specified layer is at most $c/K$ on any path. The probability of at least $q$ changes is at most $\binom Kq(c/K)^q\le c^q/q!\le e^m(c/m)^q$. Split by exact change count up to $\lceil i/h\rceil$ and group the remaining counts with this last one. This proves (L7). In Model II a component starting in degree $j<i$ needs at least $i-j$ factors of the generator. The ordered integral remainder with the last unitary kept exact has norm at most $T^{i-j}/(i-j)!$, by unitarity and the simplex integral. By (L4) the expected squared leakage is at most $e^{Cm}b^{2(i-j)}$. Summing the incident populations by degree through $i$ proves (L7).

The statistic below avoids inverting $P$. Its only inversions of array elements are divisions by $\chi_{IJ}$. It uses **two different mode degrees even for even-order features**. This matters for a general local array, whose inverse on populations can be considerably less local than its forward mixing.

### Exact radial series of a degree mode

For multi-index $I$, $i=|I|\ge0$, put $g_i(t)=(1-|t|^2)^i$. By integration by parts and the vanishing of all lower derivatives at the boundary when $i>0$, the polynomial $\partial^I g_i$ is orthogonal to degrees below $i$. Normalize and choose its phase to obtain a pupil vector $v_I$ in the exact degree-$i$ subspace satisfying
$$
 \langle v_I,e_x\rangle=x^I A_i(|x|^2),\qquad
 A_i(z)=\sum_{k\ge0}\frac{(-z/4)^k}{k!\,(i+1+d/2)_k} .           \tag{L8}
$$
Here $(b)_k$ is a rising factorial. Divide by $\int g_i\,d\lambda$ and take the phase that cancels the factor from differentiating the exponential. The scalar series is the characteristic function of the normalized radial weight $g_i$. To verify it, slice the ball in direction $x/|x|$. Its first coordinate has density proportional to $(1-t^2)^{i+(d-1)/2}$. The ratio of successive even moments is $(k+1/2)/(k+i+1+d/2)$ by integrating a derivative, yielding (L8) after division by $(2k)!$. For $i\le2m$ we have $\|v_I\|\le e^{Cm}m^i$ by the coefficient sum of the differentiated polynomial and the lower bound for $\int g_i$ on an inner ball.

For a monomial of degree $j\ge1$, split its index into degrees $p=\lfloor(j-1)/2\rfloor$ and $q=j-p$. Thus $p<q$. The corresponding Hermitian cross term of (L8) has response $x^\alpha D_j(|x|^2)$ with $D_j=A_p A_q$. Its matrix entries are all between distinct degrees and their absolute sum is at most $e^{Cm}m^j$ for $j\le2m$. The coefficients obey
$$
       |[z^i]D_j(z)|\le C^i/(j+1)_i,\quad D_j(0)=1 .
$$
Indeed the denominators for either factor satisfy $(p+1+d/2)_b\ge 2^{-b}(j+1)_b$ in our dimensions (and likewise for $q$). Also $(j+1)_{b+c}/[(j+1)_b(j+1)_c]\le\binom{b+c}{b}\le2^{b+c}$ by multiplying ratios.

### Only a short correction is needed

For each $1\le j\le m$ expand the constant as a formal series
$$
           1=\sum_{i\ge0} d_i z^i D_{j+2i}(z),\qquad
                   |d_i|\le C_1^i/(j+1)_i .                     \tag{L9}
$$
Coefficients are determined successively from $d_0=1$. For induction use $(j+1)_b(j+2b+1)_{i-b}\ge(j+1)_i$ for $b\le i$, and sum a geometric progression with $C_1\ge 3C$. Absolute convergence follows at every bounded $z$, including after coefficient expansion.

Truncate (L9) at $J=\lfloor D m/L_0\rfloor$ for a sufficiently large fixed $D$. Use the cross terms above for the monomials in $x^\alpha |x|^{2i}$ and multiply by $d_i\Delta^{-j}$. For $|x|\le\Delta$ the uniform bias for $u^\alpha$ is at most
$$
             C(C_1\Delta^2)^{J+1}/(J+1)! \le e^{-C_2 m},
$$
where $C_2$ can be made arbitrarily large by increasing $D$. To see this, $J+1> Dm/L_0$, and $\log((J+1)/(e C_1\Delta^2))\ge L_0-\log L_0-C_3\ge L_0/2$ eventually. The tail is then bounded by twice its first majorant times a fixed bound for $D_{j+2i}$ on the support. The degrees used are at most $2m$ eventually. All scalar coefficients of the observable in the orthonormal mode basis have absolute sum at most $e^{C_Dm}a^{-j}$ by (L8), expansion of $|x|^{2i}$ and $m^{2J}\le e^{2Dm}$. This bound is uniform in the width.


### Statistical cost

Use projections onto the two equal superpositions of two mode vectors with relative phase either $0$ or $\pi/2$, differencing signs as in A5. Divide the complex coherence by its factor in (L6). The sum of the probabilities in each sign pair is the sum of the populations. In either model $B_i$ is nonincreasing and $B_{i+1}\ge a^2 B_i$. Every degree used on either side in estimating $u^\alpha$ is at least $p=\lfloor(j-1)/2\rfloor$. Hence the sum of the absolute weights times root probabilities is bounded by
$$
              e^{Cm}a^{-j}\sqrt{B_p}
                    \le e^{Cm} a^{-m-1}\sqrt{B_l} ,              \tag{L10}
$$
using $l-p\le m-j+1$. This loses at most one power of $1/a$ in rms. With replacement divide by $1-f$ and subtract the known contribution, adding $e^{Cm}a^{-m}\sqrt f$ to this bound. Its constant offset can also be left to calibration. Equal photon allocation to the polynomially many projections and conversion to all target coordinates now prove the upper bound of (L1), with (L9) providing arbitrarily small exponential bias.

For unknown array parameters (L9)–(L10) are a witness of type (K3) in A5. The empirical projection fit there applies without change. Indeed the unweighted coefficient sum is at most $e^{Cm}a^{-m}$, the weighted one at most $e^{Cm}a^{-m-1}\sqrt{F_{\rm loc}+f}$ including the matrix entries in the sign measurements, and the projection probabilities obey (K5) by contractivity. The witness bias is added directly after (K8) and was chosen to overcome conversion. Thus the same log law holds with charged point probes. In the dark-count models the same proof with $d_{\rm eff}$ added gives attainment, or one can directly use the binary statistics from A4. The uniform upper bound concerns limiting photon counts. Neither large weight subtraction nor the control of shot noise is inferred solely from the intensity transfer matrix.

## 3. A lower bound criterion

We record the details because an argument based just on power reaching degree $l$ could miss information at **higher** outputs. Write $i=|I|$. We need the extra lower bound only when $B_l>a^{2l}$. The clean term follows by data processing. Use the testing alternatives of A1 with 10% of their mass replaced by a common point at zero. They retain separation greater than $0.6$ for large $m$. The atom can be used for this testing lower bound on densities: replace it by uniform laws on balls tending to zero. For each fixed finite $n,m,\Delta$ all target coefficients converge and the trace distance of the product states to their limiting values tends to zero by continuity of the point wave and telescoping. The testing margin is strict since $0.6^2/16>0.01$.

For their clean contrast $D=R_+-R_-$ the sum of the absolute kernel coefficients of total degree $N\ge m$ is at most $(C\Delta)^N/N!$, and there are none at lower orders. Dropping terms beyond $2m$ costs at most $e^{Cm}a^{2m+1}$ in trace norm, because each kernel monomial has trace norm at most one on this pupil. Each orthonormal-basis entry with indices $i,j$ uses only degrees at least $i+j$. Up to $2m$ this gives
$$
                    |D_{IJ}|\le e^{Cm}a^{\max(m,i+j)} .          \tag{L11}
$$
The total trace norm is at most $e^{Cm}a^m$. We use also that the **clean negative population** in any mode of degree $i\le2m$ is at least $e^{-Cm}a^{2i}$. To prove this, its amplitude on object coordinates is $\langle I,e_{\Delta u}\rangle$. Some monomial inner product of exact degree $i$ has modulus at least $e^{-Cm}$ by expansion of the unit mode itself with coefficient sum at most $e^{Cm}$ and orthogonality at lower degrees. Thus the degree-$i$ part of the Taylor polynomial of the amplitude through degree $6m$ has a coefficient of modulus at least $e^{-Cm}a^i$. Convert to an rms lower bound under the negative object by A1's polynomial coefficient inequality on an inner box and the uniform density component. The uniform Taylor error $e^{Cm}a^{6m+1}$ is negligible. This proves the population assertion without requiring independence of the different modal amplitudes.

For the specific channels constructed below, suffice it to prove the following:

* The array output $S_-$ dominates a positive **diagonal operator** with entries at least
$$
               e^{-Cm} a^{C_h} B_l\,a^{4(i-l)_+},
                           \qquad 0\le i\le m .                  \tag{L12}
$$
Here $C_h$ is any fixed sufficiently large constant independent of $m,\Delta$, and no bound is needed above degree $m$.
* On the diagonal the output contrast has modulus at most
$$
              e^{Cm}a^{m-C_h} a^{2(i-l)_+},
                          \qquad 0\le i\le m .                   \tag{L13}
$$
The absolute sum of its diagonal tail above degree $m$ must be at most $e^{Cm}a^{2m-C_h}/B_l$.

Indeed keep the lower-degree half of the off-diagonal contrast through total order $2m$ using (L6) and (L11). For a column pair with smaller index $i$, $a^{\max(m,i+j)}\le a^{m-1}a^{2(i-l)_+}$. Take half of each retained diagonal entry. The resulting half, called $H$, satisfies $\|\Gamma^{-1/2}H\|_{\rm HS}^2\le e^{Cm}a^{2m-C'_h}/B_l$ for the diagonal operator $\Gamma$ of (L12), using polynomial multiplicities. The off-diagonal remainder is at most twice the trace tail bound from (L11)'s polynomial expansion, since the channel and taking the diagonal are trace-norm contractions on Hermitian inputs. Thus
$$
 S_+-S_-=H+H^*+R_{\rm tail},\qquad
 H=VY^*,\quad S_-=VV^*,\quad
 \|Y\|_{\rm HS}^2+\|R_{\rm tail}\|_1
                 \le e^{Cm} a^{2m-C''_h}/B_l .                  \tag{L14}
$$
Use $\sqrt\Gamma$ and the positive square root of the remainder of $S_-$ as the blocks of $V$. To apply (8)–(9) with the tail, put $W=V+Y$. We have $\|WW^*-S_+\|_1\le z$ for the sum of errors on the left of (L14), hence $|\|W\|_{\rm HS}^2-1|\le z$. Normalizing $W$ costs at most $2z$ in the trace-norm comparison, and its squared orthogonal projection away from $V$ after normalization is at most $z/(1-z)$. The purification argument of (9) therefore bounds product trace distance by $O(nz+\sqrt{nz})$ at small $z$, with $z$ multiplied by $\eta$ under erasure. This proves (L1) from the criterion. In particular this proof never assigns a finite approximation error to an infinite photon limit without charging it in the testing bound.

An additional replacement term $f$ needs no new criterion. A fixed appropriate channel incorporating that term gives a lower bound of order $a^{-2m} f$ up to exponential factors. Use the identity array and the replacement state uniform on all basis degrees through $2m$ with no coherence. This supplies a diagonal weight $f$ divided by a polynomial, sufficient by (L11) and the same trace-tail argument. The clean and array lower bounds persist under adding replacement by data processing. Taking the worst case covers the sum within constants. For dark detectors the argument (D2) in A4 applies to the same pair because the array is a common channel. As always the detector law concerns adaptive individual measurements.

## 4. Layers and the high outputs

We construct an adverse layer schedule. Let $u_0'=c/m$ and suppose $u_0'>a^{2h}$ (otherwise there is no extra term). Use the graph on indices through degree $3m$ with edges between all distinct vertices at distance $\le h$. Its maximum degree is bounded in terms of $h,d$. It is the union of a constant number of matchings. Greedily color edges in any order, excluding the colors already seen at either end, using twice the maximum degree colors including possible empty classes. Independently in each layer choose a color uniformly. On its edges use the power
$$
  \begin{cases}
          c/K,&\text{both degrees at most }l,\\
          (c/K)\,a^{2h}/u_0',&\text{otherwise}.
  \end{cases}                                                     \tag{L15}
$$
Use the phases of Model I. The same schedule law is used on both alternatives. The weakening at the top limits leakage of **information** out to extremely high outputs. It still allows sufficient population there for the lower bound.

For a specified monotone route of $q\le K$ changes, of which $q'$ use the second power in (L15), the contribution to the transition probability is at least
$$
         (1-c/K)^K\binom Kq (c/(C_h' K))^q
                        (a^{2h}/u_0')^{q'}
              \ge e^{-Cm} (u_0')^{q-q'}a^{2h q'}               \tag{L16}
$$
for $1\le q\le m$. Indeed the choice of layers is disjoint and each indicated edge has probability bounded below of being available, with every intervening no-change probability at least $1-c/K$. Use $\binom Kq\ge(K/q)^q$. The paths with at least one change supply a **positive diagonal part** of the output when averaging phases. Conditional on each matching, the layer map is the diagonal contraction by the no-change amplitudes plus the positive diagonal contributions of changes. Once a change has occurred, the conditional phase average remains diagonal in subsequent layers. The atom at zero supplies a constant weight at degree zero through no change. Thus each route starting in a mode of degree $j$ supplies (L16) times at least $e^{-Cm}a^{2j}$ in the diagonal minorant, by the negative populations in §3.

For $1\le i\le l$ take $q=\min(K,\lceil i/h\rceil)$, starting at degree $(i-hq)_+$, and travel by increasing degree in steps of size $h$ with one shorter step if needed. This can end at any given index of degree $i$ by deleting units in reverse. It gives at least $e^{-Cm} a^{2h} B_i\ge e^{-Cm}a^{2h}B_l$. Indeed the maximum in (L2) occurs at that $q$ or one less, and a partial final step loses at most $a^{2h}$ since $u_0'>a^{2h}$. For $l<i\le m$ use the same route to degree $i$. There are at most $\lceil(i-l)/h\rceil$ steps with upper endpoint above $l$ if the short step is taken first. The weakening in (L15) therefore multiplies the bound by at least $a^{2(i-l)+2h}$. Also $B_i\ge B_l a^{2(i-l)}$. This proves (L12).

For the output contrast at a degree $i>l$, a path from degree $j$ needs at least $\lceil (i-\max(l,j))_+/h\rceil$ changes at the weaker power. For any prescribed minimum count $q'$ of such changes the probability is at most
$$
                  \binom K{q'} (m a^{2h}/K)^{q'}
                   \le e^m a^{2h q'} .
$$
This bound applies also to all endpoints above a fixed degree threshold simultaneously, using the necessary count to reach the threshold. Combine with (L11) on input degrees through $2m$ and its trace tail beyond them. For $i\le l$ use just the trace norm. This proves (L13) and gives total diagonal tail beyond $m$ at most $e^{Cm}a^{2m-1}$. Thus the criterion applies.

**Homogeneous adjacent example.** When $h=1$ and $u_0'\le C a$ for a fixed $C$, use the full power on every edge, including at the high end. This includes any fixed positive width with the stated range of $c$. The same route gives diagonal minorant at least $e^{-Cm}B_i$ through $m$ (and use the atom at zero). In this paragraph still assume $u_0'>a^2$. The contrast at degree $i$ through $m$ is now bounded by $e^{Cm}a^{m-1}(u_0')^{(i-l)_+}$ by the path bound in (L7) and (L11), since $u_0'>a^2$. For the sum above $m$ the same bound holds with $i=m+1$ up to the negligible trace tail. Through $m$ its square divided by the minorant is at most $e^{Cm}a^{2m-2}/B_l$ since $B_i\ge B_l a^{2(i-l)_+}$ and $u_0'\le C a$. The tail is at most $e^{Cm}a^{2m-2}/B_l$ as well since $B_l\le(u_0')^l$. These are exactly the bounds used in (L14).


## 5. A single adjacent graph with fluctuating propagation strength

For Model II use the cube of mode indices $\{0,1,\ldots,m\}^d$ and the ordinary nearest-neighbor adjacency matrix divided by $2d$ on the cube, zero outside. Denote it by $J$ in this section. It is real symmetric of norm at most one by the row and column sum bounds. In each realization take
$$
 U=D_\omega^*\,e^{-it J}\,D_\omega,\qquad
             t=\xi Z_p,\qquad \xi=\kappa\sqrt c ,
$$
where $D_\omega$ is a diagonal of independent uniform fourth roots on the cube and is the identity outside. Here $Z_p\ge0$ has density proportional to $\exp(-z^p)$ on $[0,\infty)$ for finite $p$, and is uniform on $[0,1]$ for $p=\infty$. This scalar is independent of the phases, and differs from the pointing displacement used in other chapters. One can implement the unitary by a nearest-neighbor Hamiltonian with those fixed phases during propagation. Averaging gives (L6), and the resulting channel is covariant under **all** additional diagonal phases on the input. Consequently even a known sequence of diagonal controls supplies no help in this converse. Independent optical inputs to the error channel are still required. The same covariance holds in Model I. In fact every individual phase-covariant channel here works on arbitrary input matrices, so the phases could equivalently be applied at the output.

By the exponential-power moment bound, (L4) holds with any prescribed $A>0$ by taking $\kappa>0$ sufficiently small. For the population from the bright mode to every index $I$ in the cube, with $i=|I|$, we claim
$$
                         P_{I0}\ge e^{-Cm} b^{2i}.               \tag{L17}
$$
Take $T_0=\xi m^{1/p}$. The law of $t/T_0$ dominates $e^{-Cm}$ times uniform on $[0,1]$. The amplitude at $t=T_0 z$ has Taylor coefficient at degree $i$ of modulus at least $(T_0/(2d))^i/i!$, because some shortest path reaches that mode and all such path contributions have the same phase. This is at least $e^{-Cm} b^i$. In Taylor degree $M=\lceil A_0m\rceil$ the polynomial therefore has rms at least $e^{-C_1 M-C_2m}b^i$ on that interval by the coefficient estimate. For real $z\in[0,1]$ the remainder is bounded by $T_0^{M+1}/(M+1)!$ by the unitary derivative formula. Since $T_0=\kappa m b$, $b\le1$, $i\le2m$, taking a sufficiently large fixed $A_0$ makes this less than half the lower bound. This proves (L17) without a no-cancellation assumption at any particular coupling length.

Take $b>a$ since otherwise the clean bound suffices. By the atom and phase averaging, (L17) gives a diagonal minorant on the **entire** cube with entries at least $e^{-Cm} b^{2i}$. This suffices for the off-diagonal part of (L14), since the smaller degree is at most $m$ and for $i\ge l$ one has $b^{2i}\ge b^{2l} a^{4(i-l)}$. Every index of degree at most $m$ is in the cube. For the diagonal keep the whole cube. The contrast there satisfies
$$
       |(S_+-S_-)_{II}|\le
               e^{Cm} a^{m-1} b^{2(i-l)_+} .
$$
Indeed each incident degree $j$ in the cube costs at most $e^{Cm}a^{m-1}a^{2(j-l)_+}$ by (L11), and its transition to degree $i$ costs at most $e^{Cm} b^{2(i-j)_+}$ by the same generator remainder as in (L7). Summing these contributions proves the display. The weighted square is bounded by $e^{Cm} a^{2m-2} b^{-2l}$ for every $i$. Outside the cube the diagonal is unchanged, and every such degree exceeds $m$, so its signed trace tail costs at most $e^{Cm} a^{2m+1}$ by the kernel expansion. This completes (L14) and proves the lower bound in (L5).

**Matching a measured mean rate.** For the last family let $\lambda_{\rm leak}=1-P_{00}$. It is a continuous function of $\xi$ with
$$
        \lambda_{\rm leak}
         = \xi^2\mathbb E Z_p^2\,\|J|0\rangle\|^2 + O_p(\xi^4),
                 \qquad \|J|0\rangle\|^2=1/(4d).
$$
Taylor-expand the bright survival probability in the real variable $t$. It is even, has uniformly bounded fourth derivative by the norm of $J$, and $J_{00}=0$. This proves the display after averaging. Thus for any prescribed sufficiently small positive leakage (also if changing with $m$) one may choose $\xi$ within fixed factors of its square root to achieve it exactly, by continuity. The proof is unchanged with that scale used in $b$. To match across a fixed set of tail laws one may take the minimum allowable upper leakage and a common moment constant in (L4). At fixed small measured leakage one obtains the full range of exponents by changing $p$ and recalibrating this one scalar. In particular a zero in one far port of a fixed coherent transfer is not what was used in (L17).

## 6. Physical interpretation and scope

* In Model I a population can move by $h$ degrees with a single change. The mean number of changes is at most $c$. It is the chance of **many** changes in one passage that controls the new power in (L2). In Model II an amplitude must traverse every intervening order coherently. The ordered integrals have a factorial suppression before squaring. Rare large integrated couplings can counteract it.
* The comparison uses a polynomially graded mode sorter followed by noise **in its sorted outputs**, then interference. A failure in forming the initial basis can couple non-neighboring degrees directly. For instance the replacement bound shows that even a weak nonlocal leak can dominate both local laws. Neither graph describes every fabrication defect. A fixed known deterministic unitary anywhere before an unrestricted analyzer can be inverted.
* The useful control on these arrays is preservation of coherences between distinct orders. The proof does not assume accurate subtraction of a large predicted diffuse population. It includes the measured population fluctuations in every interference estimate. Without phase control or phase covariance, an arbitrary coherent array with random hidden couplings is outside the Model II guarantee. The graph locality assumptions refer to the sorted modes, not the physical distance between points on an unsorted pupil.

