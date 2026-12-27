# The subcritical FK cluster tail on its natural scale

**Proved.** We strengthen (I4) of [field.md](field.md) and give matching exponential orders. Let $T>0$ be small, $\beta=\beta_c-T$, $\xi=\xi(\beta)$, $R=R(T)$ as in I1. Put
\[
 A=g_R,\qquad U=R^3 A,\qquad W=R^3\sqrt A.
\]
Thus $R\asymp\xi$, $U\asymp\chi$, $W\asymp\sqrt{\xi^3\chi}$. For the infinite-volume free FK law and $u\ge1$ we obtain
\[
 \boxed{\begin{split}
  c\sqrt A\, e^{-C u}
   &\le \phi_\beta(|C_0|\ge u W)\le C\sqrt A\,e^{-c u},\\
  c\sqrt A\, e^{-C u}
   &\le \phi_\beta(0\leftrightarrow\partial Q_{\lceil uR\rceil})
            \le C\sqrt A\,e^{-c u}.
 \end{split}}\tag{T1}
\]
Here $c,C$ are independent of $T,u$. The proof of the upper bounds uses two cuts on the periodic graph from [cooling.md](cooling.md), with one clean region at each cut. For the lower bound on size the plane sums keep a comparison uniform along a long cylinder. The additional ingredient beyond (I4) is a simultaneous bound on high local mass in many cubes. We give the proof for all real $u\ge1$ including values arbitrarily large compared with $R$. This is about the individual FK cluster containing a prescribed site. It does not assert the existence of a scaling function for the tail.

## T1. Uniformly small probability of traversing a thick annulus

Fix a large integer $m$, eventually independent of temperature. For any $o$, in the homogeneous model at $\beta$, even with the outer boundary wired,
\[
 \phi^{\rm wired}_{Q_{5mR}(o)}
       (Q_{mR}(o)\leftrightarrow\partial Q_{5mR}(o))
              \le C m^{1-p_-}. \tag{T2}
\]
Recall that $p_->1$. The same upper bound holds conditionally on arbitrary exterior edges with the corresponding FK boundary identifications, by the edge comparison in [fk.md](fk.md).

Use the torus $F$ of C3–C6 with $r=R$ at $\tau=\epsilon/v_R\le T$. Take $N$ sufficiently large for those results and for all cubes to fit in charts. We have
\[
                \max_x\sum_y G_F(x,y)\le C U .\tag{T3}
\]
Here we use (C6) and the integrated (C15) **on the partially cooled graph itself**. Contract $A_0=Q_{mR}(o)$ and $A_1=Q_{5mR}(o)^c\cup\partial Q_{5mR}(o)$ separately to vertices $a,b$. Since $F$ dominates the homogeneous couplings, the pair of $a,b$ is an upper bound in (T2).

Choose a grid point $o'$ of the $R$-grid within $R/2$ of $o$. Around it take two shells with radii $(l+1/2)R$ where $l$ runs through the integers in $[2m,5m/2)$ and $[7m/2,4m)$ respectively. Both separate the contracted sets. Cover each shell by patches $P_i$ or $P_j$ of radius $s=\lfloor R/(1000(K+1))\rfloor$ as in C3 with centres on that shell. They are intact on enlargement to radius $Ks$ because one coordinate has distance $R/2$ from the grid. There are $O(m^2)$ patches per shell with bounded overlap, by using a face grid of spacing $s$ and including final rows to reach edges. Over all allowed radii the overlap remains bounded. The constants are independent of $m$.

Apply (K5) in the contracted graph from $a$ to $b$, with $\{a\}$ deleted on the second factor. For that second factor the mean at $b$ with $P_i$ pinned is a pair between $b$ and the contraction of $P_i$ in the graph with $A_0$ deleted. Apply (K5) again in this graph, from $b$ to the contraction of $P_i$, with $\{b\}$ deleted. Write $G_F^{ij}$ for the pair in $F$ with just $P_i,P_j$ separately contracted. Restoring deleted vertices and edges can only increase this pair. These two cuts bound the desired probability by
\[
                         \sum_{i,j} h_i h_{ij}'\,G_F^{ij} . \tag{T4}
\]
Here $h_i$ is the first hit probability from $a$ to $P_i$ in the first graph, and $h_{ij}'$ that from $b$ to $P_j$ in the second graph. In particular neither large contracted set has to remain in the last pair. They were removed, one at each cut.

For either hit probability, the patch centre is at distance at least $mR/2$ from every relevant contraction, including that of the other patch when present. Wire the patch, then wire a surrounding shell at distance $\lfloor mR/4\rfloor$ about its centre to the exterior mark, and increase all interactions inside this shell to criticality. This increases the probability and reduces the estimate to the spin pair between the contracted patch and the contracted shell. By (A4) at the patch and (A2) at the centre, this gives
\[
                 h_i,\ h_{ij}'\ \le C\sqrt{g_{mR}/A}
                           \le C m^{-p_-/2}.
\]
In detail use the shell as a single exterior vertex, estimate its mean with the patch pinned by the ordinary centre-to-shell pair divided by $\sqrt{g_s}$, and use that the latter pair before division is a one-spin mean with the shell fixed plus. The original patch is left uncontracted when applying (A4). Apply (A4) twice also to the last factor of (T4), first at $i$ with $P_j$ contracted and then at $j$ with the centre $z_i$ as exterior mark. Thus
\[
                        G_F^{ij}\le C G_F(z_i,z_j)/A .
\]

Average (T4) over both radii. For each fixed $i$, summing over $j$ on **all** outer shells costs at most $C A$ in the original pair. Indeed (C7) allows averaging $z_j$ over $P_j$, so bounded overlap gives at most $C R^{-3}\sum_y G_F(z_i,y)$, as claimed by (T3). The total number of $i$ is $O(m^3)$. The number of radius pairs is of order $m^2$. This proves (T2) since $m^{-p_-} A^{-1}m^3 A/m^2=m^{1-p_-}$. The argument only uses the torus to dominate a finite wired crossing, so no order of the $m,N$ limits is involved.

## T2. A tail for the number of cubes visited

Partition the lattice into the translates of $[0,R)^3$ on the $R$-grid. For a cluster $C$ write $n(C)$ for the number of these cubes it meets. For any specified cube $B_0$ of this partition,
\[
          \phi_\beta(\exists C\text{ meeting }B_0:
                                  n(C)\ge l)\le C_1 e^{-c_1 l}. \tag{T5}
\]
Here and below the letters $c_i,C_i$ denote positive constants independent of $T,l,B_0$.

To prove this, group cubes into cubes of side $mR$ on the $mR$-grid. Each such large cube has a centre on the lattice and lies in the cube of radius $mR$ at this centre. If a cluster meets $j$ large cubes they form a connected set in the face adjacency graph. For $j>13^3$, for every visited large cube the cluster must exit the concentric radius-$5mR$ cube, because at most $13^3$ large cubes meet that region. Thus each visited large cube has a local crossing as in (T2). Every connected set of $j$ large cubes contains at least $j/25^3$ with disjoint enlarged regions, by greedily removing all centres within $12mR$ of each choice. For any fixed set the probability of these crossings is at most $(C m^{1-p_-})^{j/25^3}$ by successive conditioning, using (T2) inside each region. The number of connected sets of size $j$ containing a given cube is at most $6^{2j}$, by a walk around a spanning tree. Choose $m$ once so the resulting product decays exponentially in $j$. At least $\lceil l/m^3\rceil$ large cubes must be visited. For large $l$ one may take a connected subset of exactly that size containing the large cube of $B_0$. This also handles unbounded clusters. Smaller $l$ are covered by increasing the constant. This proves (T5).

For the radius upper bound in (T1), a cluster from zero reaching radius $\lceil uR\rceil$ visits at least $c u/m$ large cubes, and for $u$ sufficiently large has to cross from zero to $\partial Q_R(0)$. Discard the bounded number of selected crossings whose enlarged regions meet $Q_R(0)$. The additional event inside $Q_R(0)$ has conditional probability at most $C\sqrt A$ by critical wiring and (A2), and is estimated along with the other disjoint crossings. Thus the same count gives the prefactor in (T1). Bounded $u$ use just this one-arm bound. For the lower bound take a cube of side $R$ with all sites beyond radius $\lceil uR\rceil$ and at distance at most $(u+3)R$. The expected number of sites there connected to zero is at least $c U e^{-C u}$ by the axial lower bound at scale $R$ and axial log convexity. Indeed at a fixed positive fraction of $R$ the axial dyadic slope is bounded below by $-C/R$ by the pair comparison of I2, and log convexity carries it to larger distances. The second moment is at most $C R^6 A^{3/2}$ by the singleton case of (K3) exactly as in I2. Cauchy–Schwarz proves the lower radius estimate.


## T3. Simultaneous control of mass in many cubes

For any finite collection $I$ of the $R$-cubes in the partition, put $z_i(C)=|C\cap B_i|/W$. We claim
\[
  \phi_\beta\left(\exists C:\ \sum_{i\in I}z_i(C)^4\ge s\right)
                   \le 2 e^{C_2 |I|-c_2 s}\qquad(s>0). \tag{T6}
\]
The uniformity in the number and placement of the cubes matters. It suffices to bound, for arbitrary $\lambda_i\ge0$,
\[
 \log\left\langle\exp\left(\sum_{i\in I}
                 \lambda_i\,\sigma(B_i)/W\right)\right\rangle
                           \le C_3\sum_{i\in I}(1+\lambda_i^{4/3}).\tag{T7}
\]
Here $\sigma(B_i)$ is the sum of the spins in $B_i$.

For (T7), work in a large finite graph with free boundary and increase the fields successively. While the field on $B_i$ is $\lambda/W$, arbitrary exterior spins or fields can be bounded by a plus boundary. Increase the internal couplings to critical and use the argument of I1 in a cube about each site $x$ of radius at most the distance $d(x)$ to the complement of $B_i$, freezing the shell plus. Set
\[
                   t= R(1+\lambda)^{-4/9}.
\]
For $t\ge1$ take the integer radius $a=\lfloor\min(d(x),t)\rfloor$. We have $W_a/W\le C(a/R)^{9/4}$ by (A1+). The mean is thus bounded by
\[
 C\big(\sqrt{g_a}+(\lambda/W)U_a\big)
             \le C'\sqrt{g_a}\le C''\sqrt A (R/a)^{3/4}.
\]
The shell used when $a=d(x)$ is allowed to meet the exterior. For $t<1$ the bound $C\sqrt A (R/t)^{3/4}$ follows from the trivial bound one and (A1+) at scale one. Summing over $x$ costs at most
$C W(1+\lambda)^{1/3}$, since each boundary distance occurs at most $C R^2$ times and $3/4<1$. Divide by $W$ and integrate in $\lambda$ to get (T7). The bound passes to infinite volume.

By assigning independent signs to clusters the exponential moment is the expectation of
$\prod_C\cosh(\sum_i \lambda_i z_i(C))$.
If a cluster has $z_i(C)\ge n_i$ for a specified vector of nonnegative integers, this product is at least $\frac12\exp(\sum_i\lambda_i n_i)$. Take $\lambda_i=\alpha n_i^3$ with fixed $\alpha>0$ such that $C_3\alpha^{4/3}\le\alpha/2$. The probability that there is such a cluster is at most
\[
                      2\exp(C_3 |I|-(\alpha/2)\sum_i n_i^4).
\]
Now take the union over possible floors $n_i=\lfloor z_i(C)\rfloor$. These satisfy $\sum_i n_i^4\ge s/8-|I|$ on the event in (T6). Use half the negative exponent for this constraint and sum the other half over all vectors. The series $\sum_{n\ge0}\exp(-\alpha n^4/4)$ is finite, proving (T6).

For $C$ a cluster set
\[
                  L(C)=n(C)+\sum_i z_i(C)^4 .
\]
For each specified cube,
\[
 \phi_\beta(\exists C\text{ meeting }B_0:\ L(C)\ge s)
                  \le C_4 e^{-c_4 s} . \tag{T8}
\]
Indeed by (T5) we may pay $C_1 e^{-c_1\kappa s}$ for $n(C)\ge\kappa s$. For smaller $n(C)$, sum (T6) over the at most $6^{2j}$ possible connected sets of $j$ cubes containing $B_0$, for $1\le j<\kappa s$. Use $s/2$ in (T6) and choose $\kappa>0$ sufficiently small. No independence of neighbouring cubes is assumed.

## T4. From cubes to a typical site

Since $z\le1+z^4$, $|C|/W\le L(C)$. Average the event $|C_x|\ge u W$ over $x\in B_0$ using translation invariance. Split the affected clusters by $s\le L(C)<2s$ for $s=2^j u$, $j\ge0$. Every such cluster meeting $B_0$ lies inside a deterministic cube $D_s$ of side $O(sR)$ because it meets at most $2s$ connected cubes. The contribution to the average from this bin is at most
\[
 \frac{1}{R^3 u W}
   \mathbb E\left[1_{\{\exists C\text{ meeting } B_0:\ L(C)\ge s\}}
                           \sum_C |C\cap D_s|^2\right]
         \le C\,\frac{s^3}{u}\sqrt A\,e^{-c s}.
\]
For the first bound count sites in each such cluster by $|C|^2/(uW)$. For the second use Cauchy–Schwarz with (T8) and
\[
 \mathbb E\left(\sum_C |C\cap D_s|^2\right)^2
 \le \langle\sigma(D_s)^4\rangle
 \le 3 (|D_s|\chi)^2\le C s^6 W^4 .
\]
The sign average and F1 give these inequalities. The sum over $j$ proves the size upper bound, including the prefactor.

## T5. A linear exponent on the lower side

Repeat the two-slab construction from I3, with the grids aligned to our cubes. In that notation $P,P'$ are the two slabs, $\mathcal B$ denotes the disjoint cubes in between, $k\ge4$ is their longitudinal extent in units of $R$ up to one, $M\asymp k$ and $\Lambda$ is the union of $P,P'$ and the cubes in $\mathcal B$. In particular $|\Lambda|\le C k^3 R^3$. Write $X_D(C)=|C\cap D|$. Before replacing the sum of squares by a square of a sum, the proof there gave
\[
 \begin{split}
   \mathbb E\,V
    &=\mathbb E\sum_C X_P(C)X_{P'}(C)
                           \sum_{B\in\mathcal B} X_B(C)^2
       \ \ge\ c |P|\,k W^2 U e^{-kR/\xi},\\
 \mathbb E\sum_C X_P(C)X_{P'}(C)
       &\le C |P|\,U e^{-kR/\xi}.
 \end{split} \tag{T9}
\]
Keep only samples in which every cluster meeting $P$ has $L(C)\le D k$, for a sufficiently large constant $D$. The exceptional probability is at most $C k^2 e^{-cD k}$ by (T8). Also $V\le(\sum_C X_\Lambda(C)^2)^2$. With the same sign averaging and Wick bound,
\[
   \mathbb E V^2\le\langle\sigma(\Lambda)^8\rangle
                       \le 105 (|\Lambda|\chi)^4\le C k^{12} W^8 .
\]
The lost expectation is at most $C k^7 W^4 e^{-cDk/2}$. Since $|P|\asymp k^2R^3$ and $R/\xi$ is bounded, this can be made at most one quarter of the lower bound in (T9) for every $k\ge4$.

On retained samples, if $|C|<u W$, then
\[
       \sum_{B\in\mathcal B} X_B(C)^2
         \le W^2\left(\sum_i z_i(C)\right)^{2/3}
                 \left(\sum_i z_i(C)^4\right)^{1/3}
         \le W^2 u^{2/3}(D k)^{1/3}.
\]
Here only clusters meeting $P$ matter. By the second line of (T9), taking $k=\lceil D' u\rceil$ for a large enough fixed $D'$ makes the contribution of all these clusters at most another quarter of the lower bound. Thus
\[
 c k W^2 U e^{-kR/\xi}
   \le \frac1{|P|}\sum_{a\in P}
        \mathbb E\big[ |C_a\cap Q_{6MR}(a)|^3
                                   1_{\{|C_a|\ge uW\}}\big].
\]
Apply the last Hölder argument of I3 with the same fifth moment. This gives $\phi_\beta(|C_0|\ge uW)\ge c\sqrt A\,e^{-Ck}$ after absorbing polynomial factors. With $k\asymp u$ we obtain (T1).

**Computer-assisted (certified for the finite cases).** [Tests on ladders](tests/animals.py), [output](tests/animals.txt), include the two successive wired cuts (T4), the cluster tilt, the moment inequalities and the interpolation in T5. They complement the [slab tests](tests/slab.py). The choice of a sufficiently large constant in (T2) is qualitative. No specific moderate side length is certified.


## T6. A subadditive limit and its critical exponent

**Proved.** For every $0<\beta\le\beta_c$ the limit
\[
 \zeta(\beta)=\lim_{n\to\infty}-n^{-1}\log \phi_\beta(|C_0|\ge n)
\]
exists. As $\beta\uparrow\beta_c$ it satisfies
\[
  \zeta(\beta)\asymp W^{-1}\asymp(\xi^3\chi)^{-1/2},\qquad
 \lim_{T\downarrow0}\frac{\log\zeta(\beta_c-T)}{\log T}
       =\frac{3-p/2}{Y}=\beta_{\rm mag}+\gamma. \tag{T10}
\]
In particular the decay rate is positive throughout the strictly disordered phase by monotonicity and (T1). At criticality the rate vanishes. The limit at each temperature uses only the following elementary gluing proof.

Write $P(n)=\phi_\beta(|C_0|\ge n)$ and $P^-(n)$ for the probability of finding a connected open set of $n$ sites including zero in the closed left half-space $x_1\le0$. Keep the original law. If $|C_0|\ge n$, grow any connected set of exactly $n$ sites containing the origin. A rightmost vertex belongs to $Q_{n-1}$ and witnesses the translated half-space event. Thus $P(n)\le(2n-1)^3P^-(n)$. Take the left event at zero, the reflected event of size $m$ at $e_1$ in the right half-space $x_1\ge1$, and require the joining edge to be open. All three are increasing and the single edge has probability at least $\tanh\beta$ by the conditional odds. Association gives
\[
       P(n+m)\ge
        \frac{(\tanh\beta) P(n)P(m)}{(2n-1)^3(2m-1)^3}.
\]
In particular $a(n)=-\log P(n)$ is finite and $a(n+m)\le a(n)+a(m)+C_\beta\log(2(n+m))$. Fix $n$. To build $kn$ from $k$ copies of $n$, pair off the groups at each round and retain a leftover group. At round $j\ge1$ each new group has size at most $2^j n$ and there are at most $2 k/2^j$ mergers whenever a merger occurs. The total overhead is at most $C'_\beta k \log(2n)$ by geometric summation. For any large $N$ take $k=\lceil N/n\rceil$ and use $a(N)\le a(kn)$. This gives
\[
          \limsup_N a(N)/N\le a(n)/n+C'_\beta \log(2n)/n .
\]
Take a lower-limit subsequence in $n$. This proves existence. Now (T1) and (X1)–(X3) give (T10).

For example, for each real $q\ge1$,
\[
 \mathbb E_\beta |C_0|^q\asymp_q\sqrt A\,W^q,\qquad
 \lim_{T\downarrow0}\frac{\log\mathbb E_{\beta_c-T}|C_0|^q}{\log(1/T)}
      =q(\beta_{\rm mag}+\gamma)-\beta_{\rm mag} . \tag{T11}
\]
Use (T1) at $u=1$ for the lower bound, integrate its upper bound above $W$ and use $W^{q-1}\mathbb E |C_0|=W^{q-1}\chi$ below $W$. All constants in the existence proof of $\zeta$ may depend on the fixed $\beta$. The constants in (T1) do not.

**Computer-assisted (certified for the finite cases).** The [gluing tests](tests/rate.py), [output](tests/rate.txt), enumerate finite periodic strips at two strengths, taking half-spaces truncated before wrapping, and check the balanced summation counts.

