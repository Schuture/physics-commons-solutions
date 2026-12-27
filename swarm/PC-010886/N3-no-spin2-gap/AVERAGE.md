# An averaged twist deficit from finite crossing data

**Proved.** This is a further result about the single correlator. With a positive stress term, either higher spins approach or saturate the spin unitarity bound, or one can locate twists approaching $2s$ **from below** and compute a signed first moment of their distribution. The precise alternatives allow varying spectra, including measures. The result about the mean is for an explicit average over a growing range of spins and a shrinking twist window. No claim is made about an individual trajectory. This supplement has no role in the dimension or OPE enclosure.

## A. A finite-order dichotomy

Use the hypotheses and notation of [TWIST.md](TWIST.md) §1, including $P_0/M\ge p_0$ and crossing through order $2m+1$ for odd $m$. Here also require $M\le M_0<\infty$, uniformly. This follows in the mixed application and in particular for a fixed full solution. Choose $0<\gamma<s-d_0$ and set
\[
  \delta=\frac{64\log m}{m},\quad w=1-\delta,\quad
  \beta=\frac{\gamma}{2(1+s)},\quad \xi=\frac{\beta}{4},\quad
  J=m^{\beta/8},\qquad L=20\sqrt{m\log m}.
\]
As before, write $d=(D-\ell)/2$, $h=d+\ell$.

For every sufficiently large $m$, consider the following two tests on the data.

1. There is positive primary measure at
\[
       D<m,\qquad J<\ell\le L,\qquad d<d_0+\gamma.                 \tag{B1}
\]
2. The estimates (B3) below hold.

**Proved.** Whenever the first test fails the second holds, with constants depending only on the parameters $s,d_0,p_0,M_0,\gamma$. Here are the definitions for (B3). Use $C_\ell,c_n(h),B_h$ from (T3)–(T4). Put
\[
 \begin{split}
   \mathcal B &= \sum_{\ell\le J,\ d<s}'\kappa^2 C_\ell B_h\,\delta^{d-s},\\
   \Omega(D,\ell)&=\kappa^2 C_\ell\, w^{h-s}
      \sum_{0\le n\le m-2+2s-D} c_n(h)w^n .
 \end{split}                                                       \tag{B2}
\]
The prime omits the identity. As in the other supplements all sums can be integrals, with $\kappa^2$ representing the primary measure. In the following three sums the range is
\[
   \mathcal S_m=\{J<\ell\le L,\ D\le m-2+2s,\ |d-s|\le m^{-\xi}\}.
\]
The estimates are
\[
 \begin{aligned}
     \sum_{\mathcal S_m}\Omega &=\delta^{-s}(1+O(m^{-\xi})),\\
     \sum_{\mathcal S_m}\Omega(s-d) &=\mathcal B(1+O(m^{-\xi})),\\
     \sum_{\mathcal S_m}\Omega(s-d)^2 &=O(\mathcal B\,m^{-2\xi}).
 \end{aligned}                                                      \tag{B3}
\]
In particular $\mathcal B\ge (3/64) p_0 M\delta^{d_0-s}$ by (T3). Thus one gets positive primary measure with
\[
             c\delta^{d_0}\ \le\ 2s-(D-\ell)\ \le\ 2m^{-\xi}
              \quad\text{in }\mathcal S_m                            \tag{B4}
\]
for some fixed $c>0$. Indeed the weighted average of the deficit is strictly greater than this lower bound for small enough $c$.

**Proved corollaries.** In a fixed full solution with a stress term, take $d_0=1/2$. Either there are unbounded spins with twists tending to one (possibly equal to one), or there exist a positive $\gamma$ and a fixed spin above which all twists are at least $1+2\gamma$. In the latter case reduce $\gamma$ if necessary so that $\gamma<s-1/2$, and (B3)–(B4) apply for all sufficiently large $m$. These alternatives do not assume the absence of light scalars.

In the second case suppose, in addition, all nonidentity twists in $\sigma\times\sigma$ are at least one and the only twist-one contribution is the stress tensor with coefficient $\kappa_T^2$. Then
\[
  \frac{\sum_{\mathcal S_m}\Omega(2s-D+\ell)}
       {\sum_{\mathcal S_m}\Omega}
     \ \sim\ \frac{32}{\pi}\kappa_T^2\sqrt\delta.                     \tag{B5}
\]
For a mixed solution in the enclosure the assumptions about scalar twists follow automatically. The extra hypotheses on spinning exchange for (B5) are separate from N3. Even with **no** assumption about a stress tensor the dichotomy (B1) or (B3) applies to the mixed enclosure with the $d_0,p_0$ of TWIST §1, $M_0=4$ and, for example, $\gamma=0.012$.

For comparison, [Komargodski and Zhiboedov, arXiv:1212.4103](https://arxiv.org/pdf/1212.4103), (3.11)–(3.14), match a collinear logarithm in the large-spin expansion. In (B3) the weights are themselves the cut collinear sums at $1-\delta$. This avoids having to pass to a pointwise expansion in inverse spin or assume an isolated family of large-spin trajectories. The leading accumulation results cited in LIMIT use different limits. I do not use those statements to infer a rate for the signed moment.

## B. The filters

**Proved.** Put $z=m^{-\beta}$. Throughout the proof use the cut $a+b-2s\le m-2$ in the monomial expansion (A3). A primary with $d$ has exponents $a,b\in d+\mathbb Z_{\ge0}$. Whenever $a=d$ its partner has the form $b=h+n$ with coefficients given in (T3), including the OPE weight and $C_\ell$. Use the same statement with the variables interchanged. Define
\[
  U(x,y)=(xy)^{-s}G^\flat(x,y).
\]
Write $\sum\omega f(a-s)$ for the sum of the monomials of $U(z,w)$, each with its nonnegative value $\omega$ and multiplied by the indicated function. The identity may be included.

Choose an integer $k$ with $\beta(k+1)>d_0+2\xi$. Define the polynomials
\[
  R(t)=\frac{t-2^{-s}}{1-2^{-s}}\prod_{i=1}^k
       \left(\frac{t-2^i}{1-2^i}\right)^2,\qquad
  P(t)=(t-1)R(t),\qquad Q(t)=(t-1)^2R(t).
\]
Take $t=2^{a-s}$ in direct sums. All three vanish on the direct identity, $R\ge0,\ Q\ge0$ on the full direct spectrum, $P'(1)=1$ and $Q(1)=Q'(1)=0$. Use each polynomial as in TWIST §2 to combine the evaluations at $x=2^jz$. By (A8), the sums differ from the corresponding combinations on $U(1-x,\delta)$ by $O(Mm^{-27})$. The degree remains fixed as $m$ grows. The comparisons (T2) remain valid since $\beta s<1/8$.

We first show
\[
 \begin{aligned}
  \sum\omega R(t)&=\delta^{-s}(1+O(m^{-1/9})),\\
  \sum\omega P(t)&=-(\log 2)\mathcal B+O(\mathcal B\,m^{-2\xi}),\\
  \sum\omega Q(t)&=O(\mathcal B\,m^{-2\xi}),\\
  \mathcal B&=O(\delta^{-s}m^{-1/9}).
 \end{aligned}                                                     \tag{B6}
\]
The crossed identity is $\delta^{-s}(1-x)^{-s}$. Its Taylor terms through $k$ give exactly $\delta^{-s}$ for $R$ and zero for the other two. The error is $O(\delta^{-s}z^{k+1})=O(\mathcal B m^{-2\xi})$. The **entire** crossed nonidentity contribution before any filtering is
\[
           O(M\delta^{1/4-s}z^{-s})=O(\delta^{-s}m^{-1/9})
\]
by comparison with $(1-x,1/2)$ as in (T2). This proves the first line (use directly $\beta(k+1)>1/2$ for the identity error).

For $P,Q$ we need a better estimate. Assume (B1) fails. All retained terms have $D<m$. Terms with $b\ge d_0+\gamma$ have total bounded at each evaluation by
\[
 O(M\delta^{d_0+\gamma-s}z^{-s})=O(\mathcal B m^{-2\xi})
\]
by the same comparison, since $\gamma-\beta s>2\xi$. This includes all terms with $J<\ell\le L$ and all terms with $b\ge s$. For $\ell>L$, terms with $b<s$ are $O(Mm^{-6})$ by TWIST §4, since $m^4(z\delta)^{-s}m^{-400/32}=O(m^{-6})$.

For $\ell\le J$ group **all** terms with $b<s$ by primary, treating $b\ge s$ separately. These groups use $b=d$. For their normalized collinear response, (T4) holds with error $O(m^{-2\xi})$ since $(J+1)^2 z\log m=O(m^{-3\beta/4}\log m)$. The $P$ filter gives $-\log 2+O(m^{-2\xi})$ and $Q$ gives $O(m^{-2\xi})$. Summation gives the second and third lines. Moreover the $P$ response of these groups is bounded in magnitude by a constant times the entire crossed nonidentity bound by positivity before filtering. As its magnitude is at least $(\log 2)\mathcal B/2$, this proves the last line.

## C. Localization and the mean

**Proved.** On $|a-s|>m^{-\xi}$ one has $|t-1|\ge c_1m^{-\xi}$, for some $c_1>0$. Hence the discarded $R$ sum there is $O(m^{2\xi}\sum\omega Q)=O(\mathcal B)$ and the discarded *absolute* $P$ sum is $O(m^\xi\sum\omega Q)=O(m^{-\xi}\mathcal B)$. Both estimates use $R\ge0$. In the remaining window $a=d$, since $d\ge1/4$ on nonidentity terms and $s<1$. For large $m$ all filters are bounded on this window.

We may discard $\ell\le J$ here as well. By (A13) and positivity, their total in $U(z,w)$ is at most
\[
          O(M z^{-s}(J+1)^{2s}\log m)=O(\mathcal B m^{-2\xi}),
\]
using $\beta s+\beta s/4+2\xi<s-d_0$ and $z$ eventually below the fixed small argument in that estimate. For $\ell>L$ use the shift in TWIST §4 also for $a=d$ slightly above $s$. The same series (T3) and bound $D+n<m$ apply. These contributions are again $O(Mm^{-6})$. Remaining terms are precisely the collinear terms of $\mathcal S_m$, with total weight per primary $z^{d-s}\Omega$.

Write $v=d-s$. Uniformly on $|v|\le m^{-\xi}$ we have
\[
 R(2^v)=1+O(v),\quad P(2^v)=(\log2)v+O(v^2),\quad
 Q(2^v)\ge c_2 v^2,\qquad z^v=1+O(|v|\log m)
\]
for some fixed $c_2>0$. The $Q$ sum gives the third line of (B3). Thus replacing $z^v P(2^v)$ by $(\log2)v$ costs $O(\mathcal B m^{-2\xi}\log m)$, proving the second line of (B3). For the first line, $R$ in (B6) first shows $\sum_{\mathcal S_m}\Omega=O(\delta^{-s})$. The cost of replacing $z^v R(2^v)$ by one is bounded by Cauchy–Schwarz by
\[
   O\!\left((\log m)\sqrt{\delta^{-s}\mathcal B m^{-2\xi}}\right)
       =O(\delta^{-s}m^{-\xi}).
\]
This proves (B3) since $\xi<1/9$.

## D. Normalization of the stress contribution

**Proved.** Under the additional assumptions for (B5), $\delta^{s-1/2}\mathcal B$ tends to $\kappa_T^2 C_2 B_{5/2}$. At bounded spins and $1/2\le d<s$, dominated convergence follows from (A3) and the uniform bound on $B_h$ there from the ratio in §3 of TWIST. The remaining spins above the fixed cutoff of the twist assumption have $d\ge 1/2+\gamma$. For these terms in $\mathcal B$ the filtered logarithm argument giving its upper bound in (B6) now gives $O(M\delta^{1/2+\gamma-s}z^{-s})=o(\delta^{1/2-s})$.

With $A_j=4^{-j}\binom{2j}{j}$, (T3) gives
\[
    c_n(5/2)=\frac{128}{3}A_{n+2}^2\frac{(n+1)(n+2)}{(n+3)(n+4)}.
\]
For completeness, $j A_j^2\to1/\pi$ follows by integrating powers of sine on $[0,\pi/2]$. Integration by parts gives $I_{2j}=(\pi/2)A_j$ and $I_{2j+1}=1/((2j+1)A_j)$. Then $I_{2j+1}\le I_{2j}\le I_{2j-1}=(2j+1)I_{2j+1}/(2j)$. Thus $C_2 B_{5/2}=16/\pi$. Taking the ratio in (B3) and using the factor of two in the twist gives (B5).

**Numerical diagnostics.** Run `python3 search/average.py`. The tests include exact products, the signs and relations of the three filters, and the filtered stress response at high precision. See `output/average.txt`.
