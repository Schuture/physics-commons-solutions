# Finite tests force large-spin contributions strictly below twist $2s$

**Proved.** Here is a more specific obstruction to promoting the finite Wick construction of §8 to full crossing. A stress term of strength bounded away from zero forces **additional twists below $2s$ at unbounded spin**, even in the single-correlator problem. This is compatible with the mixed enclosure, which has no restriction of this kind. The argument uses only finite jets and can also use weight near conservation in place of stress exchange. No inversion formula, continuation to a second sheet, or assumption on Regge growth enters the proof.

## 1. Statement

Use the definitions and assumptions of [LIMIT.md](LIMIT.md), §A. Take
\[
 \tfrac12\le d_0<s<1,\qquad
       0<\theta<\frac{s-d_0}{4s},\qquad
 P_0=\sum_{\ell=2,\ 3\le D\le 2+2d_0}\kappa^2 .
\]
Require $P_0/M\ge p_0>0$ with $M=G(1/2,1/2)$. The threshold $p_0$ is fixed. Take odd integers $m$ and require the crossing jets at the symmetric point up to total order $2m+1$. For all sufficiently large $m$ the OPE gives positive primary measure to
\[
 \begin{split}
   &m^\theta<\ell\le20\sqrt{m\log m},\qquad D<m,\\
   &1\le D-\ell< 2s-c\left(\frac{\log m}{m}\right)^{d_0}.          \tag{T1}
 \end{split}
\]
Here $c>0$ and the starting order can depend on $s,d_0,\theta,p_0$, uniformly on compact sets with strict slack in the stated strict inequalities. The rate has asymptotic meaning. In particular, for a fixed full solution with a nonzero stress term one can use $d_0=1/2$ and $p_0=P_0/M$ however small that number is. A finite set of possibly strong extra low-spin exchanges cannot suffice. No gap below $2s$ that stays fixed as $m$ tends to infinity is claimed.

**Computer-assisted (certified) application.** For the mixed enclosure of §1 of the notes one can even drop the requirement of a stress tensor in applying (T1). Use $d_0=0.500025$ and $\theta=1/120$. The lower bound $\mathcal T_{<}(0.00005)>0.025$ in §13 implies $P_0>0.025$, since $0<4r_*<1$. The first derivative estimate in LIMIT §B applies with $D\ge2s$ for all nonidentity primaries in $\sigma\times\sigma$, by the enclosure of $e$. Thus $M<4$ and one can take $p_0=1/160$. These parameter choices are uniform on the closed bounding rectangle. They give a consequence about formal crossing, including spectra with arbitrarily many near-conserved primaries. The asymptotic assertion involves higher tests than those in the numerical enclosure.

## 2. A normalized crossing equation and a filter

**Proved.** Write
\[
  \delta=64\frac{\log m}{m},\quad w=1-\delta,\quad
  b_*=\frac{s-d_0}{2s},\quad z=m^{-b_*},\quad J=m^\theta,\quad
  L=20\sqrt{m\log m}.
\]
All estimates below are for sufficiently large $m$. Constants in the $O$ and $o$ estimates may depend on the parameters of §1, never on the other features of the candidate data. Use the monomial expansion (A3) and the cut $a+b-2s\le m-2$ of LIMIT §C. The letters $a,b$ always refer to powers of the two arguments of $G$ in that order. Put
\[
 U(x,y)=(xy)^{-s}G^\flat(x,y).
\]
By (A8), the difference between $U(x,w)$ and $U(1-x,\delta)$ is $O(Mm^{-27})$ whenever $\delta\le x\le1-\delta$. We apply this estimate to finitely many $x=2^j z$ with $j\ge0$ bounded independently of $m$. We will also use
\[
 U(1-x,1/2)=O(M z^{-s}),\qquad
 G^\flat(1-x,\delta)=O(M),\qquad
 U(x,w)=O(M\delta^{-s}).                                       \tag{T2}
\]
The first follows by (A8) and $G^\flat(x,1/2)\le M$. For the second, every nonidentity monomial has $b\ge1/4$ by (A3) and unitarity. Its value at $(1-x,\delta)$ is at most $(2\delta)^{1/4}$ times its value at $(1-x,1/2)$. Use $\delta^{1/4}z^{-s}=o(1)$ since $b_*s=(s-d_0)/2<1/4$. Add the identity. The third follows by (A8).

Choose an integer $k$ so $b_*(k+1)>d_0$. Let $P(t)=\sum_j p_j t^j$ be
\[
        (t-1)(t-2^{-s})\prod_{i=1}^k(t-2^i)^2
\]
divided by its positive derivative at $1$. Apply $\mathcal D f=\sum_j p_j f(2^j z)$ to the two sides of the approximate crossing equation, as functions of $x$. The important facts are
\[
 \mathcal D x^\alpha=z^\alpha P(2^\alpha),\qquad
 \mathcal D\log(1/x)=-\log 2.
\]
This filter kills the direct identity as well as the first $k+1$ integer powers $x^0,\ldots,x^k$ in the crossed identity. It is nonnegative on direct powers with $\alpha\ge0$. The constant term in a logarithmic asymptotic can depend strongly on spin and drops out as well.

## 3. The collinear coefficients needed in both channels

**Proved.** For a nonidentity primary of dimension $D$ and spin $\ell$, set $d=(D-\ell)/2,\ h=(D+\ell)/2=d+\ell$. In a power of the second argument $b<s$ the only possibility is $b=d$, since by (1)–(3) of the notes and (A3) the increments from $d$ are nonnegative integers. The coefficient series of that lowest power in the block is
\[
   C_\ell\,t^h\sum_{n\ge0}c_n(h)t^n,\qquad
 C_\ell=4^{-\ell}\binom{2\ell}{\ell},\qquad
 c_0=1,\quad \frac{c_{n+1}}{c_n}=\frac{(n+h)^2}{(n+1)(n+2h)} .   \tag{T3}
\]
Here $t$ is the first argument. To check this, at the lowest power of the second argument the Casimir equation of LIMIT §D gives
\[
 t^2((1-t)g''-g')=(C_{D,\ell}/2-d(d-2))g=h(h-1)g .
\]
In taking the leading term the cross derivative coefficients give $-d$ on the operator side in addition to $d(d-1)$. The leading coefficient $C_\ell$ follows from the extremal exponential in $P_\ell(\cosh X)$ and $4\rho(t)\sim t$. Substitution gives (T3). The calculation is valid first at positive fixed $t<1$ by local absolute convergence. Each higher power at fixed $b=d$ has $a=h+n$ by the integral level shifts. Interchanging the arguments gives the corresponding result for $a<s$.

For $1/4\le h\le J+1$ we need uniform control after cutting (T3) at $n\le m-2+2s-D$ when $d<s$. Write $B_h=\lim_{n\to\infty} n c_n$. This limit exists and is positive, since
\[
      \frac{(n+1)c_{n+1}}{n c_n}=1+\frac{h^2}{n(n+2h)},\qquad n\ge1 .
\]
Also $B_h\ge h/2\ge1/8$, and $0\le1-n c_n/B_h\le2h^2/n$ by summing logarithms of the ratios. With $x=2^j z$ as above, uniformly in this range of $h$,
\[
 \frac{(1-x)^{h-s}}{B_h}
       \sum_{0\le n\le m-2+2s-D} c_n(1-x)^n
       =\log(1/x)+A_h+o(1).                                   \tag{T4}
\]
Indeed take $A_h=1/B_h-\sum_{n\ge1}(1/n-c_n/B_h)$. Before multiplication by the prefactor $(1-x)^{h-s}$ and before the cut, the error is bounded by $2h^2\sum_{n\ge1}\min(1,nx)/n^2=O(h^2x(1+|\log x|))$. The omitted normalized tail is $O(e^{-mx/2}/x)$ since $D=\ell+2d\le J+2$ here. Multiplication by $(1-x)^{h-s}=1+O((h+1)x)$ costs $O((h+1)x(8+|\log x|))$, using $c_n/B_h\le1/n$. The errors go to zero by $2\theta<b_*$. In particular applying $\mathcal D$ to the left side gives at most $-(\log 2)/2$.

## 4. Very high spins in the cut

**Proved.** For $\ell>L$ the total contribution in $U$, on either side, of terms having at least one of $a,b$ below $s$ is $o(M)$, also after $\mathcal D$. The additional jets up to $2m+1$ enter here. Suppose $b=d<s$ in (T3). Each retained term has $D+n\le m-2+2s<m$, hence $h<m,\ n<m$. The corresponding coefficient at $n+m$ in the **same** series has $a+b-2s\le2m-2$. On the original expansion the sum of the unscaled coefficients with $a+b-2s\le 2m-2$ is
\[
     \int_{a+b-2s\le2m-2}2^{a+b}\,d\nu\le
          2^{2s}\int_{q\le2m}2^q\,d\nu=O(Mm^3)
\]
by (A6) at order $2m+1$, with $q=\lceil a-s\rceil+\lceil b-s\rceil$. For $1\le i\le 2m$ the logarithm of the ratio $(i+1)c_{i+1}/(i c_i)$ is at least $h^2/(16m^2)$, since $i(i+2h)\le8m^2$ and $h<m$. Therefore
\[
      \frac{c_n}{c_{n+m}}\le2(m+1)\exp(-h^2/(32m)).
\]
For $n=0$ use also $c_0/c_1=2/h$ with $h\ge L>1$. Comparison termwise with the injectively shifted terms, keeping primary labels separate, proves a bound $O(Mm^4 (z\delta)^{-s}e^{-L^2/(32m)})=o(M)$ after normalization. The same proof applies when $a<s$.

## 5. Comparing signs

**Proved.** Suppose there is no positive measure in (T1), and put $\eta=(c/2)(\log m/m)^{d_0}$, with $c$ to be chosen. In the middle range $J<\ell\le L$ all terms retained then have $d\ge s-\eta$, up to sets of zero measure. The following estimates exhaust the filtered terms.

* **Direct channel.** The identity is killed. The contribution of all nonidentity spins $\le J$ in absolute value after filtering is at most
\[
 O(M z^{-s}(J+1)^{2s}\log m)=o(M\delta^{d_0-s}).
\]
Use positivity, (A13) at the fixed $z_*$ for all the smaller $x$, and $b_*s+2s\theta<s-d_0$. Of the remaining terms only $a<s$ can contribute negatively. Section 4 takes care of $\ell>L$. In the middle range $P(2^{a-s})\ge-O_s(\eta)$ by the mean value theorem (the constant also depends on $k$). By (T2) the filtered direct side is bounded below by
\[
                -O(M\eta\delta^{-s})-o(M\delta^{d_0-s}).         \tag{T5}
\]
* **Crossed channel.** The identity gives $O(z^{k+1}\delta^{-s})=o(\delta^{d_0-s})$ by its Taylor series. All nonidentity terms with $b\ge s$ at any spin and those of middle spins with $s-\eta\le b<s$ are bounded in absolute value after filtering by $O(M z^{-s})=o(M\delta^{d_0-s})$. Indeed before filtering compare with $(1-x,1/2)$ using (T2) and $(2\delta)^{-\eta}=O(1)$. Again §4 handles $b<s$ above $L$. Finally every term grouped by primary at $\ell\le J,\ b=d<s$ has nonpositive filtered response by (T4). The spin-two portion counted by $P_0$ alone gives the upper bound
\[
      -\tfrac38\,\tfrac18\,\tfrac{\log 2}{2}\,
                 P_0\,\delta^{d_0-s}+o(M\delta^{d_0-s})            \tag{T6}
\]
on the entire filtered crossed side, since $C_2=3/8$, $B_h\ge1/8$ and $\delta^{d-s}\ge\delta^{d_0-s}$ there.

The crossing error is $O(Mm^{-27})$. Since $\eta\delta^{-d_0}=c/(2\cdot 64^{d_0})$, choosing $c$ sufficiently small in terms of the fixed parameters makes (T5) strictly larger than (T6) by more than this error for sufficiently large $m$. This proves (T1). Compact parameter sets as in §1 allow a single $k$ and uniform bounds in the polynomial and power estimates.

**Numerical diagnostics.** `python3 search/twist.py` checks the coefficient recursion, the shift estimate and the filter, including signs and the normalized logarithmic response for several $h$. For the large filter the cancellations at the integer powers need hundreds of decimal digits. See `output/twist.txt`. The proof uses the analytic limits and exact signs above.

