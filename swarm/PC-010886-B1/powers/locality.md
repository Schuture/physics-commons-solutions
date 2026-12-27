# A local logarithm in a slab

**Proved.** Here and in [charge.md](charge.md) the construction is due to [T. C. Huang, Chapters 17, 33 and 34](https://hexagonmath.org/pdf/2612.02399v2). I give the details used, in particular the small contraction margin. A decay estimate for real evolution of diagonal observables suffices, and we will use a less precise decay rate. There is no spectral hypothesis about continuum scalars in this file.

Write $Z_i,X_i$ for the diagonal sign and the flip on a transverse layer $\Lambda\subset\mathbb Z^2$, initially finite. Put $\beta=\beta_c,\ \gamma=\operatorname{arctanh}(e^{-2\beta})$, $W_{ij}=Z_i Z_j$ on transverse edges. Allow strengths $0\le J_e\le\beta$. Inessential positive scalar factors in
\[
 T=U V U,\qquad U=\exp(\tfrac12\sum J_e W_e),\qquad V=\exp(\gamma\sum X_i)
\]
add only a constant to $H=-\log T$. This is the transfer matrix since the ratio of off-diagonal to diagonal entries of each site factor in $V$ is $e^{-2\beta}$. Denote by $\alpha(t)$ conjugation by $T^{it}$.

## L1. Range of the coupling

Here is the argument of Huang, Lemma 17.2. We need $9/4\le e^{4\beta}\le63/25$. At $5\tanh\beta<1$ susceptibility would be bounded by summing over simple paths ($6\cdot5^{n-1}$ choices suffice), deleting the path edges in the high-temperature expansion and bounding the remaining even sum by the full even sum. This contradicts (A1).

On a periodic $N^3$ lattice, $N\ge3$, use $\omega(A)=\operatorname{Tr}(T^N A)/\operatorname{Tr}T^N$, with full uniform couplings on the periodic layer. Let $g$ be the nearest-neighbour pair. Write $S(k,p)$ for the discrete Fourier sum of the spin pair at temporal momentum $k$ and transverse momentum $p$, and $Z(f)=N^{-1}\sum_i e^{ip\cdot i}Z_i$. The sum is the temporal Fourier sum of $\omega(T^{-t}Z(f)^*T^t Z(f))$ (by cyclicity or time reflection). Pair the two orders of eigenvalues $a>b$ in a real eigenbasis. They contribute
\[
 \frac{(a^N-b^N)|Z(f)_{ab}|^2}{\operatorname{Tr}T^N}\,
 \frac{h^{-1}-h}{\ell+h+h^{-1}-2},\qquad h=b/a,\quad\ell=2(1-\cos k),
\]
by geometric summation. The equal eigenvalues give a nonnegative addition only at zero temporal momentum. The sum of the numerators as a function of $\ell$ is
\[
    M=\omega([TZ(f)^*T^{-1},Z(f)])=2(\coth(2\beta)-g).
\]
Indeed only equal sites contribute. Multiplying the one-site commutator for $V_i=e^{\gamma X_i}$ on the right by $V_i$ gives $2X_i V_i/\sinh(2\beta)$. In a matrix element for the transfer step, inserting $X_i$ next to $V_i$ multiplies the weight by $e^{-2\beta s_i t_i}$ for layer spins $s_i,t_i$.

Cauchy gives derivative at least $1/M$ for the reciprocal of the sum of the displayed fractions (multiplicities included). The extra term at zero can only decrease the starting reciprocal. Applying successively along three axes yields $D(q)S(q)\le M$, $D(q)=\sum_j2(1-\cos q_j)$. Averaging gives $6(1-g)\le M$ so $M\le 6/(e^{4\beta}-1)$. Also $S(0)/N^3\to0$. Indeed by Jensen this squared-mean expectation is bounded by that for a fixed subcube, and periodic local limits are the unique critical Gibbs state. Then take the subcube large and use (A1). Averaging $S$ gives 1. Thus $e^{4\beta}\le 1+6\int 1/D$ with normalized torus measure. Passing the singularity in the sums costs $O(\delta)$ within radius $\delta$, excluding zero, by $D\ge c|q|^2$ there.

For completeness, $6\int 1/D=\sum_{n\ge0}P_n$, the return probabilities after $2n$ simple random walk steps. Average the two signs of $\sum\cos q_i$ before expanding. Split the steps into positive and negative and group by the number $j$ of positive steps in the first two directions. Then
\[
 P_n=36^{-n}\binom{2n}n u_n,\quad u_n=\sum_j F_n(j),
 \qquad F_n(j)=\binom nj^2\binom{2j}j .
\]
For $n\ge2$ one has $n^2u_n=(10n^2-10n+3)u_{n-1}-9(n-1)^2u_{n-2}$. Subtract the right-hand summand from the left and multiply by $n^2$. Cancellation gives $B(j+1)-B(j)$ with $B(j)=j^3(3j-4n)F_n(j)$. Put $r_n=(4n+1)/(4n+5)$. From $u_1=3,u_2=15$, induction gives $u_{n+1}/(9u_n)\le r_n$. Substitution of $r_{n-1}$ in the recurrence gives $r_n-2/((n+1)^2(4n+5)(4n-3))$. With $s_n=2n+1+1/(6n)$,
\[
 s_n-1-r_n(2n+1)s_{n+1}/(2n+2)
   =\frac{2+10/n-3/(n+1)}{12(n+1)(4n+5)}>0 .
\]
Hence $\sum P_n\le1+1/6+s_2(5/72)=1313/864<38/25$.

## L2. A bound on commutators

All distances in this file are ambient graph distances. If $A$ is a contraction supported on a fixed number of sites, $\alpha(z)A$ is bounded in operator norm uniformly on each fixed horizontal strip, independently of the volume. Indeed at integer heights conjugation by the displayed products expands support by at most two sites in distance per step, with uniformly bounded cost per incident gate. Then use the three-lines theorem on matrix elements (real time is unitary). In particular the second time derivative on the real line is bounded by Cauchy's formula.

For any contraction $B$ supported in $S$ we show
\[
       \|[\alpha(t) Z_i,B]\|\le C e^{\pi|t|-c\,{\rm dist}(i,S)}             \tag{L1}
\]
with some $c>0$. Use $\mathcal T,\mathcal U$ for conjugation by $T,U$, set $O_i A=(A-Z_iAZ_i)/2$ and $h=\sum_{j\sim i}J_{ij}Z_j$. Let $E_i$ be the normalized partial trace omitting $i$, extended back by identity. Put $E_\pm=\mathcal U^{\pm1}E_i\mathcal U^{\mp1}$ and $G_i=(E_--E_+)/2$. Both $E_\pm$ have diagonal output at $i$. On the two diagonal blocks of $A$,
\[
       G_i A=\tfrac12\operatorname{diag}
           (-\sinh(\operatorname{ad}h)A_{--},\ \sinh(\operatorname{ad}h)A_{++}).
\]
This follows by retaining only incident edges in the conjugations. If $\operatorname{dist}(i,S)\ge2$, $E_\pm B=B$ and $E_+\mathcal T=\mathcal T E_-$ by invariance of $E_i$ under the on-site conjugation at $i$ (and commutation with those off $i$). Put $\mathcal R_p=(p\mathcal T-1)/(p\mathcal T+1)$ for $p>0$. Apply $E_+$ to $B+F=p\mathcal T(B-F)$, $F=\mathcal R_p B$, and subtract to obtain $F=(E_++E_-)F/2+\mathcal R_p G_i F$. Thus
\[
                   O_i\mathcal R_p B=O_i\mathcal R_p G_i\mathcal R_p B.      \tag{L2}
\]

The logarithm preserves order, by the integral using the inverse resolvent. Since $e^{-2\gamma}T\le Z_iTZ_i\le e^{2\gamma}T$, $\|H-Z_iHZ_i\|\le 2\gamma=:a$. If $O_i A=0$,
\[
      \|O_i\alpha(t)A\|\le \sin(\min(a|t|,\pi/2))\|A\|.
\]
In fact the relative unitary $Z_i\alpha(-t)(Z_i)$ moves each unit vector along a path of speed at most $a$. Consequently for $a|t|\le\pi/2$ its eigenangles have absolute value at most $a|t|$, so its distance to $\cos(at)1$ is at most $\sin(a|t|)$. Commute it with $A$ to get the estimate, and use contractivity otherwise.

With $w(t)=1/\sinh(\pi t)$, set $L(t)=iw(t)\alpha(-t)B$ and $b_i=\sup_t\|O_i L(t)\|$ off $S$. These are bounded by $C$ from the same speed estimate. In Fourier convention $e^{-ikt}$ the principal value transform of $iw$ is $\tanh(k/2)$. Indeed combining half-lines and using the geometric series gives $4k\sum_{m\ge1,\ m\ {\rm odd}}(k^2+m^2\pi^2)^{-1}$, summed by subtracting the even terms in the Fourier series for $\cosh(k(t-1/2))$ on $[0,1]$ at zero (also use $2k$). In a transfer eigenbasis the transform of $L$ is thus $\mathcal R_{e^k} B$. Equation (L2) yields
\[
     O_i L(t)=\int iw(u)O_i\alpha(-u)G_i L(t-u)\,du.
\]
The integral is ordinary, since $G_iB=0$ makes $G_i L$ smooth and rapidly decreasing in finite volume and the rotation estimate applies to its diagonal output. The series for $\sinh$ gives
$\|G_i L(t)\|\le \sinh(8\beta)\sum_{j\sim i} b_j/8$,
using $\|\operatorname{ad}h\|\le 8\beta$ after the first commutator. Missing neighbours count as zero. We get
\[
 b_i\le(q/4)\sum_{j\sim i} b_j,\qquad
 q=\tfrac12\sinh(8\beta)\ I(a),\quad
 I(a)=\int\frac{\sin(\min(a|t|,\pi/2))}{|\sinh(\pi t)|}\,dt.
\]
Here $I(a)/a$ is nonincreasing in $a$ by concavity and $a\sinh(8\beta)$ increases in $\beta$ since $-a'/a\le 2/(1-e^{-4\beta})\le18/5$. Evaluate at $x=e^{4\beta}=63/25$. Removing the clipping gives $\tanh(a/2)=x^{-1/2}<63/100$. Expanding on the clipped part, the correction is
\[
       4\sum_{m\ge1,\ m\ {\rm odd}}\frac{a^2 e^{-m\pi^2/(2a)}}{m\pi(m^2\pi^2+a^2)}
          \le\frac{4A^2\cdot25}{P(P^2+A^2)\cdot624}<1/100,
\]
where $P=25/8<\pi$ and $a<\log(163/37)<A=3/2$. Here $P^2/(2A)>13/4$ and $e^{13/4}>25$ by Taylor sums as in the test. Thus $q<(31/20)(64/100)=124/125$. Iterate the contraction $\operatorname{dist}(i,S)-1$ times and move the evolution back to $Z_i$ to prove (L1).

## L3. Local energies

Use $D_e=\partial_{J_e}H$. Differentiating $T$ gives $(W_eT+TW_e)/2$. Hence differentiating $\exp(-H)$ in an eigenbasis of $H$ gives
\[
 D_e=-f(\operatorname{ad}H)W_e,\qquad
 f(x)=\tfrac{x}{2}\coth(x/2)=
  1+\frac{\pi}{2}\int\frac{1-\cos(ux)}{\sinh^2(\pi u)}\,du .
\]
The removable value is 1. Expand the denominator kernel in $e^{-2\pi |u|}$ to get the sum $2\sum_{n\ge1}x^2/(x^2+4\pi^2n^2)$ for the integral term, by the same Fourier series. The numerator operator is $W_e-(\alpha(u)W_e+\alpha(-u)W_e)/2$, of norm at most $C\min(u^2,1)$ by the strip bound. In particular $\|D_e\|\le C$.

For a contraction $A$ of **any** support at distance $d$ from $e$,
\[
        \|[D_e,\alpha(t)A]\|\le C e^{\pi|t|-c'd}
\]
for some $c'>0$. Indeed move the time to the bond and use (L1) for both factors. For $|u|\le1$ the commutator of the numerator is bounded by $C\min(u^2,e^{\pi|t|-cd})$. Its integral with the singular kernel costs at most $C e^{\pi|t|/2-cd/2}$. For $|u|>1$ use $C e^{\pi(|u|+|t|)-cd}$.

Turn off crossing bonds of a set containing the $r$-neighbourhood of $\operatorname{supp}A$ by linear interpolation. Differentiate $\alpha(t)A$ in that parameter, integrating the commutator with $\sum J_e D_e$ over a time interval of length $|t|$ (variation of constants, the remaining time unitary). Thus for fixed-size support
\[
         \|\alpha(t)A-\alpha_{\rm cut}(t)A\|\le C e^{\pi|t|-c''r}           \tag{L3}
\]
by summing over edges, with at most $C(1+j)$ edges at distance $j$. For larger supports the bound is multiplied by their cardinality. Apply (L3) in the formula for $D_e$, for a set containing the $r$-neighbourhood of $e$, using again the minimum with $Cu^2$ near zero. The difference in $D_e$ is $O(e^{-c'''r})$. At the decoupled end it uses only the chosen set, by the tensor product rule. All positive decay constants may decrease in subsequent applications.

Integrating from zero transverse bonds proves
\[
 H=\sum_i e_i,\qquad
 e_i=-\gamma X_i+\tfrac12\sum_{e\ni i}J_e\int_0^1 D_e(sJ)\,ds           \tag{L4}
\]
up to the scalar normalization. These real symmetric even matrices have norm bounded by a constant and approximants on distance-$r$ neighbourhoods with exponentially small norm errors, independent of the layer. They thus have norm limits under exhaustion. In the next file we center $e_i$ by the normalized leading transfer vector state, which changes only the additive scalar.

**Checks.** [log_transfer.py](../tests/log_transfer.py) with [output](../tests/log_transfer.txt) includes **computer-assisted (certified)** checks of the scalar arithmetic (the walk recurrence through $n=49$), and **numerical** tests of (L2), the rotation and derivative formulas, (L4) and the commutator identity in the next file, on small free layers.
