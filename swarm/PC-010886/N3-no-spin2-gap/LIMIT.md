# Stress exchange, finite tests and the large-spin spectrum

**Proved.** This is a companion to §8 of [NOTES.md](NOTES.md). The stress term inserted there may be taken strictly positive at every finite order. Its strength necessarily tends to zero if only bounded spins are allowed to change. This holds even when infinitely many primaries at these spins can change. Here I quantify this effect, and explain separately what imposing a uniform lower bound on the stress coefficient would do to the passage to infinite order.

## A. Statements

Use a unit-normalized external scalar with $1/2<s<1$. Let $G(z,w)$ be positive identical-scalar OPE data in three dimensions, in the normalization (1) of the notes, including the unit operator with coefficient one. Assume unitarity and convergence in the open radial domain. Integrals over primary dimensions are allowed. Write $G_{>J}$ for the sum over **primary** spins above $J$, $G_0=1+(zw)^s+(zw/((1-z)(1-w)))^s$ for the Wick answer, and $p$ for the sum of the squared block couplings at $(D,\ell)=(3,2)$. Put $M=G(1/2,1/2)\ge 1$.

Test crossing at $z=w=1/2$ through total derivative order $m$, where $m$ is odd. The data may change with $m$. No other crossing tests are assumed. For
\[
 z_*=2^{-20},\qquad \delta=64(\log m)/m,\qquad 2\le J\le m^{1/4},
\]
and all sufficiently large $m$,
\[
 \begin{split}
 &G_{>J}(z_*,1-\delta)-(G_0)_{>J}(z_*,1-\delta)\\
 &\qquad\ge c_s\,p\,\delta^{1/2-s}
          - C_s M (J+1)^{2s}\log m,\qquad
 c_s=\tfrac38(1-z_*)^{5/2-s}(z_*/2)^s .                  \tag{A1}
 \end{split}
\]
Here $C_s$ is finite and independent of the data, $m$ and $J$. Only the rate is of interest. The numerical constants in the proof give a very late onset.

Consequences include the following.

* **Proved.** Suppose spins $>J$ agree with Wick, or their total at the indicated point is at most the Wick total. Then
\[
   \frac pM= O_s\left((J+1)^{2s}\frac{(\log m)^{s+1/2}}{m^{s-1/2}}\right).
                                                               \tag{A2}
\]
If all nonidentity dimensions are at least $2s$, then $M\le 1+1/(\sqrt2-1)$ by the first crossing derivative alone. Thus the estimate applies to $p$ itself in the spin-two construction of §8, uniformly in the number and location of all its weight changes.
* **Proved.** A full solution of crossing with $p>0$ must change the Wick data at unbounded primary spin. In fact for every $0<\theta<(s-1/2)/(2s)$, the excess in (A1) diverges along $J=\lfloor m^\theta\rfloor$. This concerns an excess in a particular weighted sum. There is no conclusion of a uniform fractional increase of individual couplings.
* **Proved.** For the full-crossing question with otherwise unrestricted spins there is a compactness criterion in §E below. It retains a uniform lower bound on $p$ if one can be imposed at every order. Neither this criterion nor (A1) decides whether a full solution with $e=2s$, a single visible relevant scalar and $p>0$ exists in N1.

The lightcone mechanism is familiar. For comparison, [Pal, Qiao and Rychkov](https://arxiv.org/pdf/2212.04893), Theorem 2.1, prove twist accumulation at $2s$ for discrete spectra under a twist gap. [Van Rees](https://arxiv.org/pdf/2412.06907), Theorem B.2 and (31), (37), addresses the leading distribution in twist. Here the subtraction in (A1) and the restriction to **finite derivative tests** matter. The proof below uses neither of these theorems.

## B. A positive expansion and its moments

**Proved.** For $0<z,w<1$ expand
\[
     G(z,w)=\int (2z)^a(2w)^b\,d\nu(a,b),\qquad a,b\ge0,
     \qquad \int d\nu=M .                                      \tag{A3}
\]
The identity has weight one at $(0,0)$. This is an expansion of the blocks themselves, not a new independent spectral ansatz. Indeed (1) of the notes and the positive exponential expansion of the Legendre polynomial give powers of $\rho(z),\rho(w)$ with both exponents at least $(D-\ell)/2$, summing to $D+n$ at level $n$. For $A\ge0$ the expansion of $\rho(z)^A$ has positive or zero coefficients at $z^{A+k}$. To see this, integrate $z\,\partial_z\log\rho(z)=1/\sqrt{1-z}$ and exponentiate after taking out $(z/4)^A$. Thus $a,b\ge(D-\ell)/2$ on a primary's contribution. The series converges by positivity, or comparison to the aligned radial value. The same comparison justifies any fixed number of derivatives in the open interval.

With $x=2z-1,\ y=2w-1$ let $K=(4zw)^{-s}G$. Its crossing equation is invariance under $(x,y)\mapsto(-x,-y)$. Multiplication or division by a nonvanishing analytic even prefactor preserves the odd jet conditions. In particular, putting $\gamma=a+b-2s$, the diagonal tests imply
\[
       \int \binom{\gamma}{i}\,d\nu=0,\qquad 1\le i\le m,\quad i\text{ odd}.
                                                               \tag{A4}
\]
The first gives $\int(a+b)\,d\nu=2sM$. If $D\ge2s$ off the identity, the diagonal logarithmic derivative in the original $\rho$ series at $1/2$ gives
\[
   2sM=\int(a+b)\,d\nu\ \ge\ \sqrt2\,2s(M-1).
\]
This proves the bound on $M$.

For $\gamma\ge-2s>-2$ and $\gamma\le i+1$, $|\binom{\gamma}{i}|\le i+1$. For negative $\gamma$ compare factors to $\binom{-2}{i}$. For $0\le\gamma<i-1$, with $j=\lfloor\gamma\rfloor$, bound the product of the first $j+1$ factors by $(j+1)!$ and of the remaining factors by $(i-j-1)!$. For $i-1\le\gamma\le i+1$ use monotonicity. The binomial is nonnegative for $\gamma\ge i-1$. For odd $i$ the integral of its absolute value is therefore at most $2(i+1)M$ by (A4). For even $i\le m-1$ use also $\binom{\gamma}{i}\le(i+1)\binom{\gamma}{i+1}$ when $\gamma\ge i+1$. Together these give
\[
  \int\left|\binom{\gamma}{i}\right|d\nu\le 3(i+1)(i+2)M,
                      \qquad 0\le i\le m.                      \tag{A5}
\]

Set $k=\lceil a-s\rceil,\ l=\lceil b-s\rceil,\ q=k+l$. Both $k,l$ are nonnegative, and $\gamma\le q\le\gamma+2$. For $i\le q$ compare $\binom qi$ to $\binom{\gamma+2}i$ by monotonicity and expand the latter with the binomial theorem. Thus
\[
     \int \binom qi\,d\nu\le 12(i+1)(i+2)M,\qquad 0\le i\le m.     \tag{A6}
\]
For each atom the sum of the absolute Taylor coefficients of degree $n$ in $(1+x)^{a-s}(1+y)^{b-s}$ is at most
\[
       \sum_{i=0}^n(n-i+1)\binom qi .                            \tag{A7}
\]
Indeed take out $(1+x)^k(1+y)^l$. The exponents remaining are in $(-1,0]$, whose individual coefficients are bounded by one.

## C. Approximating crossing away from the center

**Proved.** Let $G^\flat$ be the positive part of (A3) with $\gamma\le m-2$, and let $K^\flat=(4zw)^{-s}G^\flat$. On $\delta\le z,w\le 1-\delta$,
\[
 |K^\flat(x,y)-K^\flat(-x,-y)|=O(Mm^{-27}).                     \tag{A8}
\]
Here and below the cut is on the powers in (A3), including the powers from descendants. It need not select whole blocks.

In fact write $r=1-2\delta$, so $|x|,|y|\le r$. For retained powers $q\le m$, hence $\int_{\rm retained} 2^q\,d\nu=O(Mm^3)$ by (A6). By (A7) their Taylor tail after degree $m$ is at most
\[
 O(Mm^3) r^{m+1}\left(\frac{m+2}{1-r}+\frac1{(1-r)^2}\right).
\]
For omitted powers, bound the Taylor **polynomial** of degrees $\lfloor m/4\rfloor<n\le m$ by (A6)–(A7), giving $O(Mm^5)r^{m/4}$. For $0\le n\le\lfloor m/4\rfloor$ use $q\ge m-1$ and $j=\lfloor m/3\rfloor$. Up to $j$, successive binomial coefficients of order $q$ grow by factors at least two, since $(q-i+1)/i\ge2$ for $1\le i\le j$. Thus (A7) is at most $2(n+1)2^{n-j}\binom qj$. By (A6) the sum over those degrees is $O(Mm^4\,2^{\lfloor m/4\rfloor-j})$. The full Taylor polynomial through degree $m$ is even by assumption. Comparing to this polynomial and using $r^{m/4}\le m^{-32}$ proves (A8).

It follows in particular that on this square
\[
   G^\flat(z,w)=\left(\frac{zw}{(1-z)(1-w)}\right)^s
             G^\flat(1-z,1-w)+O_s(Mm^{-27}).                     \tag{A9}
\]
For every fixed $0<v<1$, $G^\flat(v,v)=O_{s,v}(M)$. Indeed (A6)–(A7) bound its Taylor polynomial for $K^\flat$ by a convergent polynomially weighted geometric sum and the tail estimate still applies. This bound is uniform in the primary data.


## D. Which primary spins can produce the excess?

**Proved.** Write $F$ for one physical block, and take $0<z\le1/4,\ 1/2\le w<1$. The Casimir equation used in §3 of the notes, here for equal legs, reads
\[
\begin{split}
 w^2\partial_w((1-w)F_w)
 &=\tfrac12 C_{D,\ell} F-z^2(1-z)F_{zz}
    +\left(z^2+\frac{zw(1-z)}{w-z}\right)F_z-\frac{zw(1-w)}{w-z}F_w .
\end{split}
\]
The last term is nonpositive. On $z^a$ the terms with $z$ derivatives give multiplier
\[
 -(1-z)a^2+\left(1+\frac{w(1-z)}{w-z}\right)a\le-\tfrac34a^2+3a\le3 .
\]
Use (A3) and $C_{D,\ell}/2\le D^2$. If $w=1-h e^{-t}$ with $0<h\le1/2,\ t\ge0$, and $f(t)=F(z,w)$, then
\[
 0\le f'(t),\qquad
 f''(t)=(1-w)\partial_w((1-w)F_w)
         \ \le\ 4h(D+2)^2 e^{-t} f(t).
\]
The estimate applies also to the identity. For any $B\ge 2\sqrt h(D+2)$ the quantity $P=f+B^{-1} e^{t/2}f'$ satisfies $P'\le(1/2+B e^{-t/2})P$. Hence $f'(t)\le e^{2B}(B f(0)+f'(0))$. Integration gives
\[
 f(t)\le(1+t)e^{2B}((B+1)f(0)+f'(0)).                          \tag{A10}
\]
Two applications of this bound avoid any assumption on OPE convergence uniform across different data.

1. Put $Z=2^{-15}$. For $z\le2Z$ take $h=1/2,\ B=2(D+2)$. Both $f(0)$ and $f'(0)$ are bounded by the corresponding values at $z=1/2$ multiplied by $(2z)^{(D-\ell)/2}$, by (A3). Writing $u=D-\ell$, for $\ell\le J$ one has
\[
    (B+1)e^{2B}(2z)^{u/2}
      \le(2J+5)e^{4J+8}.
\]
Indeed $(2z)^{u/2}\le 2^{-6.5u}$ and $2u+2J+5\le(2J+5)\exp(2u/(2J+5))$. At the center the sums of the initial values and derivative values are bounded by $M$ and $2sM$ by (A4). Thus
\[
 G_{\le J}(2Z,w)\le (1+2s)M(2J+5)e^{4J+8}
               \left(1+\log\frac1{2(1-w)}\right).                \tag{A11}
\]

2. Take $h=1/(2(J+1)^2)$, $w'=1-h/2,\ w''=1-h/4$. At $(Z,w')$ the part of $G_{\le J}$ omitted by the cut is at most
\[
        e^{-h(m-2)/4}G_{\le J}(2Z,w'').
\]
Indeed both $Z/(2Z)$ and $w'/w''$ are at most $e^{-h/4}$ and the omitted powers have $a+b>m-2$. By (A11) this is $O_s(M)$ uniformly for $2\le J\le m^{1/4}$, since $h(m-2)$ grows at least as a positive constant times $\sqrt m$. The retained part is at most $G^\flat(Z,w')$. For sufficiently large $m$, $\delta<\min(Z/32,h/2)$ uniformly. Apply (A9) and bound $G^\flat(1-Z,h/2)$ by $G^\flat(1-Z,1-Z)=O_s(M)$. This gives
\[
                G_{\le J}(Z,w')=O_s(M(J+1)^{2s}).               \tag{A12}
\]

Now take $z=z_*=Z/32,\ B=2(D+2)/(J+1)$ in (A10), with the second $h$. We have $f'(0)=hF_w(z,1-h)\le4F(z,w')$. On a power $w^b$ the ratio is bounded by $2hb\,e^{-bh/2}\le4$, using $\log(w'/(1-h))\ge h/2$. Also $f(0)\le F(z,w')$. For $\ell\le J$ and $u=D-\ell$, $B\le3+2u/3$. Consequently
\[
 (B+5)e^{2B} F(z_*,w')
 \le (B+5)e^{2B}32^{-u/2} F(Z,w')
 \le 8 e^6 F(Z,w').
\]
For the last step use $8+2u/3\le8e^{u/12}$ and $\frac12\log32>4/3+1/12$. At $w=1-\delta$ we have $t=\log(h/\delta)$. Summing (A10) and using (A12) gives
\[
           G_{\le J}(z_*,1-\delta)=O_s(M(J+1)^{2s}\log m).        \tag{A13}
\]

Finally the crossed $G^\flat(1-z_*,\delta)$ contains the identity and at least
$\tfrac38 p(1-z_*)^{5/2}\delta^{1/2}$ in addition. This is one monomial of the primary term $ (4r)^3 P_2(\eta)$, since $P_2(\cosh x)=\frac38(e^{2x}+e^{-2x})+\frac14$ and $4\rho(q)$ starts with $q$. It passes the cut for $m\ge5$. Equation (A9) now gives
\[
 G(z_*,1-\delta)\ge G^\flat(z_*,1-\delta)
 \ge \left(\frac{z_*(1-\delta)}{(1-z_*)\delta}\right)^s
       +c_s p \delta^{1/2-s}-O_s(Mm^{-27}).
\]
The first term cancels the singular Wick term upon subtraction. The other two Wick terms sum to at most two, and $(G_0)_{\le J}$ is nonnegative. Subtracting (A13) proves (A1).

## E. Compactness when stress strength has a uniform lower bound

**Proved.** Fix $s\in(1/2,1)$ and the closed candidate visible spectrum
\[
 \{(2s,0)\}\ \cup\ \{(D,0):D\ge3\}\
    \cup\!\bigcup_{\ell=2,4,\ldots}\{(D,\ell):D\ge \ell+1\},
\]
apart from the identity. Atoms at $(2s,0)$ and at $(3,2)$ may be required to have fixed positive lower bounds on their squared couplings. Then existence of positive OPE data at arbitrarily high finite jet order, with those **same** lower bounds, is equivalent to existence of a full single-correlator crossing solution with a positive spectral measure and these bounds. The latter need not have discrete spectrum. There is no claim of extension to a local CFT.

Here is a proof of the nontrivial implication. In the sequence of data put primary mass equal to the squared block coupling times $(4r_*)^D$. Its sum is bounded by $M$, uniformly bounded in §B. Its first $D$ moment is bounded by $2sM/\sqrt2$ by the same diagonal first derivative calculation. Hence masses above $D=R$ are uniformly $O(1/R)$. Take a weakly convergent subsequence on each spin, allowing spectral measures. For detail, take simultaneous subsequential limits of the bounded nondecreasing cumulative masses on rational dimension thresholds for each of countably many spins. Extending the limits by taking the infimum over rational thresholds strictly above each point gives right-continuous nondecreasing functions. They specify the limit measures by differences on half-open intervals. At continuity points convergence follows by squeezing between rational thresholds. Approximation by step functions at such points gives convergence on continuous compactly supported test functions. Both the closed support and any required lower bounds on atoms persist, as seen by testing nonnegative continuous functions supported in small neighborhoods. Only finitely many spins meet a compact dimension range.

The monomial measure of (A3) computed from these primary limits is the local weak limit of the monomial measures. Indeed, on a compact set in $(a,b)$ only bounded primary dimensions and bounded levels, spins and additional Taylor degrees can enter, since $a+b\ge D+n$. A continuous compactly supported test on $(a,b)$ thus gives a continuous compactly supported test on the primary variables. Its coefficients use positive powers, the finite Legendre expansion and a finite recursion continuous on the allowed support by §3 of the notes, including the even conserved endpoints. Include the common identity throughout.

For each fixed integer $r$, (A5) at sufficiently large orders uniformly bounds the $r$th moment of $a+b$ since the binomial polynomial has positive leading coefficient. The bound passes to the limit using compact cutoffs. Using one extra moment for the tail shows convergence on every fixed polynomial of degree at most $r$. Thus **every** mixed odd derivative equation passes to the limit. The estimates (A6)–(A7), now at all orders, bound the sums of absolute Taylor coefficients of $K$ by a polynomial in the degree. This justifies their integration on $|x|,|y|<1$ by absolute convergence, and the equalities of the derivatives give crossing there. In particular (A3) converges for all real $0<z,w<1$. Positivity at aligned points gives convergence of the original radial expansion throughout its open domain because $\rho((0,1))=(0,1)$. The usual radial estimates and analytic continuation give full crossing. The converse follows by differentiation.

**Numerical diagnostics.** Run `python3 search/lightcone.py`. The rational checks cover generalized binomial bounds and high-energy ratios. The other checks include odd Wick moments, the signs and normalization of the Casimir equation through low radial orders, and the comparison inequalities in §D. See `output/lightcone.txt`. The mesh or finite series accuracy is not used in any proof.


## F. A uniform bound for the entire center value by order three

**Computer-assisted (certified).** At small external dimension there is no need for the auxiliary lower gap $D\ge2s$ to bound $M$. With only identical-scalar unitarity, the identity, the physical short representations and crossing through derivative order three, I obtain these strict bounds. They hold for $1/2\le s\le s_{\max}$, allowing any number of relevant scalars.

| $s_{\max}$ | Upper bound $B$ on $M$ | $(a,b,c)$ | $u$ |
|---:|---:|:---|---:|
|0.5405|7|$(19,35,-17)$|2|
|0.6|10|$(240,430,-197)$|20|
|0.65|18|$(190,330,-143)$|10|
|0.7|60|$(520,880,-360)$|9|

The proof is short enough to check separately using only the standard library, `python3 mass.py`. Compare the much tighter **numerical** bounds in [Paulos and Zheng, arXiv:2107.01215](https://arxiv.org/pdf/2107.01215), §5, Figs. 5–6 and the discussion of (5.1). The use here is to control sequences of candidate data without requiring convergence uniform in the order of the bootstrap. These uniform bounds also suffice for the compactness argument of §E with **any fixed** visible even scalar dimension $e>1/2$ in place of $2s$ (and the same closed higher spectrum) in the indicated windows. For $e$ approaching the scalar pole one would have to handle its residue separately in that argument.

**Proved reduction.** Take the three Taylor coefficients of (3) of the notes at $(m,k)=(1,0),(3,0),(1,1)$ with the listed respective integer weights. With $X=\sqrt2 E,\ H=X-2s,\ A=-s-X/4$ their combined response is
\[
 F(E,J)=aH+b\left(H^3/6+AH-2s/3+7X/24\right)
    +c\left((A+J/2)H-2s+7X/8-J/2\right).
\]
Use $J=j(j+1)$. The identity satisfies $F(0,0)>-(B-1)u$. For $E\ge3$, the response is decreasing in $J$ since $c<0$ and $H>1$. For $3\le E<9/2$ the state spins are even and at most two, so check $F(E,6)>u$ (we check it on the entire ray). For $E\ge9/2$ use $j\le E-1/2$, hence $J\le E^2-1/4$, and check $F(E,E^2-1/4)>u$. This last bound also covers descendants of scalars with $D<1$.

Group levels zero and two of every scalar. These and the preceding high-state checks exhaust the nonidentity contribution, since all other scalar levels start at energy at least $9/2$, and every spinning primary starts at three or higher. Exactly $D=1/2$ has vanishing three-point coupling here by the null Laplacian condition of the notes. For $D>1/2$, (2) gives
\[
 b_{2,0}=\frac{D}{3(2D-1)},\qquad b_{2,2}=\frac{4D}{3(D+1)}.
\]
Put $R=F-u$. For the grouped terms the polynomial tested on $D\ge1/2$ is
\[
 3(2D-1)(D+1)R(D,0)
 +(17-12\sqrt2)\left[D(D+1)R(D+2,0)+4D(2D-1)R(D+2,6)\right]>0.
\]
This is exactly positivity of the grouped excess over $u$ times the corresponding mass, after clearing denominators. The coefficient $17-12\sqrt2$ is $r_*^2$. In particular $0\ge F(0,0)+u(M-1)$ and the identity test proves the table.

**Computer-assisted (certified).** The four polynomial tests have degree at most three in $s$ and respectively $0,3,3,5$ in the variable on the lower-bounded ray. For a test of degree $n$ in energy use its values at the lower endpoint plus $0,\ldots,n$ and ordinary Lagrange interpolation in the offset. For $s$ use values at the four equally spaced points of the closed external interval, with grid coordinates $i=0,1,2,3$. Substitute grid coordinate $3t/(1+t)$ in the interpolant and clear $(1+t)^3$. Thus its $i$th Lagrange basis numerator is
\[
       \prod_{j\ne i}\frac{-j+(3-j)t}{i-j}.
\]
Check each coefficient of $t$ for positivity as a univariate polynomial in energy offset $z\ge0$, by coefficient positivity after bisection. For degree $n$ the two new polynomials are $(2+y)^n P(y/(2+y))$ and $P(1+2y)$, $y\ge0$. The external interval may also be bisected. Both children are always required. All sign tests use the exact ordered field $\mathbb Q(\sqrt2)$ by squaring with the signs accounted for. The positive leading corner checks also cover the right endpoint in $s$.

