# An explicit lower bound from the even spin-pair spectrum

**Proved, with two computer-assisted (certified) parts.** For the nearest-neighbour model considered here,
\[
                       \boxed{\eta>29/1000=0.029}.
\]
In particular the rigorous lower bound on $\beta_{\rm mag}$ from this part is
$\beta_{\rm mag}>1029/3314$, and $\nu>1000/1657$, by $Y\le 2-p/3$ and the logarithmic relations. The steps below supplement the proof of the limits. None of the existence arguments depend on the bootstrap.

## Inputs and comparison

1. [Additional archive check](../cert/four/README.md) and [normalized four-point limit](input.md). Only ordinary spin products, without any energy-field limit, need to be sampled. The two-scale covariance estimate (E1) identifies the order at fusion and yields a spectral lower cutoff.
2. [Graded Hilbert spaces](graded.md) and [recursion and crossing](blocks.md). These prove (B12) with a positive measure on families, with a spin-zero atom at $E$, allowing continuous spectrum. In particular the dimension called $\Delta_\epsilon$ at the bottom of this four-point expansion is $E=3-Y$. The [local cubic inequality](../thermal.md) gives $\lambda\ge E\ge 1+p/3$ for **every** family in (B12). This is the quantitative lattice input to the exclusion.
3. The [integer check](check_positive.py) described below excludes $1\le p\le1029/1000$. It needs no gaps between the first and second scalars or between spin-two dimensions, and no assumed stress tensor.

The closest specific antecedent found is Yitzchak Shmalo, [Theorem 1.1 and Proposition 4.1, (F1)–(F3)](https://github.com/yspennstate/ising3d-eta-bounds/blob/a7131c3488b983094ef9381d8121e63a23334d7a/main.tex), [Zenodo](https://doi.org/10.5281/zenodo.25604724). I inspected the source of the paper and its verifier. It obtains $\eta>1/400$ with a positive expansion and other conditional inputs including a symmetric-point bound, and $\eta>0.033$ with a further restriction to one scalar dimension below 3. I credit in particular the finite criterion of testing whole low families through a finite height and testing individual terms in the remaining tail. Here the positive expansion is derived, the lattice thermal restriction replaces the symmetric-point input, and the functionals, choice of domain, implementation and checks are new calculations. For comparison [Reehorst, Theorem 2, (8.3) and assumptions (a)–(d) of §2](https://arxiv.org/pdf/2610.20701) gives an exact conditional rectangle with a stress tensor, extra scalar and spin-two restrictions and a specified range for the spin-field dimension. The accepted earlier issue records [#4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312) and [#6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652) belong to Track 2. No island data or earlier exact functional is an input here.

## B10. What is checked

Each JSON file in [rows](rows) specifies a closed interval $a/10^6\le p\le b/10^6$, order $k$, height parameter $M$, scalar floor $g=\mathrm{gap}/(3\cdot10^6)$ and rational weights. Order the pairs $(m,n)$ by increasing odd $m+n\le k$, then by increasing $m$, retaining $m>n\ge0$. For each pair its weight is given by [numerator, denominator]. In each of the thirteen files there is one list of weights. The code can also handle interpolation between two endpoint lists. Put
\[
                       B(d,j)=\sum_{mn} w_{mn} B_{mn}(d,j).
\]
The code checks $1<g\le1+a/(3\cdot10^6)$, and with $T=2M+3$ it checks the following strict inequalities on the full closed interval in $p$.

* $B(0,0)>0$.
* For each even $l=0,2,\ldots,2M$, throughout $g\le\lambda\le T$ for $l=0$, or $l+1\le\lambda\le T$ otherwise,
\[
                 \sum_{t=0}^M\sum_{j\in I_t(l)}
              A_{t,j}(\lambda,l)r_*^{2t} B(\lambda+2t,j)>0 . \tag{B13}
\]
* $B(d,j)>0$ for all even $j\ge0$ and $d\ge\max(T,j+1)$.

These tests suffice. If $\lambda<T$ then either $l=0$ or $l+1\le\lambda<T$, so (B13) applies. For an omitted height $2t\ge 2M+2$, we have $\lambda+2t>T$ since $\lambda>1$. For a family starting at or above $T$ use the third test throughout. In all cases $j+1\le d=\lambda+2t$ by (B7) and the spin range. Each tested sum is multiplied by the positive factor $r_*^\lambda$ and each individual tail term has a nonnegative coefficient. Combining these signs with the identity term contradicts (B12). This rules out measures just as well as discrete spectra.

## B11. Exact polynomial implementation

[polys.py](polys.py) uses integers and fractions. It makes the following computations.

* The one-variable Taylor polynomials $L_k=4^k k! f_k(s)$ from (B12) are in $x=\sqrt2 s,p$. Their recursion is
\[
 L_{k+1}=-(2p+4k)L_k+
       2x\sum_{a=0}^k\binom{2a}a\,\frac{k!}{(k-a)!} L_{k-a}.
\]
All weights including the inverse factorial scales are put over a common positive denominator. To multiply $L_m(X+\sqrt2 b)L_n(X-\sqrt2 b)$, $X=\sqrt2 d$, take the mean over $b=j-2a$ with weights from (B12). Odd moments vanish. The generating function for the even moments is $P_j(\cosh t)$. With $J=j(j+1)$, the coefficients of $P_j(1+u)$ are
\[
          [u^h]P_j(1+u)=\frac{\prod_{v=0}^{h-1}(J-v(v+1))}{2^h(h!)^2},
\]
by substitution in Legendre's differential equation and $P_j(1)=1$. Thus the moment polynomial used in the code follows by substituting $\cosh t-1$ for $u$, extracting $t^{2a}$ and multiplying by $(2a)!\,2^a$ for $(\sqrt2 b)^{2a}$. A common factor $2^{\lfloor k/2\rfloor}(\lfloor k/2\rfloor!)^2$ clears these denominators. Up to positive scaling the polynomial $B$ has integer coefficients in $X,p,J$ and every monomial $X^i p^h J^v$ satisfies $i+2v\le k$.
* To form (B10), multiplication by $\cos\theta$ on $P_i$ has coefficients $i/(2i+1),(i+1)/(2i+1)$ at $i-1,i+1$. Generate $\cos(n\theta)P_i$ and $\sin(n\theta)\partial_\theta P_i$ by the second-order trigonometric recurrence, with $\sin\theta\,\partial_\theta P_i=i(\cos\theta\,P_i-P_{i-1})$ for $i>0$. At step $m$ of (B10) the denominators are positive linear polynomials in $\lambda$ as proved there. Maintain a single common denominator and integer numerators for all entries up to that step. Clear the rational scalar denominators in the recurrence, cancel each new linear divisor only upon exact division, multiply through by the remaining new factors and remove a common positive integer gcd. This gives the polynomials used in (B13).
* At fixed $j$ substitute $J$ and $X=\sqrt2(\lambda+2t)$ and multiply by $r_*^{2t}=(17-12\sqrt2)^t$ and the appropriate numerator. For the single terms below the even cutoff $L$ specified by the row ($4M+8$ by default), multiply by $d^{-k}$ and use $1/d\in[0,1/\max(T,j+1)]$. For all $j\ge L$, put $z=(j+1)/d,\ q=1/(j+1)$ and use the rectangle $0\le z\le1,\ 0\le q\le1/(L+1)$. Indeed $L+1\ge T$ and the monomial $d^{-k}X^i J^v$ becomes $(\sqrt2)^i z^{k-i} q^{k-i-2v}(1-q)^v$ with nonnegative powers. The test on this rectangle even includes continuously varying $j$ and the compactification endpoints.
* All resulting irrational coefficients are in $\mathbb Z[\sqrt2]$. Every variable in the tests above is nonnegative. For $U=2^{768}$ and $V=\lfloor\sqrt{2U^2}\rfloor$ the integer
\[
                  Uc+Ve+\min(e,0)\le U(c+e\sqrt2)
\]
is used on each coefficient. For (B13) this lower rounding can be done after multiplication by signed numerator coefficients and before expanding the factor $(\lambda+2t)^i$, which has nonnegative coefficients. No approximate positivity check occurs.

[check_positive.py](check_positive.py) uses tensor Bernstein controls. On $[(a/h),(a+b)/h]$ rescale affinely from $[0,1]$. In degree $n$, a power $x^j$ then has Bernstein control $i$ equal to
\[
  h^{-j}\sum_{s=0}^{\min(i,j)}
   \binom js a^{j-s} b^s \frac{\binom is}{\binom ns}.
\]
This follows by expanding the power and taking factorial moments of a binomial variable. The code multiplies the control array by the common positive $h^n\operatorname{lcm}_{s=0}^n\binom ns$ for this axis. It subdivides at a midpoint when necessary using adjacent sums with the corresponding power of two, the de Casteljau formula. For example the left controls in one dimension become $\sum_{v=0}^i\binom iv c_v\,2^{n-i}$, including a common $2^n$. The right ones follow by reversal. Each resulting closed box is accepted only if all controls are strictly positive, which suffices since the basis is nonnegative with sum one after normalization. The choice of splitting axis affects runtime only.

## Reproduction and attempts to falsify the result

**Computer-assisted (certified).** Run from the experiment directory with Python 3.10 or later, no third-party libraries needed.

~~~sh
python3 -B submission/bootstrap/check_positive.py
python3 -B submission/bootstrap/audit.py
~~~

The [check output](check_positive.txt) gives the exact cover in thirteen intervals, with orders 11, 15, 17, 19, 23, 25, 27, 29, 33, 35, 37, 41 and 43. The required last line is **Covered 1 <= p <= 1029/1000**. The script also has a preliminary lower threshold from an earlier run. To enforce the exact final cover and compare the whole output, run `python3 -B submission/reproduce.py --exact`. [audit.py](audit.py), [output](audit.txt), checks additional identities independently. In particular it recomputes the weighted derivatives by the literal finite angular sums at integer $X,p$ and $J=j(j+1)$ nodes with $X+p+2j\le k$. These are unisolvent for the degree restriction $i+h+2v\le k$ on $X^i p^h J^v$ in these constant-weight rows. Indeed take products of monic Newton factors in each variable using these three lists of distinct nodes. They form a triangular basis for the indicated monomials, and evaluation in increasing weighted order is triangular with nonzero diagonal. It also checks every used recursion as a polynomial identity, independently expanding the trigonometric polynomials and Legendre basis, and checks denominator signs by shifting the origin. The tensor conversion and subdivision are tested on a small rational example.

**Numerical and failed attempts.** [solve.py](solve.py) is an untrusted candidate generator using SciPy and NumPy. [Search instructions and exploration files](explore/README.md) contain the initial LPs, the numerical search output and failed candidates. Ignoring the relations between descendants gave no useful separation. A later coarse grid with blocks looked promising but the exact checks of three candidate rows failed at untested large spins. Increasing the sampling there gave checks on the entire rectangle. At orders 35 and above I had to address cancellation in the solver. One failure at spin 16 is discussed in the [reproduction guide](explore/README.md), with an explicit off-grid diagnostic. The [search replay](regenerate.txt) regenerated the original functionals, which are also supplied directly. Solver variation in finding rational witnesses is immaterial to checking them.
