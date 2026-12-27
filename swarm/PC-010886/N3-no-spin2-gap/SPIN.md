# A stress term forces low twist at each large even spin

**Proved.** I first give a result on **individual** spins for full crossing. Section 8 proves a version, (S16), from finitely many crossing jets. It forces primary weights at every sufficiently large even spin up to a positive constant times the derivative order. In particular even in that range the positive finite-test constructions with all other twists at least $2s$ cannot keep a fixed stress weight as the order grows.

## 1. Results

Assume the positive three-dimensional identical-scalar data of [LIMIT.md](LIMIT.md) §A, with unit identity, $1/2<s<1$, normal radial convergence, and crossing for $0<z,w<1$. The data use unitary conformal blocks, including the appropriate short representations. Positive primary measures are allowed. No locality beyond these hypotheses and no assumption on a second sheet will be needed. Use
\[
 d=(D-\ell)/2,\quad h=d+\ell,\quad
 C_j=4^{-j}\binom{2j}{j},\qquad B_q=\Gamma(2q)/\Gamma(q)^2 .
\]
For positive even $L$, let $\tau_L$ be the infimum of twists in the support of the spin-$L$ primary measure, $+\infty$ for empty support. As in the other supplements $\kappa^2$ denotes the squared coupling in the Legendre normalization of (1), or the corresponding measure.

**Proved.** For every such solution,
\[
 \liminf_{\substack{L\to\infty\\ L\ {\rm even}}} L(2s-\tau_L)
 \ \ge\
 \frac{2\Gamma(s)^2}{\Gamma(s-\tfrac12)^2}
 \sum_{d=1/2}\kappa^2 C_\ell B_h .                              \tag{S1}
\]
The sum is over all atoms on this line and can be infinite. If there is a scalar of twist less than one with nonzero coupling (more generally, positive measure below one), the left side is infinite. The stress contribution alone to the right side is
\[
     \frac{32}{\pi}\kappa_T^2\frac{\Gamma(s)^2}{\Gamma(s-\tfrac12)^2}.
\]
Thus a solution with any positive stress weight has primaries with twist **strictly below $2s$ at every sufficiently large even spin**. This is an obstruction to the positive finite constructions with twists at least $2s$ of [NOTES.md](NOTES.md) §8 surviving at fixed stress strength. No hypothesis excluding other spin-two primaries, other conserved currents or an accumulation near conservation enters (S1). It is a necessary condition, leaving open full single-correlator feasibility when all other spins are unrestricted.

**Proved.** There is a local normalization statement as well. For some $\xi>0$ one has
\[
 \sum_{\ell=L,\ |d-s|\le L^{-\xi}}\kappa^2 C_L B_h
       \ \sim\ \frac{4L^{2s-1}}{\Gamma(s)^2} .                  \tag{S2}
\]
Here and below $L$ tends to infinity through the even integers. Equation (S2) needs no stress term at all.

**Proved with additional hypotheses for (S3) only.** Suppose all nonidentity twists are at least one and there exists $\gamma>0$ such that $d\ge1/2+\gamma$ at all sufficiently high spins. No such separation is required at any bounded spin. Take $\xi>0$ sufficiently small. With the same weights and on the same window as (S2),
\[
 \lim_{L\to\infty} L
 \frac{\sum\kappa^2 C_L B_h\,(2s-2d)}
      {\sum\kappa^2 C_L B_h}
 =
 \frac{2\Gamma(s)^2}{\Gamma(s-\tfrac12)^2}
 \sum_{d=1/2}\kappa^2 C_\ell B_h.                               \tag{S3}
\]
This concerns a signed mean and does not presume that a trajectory is isolated. Together with (S1) it separates two issues. One can force a deficit without a gap. A stronger localization of the moment near $2s$ follows if there is a uniform separation from conservation at high spin.

**Computer-assisted (certified) application of the proof.** Even in the absence of a stress hypothesis the gap-free mixed enclosure forces $2s-\tau_L\ge c L^{-1.00005}$ at all sufficiently large even $L$, with $c>0$. Here the only computer inputs are the dimension bounds and the positive spin-two weight in $[3,3.00005)$ from §13 of the notes. The argument for full crossing is in §6. For the extension to finite jets, see §8.

**Comparison of statements.** See [Pal, Qiao and Rychkov, Theorem 2.1](https://arxiv.org/pdf/2212.04893) on accumulation, [van Rees, Theorem 3.3 and Theorem B.2, (37)](https://arxiv.org/pdf/2412.06907) on the leading distribution with an upper cutoff, [Komargodski and Zhiboedov, (1.7)–(1.8), (3.11)–(3.14)](https://arxiv.org/pdf/1212.4103) on the attractive correction, and [Kundu, (3.17), (3.21)](https://arxiv.org/pdf/2002.12390) on Nachtmann inequalities. The particular quantities estimated here are a lower bound on a deficit and sums at a specified even spin with a shrinking twist window. The argument uses planar restriction, an Abel integral, coefficient extraction and signs. I do not invoke a Lorentzian inversion formula or a Tauberian theorem.

## 2. A positive transform with an integer Fourier frequency

**Proved.** Write
\[
 K_q(y)=y^q\,{}_2F_1(q,q;2q;y),\qquad
 Z(r)=\frac{4r}{(1+r)^2},\qquad W(v)=Z(e^{-v})=\operatorname{sech}^2(v/2).
\]
Two facts about a single unitary family will be useful. Its restriction to a plane has a positive expansion into products $K_\alpha(z)K_\beta(w)$ with $\alpha,\beta\in d+\mathbb Z_{\ge0}$, $\beta-\alpha$ even. Among terms with $\alpha=d$ there is only $\beta=h$, with total coefficient $C_\ell$. Include $\kappa^2$ as an additional multiplier on the whole family. The vacuum contributes the constant one.

Here are details of the restriction, including why positivity still holds at shortening. Compare [Hogervorst, (2.9)–(2.10), (2.23)–(2.25)](https://arxiv.org/pdf/1604.08913). On the Hilbert space of descendants, after quotient by nulls, restrict the generators to the plane. They give two commuting lowest-weight algebras with weights $(E\pm j_3)/2$ at energy $E$ and angular momentum component $j_3$. In complex plane coordinates the translations are the two raising generators $L_{-1},\bar L_{-1}$, adjoint to $L_1,\bar L_1$, with $[L_1,L_{-1}]=2L_0$ and $[L_0,L_{-1}]=L_{-1}$ and the same for the barred generators. This follows by taking the complex linear combinations of translations and special conformal generators along the plane. At each level the orthogonal complement of the ranges of the two translations from the previous level is killed by both adjoints. Induction gives an orthogonal decomposition into their lowest-weight modules. Indeed descendants of a new lowest-weight state are orthogonal to earlier modules by adjointness. The weights in either factor are positive since $E=D+n$, $|j_3|\le\ell+n$.

For equal external dimensions, the overlap in one factor at level $i$ of a module of weight $q$ is $(q)_i$ times the lowest overlap, with the corresponding power of the coordinate removed. This follows by applying $z^2\partial_z+s z$ at the moving field to the lowest three-point dependence $z^{q-s}$ and iterating, the field at zero giving zero. The norm multiplier is $i!(2q)_i$ by the commutator. Pair with the reflected identical product to get the stated $K$ series with the squared lowest overlap. Only integral plane spin $\alpha-\beta$ even can couple, by exchange of the identical scalars (the three-point angular factor picks up $(-1)^{\alpha-\beta}$). In the original even-$\ell$ family, only components with $j_3\equiv n\bmod 2$ occur in this planar product at level $n$. For example the ordinary radial OPE on the plane is obtained from the in-plane primary components proportional to the Fourier modes of $P_\ell(\cos\theta)$ and descendants. Equivalently this selection follows directly by expanding the positive radial series of the family. At radial level $2j$ it has even angular momenta only, hence each of the exponents of $\rho(z),\rho(w)$ lies in $d+\mathbb Z_{\ge0}$. Since $K_q(Z(r))$ starts with $(4r)^q$ and has positive coefficients after this power, no other exponents can occur among coupled modules. This comparison can be made term by term at each energy. Finally the coefficient of $z^d$ in the original block is $C_\ell K_h(w)$ by (T3) of [TWIST.md](TWIST.md). Comparison of the lowest power and then positivity preclude any other terms with $\alpha=d$.

The elementary identities used here are
\[
 \begin{split}
 K_q(Z(r))&=(4r)^q\sum_{n\ge0}
       A_n(q) r^{2n},\qquad
 A_n(q)=\frac{(1/2)_n(q)_n}{n!(q+1/2)_n},\\
 K_q(W(t))&=\sqrt2 B_q \int_t^\infty
       \frac{e^{-(q-1/2)v}}{\sqrt{\cosh v-\cosh t}}\,dv
                          \qquad(t>0).                         \tag{S4}
 \end{split}
\]
For the first, substitute $Z(r)$ in the equation $y^2((1-y)K''-K')=q(q-1)K$ and solve at zero after removing $(4r)^q$. The successive even coefficient ratio is $(n+1/2)(n+q)/((n+1)(n+q+1/2))$ and odd coefficients vanish. In the integral let $u=e^{t-v}$. It becomes $2 B_q e^{-qt}\int_0^1 u^{q-1}/\sqrt{(1-u)(1-e^{-2t}u)}\,du$. Expand the last factor and use the beta integral. The leading constant is $4^q$, using the duplication identity obtained by substituting $u=(1+x)/2$ in the beta integral for $\mathrm B(q,q)$. Similarly the $B_h$ in TWIST is the same as here, by the gamma expression for $n c_n$ and the gamma ratio limit. The latter also follows from the beta integral by scaling at its upper endpoint.

For functions of $v$ define
\[
 {\cal I}[g] (t)=-\frac{\sinh t}{\pi\sqrt2}
      \int_0^\infty
       \frac{g'(t+u)}{\sqrt{\cosh(t+u)-\cosh t}}\,du .             \tag{S5}
\]
It takes $K_q(W(v))$ to $B_q e^{-(q-1/2)t}$ and kills the constant. To verify inversion use $y=\cosh t-1$ and $Y=\cosh v-1$. The integral in (S4) is a right Abel integral with density $e^{-(q-1/2)v}/\sinh v$. Its derivative with respect to $y$ is the same Abel integral of the derivative of the density, by translation of the variable. Another right Abel integral gives $\pi$ times the integral of that derivative by $\int_y^Y ((Y-u)(u-y))^{-1/2}du=\pi$. The density vanishes at infinity and its derivative is absolutely integrable away from zero for every $q>0$. This proves (S5) on the real axis. We also need, for $p>0$,
\[
 {\cal I}[(\sinh(v/2))^{-2p}] (t)
       =2B_p(2\sinh(t/2))^{-2p}\cosh(t/2).                       \tag{S6}
\]
This follows by the same change of variables applied to $2^pY^{-p}$ and a beta integral. All inverse transforms in this proof act at **fixed** $z$.

For $0<x<1$, use the following function in the vertical strip $0<\Re t<\log(1/x)$,
\[
 J(x,t)= (4x)^{-s} e^{-t/2}
   {\cal I}\big[G(z,W(v))\big] (t)\big|_{z=Z(x e^t)} .
\]
First take real $t$. Insert the positive planar products into (S5). The negative derivatives in the integral are nonnegative for real $z$, and termwise differentiation away from the boundary follows from absolute convergence at slightly larger radial arguments. The integral is finite, including at infinity by the positive power gap in the $w$ variable. From (S4)–(S5), a planar product of weight $p_{\alpha\beta}$ contributes
\[
    p_{\alpha\beta}4^{\alpha-s} B_\beta
       \sum_{j\ge0} A_j(\alpha)\, x^{\alpha+2j-s}
                 e^{-(\beta-\alpha-2j)t}.                       \tag{S7}
\]
This positive expansion gives normal convergence in the open strip by comparison with the two ends of each compact real subinterval. It also allows logarithmic $x$ derivatives there by increasing $x$ a little. The function has period $\pi i$. Write $J_L(x)$ for the coefficient of $e^{-Lt}$, obtained by integrating $J(x,t)e^{Lt}\,dt/(\pi i)$ up a vertical segment of length $\pi$.

The exponents $\lambda=\alpha+2j-s$ in $J_L$ are real and $\ge1/4-s$. In particular, **all terms with $\lambda<1+1/4-s$** for $L>0$ come from $j=0,\alpha=d,\beta=h,\ell=L$. They have the exact form
\[
          \kappa^2 C_L B_h (4x)^{d-s}.                          \tag{S8}
\]
It is important to remove the $w$ descendants by (S5) before taking the Fourier coefficient. Otherwise other primary spins can contribute at the same low power.


## 3. Estimating a coefficient by crossing

**Proved.** Choose a fixed $1/2<u_0<s$. For real $x$ small set
\[
 y=Z(x),\qquad g(x)=(1-x)^{-2s},\qquad f_h(y)=K_h(1-y).
\]
Here is the main estimate, with the prime excluding the identity,
\[
 \begin{split}
 J_L(x)= {}& J^{\rm id}_L(x)
  +4g(x)\sum_{d<u_0}'\kappa^2 C_\ell
       \frac{L^{2(s-d)-1}}{\Gamma(s-d)^2} f_h(y)\\
  &+O\!\left(x^{-s}\big[L^{2(s-u_0)-1}+L^{2(s-1/4)-2}\big]\right),\\
 J^{\rm id}_L(x)={}&
       \frac{4 L^{2s-1}}{\Gamma(s)^2}g(x)+O(L^{2s-2}).
                                                               \tag{S9}
 \end{split}
\]
The estimates hold after applying any fixed number of Euler derivatives $D_x=x\partial_x$ to the functions on each side. More particularly, $J^{\rm id}_L$ is given by a contour integral analytic on an $L$-independent disk about $x=0$, bounded there by $O(L^{2s-1})$. It is the contribution of the *crossed* identity to that integral. The integral is taken on a deformed contour, and the individual crossed terms need not be periodic.

Here are details justifying continuation, deformation, and the error terms. In (S5) use $v=t+u$, $u\ge0$. To estimate the integrand for small or moderate $v$ write
\[
 G(z,W(v))=
   \left(\frac z{1-z}\right)^s
     (\sinh(v/2))^{-2s}
       G(1-z,\tanh^2(v/2)).                                    \tag{S10}
\]
All branches are continued from positive real arguments. We work in a strip $|\Im t|\le\pi/2+\epsilon$, $-\epsilon\le\Re t\le\epsilon$ with $\epsilon>0$ small, slit to avoid $t\le0$ real, staying in $|\arg t|\le 3\pi/4$ near zero. In fact the contour below may be taken in this sector throughout. Use $z=Z(x e^t)$ and allow a fixed small relative complex neighborhood of positive $x$. In the crossed channel
\[
 \rho(1-z)=\left(\frac{1-\sqrt{x e^t}}{1+\sqrt{x e^t}}\right)^2,\qquad
 \rho(\tanh^2(v/2))=\tanh^2(v/4).
\]
The first has modulus $\le1-c\sqrt x$ (use the positive center for estimates) and the second has modulus less than one, uniformly away from one on bounded $u$. At the crossing of the imaginary $v$ axis, take the logarithm in the small radial argument by continuation, so its power has modulus given by the corresponding real power of its modulus. In particular this continuation does not demand convergence of a series at radial modulus one. The square root in (S5) is determined by
\[
 \cosh(t+u)-\cosh t=2\sinh(t+u/2)\sinh(u/2).
\]
There is no zero for $u>0$ in the indicated sector and strip. For large fixed $u$ and beyond use the direct series, with radial variables $x e^t,e^{-v}$. The representations agree in the overlap by continuation from real arguments, since there $\Re v$ is positive throughout. This constructs analytic continuation of the integrand, initially from (S10) on real configurations. The factor $e^{-t/2}$ is outside the integral.

To give explicit majorizations, on the indicated bounded sets (S10) with its prefactor removed is at most $O(x^{-s})$ in absolute value. Indeed by positivity we can take the absolute values of the radial arguments and increase them to correspond to $(1-c'x,w_0)$ for some fixed $w_0<1$ and small $c'>0$. On this real pair the bound follows by crossing at $(c'x,1-w_0)$ and boundedness there. If only terms with second exponent at least $u_0$ are kept in the second small variable, their sum for small $v$ is $O(x^{-s}|v|^{2u_0})$. This follows by the same comparison using the positive monomial expansion in the second variable near zero (or from the positive $K$ series). Terms at lower exponent are exactly the primaries with $d<u_0$ in their leading collinear powers. This uses $u_0<1$ and (T3). They sum to
\[
       \sum_{d<u_0}'\kappa^2 C_\ell f_h(z)(\tanh^2(v/2))^d
\]
in addition to the unit. In particular $\sum_{d<u_0}'\kappa^2 C_\ell |f_h(z)|=O(x^{-s})$, by radial comparison at a fixed positive second coordinate. The estimates extend to any fixed Euler derivatives in $x$ by Cauchy's inequalities in its small relative disk. For the derivative in $v$ in (S5) use a small relative disk in $v$ for small $v$, costing $O(1/|v|)$. This derivative is taken before substituting $z$. On compact bounded $v$ away from zero, fixed small disks suffice. For large $u$ the direct series after differentiation is $O(e^{-u/4})$ by the same positive comparison and the absence of any nonconstant term at second exponent zero. These bounds give absolute convergence locally uniformly on the continuation domain.

We spell out the effect of the kernel near zero. If the normalized input, including the factor $(4x)^{-s}$ but before taking its $v$ derivative, is $O(A |v|^{-2p})$ with the derivative estimate just described, then for small $u$
\[
 \frac{|\sinh t|}{|\cosh(t+u)-\cosh t|^{1/2}}\le
         C\frac{|t|}{\sqrt{u(|t|+u)}},\qquad |t+u|\ge c(|t|+u).
\]
Consequently this part is $O(A |t|^{-2p})$ for $p>0$, by scaling $u$ by $|t|$. The same estimate applies to an extra factor $|v|$ in the input with an extra factor $|t|$ in the result, uniformly for $p$ in a compact subinterval of $(0,\infty)$. The remaining $u$ contribute $O(A |t|)$ when the differentiated input is integrably bounded against the kernel away from zero.

For the crossed identity, (S6) gives the normalized transform exactly as
\[
        2B_s e^{(s-1/2)t}(1-x e^t)^{-2s}
                         (2\sinh(t/2))^{-2s}\cosh(t/2).
\]
For $d<u_0$ the power after including the prefactor in (S10) is
$(\sinh(v/2))^{-2p}(\cosh(v/2))^{-2d}$ with $p=s-d$. Replace the second factor by one, and the analytic prefactor including $f_h(z)$ at $t$ by its value at $t=0$. The first change costs two powers of $v$ at small $v$ and the second one power of $t$ by the uniform Cauchy bounds on the absolute sum. Using (S6), the resulting leading expression in $J$ is
\[
      \sum_{d<u_0}'2 B_{s-d}\,\kappa^2 C_\ell
                         g(x) f_h(y)\ t^{-2(s-d)} .
\]
By the kernel estimate, the total error from these replacements, from expanding the hyperbolic factors near zero in (S6), and from the higher powers is
\[
    O\!\left(x^{-s}\big[|t|^{1-2(s-1/4)}
                       +|t|^{-2(s-u_0)}\big]\right).
\]
The large-$u$ parts of the subtractions are harmless since the model powers decay for $p\ge s-u_0>0$. Away from $t=0$ on the contour all the normalized terms are $O(x^{-s})$.

For the Fourier integral start with a vertical line of small positive real part, from imaginary part $-\pi/2$ to $\pi/2$. Move left to real part $-\epsilon$ except for rays $\arg t=\pm3\pi/4$ from that vertical line to radius $1/L$ and the arc between them through $1/L$. The short horizontal segments cancel. Indeed the full $J$ is periodic on the original side and hence across the continuation neighborhoods at the two edges, and $L$ is even. An error bounded by $A |t|^{-b}$ near zero and by $O(A)$ away gives $O(A L^{b-1})$ on this deformed contour, by the arc length and the exponential decay $e^{-L|t|/\sqrt2}$ on the rays. This holds also for negative real $b$. The stated analytic bound for $J_L^{\rm id}$ now follows from its explicit transform on that contour, even for complex $x$ in a fixed disk about zero.

For a leading power $t^{-2p}$ use the periodic model $2^{2p}(1-e^{-2t})^{-2p}$ on the same contour. The difference is $O(|t|^{1-2p})$, and the model coefficient is exactly $2^{2p}(2p)_{L/2}/(L/2)!$, or $2L^{2p-1}(1+O(1/L))/\Gamma(2p)$. To see the uniform gamma ratio estimate on a compact range of positive $2p$ one may use $\int_0^1 y^{2p-1}(1-y)^n\,dy$ with $n=L/2$. Scaling $y$ by $1/n$ and bounding the difference from the exponential by $O((ny)^2e^{-ny}/n)$ on $y\le1/2$ gives the beta integral as $n^{-2p}(\Gamma(2p)+O(1/n))$. This proves (S9), including the factor two from the even frequency spacing.


## 4. The normalization and the two filters

**Proved.** Put $p=s-1/2$ and initially choose
\[
       u_0=1/2+p/2,\qquad b=p/2,\qquad x=L^{-b}.
\]
Let $k$ be an integer with $b(k+1)>2$. We use
\[
       P(X)=X\prod_{i=1}^k(1-X/i)^2,\qquad Q(X)=X P(X).
\]
On the direct side these are applied as $P(D_x)$ and $Q(D_x)$ to (S7). Thus $P$ is nonnegative on nonnegative exponents, $Q$ is everywhere nonnegative, and both kill the constant and the first $k$ positive integers. In particular either filter reduces the **entire** crossed identity coefficient in (S9) to $O(x^{k+1}L^{2s-1})$, using its fixed disk of analyticity. Keeping only the leading asymptotic of the identity would not by itself suffice for this step.

Independently, (S9) and the absolute sum bound of §3 give
\[
 \begin{split}
 J_L(x)&=\frac{4L^{2s-1}}{\Gamma(s)^2}(1+O(L^{-b})),\\
  0\le D_x^2J_L(x)&=O(L^{2s-1-b}).
 \end{split}                                                     \tag{S11}
\]
Indeed on the scale $L^{2s-1}$ the identity errors are $O(x+1/L)$ and the nonidentity contributions are $O(x^{-s}L^{-1/2})$, using $d\ge1/4$. Here $b(s+1)<1/2$. Choose any $0<\xi<b/2$. In (S7) discard $|\lambda|> L^{-\xi}$ at cost $O(L^{2\xi}D_x^2J_L)$. What is left is exactly (S8) in the stated window for large $L$. Replacing $(4x)^{d-s}$ by one there costs a relative $O(L^{-\xi}\log L)$. This proves (S2).

In what follows, divide (S9) after filtering by $4 L^{2s-2}$, the size expected for the stress correction. Both big-$O$ terms from the first line of (S9) after division, and the filtered identity, are $O(L^{-p/2})$. In fact the exponents of the two errors after division are $-p+bs$ and $-1/2+bs$. We are left with the filtered collinear sum with weights
\[
       W_L(D,\ell)=\frac{\kappa^2 C_\ell L^{1-2d}}{\Gamma(s-d)^2},
                 \qquad d<u_0 .                               \tag{S12}
\]
These weights are nonnegative. For $h$ large they are bounded by a fixed multiple of $\kappa^2 C_\ell$ since $d\ge1/2$ at nonzero spin.

## 5. The sign in the presence of arbitrarily high crossed spins

**Proved.** Write $D_y=y\partial_y$, so $D_x=(1-x)D_y/(1+x)$. For bounded $h\ge1/4$ we have
\[
 \begin{split}
 P(D_x)[g(x)f_h(y)]&=B_h(-1+O(y(1+|\log y|))),\\
 Q(D_x)[g(x)f_h(y)]&=B_h\,O(y(1+|\log y|)).
 \end{split}                                                     \tag{S13}
\]
For $1/4\le h\le y^{-3/8}$ the corresponding errors inside the parentheses are $O(y^{1/4}(1+|\log y|))$. Indeed (T4) before cutting the sum, with prefactor $(1-y)^h$, gives
$f_h(y)/B_h=\log(1/y)+A_h+O((h+1)^2 y(1+|\log y|))$.
The same error holds in a small relative disk about $y$, by the bound $\left|1-(1-y')^n\right|\le C\min(1,n y)$ there and the coefficient comparison in TWIST §3. The prefactor costs $O((h+1)y(1+|\log y|))$ since the normalized series has absolute sum bounded by a constant plus $|\log y|$. This also bounds $|A_h|$ by $O(1+|\log y|)$ in this range. Apply Cauchy's inequalities and $\log(1/y)=-\log(4x)+2\log(1+x)$. The coefficient of $X$ in $P$ is one, giving the minus sign. In particular all these crossed spins have negative $P$ response for large $L$.

We need an upper bound for the **sum** of positive $P$ responses at still larger $h$. A bound on the absolute values of the unfiltered terms in this region would lose a power of $x$. Use instead the collinear equation
\[
       D_y^2 f_h(y) = a y (1-y)^{-2} f_h(y),\qquad a=h(h-1).
\]
For $h\ge 1$ this gives
\[
       Q(D_y) f_h(y)
        =\frac{(a y)^{k+1}}{(k!)^2} f_h(y)+O_k(y f_h(c y)),        \tag{S14}
\]
where $0<c<1$ may depend on $k$, for all sufficiently small $y$. Here the leading expression is **nonnegative**. To prove the bound, note that any fixed Euler derivatives of $f_h$ times any fixed nonnegative power of $h\sqrt y$ are $O(f_h(c y))$. This follows by Cauchy's inequalities on $|y'-y|\le y/4$ and the positive radial series (S4). In that disk $|\rho(1-y')|\le e^{-c_1\sqrt y}$ for a fixed $c_1>0$. Choose $c$ sufficiently small that $\rho(1-cy)\ge e^{-c_1\sqrt y/2}$, extracting $e^{-c_1 h\sqrt y/2}$ from the series comparison to absorb the powers. Now let $S_k=\prod_{i=0}^k(D_y-i)^2$. In $S_k f_h$ replace $D_y^2 f_h$ by $ay f_h$ with error $O(y f_h(cy))$ even after the remaining derivatives, since $(1-y)^{-2}-1=O(y)$ with all fixed Euler derivatives. The leading term is $ay S_{k-1} f_h$. Repeating, or inducting from $k=0$, gives (S14). Factors of $ay$ in accumulated errors are absorbed by decreasing $c$ as above.

For the high part $h>y^{-3/8}$ integrate (S14) in $dY/Y$ from $y$ to $y_0=\sqrt y$. Since $Q(D_Y)=D_Y P(D_Y)$,
\[
 P(D_y) f_h(y)\le
       |P(D_Y) f_h(y_0)|+C\int_y^{y_0} f_h(c Y)\,dY.
\]
The endpoint term here means the value of the Euler polynomial at $Y=y_0$. The same radial estimate gives an extra factor $e^{-c_2 h\sqrt{y_0}}$ there after decreasing $c$ again. Its sum with (S12) is smaller than every fixed power of $y$ since $h\sqrt{y_0}>y^{-1/8}$ and $\sum'_{d<u_0}\kappa^2 C_\ell f_h(cY)=O(Y^{-s})$ by §3. The weighted integral is $O(y^{(1-s)/2})$ since $s<1$. Finally
\[
 P(D_x)[g(x) f_h(y)]-P(D_y) f_h(y)=O(y f_h(c y))
\]
by the chain rule, including the derivatives of $g$ and $(1-x)/(1+x)$, and the preceding derivative estimates. Its weighted cost on this high part is $O(y^{1-s})$. Thus the sum of the **positive parts** at $h>y^{-3/8}$ is $O(y^{(1-s)/2})$. This step is why the result does not need a twist gap above conservation.

## 6. Deficit at every large even spin

**Proved.** By §§4–5, for any fixed bounded range of $h$ including the stress contribution,
\[
 \frac{P(D_x)J_L}{4L^{2s-2}}
 \ \le\ -(1-o(1)) \sum_{\substack{d<u_0\\ h\ {\rm in\ range}}}'
                W_L(D,\ell) B_h
       +O(L^{-p(1-s)/4}).                                       \tag{S15}
\]
Higher weights in the negative part can simply be omitted. In particular each bounded portion of the twist-one line gives the stated constant of (S1) after division by (S11). A fixed contribution from strictly below twist one makes the sum on the right diverge. All these operations are valid also for positive measures, using local finiteness from the OPE. The value $C_2B_{5/2}=16/\pi$ was checked in AVERAGE §D.

For clarity, the direct comparison is as follows. If at this spin all $d\ge s-\eta$ with $\eta>0$ small, then all direct exponents in (S7) are at least $-\eta$ by (S8), and
\[
             P(D_x)J_L\ \ge\ -\eta(1+O_k(\eta)) J_L .
\]
Use this with $\eta=A/L$ on any subsequence violating (S1), choosing $2A$ between the deficient subsequential bound and the claimed right side, and using a sufficiently large bounded range in (S15). This is impossible. If the right side is zero the same lower-limit claim follows from (S2) **with a refinement**. In that case (S15) still gives $P(D_x)J_L/(4L^{2s-2})\le o(1)$. Were $\tau_L\ge 2s+2A/L$ along a subsequence for any $A>0$, (S2) and (S8) would give a lower bound $(1-o(1))A J_L/L$ from the shrinking window alone, with all other terms nonnegative. This is again impossible.

**Computer-assisted (certified) application.** In the mixed rectangle $p>0.018$ and $s<0.52$. We have $u_0>0.509$ and $p(1-s)/4>0.002$. Use the contribution at $\ell=2,\ 1/2\le d<0.500025$, with $\sum\kappa^2>0.025$ by §13 (the exponential weight is at most one). On this range $B_h$ and $1/\Gamma(s-d)^2$ have fixed strictly positive lower bounds. Thus (S15) is at most $-c_0 L^{-0.00005}$ for some $c_0>0$ and large $L$. The direct comparison proves the version in §1 with exponent $1.00005$. This uses no lower bound on the mass at the single dimension three.

## 7. The signed mean if high spins stay away from conservation

**Proved.** Under the extra hypotheses of (S3), decrease $\gamma$ so $0<\gamma<p$. Take $u_0=1/2+\gamma/2$, $b=\gamma/2$, $b(k+1)>2$, $x=L^{-b}$. All terms of (S12) now have bounded $h$. Estimates (S11) still hold, and the two divided errors of (S9) are $O(L^{-\gamma/2})$. By (S13) and dominated convergence on the bounded range (where $L^{1-2d}\le1$),
\[
 \begin{aligned}
 \frac{P(D_x)J_L}{4L^{2s-2}}&\ \longrightarrow\
    -\sum_{d=1/2}\frac{\kappa^2 C_\ell B_h}{\Gamma(s-1/2)^2},\\
 \frac{Q(D_x)J_L}{4L^{2s-2}}&=O(L^{-b}(1+\log L)).
 \end{aligned}
\]
For $0<\xi<b/2$, the absolute $P$ sum from $|\lambda|>L^{-\xi}$ is at most $L^\xi$ times the $Q$ sum, hence $o(L^{2s-2})$. On the remaining window, $P(\lambda)=\lambda+O(\lambda^2)$, $Q(\lambda)\ge \lambda^2/2$ for large $L$, and $(4x)^\lambda=1+O(|\lambda|\log L)$. Thus replacing $(4x)^\lambda P(\lambda)$ by $\lambda$ costs at most $O((1+\log L)Q(D_x)J_L)=o(L^{2s-2})$ in the sum. Use (S8), (S2) and multiply the deficit by two to obtain (S3).

**Numerical checks.** The script `search/abel.py` compares both directions of the Abel transform with hypergeometric blocks at real and complex arguments and tests (S6), the Euler equation, the filters and (S14). It also checks the leading tower of the Wick solution with exact rational arithmetic at $L=0,2,\ldots,48$. Indeed taking the leading $x$ coefficient in the transform of $1+(zw)^s+(zw/((1-z)(1-w)))^s$ gives at even $L>0$
\[
 2 B_s\left(\frac{(2s)_L}{L!}+\frac{(2s)_{L-1}}{(L-1)!}\right)
  =B_{s+L}\frac{2(s)_L^2}{L!(2s+L-1)_L}.
\]
For the $(zw)^s$ term use the beta integral in (S6) with $\cosh$ and $\sinh$ interchanged. The displayed equality is also immediate by cancellation. See `output/abel.txt`. These checks are independent of the limiting arguments.


## 8. Individual spins from a finite number of derivatives

**Proved.** There is a finite-order version of (S1) and (S2) on a spin interval of length **linear in the derivative order**. In particular the use of all crossing equations in §§2–7 can be replaced for these conclusions by the following quantitative condition. Assume the same positive data and OPE hypotheses, with $s$ in a fixed compact interval $I\subset(1/2,1)$ and $\mathcal M=G(1/2,1/2)\le M_0$. Only require crossing through total Taylor order $m$ at the center in the two independent variables. The spectra and $s$ may vary with $m$. There are constants $\lambda,\xi>0$ such that along every sequence of even $L\to\infty$ with $L\le\lambda m$,
\[
 \begin{split}
  \sum_{\ell=L,\ |d-s|\le L^{-\xi}}\kappa^2 C_L B_h
       &=(1+o(1))\,\frac{4L^{2s-1}}{\Gamma(s)^2},\\
  L(2s-\tau_L)&\ \ge\
      \frac{32}{\pi}\kappa_T^2\frac{\Gamma(s)^2}{\Gamma(s-1/2)^2}
               -o(1).
 \end{split}                                                       \tag{S16}
\]
Here $\kappa_T^2$ can include the full spin-two atom at three. In particular for stress weight bounded below by a positive constant, every sufficiently large even spin up to $\lambda m$ needs strictly sub-Wick twist. This also gives a linear lower bound on the number of distinct primary spins required by the finite tests, even if stress is omitted, by the first line alone. The theorem is asymptotic. The proof gives no useful small value for the order of onset.

**Computer-assisted (certified) applications of the proof.** One can use $M_0=7$ throughout N1 by LIMIT §F. In the mixed application, for all sufficiently large $m$ and all sufficiently large even $L\le\lambda m$, there must be $2s-\tau_L\ge c L^{-1.00005}$ with a uniform constant $c>0$. This uses the dimension and near-conservation certificates of the notes but does not assume a stress term. Indeed the mixed certificates already apply at a fixed finite derivative order. The only use of full OPEs in applying a derivative functional is the existence, sign and convergence information proved for its terms. No further equality of the channels is needed there.

### 8.1. Retaining complete planar products

We give details because directly continuing a small error of crossing outside the OPE domain could be invalid. Instead use a cut on the **planar primaries** of §2. For convenience decrease $m$ by one if necessary to be odd. Retain the identity and the products $K_\alpha(z)K_\beta(w)$ with $\alpha+\beta\le m/32$ including all their planar descendants. Call the resulting function $F_m$. All terms retain their original nonnegative weights and $\alpha-\beta$ is still an even integer. Thus the direct transform (S7) and its exact periodicity apply.

We first establish that $F_m$ satisfies crossing with exponentially small error on fixed compact sets, with an explicit dependence in the exponent on how close to the cuts one goes. Use the disk coordinate $q$ of [DIAGONAL.md](DIAGONAL.md) (D9) separately on the two arguments. Put $r=\max(|q(z)|,|q(w)|)$. For some constants $C,c>0$ and $r\le1-1/m$,
\[
 \left|(zw)^{-s}F_m(z,w)
       -[(1-z)(1-w)]^{-s}F_m(1-z,1-w)\right|
                 \le C m^C e^{-c m(1-r)} .                     \tag{S17}
\]
Crucially, these are **analytic diagonal-coordinate maps applied separately**, and the estimate is for two complex variables.

Here is the proof. Use the diagonal moments (D10)–(D13) before making the planar cut. They apply with the bound $\mathcal M\le M_0$ in place of the first derivative estimate. To cover the case of radial energies $0<E<2s$, include those terms with the identity in the estimate for (D12). Their coefficients in (D10) have absolute value at most $C(j+1)^{4s-1}$ by the same binomial bound as the identity, since their first exponent is at least $-4s$ and the second factor has exponential coefficient decay uniformly on this bounded energy interval. They contribute $O(M_0)$ at real $0\le X<1$. All other arguments of (D11)–(D13) work unchanged for $s\in I$ and bounded $\mathcal M$.

In particular the sum of the **leading** radial weights $4^{\alpha+\beta}p_{\alpha\beta}$ of the retained nonidentity products is $O(m^{4s})$, by evaluating (D13) at radial argument $1-1/m$. They are among the states there, by the positive product expansion (S4). Equality of the radial measures can also be seen level by level inside each primary representation by comparing the two expansions. Thus, with $R=\max(|\rho(z)|,|\rho(w)|)$, the product series is bounded by $1+C m^{4s}/(1-R^2)$ in absolute value, since $A_j(a)\le(1/2)_j/j!$. For $R$ in a compact subinterval of $[0,1)$ it is actually uniformly bounded. The terms of radial energy $\le m/32$ there are bounded by (D13), and the higher ones are exponentially suppressed by comparing to a slightly larger fixed radial modulus. The disk comparison in the proof of (D15) and $|z|,|w|,|1-z|,|1-w|\ge c'(1-r)^2$ now give a polynomial bound on the left side of (S17) for $r\le1-1/m$.

For exponential accuracy at the center we check the omitted coefficients. Use the two coordinates $X,Y$ of (D10) separately. An individual radial monomial with exponents $a,b\ge0$, $a+b=E$, gives a factor
\[
 (1+X)^{2(a-s)}(1-r_* X)^{-2a-2s}
 (1+Y)^{2(b-s)}(1-r_* Y)^{-2b-2s}
\]
after removing the common even prefactor and the value at the center. For the sum of absolute Taylor coefficients at total degree $n$ one has the bound $(4E+8s)_n/n!$, by binomial majorization (replace any exponent by minus its absolute value and use $r_*\le1$). Every omitted state has $E>m/32$ and the omitted states form a positive submeasure at the center. Choose $j$ odd within two of $m/100$. For $1\le n\le j/100$ and large $m$ the bound is at most
\[
             (20E/n)^n\le e^{-0.9j}(E/j)^j.
\]
Indeed $E/j\ge3$ and $(n/j)\log(20j/n)\le .01\log(2000)$. The last estimate also applies to the coefficient at zero with the usual convention. On this energy range the $j$th coefficient of (D10) is at least $(E/j)^j$ from the first factor alone since $2(E-2s)\ge E+j-1$. It is nonnegative on this range. The integrated bound (D12) shows that the low jets omitted by the planar cut are exponentially small. The odd integrated jets of the full expansion vanish by the hypothesis, in these coordinates too. For the remaining Taylor orders use Cauchy's estimate on a fixed small bidisk and the preceding compact bound for $F_m$. This proves exponential accuracy at the center in a fixed small bidisk. Finally apply the annulus estimate of (D16) on each complex line through the origin in the two $q$ coordinates, normalizing their maximum modulus on the line to be the radius. This proves (S17).

### 8.2. Using a vertical line inside the direct domain

Take $x=L^{-b}$ as in §4, with $b=(s-1/2)/2$, and $a=\sqrt x$. Use the vertical integral for the coefficient of (S7) on $\Re t=a$. The important point is to start the integral at a distance $a$ from the imaginary axis, **before** moving any contour. The cost of the Fourier multiplier is $e^{La}$, which will be absorbed in (S17). Let $U>0$ be a large fixed constant. In the Abel integral with $v=t+u$, replace $F_m(z,W(v))$ by the crossed expression on the right of (S10) with $G$ replaced by $F_m$, only on $0\le u\le U$. Retain the direct expression on $u>U$. In each part differentiate in $v$ first at fixed $z$ as required by (S5). Denote the resulting function of $x,t$ by $J^c$ with the normalizations of $J$.

On the initial line for $|\Im t|\le\pi/2$ and $u\le U$,
\[
 1-|q(z)|\ge c_1\sqrt x,\qquad 1-|q(W(v))|\ge c_1 a.
\]
Indeed $z=Z(x e^t)$ and
$q(W(v))=(1-\sinh(v/2))/(1+\sinh(v/2))$. The latter formula uses $\Re v>0$, and $\Re\sinh(v/2)\ge c_2 a$ there. The same bounds with a smaller constant hold on a small relative complex neighborhood in $x$ and disks in $v$ of radius $c_3 a$, still with $z$ held fixed for taking the $v$ derivative. The explicit power factors cost at most a polynomial in $L$, so by (S17) and Cauchy's estimate the error in the integrand before the square-root kernel is at most $C m^C e^{-c_4 m a}$ for $L\le m$. The integral of the absolute kernel up to $U$ costs at most another polynomial by its formula in §3. Therefore with $\lambda>0$ small enough, $L\le\lambda m$ implies
\[
       \left|J_L(x)-\int_{\Re t=a}J^c(x,t)e^{Lt}\frac{dt}{\pi i}\right|
           \le C m^C e^{-c_4 m a/2}.
\]
The vertical integral has the original height $\pi$. Here and below $J_L$ denotes the exact direct coefficient of the cut, and $c_4$ may be decreased to absorb fixed costs. This error is smaller than every fixed inverse power of $L$, since $a=L^{-b/2}$ and $b<1/4$. The same estimates work for any fixed number of Euler derivatives in $x$.

Now $J^c$ is analytic on the same deformed-contour region as in §3. The split at $U$ does not vary with $t$, so matching the two analytic formulas at $u=U$ is unnecessary. The only issue at the ends of the vertical contour is that the short horizontal edges need no longer cancel exactly. Here is a bound on their difference. In a fixed small disk about $t=-i\pi/2$ the function
\[
                    J^c(x,t+\pi i)-J^c(x,t)
\]
is analytic and bounded by a polynomial in $m$ from the radial estimates above. In this disk the crossed argument $\tanh^2(v/2)$ for bounded $u$ has radial modulus bounded away from one, and $\rho(1-z)$ has slack $\gtrsim\sqrt x$ as in §3. In a smaller disk about a point shifted by a fixed small amount to the right, the function is $O(m^C e^{-c_5 m a})$. Indeed both expressions there agree with the respective direct ones to that accuracy by (S17), and the direct function is exactly periodic. This time the contours have positive real part bounded away from zero and the ends can go a fixed small distance beyond $|\Im t|=\pi/2$. The same disk bounds on the arguments still hold. Continuing the estimate a fixed distance by a chain of overlapping disks and the annulus principle (as in RIGIDITY §3) gives the same estimate with a smaller fixed $c_5>0$ in a neighborhood of the original point. Choose the left contour displacement $\epsilon$ within this neighborhood, and decrease $\lambda$ if necessary so $e^{La}$ again costs less than half the exponent. The total horizontal edge contribution is smaller than every fixed inverse power of $L$. This uses no crossing equality away from the prescribed jets.

### 8.3. Estimating the moved integral

For clarity we verify the sharp bounds on the deformed contour, where a polynomial in $m$ alone could be too large. In a product with $u\le U$ take absolute radial values as in §3 and compare with $F_m(1-cx,w_0)$ for fixed $w_0<1$ and fixed sufficiently small $c>0$. This is $O(x^{-s})$ by (S17) since its disk slacks are at least a multiple of $\sqrt x$ and $F_m(cx,1-w_0)$ is uniformly bounded on the fixed smaller radial domain. Absolute values of the continued powers cause no change to this estimate since both exponents are real. For $u>U$ the direct arguments are in a fixed smaller radial domain, where the bounds and differentiated decay $O(e^{-u/4})$ of §3 follow by positivity and the uniform compact bound for $F_m$. These comparisons also give
$\sum'_{d<u_0,\ D\le m/32}\kappa^2 C_\ell f_h(c Y)=O(Y^{-s})$
for $Y\ge c' x$ small as used in §5. To see this, retain the leading second exponent of the planar products at a fixed positive second argument in the same comparison, using its uniform lower factor at $d<u_0$.

For second exponents below $u_0$ the retained products are exactly the ones from the leading collinear terms at primary dimensions $D\le m/32$. The same near-zero kernel bounds and leading power calculation now prove (S9) for the cut, with $D\le m/32$ added to the crossed sum. On the direct side (S8) includes all primaries at spin $L$ with $d$ in the required bounded windows since $L+2d\le m/32$ for sufficiently small fixed $\lambda$ and large $m$. Thus §§4–6, with their uniform error bounds, apply to these coefficients. For the second line of (S16) just retain the stress term in (S15), which is uniformly bounded by the center bound. If that line were violated by a fixed amount one could pass to a subsequence where $s$ and the stress weights converge and use the two direct comparisons in §6. This proves (S16). The same argument using the whole certified low spin-two interval in §6 gives the mixed application.

**Numerical diagnostics.** [search/finite_spin.py](search/finite_spin.py) tests the coefficient bounds, the disk estimates on the interior contour, Wick crossing errors as the planar cutoff increases, and four direct Fourier coefficients of a planar cut against (S7). See [output/finite_spin.txt](output/finite_spin.txt).

