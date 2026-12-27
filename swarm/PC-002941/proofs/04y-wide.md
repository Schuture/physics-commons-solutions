# 4Y. Extending the one-particle result up to the half constraint count

**Proved.** All the conclusions of [4X](04x-single.md) hold for
$$
                   0<K<\pi,\qquad K/(2\pi)\ \text{irrational}.
$$
For each such $K$ use a cutoff as in X1 and sufficiently small fixed $a$, which may depend on the cutoff. The asymptotic number of positive constrained grid frequencies per particle can thus be arbitrarily close to $1/2$. This is still a restricted chart of the ground-state manifold. The proof below replaces the two uses of $K<2\pi/3$ in X2 and X3. The order of variation in **position inputs** will sometimes be large. The frequency-tested weak-**strength** lower bound is still quartic.

## Y1. Choice of variations

Write $\Delta=\pi-K$. The allowed open arc of input frequencies is $(\pi-\Delta,\pi+\Delta)$ modulo $2\pi$. Consider first $0<t<K$. Choose the least $N\ge2$ with
$$
        |t-(N\bmod 2)\pi|<N\Delta,\qquad
              x=(t-(N\bmod 2)\pi)/N,\qquad q=\pi+x .
$$
Such an integer exists. $N$ copies of $q$ sum to $t$ modulo $2\pi$. The reduced sums $t_k$ of $k$ copies for $1\le k\le N$ have representatives
$$
 t_k=k x+\begin{cases}0&k\text{ even},\\ d&k\text{ odd},\end{cases}
  \qquad d=-\pi\operatorname{sgn}x.                           \tag{4Y.1}
$$
For $2\le k<N$ the representative lies **strictly** inside $(-K,K)$. For even $k$ this follows from $k|x|<t<K$ when $N$ is even. When $N$ is odd, $(N-1)\Delta\le t$ by minimality, so $k|x|<t$. For odd $k\ge3$ with $k<N$, minimality gives $N|x|\ge(N-2)\Delta$, and $k(N-2)>N$ for these choices, whence $k|x|>\Delta$. All representatives are nonzero, and none of the proper sums equals $t$. For negative $t$ use the negatives of these frequencies with the corresponding signs in (4Y.1). At $t=0$ the primitive test of X3 already works by opposite input frequencies, and in X2 passband edges were excluded.

We explain how coefficient computations with single harmonics give tests by **rapidly decreasing** real inputs. Take distinct parameters for $N$ input sequences in $aY$ in (4X.1), first allowing complex sequences by multilinearity. Use smooth Fourier packets in sufficiently short neighborhoods of the chosen frequencies. For a subset of the inputs, the mixed derivative of the displacement at zero has frequency support in the sum of the corresponding neighborhoods. On that support for two or more inputs the multiplier $\chi$ equals one by the strict inequalities. The kernel of each mixed derivative in the frequency variables is a polynomial there, obtained recursively from (4X.1) by pointwise products (frequency convolution) and multiplication by $(-i t_S)^{m-1}/m!$ where $t_S$ is the sum over that subset reduced on the fixed branch. There is no cutoff derivative in taking these parameter derivatives. The linear displacement is the input itself. These assertions follow by expanding to finite order in $\ell^1$ as in (4X.4). The same recursion shows rapid decay of each resulting derivative for smooth packets.

Thus one can compute these kernels on formal harmonics and then integrate against the packet transforms, with measure $dq_i/(2\pi)$ for each free frequency variable and final sum constrained to $t$ modulo $2\pi$. A continuous kernel nonzero at a tuple with the prescribed sum gives a nonzero test by using nonnegative smooth bumps near that tuple, positive in a smaller neighborhood. If all tests on real inputs vanished, the mixed real derivatives would vanish, by expanding a diagonal polynomial at real linear combinations. Complexification would then give zero on every complex tuple, a contradiction. This gives also a single real direction with nonzero diagonal derivative by the same polynomial argument.

## Y2. The squared primitive for wide gaps

The following calculation is at equal frequencies, where the diagonal series directly gives the mixed coefficient divided by $N!$. Write $c(z)$ for the formal displacement through order $N$ for input $z$ representing a single harmonic, so that $z^k$ has frequency $t_k$, $[z]c=1$, $c(0)=0$. Formula (4X.1) gives
$$
        [z^k]\exp(-i t_k c(z))=0,\quad 2\le k\le N .           \tag{4Y.2}
$$
Set $w=z\exp(i x c(z))$ and $C(w)=c(z(w))$. For any formal series $f$,
$$
 [z^k]e^{-ikx c(z)} f(c(z))
           =[w^k] f(C(w))(1-i x w C'(w)).                    \tag{4Y.3}
$$
Indeed extract the coefficient by the residue with $dz/z$ and substitute $z=w e^{-i x C(w)}$. The formal residue is preserved since exact derivatives have zero residue and $dz/z$ has residue one in the new parameter.

For even $k$ equation (4Y.2) now forces $[w^k]C=0$. For odd $k\ge3$ it gives
$$
 (1+kx/d)[w^k]e^{-id C}=0
$$
by differentiating the exponential in $w$. The prefactor is nonzero. Thus $C$ is odd to this order, and $\sin(\pi C)=\pi w$ through degree $N$, since $[w]C=1$. In particular
$$
                 C(w)=\pi^{-1}\arcsin(\pi w)\pmod {w^{N+1}}.
$$
The coefficient we need is $[z^N]c(z)e^{-it c(z)}$. To see this, on the cell integrate (4X.7) in $c$ or use
$$
 \int_0^c 2u e^{-itu}\,du
   =-\frac{2}{it} c e^{-itc}+\frac{2}{it}\int_0^c e^{-itu}\,du .
$$
The last term has coefficient zero at $N$ by (4Y.2). The common midpoint phase in (4X.7) has modulus one.

For even $N$ the needed coefficient by (4Y.3) is
$$
                     -\tfrac{it}{2}[w^N] C^2\ne0 .
$$
For odd $N\ge3$ differentiate (4Y.3) for $f(C)=e^{-id C}$ in the scalar $d$ of that test only, keeping $x,C$ fixed, and use the vanishing exponential coefficient above. This gives
$$
          (1+Nx/d)[w^N] C\cos(\pi C)\ne0 .
$$
Indeed $\arcsin(u)\sqrt{1-u^2}$ has strictly negative coefficients of all odd degrees above one, since its derivative is $1-u\arcsin(u)/\sqrt{1-u^2}$ and the indicated positive series have all the required terms. This proves nonvanishing at the equal tuple.

By Y1 take a real rapid direction giving a nonzero derivative. In X3 replace the symmetric second difference by the forward difference of order $N$ with step $\delta v/a$ and require feasibility of all $N+1$ arguments. The scaled difference converges to the derivative by $N$ iterations of the fundamental theorem of calculus. Its spatial tails remain rapidly bounded by the implicit derivative proof of U1 iterated a fixed finite number of times, since each derivative has rapidly decreasing inputs and uses pointwise products and convolution with kernels of all moments. Thus the neighborhood and cylinder choice in (4X.8)–(4X.9) work with $\delta^N$. Use the same binomial coefficients in the translated densities (4X.10), including the term without translation. They sum to zero. All changes and feasibility checks are integer multiples of the same rapid sequence with bounded multipliers at fixed $N$. The proof through (4X.12) therefore applies verbatim with constants depending on $N$. A finite cover of the compact frequency set gives (4X.3).

## Y3. A nonzero reflection variation at fixed material strength

Use the Bloch basis of X2, omitting the same discrete exceptional energies. Write $r=e^{it}=\zeta^2$, with $r\ne\pm1$, and
$$
    A(c)=\zeta M(c),\qquad A(0)=\operatorname{diag}(r,1).
$$
Here $r$ and $A$ are local notation. The two off-diagonal entries of $A'(0)$ are nonzero, its diagonal zero, and $A''(0)_{12}=-2i\kappa_* A'(0)_{12}$. At frequencies reached with $N=2$ use (4X.5)–(4X.6). Outside the gap use the linear term of (4X.5). We treat $N\ge3$.

The reflected entry can be computed by starting the recursion $u_{j+1}=A(c_j)u_j$ at $-\infty$ with incident vector $e_2$. Specifically take the solution asymptotic to $e_2$ there, and at $+\infty$ read out the first component after multiplication by $r^{-j}$. This is exactly the interaction product of B2, since the scalar factor $\zeta$ cancels the incident Bloch multiplier. For rapid inputs the solution is analytic in their small parameters, by the absolutely summable product of perturbations in interaction coordinates. The upper reflection coefficient must vanish by (3.9) for the support samples on the common zero set up to a null set, as in X2.

To compute its mixed derivative as a kernel for the packets of Y1, use ordered partitions of the $N$ distinct input indices into nonempty sets $S_1,\ldots,S_l$ in order of action. For a set $S$ let $V_S$ be the mixed kernel of $A(c_j)-A(0)$ for the indices in that set, evaluated on the individual harmonic frequencies $q_i$. It is polynomial on the branch under consideration by Y1. Starting at $e_2$, apply $V_{S_1}$, then the diagonal matrix
$$
  \mathcal R(Q)=\operatorname{diag}\left(
      (e^{iQ}-r)^{-1},\ (e^{iQ}-1)^{-1}\right),
                   \qquad Q=\sum_{i\in S_1} q_i .
$$
Continue with $V_{S_2}$, then $\mathcal R$ of the cumulative frequency, and so on, **omitting** $\mathcal R$ at the final set. Take the first component and multiply by $r^{-1}$. Sum over ordered partitions. Indeed the derivative recursion at a proper nonempty subset has the form
$u_{j+1}-A(0)u_j=f_j$.
Its forcing is a rapid sequence supported in frequency away from the two resonances $0,t$, by the choice in Y1. Multiplication by $\mathcal R$ gives the unique solution decaying at $-\infty$ (in fact at both ends). At the final set use the interaction sum $\sum_j r^{-j-1}f_{j,1}$. This proves the kernel rule without assigning boundary values to singular multipliers.

The sum of the kernels on $\sum q_i=t\bmod 2\pi$ is **not identically zero** on the open patch about the equal tuple. Here are details of a pole test. Fix lifts, so the sum is $t+2\pi b$ for some integer $b$. Every folded frequency used inside the polynomials $V_S$ is continued as the same affine linear function $\sum_{i\in S}q_i-2\pi b_S$, with fixed integer $b_S$. On this affine hyperplane the kernel is meromorphic in the first $N-1$ variables. An identity on a real open patch would extend identically, by multiplying through by all denominators and applying the one-variable identity principle successively. The continuation concerns the polynomial kernels valid on the patch and does not continue the cutoff. We exhibit a nonzero leading pole on the hyperplane.

* Suppose $N=2m+1$. Use a tuple with $m+1$ inputs congruent to $t$ and $m$ congruent to $-t$, adjusting lifts for the prescribed sum. Perturb the first type by $\eta$ and the second by $-(m+1)\eta/m$. Every proper nonempty subset has nonzero perturbation sum, since $m,m+1$ are coprime. Each denominator can therefore supply at most one inverse power of $\eta$. To reach order $2m$ requires all singleton sets. They are off diagonal, so the successive components after insertion alternate, starting with the first. All denominators are then singular exactly for alternating signs beginning with $+t$ and ending with $+t$, since the cumulative frequencies must alternate between $t$ and zero. Such orders exist. They all have identical nonzero leading coefficients, because the singleton matrices are the same $A'(0)$ and the cumulative perturbations depend only on the step number. No shorter partition reaches this pole order.
* Suppose $N=2m+2$, $m\ge1$. The all-singleton term vanishes identically by parity. To reach pole order $2m$ one must use exactly one double set, acting off diagonally, and $2m$ singletons. Choose two special inputs summing to $t+2\pi b'$ with individual phases generic. Take the other $2m$ inputs half at $t$ and half at $-t$ modulo $2\pi$. The lifts may be adjusted on an ordinary input to give the prescribed total for **any** integer $b'$. Perturb the special sum by $\eta$, ordinary positive phases by $\eta$, and negative ones by $-(m+1)\eta/m$. Split the perturbation of the special sum generically. Proper subsets containing just one special input can be kept away from both resonances, by avoiding finitely many phases. Subsets with both or neither have nonzero perturbation sum unless full or empty, by the same coprimality argument with the special pair counted as one positive group.

  For every denominator to be singular the special pair must be precisely the double set, since otherwise a proper prefix separates them. The same alternating sign sequence is forced, counting that pair as one positive step. Its matrix entry, by the degree-two displacement formula and $A''(0)_{12}$, is
$$
       i A'(0)_{12}\big(t+2\pi b'-2\pi b_{\rm pair}
                                            -2\kappa_*\big).
$$
  The mixed derivative has no factor $1/2$ because the two inputs are distinct parameters. Choose the integer $b'$ to make this nonzero. The entry is scalar along every alternating path and appears exactly once in place of a positive singleton. The other entries and all cumulative perturbations coincide for every maximizing order, so again the leading coefficients add with no cancellation. All shorter partitions have at most $2m-1$ denominators.

This proves the claimed nonidentity. There is consequently a tuple in the original patch at which the kernel is nonzero. By Y1 this gives a real rapid perturbation with nonzero reflection derivative at the indicated order. The choice can be made separately at each energy: the resulting derivative with a **fixed** rapid input is continuous in energy on a neighborhood within the passband by summation of the differentiated interaction product. Thus countably many such neighborhoods and inputs suffice, and a countable sequence of amplitudes for each gives the null-set argument in (3.9). This completes the proof.

**Numerical.** [check_edges.py](../scripts/check_edges.py) tests frequency coverage and folded phases in 2,400 small cases, compares the displacement recursion against the inverse-sine coefficient through degree 15, and evaluates the sums of resonant path denominators through eight inputs. [Output](../data/check_edges.txt) includes the increasing agreement with the pole limit.

**Numerical.** A second [transfer check](../scripts/check_wide_transfer.py) uses resonant grids with 82 or 94 sites and one complex input harmonic. At orders 3 through 9 it compares the frequency recursion with direct multiplication of a power series built independently from the two physical host phases. The [largest discrepancy](../data/check_wide_transfer.txt) divided by one plus the modulus of the predicted coefficient is below $5\cdot10^{-14}$ for these tests. They include both a point and a finite layer. This checks the obstruction calculation on specific frequency tuples, while the nonidentity proof uses the full open patch.
