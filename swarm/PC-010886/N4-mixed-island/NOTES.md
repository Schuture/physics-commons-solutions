**computer-assisted (certified).** In the initial box $[0.5,0.5896875]\times[0.5,3]$ I obtain the open enclosure $(0.51814722,0.518151105)\times(1.41260558,1.41264568)$ from the three scalar four-point functions. Its width in $\Delta_\sigma$ is $0.000003885$. The joint inequalities retain less than $26.255\%$ of its area. For $a=\lambda_{\sigma\sigma\epsilon}$ and $b=\lambda_{\epsilon\epsilon\epsilon}$ with $a>0$ they give $1.456836<b/a<1.456933$, $1.05184295<a<1.05186281$ and $1.53239<b<1.53247783$. No spin-2 gap is assumed. For CFTs, even allowing arbitrary multiplicities at the two relevant nonidentity scalar dimensions forces both to be simple. The key step is positivity on individual high-energy radial states, including descendants. The verifier recomputes the finite terms, proves the sign on the infinite tails and checks continuous coverage of the complement. This outer bound does not establish existence, uniqueness or a lattice scaling limit.

# A mixed scalar bootstrap certificate in three dimensions

**computer-assisted (certified), shorter version.** The main command for the full proof is `python3 verify.py` in this directory, with `python-flint` installed. To verify the three requested rungs with fewer files, use `python3 verify.py --core --direct`. This uses 168 functionals of order at most 17 and gives, on $[0.5,0.57]\times[0.5,3]$,
$$
 (s,e)\in(0.518,0.51845)\times(1.4105,1.4152),\qquad 1.437<b/a<1.477.
$$
The shorter proof includes all spins, all exchanged dimensions and the infinite descendant tails. Without scanning it checks $(0.51784,0.51881)\times(1.406,1.421)$. It omits the later refinements and individual OPE magnitudes. See §9 for reproduction details.

## 1. Statement and assumptions

**computer-assisted (certified).** Put $s=\Delta_\sigma$, $e=\Delta_\epsilon$. Assume a unitary 3D CFT with internal $\mathbb Z_2$, a stress tensor at dimension 3 and precisely one nonidentity relevant scalar primary of each charge, odd $\sigma$ and even $\epsilon$. Relevant means dimension strictly below 3. The input window is as stated above. The enclosure contains both reference dimensions from the question. The theorem excludes **every** point in the input window outside the open enclosure. Here an island is an outer bound. No assertion of compatibility of points inside it is made.

**proved (setup).** I use ordinary local Euclidean CFT conventions, with unique normalized vacuum, radial quantization, positive Hilbert space after removing null states, state-operator correspondence and convergent OPE, crossing and conformal covariance. Normalize real scalars to two-point function $|x|^{-2\Delta}$. The complete list of channels checked is the following.

* The identity, with coupling vector $(1,1)$.
* The light scalars. Write $a=\lambda_{\sigma\sigma\epsilon}=\lambda_{\sigma\epsilon\sigma}$ and $b=\lambda_{\epsilon\epsilon\epsilon}$. No nonzero coupling or sign is assumed.
* All further even and odd scalar primaries at $\Delta\ge3$, including the endpoint.
* All even-charge spinning primaries of even spin $\ell\ge2$ and all odd-charge spinning primaries of integer spin $\ell\ge1$, each at $\Delta\ge\ell+1$. Exchange of identical scalars removes odd spins in the even sector. The unitarity bounds, including the scalar bound $1/2$, are [Rychkov, Eq. (3.59)](https://arxiv.org/pdf/1601.05000v2).

The spin-2 spectral sum permits the stress tensor at 3. Even its coupling relation is unused. No constraint is imposed on multiplicity above the relevant range or on gaps to conserved operators. The proof also works if the stress-tensor requirement is dropped. The bounds use just the internal $\mathbb Z_2$ selection rules and Bose symmetry. No additional spatial parity restriction is needed.

**computer-assisted (certified), two strengthenings of the setup.** First, one may assume *at most one* relevant nonidentity even scalar. If there were none, or if it were decoupled from $\sigma\sigma$, a pure $\sigma$ functional would suffice. The verifier checks that the projections of these certificates onto the $s$ axis cover the whole input interval. Deleting the absent light term from their crossing equations leaves strict positivity of the identity and the same nonnegative regular sectors, a contradiction. In particular $a\ne0$. Second, even *without* restricting the direction $(a,b)$, the rows with no wedge cover the complement of $(0.5181416,0.518164)\times(1.41253,1.412764)$ in the input box. This separate enclosure has width $0.0000224$ in $s$. The smaller enclosure in the summary uses projective scanning.

## 2. The radial frame and signs

**proved.** Use $u=z\bar z$, $v=(1-z)(1-\bar z)$, and reduced four-point functions $G_{ijkl}$ as in [Kos, Poland and Simmons-Duffin (KPS), Eqs. (3.2)–(3.5)](https://arxiv.org/pdf/1406.4858v1). With $\Delta_{ij}=\Delta_i-\Delta_j$, their prefactor is
$$
 |x_{12}|^{-\Delta_i-\Delta_j}|x_{34}|^{-\Delta_k-\Delta_l}
 (|x_{24}|/|x_{14}|)^{\Delta_{ij}}(|x_{14}|/|x_{13}|)^{\Delta_{kl}} .
$$
Use insertion coordinates $(-\rho,\rho,1,-1)$ in a plane, $z=4\rho/(1+\rho)^2$, $r=|\rho|$, $\eta=\cos\arg\rho$. Define $H$ by removing just the first two factors from the full correlator. Then
$$
 G_{ijkl}=v^{(\Delta_{ij}-\Delta_{kl})/4} H_{ijkl}.
$$
Set $h=(s+e)/2$, $d=e-s$, $q=d^2$. In the $\sigma\sigma\epsilon\epsilon$ equation the left leg is $v^h G_{\sigma\sigma\epsilon\epsilon}$. The crossed ordering is $\epsilon\sigma\sigma\epsilon$ and has leg $v^s G_{\epsilon\sigma\sigma\epsilon}=v^h H_{\epsilon\sigma\sigma\epsilon}$ evaluated at the crossed arguments. The alternating ordering $\sigma\epsilon\sigma\epsilon$ has leg $v^h H_{\sigma\epsilon\sigma\epsilon}$. For example, under $1\leftrightarrow3$ on $\sigma\sigma\epsilon\epsilon$, the ratio of the new KPS prefactor to the old one is $u^s/v^h$, by cancellation of the six distance powers. The conversion $G\to H$ then supplies $u^{d/2}$ on the crossed leg. This gives equal exponents on the two sides in the radial convention.

The Hilbert-space derivation is the one behind [Pappadopulo et al., Eqs. (5.11)–(5.14), (5.17)](https://arxiv.org/pdf/1208.6449v3) and [Hogervorst–Rychkov (HR), Eqs. (2.8)–(2.16), (3.1)–(3.3)](https://arxiv.org/pdf/1303.1111v2). Here are the details needed with unequal scalars. Insert complete states at an intermediate sphere. After stripping the two powers of pair distances, a state of dimension $E$ contributes $r^E$ times the product of pair amplitudes. Within each spin-$j$ copy the amplitude as a function of pair direction is proportional to the unique axial vector (the $m=0$ state along that direction). Contracting two such vectors gives $P_j(\eta)$ with $P_j(1)=1$. For a reflected pair the two amplitudes are conjugates, so the weight is nonnegative. Equivalently choose the axial vector along the positive axis for the reflected configuration and rotate the inner pair. The stabilizer rotates the two transverse directions, so only the $m=0$ component remains. In particular half-integer spins cannot occur here. Reversing one pair changes the direction to its negative and multiplies this weight by $(-1)^j$. Thus the alternating odd channel has a sign determined by the **state** spin. Even-sector states give positive semidefinite Gram matrices for the two identical pairs. If their entries are complex, take real parts of the crossing equations and the Gram matrices. The real part is positive semidefinite on real vectors. The three-point coefficients of the Hermitian scalar primaries are real by conjugation and locality. These statements hold at each energy and spin, with all nulls removed.

Within a multiplet of dimension $\Delta$ and spin $\ell$ write the stripped sum, suppressing couplings, as
$$
 (4r)^\Delta\sum_{n\ge0}r^n\sum_j B_{nj} P_j(\eta),\qquad B_{0j}=\mathbf 1_{j=\ell}.                    \tag{1}
$$
Here $E=\Delta+n$, $j\le\ell+n$. With this normalization any spin-specific positive normalization constant is absorbed in the amplitudes. For scalar exchange the leading coefficient is exactly the product of unit-normalized scalar OPE coefficients. This follows by taking the inner-pair OPE as $r\to0$ and contracting with the outer pair at $1,-1$, giving a factor $2^\Delta$ from each pair. This fixes the relative weight of the two light scalars. Descendant coefficients are universal for given external differences, also as seen from the unique recurrence in §4. For the odd channel (1) denotes the reflected ordering. For the alternating ordering insert the sign $(-1)^j$ termwise.

All derivatives used below can pass through the sums. Indeed, diagonal reflected pair norms give finite nonnegative sums at every fixed radius $R'<1$, using the two pairs placed at radii $\sqrt{R'}$ and $1/\sqrt{R'}$. Cauchy–Schwarz bounds absolute cross weights by these sums. Fixed-order derivatives at $R=3-2\sqrt2<R'$ introduce only polynomials in $E$ and $j(j+1)$ times $R^E$ and fixed constants, by §3. More explicitly, on a small complex neighborhood the angular factor is a convex combination of exponentials with frequencies of magnitude at most $j$ (rotation in the spin-$j$ representation). The modulus growth can be absorbed by choosing the neighborhood so that $|r|\exp(|\Re y|)<R'$ for the variable $y$ of §3, since $j\le E$. This gives normal convergence and justifies termwise Taylor extraction.

## 3. Functional and all-energy inequality

**proved.** Let $z=(1+x)/2,\ \bar z=(1+\bar x)/2$ with independent Taylor variables. Crossing replaces both variables by their negatives. Use coefficient extraction, with no extra factorials. For each state define $V_p(E,j)$ to consist of coefficients in
$$
 ((1-x)(1-\bar x))^p (r/R)^E P_j(\cosh y),\quad
 y=\tfrac12(\log\rho(z)-\log\rho(\bar z)),\quad r^2=\rho(z)\rho(\bar z).
                                                               \tag{2}
$$
Here $\rho(z)=z/(1+\sqrt{1-z})^2$. Each leg has been multiplied by $4^p$, a common factor on its crossing equation. The odd or even lists in (2) are ordered by increasing total order at most $L$ of the required parity, then increasing exponent of $\bar x$ from zero to half the total order rounded down. Write $A,B,C,D$ for the first four coefficient lists of the functional (odd orders), and $F$ for the last list (even orders). In formulas like $A_s$, the symbol means $A$ applied to $V_s(E,j)$. In the order $\sigma\sigma,\epsilon\epsilon$ the even-sector matrix and the odd-sector scalar for **one radial state** are
$$
 U(E,j)=
 \begin{pmatrix}A_s&(C_h+F_h)/2\\(C_h+F_h)/2&B_e\end{pmatrix},
 \qquad W(E,j)=C_h+(-1)^jD_h-F_h .                              \tag{3}
$$
Indeed use the two identical-pair equations, the alternating equation with odd derivatives $D$, and the cross equation with odd and even derivatives $C,F$. In the latter equation subtracting the crossed side produces a plus sign for odd derivatives and a minus sign for even derivatives. Compare [KPS, Eqs. (3.10)–(3.16)](https://arxiv.org/pdf/1406.4858v1). The checker stores the middle entry of a symmetric matrix doubled. In a Hermitian Gram contraction the real symmetric matrix acts on the real and imaginary parts separately, giving the sum of two real quadratic forms. A single-list certificate uses only $A_s$.

For a multiplet let $U_{\Delta,\ell}$ or $W_{\Delta,\ell}$ be the sum in (1) with the Legendre polynomials replaced by (3) and the powers of $r$ evaluated at $R$. The true applied crossing equation is
$$
 0= I +(a,b)\left[U_{e,0}+
     \begin{pmatrix}W_{s,0}&0\\0&0\end{pmatrix}\right](a,b)^t
     +\sum_{\rm other\ even} v_{\mathcal O}^\dagger U_{\Delta,\ell} v_{\mathcal O}
     +\sum_{\rm other\ odd} |w_{\mathcal O}|^2 W_{\Delta,\ell},
 \quad I=(1,1)U(0,0)(1,1)^t.                                  \tag{4}
$$
See [Kos et al. (KPSV), Eqs. (2.1)–(2.5)](https://arxiv.org/pdf/1603.04436v1) for the light-operator combination. Exclusion follows by proving $I>0$ and nonnegativity of every other term. In particular one can prove positivity of the bracket jointly for all real pairs. An alternative is to use separate functionals on closed projective intervals as in §6. The zero pair always makes a zero contribution.

**proved (tail).** For every state of a nonidentity multiplet,
$$
 0\le J=j(j+1)\ \le\ (E-\tfrac12)(E+\tfrac12) \ <\ E^2.        \tag{5}
$$
This uses only $j\le\ell+n$ and $\Delta-\ell\ge1/2$. In particular using the stronger $J\le E(E-1)$ for all scalar descendants would be incorrect. Impose $U\succeq0$ and $W\ge0$ separately for **both signs** in (3) throughout $E\ge K$, $0\le J\le E^2$. Every high-energy state then contributes nonnegatively, by the Gram-matrix argument (the trace of a product of two positive semidefinite matrices is nonnegative). No bound on the size or number of the omitted coefficients is required. The conclusion holds for the sum by the convergence just established.

To implement this, (2) is polynomial in $E,J,p$ with monomials $E^a J^b$ satisfying $a+2b\le L$. For details set $g(x)=\log(\rho((1+x)/2)/R)$. Direct differentiation gives $g'(x)=\sqrt2/((1+x)\sqrt{1-x})$. Use the formal moment rule $\langle\exp(my)\rangle=P_j(\cosh y)$. Odd moments vanish and even moments are determined by the Legendre series
$$
 P_j(1+w)=\sum_{k\ge0}\frac{\prod_{i=0}^{k-1}(J-i(i+1))}{2^k(k!)^2}w^k,
$$
obtained by substitution in the Legendre equation. In (2) multiply the series $(1-x)^p\exp((E+m)g(x)/2)$ and its barred copy with $m\to-m$, then take moments. This proves the degree assertion and gives the checker matrices in §5. For the tail put $E=K/u_0$, $J=t_0 E^2$ and multiply by $u_0^L$. Each monomial becomes
$$
  K^{a+2b}u_0^{L-a-2b}t_0^b .
$$
The verifier tests every tensor Bernstein coefficient on $[0,1]^2$ of degree $(L,\lfloor L/2\rfloor)$ for the required sign, including both signs of the alternating term. It is a sufficient condition by nonnegativity and partition of unity of the basis.

It remains to check $\ell=0,1,\ldots,K-2$ in the appropriate charge sectors. For $\ell=0$ keep all $0\le n\le K-1$. For $\ell>0$ keep all $0\le n\le\max(1,K-2-\ell)$. Every term outside these finite lists has $E\ge K$, including all primaries of spin $\ell\ge K-1$. The finite part can include some energies above $K$ without harming the proof.

## 4. Derivation and exact verification of the finite coefficients

**proved.** Start with twice the quadratic Casimir in [Hogervorst–Osborn–Rychkov, Eqs. (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3), in the reduced $G$ convention. Its eigenvalue is
$\mathcal C(\Delta,\ell)=\Delta(\Delta-3)+\ell(\ell+1)$.
For equal differences zero, HR Eqs. (2.23), (3.6)–(3.7) give the radial operator below. For unequal fields use the alternating ordering. Its two hypergeometric parameters are $d/2,-d/2$, so compared with the zero-difference case the only extra term in twice the Casimir is $q(z+\bar z)/2$. To recover the reflected ordering replace $\rho$ by $-\rho$, flipping the Legendre sign. Thus this extra term is
$$
 -4q\,r\frac{(1+r^2)\eta-2r}{(1-2r\eta+r^2)^2}.
$$
The zero-difference operator is invariant under the flip. This is a way to avoid propagating two different odd-channel recurrences.

Write $U_0=1-r^2$, $V=1+2r\eta+r^2$, $W_0=1-2r\eta+r^2$, $Q_0=VW_0$, and let $D_0$ be the operator diagonal on $r^E P_j$ with eigenvalue $\mathcal C(E,j)$, i.e.
$$
 D_0=r^2\partial_r^2-2r\partial_r+2\eta\partial_\eta-(1-\eta^2)\partial_\eta^2.
$$
For the reflected partial wave $Y$ of (1), with $q=0$ in the even sector,
$$
 \left[D_0-\mathcal C(\Delta,\ell)
 +4r^2\left(\frac{1-2\eta^2+r^2}{Q_0}-\frac{1}{2U_0}\right)r\partial_r
 +\frac{8r^2\eta(1-\eta^2)}{Q_0}\partial_\eta
 -4qr\frac{(1+r^2)\eta-2r}{W_0^2}\right] Y=0.                    \tag{6}
$$
Multiplying by $U_0 W_0 Q_0$ leaves a recurrence of width at most 8. For clarity, move everything but $(D_0-\mathcal C)Y$ to the right. The multipliers on that side of $D_0-\mathcal C,\ r\partial_r,\ (1-\eta^2)\partial_\eta,\ q$ respectively are
$$
 1-U_0W_0Q_0,\quad
 -4r^2 U_0W_0(1-2\eta^2+r^2)+2r^2 W_0 Q_0,\quad
 -8r^2\eta U_0W_0,\quad
 4U_0 V(r\eta-2r^2+r^3\eta).
$$
All have zero constant term in $r$. Project by
$(2i+1)\eta P_i=(i+1)P_{i+1}+iP_{i-1}$ and
$(1-\eta^2)P_i'=i(P_{i-1}-\eta P_i)$. This is exactly `radial.recurrence_data` and `radial.project`.

The divisor at level $n>0$ in spin $j$ is
$$
 \chi_{nj}=n(2\Delta+n-3)+j(j+1)-\ell(\ell+1).
$$
Here $j\ge\max(0,\ell-n)$ by angular momentum addition. When $\ell\ge1$ and $n\le\ell$, $\chi_{nj}\ge 2n(\Delta-\ell+n-2)$, so zero is possible only for $n=1,j=\ell-1,\Delta=\ell+1$. For $n>\ell\ge1$ use $\chi_{nj}\ge n(2\ell+n-1)-\ell(\ell+1)>0$. For scalars at $n=1$ the spin is 1, giving $2\Delta$, and for $n\ge2$ the only possible zero is $\Delta=1/2,n=2,j=0$. The allowed parity $j\equiv\ell+n\bmod2$ in this expansion follows also from (6), since a shift by $k$ changes the angular parity by $k$. At a shortening point missing states have coefficient zero. The two possible exceptional divisors are handled as follows.

* **Spinning endpoint.** The level-one source in spin $\ell-1$ is $4q\ell/(2\ell+1)$ times the primary coefficient. Thus if $q>0$ the short representation cannot couple. For $q=0$ no odd levels occur for identical pairs. The zero odd-level coefficient at the bound agrees with the long-multiplet limit, and all later terms are unique. This covers the stress tensor and any other conserved currents. The mixed rectangles have $e>s$.
* **Scalar endpoint.** For $\ell=0$ the coefficient in spin 1 at level one is $2q/\Delta$. At level two, spin 0, the source is $2\Delta/3-8q/3+8q^2/(3\Delta)$ and the divisor $2(2\Delta-1)$. In particular a scalar of dimension $1/2$ cannot couple to two identical scalars. This reproduces the decoupling in [Reehorst, Appendix F, Lemma 14, step 2](https://arxiv.org/pdf/2610.20701v1) directly from the recurrence. The single-correlator tiles containing $e=1/2$ only need the identity and the regular sectors there. They also work if $a=0$, independently of $e$, since the $\epsilon$ contribution is then absent.

For the mixed tiles meeting $s=1/2$ there is one more detail. The source at level two for the odd scalar $\sigma$ forces $a=0$ at this endpoint unless $q=1/4$, i.e. $e=1$. At $q=1/4$ the spin-zero level-two state $P^2|\sigma\rangle$ is null. Indeed, in real radial algebra conventions $[K_i,P_j]=2\delta_{ij}D-2M_{ij}$, $[D,P_i]=P_i$, $[M_{ij},P_k]=\delta_{jk}P_i-\delta_{ik}P_j$. Commuting through and summing yields
$$
 K_i P^2|\Delta\rangle=4(\Delta-1/2)P_i|\Delta\rangle
$$
for a scalar, so its norm vanishes by $P_i^\dagger=K_i$ at $\Delta=1/2$. Compare [Rychkov, Eqs. (3.62), (3.70)–(3.71)](https://arxiv.org/pdf/1601.05000v2). The level-two coefficient for a long scalar,
$$
 B_{20}=\frac{(\Delta-2q)^2}{3\Delta(2\Delta-1)},
$$
tends to zero at this point if $q=1/4$ is kept fixed. All remaining coefficients of the short representation are thus given by the continuous limit at this **fixed** $q$. A joint limit along arbitrary paths is unnecessary.

**proved (check on the singular terms).** More generally, at fixed $q$ the singular part of each rational coefficient is particularly simple. With $x=\Delta-\Delta_0$ write $\mathcal R_{nj}=[x^{-1}]B_{nj}$. The exceptional divisor is simple, and all later divisors are invertible at $x=0$. Hence there are no higher poles. Write $(m,i)$ for the exceptional level and spin. Then $\mathcal R_{nj}=0$ for $n<m$ and
$$
  \mathcal R_{nj}=c\,B_{n-m,j}(\Delta_0+m,i;q)\qquad(n\ge m).
$$
For $\ell=0$ one has $\Delta_0=1/2, (m,i)=(2,0), c=\tfrac43(q-1/4)^2$. For $\ell>0$ one has $\Delta_0=\ell+1, (m,i)=(1,\ell-1), c=2q\ell/(2\ell+1)$. Indeed the leading residues follow from the two sources above. Extract the simple-pole coefficient of (6) at every subsequent level. Since $\mathcal C(\Delta_0+m,i)=\mathcal C(\Delta_0,\ell)$, this is exactly the recurrence for the shifted primary with leading coefficient $c$, proving the formula. In particular the scalar residue has a double zero in $q-1/4$ at every level.

**computer-assisted (certified).** The function `radial.numerators` uses rational polynomials in $x=\Delta-\mathrm{base}$ with successive coefficients in $q$. The base is $\ell+1$ for $\ell>0$ and $1/2$ for $\ell=0$. It tries the common denominator
$$
 D_n=\prod_{k=1}^n(\Delta+\ell+k-1)
 \prod_{\substack{k\le n\\ k\ {\rm even},\ k\ge2}} (2\Delta-3+k)
 \prod_{1\le k\le\min(\ell,n)}(\Delta-\ell-2+k).
$$
This choice was suggested by [KPS, Table 1 and Eq. (4.5)](https://arxiv.org/pdf/1406.4858v1). **No completeness of the pole list is needed.** At step $n$, each source at level $m<n$ is multiplied by $D_n/D_m$, and the resulting numerator is divided by $\chi_{nj}$ with exact zero remainder required at each power of $q$. The algorithm starts from the primary. Thus each quotient is exactly $D_nB_{nj}$. In `radial.levels` a final multiplication by $D_N/D_n$ expresses all retained levels over one denominator. This argument also checks analytically continued expressions up to the two exceptions just discussed.

$D_N$ is positive above the unitarity threshold. In spinning sectors it contains $\Delta-\ell-1$ once. For an even primary with nonzero spin this factor is removed at $q=0$ by dropping the zero constant coefficient in $x$, verified exactly before rounding. This gives positivity including $x=0$. For odd primaries the cleared form suffices for $x>0$ by decoupling. For other scalar primaries substitute $x=5/2+z$ to test the half-line $z=\Delta-3\ge0$.

## 5. Checking a tile

**computer-assisted (certified).** The checker uses `python-flint` for rational arithmetic, polynomial operations and Arb balls. The precision used for this run is 160 bits. Inexact arithmetic encloses its result. Strict comparisons must succeed on the entire ball. Neither binary floating-point search results nor an estimate of conditioning enter the verification.

* `basis.kernels` constructs (2) by finite series algebra. `basis.moments` forms the retained polynomial moments
$$
  \sum_{n,j} R^n D_N B_{nj}\,(\Delta+n)^a[j(j+1)]^b
$$
and a second array with $(-1)^n$ inserted. `certify.Proof.odd` uses the plain moment for $C-F$ and the second with the additional sign $(-1)^\ell$ for $D$. The even matrix uses $q=0$. The common factor $(4R)^\Delta/D_N$ has positive sign for ordinary long multiplets. The unit is evaluated without a radial series.
* The parallel implementation `sharing.py` computes the same moments for several derivative orders together. At fixed $\ell$ sort the required last levels $N$. Between two successive cutoffs $N_0<N_1$ the new terms $N_0<n\le N_1$ are cleared with $D_{N_1}/D_n$. For the first batch include $n=0$. For each monomial and power of $q$, multiply the two partial sums (even and odd $n$) through $N_0$ by $D_{N_1}/D_{N_0}$ before adding the new terms. Induction gives precisely the previous displayed formula and its signed version, by taking the sum and difference at the requested cutoff. The order of summation within a batch is over $j$ first. Increasing $a$ by one multiplies the level contribution by $\Delta+n$. The divisions by Casimir differences, the scalar residue test and the cancellations at $q=0$ for spinning primaries are performed over the rationals before conversion to balls. For regular scalars the translation $x=z+5/2$ is delayed until after multiplication by the functional and the external Taylor map. These multiplications act on different indices from the translation, so they commute.
* On mixed tiles let $U_*$ denote the computed finite matrix for $\epsilon$ and $W_*$ the computed finite scalar for $\sigma$, both **including** $D_N$ and **omitting** $(4R)^\Delta$. `Proof.light` checks
$$
 D_N(s)U_* + (4R)^{s-e} D_N(e)
 \begin{pmatrix}W_*&0\\0&0\end{pmatrix}.                         \tag{7}
$$
This multiplies the finite bracket in (4) by the positive factor $D_N(s)D_N(e)/(4R)^e$. The high-energy sign checks apply to the omitted parts separately. On single-correlator tiles the interval for $e$ is mapped to a half-line by $e=(e_{\min}+e_{\max}z)/(1+z)$ and the polynomial homogenized by its degree with nonnegative $z$.
* On mixed tiles touching $s=1/2$ write $x=s-1/2$. The checker splits the cleared finite odd sum into
$$
 W_*(x,q,h)=x\,W_{\rm reg}(x,q,h)+(q-1/4)^2 W_{\rm res}(q,h).
$$
For every level and spin `radial.levels` verifies the divisibility of the cleared constant in $x$ by $(q-1/4)^2$ over the rationals. Moments at $x=0$ preserve that divisibility. For $f(q)=\sum_j f_j q^j$ so divisible, the coefficient at $q^i$ of its quotient is $\sum_{j\ge i+2}(j-i-1)4^{-(j-i-2)} f_j$ by expansion at infinity. `Model.residue` applies this linear transform, and `Proof.light` requires $W_{\rm res}$ positive on the tile. For $s>1/2$ the corresponding term can be dropped since it contributes with nonnegative sign. Test (7) with $W_{\rm reg}$ and $D_N(s)/x$ in place of $W_*$ and $D_N(s)$. This denominator stays positive up to the edge. At the edge, either $a=0$ or $q=1/4$ and the regular part divided by the reduced denominator is exactly the short block by the fixed-$q$ limit just proved. In either case the test suffices.
* `tiles.py` implements interval Taylor models on the rectangle. Set $s=s_c+s_w X,\ e=e_c+e_w Y$ with half-widths $s_w,e_w$ and $|X|,|Y|\le1$. The order $t$ is stored in the certificate. All terms of total degree at most $t$ are retained. A symmetric enclosure for the rest is added to the **constant** coefficient. This constant ball may represent a different remainder at every point. Addition, multiplication and positive linear combinations are valid pointwise. For $q^j h^i$ first expand $d^{2j}h^i$ around $d_c,h_c$. An upper bound for the omitted absolute mass is obtained by taking
$$
 (|d_c|+s_w+e_w)^{2j}(|h_c|+(s_w+e_w)/2)^i
$$
and subtracting the absolute mass of the kept terms calculated with the same half-widths, using outward arithmetic. Then substitute the two linear increments exactly as polynomials. The univariate maps use the binomial theorem in the same way. In products or substitutions bound each further discarded term by the absolute coefficient. For $\exp(c+xX+yY)$ use remainder bound $\exp(c+\gamma)\gamma^{t+1}/(t+1)!$ where $\gamma=|x|+|y|$.
* The default small-box calculation ($s_w+e_w\le 10^{-3}$) factors the mixed map for the odd channel. This reduces the number of columns needed in large ball matrix products. Put $w=s_w+e_w$, $U=(s_w X+e_w Y)/w$, $V=(e_w Y-s_w X)/w$ if $w>0$, and $U=V=0$ otherwise. In `Box.factored`, first map $h^k=(h_c+wU/2)^k$ to powers of $U$ through degree $t$ by the univariate rule, with remainder in the constant. Apply this map to the odd weights before multiplying by the moments. Next map $q^j U^i=(d_c+wV)^{2j}U^i$ by the same rule in $V$. Include the omitted $V$ powers in its degree-zero ball and bound each further term of total degree $>t$ by its absolute value, since $|U|,|V|\le1$. Finally expand the retained powers of the two linear forms. As in the direct version, the error variables can be fixed separately at each evaluation point. `--direct` uses the unfactored map everywhere.
* `positive.py` checks scalar positivity or a positive definite matrix with stored entries $(x,y,z)$ by $x,z>0$ and $4xz>y^2$. It first encloses all external terms of degree at least two by intervals and tests the affine part at the four corners. This suffices by convexity. For inconclusive rows, conversion to the tensor Bernstein basis uses $u^j=\sum_{i=0}^t \binom{i}{j}\binom{t}{j}^{-1} B_i^t(u)$ on $[0,1]$, with $X=2u-1$ and likewise for $Y$. Test each coefficient, optionally after de Casteljau subdivision. This suffices even for point-dependent interval errors, since the coefficient system incorporating those errors can be fixed at the point under test.
* For an exchanged-dimension half-line the entries just tested are the power coefficients. Sufficiency follows because all powers of the variable are nonnegative. Whenever some signs fail, recursively split the homogeneous polynomial $P(x,y)=\sum_i C_i x^i y^{m-i}$ into $P(z/2,1+z/2)$ and $P(1/2+z,1/2)$, both on $z\ge0$. The ratios cover the two halves $[0,1]$ and $[1,\infty)$. The two matrices in `positive.split` implement these substitutions by the binomial theorem. The depth caps cause rejection on exhaustion. For the state tail the rows are already Bernstein controls and are checked individually.

## 6. Projective scanning and coverage

**proved.** A row with a `wedge` field restricts the pair $(a,b)$ up to overall sign to nonnegative combinations $x u+y v$ of two independent rational vectors $u,v$. For (7) test $u^t M u,\ v^t M v,\ u^t M v$ separately. These three inequalities imply the desired one by expansion for all $x,y\ge0$. This implements the rank-one condition of KPSV Eq. (2.5) continuously, using linear functionals which may differ on different arcs. In particular, checking finitely many angles alone would be insufficient.

**computer-assisted (certified).** Each file in `certificates/` is a list of JSON records, one per line. `box` is $[s_{\min},s_{\max},e_{\min},e_{\max}]$ in integer units of $10^{-9}$. The integer `alpha` entries are in the order of §3. The fields `L,K,t` are respectively the largest Taylor order in (2), the individual-state energy threshold and the external polynomial order. A missing wedge means all directions.

For a direction $(1,r)$ in the cone of $u=(i,j),v=(k,l)$ up to sign it is necessary and sufficient that $(l-kr)(ir-j)\ge0$. The rule at vertical is $-ki\ge0$. Membership can only change at a finite endpoint or vertical. The verifier checks all endpoints and one interior representative between adjacent finite endpoints, both rays, and the vertical. If the pair is zero, any direction works. To check continuous coverage in the two dimensions, split the outer box minus the open inner rectangle into four **closed** slabs. Subdivide each slab in $s$ at every tile edge, then each resulting strip in $e$ at all edges of tiles covering that full $s$ interval. Test angle coverage by the tiles containing each resulting **closed** rectangle. This includes all internal seams, corners and the boundary of the enclosure. The same check can require coverage of just the exterior of a specified open ratio range.

**proved (OPE bounds).** The ratio check includes the vertical line. Because a vanishing pair satisfies every wedge condition, exclusion of the vertical also excludes $(a,b)=(0,0)$, hence $a\ne0$. Take $a>0$ by changing the sign of $\epsilon$ if necessary. To prove one of the two-sided bounds put $v=(a,b)^t$ and let $H$ be the full bracket in (4). For a target $c>0$ and unit coordinate vector $e_i$, use the identity
$$
 I+v^t H v
 = I(1-v_i^2/c^2)+v^t(H+I e_i e_i^t/c^2)v .                  \tag{8}
$$
The extra certificates require strict positivity of the shifted quadratic form on all nonzero vectors in their wedges, and the usual nonnegativity conditions for every other multiplet and all tails. The extra term is multiplied by $D_N(s)D_N(e)/(4R)^e$ to be in the units of (7). For $I>0$ this excludes $|v_i|\le c$, and for $I<0$ it excludes $|v_i|\ge c$. The strict inequality at $|v_i|=c$ follows from $v\ne0$. The ratio is positive, so the bounds also apply to $b$ without absolute values.

**computer-assisted (certified).** Each `ope` record is used only for the indicated bound. Its array is the coordinate (0 for $a$, 1 for $b$), required sign of $I$ and positive threshold as a rational string. The checker separates these rows from dimension and angle exclusions. It requires the cells for each bound to cover the entire remaining dimension rectangle and the closed surviving ratio interval. It recomputes (8) as part of the same positivity checks.


**proved (using a previously bounded magnitude).** Suppose $0<A_-\le a\le A_+$. For a nonzero pair and fixed $s,e$, write $r_b=b/a$. Then
$$
 I+v^t H v
 =a^2 (1,r_b)\big(H+a^{-2} I e_0 e_0^t\big)(1,r_b)^t .       \tag{9}
$$
Here $e_0=(1,0)^t$. For fixed direction the right side divided by $a^2$ is affine in $a^{-2}$. Consequently testing both matrices obtained at $A_-,A_+$ for strict wedge positivity suffices. The sign of $I$ itself is unrestricted in (9). For the finite matrices use (7) with precisely the identity shift used for coordinate 0 in (8) at the corresponding endpoint. The remaining terms are nonnegative as before.

**computer-assisted (certified), order of implications.** In the full check, the first cover excludes all points outside
$$
 (0.5181454,0.51815295)\times(1.41258,1.412673),\qquad
 1.45665<b/a<1.457035.
$$
On that closed rectangle and closed ratio interval, (8) gives $1.05183<a<1.051875$. The checker proves these first bounds using only records without `ends`. In particular no application of (9) participates. A record with `ends` supplies $[A_-,A_+]$ as two rational strings. The next cover admits just the original exclusions and records whose `ends` contain the entire first magnitude range. This proves
$$
 (0.518147,0.518151105)\times(1.412604,1.412649),\qquad
 1.456829<b/a<1.456933.
$$
Across these closed ranges, (8) now gives $1.051841<a<1.0518645$. The function `prerequisites` checks both covers and both pairs of magnitude inequalities in that order. Only now are the remaining `ends` records admitted, each covering at least this second magnitude range. The checker then tests the final dimension and ratio claims and verifies (8) across the final closed rectangle and ratio range for the four preliminary magnitude bounds $1.051841<a<1.0518645$ and $1.53239<b<1.53249$. Section 9 strengthens these using joint inequalities. Thus even when a conditional record excludes an entire rectangle of external dimensions it applies only after its prerequisites have been proved. The shorter proof uses neither (8) nor (9).

## 7. Checks independent of the search

**computer-assisted (certified) and numerical cross-checks.** The following finite tests are additional safeguards. The all-parameter proof uses §§1–6 and the saved integer certificates. A successful small test by itself would imply no exclusion. Commands, from the directory of this file, are `python3 audit_blocks.py` and `python3 audit_cert.py`. Their outputs are in `logs/`.

**computer-assisted (certified), separate full cover check.** The optional script `audit_cover.py` compares all 14 rational endpoints and the two percentages with the decimal statement in `result.json` and tests that conversion of every integer weight to a ball encloses that integer. For the geometry it sorts all rectangle endpoints globally in both coordinates. On each resulting closed cell it orients each arc by positive determinant. The slope increases as the direction turns counterclockwise. If necessary the interval splits at the vertical, giving the two rays in the ordinary slope coordinate. Merging these exact closed intervals gives an independent coverage test for the preliminary, intermediate and final enclosures. The independent partition has $128\times 182=23{,}296$ closed cells. It uses 266,639 integer coordinates, with at most 184 bits each excluding the sign. The script tests 11,904 ray decisions against linear solves, detects a $10^{-30}$ gap and rejects five damaged covers. This audit tests the input and geometry separately from positivity.

**computer-assisted (certified), second verifier.** A separate implementation in [alternate/](alternate/README.md) checks all 168 integer functionals of the shorter proof, with 6,729 groups of sign tests. It imports none of the primary checker or search modules. Its angular basis is ordinary powers of $\eta$ in (6), with a triangular solve and exact $\mathbb Q(\sqrt2)$ moments. It computes the Taylor weights with a differential equation and Fourier interpolation. It uses dyadic enclosures based on integers scaled by $2^{448}$, homogeneous polynomial subdivisions, and a global grid of closed rectangles with exact unions of slope intervals. It uses FLINT for integer and rational arithmetic and does not use Arb. The two checkers share the physical derivation, the input functionals, Python and FLINT. See the linked derivation for the second set of enclosure rules.

**computer-assisted (certified), refinement in integer arithmetic.** With `--refined` the separate calculation uses 222 functionals, with 9,864 groups of sign tests. It verifies
$$
\begin{aligned}
 [0.5,0.57]\times[0.5,3]&\longrightarrow
 (0.51811,0.518208)\times(1.41223,1.41316),\\
 &\qquad 1.445<b/a<1.469,\\
 &\qquad 1.05085<a<1.053,\qquad 1.52<b<1.545 .
\end{aligned}
$$
This covers the first two width thresholds of N5. It uses `mid` and `close` in addition to the shorter proof, and four magnitude rows in `alternate/magnitudes.jsonl`. It does not use the later stages of the main proof.

**proved (second calculation of the block).** Use the original $z$ radius $\zeta=|z|$ and $\xi=\Re z/\zeta$. For parameters $\alpha=-\Delta_{12}/2$, $\beta=\Delta_{34}/2$, substitute $\zeta^E P_j(\xi)$ in the Casimir before passing to $\rho$. Compared with [HR, Eqs. (2.23)–(2.28)](https://arxiv.org/pdf/1303.1111v2), the extra operator from [HOR, Eq. (2.7)](https://arxiv.org/pdf/1305.1321v3) in twice the Casimir is
$$
 -2(\alpha+\beta)\zeta\,(\xi\zeta\partial_\zeta-(1-\xi^2)\partial_\xi)
 -4\alpha\beta\zeta\,\xi.
$$
Moving the degree-raising terms to the right gives two coefficients, to spins $j+1$ and $j-1$ respectively,
$$
 \frac{j+1}{2j+1}(E+j+2\alpha)(E+j+2\beta),
 \qquad
 \frac{j}{2j+1}(E-j-1+2\alpha)(E-j-1+2\beta).
$$
These suffice for the independent nearest-level recurrence, dividing by the Casimir difference. For the alternating case take $(\alpha,\beta)=(d/2,-d/2)$ and suppress the overall $(-1)^\ell$. For the reflected case take $(-d/2,-d/2)$, converting $G$ to $H$ by multiplying by $(V/W_0)^d$. Substitute $\zeta=4r/V$, $\xi=((1+r^2)\eta+2r)/V$ and cancel $(4r)^\Delta$. The coefficients of $r^n$ are polynomials of degree at most $n+\ell$ in $\eta$. This follows from the spin support and the fact that each additional order of the expansions of $V^t,W_0^t$ increases the available angular degree by at most one.

**computer-assisted (certified), finite comparisons.** The script `audit_blocks.py` prints six rational triples. For each triple, comparison through level 10 at $11+\ell$ distinct rational angles gives exact equality for both orderings. This includes a spin-2 primary just above the conservation threshold. The code also finds the fixed-$q$ free scalar coefficients $B_{n,j}=\mathbf1_{j=n}$ through level 14, as expected from the generating function $1/\sqrt{1-2r\eta+r^2}$. For four fundamental free scalars, Wick contraction gives $H-1=4r(1/V+1/W_0)$. Fitting the spin-$\ell$ coefficient at $\eta=1$ and the first energy $\ell+1$ for each even $\ell$ determines the conserved-multiplet weights recursively, with $\ell=0$ denoting the scalar of dimension 1. The script checks the corresponding angular identity through energy 14. These tests use the free theory only as a block calibration. It has additional relevant scalars.

**numerical.** The Taylor kernel test uses direct composition of $\rho(z)$ with the Fourier decomposition of $P_j(\cosh y)$ from the coefficient of $t^j$ in $(1-te^y)^{-1/2}(1-te^{-y})^{-1/2}$. It compares 210 coefficient balls through order 11, checking overlap and small differences. The mixed Wick test uses $\phi$ and $:\!\phi^2\!:/\sqrt 2$, enumerating contractions directly at five complex or real $z$ values. It checks mixed crossing, the factor in $H_{1122}=1+8r(1/V+1/W_0)$ and the reversal sign. For one saved functional, a separate state-by-state computation checks the applied identity, the light matrix, both OPE shifts, regular scalar and spinning multiplets, and tail samples using the direct Taylor kernels. The quadratic-form identity (8) is checked in physical units, including the factor $(4R)^e$ on the stripped light terms.

**computer-assisted (certified), finite checks.** The audit tests rational monomials against the tail Bernstein transform, and interval enclosures against direct rational substitutions, including 2,688 mixed entries for each of the two evaluation maps. A further check in `audit_bounds.py` tests the bound (5) and the shortening divisors at 16,104 choices of energy and spin, covers 23,552 tail cases and checks 47,500 matrix contractions with complex pair amplitudes. It also tests 11,904 projective membership decisions against linear solves and 2,304 instances of (8). Negative controls include a determinant negative only in the interior, a quadratic negative on a narrow subinterval of a half-line, two positive wedge endpoints with a negative middle term, a missing layer, a one-unit coverage hole, reversed functional sign and the zero functional. The scripts require rejection of these controls.

**computer-assisted (certified), independent symbolic tests.** Additional short tests in this directory exercise the steps that relate physical normalizations and differential equations to the polynomial calculation.

* `audit_operator.py` uses SymPy rational functions. It checks all distance powers in the crossing equations, and computes the change of variables in the Casimir directly. Put $\rho=rt,\ \bar\rho=r/t$, $\eta=(t+t^{-1})/2$. Test on $r^x t^y$ with $x,y$ indeterminate, which determines every differential coefficient. In the reflected ordering the gauge multiplier for $G$ is $v^{d/2}$ and both HOR parameters are $-d/2$. In the alternating ordering there is no gauge multiplier and the parameters are $d/2,-d/2$. For example with $A=rt$, one has $z\partial_z=(1+A)(r\partial_r+t\partial_t)/(2(1-A))$. The script finds both transformed operators and checks the polynomial multipliers in `radial.py`, including the maximum shift of eight.
* `audit_kernel.py` tests the entries of (2) against a different calculation over $\mathbb Q(\sqrt2)$. The comparison covers **every** order $L$ used anywhere in the submitted functionals, including the smaller proofs, with 43,767,712 entries in total of which 6,479,490 are nonzero. The counts at $L=33,37,43,49$ are respectively 3,183,624, 5,487,200, 11,265,584 and 21,125,000. See the logs `logs/kernel7.log` through `logs/kernel49.log`. For the one-variable factor $F=(1-x)^p\exp(v g(x)/\sqrt2)$, solve $(1-x)F'=(-p+v\sqrt{1-x}/(1+x))F$ coefficient by coefficient. Here $v=(E\pm m)/\sqrt2$. Interpolate each angular moment of order $2k$ in $J$ from the Fourier rule above at $j=0,\ldots,k$. Its degree is at most $k$ by §3. After combining the factors, each term with odd power of $E$ has a single $\sqrt2$ and the others are rational. Comparing by squaring rational endpoints with sign checks confirms that every exact entry is in its ball.
* `audit_residues.py` checks the two residue identities in §4 as polynomials in $q$ for all spins at the indicated levels in `logs/audit_residues.log`. It also checks the reduced scalar denominator and residue quotient of the actual edge functional by summing individual states. For this comparison the residue quotient at the edge equals $\tfrac43 D_N'(0)R^2$ times the stripped odd functional for the shifted scalar $\Delta=5/2$ through level $N-2$. At $s=1/2,e=1$ the short scalar is tested using $W_0^{-1/2}=\sum_{n\ge0} r^nP_n(\eta)$ after removal of the leading power. Substitution of $r^{1/2}W_0^{-1/2}$ in (6) at $q=1/4$ gives zero, and the spin-zero level-two coefficient vanishes. These facts and uniqueness give the short solution.
* `audit_wick.py` computes the five orderings $1111,1122,2222,2112,1212$ for normalized Wick powers $1=\phi,2={:}\phi^2{:}/\sqrt2$. For a contraction graph with degrees $m_i$ and edge multiplicities $n_{ij}$ the weight is $\sqrt{\prod_i m_i!}/\prod_{i<j} n_{ij}!$ by pairing the labelled fields and dividing by their normalizations. Multiply by the corresponding propagators $|x_{ij}|^{-n_{ij}}$ and strip the two pair powers. Expand in $r$ with rational polynomial coefficients in $\eta$. At the lowest remaining energy read the primary weights from the Legendre expansion and subtract their descendants. Repeating this through energy 14 in the even sector and $29/2$ in the odd sector checks the Gram determinants, signs and ordering reversal. The even Gram entries (two diagonals with the ordinary off-diagonal between them) are $(2,4,8)$ for the light scalar and $(1/4,1/2,1)$ for the stress tensor in (1). The odd scalar squares at $1/2$ and $3/2$ are 2 and 3. This example has extra relevant primaries, including the latter scalar, and serves only to test the calculation.

**computer-assisted (certified), magnitude prerequisites.** The optional `audit_stages.py` checks (9) at 972 rational combinations, including both signs of the identity and both magnitude endpoints. It requires rejection when a supporting magnitude is removed, when ordinary direction bounds are absent or when a conditional record uses too narrow an interval. It also compares the shift called through (8) and (9) on a small mixed tile.

### Independent integer check of the infinite tails

**proved (alternative sign test).** There is also a check of the entire tail on every submitted functional that needs no Taylor truncation in the external dimensions. Use the separate differential equation and Fourier interpolation of `alternate/equations.py` described above. In (3), the coefficient of $E^a J^b$ is a rational polynomial in a single external power $p=s,e$ or $h$, times $\sqrt 2$ if $a$ is odd. Each such polynomial has degree at most $L$. Form the five entries $A_s,C_h+F_h,B_e,C_h-F_h+D_h,C_h-F_h-D_h$ or just $A_s$ in the pure case. Clear a common positive denominator across all their coefficients.

Write $n=a+2b$ and $m=\lfloor L/2\rfloor$. Using $u_0,t_0$ from §3, expand the transformed monomial by multiplying by $(u_0+(1-u_0))^n(t_0+(1-t_0))^{m-b}$. At the index $i,j$ of $(1-u_0)^i u_0^{L-i}(1-t_0)^j t_0^{m-j}$ this gives
$$
 K^n\binom{n}{i}\binom{m-b}{j}.
$$
In particular there is no need for normalizing by the binomial coefficients of degree $L,m$. The basis elements are nonnegative. For each control, write $p=(c+w X)/d$, $|X|\le1$, using the exact range of the relevant external power on a rectangle and the same $d>0$ for every entry. Express $d^L p^k$ with the integer coefficients $d^{L-k}\binom{k}{l}c^{k-l}w^l$. This gives a polynomial with coefficients $a_l+b_l\sqrt2$ for integers $a_l,b_l$.

Take $U=2^{256}$ and check $Q^2<2U^2<(Q+1)^2$ with integers. An enclosure of $U$ times the polynomial has center $Ua_0+Qb_0$ and radius
$$
 \sum_l |b_l| + \sum_{l>0}|Ua_l+Q b_l|.
$$
This follows by the triangle inequality. Use the lower endpoints for the scalar tests and diagonal entries, and the largest absolute endpoint for the doubled off-diagonal entry in the determinant test. If any control requires a smaller domain, split the longer side of the rectangle and require success on both halves, refining just the outstanding controls. Thus even though the three even-sector entries use different external powers, the test is sufficient pointwise. Only the angular and derivative formulas, the domains and the integer functionals are needed here. The finite multiplet checks in §§4–6 are still required.

**computer-assisted (certified).** The command `python3 audit_tail.py` passes on all 1,086 records for §§1–15, with 1,011,690 initial matrix or scalar controls. These include both signs of the odd state tail. The check used 877 splits and reached depth 10. The output is `logs/independent-tail.log`. For the 235 new vectors of §16 run `python3 audit_tail.py --stability`. This passes with another 111,714 controls and 201 splits to depth 13 (`logs/tail-stability.log`). The script also tests the homogeneous expansion at 4 pairs of variables including endpoints, tests a positive polynomial requiring subdivision, and rejects a negative scalar and an indefinite two-by-two matrix in its test cases.

### Closing a crossing sum with an independent absolute tail

**proved (calibration).** As a check on the infinite-state argument, evaluate the *saved* mixed functionals on a family of explicit Wick crossing solutions. Use covariance $|x|^{-2s}$ and $\epsilon={:}\phi^2{:}/\sqrt2$ with $\sigma=\phi$. Wick contraction is permutation covariant, so (4) applied to the complete system must vanish. These functions have extra relevant primaries. For general $s$ this test of crossing does not require a stress tensor. Define $H_p$ by
$$
\begin{aligned}
 H_1&=2W_0^{-s}, & H_2&=V^{-2s}+W_0^{-2s},\\
 H_3&=W_0^{-3s}+2V^{-2s} W_0^{-s},&
 H_4&=V^{-4s}+W_0^{-4s}+4(VW_0)^{-2s}.
\end{aligned}
$$
Each carries $(4r)^{ps}$. The even Gram contributions are $H_2(1,2)^t(1,2)$ and $H_4$ in the $\epsilon\epsilon$ entry, plus the identity. The reflected odd leg contains $H_1,H_3$, and the alternating leg changes $\eta$ to $-\eta$. To see this, group the normalized graphs above by the number $p$ of edges between pairs. Their pair lengths yield $(4r)^{ps}$ and the cross distances yield $V^{-as}W_0^{-bs}$ with $a+b=p$. Equivalently a component with $p$ lines has $p$ fields left after the internal contractions.

**proved (separate bound for this test).** For $s\in[1/2,0.59]$, the sum of the absolute Fourier coefficients at radial order $n$ of one such graph, before its multiplicity, is at most $\binom{n+4}{4}$. Indeed $V,W_0$ factor as $(1\pm r t)(1\pm r/t)$ with $\eta=(t+t^{-1})/2$. Taking absolute binomial series gives $(1-r)^{-2ps}$, majorized by $(1-r)^{-5}$. The frequencies satisfy $|m|\le n$. The coefficients of $g$ in §3 obey $|[x^i]g|\le 2/i$ for $i>0$ by the alternating sum for $g'$ with decreasing binomial coefficients. For $E=n+ps$ each of the two one-variable factors in (2) for frequency $m$ is majorized by $(1-x)^{-(2n+8)}$, since $E+|m|\le2n+3$ and the external power is below 2. Also $R<7/40$, $4R<1$. Thus the absolute contribution after order $N$ is bounded by
$$
 14\|\alpha\|_1 \sum_{n>N}(7/40)^n {n+4\choose4}(2n+8+L)^L .
$$
The largest total graph multiplicity multiplying any one derivative list is 14, from $4H_2+H_4$. For $C,F$ the sum from both legs is $4+5$. The consecutive-term ratio decreases with $n$, giving a geometric bound from the first omitted term.

**computer-assisted (certified), checks.** The script `audit_generalized.py` sums through $N=120$ using the graph expansions, applying powers of the angular operator $(\eta^2-1)\partial_\eta^2+2\eta\partial_\eta$ at 1 for the $J$ moments. It tests $s=1/2,0.518149,0.55,0.575,0.5875$ with $e=2s$. For each of the five functionals the residual has absolute value below the independent tail bound, itself below $10^{-24} I$. Omitting pair reversal fails this check in all five cases. The sums restricted to $n<K$ are negative, and every nonzero radial layer tested at $K\le n\le120$ contributes positively. The **finite** contributions through level $K-1$ of the normalized Wick cubes and fourth powers, calculated via (1) with squares 3 and 6 from $H_3(0),H_4(0)$, are both negative and sum to less than $-I$ in each case. This locates terms that escape the positivity conditions because their dimensions $3s,4s$ are below 3. The interval results appear in `logs/audit_generalized.log`.

### Exact test through the retained levels

**proved (Fourier transformation).** The nearest-level recurrence in $z$ also gives a fast independent test at much higher levels. Use the two external differences as above, with leading sign of the spin-$\ell$ partial wave set to $+1$ in each ordering. Write the Legendre polynomial of degree $j$ as a Fourier series with
$$
  c_{j,2k-j}=4^{-j}\binom{2k}{k}\binom{2j-2k}{j-k}
$$
as in the Taylor test. At order $n$ in $\zeta$ accumulate its Fourier coefficient of frequency $m$, multiplied by $4^n$, in an array $Z$ at indices $a=(n+\ell+m)/2$, $b=(n+\ell-m)/2$. These are nonnegative integers. Set $p=d$ for the reflected and $p=0$ for the alternating wave. Define
$$
 T_{ia}=[X^{i-a}](1+X)^{-\Delta-2a+\ell+p}(1-X)^{-p}.
$$
After transforming to $H$ and dividing out $(4r)^\Delta$, the Fourier array of the radial series is exactly $TZT^t$, through order $N$. Indeed this follows by applying $z=4\rho/(1+\rho)^2$ to the holomorphic factor $z^{(\Delta+n+m)/2}$ and similarly to the other factor, including the multiplier $(V/W_0)^p$. Terms at order greater than $N$ cannot contribute below that order. At each level this array determines the Legendre coefficients by a triangular solve, since $c_{j,j}>0$.

For short spin-$\ell$ exchange with $d=0$, the lowering coefficient at the first level of the $z$ recurrence has numerator proportional to $(\Delta-\ell-1)^2$. For scalar exchange at fixed $d=1/2$ the level-two lowering numerator includes the level-one coefficient. That coefficient vanishes at $\Delta=1/2$ in both orderings, and the lowering step supplies at least one additional vanishing factor in the alternating ordering. In the reflected ordering the level-one coefficient already has a double zero. Thus both special divisions give zero by continuation.

**computer-assisted (certified).** The optional script `audit_fourier.py` performs the two transformations over the rationals and checks that they differ by $(-1)^n$ at every retained level. It reconstructs the spins, checks nonnegative reflected coefficients, and forms the plain and signed moment sums of §5 directly over $\mathbb Q(\sqrt 2)$. The script compares those exact numbers with the actual interval tables after substitution of the chosen $\Delta$ and $d$. This includes the scalar shift to the half-line starting at 3 and, with `--short`, the fixed-difference limits of the cleared denominators. At $L=7,K=14$ it checks both the states themselves and 440 moments, including the short cases. At $L=37,K=55$ the comparison passed for 6,080 moments, including scalar sums through level 54. With shortening tests the comparison passed for 9,108 moments at $L=43,K=63$ and 11,700 at $L=49,K=69$. The inputs are in `logs/fourier37.log`, `logs/fourier43.log` and `logs/fourier49.log`. These checks of finite tables do not replace the uniform sign proof.

### Tests in the original normalization

**computer-assisted (certified), finite tests only.** The optional script `audit_physical.py` uses this Fourier reconstruction for the states and the separate Taylor calculation of the integer verifier for the functional. It tests (4), (8), (9) and the stress test of §11 directly in physical units, before clearing any Casimir denominator. It uses exact $\mathbb Q(\sqrt2)$ arithmetic for each contraction up to the overall positive factor $(4R)^\Delta$. For the light fields this factor is restored by inverting the positive dyadic interval for $(4R)^{-\Delta}$ from the integer verifier. For the stress tensor use $(12-8\sqrt2)^3$. To enclose $a+b\sqrt2$, take $N$ a power of two with $N\ge 2^{480}\max(1,|b|)$, and verify $k^2<2N^2<(k+1)^2$ by integer arithmetic. Substitution of $[k/N,(k+1)/N]$ encloses the number with absolute width at most $2^{-480}$. All subsequent products use the minimum and maximum of the four endpoint products.

This passed at the midpoint and all four corners for the order-43 stress and four magnitude functionals and the first two order-49 joint functionals. The midpoint test also includes regular even exchanges $(\ell,\Delta)=(0,3),(2,3),(6,17/2)$, odd exchanges $(0,3),(1,2001/1000),(2,13/4)$ and nine state-tail sign tests at $E=K$ with $J=0,1,K^2$. The results are in `logs/physical.log` with smaller examples in `logs/physical-small.log`. The full interval tests of §§3–6 remain essential.

**computer-assisted (certified), all main rows at test points.** In `audit_points.py` the separate reconstruction also passes on **each** of the 572 dimension, ratio and magnitude rows. This tests 572 midpoints and 2,288 corners, counting repeated locations, plus the interior of one edge at $(s,e)=(1/2,1)$. The log is `logs/points.log`. At the midpoint the 517 mixed rows receive the preceding six multiplet and nine state tests. The 55 pure rows receive three even multiplet tests and three even state tests. Each midpoint and corner gets the applicable identity and light tests. On the edge $s=1/2$ of a mixed tile at $e\ne1$, only the identity and the $b^2$ entry are needed since $a=0$. At $s=1/2,e=1$ the scalar shortening rule is applied. On a pure tile at $e=1/2$ only the identity needs to be tested in place of the identity and light contribution. These are finite checks on the translation of physical values and coefficients, separate from the full sign proof. The same test on the 405 dimension and magnitude rows for the two alternative scalar thresholds of §14 passes on 405 midpoints, 1,620 corners and two additional shortening cases. See `logs/points-variants.log`.

**computer-assisted (certified), every retained regular spin at two sample dimensions.** A second check of the same 572 rows is in `audit_spins.py`. For each row it computes the retained contributions at each spin used by that row in the regular spectrum. All contractions and determinant signs use exact $\mathbb Q(\sqrt2)$ arithmetic and the separate $z$ recurrence. For even charge use the external midpoint and the two dimensions $3,23/6$ for spin zero or $\ell+1,\ell+28/27$ for positive spin. For odd charge use $3,16/3$ for spin zero or $\ell+101/100,\ell+31/16$ for positive spin. Odd rows can share a recurrence when they have a common feasible $e-s$. For each such group the code chooses a rational difference in the intersection and then the midpoint of each row's compatible $s$ interval. The 11,207 even and 20,641 odd spin tests at two dimensions each give 63,696 successful comparisons in `logs/audit_spins.log`. This finite test of the sign and normalization conventions is independent of the polynomial half-line argument. For §14, with the first scalar dimension changed to the applicable threshold, 40,218 such tests pass on the 405 dimension and magnitude rows. For the 235 additional rows of §16 there are 20,848 more successful tests. See `logs/spins-threshold.log` and `logs/spins-stability.log`.

**computer-assisted (certified), remaining spin checks.** For 109 further rows of §§1–15, including the spectral, joint and optional lower-order calculations, the same check gives 12,524 tests. For a spin with a deleted interval take the greatest upper endpoint of the intervals in the group for that charge and spin, and also that endpoint plus $1/17$. This keeps both tested dimensions in the regular spectrum. The last 39 new rows of §16 add 3,606 tests. In total the five sets of finite checks cover 1,360 records with 140,892 comparisons. See `logs/spins-supplement.log` and `logs/spins-strip.log`.

**computer-assisted (certified), oblique cuts.** The script `projection/audit_cuts.py` tests an exact boundary point on each of the nine affine cuts of §9 and 267 grid points on their excluded sides. In normalized coordinates, for $c+g\cdot X=0$ take $X_i=-c\,\mathrm{sgn}(g_i)/\sum_j|g_j|$ and check membership in the cube. For the grid use all points of $\{-1,0,1\}^4$ where $c+g\cdot X\ge0$. At each such point require strict positivity in physical units of the retained expression $uI+(1,r)H(1,r)^t$, recomputed by the separate normalization test above. This also passes for the order-15 example at seven boundary and 198 grid points. See `logs/cuts-full.log` and `logs/cuts-quick.log`.

### Direct check from the conformal algebra

**proved (third construction of low levels).** There is a check of (1) that does not use a differential equation for a block. It starts at the level of individual translation descendants. For the group action and adjoint see [Rychkov, Eqs. (1.48), (2.29)–(2.34), (3.40)–(3.45), (3.62)](https://arxiv.org/pdf/1601.05000v2), with the real commutator conventions of §4.

Encode the primary spin by harmonic polynomials $h(y)$ homogeneous of degree $\ell$ in three variables. Give them the inner product $h(\partial_y)g(y)/\ell!$ and rotations $M^y_{ij}=y_i\partial_{y_j}-y_j\partial_{y_i}$. A basis is given by harmonic extension of each degree-$\ell$ monomial having power zero or one in $y_3$. The Laplace equation fixes all the higher powers recursively. Multiplication by $p_i$ encodes $P_i$. On these polynomials take
$$
 K_i=2(\Delta+p\cdot\partial_p)\partial_{p_i}
      -p_i\partial_p^2-2\sum_j M^y_{ij}\partial_{p_j}.
$$
It annihilates the primaries and its commutator with $p_j$ is $2\delta_{ij}(\Delta+p\cdot\partial_p)-2(M^p_{ij}+M^y_{ij})$, as required. This determines its action on every monomial. Now $P_i^\dagger=K_i$ determines the level-$n$ Gram matrix $G_n$ from $G_{n-1}$. The code checks that all choices of the translation removed from a monomial give the same answer.

For a pair of external weights $d_1,d_2$ let $\delta=d_2-d_1$ and use points $-m,m$ for a unit vector $m$. By translation, scaling and rotation covariance the amplitude into a primary bra at infinity from points $x,y$ is proportional to $|y-x|^{\Delta-d_1-d_2-\ell}h(y-x)$. Normalize the common factor so that the amplitude at $-m,m$ is $h(m)$. To generate all the descendant amplitudes act on both insertions by $\exp(v\cdot K)$. The finite map and its local scale are
$$
 f_v(x)=\frac{x-v|x|^2}{D_v(x)},\qquad D_v(x)=1-2v\cdot x+|v|^2 |x|^2,\qquad b_v(x)=1/D_v(x).
$$
This map follows by an inversion, a translation by $-v$ and another inversion. The two inversions together implement a transformation in the connected group. Use $|f_v(y)-f_v(x)|^2=|y-x|^2/(D_v(x)D_v(y))$ and multiply by $b_v(x)^{d_1}b_v(y)^{d_2}$. Substitution gives the generating function
$$
 D_v(-m)^{-(\Delta+\ell-\delta)/2}
 D_v(m)^{-(\Delta+\ell+\delta)/2}
 h\big((1+|v|^2)m-2(v\cdot m)v\big).
$$
The coefficient of $v^\alpha$ times $\alpha!$ is the matrix element into the descendant $p^\alpha h$. The resulting vector for $|\alpha|=n$ is denoted $z_n(m)$. Interchanging the direction $m\to-m$ multiplies this vector by $(-1)^{\ell+n}$. It also amounts to reversing $\delta$ and multiplying by $(-1)^\ell$.

**computer-assisted (certified).** In `audit_gram.py`, solve $G_n w=z_n(m)$ on the quotient by the null space. Select independent columns, solve on the corresponding nonsingular principal submatrix and check the solution on *all* rows. The overlap $z_n(m')^t w$, divided by the primary overlap at coinciding directions, agrees exactly with $\sum_j B_{nj}P_j(m\cdot m')$ from §4 at $q=\delta^2$. The nine sets of inputs and the checked levels and ranks are in `logs/audit_gram.log`. They include nonzero differences at spinning exchange, the free scalar at $|\delta|=1/2$ and conserved spins one and two at $\delta=0$. With $N$ the highest tested level the directions are $(2t,0,1-t^2)/(1+t^2)$ for $t=k/(\ell+N+1)$ and $0\le k\le\ell+N$. Already against the pole direction these give enough distinct inner products for equality of the angular polynomials of degree at most $\ell+N$. Indeed each amplitude above is polynomial of degree at most $\ell+n$ in $m$ at level $n$, and the contracted overlap is rotation invariant. All pairs are tested. Four further inputs where the coupling is forbidden fail the full Gram system as expected. This is an independent finite test of the spin signs, normalization and treatment of null states.

## 8. Comparison and provenance

**computer-assisted (certified), as reported by the cited authors.** The nearest certified dimension results I located through the freeze date used the single-correlator setup with a gap to the next spin-2 operator at $11/2$.

* [Reehorst, Theorem 2, Eq. (8.3)](https://arxiv.org/pdf/2610.20701v1) starts at $s\in[0.505,0.5405]$ and obtains $(0.5055,0.540)\times(1.23,1.55)$. I read the single-correlator theorem, the endpoint discussion in Appendix F and the work on mixed inputs in §10, Lemmas 11–13 and Appendix G. In particular, the latter give tools for handling unequal external dimensions. Here the radial-state sign test avoids a separate geometric growth estimate on the mixed coefficients.
* [Physics Commons #6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652), [pinned proof, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md), starts at $s\in[0.5005,1.1]$ and gives $(0.5095,0.526)\times(1.26,1.48)$ with that gap. Its upper input extends farther than mine.
* [Physics Commons #4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312), [pinned proof, Theorems 2 and 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md), gives $43/50<a^2<79/50$ without the spin-2 gap conditional on the dimensions already lying in Reehorst's closed inner box. Theorem 3 uses the gap for a sharper result starting in a larger box. This is relevant prior work on interval verification and two-sided OPE bounds.

I read the two supplied issue texts and their pinned mathematical arguments, and inspected part of the #6652 verifier. I did not rerun those projects. No data, conclusion or code from their certificates is required here. The present derivation uses the combination of light exchanges in KPSV, the Casimir and radial expansions in the sources above, and continuous covering by functionals as in the earlier certified work.

**numerical.** For the same external scalars, see [KPSV, Fig. 1, Eqs. (3.1)–(3.5) and Appendix A](https://arxiv.org/pdf/1603.04436v1), with the OPE-angle scan, and the earlier two-scalar mixed study [KPS, §5](https://arxiv.org/pdf/1406.4858v1). For a close comparison without external spinning operators, KPSV report $s=0.5181489(10)$ and $e=1.412625(10)$ at $\Lambda=43$. The quoted errors there characterize a numerically mapped island. [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2), including external $T$ at $\Lambda=43$, gives the reference values $0.518148806(24)$, $1.41262528(29)$, $1.05185373(11)$ and $1.53244304(58)$ in the order $s,e,a,b$. The strongest nearby numerical precision I located is [Chang et al., arXiv:2612.29505v1, Tables 1 and 3](https://arxiv.org/pdf/2612.29505v1) at $\Lambda=51$, including $s=0.5181488023(33)$ with additional gaps. These numbers are useful for choosing where to spend search time. They are not assumptions of the proof.

**numerical and heuristic (other related work).** [Reehorst, Eq. (6.1) and Table 5](https://arxiv.org/pdf/2610.40764v1) uses the same spectrum in a study of solver stability. In particular, the discussion of shared prefactors in §9 motivates care with endpoint zeros. Here a spurious spinning prefactor at the unitarity bound in the equal-pair sector is divided out by an exact polynomial identity. No twist gap or convergence guarantee for the search is used. I also checked the scope of [Hexagon 2612.02399v2, Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2) and [Wang, Hexagon 2612.02303v2, Theorem A](https://hexagonmath.org/pdf/2612.02303v2), which concern the scaling limit and lattice decay. I have not verified those proposed proofs. Neither statement is used here.

**numerical (literature search).** The search through 25 December 2026 included arXiv, journal records, GitHub, the [Physics Commons collection](https://openrsi.foundation/openrsi-physics/ising-3d/), hexagonmath.org and Zenodo searches. Access to [Reehorst's Zenodo data](https://doi.org/10.5281/zenodo.21708207) and the [Shmalo deposit discussed in #6652](https://doi.org/10.5281/zenodo.25572019) was limited, so I make no claim to have checked their files. No priority claim is needed.

## 9. How to check or reproduce the result

**computer-assisted (certified).** From this directory on Linux with Python 3.10 and python-flint 0.9.0, the principal command is

```sh
python3 verify.py --workers 8
```

Install the dependency, if needed, with `python3 -m pip install -r requirements.txt`. The checker uses standard Python integers and fractions, FLINT rational polynomials and Arb balls. For the rectangle the main check uses `verify.py`, `certify.py`, `basis.py`, `radial.py`, `sharing.py`, `tiles.py`, `positive.py` and, for §13, `multiplicity.py`. The default full run also reads `extras.py`, `ward.py`, `quick.py` and the joint-bound code in `projection/`, including the additional rows in `projection/full.jsonl`. The other data are the specified files in `certificates/` and, for §13 only, `multiplicity.jsonl`. The numerical optimizer, its caches and all external sources can be removed for verification. No random choice, network request, approximate stopping criterion or stored positivity summary enters the check. The clock is used to report elapsed times.

The independent checker first validates the integer data and tests the covers and decimal reference inclusion. It then constructs the analytic tables from the equations, starting at the primary in every sector. For smaller orders each worker checks all spins of a tile. For $L\ge21$ the default parallel run builds disjoint groups of spins and checks every tile on every group. The group containing spin zero also checks the identity, both light fields and the infinite tails. The parent checks the complete spin list, tile identifiers and count of positivity tests against the expected counts. For example an interior mixed tile with a wedge and no `ends` has $4+3+\lfloor K/2\rfloor+(K-1)$ groups, for the identity and three tails, three light tests, regular even spins and regular odd spins. With `ends`, replace the single identity and three light tests by six combined tests. A failure propagates as an exception. Require normal exit and the final `VERIFIED` line. `--by-tile` disables splitting by spin. `--workers 1` runs serially. The format check `python3 check.py submission` in the parent directory does no mathematical verification.

**computer-assisted (certified), checking the shared calculation.** Use `--audit` in the full parallel run for a separate recurrence check of the moment arrays at $\ell=0,1,2,\lfloor K/3\rfloor,K-2$ at every shared order. These tests use the two orderings and include the shortened representations, as in §7. The smaller `audit_sharing.py` compares the two methods of forming moments across several distinct cutoffs, including two with the same $K$ and different $L$. The option `--extras` checks the additional affine inequalities and stress bound on the same spin groups as the main functionals. For the stress check, spins 0 and 2 are placed in a common group. The parent separately totals and validates the proofs for the extra functionals. The smaller `audit_extras.py` checks this aggregation against the standalone computations. The default full parallel check uses `--extras` automatically. For just the rectangle and OPE bounds use `--rectangle`. The serial, `--by-tile` and `--direct` variants also omit the joint and stress bounds. The optional `--windows` adds §15. The `--audit` Fourier comparisons are independent checks.

**computer-assisted (certified), order 15.** A separate short option, `python3 quick.py`, uses the same direct Taylor map and only $L\le15,K\le28$. Using rows from `outer`, `edge`, `wide` and `inner` together with `certificates/quick.jsonl`, the 134-row calculation gives
$$
\begin{aligned}
 [0.5,0.5625]\times[0.5,3] &\longrightarrow (0.5176625,0.5192325)\times(1.406,1.421) &&\text{before scanning},\\
 &\longrightarrow (0.51793,0.51864)\times(1.409,1.417) &&\text{with scanning},\\
 &\qquad 1.437<b/a<1.477,\\
 &\qquad 1.049<a<1.055, \qquad 1.513<b<1.552 .
\end{aligned}
$$
This suffices for the three requested rungs, with scanned width $0.00071$. Its last four records use (8). There are no `ends` records. The input selection and all coverage checks are in `quick.py`. The main and `--core` proofs do not read the extra data.

**computer-assisted (certified), correlated enclosure.** After `quick.py`, seven additional order-15 functionals in [the projection supplement](projection/README.md) give a hexagon of area at most $35.61\%$ of the order-15 rectangle. The supplementary command is `python3 projection/enclose.py --quick --workers 2`. Each functional gives an affine necessary inequality on the joint coordinates $(s,e,b/a,1/a^2)$ by keeping the identity and light terms together. The half-spaces are intersected over the rationals and the result is projected onto the dimension plane. This example illustrates the additional information lost by quoting coordinate intervals alone.

### The joint enclosure in the full calculation

**proved.** The extra cuts give a bound on the area of the island in addition to the separate coordinate bounds. Work on the closed ranges supplied by §§1–6. Write $r=b/a$ and $u=1/a^2$ in this argument. For a new functional check all regular multiplet and state-tail signs, including the tails of the two light multiplets. Denote the entries in (7) by $x,y,z$, with $y$ doubled, and put $I_*=I D_N(s)D_N(e)/(4R)^e$. From (4), on dividing by $a^2$ and clearing as in (7), the retained light part and identity satisfy
$$
 x+yr+zr^2+I_*u\le0 .
$$
No independent sign condition is needed on these four terms. For each row take an affine lower bound on this expression times a positive scale. The full checker certifies it using tensor Bernstein controls in all four coordinates, with degrees $t,t,2,1$. The controls in $r$ use the same three pairings as the wedge test. The scale and slopes chosen using a central gradient need not be accurate. The constant term is chosen strictly below the smallest certified lower endpoint after subtraction of the linear part.

Writing $[l,H]$ for the ratio range, $m=(l+H)/2$ and $[p,q]$ for the range of $b$, add the two affine consequences
$$
 p^2u\le(l+H)r-lH,\qquad 2mr-m^2\le q^2u .
$$
Indeed $2mr-m^2\le r^2=b^2u\le (l+H)r-lH$. Intersect these half-spaces with the four-dimensional box. All true data lie in the resulting polytope. Project its vertices to the dimension plane and take the convex hull. The same polygon is obtained by eliminating the last two variables and clipping the dimension rectangle. For each edge the checker finds nonnegative weights combining the input constraints into the supporting inequality. Each vertex has a feasible lift. The derivation, including how the controls and the witnesses are obtained, is in [the projection supplement](projection/README.md).

**computer-assisted (certified).** The main rectangle and OPE proof has 572 integer functionals, 198 with projective arcs, at 11 distinct orders through $L=49$ and $K=69$. It verifies 35,060 groups of signs. Another 9 functionals yield 9 joint inequalities. Including the prior coordinate and magnitude bounds gives 50 vertices in four dimensions and a projected polygon with 12 edges. Its area is less than $26.2541\%$ of the scanned rectangle. The decimal reference point lies strictly inside. Additional implications, using outward rounding, are
$$
\begin{aligned}
 -3.25072239682&\le e-9s\le -3.2507113481,\\
 0.33857219077&\le s-0.156e+0.028r\le 0.33857264216,\\
 1.05184295094&\le a\le 1.05186280189.
\end{aligned}
$$
The last line follows by taking the inverse square roots of the extreme $u$ values, verified by integer comparisons. The bounds on $a$ used to construct the box and verify the spectral estimates remain the earlier ones. The exact vertices, inequalities and rational weights are in [the polygon data](projection/polygon.json). The file is generated from the verified inequalities. It is unnecessary as input for the functional checks.

### Joint bounds in the physical OPE coordinates

**computer-assisted (certified).** In the following statements $r=b/a$, $u=1/a^2$. In addition to the bounds obtained before the projection, the joint inequalities give
$$
\begin{aligned}
1.05184295 &< a < 1.05186281,\\
1.53239 &< b < 1.53247783.
\end{aligned}                                                    \tag{J}
$$
They also give four constraints on the simultaneous values,
$$
\begin{aligned}
12.08647986 &< r+35.7s-5.57e <12.08649599,\\
0.91547676 &< a-1.55s+0.472e <0.91548396,\\
12.50120078 &< b+35.26s-5.1685e <12.50122808,\\
11.18121339 &< b-1.457a+37.55s-5.858e <11.18123036.
\end{aligned}
$$
For example, given $s,e$ the range for $a$ has width at most $0.00000720$. Given $s,e,a$, the range for $b$ has width at most $0.00001697$.

**computer-assisted (certified), definition of the final outer region.** Take the open dimension rectangle in the first paragraph, the open ratio range there and the open intervals (J). Require also that $(s,e,b/a,1/a^2)$ belong to the joint polytope of this section. The area of the dimension projection of this outer region is less than $26.255\%$ of the rectangle. Its four-dimensional volume in the *physical coordinates* $(s,e,a,b)$ is less than $1.523\%$ of the product of the dimension rectangle with (J). All four reference coordinates are inside. This is a bound on an outer region, with no assertion about the size or nonemptiness of a solution set within it. In particular, the two extra affine inequalities involving the prior bounds on $b$ are only necessary conditions. The projected polygon may include points which have no lift obeying the original nonlinear bounds.

**proved (linear certificates).** The inputs to `projection/corollaries.py` are exactly the nine joint inequalities and the established bounds preceding them. For the strict lower and upper bounds $a_-,a_+$ in (J) test $a_-^2 u-1<0$ and $1-a_+^2u<0$. For the upper bound $b_+$ test
$$
 (l+H)r-lH-b_+^2u<0,
$$
using the secant for $r^2$ above. The lower bound for $b$ was already proved in §6. For the other estimates take $a_0=1.051853$, $r_0=1.457$. Two identities suffice,
$$
\begin{aligned}
a-\left(\tfrac32a_0-\tfrac12 a_0^3 u\right)
 &=\frac{(a-a_0)^2(2a+a_0)}{2a^2},\\
b-r_0 a-a_0(r-r_0)&=(a-a_0)(r-r_0).
\end{aligned}
$$
Using only the earlier rectangle bounds on $a,r$, the right sides have absolute values less than $2.1\cdot10^{-10}$ and $2\cdot10^{-9}$ respectively. Thus $a$ may be replaced by the affine expression in parentheses with the first error. For $b$ use $r_0$ times this expression plus $a_0(r-r_0)$, with $r_0$ times the first error plus the second. For $b-r_0a$ just the second error is needed.

**proved with computer-assisted (certified) inputs.** Each of the resulting 11 tests asks for $T(X)+\delta<0$ with $T$ affine on the normalized coordinates and $\delta\ge0$ the error bound. Write the established affine constraints as $F_i(X)\le0$, normalizing each by its largest absolute coefficient, including the constant. For $g$ the largest absolute *nonconstant* coefficient of $T$, compute
$$
 t_0+\sum_{j=1}^4 t_j X_j
 =T(X)-\frac{g}{10^7}\sum_i w_i F_i(X).
$$
The one- to four-term lists of nonnegative integer weights are given explicitly in `corollaries.check`. The checker requires $t_0+\sum_j |t_j|+\delta<0$. This suffices because $|X_j|\le1$. The ratio calculation uses $r\in[l,H]$ throughout. All of these operations and the comparisons on 121 test pairs in `nonlinear` use ordinary rational arithmetic.

**proved (volume).** An initial estimate follows immediately from the two widths above. At fixed $s,e$ the map from $a,b$ to $a-1.55s+0.472e,\ b-1.457a+37.55s-5.858e$ has determinant 1. Multiplying the two widths by the area bound and dividing by the volume of the stated product gives a fraction below $0.0184$.

For the improved estimate `projection/volume.py` independently enumerates the polytope vertices, solving every nonsingular set of four plane equations by integer determinants and testing feasibility exactly. This list suffices because a vertex must have four independent active constraints. Otherwise a small segment through it along their common null direction is feasible. Conversely, a feasible point with four independent equalities is extreme. Each face of this bounded polytope is the convex hull of its vertices. To see this directly, at any point where the active gradients fail to span, follow such a line in both directions to its endpoints. Each acquires at least one new independent equality. Iteration expresses the point as a convex combination of vertices on the same face. The script also checks the area bound using an independent convex hull of the projected list.

For the volume, choose a vertex of the current face and cone it to each intersection of this face with a plane that is not active at that vertex. Only intersections with other vertices need be retained. These cones cover the face. In fact the ray from the chosen vertex through any other point hits such a plane at its last feasible point, by boundedness and linearity. Repetition gives a cover by simplices, including possible lower-dimensional ones. At each step the dimension decreases by at least one. In four dimensions the absolute determinant of the four edge vectors, divided by $24$, gives the simplex volume. Summing suffices for an upper bound even if sets overlap.

**computer-assisted (certified).** The two choices of vertex order yield 131 and 161 nonzero simplices and the same rational sum. Relative to the normalized cube $[-1,1]^4$, of volume 16, the fraction is below $0.011074$. This is the same fraction $v$ relative to the original $(s,e,r,u)$ box. To use $(s,e,a,b)$, the absolute Jacobian determinant of $(r,u)\mapsto (u^{-1/2},ru^{-1/2})$ is $1/(2u^2)=a^4/2$. Write $w_r,w_u$ for the widths used to define the original cube, and $w_a,w_b$ for the widths in (J). The required physical fraction is at most
$$
 v\,\frac{a_+^4 w_r w_u}{2w_a w_b}<0.015223
$$
by rational comparison. The checker tests the volume calculation on cubes and simplices in dimensions one through four and on an octahedron with a repeated facet constraint. The projected bound and these consequences are part of the full parallel verification. Given fresh output from it, the rational part alone can be repeated with `python3 projection/corollaries.py --log run.log`.

**computer-assisted (certified), combined check.** Run the commands below with a new output path. The first includes the full verification, Fourier comparisons, the additional bounds on spin-2 exchange and the other channels of §15, both variants in §14 and the two checks of the polygon. It recomputes these results from integer inputs. The two short alternatives and the test programs of §7 are independent of this route. The second command compares the emitted tables with the text, counts the functional checks, tests agreement with the data lists, and compares the entire regenerated polygon file with the submitted one.

```sh
python3 verify_all.py --workers 8 --out replay
python3 audit_bundle.py replay
```

**computer-assisted (certified), isolating the inputs.** The following commands can be used to repeat the calculation in a new directory with no previous results, search code, external block tables or saved geometry. The export script copies files using only the Python standard library. It does not alter the source. To run the short version, give `--core` to both export commands and use `python3 verify.py --core --direct --workers 4` in the new directory.

```sh
python3 export_checker.py clean
(cd clean && python3 verify_all.py --workers 8 --out replay)
python3 export_checker.py --compare clean
python3 audit_bundle.py clean/replay
```

**numerical (timing).** The full verification with the extra Fourier comparisons, joint, Ward and spectral bounds took 2,797.279 seconds on eight workers. Its log is `logs/full.log`. The combined run including the two independent scalar thresholds took 4,125.263 seconds in total (`logs/everything.log`). The order-15 check took 142.502 seconds with two workers (`logs/quick2.log`). For the shorter proof described in the introduction, `python3 verify.py --core --direct --workers 2` finished in 203.298 seconds on the working machine. A second run on three workers took 189.486 seconds. The logs are `logs/core2.log` and `logs/core3.log`. A clean-directory run on four workers took 120.779 seconds, see `logs/core-independent.log`. With the current export script this check took 114.915 seconds (`logs/core-export.log`). A final isolated check on four workers took 95.075 seconds (`logs/final-core.log`). All three isolated runs used just `verify.py`, `certify.py`, `basis.py`, `radial.py`, `positive.py`, `tiles.py` and the six JSONL files `outer`, `edge`, `wide`, `inner`, `directions` and `ratio` in `certificates/`. The different verifier `python3 alternate/recheck.py --workers 6` finished in 717.949 seconds (`logs/alternate.log`). With `python3 alternate/recheck.py --refined --workers 2` it checked the stronger integer-arithmetic enclosure of §7 in 4,836.835 seconds (`logs/alternate-refined.log`). Timings vary with hardware and load.

**computer-assisted (certified), independent export.** For the integer calculation use `python3 export_checker.py --integer small_integer`. The isolated copy contains five modules and six data files. In it `python3 alternate/recheck.py --workers 6` verified 168 rows with 6,729 groups in 699.345 seconds. See `logs/integer-clean.log`. To check byte equality with a new copy from the original directory use `python3 export_checker.py --integer --compare small_integer`.

**numerical (visualization).** Open [coverage.html](coverage.html) locally to explore the cover, including the surviving rectangle, overlaps and angle intervals. Regenerate it using `python3 make_map.py`. A [typeset version of these notes](NOTES.pdf) includes the same cover at three scales, the additional projection and two ratio slices. With Tectonic installed it can be rebuilt using `python3 typeset.py --work .tmp/typeset`. The joint view also displays the linked section in the two OPE coefficients at a chosen pair of dimensions. The displays use rounded coordinates. To check a section in exact arithmetic use, for example, `python3 projection/section.py --s 0.518148806 --e 1.41262528`. The derivation and checks, including extrema attained inside edges, are in [the projection supplement](projection/README.md). The verification uses exact rational coverage and does not read this file.

**computer-assisted (certified) and numerical audits.** The small tests in §7 are optional. The commands below include the two computational routes to the Casimir and the test with a complete free-field system. The last command uses SymPy 1.14.0.

```sh
python3 audit_blocks.py
python3 audit_cert.py
python3 audit_cover.py
python3 audit_bounds.py
python3 audit_tail.py
python3 audit_wick.py
python3 audit_generalized.py
python3 audit_gram.py
python3 audit_fourier.py --short
python3 audit_fourier.py 37 55
python3 audit_fourier.py 43 63 --short
python3 audit_fourier.py 49 69 --short
python3 audit_physical.py --corners 'outer#3' 'inner#1'
python3 audit_physical.py --corners 'ward#1' 'ope#1' 'ope#2' \
  'ope#3' 'ope#4' 'refined49#1' 'refined49#2'
python3 audit_physical.py --corners 'epsilon49#1' 'epsilon49#2' 'ratio49#1'
python3 audit_points.py --workers 4
python3 audit_spins.py --workers 4
python3 audit_spins.py --suite threshold --workers 5
python3 audit_spins.py --suite stability --workers 4
python3 audit_spins.py --suite supplement --workers 3
python3 audit_spins.py --suite strip --workers 3
python3 audit_points.py --variants --workers 2
python3 projection/audit_cuts.py --quick
python3 projection/audit_cuts.py
python3 projection/weights.py
python3 projection/challenge.py
python3 audit_residues.py
for order in 7 9 11 15 17 19 21 23 27 33 37 43 49
do
  python3 audit_kernel.py "$order"
done
python3 audit_stages.py
python3 audit_sharing.py
python3 audit_extras.py
python3 audit_ward.py
python3 audit_product.py
python3 audit_multiplicity.py
python3 audit_windows.py
python3 audit_mass.py
python3 audit_weights.py 1 24 32 38 45 48 52
python3 audit_weights.py --batch 53 54 55 56
python3 alternate/sanity.py
python3 audit_operator.py
```

**numerical and heuristic (search).** The search starts with a finite grid and maximizes a normalized minimum slack in scalar and $2\times2$ semidefinite inequalities. It searches for a violation over the exchanged dimensions by looking for minima and refining them, then adds the offending rows. Large spins and the omitted levels already enter this optimization through the state-tail inequalities. It tries extra grid points in the external variables and a Bernstein test for narrow dips. None of those sampling decisions proves a sign. At high orders, the optimizer uses a change of basis from QR factorizations, performed on groups of Taylor derivatives. In some batches the rows for the change of basis are weighted by a decreasing exponential of the exchanged dimension. The interval tables are transformed at higher precision before rounding to machine numbers for optimization. The resulting derivative weights are rescaled and rounded to integers. The checker uses those integers exactly with the original derivatives.

The directory `search/` includes the numerical code and a standalone job list for the selected functionals. See `search/README.md`. The job list fixes the regions, direction intervals, normalizations and optimizer choices without containing the solution vectors. It is possible to reconstruct the numerical experiment on an individual region. The exact certificates and logs supply the outputs. Different floating-point environments can produce different functionals or fail to find one, especially near the boundary. The numerical work is unnecessary for checking the claimed theorem.

## 10. Failed approaches and limits

* **refuted (early conventions).** Using $(-1)^\ell$ for every descendant in (3) fails already on the level-one scalar descendant with $q>0$. Its state spin is one and its coefficient in the reflected ordering is $2q/\Delta$. The sign must change in the alternating ordering. An early search using the primary sign produced apparent exclusions near the reference. Also $J\le E(E-1)$ would fail, for example at $\Delta=1/2, n=1, j=1$. Equation (5) and both signs in the tail resolve these issues.
* **numerical.** At $L=27$ an initial double-precision table calculation found an apparent separating functional even at the quoted reference point. Checking the rounded coefficients rejected the light term in two trials. The optional check `python3 search/diagnose.py --check-only` evaluates these failed candidates at the reference dimensions. In both cases the three cleared light controls and the value on the reference direction are strictly negative. See `logs/diagnose-check.log` and the reconstruction commands in `search/README.md`. This was a failure of the search as a source of evidence. It motivated the higher precision change of basis and separate ball checks. Earlier experimental normalization errors in a shifted light term and in an OPE audit were caught by checking (8) in physical units. Both use the full identity and the factor in (7) in the submitted calculations.
* **numerical.** At $L=43$ a separate failure occurred in choosing extra search constraints. In double precision, multiplying entries in the determinant test can turn both sides into infinity. The search then treats positive controls as possible violations, creating a large number of spurious cuts. The corrected high-order search divides by powers of two and uses a square-root comparison. The small regression test `python3 search/audit_scale.py` reproduced the old failure and separated positive from indefinite examples at four scales ranging from $10^{-230}$ to $10^{305}$. All determinant comparisons in the independent checker use balls, including for the largest orders.
* **heuristic.** Many rectangles could not be certified with a single trial functional. Smaller rectangles, a higher derivative order or a subdivision in the OPE direction often worked. A failed separation search says nothing about existence of a CFT. The ratio and dimension grids used for prioritizing jobs impose no restriction on the coverage proof. In particular, attempting to move both sides farther in at order 49 left gaps at small $e$ on the lower $s$ edge and large $e$ on the upper $s$ edge. The rectangular enclosure uses only edges covered along their full lengths. Bounds at other slopes give additional exclusions near the corners. The choice of the upper input endpoint $0.5896875$ reflects where these rectangle searches succeeded. I do not infer a physical transition or obstruction there.
* **proved (scope).** All exclusions are conditional on the CFT assumptions in §1 and the explicit input window. In particular this gives no bound on possible other components beyond the input window. It does not prove that any unitary CFT realizes the surviving dimensions or that a particular lattice model has the assumed continuum limit. The sharpness lost from enforcing positivity separately at high radial energies is unquantified. No estimate of that loss is needed for the enclosure.
* **computer-assisted (certified), trust boundary.** The most delicate translation is the unequal-field radial normalization, including the alternating sign and the limits at shortening. Sections 2–4 give the argument, and §7 supplies independent tests. As in any such certificate the software and its arithmetic implementation, ordinary mathematical properties of the CFT framework, and the transcription of the equations into code are trusted. There is no assumption about the correctness or optimality of a numerical SDP solution.

## 11. Separate stress-tensor consequence

**computer-assisted (certified).** With $T$ the generator of translations, set $C=c_T/c_B$, where $c_B$ is the free real scalar normalization. For the CFTs in §1 the additional certificate gives
$$
 C>0.946537 .
$$
The Ward identity enters the central-charge bound here and the interpretation of spin-2 weights in §15. Run `python3 ward.py` after the main check. This extra functional tests the remaining dimension and direction intervals. It imposes no further magnitude restrictions. The earlier proof of those intervals uses the preliminary magnitude restrictions from (8). Dropping this section and its data leaves all earlier bounds intact.

**proved (normalization).** Use [Chang et al., Eqs. (2.4)–(2.6), (2.8), (2.9), (2.13)](https://arxiv.org/pdf/2411.15300v2). With $T$ in the Ward normalization, the norm of the spin-2 primary is $c_T$ times the symmetric traceless projector, and $c_B=3/(2(4\pi)^2)$. For a scalar $\phi$ with unit two-point normalization and a unit vector $n$, write
$$
 \langle\phi(0)\,T_{ij}(n)\,\phi(\infty)\rangle
 =k_\phi(n_i n_j-\delta_{ij}/3).
$$
The integrated dilation identity gives $-(4\pi)(2/3)k_\phi=\Delta_\phi$. The coefficient of this same tensor in the two-scalar three-point function with $T$ at infinity is $k_\phi$. For example, use $f_n$ of §7. It fixes 0 and takes $n$ to infinity and infinity to $-n$. Around $n$ it is inversion of $x-n$ followed by the orthogonal reflection $I(n)=1-2nn^t$ and translation by $-n$. After the factors for insertions at infinity, the remaining $I(n)$ preserves $nn^t-1/3$ with $1$ denoting the identity matrix. This works even without a spatial parity symmetry. Contraction of the two traceless tensors at unit vectors of inner product $\eta$ gives $(2/3)P_2(\eta)$. Dividing by the norm, the corresponding primary Gram matrix in the conventions of (1) is therefore
$$
 \frac{2}{3c_T}
 \begin{pmatrix} k_\sigma\\ k_\epsilon\end{pmatrix}
 (k_\sigma,k_\epsilon)
 =\frac{1}{C}
 \begin{pmatrix}s\\ e\end{pmatrix}(s,e).
$$
The same powers of 2 from the pair separations as in §2 give $(4r)^3$. The Ward tensor can be taken even. If needed first project by averaging over the internal symmetry. The scalar Ward identity is preserved and the squared norm can only decrease. A lower bound for the projected norm implies the same lower bound for the original one. If the spin-2 space at 3 has higher multiplicity, split off this normalized vector and use ordinary Gram positivity on its orthogonal complement. No gap to other spin-2 operators is assumed.

**proved (test).** Put $d_*=(s,e)^t$, $P=d_*^t U_{3,2}d_*$, and let $P_N$ denote its truncation through level $N=K-4$. The regular even spin-2 and state-tail inequalities imply $P\ge P_N\ge0$. In place of $I>0$ the new row checks
$$
 C_0 I+P_N>0
$$
on the whole remaining box with $C_0$ the stated lower endpoint. For $0<C\le C_0$ this implies $I+P/C\ge I+P_N/C_0>0$. This contradicts (4) since all remaining contributions have nonnegative sign. The spin-2 finite sum is obtained at $x=0$ after removing the factor $x=\Delta-3$ in §4. To restore its physical normalization one multiplies the first row of the spin-2 table by
$$
 \frac{(4R)^3}{D_N'(0)},\qquad
 D_N'(0)=\prod_{k=1}^N (4+k)
     \prod_{\substack{2\le k\le N\\ k\text{ even}}}(3+k),
$$
where the derivative is with respect to $x$. This follows directly from $D_N$ for $\ell=2$.

**computer-assisted (certified) and numerical tests.** The input is `certificates/ward.jsonl`. The verifier in `ward.py` replaces the identity test and uses the usual sign tests for the complete remaining spectrum. It checks that the added rows cover the whole surviving rectangle and ratio interval. The optional `python3 audit_ward.py` computes the conserved spin-2 moments another way and compares the projected contribution in physical units at the center and corners. As a separate normalization test, the Ward formula with $s=1/2,e=1,C=1$ reproduces the free stress Gram matrix of §7.

**proved (limitation of this system).** In the three scalar crossing equations with precisely this Ward condition, a feasible value of $C$ implies feasibility of every $C' > C$. Split the spin-2 Gram matrix of the Ward direction as
$$
 \frac{d_*d_*^t}{C}
 =\frac{d_*d_*^t}{C'}+\left(\frac1C-\frac1{C'}\right)d_*d_*^t .
$$
Retain the first term as the Ward direction, and allow the second as an extra conserved spin-2 primary as in §1. The second matrix is positive semidefinite. Its descendants have the same kinematic functions since the dimension and spin are unchanged. No scalar data or other contributions change. Thus this relaxation, if feasible, has no finite upper endpoint for $C$. The Ward audit includes 36 rational comparisons of this split. This argument concerns the three scalar equations. It does not construct full CFTs at arbitrary central charges.

## 12. Why a starting window matters

**refuted (a stronger statement without any window).** With the internal $\mathbb Z_2$ and multiplicity assumptions in the question, an implication from unitarity and the listed spectrum alone to an Ising neighborhood excluding $(2,2)$ would be false. This is distinct from the requested local enclosure. Here is an explicit example using conventional free CFTs.

**proved (construction).** In three dimensions take the even-fermion local observables of a single free massless Majorana fermion. Equivalently restrict the Hilbert space in vacuum radial quantization to even fermion number modulo two and keep all corresponding operators. The action and propagator are [Iliesiu et al., Eqs. (4.1)–(4.2)](https://arxiv.org/pdf/1508.00012v2), with the stress tensor as in their Eq. (4.8). Parity of fermion number is preserved by conformal transformations, conjugation and the Hamiltonian. Products and OPEs of invariant operators involve only invariant operators, and Wick contraction proves locality of the even fields and inherits reflection positivity from the free theory. Every even state in the Fock basis is created by an even normal product of derivatives of the field. The vacuum is unique and the ordinary stress tensor is retained. This construction needs only the local observable theory.

An undifferentiated fermion is a dimension-one two-component spinor. Thus below dimension 3 the only nonvacuum possibility in this invariant space is the exterior square of two spinor components with no derivatives. This is one spin-zero state, the mass operator $m$ of dimension 2. It is primary because there are no states at dimension 1. The spin is with respect to rotations, independent of the mass operator's transformation under a spacetime reflection. See also [Ghosh and Zheng, Appendix E.2, Eqs. (52)–(56)](https://arxiv.org/pdf/2608.06497v1).

Take the tensor product of two such **observable** theories, with internal $\mathbb Z_2$ interchanging the factors. In particular a bilinear consisting of a single spinor from each copy does not belong to this operator algebra. With $m$ unit-normalized, precisely the two operators
$$
 \sigma=(m\otimes1-1\otimes m)/\sqrt2,\qquad
 \epsilon=(m\otimes1+1\otimes m)/\sqrt2
$$
span the nonvacuum states below dimension 3. They have charges odd and even and dimensions $(2,2)$. Any product excited in both factors has dimension at least 4. The stress tensor is the sum of the two stress tensors and has dimension 3. A second conserved spin-2 operator is permitted. All three correlators of the question are consequently well-defined, unitary and crossing symmetric. This example is outside the initial box, so it does not affect the enclosure.

**computer-assisted (certified), small check.** The optional `python3 audit_product.py` takes exterior products of the modes in Eq. (53) up to dimension 3 and projects the tensor square to the two exchange eigenspaces. It checks the above counts and the spin-1 and spin-2 states at 3, including descendants. The elementary dimension argument already suffices.

## 13. Allowing degeneracy of the two dimensions

**computer-assisted (certified), strengthening for CFTs.** In the same input window, assume just one relevant nonidentity scalar **dimension** per charge, and allow any positive multiplicity at either of these dimensions. Then both multiplicities are one. In particular the full scanned result follows. This argument uses the correlators of different linear combinations in the putative degenerate spaces, as one may do in a CFT. The proof for the hypotheses in the question in §§1–6 uses just the specified three correlators.

### Reaching the enclosure without scanning

**proved.** Denote the real spaces of these Hermitian primaries by $X$ (odd, dimension $s$) and $Y$ (even, dimension $e$), with their two-point inner products. Write their real trilinear OPE tensor as
$$
 \langle g(x,y),v\rangle=\lambda_{xyv}=\langle A_vx,y\rangle,
 \qquad x,y\in X,\quad v\in Y .
$$
Here $g$ is symmetric bilinear, $A_v$ symmetric and $g_x=g(x,x)$. Use the Hilbert completions if necessary. The OPE coefficient vectors for actual insertions are square summable by §2, and the identities above hold on their linear spans. We only use crossing on actual insertions, including finite linear combinations. These are dense in the corresponding primary spaces.

**computer-assisted (certified).** The pure $\sigma$ projections of §1 applied to $xxxx$ force $g_x\ne0$ for every actual unit $x$. Also $e>0.85$. Indeed $\sigma$-only tiles cover the entire lower strip through $e=0.85$ (checked in §13's verifier), and apply with the total $\|g_x\|^2$ in place of $a^2$.

**proved.** The first diagonal coefficient of $xxxx$ now bounds
$$
 (\sqrt 2 e-2s)(4R)^e\|g_x\|^2\le 2s .
$$
This follows as in (11) below. Every nonidentity weight has positive coefficient since $\sqrt 2\cdot0.85$ exceeds twice the upper endpoint for $s$. Thus the supremum $M$ of $\|g_x\|$ on actual unit $x$ is positive and finite. Polarization bounds $\|g(x,y)\|\le M(\|x+y\|^2+\|x-y\|^2)/4=M$ for unit $x,y$. By the trilinear identity $\|A_v x\|\le M$ for unit $v,x$ as well. Both maps extend by continuity to the completions.

Choose unit insertions $x_i,v_i$ with $\lambda_{x_ix_iv_i}\to M$, which is possible by the definition of the supremum and density. Then
$\|A_{v_i}x_i\|\to M$ and $\|g_{x_i}\|\to M$.
Consider any unscanned exclusion row of §1 at $(s,e)$. A single-list row works immediately. For a mixed row write $w_s$ for its retained odd light contribution in physical units (4). Use the regular part on tiles meeting $s=1/2$ as in §5, dropping the nonnegative residue. At the endpoint either the odd light coupling vanishes or the regular part gives its short value. In all cases $w_s$ is finite and the retained even matrix plus $\operatorname{diag}(w_s,0)$ is positive semidefinite.

Apply the row to $x_i,v_i$. Sum that matrix inequality over the light even species, with coupling vectors $(\lambda_{x_i x_i v},\lambda_{v_i v_i v})$ for orthonormal $v\in Y$, equivalently using their Gram matrix. The added diagonal contributes $w_s\|g_{x_i}\|^2$. The actual odd term uses $w_s\|A_{v_i}x_i\|^2$. All regular sectors and tails are nonnegative. Hence
$$
 0\ \ge\ I+w_s\big(\|A_{v_i}x_i\|^2-\|g_{x_i}\|^2\big).
$$
Taking the limit contradicts $I>0$. This proves the unscanned enclosure including all multiplicities, and in particular containment in
$$
 B_0=[0.51813,0.51818]\times[1.41237,1.41297].
$$

**computer-assisted (certified).** Two order-7 functionals in `multiplicity.jsonl` now give, for **all** actual unit $x\in X$ and $v\in Y$, with $c$ independent of the insertions at fixed $(s,e)$,
$$
 \|g_x\|>1,\qquad \|A_vx\|\ge c>0.                                      \tag{10}
$$
The full verifier also runs this supplement, which can be checked in isolation using `python3 multiplicity.py`. It verifies containment of the unscanned enclosure in $B_0$ and uses the full closed box $B_0$ for both rows. Both have $K=28$ and $t=6$ with the direct interval map.

* The first uses just $xxxx$. It requires $I>0$ and $I+U_{e,0}^{00}>0$, using the retained even sum and including the cleared identity $I D_N(e)/(4R)^e$. All regular and state-tail tests are unchanged. If $\|g_x\|^2\le1$, the identity plus the total light term would be a convex combination of the two positive quantities, impossible.
* The second uses the system on $x,v$. It tests $I>0$ and the entire even matrix $U_{e,0}\succeq0$ independently of any relation of its couplings, with the same regular and state-tail tests. Therefore $I+w_s\|A_vx\|^2\le0$. In a feasible theory $w_s<0$ and we can take $c=\sqrt{I/(-w_s)}$.

### Consequences of the first two diagonal coefficients

**proved.** Put $H=2s$, $h(E)=\sqrt2 E-H$, $f=(4R)^e$. On the real diagonal in (2) a state of energy $E$ has value 1 at the crossing point and first Taylor coefficient $h(E)$, since $g'(0)=\sqrt2$ for the logarithm used in §3. Restore the radial weights at $R$. In $xxxx$ separate the identity and the leading scalar terms at $e$. Every remaining state with nonzero weight has $E\ge3$. Indeed the level-one identical-pair scalar contribution is zero and $e+2>3$. Denote these remaining weights by $p_x$. The first odd equation reads
$$
 H=h(e) f\|g_x\|^2+\sum h(E)p_x,\qquad p_x\ge0.              \tag{11}
$$
On $B_0$ the following outward bounds suffice,
$$
 f>0.587,\quad H<1.037,\quad h(e)>0.96,\quad h(3)>3.2,\quad h(2)>1.79 .
$$
For example $1.4142<\sqrt2<1.414214$, and $(12-8\cdot1.414214)^{1413}>0.587^{1000}$. The integer and rational comparisons are checked in `rational_checks`. Thus (10)–(11) give
$$
 1<\|g_x\|<2,\qquad \sum h(E)p_x<0.474,\qquad \sum p_x<0.149 .
$$
For two unit odd operators $x,y$, let $C$ and $C_1$ be the corresponding remaining contributions to the value and first coefficient of the $xx,yy$ leg. By Cauchy–Schwarz on the states, with the additional positive weights $h(E)$ for the derivative, $|C|<0.149$ and $|C_1|<0.474$.

The crossed leg is reflected, with nonnegative weights. At order zero crossing therefore requires
$$
 1+f\langle g_x,g_y\rangle+C
 \ \ge\ \langle x,y\rangle^2+f\|g(x,y)\|^2 .                  \tag{12}
$$
This retains just the identity and the leading even scalars on the right. If $x\perp y$ and $g(x,y)=0$, the entire right leg has $E\ge2$, since spin one is allowed. Its first coefficient is then at least $h(2)$ times its value. As in (3), the first coefficients on the two legs must add to zero.

### Both multiplicities must be one

**proved.** Equations (10) and (11) give $1\le\|g_x\|\le 2$ and $\|A_vx\|\ge c>0$ for all unit vectors in the completions by continuity. As above $\|g(x,y)\|\le 2$ for unit arguments. Equation (12) with $C$ replaced by $0.149$ also extends by continuity.

Suppose $\dim Y>1$. Put $G(y)=g_y/\|g_y\|$ for nonzero $y$, fix unit $x$, set $\xi=G(x)$ and write $m(y)=\langle \xi,G(y)\rangle$. We claim the infimum of $m$ on the unit sphere is $-1$. It cannot be $1$, since then $G$ would be constant. Any nonzero $v$ perpendicular to the constant would have $\langle A_v y,y\rangle=0$ for every $y$. Polarization gives $A_v=0$, impossible.

If the infimum is strictly between $-1$ and $1$, along a sequence approaching it we have
$$
 w=\xi-m(y)G(y),\qquad 1\ge\|w\|=\sqrt{1-m(y)^2}\ge\delta>0.
$$
Take $z=-A_w y/\|A_w y\|$ and a fixed $0<t<\min(1/10,c\delta/15)$. Write $d=g_{y+tz}-g_y=2t g(y,z)+t^2g_z$, so $\|d\|\le5t$. By Cauchy–Schwarz for the lower bound and the difference of squared norms for the upper,
$$
 0\le E_*=\|g_y+d\|-\|g_y\|-\langle G(y),d\rangle
 \le \frac{\|d\|^2}{2\|g_y\|}.
$$
Indeed the last numerator can even be reduced by $(\|g_y+d\|-\|g_y\|)^2$. Then
$$
 \|g_{y+tz}\|\big(m(y+tz)-m(y)\big)
 =\langle w,d\rangle-m(y) E_*
 \le -2tc\delta+15t^2<-tc\delta .
$$
The linear term uses $\langle w,g(y,z)\rangle=-\|A_w y\|$. The factor on the left is positive and at most $2(1+t)^2<3$. This gives a uniform decrease, contradicting the infimum since $m$ is homogeneous of degree zero. This proof also works without compactness of the unit sphere.

Thus, passing to a subsequence of the bounded norms, we have $g_x=a_*\xi$ and $g_y\to-b_*\xi$ with $1\le a_*,b_*\le2$. By homogeneity $\|g_z\|\ge\|z\|^2$ for every $z$. Apply this to $x+y,x-y$ and add the two squared inequalities. The parallelogram identity gives
$$
 \|g(x,y)\|^2+\tfrac14\|g_x+g_y\|^2\ge 1+\langle x,y\rangle^2 .
$$
Also $a_* b_*-(a_*-b_*)^2/4\ge1$. For $a_*\ge b_*$ this follows by writing the left side as $b_*^2+(a_*-b_*)(b_*-(a_*-b_*)/4)$, and otherwise by symmetry. Consequently $\liminf(\|g(x,y)\|^2-\langle g_x,g_y\rangle)\ge2$. Equation (12) would require $1+0.149\ge2 f>2\cdot0.587$, a contradiction.

Now $Y$ is one-dimensional. Fixing a unit $v$ in it, $A_v$ is definite since by (10) its quadratic form has no nonzero isotropic vector. Choose the sign of $v$ to make it positive. If $\dim X>1$, diagonalize the real quadratic form restricted to a two-dimensional subspace of actual insertions in an orthonormal basis $x,y$. Then $g(x,y)=0$ and $\langle g_x,g_y\rangle>1$. The first Taylor coefficient of the $xx,yy$ leg is
$$
 -H+f h(e)\langle g_x,g_y\rangle+C_1>-2\cdot0.474.
$$
By equality of the values at the crossing point, the first coefficient of the reflected leg is at least $h(2)(1+f\langle g_x,g_y\rangle+C)>1.79(1+0.587-0.149)$. Their sum is positive, also impossible. This proves simplicity of both relevant dimensions before using any projective restriction.

**computer-assisted (certified), checks.** `python3 audit_multiplicity.py` checks 676 exact examples for the real bilinear map corresponding to multiplication of two complex numbers, 666 exact tests of the decrease estimate, 441 instances of the norm inequality, and 40 first derivatives against the state tables. For the bilinear example, every nonzero $A_v$ is invertible but the unit circle maps to itself by doubling the angle. This illustrates why invertibility alone would not suffice. The crossing argument uses the size of the light couplings as well.

## 14. Allowing additional relevant scalars

**computer-assisted (certified), two weaker hypotheses.** Instead of the relevance assumption in §1, let $G$ be fixed and suppose there is exactly one nonidentity scalar primary below $G$ in each charge, of dimensions $s,e$. All other scalar primaries can have any dimensions $\Delta\ge G$ in both charges, including the threshold itself. Keep the same spinning sectors and CFT conventions. Thus there can be additional relevant scalars. In a CFT one can again assume just one scalar **dimension** in each charge below $G$, with arbitrary positive multiplicity. The proof forces simplicity in both cases.

**computer-assisted (certified), $G=2.9$.** The initial and resulting boxes and OPE inequalities are
$$
\begin{aligned}
 [0.5,0.54]\times[0.5,2.9]
 &\longrightarrow (0.518092,0.5182965)\times(1.41183,1.41359) &&\text{without a scan},\\
 &\longrightarrow (0.518137,0.518175)\times(1.41245,1.41288) &&\text{with a scan},\\
 &\qquad 1.45636<b/a<1.45734,\\
 &\qquad 1.051785<a<1.051927,\qquad 1.532<b<1.53286.
\end{aligned}
$$
The width in $s$ after scanning is $0.000038$. The 196 records of `threshold/gap.jsonl` have orders $15,19,23,27$ with counts $81,30,31,54$. Four more rows at order 27 bound the magnitudes.

**computer-assisted (certified), $G=2.75$.** In this case the result is
$$
\begin{aligned}
 [0.5,0.525]\times[0.5,2.75]
 &\longrightarrow (0.51802,0.518548)\times(1.4102,1.41489) &&\text{without a scan},\\
 &\longrightarrow (0.518131,0.518226)\times(1.41232,1.413) &&\text{with a scan},\\
 &\qquad 1.45608<b/a<1.45756,\\
 &\qquad 1.051755<a<1.05196,\qquad 1.53186<b<1.533.
\end{aligned}
$$
The width in $s$ after scanning is $0.000095$. The 201 records of `threshold/lower.jsonl` have the same four orders with counts $58,30,58,55$. Again four additional rows at order 27 bound the magnitudes.

**proved (reduction).** Use §§2–6 with a new scalar origin. In both regular scalar channels translate the unshifted polynomial tables for $x=\Delta-1/2$ by $G-1/2$, so that the variable of the half-line test is $\Delta-G$. For each coefficient of the external parameter $q$, this multiplies the matrix on the left by
$$
 S_{ij}=\binom{j}{i}(G-1/2)^{j-i}\quad(i\le j),\qquad S_{ij}=0\quad(i>j).
$$
The denominator remains positive throughout. The two light tables are unchanged. Keep scalar levels 0 through $K-1$ and impose the full state-tail signs. This checker uses the direct Taylor map. It also compares a translation back to 3 with the original tables. Equation (8) is applied only after the scan. These variants need no records of type (9).

**proved with computer-assisted (certified) inputs.** For the multiplicity extension, the same pure-strip and supremum arguments apply through the unscanned result. The two additional rows, in `extra.jsonl` or `lower-extra.jsonl` under `threshold/`, prove (10) on the common rectangle $[0.5179,0.51879]\times[1.409,1.4185]$ with orders 7 and 9, $K=28$ and $t=6$. In (11) the remainder has $E\ge G$ since $e+2>G$. It suffices to use
$$
 H<1.038,\quad f>0.585,\quad h(e)>0.953,\quad h(G)>2.85,\quad h(2)>1.79 .
$$
Hence $\|g_x\|<2$, $|C_1|<0.481$ and $|C|<0.169$. Now $1+0.169<2\cdot0.585$ rules out the antipodal case and $1.79(1+0.585-0.169)>2\cdot0.481$ rules out the orthogonal pair. At $G=2.9$ the checker also uses $h(G)>3.063$ and the corresponding stronger $|C|<0.158$. The rational estimates and both auxiliary rows are checked by `threshold/multiple.py`.

**computer-assisted (certified), commands.** Each proof is independent of the main enclosure. From this directory use
```sh
python3 threshold/enclose.py --workers 8 --ope
python3 threshold/enclose.py --workers 8 --lower --ope
```
For an additional audit, run `python3 threshold/audit_gap.py` with and without `--lower`. Each run compares 8,220 entries with the independent exact moments of §7 at $\Delta=G,3,13/3$ for $d=0,9/10$ in both orderings. See [the list of files](threshold/README.md) and the logs in `logs/`.

## 15. Spectral weight with no spin-2 gap

**computer-assisted (certified).** Keep the original assumptions of §1 and its entire initial window. For each indicated charge, spin and interval let $S$ be the sum of squared couplings of *all* primaries in that interval with that charge and spin. Use exactly the amplitudes $v_{\mathcal O}$ and $w_{\mathcal O}$ of (4), hence the block with leading angular polynomial $P_\ell$ normalized to 1 at 1. In the even sector sum $\|v_{\mathcal O}\|^2$ over an orthonormal basis, so each term includes both external pairs. In the odd sector sum $|w_{\mathcal O}|^2$. With the ordinary sum over primary multiplets, positive lower bounds force the presence of a primary with nonzero coupling. If regular sectors are generalized to positive spectral measures, the bounds apply to the integrated weights and imply nonzero mass in the indicated intervals. There is no assumption of an empty interval elsewhere or of a lower limit on these couplings, and no assertion that an operator so located is unique or the first after a specified operator. The spin-2 calculation continues to allow every dimension down to 3.

**computer-assisted (certified), reading the tables.** The charge is internal, and row numbers start with 1 in `certificates/windows.jsonl`. Lower bounds use open intervals, except for those including the spin-2 unitarity endpoint on the left. The upper bounds include **both** endpoints. The rows also apply when the spectrum has no degeneracy, and allow arbitrary degeneracy in the stated windows. The bounds are in the normalization of (1). The last table measures just the component perpendicular to the stress-tensor direction, using $S_\perp=\sum |e v_1-s v_2|^2/(s^2+e^2)$ where $(v_1,v_2)$ are the two entries of $v_{\mathcal O}$.

**proved with computer-assisted (certified) inputs, counting multiplets.** Rows 1–28 alone force at least **13 even and 15 odd** coupled primary multiplets of dimension greater than 3. In fact they cover 23 different pairs of charge and spin. Within each such pair all their open intervals are disjoint. Each requires a separate multiplet, regardless of degeneracies at a given dimension. Rows 53–56 have intervals strictly contained in those of rows 17, 19, 21 and 24, respectively, so one should not count four further operators on that basis. The interval and count comparisons are included in `audit_bundle.py`.

$$
\begin{array}{rcrcrc}
\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline
17 & + & 0 & (3.789,3.87) & 27 & S\ge 0.0000416744 \\
53 & + & 0 & (3.803,3.856) & 43 & S\ge 0.000168541 \\
18 & + & 0 & (6.5,7.72) & 27 & S\ge 0.000000000054915 \\
19 & + & 2 & (5.415,5.61) & 27 & S\ge 0.0000129115 \\
54 & + & 2 & (5.47,5.551) & 43 & S\ge 0.000150825 \\
20 & + & 2 & (6.45,7.73) & 27 & S\ge 0.000000000617665 \\
21 & + & 4 & (5.017,5.0285) & 27 & S\ge 0.00000254643 \\
55 & + & 4 & (5.02,5.025) & 43 & S\ge 0.00000382926 \\
1 & + & 4 & (6,6.83) & 23 & S\ge 0.0000000337734 \\
22 & + & 4 & (7.19,7.61) & 27 & S\ge 0.0000130459 \\
23 & + & 6 & (7.024,7.033) & 27 & S\ge 0.000000364462 \\
2 & + & 8 & (9.025,9.038) & 23 & S\ge 0.00000000835797 \\
3 & + & 10 & (11.024,11.042) & 23 & S\ge 0.000000000724706 \\
4 & + & 12 & (13.024,13.05) & 23 & S\ge 0.0000000000297788 \\
5 & + & 14 & (15.02,15.052) & 23 & S\ge 0.0000000000157433 \\
6 & + & 16 & (17.01,17.075) & 23 & S\ge 0.000000000000408432 \\
\end{array}
$$

$$
\begin{array}{rcrcrc}
\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline
24 & - & 0 & (5.06,5.52) & 27 & S\ge 0.000000120336 \\
56 & - & 0 & (5.185,5.402) & 43 & S\ge 0.0000000569565 \\
25 & - & 2 & (4.163,4.198) & 27 & S\ge 0.00000676037 \\
26 & - & 2 & (6.48,7.5) & 27 & S\ge 0.0000000108338 \\
27 & - & 3 & (4.618,4.657) & 27 & S\ge 0.000000192267 \\
7 & - & 4 & (6.08,6.149) & 23 & S\ge 0.000000490045 \\
28 & - & 5 & (6.66,6.76) & 27 & S\ge 0.000000343783 \\
8 & - & 6 & (7.995,8.166) & 23 & S\ge 0.00000342486 \\
9 & - & 7 & (8.66,8.83) & 23 & S\ge 0.000000952158 \\
10 & - & 8 & (9.98,10.143) & 23 & S\ge 0.0000000170339 \\
11 & - & 9 & (10.58,10.97) & 23 & S\ge 0.0000000047305 \\
12 & - & 10 & (11.75,12.35) & 23 & S\ge 0.0000000110871 \\
13 & - & 11 & (12.5,13.13) & 23 & S\ge 0.00000000231425 \\
14 & - & 12 & (13.6,14.5) & 23 & S\ge 0.000000000646873 \\
15 & - & 13 & (14.5,15.15) & 23 & S\ge 0.000000000288496 \\
16 & - & 14 & (15.55,16.5) & 23 & S\ge 0.000000000126089 \\
\end{array}
$$

### Weight near the spin-2 unitarity bound

$$
\begin{array}{rcrcrc}
\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline
40 & + & 2 & [3,3.0001) & 27 & S\ge 2.11003 \\
41 & + & 2 & [3,3.0002) & 27 & S\ge 2.24 \\
42 & + & 2 & [3,3.0005) & 27 & S\ge 2.33 \\
43 & + & 2 & [3,3.001) & 27 & S\ge 2.365 \\
44 & + & 2 & [3,3.005) & 27 & S\ge 2.386 \\
45 & + & 2 & [3,3.01) & 27 & S\ge 2.388 \\
46 & + & 2 & [3,3.1) & 27 & S\ge 2.39 \\
\end{array}
$$

### Upper bounds on closed intervals

$$
\begin{array}{rcrcrc}
\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline
29 & + & 0 & [3,3.25] & 27 & S\le 0.00899955 \\
30 & + & 0 & [3,3.5] & 27 & S\le 0.0249999 \\
31 & + & 2 & [3,3.001] & 27 & S\le 2.393 \\
32 & + & 2 & [3,3.01] & 27 & S\le 2.393 \\
33 & + & 2 & [3,3.1] & 27 & S\le 2.39518 \\
34 & + & 2 & [3.01,4] & 27 & S\le 0.00849017 \\
35 & + & 2 & [3.1,4.5] & 27 & S\le 0.00399944 \\
36 & + & 2 & [3.1,4.75] & 27 & S\le 0.0094829 \\
37 & + & 2 & [3.1,5] & 27 & S\le 0.0382743 \\
38 & - & 0 & [3,4] & 27 & S\le 0.000289914 \\
39 & - & 0 & [3,4.5] & 27 & S\le 0.000369992 \\
\end{array}
$$

### Component perpendicular to the Ward direction

$$
\begin{array}{rcrcrc}
\text{Row} & \mathbb Z_2 & \ell & \Delta & L & \text{Bound} \\ \hline
47 & + & 2 & [3,3.001] & 27 & S_{\perp}\le 0.000130614 \\
48 & + & 2 & [3,3.01] & 27 & S_{\perp}\le 0.000139988 \\
49 & + & 2 & [3,3.1] & 27 & S_{\perp}\le 0.000168931 \\
50 & + & 2 & [3,3.5] & 27 & S_{\perp}\le 0.000235717 \\
51 & + & 2 & [3,4] & 27 & S_{\perp}\le 0.000565665 \\
52 & + & 2 & [3,4.5] & 27 & S_{\perp}\le 0.00120111 \\
\end{array}
$$

**proved with computer-assisted (certified) inputs, consequence near the stress tensor.** Here take the $\mathbb Z_2$-invariant translation stress tensor, with $c_T$ its norm in the convention of §11. In a degenerate space take an orthonormal basis starting with the normalized stress tensor. If $c_T/c_B\ge0.95$, the even spin-2 weight in $[3,3.01)$ from primaries **besides the stress tensor** exceeds $0.0047$. Indeed a lower bound for the total in that interval is $2.388$. By §11 the specified normalized stress tensor accounts for $(s^2+e^2)/(c_T/c_B)$. Subtracting even $(0.518152^2+1.412646^2)/0.95$ leaves more than $0.0047$. The same estimate shows that if there is no other coupled spin-2 primary in this interval, then $c_T/c_B<0.9481$. This gives no unconditional upper bound on $c_T$ when other spin-2 operators are allowed. The extra weight could also be at dimension exactly 3.

**proved with computer-assisted (certified) inputs, direction of extra couplings.** Still for $c_T/c_B\ge0.95$, at least one other coupled even spin-2 primary in $[3,3.01)$ has squared sine of the angle between its coupling vector and $(s,e)$ less than $0.03$. Here the squared sine for $v\ne0$ is $|e v_1-s v_2|^2/((s^2+e^2)\|v\|^2)$, also valid for complex entries. Indeed, the bound on $S_\perp$ for the larger closed interval is at most $0.00014$, whereas $0.03\cdot 0.0047>0.00014$. If every nonzero extra vector violated the conclusion, summing its perpendicular squared component would exceed that bound. This inference requires only a sum of nonnegative quantities.

### Proof of the bounds in the tables

**proved (lower bounds).** For a row of `certificates/windows.jsonl` use the enclosing domain for $(s,e,r=b/a,a)$ checked there against the result of §§1–6. The identity and light terms are combined as in (9). Apply all the regular and tail tests unchanged, except for **one** regular multiplet spin and charge. Let the open interval be $(A,B)$, let $z=\Delta-D$ with $D=3$ for a regular scalar and $D=\ell+1$ otherwise, and put $p=A-D$, $q_*=B-D$. For the polynomial of degree at most $m$ in $z$ on that channel use the two maps
$$
 z=\frac{p t}{1+t},\qquad z=q_*+t,\qquad 0\le t<\infty .
$$
In the first multiply by $(1+t)^m$. The coefficient on $t^i$ from $z^j$ is $\binom{m-j}{i-j}p^j$ for $i\ge j$, and zero otherwise. The coefficient at $i=m$ covers the finite endpoint $z=p$ by continuity. The second map is a simple power shift including $z=q_*$. In the `initial` mode, the target is $[3,B)$ for even spin 2. Use just the second map. This leaves $\Delta=3$ in the target. Positivity on the complement would contradict crossing if all couplings inside the target vanished. Spin coverage and actual use of this replacement exactly once are checked.

**proved (light margin).** Let $H$ denote the retained matrix in the square brackets in (4) and put
$$
 P=D_N(s)D_N(e)(4R)^{-e},\quad u=1/a^2,\quad
 \Phi=P\left[(1,r)H(1,r)^t+uI\right].
$$
The identity plus retained light terms are $\Phi/(Pu)$. Use the same tensor Bernstein basis for both polynomials in the normalized external variables as in §5, including outward remainders. Use degree 1 in $u$ and degree 2 in $r$. The three wedge tests for $(1,r_-)$ and $(1,r_+)$ at each magnitude endpoint are exactly the quadratic Bernstein controls in $r$, with the middle one given by the bilinear test. For the denominator use that endpoint's $u$ times the controls of $P$, repeated for the three $r$ indices. All denominator controls are checked positive. Therefore a lower bound $\delta$ for the ratio is the minimum of lower bounds on ratios of corresponding controls. This follows from the nonnegative basis functions, or by subtracting $\delta Pu$ and checking coefficients. This control argument remains pointwise valid for interval remainders. In the lower-bound rows $\delta>0$ is required.

**proved (target multiplets).** Remove $(4R)^\Delta$ from the retained contribution in the target interval. Write the resulting matrix or scalar as $F(z)/d(z)$ with the same $D_N$ as in §4, canceling the factor $z$ in the even spinning sector. On the closed interval $d$ is positive, including in the odd spinning case where the chosen $A$ is strictly above the unitarity bound. Split $[p,q_*]$ in four equal subintervals $[l,h]$. For **both** $F$ and $d$ apply
$$
 z=l+(h-l)\frac{t}{1+t}
$$
and clear by the same $(1+t)^m$. This gives coefficients $F_i,d_i$ with $d_i>0$ checked for every $i$. At fixed external dimensions the ratio is a convex combination of $F_i/d_i$ with weights proportional to $d_i t^i$. This applies also at the endpoints by limits. To bound the least eigenvalue of $F_i$ use the affine enclosure of §5 at the four external corners. For an interval matrix with lower bounds $x,z_0$ on the diagonal entries and upper bound $y$ on the absolute value of the **doubled** off-diagonal entry, a valid lower bound is
$$
 \frac{x+z_0-\sqrt{(x-z_0)^2+y^2}}{2}.
$$
This follows by first lowering the diagonal and then using the eigenvalue formula. In the scalar case use the interval lower bound directly. Divide by the appropriate endpoint of the positive $d_i$ interval according to sign. The least of all these lower bounds is $-C$ with $C>0$. All ignored descendants inside the interval still satisfy the tail tests. Since $0<4R<1$, (4) now yields
$$
 0\ge\delta-C(4R)^A S,\qquad S\ge \frac{\delta}{C(4R)^A}.
$$

**proved (upper bounds).** In the `cap` mode all regular tests and all tail tests are kept. The retained light terms together with the identity may have either sign. Compute $\delta$ as before and require $\delta<0$. For a target closed interval repeat the compact calculation just given, this time including the exponential. Write $g(z)=(4R)^{-(D+z)}$. By convexity,
$$
 g(z)\le \frac{g(l)+t g(h)}{1+t}.
$$
Use the coefficient ratios with numerators $F_i+F_{i-1}$ and denominators $g(l)d_i+g(h)d_{i-1}$ for $0\le i\le m+1$, padding with zeros. Demand a **positive** uniform lower eigenvalue bound $c$ on these ratios. Then $F/d$ is bounded below in matrix order by $c$ times the secant times the identity, hence by $c g(z)$ times the identity. Including the exponential the bound is $c$. Thus $0\ge\delta+c S$, giving $S\le-\delta/c$. The proof works equally for a scalar target. Neither the upper nor the lower bound requires a sign on $I$ alone.

**proved (directions).** In the `orth` mode use precisely the upper-bound argument, replacing the identity matrix in the target inequality by $w w^t$ with $w=(e,-s)^t/\sqrt{s^2+e^2}$. It suffices to obtain a lower bound on $c$ for each numerator matrix $N$ such that $N\succeq c w w^t$. First lower both diagonal entries to $x,z_0$ as above. Denote the doubled off-diagonal entry by $y$. The checker verifies positive definiteness even after this change and at maximum $|y|$. For the resulting matrix $N_0$ the exact best constant is
$$
 \frac{1}{w^t N_0^{-1}w}
 =\frac{(s^2+e^2)(xz_0-y^2/4)}{z_0e^2+yse+xs^2}.
$$
Conjugating the desired inequality by $N_0^{-1/2}$ proves the formula. In the numerator minimize $s^2+e^2$ and maximize $|y|$. For the denominator use the upper endpoint of $y$, since $se>0$. Then maximize over the four corners of the full external rectangle, which suffices by separate convexity. This bound holds for the same $w$ at each control for fixed $s,e$, so it passes to the positive linear combinations just like the ordinary eigenvalue test. The resulting upper bound applies to the sum $S_\perp$ of $|w^t v_{\mathcal O}|^2$.

**computer-assisted (certified), checks.** Use `python3 verify.py --workers 8 --windows` or, after the main theorem, `python3 windows.py --shared --workers 8`. In spin batches the light margin is calculated at spin zero and the other bound at the specified spin. Without `--shared`, `windows.py` checks one complete model per order. For both commands the evaluation of the mixed map uses the factored form of §5 at orders 33 and above and the direct form at lower orders. The proofs do not call the search. The displayed bounds round outwards to six significant digits or coarser. Run `python3 window_table.py logs/full.log` to regenerate the tables and check the arithmetic of the consequence for $c_T$. Script `audit_windows.py` checks both outside maps on 3,024 examples including endpoints and requires six rejections. Script `audit_mass.py` checks denominator conventions, compact interval maps, lower eigenvalues, decimal conversion and 594 tests on a matrix polynomial with an independently bounded exponential, and 1,445 exact comparisons for the directional test. Script `audit_weights.py` is a spot audit using the rational-interval method of §7 and the separate Fourier reconstruction. It passes on rows 1, 24, 32, 38, 45, 48, 52, 53, 54, 55 and 56, including all four at order 43 (see `logs/audit_weights.log` and `logs/weights43.log`).

**computer-assisted (certified), finite test of the tables.** To test the reported weights directly I recomputed the applied blocks in physical units using the $z$ recurrence of §7. Run `python3 audit_spectrum.py --workers 4` to read the target numbers and row information from the saved results, or add `--log replay/full.log` for a new run. At each external center and corner take the endpoints for $a$, the endpoints and midpoint of the slope interval, and both ends and the midpoint of the target dimension interval. For each reported bound $S_0$, test
$$
 S_0 T + J P\succ0,
$$
where $T$ is the retained target block in physical units, $J$ is the identity plus retained light contribution, and $P$ is the identity or, for the last table, the perpendicular projector. For odd terms these are scalars. For a lower bound this follows from $J$ positive and the lower estimate for $T$. For an upper bound it tests the sign on the proposed boundary, using the worst allowed light contribution in the proof. This tests the normalization directly without sharing the code calculating the bounds. All 5,040 comparisons and 610 regular sign tests passed, including checks on the endpoints that must remain outside deleted intervals. See `logs/spectrum.log`. The all-parameter proof above is still necessary.

**numerical (choice of intervals).** For initial windows I consulted [Chang et al., Tables 8–9](https://arxiv.org/pdf/2612.29505v1). I also searched at higher spins. Numerical operator identifications and their errors are not used in the proof. The search chooses provisional target weights for extra sampled inequalities. The verifier computes its own bounds directly from the integer functionals. The success or failure of a particular search does not imply that an endpoint is sharp.

## 16. Allowing small total weight of extra relevant scalars

**computer-assisted (certified), weighted bound.** Here one can allow additional relevant scalar primaries of *both* charges. Choose any unit external odd and even scalar primaries $\sigma,\epsilon$ in the starting window below. For each other nonidentity scalar below 3, write $w$ for $|\lambda_{\sigma\sigma\mathcal O}|^2+|\lambda_{\epsilon\epsilon\mathcal O}|^2$ in the even sector and $|\lambda_{\sigma\epsilon\mathcal O}|^2$ in the odd one. Use an orthonormal basis including the two chosen primaries. For example, if all these additional scalars have dimensions at least $3/4$ and $\sum w\le0.001$, then
$$
\begin{aligned}
 [0.5,0.5625]\times[0.5,3]
 &\longrightarrow (0.5176625,0.5192325)\times(1.406,1.421) &&\text{without a scan},\\
 &\longrightarrow (0.51793,0.51864)\times(1.409,1.417) &&\text{with a scan},\\
 &\qquad 1.437<b/a<1.477.
\end{aligned}
$$
As before $a\ne0$ is proved. The spinning spectrum has no extra restrictions. The hypothesis concerns the additional relevant scalars only.

**proved with computer-assisted (certified) inputs.** A second sufficient condition, allowing the additional scalars all the way down to the unitarity bound, is
$$
 \sum (1+B_{20})w\le 0.001.
$$
Use $B_{20}$ of §4 with $q=0$ for even charge and $q=(e-s)^2$ for odd charge, taking $B_{20}=0$ for a short scalar. To see why the extra factor arises, put $z=\Delta-1/2$. Write the scalar numerator as $zA+(q-1/4)^2 B$ and the denominator as $zd(z)$ as in §5. With $C=1000$, the new tests on every row are
$$
 A+\tfrac56 C I d(z)\,\mathbf 1\succ0,\qquad
 B+\tfrac23 C I d(0)\,\mathbf 1\succ0 .
$$
The regular part is tested on $0\le z<5/2$ by the substitution $z=(5/2)t/(1+t)$. The other inequality does not depend on $z$. The omitted descendants still have nonnegative sign. Thus for $z>0$ the additional scalar contributes strictly more than $-CI\omega w$ if it couples, with
$$
 \omega=(4R)^\Delta\left(\tfrac56+
       \frac{2(q-1/4)^2d(0)}{3z\,d(z)}\right).
$$
Since $d(z)/d(0)\ge 2\Delta$ and $(q-1/4)^2\le 2(q-\Delta/2)^2+z^2/2$, this gives $\omega\le 1+B_{20}$. At $z=0$ a nonzero coupling requires $q=1/4$ and the regular inequality alone suffices. The extra terms cannot cancel the strictly positive identity while all other tested contributions are nonnegative. For the sharper first condition, $d(z)/d(0)$ is bounded below using all factors through level 22. On each mixed tile $q\le5/4$. This gives $\omega<1$ for $\Delta\ge3/4$. See [the proof and additional bounds](stability/README.md) for the rational comparisons and the more general weighted condition.

**computer-assisted (certified), reproduction.** Run `python3 stability/enclose.py --workers 6` to check the weighted argument. The verifier tested 139 rows with 6,444 groups of sign checks in 210.483 seconds. Its output is in `logs/stability.log`. The point audit `python3 stability/audit.py --workers 4` checks the new scalar bounds at five dimensions per row using the separate Fourier recurrence, plus the short case. It also tests the light terms and regular sign conventions as in §7. See `logs/stability-audit.log`. These runs are separate from `verify_all.py`.

### A bound on primary couplings alone

**computer-assisted (certified).** Take the smaller starting box $[0.5,0.54]\times[0.5,3]$. Suppose $\sigma$ is a lowest odd scalar. The same two dimension enclosures and ratio bound in this section follow under the single condition
$$
 \sum_{\rm extra}w\le 0.001 .
$$
The additional even scalars can have any dimensions down to $1/2$. There is no ordering hypothesis on $\epsilon$. In fact one may also drop the ordering hypothesis on $\sigma$ if the following modification is made. Multiply $w$ by $\max(1,B_{20}/200)$ only for extra odd scalars with $1/2<\Delta<\min(s,0.501)$. At the short endpoint no modification is needed.

**proved with computer-assisted (certified) inputs.** Put $N=zA+(q-1/4)^2B$ and $D=zd(z)$ as before. The new even tests are $A+1200 I d(z)\mathbf 1\succ0$ and $N(0)\succ0$. Some odd tests likewise use $A+1200 I d(z)>0$ and $B>0$. This bounds the possible loss by $1000 Iw$ because $(4R)^\Delta\le\sqrt{4R}<5/6$. Shortening works as before.

For the remaining odd tests the whole rectangle has $s\ge g=0.501$ and $e-s>1/2$. Hence a short odd scalar cannot couple. For $z\ge 0.001$ test $N+1200 I D>0$ up to the usual scalar threshold at 3. For $0<z<0.001$ use
$$
 N+1200 I d(z)c>0,\qquad
 c=\frac{\max(0,2q_{\min}-g)^2}{1200g},\qquad
 q_{\min}=(e_{\min}-s_{\max})^2 .
$$
Indeed $c\le (2q-\Delta)^2/(1200\Delta)=zB_{20}/200$. Each compact interval $[l,h)$ uses $z=(l+ht)/(1+t)$. The identity argument gives the stated conclusions. See [the additional proof](stability/README.md#primary-couplings) for the details.

**computer-assisted (certified), checks.** Use `python3 stability/primaries.py --workers 8`. This run checked 132 functionals and 6,822 groups in 321.217 seconds. Of these rows, 102 use the two odd intervals. The other 16 mixed rows test the residue separately and 14 rows use only the identical odd fields. See `logs/primaries.log`. The independent physical test `python3 stability/audit.py --primary --workers 4` passed for all rows, including six extra dimensions at the centers and a short example. See `logs/primary-audit.log`.

**refuted (a simpler test for these particular rows).** Removing the special bound below $0.501$ and requiring the retained odd part to exceed $-1200 I$ before multiplication by $(4R)^\Delta$ fails in 48 of the 132 rows at their external centers and $\Delta=0.500001$. The independent calculation gives a strictly negative upper endpoint for the shifted expression. This refutes the proposed sign test on these rows. It leaves the CFT question with no correction and arbitrary ordering open.

**computer-assisted (certified), independent verification.** The separate implementation `python3 alternate/stability.py --workers 8` verifies both enclosures with 271 records, including 14 reused in both proofs. It uses a global grid of 35 by 47 cells for the first result and 36 by 40 for the second. The independent calculation obtained the same 6,444 and 6,822 groups of inequalities. The arithmetic and the compact transformations are described in [the integer supplement](alternate/README.md). The run took 1,231.339 seconds. See `logs/alternate-stability.log` and `logs/compare-integer.log`.

### Improving the two sufficient conditions

**computer-assisted (certified).** In the larger input window $[0.5,0.5625]\times[0.5,3]$, with the unweighted sum at most $0.001$, either of the following sufficient hypotheses gives the scanned and unscanned enclosures and ratio in §16.

* All extra relevant even scalar primaries have dimension at least $0.50125$ and all extra relevant odd scalar primaries have dimension at least $0.51$.
* $\sigma$ is a lowest odd scalar, with no extra lower limit on the even dimensions beyond unitarity.

**proved with computer-assisted (certified) inputs.** For the first condition one can use the same 139 rows as in the weighted proof. After the weighted calculation run `python3 stability/floors.py --workers 4`. The extra tests require
$$
 N+1205 I D\mathbf 1\succ0
$$
for $z\in[1/800,5/2)$ in the even sector and $z\in[1/100,5/2)$ in the odd sector. This gives the required result since $1205\sqrt{4R}<1000$, by $(12-(1000/1205)^2)^2<128$. The verifier recomputes the 258 additional polynomial tests. See `logs/floors.log`.

**proved with computer-assisted (certified) inputs.** For the second condition it suffices to exclude the points above the earlier initial box. Run `python3 extension/strip.py --workers 8` after the primary coupling check. The new calculation excludes the closed strip $[0.54,0.5625]\times[0.5,3]$ in 83 cells without any direction restrictions. It checks six pure and 39 mixed rows, with 2,250 groups of sign tests. The extra odd tests on this strip use the second argument above with $g=0.54$ and the factor $1/4$ in place of $1/200$. For 35 rows use the two intervals. On the lower one
$$
 c=\frac{\max(0,2q_{\min}-g)^2}{24g}\le z B_{20}/4 .
$$
All tiles have $s\ge g$. The four other mixed rows test the residue separately. Consequently one can again drop the ordering condition with a weight, now $\max(1,B_{20}/4)$ for additional odd scalars with $1/2<\Delta<\min(s,0.54)$ and 1 otherwise. On the smaller input box this implies the preceding sufficient condition on primary couplings with the correction factor. See [the derivation and commands](stability/README.md#two-refinements), `logs/strip.log` and the independent comparison in physical units in `logs/strip-points.log`.

**computer-assisted (certified), reproducibility.** The 39 additional mixed rows all reproduced exactly in the numerical search. The separate checks `python3 audit_spins.py --suite strip --workers 3` and `python3 audit_tail.py --strip` give 3,606 further exact comparisons at regular spins and 21,180 tail controls. For the 32 proof files of §16, including its independent verifiers, run `python3 export_checker.py --extended clean16` with a new directory name.


**computer-assisted (certified), independent verification.** The integer calculation checked both refinements. It passed all 258 extra scalar tests and the 2,250 groups for the strip, using a different partition with 95 closed cells. See `logs/floors-integer.log` and `logs/strip-integer.log`. After the integer verification of the two original enclosures use
```sh
python3 extension/integer_floors.py --workers 6
python3 extension/integer.py --workers 8
```

**computer-assisted (certified), consistency.** Run `python3 audit_index.py --integer` to compare the saved outputs with the certificate lists, including the 56 weights of §15. The five spin tests and three tail tests cover exactly the same set of 1,360 distinct records. See `logs/index-integer.log`.
