# Conditional harmonic accuracy at the fitted three-mode record

**Proved using the first sign certificate in twocopy.md.** Take the same sufficiently close fixed points with $\beta>1$ and the same aligned records as in [radial.md](radial.md), making the parameter neighborhood and record tolerances smaller as needed. For every fixed $A>0$ there is a polynomial evaluator $P^*$ on the record and its completion for the count-restricted physical probability $P^{\rm win}$ of (6) in [packet.md](packet.md), keeping $|n-ks|\le\sqrt m\log m$. It satisfies
\[
             \mathbb E_{V,\mathrm{coins}} |P^{\rm win}-P^*|
                                     \le m^{-A} W_* .            \tag{1}
\]
The expectation is over the Haar completion and any evaluation randomness. The estimate does not yet include the density change for the solution of the field equation, which is handled in [transfer.md](transfer.md). We also prove a polynomial second-moment bound on the part kept in the coherent integral, needed in that transfer. The algorithm for the low harmonics is in [packetcost.md](packetcost.md).

## 1. Central integrands and their spin weights

Fix $A$ and keep even indices in (5)–(6) of packet.md with
\[
   |r-mx|+|L-m\mu|\le K_0\sqrt{m\log m},
          \qquad |\sin\theta|\le K_0\sqrt{\log m/m}.
\]
The omission in mean absolute probability costs at most $m^{-A-3}W_*$ for sufficiently large $K_0$ by (1) of radial.md and its integrand bound. Indeed use the triangle inequality for the square root of the mean squared vector norm in each total, then Cauchy–Schwarz on the difference of squares. All counts here are $O(m)$ and the total-number window has at most polynomially many terms. Use $v=a$ and (10) of packet.md on the remaining integrands. The factor multiplying the normalized vector $W I_Q\Gamma(V)\chi_r$ including $1/\sqrt{D_r(B)}$ in its scale is bounded in modulus by $m^C\sqrt{W_*}$. This follows directly from (8) of packet.md and Taylor at the stationary value. The tilt (6) of radial.md could change the log by at most $O(\log m)$ on this window. Here and below polynomial exponents may depend on $K_0$.

Consider two retained integrands in the same physical total, indexed by $r$ and $s'$ residual photons. For the rest of this file write $s=s'$ (only here this denotes a count) and $W_1,W_2$ for their normalized tensor products. One must approximate
\[
 \begin{split}
     L(V)&=\sqrt{D_r(B)D_s(B)}\,
           \langle\Gamma(V)\chi_s| X |\Gamma(V)\chi_r\rangle,\\
     X&=\Pi_s I_Q^\dagger W_2^\dagger W_1 I_Q\Pi_r .
 \end{split}                                                       \tag{2}
\]
In particular $\|X\|_1\le1$ by Hilbert–Schmidt Cauchy–Schwarz. Set $N=(r+s)/2,\ k'=(r-s)/2$ and
\[
             A_0=x(1+x/\alpha),\quad B_0=x(1+x),\qquad
         C_0=x+[n_i^2+|b_i|^2],
\]
where $b_i$ is the anomalous moment of recenter.md, not a matched coordinate. In the exponents below these use empirical $x$ and moments, allowing $O(1/m)$ rounding in $\alpha$. We have $B_0\le C_0<2B_0$ and
\[
             1/C_0+1/(2A_0)>1/B_0 .                             \tag{3}
\]
In the target law this is (8) of recenter.md and the first inequality follows by Jensen, the strict upper bound also follows since $A_0\ge B_0$. For the empirical statements use continuity and (1) of packet.md.

Let $p_J$ be the trace of $X\otimes X^\dagger$ against the unit magnetic matrix from the opposite weight to $k'$ in the spin-$J$ block, identity on the spatial factor. Thus $p_J$ is the coefficient in (8) of secondstep.md with the two weights $k',-k'$. Let $\omega_J$ be the spin weights of $\chi_r\otimes\chi_s$. With $d_{N,J}$ the spatial dimension of highest weight $(N+J,N-J)$ on $B$ modes, put
\[
                 D_J=D_r(B)D_s(B)/d_{N,J}.
\]
By the twirl proof of (5) of thirdstep.md,
\[
                 \mathbb E_V|L|^2\le \sum_J D_J\omega_J |p_J| .  \tag{4}
\]
Also define $p_J^\sharp$ by projection of $X$ to the harmonic labels $i+j\le d_0$ of Section 1 of rectangular.md. The right side with $|p_J-p_J^\sharp|$ bounds the mean square error of this projection. Indeed the crossed retained and discarded transforms vanish by (5)–(6) there, an identity for all color matrices and hence their individual spin coefficients by orthogonality. These formulas work for unequal counts and complex $X$.

For small enough fixed $c_0>0$ and each sufficiently small fixed $\epsilon>0$ we shall use
\[
 \begin{array}{ll}
   D_J\le m^{C'} e^{(1/B_0+\epsilon)J^2/m},&
   \omega_J\le m^{C'} e^{-(1/(2A_0)-\epsilon)J^2/m},\\
   |p_J|\le m^{C'}e^{-J^2/[m(C_0+\epsilon)]}
            & (J\le c_0m).
 \end{array}                                                       \tag{5}
\]
There are also for **every** fixed $c>0$ constants $\gamma_c>0$ with
\[
      \max_{J\ge cm}(\omega_J+|p_J|+D_J\omega_J |p_J|)
                                       \le e^{-\gamma_c m}.       \tag{6}
\]
Constants are uniform over the retained integrands. The small $c_0$ in (5) may depend on the fixed parameters. Section 2 checks that (6) has no unexamined intermediate range as parameters approach the transition.

The dimension and input estimates use $I_b(y)=2D(b,N/m)-D(b,N/m+y)-D(b,N/m-y)$ for $0\le y\le N/m$. Uniformly in $J$,
\[
            D_J\le m^{C'} e^{m I_1(J/m)},\qquad
       \omega_J\le m^{C'} e^{-m I_\alpha(J/m)/2} .                \tag{7}
\]
Indeed use Stirling and the spatial dimension formula (2) of twocopy.md with $m$ there replaced by $B$. Replacing dimension ratios by their limits with $O(1/m)$ errors costs at most $O(\log m)$ in log. For the input take two identical Gaussian colors with pair parameter tuned to mean $N$ each. Selecting counts $r,s$ costs at most polynomial by Stirling and $|k'|=O(\sqrt{m\log m})$. In the total-$2N$ component the real rotation invariant line has at least inverse polynomial mass on the extreme magnetic line whenever present, by (4) of residual.md. Consequently the spin weight is at most a polynomial times the probabilities of counts $N\pm J$, giving (7) as in Section 2 of fixedplane.md. The density $N/m=x+O(\sqrt{\log m/m})$. Taylor gives the first two estimates of (5).

## 2. Measurement spin, including the shrinking gap

By positivity,
\[
       |p_J|\le
        \operatorname{tr}\left[(W_1^\dagger W_1\otimes W_2^\dagger W_2)
                       \Pi_{r,s}\Pi_J\right]                    \tag{8}
\]
on **all $m$ modes**, where $\Pi_{r,s}$ selects the two counts and $\Pi_J$ the spin. First use the corresponding expression with the three matched modes projected to vacuum and a trace Cauchy–Schwarz. Namely sum the inner products of the two product maps applied to the two weight lines in corresponding spatial basis vectors. Their squared norms sum to the diagonal spin traces with the integrands in the respective orders. These traces are equal by color exchange. The three-mode vacuum projection commutes with total color counts and spin, acting as a color singlet, so dropping it gives (8).

Each $W_i^\dagger W_i$ in (8) is a product of displaced centered states. Up to a common rotation in each color their fields and translations from (7) of packet.md differ from $A,M$ by a total squared norm $O(\log m)$, by the retained windows. The two rotations include signs at the two angular peaks. Let $\nu_j$ be the centered states of recenter.md at the exact field. Use a transverse generator $H_\varphi$ as in opposite.md and the site total $\mathcal N$. For any fixed $\sigma\ge0$ and $\delta$ with $a e^{\delta+\sigma/2}<1$ with margin, put
\[
      G(\delta,\sigma)=\max_\varphi
        \left[\,\log\operatorname{tr}\nu_j^{\otimes2}
                           e^{\delta\mathcal N+\sigma H_\varphi}\,\right].
\]
Here the brackets are the site average, taken **before** the phase maximum. We have
\[
  \log |p_J|\le O(\log m)+O(\sqrt{m\log m}(|\sigma|+|\delta|))
                +m G(\delta,\sigma)-2N\delta-\sigma J .          \tag{9}
\]
Dephase the two totals and use positivity as in (4) of logdegree.md. The diagonal magnetic element is at least $e^{(J-|k'|)\sigma}/m^{C'}$ by retaining in (7) of twocopy.md the binomial factors of the equal smaller count $J-|k'|$ and using the Legendre bound there. Extra diagonal cosh factors are at least one. The change from the two integrands to the common states up to rotations costs the first two errors. Here are details for this uniformity.

For each local field or translation difference of size at most one, on the indicated compact transform ranges the log trace changes by at most a constant times the difference times $|\sigma|+|\delta|$. Indeed the state formula in (2) of recenter.md and its first derivatives give bounded exponential number moments in absolute weighted trace norm, with a small exponential margin. The thermal displacement $\sqrt a(A-M)$ at the centered click is bounded, and in the subtracted coherent term the factor $R_j$ absorbs the growing displacement since $a(e^{\delta+\sigma/2}-1)<1-a$. For derivatives, one may use the coherent Gaussian integral for the displaced thermal, differentiating its Gaussian density, and the normalized coherent series for the rank-one term, allowing a polynomial in the displacement. At vacuum use only the shifted vacuum. These bounds apply also along the segment of the two field and translation pairs by bounded derivatives of the click map. The trace is bounded below by Jensen and the uniform first moments. At zero transform the derivative with respect to the data vanishes by trace one. This proves the Lipschitz assertion. Sum by Cauchy–Schwarz. At larger local deviations the log upper cost is $O(1)$ plus a constant times the squared deviation by domination by the displaced thermal term or displaced vacuum. Their sum is $O(\log m)$. For a negative transform the same bounds use exponential base at least one and the original centered trace has bounded log from below. This proves (9).

At $\delta=0$ the averaged quadratic coefficient is at most $C_0/4$, the linear one zero and cubic remainder uniform, by centering. Thus (9) at $\sigma=2J/[m(C_0+\epsilon/2)]$ proves (5) after absorbing the linear error into a small quadratic and $O(\log m)$. This alone gives exponential decay of $|p_J|$ beyond every fixed fraction, by choosing a small fixed positive $\sigma$.

For the joint estimate at positive fractions bounded away from zero as parameters approach criticality use (9) with $\delta=\log(w/p)$ and $w<e^{-\sigma/2}$, exactly as in Section 4 of fixedplane.md. In the limit of typical laws then parameters tending to the transition, the sites are vacuum or the positive geometric state. The best limiting bound is $-I_M$ of (12) of twocopy.md, including the number coefficient cost. For precision, the limiting log trace is $p\log H(w,\sigma)-2p\log(p/(1-p))$ before subtracting $2\rho\delta$. Compactness supplies a finite list achieving a strict joint gap with (7), by (13) of twocopy.md. This is the use of its integer certificate.

It remains to get a range of validity for the central estimate **uniform up to a fixed fraction**. Work first at the ideal distribution for each fixed parameter. Write $y=J/m$ and set $N/m=x$ in rate calculations. At the limiting critical parameters, optimize (9) locally in $\delta,\sigma$ as in (12) of twocopy.md. At zero tilt the number variance is strictly positive and the transverse variance is $C_0/2>0$ at the limit. The two components have zero covariance. Thus the local optimal tilts are analytic with $\delta=d_* y^2+O(y^4)$ and $\sigma=2y/C_{0,\mathrm{crit}}+O(y^3)$ by evenness. Use the trial $\delta=d_* y^2,\ \sigma=2y/C_0$ at the nearby parameters. At the limit the loss relative to the optimum is $O(y^6)$ by stationarity. By (2) of rates.md the joint log bound including (7) therefore has quartic coefficient strictly negative at the limiting critical point.

For clarity one may use the critical point of the **same** $\rho$ as the varying parameters to set $d_*$, so all limiting errors below are uniform on a compact interval of positive $\rho$. The linear term in the joint estimate is zero. Its quadratic coefficient is at most $-(1/C_0+1/(2A_0)-1/B_0)$ by (9), uniformly in phase. This is negative of order at least $\ell$ in magnitude. In fact with $D_0$ of radial.md, $C_0=x(1+u)+u^2(1+\ell)dz/d\ell$ by (9) of recenter.md, where the derivative holds $d$ fixed. Thus $C_0$ uses $dz/d\ell$ at fixed $d$, even when expansions of the value of $z$ are written at fixed $u$. Since $u=(1+\rho)/(1+\ell)-1$ its derivative at fixed $d$ is $-(1+u)/(1+\ell)$. Inserting the expansions preceding (5) of radial.md gives
\[
    1-D_0 C_0=
      \left(\frac{2u^3+8u^2+11u+4}{2u(1+u)^2(u+2)}
                       -\frac{u+1}{u(u+2)}\right)\ell+O(\ell^2).
                                                                    \tag{10}
\]
The numerator over the common denominator is $2u^2+5u+2>0$. The cubic coefficient is $O(\ell)$ uniformly in phase. Mixed terms with a single hopping generator vanish by centering, since a number factor can act on only one color in the mixed quadratic derivative. For the third hopping moment both colors have an odd polynomial of degree at most three, with expectation $O(|A_i|)$ by displacement and vanishing at zero amplitude. Hence their averaged product is $O(\ell)$. All fourth coefficients converge to those at the limit, and the fifth remainders are uniformly bounded by the exponential number moments. These arguments hold phase by phase before taking any maximum. The upper log rate for small fixed $y$ is consequently at most
\[
                          -c\ell y^2+C\ell y^3-c' y^4 .
\]
This proves the required strict gap on a fixed small interval up to the region of the finite-list argument. For each fixed nearby point one can now take sufficiently small empirical tolerances. The centered linear terms vanish exactly, the Taylor coefficients are continuous under the stipulated convergence, and the count discrepancies $O(\sqrt{m\log m})$ in the exponent estimates do not affect any strictly positive limiting spin fraction. This proves (6).


## 3. Truncating the rotation harmonics

We prove that the normalized scalar (2) can be dropped at $|r-s|>K_2\log m$ and otherwise projected to $i+j\le d_0=\lceil K_3\log m\rceil$ with any specified inverse polynomial error in mean square. The two constants are chosen in order. In particular any polynomial loss depending on $K_2$ in the projection proof is harmless. By (3)–(6) the original mean square itself costs at most a fixed polynomial.

Write $F(T)$ for the two-color transform of $X,X^\dagger$ on the block $(r,s)$ with exchanged output counts, as in (8) of secondstep.md. For $T=U e^{\lambda' \sigma_z/2} V'$ with $U,V'$ unitary of determinant one and $\sigma_z=\operatorname{diag}(1,-1)$, write $\omega$ for the modulus of the off-diagonal entry of $U V'$. We need at small angles the bounds below:
\[
 \begin{split}
     |F(T)| &\le m^{C_3}\exp[C_3 m(\lambda')^2-c_3m\omega^2],
                   &&0\le\lambda'\le c_3,\\
     |F^\sharp(T)| &\le m^{C_4}
       \exp\left[m\{(C_0+\epsilon)(\lambda')^2/4-c_4\omega^2\}\right],
                   &&0\le\lambda'\le c_4,\quad |r-s|\le K_2\log m .
 \end{split}                                                       \tag{11}
\]
Here $C_4$ may depend on $K_2$ but **not** $K_3$ for sufficiently large $m$ at each fixed $K_3$. The constant in the first line need not be sharp.

### The original transform

Select counts on both sides by diagonal Fourier phases, using full spatial total for each color. Project the matched modes in both colors to vacuum. The two vacuum projections can be collapsed to one since they commute with the entire color action. Write $T$ between its two unitary factors, absorbing the Fourier phases into them, and split its positive diagonal factor into equal halves. Between the halves insert the matched vacuum integral of Section 3 of packet.md for both colors. We now have an integral of products of site Hilbert–Schmidt tests. Each site compares two tensor products of the normalized maps $W_1,W_2$, in the two opposite orders, with unitary color factors and half-diagonal tilts on the input side, and a displacement between them. This follows by taking the trace first on all modes. The displacement measure has integrable Gaussian modulus of fixed dimension. Phases multiply rows or columns of the two-color matrix and leave $\omega$ unchanged.

The product of norms of the tilted Hilbert–Schmidt vectors is at most $m^{C}\exp[Cm(\lambda')^2]$. For each squared norm take the log trace in the product of two site states against a conjugate of $\Gamma(e^{\lambda'\sigma_z/2})$. In the exact centered data the first derivative vanishes at each site, since the two numbers agree and the cross one-point term vanishes. The second derivatives are uniformly bounded as in (9). The perturbed integrands cost $O(\log m)+O(\sqrt{m\log m}\lambda')$ in log by that same argument.

On a positive fraction of clicked sites use $|A_i|$ in a compact interval inside $(0,\infty)$ and the three scaled frame entries bounded. Normalize each tilted vector by its norm. At zero tilt and exact central integrands up to phases the modulus of the site inner product is at most $1-c\omega^2$, **uniformly over the two displacement amplitudes**. Here are details. The two central operators are of the form
\[
                  |v\rangle\longmapsto
         \mathrm{const}\,e^{-\sqrt a\bar h v}
                      (|\zeta+\sqrt a\,v\rangle-|0\rangle)
\]
on the two clicked outputs, with possibly different common phases for each operator. Equality requires the Hilbert–Schmidt maps to be proportional. Test on arbitrary coherent input pairs. Ratio of output coefficients with occupations $(2,1)$ and $(1,1)$ gives the first affine amplitude divided by $\sqrt2$, and $(1,2)$ gives the other. Thus the two affine amplitudes must agree as functions of the input. In particular the connecting unitary is identity, the displacement is fixed by the constant terms, and equality of the remaining scalar exponentials forces the difference in $\zeta$ to equal $a$ times the difference in $h$ in each color. Indeed $D_b|v\rangle=e^{-|b|^2/2-\bar b v}|v+b\rangle$ with unnormalized kets. Since $\zeta-ah=tA\ne0$ at these sites, the phases must agree and the displacement is zero. The same coefficient argument gives an injective first derivative modulo scalar on the relative unitary, relative phases and displacement at equality. More explicitly, an infinitesimal affine difference must vanish by the two ratios, forcing the unitary generator to vanish and fixing the displacement by the changes of the two coherent amplitudes. The scalar exponent coefficients then force the relative phase derivatives to vanish by $tA\ne0$. This gives a quadratic loss by Taylor of the squared distance of unit vectors modulo phase. All derivatives exist in Hilbert–Schmidt norm by exponential moments. On compact sets away from equality use continuity. For unbounded displacements matrix elements tend uniformly to zero by finite-rank approximation of the compact families of input vectors and the polynomial times Gaussian displacement formula on finite occupations. These arguments prove the bound.

The perturbation of either normalized vector from its zero-tilt aligned data is $O(\lambda'+\sqrt{\log m/m})$ on these sites, uniformly in the displacement by unitarity. The squared distance inequality therefore preserves a loss $c'\omega^2$ at log cost $O((\lambda')^2+\log m/m)$ per site. Multiplying and integrating proves the first line of (11). Formal traces with positive tilts here can equivalently be taken after damping the input radial variables slightly and passing to the limit by the indicated exponential moment bounds. The matched projection commutes with the positive tilt on the number sectors, so placing the Weyl displacement between the tilted test vectors involves no unbounded conjugation by that tilt.

### The projected transform

On $T=\left(\begin{smallmatrix}1&u\\v&1\end{smallmatrix}\right)$ use (5) of rectangular.md,
\[
          F(T)=\sum_{i-j=r-s} c_{ij} u^i v^j
                            G_{r-i,s-j,B+i+j}(uv).              \tag{12}
\]
The coefficients are **nonnegative**. At the leading term of each ladder (6) there pairs the reduced harmonic tensor with its adjoint. Explicitly $c_{ij}=\binom r i\binom s j$ times the squared Hilbert–Schmidt norm of its harmonic projection after $r-i=s-j$ particle reductions. The projected transform retains $i+j\le d_0$. At a general $T$ divide each row by its diagonal entry to use (12), paying $T_{11}^r T_{22}^s$. For small real $\lambda'$ evaluate at the transverse boost $T=\exp(\lambda'\sigma_x/2)$, where $\sigma_x$ interchanges the colors. The spin matrix entries are bounded by $e^{\lambda'J}$. Thus (5) and the exponential bound on $|p_J|$ in (6) imply
\[
                 |F(T)|\le m^{C_5}
                                 e^{m(C_0+\epsilon')(\lambda')^2/4}
\]
for arbitrarily small fixed $\epsilon'>0$ and correspondingly small $\lambda'$, by completing the square. With $w=\tanh(\lambda'/2)$ this gives
\[
           \sum_{i+j\le d_0} c_{ij} w^{i+j}
                     \le m^{C_6} e^{m(C_0-B_0+2\epsilon')w^2}    \tag{13}
\]
on a small interval $0\le w\le c_{\epsilon'}$. Indeed (7) of rectangular.md shows that the log of the diagonal prefactor times the flat factor in (12) is
\[
       (N+rs/B) w^2+O(1+d_0 w^2+m w^4),
               \qquad (N+rs/B)/m=B_0+o(1).
\]
Use positivity of all terms. The $d_0 w^2$ error is absorbed at sufficiently large size. All polynomial powers in these bounds are independent of $K_3$.

For complex angles with small $\lambda',\omega$ write $u=T_{12}/T_{11},v=T_{21}/T_{22}$. Put $w=( (|u|^2+|v|^2)/2)^{1/2}$. Then
\[
    |u|^i|v|^j\le 2^{|r-s|/2}w^{i+j},\qquad
      \operatorname{Re}(uv)\le(\lambda')^2/4-\omega^2+
                                            O((\lambda'+\omega)^3),
     \quad w^2\le(\lambda')^2/4+\omega^2+O((\lambda'+\omega)^3).
\]
For the last two, strip diagonal unitary phases and expand the positive factor in the polar decomposition. The first-order off-diagonals are $b+h,-\bar b+\bar h$ with $|b|=\omega,\ |h|\le\lambda'/2$. The first bound uses $i-j=r-s$. The log moduli of the diagonal and flat factors are bounded above by
\[
            (N+rs/B)\operatorname{Re}(uv)+
      O(1+|r-s|\lambda'+d_0 w^2+m w^4),
\]
using $T_{11}T_{22}=(1-uv)^{-1}$ and (7) of rectangular.md. The price $2^{|r-s|/2}$ costs a polynomial at the retained differences. Thus (13) gives the second line in (11), since the coefficient on $\omega^2$ before small allowances is $C_0-2B_0<0$. For $\omega$ bounded away from zero, the flat unitary loss in (8) of rectangular.md applies with an exponential bound and small fixed perturbation, as in (7) of logdegree.md. Write the leading monomial as $T_{12}^i T_{21}^j$ so no diagonal divisor is used there. The coefficients cost $\exp[O_{K_3}(\log^2m)]$ by trace norm contraction and the binomials. This proves (11).


## 4. Inverting at logarithmic degree

First bound the original trace terms in (4) above $T_1\sqrt{m\log m}$. By (3), (5) and (6) their total can be made smaller than any prescribed inverse power by taking $T_1$ sufficiently large. At lower spins, use ordinary $SU(2)$ inversion (9) of secondstep.md with $\lambda'=0$. The polynomial factor $D_J$ is bounded by a fixed power depending on $T_1$. On angles $\omega>T_2\sqrt{\log m/m}$ take the first line of (11), with $T_2$ sufficiently large after $T_1$. On the remaining angles $|u|,|v|\le T_3\sqrt{\log m/m}$ for some fixed $T_3$. All coefficients in (12), including the flat polynomials, are nonnegative. Evaluate at equal arguments $2T_3\sqrt{\log m/m}$ using the real boost bound before (13), which costs at most a fixed polynomial. The diagonal factors on the unitary have modulus at most one. Every term has degree at least $|r-s|$, so on this region one gains $2^{-|r-s|}$. Choosing $K_2$ sufficiently large now proves the omission assertion.

Keep the remaining differences. For the projected transform $|p_J^\sharp|$ has the last bound of (5) with a possibly larger fixed polynomial independent of $K_3$, by (11) and (9) of secondstep.md at $\lambda'=2J/[m(C_0+\epsilon)]$, using $\epsilon$ with slack in (11). For spins beyond a fixed small fraction,
\[
                      D_J |p_J^\sharp|
                              \le \exp[O_{K_3}(\log^2m)] .
\]
Use (2) and the proof of (4) of rectangular.md with trace norm at most one and shifted arguments up to $O(\log m)$, giving
$\|X^\sharp\|_{\rm op}\le e^{O_{K_3}(\log^2m)}/\sqrt{D_r(B)D_s(B)}$.
The magnetic matrix unit has trace norm $d_{N,J}$. Consequently the same spin and angle deletions as above work for the difference of transforms, choosing possibly larger $T_1,T_2,T_3$ **after** fixing $K_2$ but before choosing $K_3$. At the remaining small angles (12) for the difference has only nonnegative coefficients of degree greater than $d_0$. The same evaluation at doubled arguments gives the gain $2^{-d_0}$ times a fixed polynomial. Taking $K_3$ large proves the mean-square truncation bound.

Only polynomially many ordered pairs of counts occur in (6) of packet.md. In their central integrals, all remaining factors after normalizing as in (2) are bounded by polynomials times $W_*$ by Section 1. Thus the projected scalar accuracy, and the additional polynomial computation accuracy of packetcost.md, can be chosen to give (1) by the triangle inequality. The same estimates with the original scalar bound in (4) give
\[
           \mathbb E_V |P^{\rm cent}|^2\le m^{C_7} W_*^2,       \tag{14}
\]
where $P^{\rm cent}$ restricts the amplitudes of (6) of packet.md to the central integrands before squaring. The power here may depend on the chosen omission window. The estimator may be made real and nonnegative by taking the real part and then the positive part. The exact target is nonnegative and this can only reduce absolute error.

