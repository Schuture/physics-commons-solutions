# Random wavefronts beyond pointing error

**Theorem 15. Proved.** The symmetry of a fluctuating wavefront can change the photon exponent even at fixed pupil, width, rms phase error and focal-plane readout. A fresh Gaussian defocus of a circular pupil gives optical log coefficient **$10/7$**, whereas independent Gaussian curvatures of the two axes give **$7/4$**. The camera coefficient is 2 for both. The hardest angular frequency for defocus at fixed width and fixed noise is asymptotic to $3m/7$. The result concerns unrecorded phase fluctuations before any measurement, with no temporal coherence of the fluctuation across photons.

## 1. Instrument model and a finite formula for the exponent

Use the target, support, loss, photon budget, efficiencies and flat pupils of [THEORY](THEORY.md). Conditional on the object point and the error draws the input is the unit pupil vector
$$
 e_{\Delta u}(t)\,
 \exp\left[-i Z\cdot t-i\sum_{\nu\in\mathcal V} B_\nu Q_\nu(t)\right].
                                                                        \tag{A1}
$$
Here $Z\sim N(0,\sigma_1^2 I_d)$ and $B_\nu\sim N(0,\sigma_\nu^2)$ are independent real Gaussian variables, with standard deviations between 0 and $1/4$. Every photon has fresh draws. All laws and the finite list of fixed real polynomials are known. The draws are not. Any common known static phase can be removed before the optical choice. In the comparison the camera sees (A1) including its fluctuations. No other noise is needed for the theorem.

We allow a fixed invertible linear change of pupil coordinates $T=T(t)$. In one dimension use $T=t$. In two dimensions use two real coordinates or a complex conjugate pair, for example $t_1+i t_2,t_1-i t_2$. The monomials below mean ordinary polynomial expressions in the two variables, which are algebraically independent over the complex coefficients. Write $T^\nu$ for a monomial, $\nu^*$ for the index of its conjugate on the pupil. Require
$$
 Q_\nu=T^\nu,\qquad \nu=\nu^*,\qquad
                  2\le|\nu|\le S
$$
for fixed $S$. Thus the list includes arbitrary real Cartesian monomials in real coordinates, or powers of $|t|^2$ for the displayed complex coordinates. A fixed scale or removal of a piston from a phase polynomial has the same interpretation by rescaling the standard deviation or dropping a scalar phase. The constants below can depend on the coordinate change and fixed list. More general covariance upper bounds are given in §5.

Set $a=\Delta/m$, $L_0=\log(1/a)$, $L=m L_0$ and put
$$
 w=\max(a,\sigma_1/\sqrt m),\qquad b_\nu=\sigma_\nu/\sqrt m .
$$
For a multi-index $I$ define
$$
 \begin{split}
 W(I)&=\max_{A+\sum_\nu k_\nu\nu=I}
                   w^{|A|}\prod_\nu b_\nu^{k_\nu},\qquad H(I)=-\log W(I),\\
 H_\alpha&=\max_{I+J=\alpha}\min\{H(I),H(J)\},
 \qquad H_*=\min_{|\alpha|=m} H_\alpha .
 \end{split}                                                            \tag{A2}
$$
Here $k_\nu$ and all coordinates are nonnegative integers. A zeroth power equals one. $W$ is positive, $W(0)=1$, $W(I^*)=W(I)$ and $W(I+J)\ge W(I)W(J)$. The first maximum includes the representation using only unit powers. Both optimizations are finite. The first can be computed by adding a unit coordinate or any one allowed $\nu$ to a smaller index. The second chooses which two factors of a product will interfere.

Uniformly as $m$ grows, for all powers and all widths $0<\Delta\le1/4$,
$$
 \boxed{\displaystyle
 \begin{split}
  2L-2H_*-Cm &\le \log(\eta_Q n_Q)
                  \le 2L-2H_*+ C L/\log m,\\
  \log(\eta_D n_D)&=2L+O(m+\log(1/\Delta)).
 \end{split}}                                                           \tag{A3}
$$
All optical measurements including joint ones are allowed in the first comparison. Separate finite polynomial measurements attain its upper bound. For $\log(1/\Delta)=O(\log m)$ both optical errors are $O(m)$. The errors are $o(L)$ without this qualification. At $\mathcal V=\varnothing$ one recovers $H_*=\lfloor m/2\rfloor\log(1/w)$, already proved with the smaller remainder in THEORY. We give the implications of (A2) next, then prove (A3).

## 2. Focus and astigmatism on a disk

Take just one nondegenerate real quadratic form $Q(t)$ in two dimensions with standard deviation $\sigma_2$. It is the product $T_1 T_2$ in some fixed allowed coordinates, up to an overall sign. Indeed diagonalize the symmetric matrix and rescale. For equal eigenvalue signs use conjugate factors of the sum of two squares. For opposite signs use two real factors of the difference. In particular this covers circular defocus $|t|^2$ and single-axis astigmatism $t_1^2-t_2^2$ with a fluctuating coefficient. Define
$$
 B=\max(w^2,\sigma_2/\sqrt m),\qquad
 \gamma=\frac{\log(1/B)}{\log(1/w)}\in[0,2] .
$$
Then $W(i,j)=w^{|i-j|}B^{\min(i,j)}$. The formula becomes
$$
 \begin{split}
 \frac{H_*}{\log(1/w)}&=m h(\gamma)+O(1),\\
 h(\gamma)&=\begin{cases}
                1/(4-\gamma),&0\le\gamma\le1,\\
                \gamma/(2+\gamma),&1\le\gamma\le2.
             \end{cases}
 \end{split}                                                            \tag{A4}
$$
Thus the normalized optical log cost is $2-2h(\gamma)\log(1/w)/L_0+o(1)$. With no tilt the scale inside the power for retaining the clean exponent is $\sigma_2=\Delta^2/m^{3/2}$. More precisely, full retention requires and suffices that $\log^+(\sigma_2 m^{3/2}/\Delta^2)=o(L_0)$. At fixed positive width and defocus, $\gamma\to1/2$ and the coefficient is $10/7$. Even if the width shrinks superpolynomially at fixed defocus and no tilt, the coefficient is $3/2$. In contrast, any fixed positive independent Gaussian tilt gives 2 in the latter regime.

**Optimization.** Work in units of $\log(1/w)$ and allow a continuous split of $(p,q)$ where $p\ge q$, $p+q=m$, $d_0=p-q$. The function to balance is $|i-j|+\gamma\min(i,j)$. If the two signed differences in the split have the same nonnegative sign, their costs sum to $d_0+\gamma q$. Half of each index attains the best minimum $(d_0+\gamma q)/2$. For opposite signs write the two differences as $d_0+t,-t$, $0\le t\le q$. The two costs are
$$
                 d_0+t+\gamma y,\qquad t+\gamma(q-t-y),
                          \quad 0\le y\le q-t .
$$
If $\gamma(q-t)\ge d_0$ the best minimum is the average, nondecreasing in $t$. Otherwise it is $t+\gamma(q-t)$. For $\gamma\le1$ the best opposite-sign value is $q$. The minimum over target indices of the better of the two types is then at $d_0=(2-\gamma)q$. For $1\le\gamma\le2$ the best opposite-sign value for $d_0\le\gamma q$ is $q+(\gamma-1)d_0/\gamma$, decreasing in $d_0$ at fixed total. For $d_0\ge\gamma q$ it is $\gamma q$, no greater than the same-sign optimum. The minimum occurs at $d_0=\gamma q$. Substitution gives (A4). Rounding a split at a fixed integer target changes each cost by $O(1)$, since both coordinates have Lipschitz constant at most one and one rounds inside their individual intervals. Changing a continuous target to a nearest integer one costs $O(1)$ too, by adjusting the split by the target difference in each coordinate. In circular coordinates the signed difference is exactly the angular order up to sign. This gives $d_0/m\to3/7$ in the fixed-defocus example. In §4 the real testing polynomial at this index has that angular order and exact total degree $m$.

**Comparison at equal phase variance.** With independent terms $B_x t_1^2+B_y t_2^2$ of equal standard deviation $\sigma_2$ in Cartesian coordinates the coefficient is
$$
              2-\frac{\log(1/B)}{2 L_0}+o(1).                    \tag{A5}
$$
Indeed $H(i,j)=(i+j)\log(1/B)/2+O(\log(1/w))$ by using pairs of like coordinates and accounting for parity. Balance the total degrees. This gives $7/4$ at fixed positive width and curvature powers and zero tilt. For a uniform disk, the variances over the pupil of $|t|^2$ and $t_1^2$ are $1/12$ and $1/16$ respectively, by radial and angular integration. After piston removal the mean integrated phase variance is therefore matched by using independent standard deviations $\sqrt{2/3}$ times that of the single defocus. This constant leaves the two distinct exponents unchanged. The two curvatures are equivalent to independent focus and astigmatism in the chosen orientation. In one dimension a single fluctuating quadratic phase already gives (A5), by the same pairing calculation.


## 3. An attaining receiver

Let the dual coordinates $U=U(u)$ be defined by $t\cdot u=\sum_j T_j(t)U_j(u)$. Conjugation acts on their indices by the same involution. All polynomial coefficient bounds from THEORY §2 still hold with cost $e^{CD}$ in either coordinate system, by the fixed invertible substitutions. Use pupil degree
$$
             D=\left\lceil C_S L/\log m\right\rceil
$$
with a sufficiently large fixed constant. We give explicit tail estimates to justify this choice. In particular it does not depend on the error strengths.

For $|I|\le m$ let $v_I$ be the Riesz dual to the monomial $T^I$ on this block, multiplied with the phase and factorial such that
$$
 \langle v_I,T^J\rangle
   = {\bf1}_{I=J}\,i_{\rm imag}^{|I|} I!\Delta^{-|I|}
               \quad (|J|\le D),\qquad
 \|v_I\|\le e^{CD} a^{-|I|}.
$$
Here the inner product is linear on its right. Before fluctuations, $\langle v_I,e_{\Delta u}\rangle$ equals $U^I$ up to an error at most $e^{CD}a^{-|I|}\Delta^{D+1}/(D+1)!$ by Taylor. For an index $\alpha=I+J$ take a maximizing split in (A2) and form the kernel $O=|v_{I^*}\rangle\langle v_J|$. Its unperturbed mean estimates $U^\alpha$. Use Hermitian real and imaginary parts of the resulting kernel to handle complex means.

For this proof write the full phase excluding the object as $\sum_\ell X_\ell P_\ell(t)$, with $P_\ell$ the original Cartesian linear coordinates and all the $Q_\nu$. The independent $X_\ell$ have deviations $\tau_\ell$. The averaged projector kernel is multiplied by
$$
 M(t,s)=\exp\left[-\tfrac12\sum_\ell
                  \tau_\ell^2(P_\ell(t)-P_\ell(s))^2\right].
$$
Multiply $O$ by $1/M$ truncated after terms of exponential order $D$, to give $K$. This is a polynomial kernel of degree at most $(2S+1)D$ on each side. Since the exponent is uniformly bounded on the pupil, the multiplier remainder is at most $C^{D+1}/(D+1)!$. Thus the expectation of $K$ after all fluctuations differs from the desired mean by at most
$$
                e^{CD} a^{-2m}(C/D)^D=o(e^{-3L})
$$
for large enough $C_S$. Taylor error in the point means was included here. In fact $D\log D\ge C_S L$ and $D=o(L)$.

We now bound the root second moment, which is more important than the operator norm. For either the real pupil phase in (A1) or its negative write the corresponding plane wave as $\psi$. Its expansion in powers $T^A$ can be truncated to total degree $D$, with the following two properties.

* The rms of any retained coefficient of index $A$ is at most $e^{CD}W(A)$ uniformly in the object. For a proof, use the product series of the exponential in the phase terms and the coordinate components of the linear part. For powers of total count $h=O(D)$ their joint rms before factorials is bounded by the product of the corresponding scales $C(\Delta+\sigma_1\sqrt D)$ or $C\sigma_\nu\sqrt D$, raised to their multiplicities. This follows by Hölder's inequality and the Gaussian moment estimate, also for the two correlated linear coefficients after a complex change of coordinates. Each of these scales is at most $CD$ times the corresponding weight $w$ or $b_\nu$, since $D\ge m$. For multiplicities $k_i$ the cost $(CD)^h/\prod_i k_i!$ is at most $e^{C'D}$ by the exponential series in finitely many variables. Each product of weights is at most $W(A)$. Sum over at most polynomially many multiplicities.
* The omitted tail, measured by the sum of rms moduli of terms on any fixed bounded coordinate box, is $\le e^{-10L}$ by increasing $C_S$. Indeed a term of total degree above $D$ requires exponential order $h>D/S$. At order $h$ the absolute sum in rms is at most $(C\sqrt h)^h/h!\le(C'/\sqrt h)^h$ by the same Gaussian bound with fixed bounded scales and the multinomial theorem. The sum over $h>D/S$ is at most $\exp[-D\log D/(4S)]$ for all sufficiently large $D$. In particular the series is legitimate in the required rms norm.

For each term in $K$ expand all multiplier polynomials in $T(t),T(s)$. A quadratic in differences of a linear phase contributes two unit powers across the two sides and a quadratic in differences of $Q_\nu$ contributes two powers of that monomial across them. At exponential orders $n_\ell$ the coefficients, including expansion of all these products, have absolute sum bounded by
$$
           e^{CD}\prod_\ell w_\ell^{2 n_\ell},
       \qquad w_\ell=w\ \text{for linear terms},\quad
                         w_\ell=b_\nu\ \text{for }Q_\nu .
$$
Indeed $\tau_\ell^2\le m w_\ell^2$ and $\prod m^{n_\ell}/n_\ell!\le e^{Cm}$. Fixed changes of basis cost at most $e^{CD}$. For the resulting rank-one term the vector at the output costs its norm times $e^{CD}$ on the bounded pupil. On the incident side the matrix element, for example $\langle v_J,T^A\psi\rangle$, must retain the suppression $W(J)$ **after** including multiplier weights. To justify using the dual, discard terms where the multiplier alone has degree above $D/2$ on either side. Their total operator norm is at most $e^{CD}a^{-|\alpha|} e^{-10L}$ by the exponential tail from orders above $D/(4S)$ with absolute coefficients. For the rest, discard the terms of $\psi$ above degree $D/2$, whose error obeys the same bound by enlarging $C_S$ once. The product now has degree at most $D$. It contributes only if $A\le J$ coordinatewise, and the needed coefficient of $\psi$ has rms at most $e^{CD} W(J-A)$. The weights assigned to the incident multiplier times $W(J-A)$ are at most $W(J)$ by concatenating representations in (A2). Factors assigned to the output are at most one. This reasoning also applies to $K^*$ and to conjugated indices.

Since $W(J),W(I)\ge a^m$ the discarded errors are harmless. The triangle inequality gives
$$
   \|\|K\psi\|\|_{L^2}+\|\|K^*\psi\|\|_{L^2}
       \le e^{CD}a^{-|\alpha|}e^{-H_\alpha}
       \le e^{CD}a^{-m} e^{-H_*}.                                 \tag{A6}
$$
For the last inequality extend $\alpha$ to any index of degree $m$. Removing a unit from one part of a split decreases its $H$ by at most $\log(1/w)$ since $W(A+e_j)\ge w W(A)$. This gives $H_\alpha\ge H_*-(m-|\alpha|)L_0$. Summing the two root costs therefore suffices uniformly over the full vector. Use separate spectral settings for the two Hermitian parts, convert from $U^\alpha$ to the real orthonormal basis and charge all settings as in THEORY §2. Conversion costs at most $e^{Cm}$ and the discarded biases vanish after conversion. This proves the upper bound in (A3).


## 4. Joint lower bound by differentiating the hard image

This direction gives an $O(m)$ log error without any relation between $m$ and $\Delta$. Choose an index $\alpha$ of degree $m$ attaining $H_*$. Use the differential operators $\partial_{U_j}$ dual to the linear coordinates $U$, i.e. the constant directional operators satisfying $\partial_{U_j} U_i=\delta_{ij}$, extended complex linearly. Put
$$
       g(u)=(1-|u|^2)^m,\qquad
           P(u)=\partial_U^\alpha g(u).
$$
By integration by parts $P$ annihilates every lower-degree polynomial, and
$$
        \int U^\alpha P\,d\lambda=(-1)^m\alpha!\int g\,d\lambda.
$$
All required derivatives of $g$ of order below $m$ vanish at the boundary. The last display implies $\|P\|_2\ge e^{-Cm} m^m$, since $\alpha!\ge m!/d^m$, $|U|\le C$ and $\int g\,d\lambda\ge e^{-Cm}$ on a fixed inner ball. Choose the larger of the real and imaginary parts in $L^2$ and normalize it to norm one, calling it $H$. For circular coordinates $g$ is rotation invariant and $P$ has angular character of order $\pm(\alpha_1-\alpha_2)$ by transformation of the derivatives, giving the stated real angular frequency. The probabilities
$$
   d\mu_\pm=\left[1+\tfrac12\left(|H|-\int |H|d\lambda
                                              \ \pm H\right)\right]d\lambda
$$
dominate $\lambda/2$ and have target separation one. This uses $\int |H|d\lambda\le1$ and mean zero. Thus the testing comparison of THEORY §3 applies.

The contrast kernel after the averaged phase equals the integral against $H\,d\lambda$. Integrate its derivatives onto the point projector. Each derivative introduces a factor $-i_{\rm imag}\Delta(T_j(t)-T_j(s))$ up to the integration sign. Since the normalizing denominator is at least $e^{-Cm}m^m$, the result is a sum with absolute coefficient sum $\le e^{Cm}a^m$ of kernels
$$
 T(t)^I T(s)^J\, M(t,s)\int g(u)e^{-i_{\rm imag}\Delta u\cdot(t-s)}
                                      \,d\lambda(u),\qquad
       I+J=\alpha\ \text{or}\ \alpha^*.                           \tag{A7}
$$
Thus there is **no tail of nuisance terms** in this contrast. For each kernel choose the side with the smaller $H$ cost, taking the adjoint if needed. Denote that side by $I$, with conjugated indices as appropriate. Then $H(I)\le H_*$ by (A2).

### Exact columns for Gaussian phases

For each nonzero phase strength, including the tilt components if positive, use the index $\ell$, deviation $\tau_\ell$ and real polynomial $P_\ell$ of §3. Define, for nonnegative integral arrays $k$,
$$
 f_k(t)=\exp\left[-\tfrac12\sum_\ell\tau_\ell^2 P_\ell(t)^2\right]
                   \prod_\ell\frac{(\tau_\ell P_\ell(t))^{k_\ell}}
                                        {\sqrt{k_\ell!}} .
$$
Then $M(t,s)=\sum_k f_k(t)\overline{f_k(s)}$ exactly by the exponential series. This holds with no phases using a single constant column. The negative state dominates the column factor with columns $2^{-1/2}e_{\Delta u} f_k$ indexed by counting measure in $k$ and $\lambda$ in $u$. These are Hilbert–Schmidt maps by $\sum_k|f_k(t)|^2=1$. Include a positive square root of the remainder.

Choose a representation realizing $W(I)$. If $w=\sigma_1/\sqrt m>a$ use the linear phase coordinates for **all** remaining unit powers of this representation, expanding the linear forms $T_i$ in the Cartesian $t_j$ at coefficient sum cost $e^{Cm}$. Otherwise keep those unit powers as $T(t)^A$. Each resulting term has the form
$$
 T(t)^A \prod_\ell P_\ell(t)^{c_\ell},\qquad
        a^{|A|}\prod_\ell(\tau_\ell/\sqrt m)^{c_\ell}=W(I).
$$
No zero-strength variable is used. When $A\ne0$, eliminate $T(t)^A$ by writing each factor as $T_j(t)-T_j(s)+T_j(s)$. Transfer the differences back onto $g$ by integration by parts in $u$. A difference costs $\Delta^{-1}$ and the resulting derivative of $g$ of order $h$ is bounded by $e^{Cm}m^h$ on the ball, by its coefficient sum and the fixed coordinate change. This step uses no more than $m$ derivatives including the last integration. All remaining powers of $T(s)$ have supremum $\le e^{Cm}$. The total extra cost is therefore at most $e^{Cm}a^{-|A|}$.

Finally the Gaussian powers on the left give exactly
$$
    f_k(t)\prod_\ell P_\ell(t)^{c_\ell}
         = f_{k+c}(t)\prod_\ell
                     \frac{\sqrt{(k_\ell+c_\ell)!/k_\ell!}}{\tau_\ell^{c_\ell}} .
$$
Use the negative-state column at $k+c,u$ and place all displayed scalar factors on its partner column, which otherwise uses $e_{\Delta u} f_k$ times the right polynomial and the differentiated weight just bounded. For each $c$ the injection $k\mapsto k+c$ has no collisions. The squared partner norm summed over $k$ costs from this step at most
$$
       e^{Cm}\prod_\ell (m/\tau_\ell^2)^{c_\ell}.
$$
Indeed $(k+c)!/k!=c!\binom{k+c}c\le m^c2^{k+c}$ for $c\le m$, and $\sum_k2^{\sum k_\ell}|f_k(s)|^2$ is uniformly bounded by another exponential series on the pupil. The integrations and rearrangements follow by Hilbert–Schmidt Cauchy–Schwarz or absolute series.

This factors (A7) on its designated side with partner norm at most $e^{Cm}/W(I)$. Use half the sum of these factorizations, placing a term as its adjoint if necessary, and add the adjoint of the resulting sum. This gives the original Hermitian contrast, exactly in the form (8) of THEORY, at squared cost at most $e^{Cm}a^{2m}\exp(2H_*)$. The partner on the remainder is zero. Applying (9) and erasure proves the first lower bound of (A3). The proof allows very weak or absent phase coordinates and crosses between linear and higher-order fluctuations without any lower bound on a nonzero strength.


## 5. Camera and more general wavefronts

The camera comparison holds even for any fixed finite family of real polynomial phase terms of bounded degree with bounded centered Gaussian strengths and arbitrary covariance, in addition to independent tilt. In fact diagonalize the covariance to get independent coordinates with uniformly bounded polynomials. For a point $x$ and fixed phase the camera characteristic at $\xi$ is $e^{-i\xi\cdot x}$ times a normalized pupil overlap with the phase difference inserted. Gaussian averaging puts the positive factor $M$ inside this integral. This is bounded below uniformly on the pupil product. At $|\xi|\le1$ the unweighted overlap is at least $2^{-d}$ as in CAMERA. Thus the direct upper proof there applies.

Here are details for the lower bound at possible intensity zeros. Let $F(t)$ be a polynomial phase on the pupil with sum of absolute coefficients at most $A$, including any tilt. For the amplitude
$$
     f_F(y)=\int_B e^{i t\cdot y}e^{-iF(t)}\,d\lambda(t),
     \qquad \kappa=(d+1)/2 ,
$$
the proof of (C2) in CAMERA gives
$$
 |\partial_v^j f_F(y)|\le C^{j+1}(j+1)^2(1+A)^2(1+|y|)^{-\kappa}
       \quad(|v|\le1).
$$
Indeed for $d=1$ use one integration by parts. For $d=2$ rotate to the first axis and put $t=(s,\sqrt{1-s^2}\,z)$, $|z|\le1$. The integrand after insertion of $(it\cdot v)^j$ has the Jacobian factor $\sqrt{1-s^2}$. With $b=1-|s|$ its first two $s$ derivatives of orders $i=0,1,2$ are bounded by $C^{j+1}(j+1)^2(1+A)^2 b^{1/2-i}$, by the product rule since the derivatives of $\sqrt{1-s^2}$ cost at most one factor $C/b$ each relative to it. Integrate in $z$, split off endpoint strips of width $1/|y|$ and integrate twice by parts elsewhere as in (C2). For $A\le1$ the difference $f_F-f_0$ at $j=0$ satisfies the same bound with factor $C A$ in place of $(1+A)^2$, using $e^{-iF}-1$ and its derivatives. These bounds are uniform under the fixed-degree rotations.

Use the positive moment-matched alternatives of §4. The camera probability contrast is bounded by $e^{Cm}a^m(1+|y|)^{-2\kappa}$ as in CAMERA, since the Gaussian coefficient size has uniformly bounded fourth moment. For the denominator, the probability that all standardized independent Gaussians have modulus at most $c\Delta$ is at least $c'\Delta^J$ for a fixed finite $J$, the number of draws. On that event $A\le C c\Delta$. With no phase error the rms amplitude averaged over the negative image is at least $c''\Delta(1+|y|)^{-\kappa}$ by (C5). The above difference estimate at $y-\Delta u$ preserves half this lower bound when $c$ is sufficiently small. Consequently the negative position density is at least a constant times $\Delta^{J+2}(1+|y|)^{-2\kappa}$. Integrating the chi-squared divergence and using the product test of CAMERA proves (A3).

### A worst-case law at fixed maximum wavefront degree

For the optical arm let the non-tilt aberration now be any centered Gaussian coefficient vector on the Cartesian monomials of degrees 2 to $S$, independent of tilt and with covariance at most $\sigma^2 I$ in this coefficient norm. The worst-case known covariance has
$$
 \frac{\log(\eta_Q n_Q)}L
     =2-\frac{\log(1/\theta)}{L_0}+o(1),\qquad
 \theta=\max\left(w,(\sigma/\sqrt m)^{1/S}\right),\quad 0\le\sigma\le1/4 .
                                                                        \tag{A8}
$$
Indeed add independent Gaussian phase terms of the complementary positive covariance to simulate $\sigma^2 I$. This is a channel on the available state. For the full Cartesian list $W(I)\le\theta^{|I|}$ by (A2). Splitting each target as evenly as possible in total degree gives $H_*\ge l\log(1/\theta)$. Conversely even just the term $\sigma G t_1^S$ with $G$ standard normal gives the reverse bound up to $O_S(\log(1/w))$ by testing the index $(m,0,\ldots)$, using groups of $S$ and leftover powers of degree one. This proves the worst-case statement, also if the covariance budget is a trace bound $\operatorname{tr}\operatorname{Cov}\le\sigma^2$. It gives the same coefficient for an individual one-dimensional pure fluctuation of order $S$.

At fixed positive width and nonzero fixed $\sigma$ the worst-case optical log coefficient is $2-1/(2S)$. At zero tilt the crossover rms inside the power is $\sqrt m\,(\Delta/m)^S$. Thus the small-tilt criterion alone does not control a higher-order aberration. The single defocus coefficient on a disk also illustrates why a worst-case polynomial degree does not in general identify the exponent of a measured phase law.

**Scope.** The assumptions concern a classical Gaussian coefficient vector redrawn on each photon before all allowed measurements. A slowly varying aberration seen also by a reference, or a field-dependent deterministic aberration, defines a different estimation problem. No data about the phase draw are provided. The finite optimization (A2) covers independent monomial phases as specified, while (A8) is a worst-case statement. The model does not replace a general spatial turbulence spectrum by a low-order polynomial without a truncation error bound.


## 6. A matrix formula for arbitrary homogeneous modes

**Proved.** There is also a version of (A3) without the monomial assumption. It can be useful for measured covariance matrices with principal directions changing with $m$. Keep independent isotropic tilt and let the other fluctuations be a fixed finite number of independent standard normal coefficients multiplying real homogeneous polynomials $Q_\nu$ of degrees 2 through $S$. Absorb the standard deviations into the polynomials in this section. Their coefficient sums must be bounded by a fixed constant. They may be zero and may vary arbitrarily. This includes any bounded covariance within a homogeneous degree, by diagonalization. We use ordinary Cartesian coordinates.

For $0\le i\le m$ form a synthesis matrix $B_i$ with rows indexed by the monomials of degree $i$ and columns given by the ordinary monomial coefficient vectors of
$$
 w^{|A|}t^A\prod_\nu (Q_\nu(t)/\sqrt m)^{k_\nu},\qquad
             |A|+\sum_\nu k_\nu\deg Q_\nu=i .
$$
The number of columns is polynomial in $m$. Let $F_I$ be the homogeneous polynomials whose coefficient vectors are the real orthonormal left singular vectors of $B_i$, and $s_I$ the corresponding positive singular values. The label $I$ includes the degree $i$. The all-linear columns ensure $s_I\ge w^i$. The constant has scale one.

For a real homogeneous polynomial $P$ of degree $j$, $1\le j\le m$, expand
$$
       P(t-s)=\sum_{I,J} c_{IJ}(P) F_I(t) F_J(s)
$$
where the two degrees total $j$. Compute the ordinary least singular value $\kappa_j$ of the map on Euclidean coefficient vectors
$$
                  P\longmapsto
            (c_{IJ}(P)/\max(s_I,s_J))_{I,J}.
$$
The map is injective by setting $s=0$. Then
$$
 \log(\eta_Q n_Q)=
           \max_{1\le j\le m} \{2j L_0-2\log\kappa_j\}
                           + O(L/\log m).                         \tag{A9}
$$
Again the lower bound has error only $O(m)$. This formula makes no conditioning assumption on the nonzero quadratic or higher powers. A weight attached just to the highest degree of a **nonhomogeneous** mode is not justified by (A9).

For the lower bound use a real unit vector attaining $\kappa_j$, with polynomial $P$. Use
$$
        P(\partial_u)(1-|u|^2)^j
$$
for the signed alternative before normalization in §4. Its norm is at least $e^{-Cm} m^j$. Indeed choose a coefficient of maximum modulus, integrate against the corresponding monomial as there, and use $\alpha!\ge e^{-Cm}m^j$ for $|\alpha|=j\le m$, by $m^j/\alpha!\le e^{dm}$. The integrated contrast therefore uses $P(t-s)$ times one common factor of modulus at most $e^{Cm}a^j$, the Gaussian multiplier and the integral against $(1-|u|^2)^j$. Factor each $F_I(t)F_J(s)$ on the side with **larger** singular value. For example, $F_I$ has a representation in the columns of $B_i$ with coefficient norm $1/s_I$ by the singular vector equation. Each **weighted** column costs at most $e^{Cm}$ by §4, since all the weights of its unit powers and Gaussian powers cancel the transfer costs. The polynomial on the other side has coefficient norm one. Cauchy–Schwarz over the polynomial number of entries bounds the total partner norm by $e^{Cm}a^j\kappa_j$. Test as in §4 and maximize over $j$.

For the upper bound take the unscaled dual vectors on pupil degree $D$ that extract the $F_I$ coefficient in degree $i$ (zero on every other degree). Their norms are $\le e^{CD}$ by the same coefficient bound. The argument of §3 bounds the rms for the multiplier-corrected outer product by $e^{CD}\max(s_I,s_J)$. Indeed expand in the original polynomial generators without expanding them in Cartesian monomials until applying the dual. Every retained product on the incident side including its weights is one column of the relevant $B_i$ times a scalar of rms at most $e^{CD}$, up to sums at this same precision. Its pairing with the unit left singular vector is at most $s_I$ times that cost. Incorrect total degrees vanish. Products on the output side are bounded by the fixed coefficient norm assumption. The tails are the same as in §3 and $s_I\ge a^m$.

At total degree $j$ the unblurred projector kernel of an arbitrary image has degree-$j$ term
$$
    (-i_{\rm imag})^j a^j P_j(t-s),\quad
    P_j(v)=\sum_{|\alpha|=j} \frac{m^j}{\alpha!}
                                  \mathbb E_\mu u^\alpha\,v^\alpha.
$$
Pairing with the two duals extracts the corresponding $c_{IJ}$ up to the common phase and $a^j$, with the tiny uniform bias already bounded by the Taylor and multiplier tails. Divide by $\max(s_I,s_J)$, use real and imaginary parts, and invert the displayed rectangular map by least squares. The noise amplification summed over all entries is at most $e^{CD}a^{-j}/\kappa_j$ in rms per square root exposure after allocating equal budgets. Conversion back to moments multiplies by $\alpha!/m^j\le1$. Also $\kappa_j\ge e^{-Cm}$ since $\max_I s_I\le e^{Cm}$ and the $F_I$ are orthonormal in coefficient norm, with the component $P_j(t)$ alone having the full input norm. Therefore the discarded bias remains negligible after inversion, division by the scales and target conversion. This proves (A9).


## 7. When a second curvature breaks the symmetry

**Proved.** Consider fixed real quadratic shapes with independent centered Gaussian strengths that can depend on $m,\Delta$. Write their standard deviations as $\sigma_j$ and sort them in decreasing order (among the quadratic terms only). A fixed list allows changes in this ordering. The constants below can depend on the list, taking the largest over finitely many choices. Ignore zero shapes. If the strongest shape is a square up to a sign, (A8) for $S=2$ gives the exponent, using that strength for $\sigma$. Indeed a rotated axis in that direction alone gives the lower bound, and a constant multiple of the strongest power controls the whole covariance.

Otherwise choose coordinates with the strongest shape equal to $T_1 T_2$ up to sign as in §2. Denote its standard deviation by $\sigma_{\rm f}$ and write all other shapes as
$$
             A_j T_1^2+D_j T_1 T_2+C_j T_2^2.
$$
Let $\sigma_x$ be the largest standard deviation with $A_j\ne0$ and $\sigma_y$ the largest with $C_j\ne0$, using zero for an empty set. Put
$$
        b_i=\max(w^2,\sigma_i/\sqrt m),\qquad
          d_i=\log(1/b_i)\quad(i={\rm f},x,y).
$$
Use (A2)–(A3) with the following **replacement** for $H$ in (A2):
$$
      H(i,j)=d_{\rm f}\min(i,j)
                  +\tfrac12 d_x(i-j)_++\tfrac12 d_y(j-i)_+.       \tag{A10}
$$
The same conclusion holds, allowing an extra $O(L_0)$ in the log errors. In complex conjugate coordinates $\sigma_x=\sigma_y$. If they agree, put $u_0=d_x/2$ and $\gamma=d_{\rm f}/u_0\in[0,2]$ for sufficiently large $m$. Then the answer simplifies to
$$
       \frac{\log(\eta_Q n_Q)}{L}
          =2-2 h(\gamma)\,\frac{u_0}{L_0}+o(1)                    \tag{A11}
$$
using the *same* function $h$ as in (A4).

To prove the upper bound, a generator in §3 now expands into at most three monomials, with total fixed coefficient cost per factor. Assign to each linear power cost $\log(1/w)$, to a mixed pair cost $d_{\rm f}$, and to a like pair $d_x$ or $d_y$. The individual strength divided by $\sqrt m$ is at most the exponential of minus that cost. The cheapest continuous representation of $(i,j)$ has cost (A10), since pairing differing powers first cannot cost more than using like pairs, and unit powers cost no less per degree. Equivalently (A10) is subadditive since $d_{\rm f}\le (d_x+d_y)/2$. It is invariant under the coordinate conjugation (for a real pair this acts trivially). Thus every incident product has weight at most $\exp[-H(i,j)]$. Concatenation, duality and the accuracy bounds in §3 prove the upper claim.

For the lower bound it suffices to synthesize every $T_1^i T_2^j$ on one side of (A7) at the cost $\exp[H(i,j)+Cm+O(L_0)]$ in place of $1/W$. Use $T_1 T_2$ powers first, at cost $d_{\rm f}$ each in the logarithm (or two linear powers when cheaper). For remaining $X^n$ with $X=T_1$, put $Y=T_2$. If $b_x=w^2$, use only linear powers. Otherwise take a shape $Q=A X^2+D' X Y+C Y^2$ achieving the indicated strength with $A\ne0$. For $n\ge4$ use
$$
            X^n=A^{-1}(Q-D'XY)X^{n-2}
                         -(C/A)(XY)^2 X^{n-4}.
$$
Every two removed units cost at most $d_x$ in the logarithm, since $d_{\rm f}\le d_x$. The sum of absolute expansion constants is bounded by $e^{Cm}$ by the fixed coefficients and depth at most $m$. Stop at $n\le3$ and use at most three linear powers at extra log cost $3L_0$. The same argument with $X,Y$ exchanged handles $T_2$. All products use only the real phase generators and possibly linear powers, with complex scalar multipliers allowed in the column identity. The proof of §4 applies exactly to those products. This proves (A10) and hence (A11).

**Example.** At fixed width, no tilt, fixed nonzero defocus and an independent weaker astigmatism with standard deviation proportional to $m^{-v}$, $v\ge0$, one has
$$
      u_0/L_0\ \longrightarrow\ c=\min\{1,\,1/4+v/2\}.
$$
The optical coefficient is $2-2c\,h(1/(2c))$. It equals $7/4$ at $v=0$, $5/3$ at $v=1/2$, and $10/7$ at and beyond $v=3/2$. Thus even a much weaker second fluctuation can change the exponent. The high-order price of this symmetry breaking depends on the weaker **standard deviation**, whereas ordinary rms measurements can be almost completely determined by the defocus.

[phase_checks.py](phase_checks.py) independently enumerates the integer splits and power decompositions for rational costs, checking (A4) and (A10) at selected orders. Those tests are finite checks of the formulas. The proofs apply at arbitrary growing degree.

