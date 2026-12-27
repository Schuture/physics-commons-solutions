# A continuum single-defect test and a density bound in the simulated structure

**Computer-assisted (certified).** Use the translated $c=6$ dielectric $\sigma$ and the one ellipsoid $\psi$ centered at zero in [Section 7 of the gap certificate](certificate.md), extended by **zero** outside that cell. Lengths are in conventional unit cells. We use the operator and sign conventions of [(1)](../proof/localization.md). Write $W_*=\operatorname{diag}(I,\sigma I)$, $G_0(f)=(D-fW_*)^{-1}$,
$$
 U(H,E)=\sqrt{8\psi}\ E,\qquad K(f)=fUG_0(f)U^* .
$$
We will verify
$$
 \sup\sigma(K(f))>1.03\qquad(.6119999\le f\le .618) .                 \tag{S1}
$$
This holds in all space and on any integer-side torus of side $\ge352$, even with an arbitrary twist. In particular changing the amplitude in $\sigma+8t\psi$, $0<t<1$, produces a crossing for each such $f$.

For the random medium [(F1)](../proof/fractional.md), $v_i=8\psi(\cdot-i)$, independent marks uniform on $[0,1]$, $0<p\le10^{-21}$ and $A=1$, the expected count per unit volume on any open subinterval $I$ of this range satisfies
$$
                        \mathcal N(I)\ge p|I|/16.                       \tag{S2}
$$
This holds on the large tori and in infinite volume. Thus the frequency used for the finite-size tests belongs to an interval with a quantitative bulk density bound. [The application](../proof/examples.md) gives localization on the larger interval $(.606,.618)$. The tiny probability in this sufficient condition matters for interpreting the numerical experiment.

## 1. Source and variational direction

Take $f_0=.612=153/250$. Write $a=(.32,.28,.24)$ and $y_j=r_j/a_j$. Put
$$
 b(r)=(1-|y|^2)_+^2 P(y),\qquad u_0=\sigma b/\sqrt{8\psi},\qquad
 A_0=\int\sigma|b|^2,\qquad B_0=\int\sigma^2|b|^2/\psi .
$$
Set the quotients to zero outside the open ellipsoid. Each line of [trial.txt](trial.txt) gives the powers of a monomial and the three integer coefficients to divide by 1000 for the real vector polynomial $P$. The quotients are integrable in their stated norms because $\psi$ vanishes only to order three at the boundary. $\|u_0\|^2=B_0/8$. This trial can be taken as given. It was found by approximating the largest Rayleigh quotient in a finite polynomial basis. No optimization property is used.

On the torus of side $P_0=176$ with **antiperiodic** conditions in all axes let
$$
 L=C\sigma^{-1}C-f_0^2 I,\qquad
 G=\langle Cb,L^{-1}Cb\rangle.
$$
The identity to be tested is
$$
             \langle u_0,K(f_0)u_0\rangle=G-A_0 .                    \tag{S3}
$$
Indeed $H=L^{-1}Cb$ solves the magnetic equation and $E=\sigma^{-1}CH-b$ satisfies $CE=f_0^2 H$, $C^2 E=f_0^2\sigma(E+b)$. These equations are in the operator domains by the form equation and $b\in H(\operatorname{curl})$. Eliminating the first component of the pencil inverse gives $f_0(G_0)_{EE}\sigma b=E$. Testing with $\sigma b$ proves (S3), including the subtraction from the full electric block. All inverses exist by the complete gap. We prove
$$
                G>.962,\qquad A_0<.828,\qquad B_0<1.001.               \tag{S4}
$$

**Why a finite magnetic subspace gives a lower bound here.** At each primitive phase below, restrict $L$ to transverse fields. It is strictly invertible with negative index two by the second gap certificate. Use the Fourier labels of that certificate enlarged to radius $5.20$ with the same center. The compression $L_c$ to those transverse labels also has negative index two by the previous upper trials. Its third eigenvalue is positive by min–max. For any transverse source $d$, write $z=L^{-1}d$, $z_c=L_c^{-1}\Pi d$. Then $z-z_c$ is orthogonal in the form of $L$ to the retained space. Its form is nonnegative, since otherwise adjoining this vector to the two negative directions would increase the negative index. Expanding gives
$$
                 d^* L^{-1}d\ge (\Pi d)^* L_c^{-1}(\Pi d).
$$
This argument needs the index. A variational principle for a positive inverse alone would not suffice.

On these labels replace the exact reciprocal compression by the upper matrix $G_+$ computed as in the gap certificate, with the additional diagonal sign conjugation $(-1)^{m_1}$ for translation. It exceeds the true compression by at most $(2\cdot 2^{-18}+2^{-21})I< .000009 I$. Thus in the magnetic energy the relative increase is at most $6\cdot .000009$. In particular the two transverse upper trials still have squared frequency below $(1+6\cdot.000009)\,.595002^2<f_0^2-.01$. The third stays above $.628^2$. The interpolation from the true to the modified compression is invertible, with nonincreasing inverse in form order by differentiation. As in (C1) add the divergence term on nonzero labels, retaining the extra longitudinal direction at label zero. These directions are decoupled from the exact source $\Pi Cb$. The extra eigenvalue is $-f_0^2$ and the added positive ones have values $\ge3/4-f_0^2$. Hence for the resulting real matrix $\widehat L=K_{G_+}-f_0^2I$,
$$
 d^* L^{-1}d\ \ge\ (\Pi d)^*\widehat L^{-1}(\Pi d),\qquad
                     \widehat L^{-1}\ge-100 I.                        \tag{S5}
$$
For real retained data $d'$ and **any** real trial $z'$ with residual $e=d'-\widehat Lz'$, expansion gives the lower bound
$$
     (d')^T\widehat L^{-1}d'\ge (d')^T z'-\|e\|\,\|z'\|-100\|e\|^2.      \tag{S6}
$$
An approximate solve only proposes $z'$.

## 2. Antiperiodic phases and their multiplicities

In [single.py](single.py) the grid momenta have coordinates odd divided by $2P_0$. Reducing modulo the reciprocal lattice $\mathcal M$ in the gap certificate gives $4 P_0^3$ sectors. There are no ties with a closest neighbor after reduction. In fact the wedge has $|k_i|<1$ and $\sum |k_i|<3/2$ strictly for this grid by parity. For even nonzero lattice vectors $v$ these inequalities give $|k\cdot v|<|v|^2/2$ componentwise. For odd ones start with all absolute coordinates one, using the sum inequality. Increasing a component by two adds at most two to the absolute product bound and at least four on the right. This proves uniqueness. There is also no zero component.

For a sorted positive representative call its number of distinct permutations $a_k$ (one, three or six). The actual count including signs is $8a_k$. The trial is real and even under simultaneous inversion. The inversion pair contributes identically as the host has the same symmetry, with identical transformed trials. The code uses all six permutations and either no sign change or a single reflection, hence 24 representatives with repetitions. Weighting each by $a_k/3$ counts exactly $8a_k$. Each of the distinct images has the same multiplicity, including at ties. Although a choice of permutation matters for the truncation, each repeated instance supplies a valid lower bound for the same **full** sector. The asserted total weight is $4P_0^3$.

In detail let $O$ denote any of these signed permutations, and set $q_m=k+m$. Pull Fourier vectors at $Oq_m$ back by $O^T$. For the reciprocal matrix the character required on label $m$ is one for a permutation. For a sign change of the permuted axis corresponding to axis $j$ of $m$ it is
$$
               \chi(m)=(-1)^{(\sum_i m_i-m_j)/2}.
$$
This follows already for the eight Fourier coefficients of $L$ in the gap certificate, since flipping one sign changes the coefficient precisely when the other signs agree. It persists under products by multiplicativity on $\mathcal M$, hence for $\sigma$ and its reciprocal by uniform polynomial approximation. The translation sign is unchanged. The extra determinant sign from an orthogonal action on the cross product cancels in a quadratic form. Thus the real source used in (S6) with a common matrix is
$$
           d'_m=\chi(m) q_m\times O^T\widehat b(Oq_m),
       \qquad \widehat b(v)=\int b(r)e^{-2\pi i v\cdot r}\,dr .      \tag{S7}
$$
The common $i$ from $C$ cancels as well. The normalized torus Fourier coefficients have another factor $P_0^{-3/2}$, included in the sum of quadratic forms as $P_0^{-3}$.

## 3. Fourier transform and floating-point validation

Let $z_i=2\pi a_i v_i$, $s_0=|z|^2$, $J_i(s_0)=2^i F^{(i)}(s_0)$ for the Fourier transform $F$ of $(1-|y|^2)_+^2$ at radian argument $z$. Radial integration of the sine series gives
$$
 F(s)=32\pi\sum_{j\ge0}\frac{(-s)^j}{(2j+1)!(2j+3)(2j+5)(2j+7)},\qquad
 J_i(s)=32\pi\sum_{j\ge0}\frac{(-1)^{i+j}s^j}{(7+2i+2j)!!\ 2^j j!}.
$$
In particular $|J_i(s)|\le \mathfrak b_i:=32\pi/(7+2i)!!$ on $s\ge0$. For example $(-1)^i J_i/\mathfrak b_i$ is the cosine average $\mathbb E\cos(\sqrt{s}\,t)$ for a density proportional to $(1-t^2)^{i+3}$ on $[-1,1]$. This follows by the ratio $(2j+1)/(2j+9+2i)$ of successive even moments by integration by parts. Writing $P_j$ for the homogeneous parts and differentiating $F$ under the integral gives
$$
 \widehat b(v)/.021504
 =J_0P_0-J_1\Delta P_2/2-J_2 P_2(z)+J_2\Delta^2P_4/8
             +J_3\Delta P_4(z)/2+J_4 P_4(z).                        \tag{S8}
$$
Here $P_0$ in the polynomial formula is the constant part, and $.021504$ is the product of the three semiaxes. Contractions in the fourth derivative pair either zero, two, or four differentiated indices. The factors $1/2,1/8$ count unordered pairs. The routine trial builds exactly these six blocks. For reflection signs [single.cpp](single.cpp) collects the four possible coordinate parity classes $000,101,011,110$ of the monomials.

For clarity the following is a deterministic rounding budget. We use the binary64 model in Section 6 of the gap certificate. Set $u=2^{-53}$. As there, underflows may be charged an extra $2^{-1000}$ absolute per operation, negligible even with all the polynomial factors below. Coefficients and input exponents are integer data with the bounds checked in the program. Only accepted trials enter.

1. For centers $c=0,\ldots,159$ the routine radial_table sums the displayed series through $j=64$ using exact fractions with $q_\pi$ as in the gap certificate. The omitted alternating terms decrease from term 65 on by the denominator ratio, and the first has magnitude before $32\pi$ below $10^{-50}$ by the integer test. $|\pi-q_\pi|<10^{-20}$. Thus the error before converting $J_{i+l}(c)/(2^l l!)$ to floats is below $10^{-19} \mathfrak b_{i+l}/(2^l l!)$ for $i+l\le13$, also using $\mathfrak b_{13}>10^{-18}$. The conversions have relative errors at most $2^{-52}$ by exact check. The degree-nine Taylor remainder on $[c,c+1]$ is bounded by $\mathfrak b_{i+10}/(2^{10}10!)<10^{-17}\mathfrak b_i$ for $0\le i\le4$.
2. $|q_m|\le5.20+\sqrt{30}/8<5.9$. The code divides an exact integer by $2P_0$ for each component. Each nonzero $z_i$ has relative error below $6u$ (including the constants), $|z_i|<13$, $s_0<146$. The three squared terms and their sum thus have total absolute error below $3\cdot10^{-13}$. The center is chosen at the **computed** argument. Subtracting its floor is exact, and the change from the true argument costs at most $3\cdot10^{-13} \mathfrak b_{i+1}/2$ by differentiation. The sum of absolute Taylor coefficients is below $3.01 \mathfrak b_i$ by the rational checks. Along each term, at most 18 Horner operations each round with relative error $\le u$ up to the underflow allowance. All these errors together give absolute error $<2\cdot10^{-13}\mathfrak b_i$ for the five radial factors.
3. In (S8) the coefficient absolute sums per output component in the six blocks are bounded by $8,7,51,58,438,231$ by summing the input rows after exact differentiation. The same expression using $\mathfrak b_i$ and 13 for each component magnitude is below 600, since $\mathfrak b_0<1$, $\mathfrak b_1<.11$, $\mathfrak b_2<.01$, $\mathfrak b_3<.00075$, $\mathfrak b_4<.000051$. Take 2000 as an upper bound with slack. The remaining operations on each term, including constructing the monomial, coefficient division, parity sums, and multiplication by volume, contribute less than $100u$ times that absolute majorant times the volume, by expanding the product of rounding factors (at most 30 additions and four powers with the above input errors). Including the radial factor errors gives error $<10^{-12}\cdot2000\cdot .022<5\cdot10^{-11}$ in each component of $\widehat b$. Thus (S7) has component error $<10^{-9}$ and vector error $<3\cdot10^{-8}$.
4. The native routine propose calls LAPACK only for candidates. The independent routine action computes $\widehat L z'$ by a cross product, the dyadic scalar matrix multiplication, the transposed cross product and the diagonal additions from (C1). The tested squared norms of $z'$ and the floating source are below 400, so the true norms are below 21 by the dot bound in Section 6 of the gap certificate. A first cross component has absolute error below $2\cdot10^{-13}$ by $|q_m|<6$, $|z'_i|<21$ and at most two products, two input errors and an addition. A row of $G_+$ has norm $\le1.001$, and the cross data have norm at most $126$ in exact arithmetic. The error per scalar product of length $\le160$ is at most
$$
     1.001\sqrt{160}\,2\cdot10^{-13}+127\big((1+u)^{162}-1\big)+2^{-900}
         <10^{-11}.
$$
Using this in the second cross product costs less than $2\cdot10^{-10}$ per component. The divergence term and diagonal shift each have absolute error below $10^{-11}$, as individual products before addition are bounded by $6^2\cdot21$ with fewer than 20 operations or input roundings per term. Allow $2\cdot10^{-9}$ in all for each final component, including subtraction to form a residual against the computed source.
5. The tested residual squared is below $10^{-14}$. The exact residual in (S6) therefore has norm below $3\cdot10^{-7}$ by the source and action bounds with at most 480 entries. The computed dot $(d')^Tz'$ has error below $10^{-6}$ by Cauchy–Schwarz, the source error and the dot bound. Hence subtracting $2^{-15}$ from that dot suffices in (S6). Nonfinite candidates cannot pass the norms. Each lower contribution is rounded down in units $2^{-24}$ and the extra 512 units subtracted. The signed integer sum, including weights $a_k$, fits in 128 bits even with the checked bound 400 on each dot. Its conversion is tested exact. Division by $3P_0^3 2^{24}$ gives the lower estimate in (S4), with numerator $264234495925886$, denominator $274396870606848$, and $1000$ times the numerator minus $962$ times the denominator equal to $264706402098224>0$. See [single.log](../data/single.log).

## 4. Normalizations by positive quadrature

Here are details of [integrals.py](integrals.py), [integrals.cpp](integrals.cpp) and [integrals.log](../data/integrals.log). Integrate in spherical coordinates of $y$, radius $r$, polar cosine $u$ and azimuth $\phi$, with Jacobian $.021504\,r^2 dr\,du\,d\phi$. Write $T=(1-r)/.35$ on the outer shell $.65\le r\le1$. Apart from $|P(y)|^2$ and $\sigma$ or $\sigma^2$, the factors for $A_0,B_0$ respectively are
$$
  P_r=(1-r^2)^4,\qquad
  Q_r=\begin{cases}P_r,&0\le r\le.65,\\
  .35^3(1-r)(1+r)^4/(10-15T+6T^2),&.65\le r\le1 .\end{cases}
$$
In particular the code includes the cancellation in $Q_r$.

The first Fejér rule on $[-1,1]$ uses $N$ even, $\theta_j=(2j+1)\pi/(2N)$, $0\le j<N$, nodes $\cos\theta_j$ and weights
$$
    \frac2N\left(1-2\sum_{k=1}^{N/2-1}
                \frac{\cos(2k\theta_j)}{4k^2-1}\right).
$$
It is exact through degree $N-1$ by expanding in $\cos(l\theta)$. The finite cosine vectors are orthogonal by geometric summation, with squared norm $N/2$ except $N$ for the constant. Integrating the cosine basis in $d(\cos\theta)$ with the endpoints in increasing order gives zero for odd $l$, $2/(1-l^2)$ otherwise. The weights are positive by the telescoping bound on the absolute sum. Apply this rule to $u$ with $N=320$ and by affine change to each radial interval with $N=448$. In azimuth take 320 equally spaced nodes. A Cartesian polynomial of degree $<320$ is integrated exactly in angle at fixed $r$. Indeed the azimuthal frequencies have absolute value below 320. Surviving monomials have even total transverse power so their azimuthal averages are polynomials in $u$ of degree $<320$.

The following polynomial approximations are only for estimating the quadrature error.
* $\sigma,\sigma^2$ have Fourier support in $[-64,64]^3$. Their sums of absolute coefficients are at most $36\cdot129^{3/2}<53000$ by orthogonality. Each exponential as a function of $y$ on the ball is $e^{iHs}$ with $s$ a projection onto a unit direction and $|H|\le2\pi\,64\,|a|<197$. Substituting $s=(w+w^{-1})/2$, the Laurent coefficients at indices $\pm j$ agree and are at most $e^{197\cdot3/4}2^{-j}$ by estimating on $|w|=2$. Truncating at $j=300$ gives a polynomial in $s$ with uniform error below $10^{-25}$ for the exponential. Thus the total errors are below $10^{-20}$.
* For $x=10-15T+6T^2\in[1,10]$ use
$$
  1/x=10^{-1/2}\left(1+2\sum_{j\ge1}
      \xi^j\mathcal T_j((11-2x)/9)\right),\qquad
  \xi=(11-2\sqrt{10})/9 .
$$
Here $\mathcal T_j(\cos\theta)=\cos j\theta$. Sum the two geometric series to verify the identity. Truncation at 64 has error below $10^{-17}$, giving a polynomial of degree 128 in $T$.

The total angular degree for exact integration is then at most $300+8=308$. The radial degree including $r^2$ is at most $300+8+2+8+128=446$. With $|P|^2\le3\cdot300^2$ the combined integrand error before the Jacobian is below $10^{-8}$ on either piece. Both the exact integral and the positive quadrature have total mass $4\pi\cdot .021504/3<.1$, bounding the truncation error of the quadrature by $2\cdot10^{-9}$.

For the floating-point part, the cosine table is first generated with rational arguments using $q_\pi$, Taylor through degree 78 and rounding to $2^{-80}$. The alternating remainder test in the code and $|\pi-q_\pi|<10^{-20}$ give error below $2\cdot10^{-20}$ per entry. The weights use exact fractions until the final conversion. The bracket in the Fejér weights is checked above $1/N$ before conversion, so the relative weight errors are below $10^{-14}$ even with all cosine errors. All trigonometric nodes have error below $2\cdot10^{-16}$ after conversion. Here are further loose bounds for the native loop.

* The affine radial variable $(1-\cos\theta)/2$ has absolute error below $3\cdot10^{-16}$ and is at least $1/(4\cdot448^2)$, by the chord bound for sine. The absolute error of $r$ is below $6\cdot10^{-16}$, and $r$ and $1-r$ are both above $3\cdot10^{-7}$. The relative errors of $r^2,P_r,Q_r$ are below $5\cdot10^{-8}$ each, using also the lower bound one for the quadratic denominator and absolute derivative at most 15. For example the factor $1-r$ costs less than $3\cdot10^{-9}$ in relative error. The polynomial denominator costs less than $10^{-13}$ by summing absolute errors on quantities bounded by 25.
* Each Cartesian coordinate of $y$ has error below $2\cdot10^{-15}$. Each cosine argument for $\sigma$ therefore has error below $3\cdot10^{-14}$, and its computed modulus is checked below $3.2$. The degree-36 Taylor approximation has error below $10^{-20}$, as checked. Absolute polynomial sums are at most $\cosh(3.2)<13$. Counting one coefficient conversion, the squared argument and all Horner roundings gives error below $13\cdot 60 u$ with $u=2^{-53}$, plus the argument error. Thus each cosine costs less than $2\cdot10^{-13}$. The resulting binomial probability argument has absolute error below $4\cdot10^{-13}$ and is in $[0,1]$. The derivative of the dielectric as a function of that argument is bounded by $5\cdot32$ (differentiate the binomial tail). Positive summation with the exact binomial integers and fewer than 100 factors or operations along each term contributes less than $10^{-12}$ absolute. In all, $|\Delta\sigma|<2\cdot10^{-10}$.
* The absolute sums of polynomial coefficients per Cartesian output of $P(y)$ are below 300. Products of degree at most four of the perturbed coordinates have absolute error below $10^{-14}$ including multiplications. The subsequent additions and multiplications on 22 terms give total absolute error below $2\cdot10^{-11}$ per output component. Consequently $|P|^2$ has additive error below $10^{-7}$, including final dot arithmetic.
* All outer sums of nonnegative terms are nested, with at most $320+320+896$ additions on any path. The product of the preceding relative error factors, including $\sigma$ up to twice, weights, Jacobian, constants and all remaining roundings, differs from one by less than $10^{-6}$. The additive error on $|P|^2$ costs less than $4\cdot10^{-7}$ after integration, since $P_r,Q_r\le1$, $\sigma^2\le36$ and the volume is below $.1$. Underflow exceptions to the relative bounds cost less than $10^{-100}$ in total, e.g. by charging $2^{-1000}$ at each inner operation with all subsequent factors, integer coefficients and sums bounded even by $10^{60}$.

The checked output values are below two. Inverting the relative error bound and adding the additive and quadrature errors easily fits the $.0002$ padding in the code. This certifies the last two inequalities of (S4).

## 5. Passing to one defect in infinite space

At $f_0$ the clean spectral clearance is at least $.016$. Conjugate the full Maxwell pencil as in the proof of (F9), this time with exponent $.094$. Since $.094/(2\pi)<.015$, the inverse costs at most 1000 after conjugation in the weighted norm. One may use truncated distance functions and remove the truncation on a fixed pair of sets. On the full space, the clean response to the compact source $U^*u_0$ therefore has a convergent sum of its translates by an integer-side torus lattice, with the unit phases for any specified twist. Indeed on each bounded set the $L^2$ norms decrease exponentially, and the distributional equation sums to the torus equation. Its right hand side is locally $L^2$, which supplies the required curls. Torus uniqueness identifies the sum with the torus solution.

The images alter $\langle u_0,K(f_0)u_0\rangle$ by at most
$$
  .612\cdot1000\cdot B_0\sum_{r\ge1}(24r^2+2)e^{-.094(Pr-.64)}
$$
on a torus of side $P$. Indeed $\|U^*u_0\|^2\le B_0$ and the support diameter is $.64$. The bracket including $.612\cdot1000$ is below $.002$ at $P=176$ and $10^{-8}$ from 352 on by the geometric sum of (F2), or summing the first ten terms and bounding the tail by a geometric series. Thus (S3)–(S4) give a normalized lower bound
$$
  8\big((.962-.828)/1.001-.002-10^{-6}\big)>1.05
$$
at $f_0$ in all space and on the large tori.

On electric inputs $fG_0$ is the weighted compression of the even part of $f/(T_*-f)$ by the sign-change symmetry of (1). This multiplier on a spectral value $x$ is $f^2/(x^2-f^2)$. It is nondecreasing through the gap for $f>0$, including the constant value $-1$ at $x=0$. Between $.6119999$ and $.612$ the derivative norm of $K$ is below $25000$ by
$8(1/.015+.612/.015^2)$. This proves (S1).

To see the crossing interpretation, let $\lambda=\sup\sigma(K)>1$. On a torus (F6) gives a discrete crossing for $t=1/\lambda$. In all space the same conclusion about an eigenfield follows by compactness on the positive part. In fact in the above spectral multiplier the part for $|x|>f$ becomes compact after local restriction and weighting. Its high-frequency tail tends to zero in norm. A bounded nonzero frequency band maps a bounded set to fields whose curls are locally bounded in $L^2$, with zero weighted divergences. The cutoff and Fourier inverse $\mathcal B^{-1}$ in Section 7 of the fractional moment proof then give local compactness with $O(1/R)$ approximation error. The remaining multiplier is nonpositive. For a unit approximate eigenvector sequence at $\lambda>0$, move that nonpositive part to the other side of the equation and invert $\lambda$ minus the nonpositive part. Compactness gives a convergent subsequence with nonzero limit. The resulting eigenvector gives an eigenfield by the same two block equations as in (F6). It decays exponentially by the clean resolvent estimate. An isolated impurity eigenfield by itself is **not** an Anderson localization assertion.

## 6. Many impurities and spectral density

Use $s,\gamma,\alpha,q,C_s,B_*,D_*,\Lambda$ in (F2) with $F=A=1$, $d=.002$, $w=.64$, $V=8$. We have $B_*^s<300$, $D_*>10^8$ and $\Lambda<1/8$ by the [application](../proof/examples.md). Conditional on site $i$ being active, let $B$ be the other active sites. For $j\ne i$ use
$$
 Y_{ij}=B_*^s e^{-s\gamma(\rho(i,j)-w)}\ge\|K_{ij}\|^s.
$$
The first unexpanded-support resolvent estimate of Section 3 of the fractional moment proof gives this inequality. In particular $Y_{ij}<300$ and $pC_s\sum_{j\ne i}Y_{ij}\le\Lambda/D_*$ by the same shell sum, since (F2) includes both an enlargement and a positive weight. With $v=u_0/\|u_0\|$, (F7) and the **row sum** in (F13) give
$$
 \begin{split}
 \mathbb E|\langle v,K_{iB}Z_B K_{Bi}v\rangle|^s
 &\le\sum_{j,\ell\ne i}Y_{ij}Y_{\ell i}\,\mathbb E_e M_{j\ell}^B\\
 &\le 300\left(\sum_{j\ne i}Y_{ij}\right)\frac{pC_s}{1-\Lambda}
  \le\frac{300\Lambda}{D_*(1-\Lambda)}<10^{-6}.
 \end{split}
$$
The excluded site can only remove paths from the upper bound. This estimate also works with twisted conditions since all distance estimates, counts and concentration bounds there are unchanged. The probability that the correction exceeds $.03$ in magnitude is below $1/2$ by Markov. Thus by (S1) the conditional probability of a crossing when varying that active site's mark is at least $1/2$ for each fixed $f$. Sum the crossing identity of Section 6 of the fractional moment proof, first conditioning on activation sets. Each site now contributes at least $p|I|/2$ to the expected integrated spectral response. The upper bound for the total response is $FV=8$ times the count. This proves (S2) on the tori, then in infinite volume by Section 7 there using the untwisted ones.

**Numerical.** [test_single.py](test_single.py) and [its log](../data/test_single.log) check the Fourier source against independent integration, the reflection character against discrete transforms, normalizations by Gauss quadrature, the inverse and derivative signs and the matrix action. They are diagnostics only.

**Computer-assisted (certified) arithmetic.** [arithmetic.py](arithmetic.py) with [output](../data/arithmetic.log) independently checks scalar margins used here and in the gap tests. It uses rational arithmetic, including the trial coefficient sums, estimates on rounding factors, Laurent and reciprocal tails and the periodization upper bounds. For the latter, majorize $e^{-tP}$ by the reciprocal of the degree-119 partial sum of $e^{tP}$ and $e^{.64 t}$ by $1/(1-.64t)$ for $t=.094$. The program takes the final witness sums as inputs. It is an auxiliary check on the written proof and does not replace replay of the matrix and integral loops.
