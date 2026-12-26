# Small individual intensities, binary arrays and random signs

**Theorem 39 (proved).** In both 3D equations let \(P=|\Omega|/(2\pi)^3\) be the cell volume in cubic mid-gap wavelengths. For \(0<\delta\le1/2,\ Y=\log(2/\delta)\), assume
\[
                  |v_q|^2\le D/P\qquad (\big||q|-2\big|<1/4).
\]
Then for every lattice
\[
                  w\le10^{100000}Y^{135}\delta^2(1+\sqrt D).        \tag{I39}
\]
The same result holds if on this annulus \(v_q=u_q+z_q\), where \(z_q\) satisfies the displayed individual bound and \(u_q\) satisfies Theorem 38's radial condition with \(B\le\sqrt D\). The condition need only hold in **one** choice of period lattice for the profile. There is no cell-size, shape, directional or low-frequency condition.

**Theorem 40 (proved).** Use fixed physical units for this statement. For a periodic normalized profile in either 3D problem let
\[
        V(x)=U(x)+\sum_{i=1}^m \sigma_i W_i(x),                     \tag{I40}
\]
where the \(\sigma_i\) are independent uniform signs. The deterministic real profiles on the right use the same cell \(\Omega\), with no restriction on the lattice. Assume admissibility for each choice of signs. Suppose
* \(U\) has no frequencies in \(7/4\le|q|\le 9\sqrt2/4\).
* The \(W_i\) have disjoint supports up to null sets in the cell, of individual volumes at most \((2\pi)^3 D\), and \(|W_i|\le1\).

Then, with probability at least \(1-\delta^{10}\), **every gap with centre in \([1,2]\)** satisfies
\[
                    w\le10^{100000}Y^{136}\delta^2(1+\sqrt D).      \tag{I41}
\]
The interval is in squared frequency. The profiles in (I40) may depend on \(\delta\), and neither connectedness nor a diameter bound is needed for the supports. Thus even with arbitrary slow modulation one can put independent order-one signed changes into a large number of pieces of one period, and repeat the same realization periodically. This is a statement with high probability about the upper bound. It gives no assertion that a gap is likely.

**Proof plan.** The Fourier criterion in [RADIAL.md](RADIAL.md) requires radial power control only down to width \(\delta\). For a gap of any width the period bound of [SKEW.md](SKEW.md) §1 already forces enough reciprocal points per unit volume that lattice sampling of such shells has a uniform upper bound. In the random case we control the shell powers directly, which avoids a logarithm of cell volume. All assertions in §§1–4 are **proved**.

## 1. A shell estimate

Let \(L\) be the length of a shortest nonzero period in the mid-gap coordinates divided by \(2\pi\). For a gap, (G35) of SKEW gives
\[
     L^{-2}\le 2\cdot 10^{123000} Y^{180}\delta^{3/2},
                   \qquad L^{-3}\le10^{185500}\delta^2 .            \tag{I42}
\]
Indeed in (G35) we have \(Z\le1\) and the truncated slow factor is at most \(1/\sqrt\delta\). For the second bound, \(Y^{270}\delta^{1/4}\le2^{1/4}(1080/e)^{270}<10^{900}\) by one-variable maximization. In the original physical coordinates of Theorem 40 the length \(2\pi L_0\) of a shortest period obeys \(L_0^{-3}\le10^{186000}\delta^2\) if any of the specified gaps exists, since the factor of change of length is at most \(\sqrt2\).

For either system of coordinates use \(P\) for cell volume divided by \((2\pi)^3\) and \(2\pi l\) for shortest period. For \(2\le a\le3,\ 0<r\le6\), we have
\[
  P^{-1}\#\{q\in\Gamma^*: |\,|q|-a|\le r\}
                       \le10^{30} r(1+1/(r^2 l^3)).               \tag{I43}
\]
For a direct proof, let \(f\) be the indicator of the shell of radius \(a\) and half-width \(2r\) convolved four times with the uniform probability density on the ball of radius \(r/4\). It is continuous, compactly supported and equal to 1 on the required shell. With transform \(\hat f(x)=\int f(q)e^{-iq\cdot x}\,dq\), one has
\[
              |\hat f(x)|\le10^{18}\frac{r}{1+|x|}
                                                (1+r|x|)^{-8}.
\]
Indeed the shell transform is the integral of \(4\pi s^2\sin(s|x|)/(s|x|)\) in the nonnegative radial interval of length at most \(4r\), with \(s\le15\), by polar integration. Bound it by \(10^5 r/(1+|x|)\). Each ball transform is \(3(\sin u-u\cos u)/u^3,\ u=r|x|/4\), of modulus at most \(\min(1,6/u^2)\) for \(u\ge1\), and at most 1 everywhere. Thus its fourth power is at most \(30^8(1+r|x|)^{-8}\).

The periodic sum of \(f\) over reciprocal translates has Fourier coefficients \(P\hat f(R)\) for \(R\in\Gamma\), by unfolding, since the volume of a reciprocal cell is \(P^{-1}\). The displayed decay gives absolute summability. By Fourier completeness and continuity, equality with the Fourier series holds at zero. For \(R\ne0\) use dyadic shells \(s\le|R|<2s\), starting at \(2\pi l\). Each has at most \((1+2s/(\pi l))^3\le100(s/l)^3\) points by packing disjoint balls. Their contribution, after division by \(P\), is at most
\[
      10^{20}r l^{-3}\sum_s s^2(1+r s)^{-8}
                      \le 10^{22}/(r l^3)
\]
by summing the two geometric series on opposite sides of \(r s=1\). This proves (I43). In particular with the bound \(l^{-3}\le10^{186000}\delta^2\) and \(r\ge\delta\), the right side is at most \(10^{186100} r\).

## 2. The deterministic bound

Use (I43) at \(a=2\) with (I42). For \(z_q\) in Theorem 39 the radial quantity in Theorem 38 is at most \(10^{93050}\sqrt D\). The triangle inequality adds at most \(\sqrt D\) for \(u_q\). Now use (H38) at \(h=1/4\), with \(A^{600}=(4\cdot10^5)^{600}<10^{3400}\). This gives (I39).

## 3. Simultaneous control for the random perturbation

If \(L_0^{-3}>10^{186000}\delta^2\) there are no gaps under consideration for any realization by (I42). Otherwise use (I43) in the original units. Here \(P=|\Omega|/(2\pi)^3\) is also in those units. For a fixed finite set of frequencies \(\mathcal S\) write \(Q=\sum_{q\in\mathcal S}|\sum_i\sigma_i\widehat W_i(q)|^2\). Then
\[
  \mathbb E Q\le \#\mathcal S\,D/P,\qquad
            \mathbb E Q^p\le(2p)^p(\mathbb E Q)^p\quad(p\ge1
                                           \text{ integral}).         \tag{I44}
\]
The first inequality follows because the variance at each frequency is a sum of squares, bounded by \(\sum_i |\operatorname{supp}W_i|^2/|\Omega|^2\le D/P\) using the cell supports. For the second write the real positive semidefinite quadratic form in the signs as a sum of squared real unit linear forms with nonnegative weights summing to \(\mathbb E Q\). Use convexity after normalizing these weights. For a unit real vector \(b\), \(\mathbb E (\sum_i b_i\sigma_i)^{2p}\le(2p)^p\). In the expansion only index lists with even multiplicities survive. Each can be paired into equal indices and each pairing sums to 1, with at most \((2p)^p\) pairings. The zero expectation case is immediate. Thus the probability of exceeding \(8p\mathbb E Q\) is at most \(4^{-p}\).

Take \(n=\lceil1/\delta\rceil,\ a_j=2+j/n\) for \(0\le j\le n\), and \(r_i=2^i\delta\) from \(i=0\) through the first radius at least 1. Use the shells with radius \(a_j\) and half-width \(3r_i\), at most 6. At \(p=\lceil20Y\rceil\), the total exceptional probability is bounded by
\[
        (n+1)(1+\lceil\log_2(1/\delta)\rceil)4^{-p}
                 \le 20Y\delta^{-1}4^{-20Y}\le\delta^{10}.
\]
On the complementary event each shell has random squared power at most \(8p\cdot10^{186100}3 r_i D\).

For a candidate gap with centre \(\lambda\in[1,2]\), a shell in (H38) of radius 2 and half-width \(r\in[\delta,1]\) corresponds to the physical shell about \(2\sqrt\lambda\) of half-width \(r\sqrt\lambda\). Take the nearest \(a_j\) and the smallest \(r_i\ge r\). Then \(3r_i\ge\delta+\sqrt2 r\), and \(r_i\le2r\). The coefficients in the annulus of (H38) with \(h=1/4\) have no contribution from \(U\), so \(B\le10^{93100}\sqrt{Y D}\) for every such gap. Theorem 38 gives (I41).

## 4. Binary profiles with many modes

One example in Theorem 39 uses a cubic cell with side \(N=2^m\) in the normalized spatial coordinates, so \(N/(2\pi)\) in wavelengths. The following is a check on the hypotheses at a prescribed energy only. Define two sign lists of length \(N\), starting at \((p_0,q_0)=((1),(1))\) and taking
\[
             p_{m+1}=(p_m,q_m),\qquad q_{m+1}=(p_m,-q_m)
\]
by concatenation. At each \(|z|=1\), the sum of squared moduli of the two polynomials with these coefficient lists is \(2N\), by the parallelogram identity at every doubling. Use one of the two lists on each coordinate and take their product, piecewise constant on the unit cubes. Each squared Fourier coefficient of the resulting array is at most \(8/N^3\), by integrating over each cube and applying the polynomial bound. In fact its average over the eight choices at frequency \(\xi=2\pi j/N\) is
\[
                     N^{-3}\prod_{i=1}^3
                                \operatorname{sinc}^2(\xi_i/2)
\]
with \(\operatorname{sinc}(x)=\sin(x)/x\). In the annulus of Theorem 39 this is at least \(2^{-6}N^{-3}\), by the elementary sine bound on \([-1.125,1.125]\). The number of points there divided by \(N^3\) tends to a strictly positive constant by the Riemann sum for the volume. Some choice therefore has power bounded below independent of large \(N\) in that fixed annulus. Multiply by \(1/4\), and add any bounded profile of modulus at most \(1/4\) on the cell with frequencies below 1, plus \(1/2\) for Maxwell. This is admissible. For smaller contrasts one can take arbitrarily many oscillations as well as arbitrarily slow changes on the same cell.

## 5. Checks

**Numerical.** In diffuse.py the shell majorant sums, evaluated by a truncated Fourier series and a random convolution average, were within .01 per unit of \(P\) on two lattices. It checks the counting inequalities, the normalized sign powers in §4 and the multiple-shell calculation on a skew grid. At \(N=64\) the mean array power in the prescribed annulus before the factor \(1/4\) was .07225. The maximum observed ratio of random shell power to its expectation in the small skew test was about 3.10. The script compact_random.py tests the moment step on general positive forms from spectral weights and checks a separate grid and rescaling argument.

**Limitations.** No width lower bound is inferred for binary or random profiles. Theorem 40 permits arbitrary cell size but uses a fixed energy range, independent signs and the stated restriction on the deterministic part. Theorem 39 uses a volume-normalized bound for each coefficient of the diffuse part. Neither assumes anything about the existence of a gap for a typical realization.
