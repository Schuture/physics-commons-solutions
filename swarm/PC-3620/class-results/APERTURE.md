# A power-weighted angular spread and rough reference profiles

**Theorem 36 (proved).** Use either three-dimensional equation of [NOTES.md](NOTES.md), \(0<\delta\le1/2\), \(Y=\log(2/\delta)\). In this chapter take
\[
 h=10^{-36},\qquad A=10^5/h,\qquad
                M_0=A^{10^{10}},\qquad M_{i+1}=M_i^{10^6}.
\]
Partition the annulus \(\big||q|-2\big|<h\) into two sets \(\mathcal T,\mathcal Z\). Take any line \(\ell\) through zero. Put
\[
  D_\ell^2=\sum_{q\in\mathcal T}\operatorname{dist}(q,\ell)^2|v_q|^2,
              \qquad Z^2=\sum_{q\in\mathcal Z}|v_q|^2.
\]
Then
\[
        w\le M_{10000}Y^{150}
              \big[\delta^2+\delta^{3/2}D_\ell+\delta^{13/8}Z\big].
                                                                    \tag{A36}
\]
In particular a second moment \(D_\ell^2\le K\delta\) and remaining mass \(Z^2\le K\delta^{3/4}\) give the square power up to logs, with no restriction on the slow modes. For the moment condition one can use angular spread with a change of constant by at most 3. In contrast to the maximum aperture in Theorem 15, the moment permits wider spread of the weaker frequencies. The statement here is just for one line. There is no requirement to have any power close to that line.

**Theorem 37 (proved).** Use an arbitrary invertible real \(3\times3\) matrix \(B\), so that \(2\pi B\) is a period basis in the normalized variables, and
\[
            V(x)=P\big((2\pi B)^{-1}x\big).
\]
Assume for some \(20/23\le\beta\le1\) and \(D_0\ge0\) the reference profile on the unit torus has
\[
                 \sum_{|j|\ge J}|P_j|^2\le D_0 J^{-\beta}
                                \quad(J>0).                        \tag{A37}
\]
Here \(P_j\) is the coefficient of \(e^{2\pi i j\cdot y}\). It suffices that the mean square of its translation difference at \(v\) be at most \(D_0 |v|^\beta\), for every \(v\). One may also replace \(P\) by an admissible profile on that torus within root mean square \(K\sqrt\delta\) of \(P\). Under these hypotheses,
\[
           w\le M_{10005} Y^{500}\delta^2(1+\sqrt{D_0}+K)^4 .        \tag{A38}
\]
In particular the bound is uniform in scale and shape. For \(\beta=1\) the proof of [Theorem 33](SKEW.md) gives smaller constants and needs less of the angular argument. Theorem 37 allows rougher profiles with decay exponent below one.

**Method.** In the estimate for a single widening cone of frequencies we keep refining the angular cells all the way to radius of order \(\sqrt\delta\). This bounds the cost of the slow couplings independently of the aperture. A trace estimate using the rank on a disk and the intersection volume of two shells measures the core of a wider cone. The combination with period size in Theorem 37 uses all three singular values of the cell matrix. All estimates in §§1–4 are **proved**.

## 1. Reduction and cone groups

Suppose (A36) fails. Use C.1–C.7 of [CURVED.md](CURVED.md), with \(t=w/64,\ b=h^2/1000,\ l=A^{-12},\ r=10\delta\) as there, the same measure \(\mathcal A\), and angular block diagonal \(D_0'\) with \(R_0=(|D_0'|+t)^{-1/2}\). The prime distinguishes the matrix from (A37)'s constant. The physical momentum on a base label \(p\) is \(p+s+y,\ |s|\le l,\ |y|\le r\), with frames computed at \(p+s\). Write
\[
 n(X)=\sum_j\min(1,\sigma_j(X)^2).
\]
We have \(\delta<4/M_{10000}\) by the crude width bound, \(Y>100,\ M_{9000}\delta^2<t\le\delta/16,\ t\ge\delta^{13/8}Z\) and
\[
            t/100\le8\mathcal A n(R_0(H-D_0')R_0).                  \tag{A39}
\]
Here \(H\) is the full matrix of C.1. The slow part and the part away from lengths 0 and 2 cost at most \(A^{60}Y^{80}\delta^2\) and \(A^{12}Y^6\delta^2\) respectively in this averaged count by C.7 and (C3). The \(\mathcal Z\) part costs at most
\[
                 M_{8000}Y^{120}(\delta^2+\delta^{13/8}Z)
\]
by [FILTER.md](FILTER.md) §§1–6 applied to just these transfers. In detail the proof of (G29)–(G38) allows an arbitrary finite annular selection. At §6 use the bound just before (G28) is concluded there, with the displayed choice of \(K\) in §6. The extra term \(\delta^2(\rho/t) Z^2\) inside its prefactor is bounded by \(M_{4000}\delta^{13/8}Z\) since \(\rho=M_{4000}\delta^{5/4}\). No \(t\)-error needs to be retained. All smallness requirements in that proof hold here.

Let \(e\) be a unit vector along \(\ell\) and \(q^\flat=q-(q\cdot e)e\). Identify the perpendicular plane with \(\mathbb R^2\). Set \(d_0=1/A\). First dispose of \(\mathcal T\) with \(|q^\flat|>10^{-8}d_0\) by (C3), using the squared norm estimate there. The squared mass is at most \(10^{16}A^2 D_\ell^2\), and \(t\ge\delta^{3/2}D_\ell\). Thus this costs at most
\[
               A^{20}Y^6(\delta^2+\delta^{3/2} D_\ell).
\]
Group the remainder by \(|q^\flat|\), first \([0,\sqrt\delta]\), then dyadic intervals \((d/2,d]\) with \(d=2^j\sqrt\delta,\ j\ge1\), ending at the first \(d\ge10^{-8}d_0\). Take \(d=\sqrt\delta\) in the first group. All these groups have \(d\le 2\cdot10^{-8}d_0\) and number at most \(4Y\). Write \(U(s)\) for the matrix of selected transfers in one group, and \(Z_d^2\) for their squared mass. They cross coarse cells by their length. We prove
\[
        \mathcal A n(\delta R_0 U(s) R_0)
              \le A^{300}Y^{106}(\delta^2+\delta^{3/2} d Z_d).
                                                                    \tag{A40}
\]
This suffices. Indeed \(d Z_d\le2D_\ell\) except in the first group where \(d Z_d\le\sqrt\delta\). Use (P2) in [PRISMS.md](PRISMS.md), \(n(\sum_{i=1}^m X_i)\le m\sum_{i=1}^m n(X_i)\). The right side of (A39) is at most \(M_{8500}Y^{130}\) times the bracket of (A36), a contradiction under failure of (A36).

## 2. Refinement and inner-disk estimate

Use the setup in P.1–P.7 of PRISMS.md with \(h_0=.1\), giving precisely the \(h,A\) here. Use the refinement parameter \(K=1\) **regardless of \(d\)**. We give details of the changes. Before refinement, take the selected coarse cells meeting \(|\theta^\flat|\le d_0/10\) in unshifted unit direction \(\theta\). For the part of \(U\) with an unselected end, P.1's argument applies with \(|q^\flat|\le2\cdot10^{-8}d_0\). Indeed \(|p\times p'|\ge d_0/10\) follows at the unselected end by using the cross product with \(q=p-p'\), since \(|q\cdot e|>1.9\). The rest of that argument uses only the diameter of the coarse cells and gives cost at most \(A^{30}Y^2\delta^2\).

For the selected-selected part \(U_*\), introduce the prism refinement of P.2–P.3, with rings of radii \(d_i=2^{-i}d_0\), stopping at \(2\cdot10^5\sqrt\delta\le d_I<4\cdot10^5\sqrt\delta\). Use the extra offset average in \(\mathcal A_*\). The weight \(R_1\) for the refined angular block diagonal \(D_1'\) obeys
\[
       \mathcal A_* n(R_1(D_0'-D_1')R_1)
                              \le 4 A^{150} Y^{90}\delta^2
\]
by (P7). That proof concerns just the slow transfers within the selected coarse cells. All its assumptions on \(t,\delta\) and the offsets hold with \(K=1\). Thus as in P.7, for \(U_*\) it suffices to estimate \(n(\delta R_1 U_* R_1)\), with factor \(10^5Y^2\) on this count and twice the preceding cost. This is (M9) with all nested projections identity.

Transfers with either end in an exceptional refined cell, including the central square, cost at most \(4A^{40}Y^{72}\delta^2\) in trace norm after including both weights and \(\delta\), exactly as in P.6 using (P13). The selection uses the transverse parameters and offsets, independent of the axial shift. Only Parseval and the rank bound are needed for its unrotated matrix.

For pairs of good cells in rings \(i,j\) with \(\min(d_i,d_j)\ge10^5 d\), (P15) holds with \(|x-x'|\le d\) for \(x=(p+s)^\flat,\ x'=(p'+s)^\flat\). In particular \(|x-x'|\le10^{-5}\min(d_i,d_j)\). For each fixed pair of ring centres, the argument after (P15) is unchanged. It uses only this last inequality, the opposite axial signs, the support of the offsets and the refined-cell diameters. The squared Hilbert–Schmidt cost after weighting, summing ring pairs and averaging with \(\delta\) included is at most \(A^{80}Y^{80}\delta^2\). The restriction on ring indices is fixed before applying that two-parameter estimate.

It remains to treat the part \(W\) on good pairs with \(\min(d_i,d_j)<10^5d\). On this part
\[
             |(p+s)^\flat|,\ |(p'+s)^\flat|\le 2\cdot10^5d          \tag{A41}
\]
by the upper ring bound \(1.5d_i\) or \(1.5d_j\) at the smaller end and \(|q^\flat|\le d\). At fixed \(s\) and offsets all selections are independent of \(y\). Use the radial labels \(\Pi_L,\Pi_J\) of S.3 of [SECTORS.md](SECTORS.md) in \(\big||p+s|^2-1\big|\), with \(L,J\ge\delta\). Write \(W_{LJ}=\Pi_L W\Pi_J\). We have
\[
 \begin{split}
 \int_{\mathcal B}\operatorname{rank} W_{LJ}\,dk
                       &\le 10^{14} d^2\min(L,J),\\
 \int_{\mathcal B}\|W_{LJ}\|_{\rm HS}^2\,dk
                       &\le 100 L J Z_d^2 .
 \end{split}                                                        \tag{A42}
\]
For the rank, count rows and columns separately. The disk in (A41) has area at most \(4\pi\,10^{10} d^2\). The axial length in the radial bound is at most \(5L\) on the row side since the absolute axial components exceed .9, and similarly \(5J\) for columns. Unfold in \(k\) and include the two components for Maxwell. The squared norm follows by (S7) with \(|q|\ge1\), summing the squared coefficients, with no need to impose (A41).

Use \(R_{1,l}\) for the weight restricted to spectral values of absolute value at most \(\delta\). In each refined cell the estimates of (S5) are valid with \(p+s\) in place of the base momentum and integration in \(y\), as in P.5. This uses just the fixed blocks in that average and their velocity in a common direction within each block. In particular the second estimate in (S10) and (A42) give
\[
\begin{split}
 \int_{\mathcal B}dk\, r^{-3}\!\!\int_{|y|\le r}
     \|\delta R_{1,l} W_{LJ} R_{1,l}\|_1\,dy
 &\le \frac{A^3Y\delta^2}{LJ}
                   \int_{\mathcal B}\|W_{LJ}\|_1\,dk\\
 &\le 10^8 A^3 Y\delta^2\,d Z_d/\sqrt{\max(L,J)}
 \ \le\ A^5 Y\delta^{3/2}d Z_d .
\end{split}                                                        \tag{A43}
\]
The inequality uses Cauchy–Schwarz on singular values and on \(k\). Either high spectral end costs at most \(A^9Y\delta^2 Z_d^2\) in averaged squared norm per radial pair, by (S13) with the second line of (A42). Summing at most \((4Y)^2\) radial pairs with the squared triangle bound where needed, averaging the remaining parameters, and using (P2) and the comparison above proves (A40). In this argument the constant cost of refining the slow couplings is independent of the largest aperture. Only (A43) involves the varying aperture. This proves Theorem 36.

## 3. Fourier tail and the three lengths of a deformed cell

For Theorem 37, let \(m\le m_2\le M\) be the singular values of \(B\), and \(L\) the shortest nonzero length in \(B\mathbb Z^3\). We retain the subscript on the constants \(M_i\) to distinguish them from the largest length. To see the sufficient translation condition in Theorem 37, average over \(|v|=1/J\). As in (G37) of SKEW.md the multiplier on each \(|P_j|^2\) with \(|j|\ge J\) is at least 1. This proves (A37). Put \(C_0=1+\sqrt{D_0}+K\). With the allowed errors, for any \(J>0\) we have
\[
     \left(\sum_{|j|\ge J}|v_{B^{-\mathsf T}j}|^2\right)^{1/2}
                       \le\sqrt{D_0}J^{-\beta/2}+K\sqrt\delta .      \tag{A44}
\]
Indeed \(q=B^{-\mathsf T}j\) is the physical Fourier mode in the normalized units. Use the triangle inequality for the coefficient sequences. The lattice here is for the actual medium.

Set
\[
                          T=\delta^{-3/(4\beta)} .
\]
If \(m\ge T\), all terms in the annulus in (A36) have \(|j|\ge T\). Its entire root mean square is \(\le C_0\delta^{3/8}\) by (A44), giving (A38) with \(\mathcal T\) empty. If \(M\ge\delta^{-1/\beta}\), take a left singular vector of \(B\) for \(M\) as axis in [Theorem 32](ESCAPE.md). Since \(|q\cdot e|\le |j|/M\), (A44) bounds the exceptional root mean square there by
\[
                    C_0 (10^4Y)^{1/2}\sqrt\delta .
\]
Equation (E32) proves (A38) in that case.

It remains that \(m<T,\ M<\delta^{-1/\beta}\). Apply [Theorem 27](PERIOD.md) with \(h=10^{-36}\), no clusters and all the annulus power. By (A44) the root mean square there is bounded by \(\sqrt{D_0}m^{-\beta/2}+K\sqrt\delta\). Thus for \(x=1/(\delta L)\)
\[
            x^2\le M_{10001}Y^{180} C_0 (T/m)^{\beta/2}.            \tag{A45}
\]
The lattice volume inequality \(\pi L^3/6\le m m_2 M\) follows by injecting the open ball of radius \(L/2\) in the torus. In particular
\[
 \begin{split}
 \frac{\delta^{-1/2}T^{1-\beta/2}}{m_2}
 &\le 2 \delta^{5/2-1/\beta} T^{1-\beta/2} m x^3\\
 &\le 2(M_{10001}Y^{180}C_0)^{3/2}
              (m/T)^{1-3\beta/4}\,\delta^{\,23/8-5/(2\beta)} .
 \end{split}                                                        \tag{A46}
\]
Here \(m/T<1\) and both exponents on the last line are nonnegative precisely in the range needed, including \(20/23\). Keeping \(m\) in (A45) is useful. Taking the unrestricted period exponent in its place would lose a power in (A46).

## 4. Taking the line along the short singular direction

Let \(\ell\) in (A36) be the line of a left singular vector for \(m\). Then
\[
           \operatorname{dist}(B^{-\mathsf T}j,\ell)\le |j|/m_2
\]
by expanding in singular vectors. Use \(|j|>T\) in the annulus as \(\mathcal Z\), the rest as \(\mathcal T\). Thus \(Z\le C_0\delta^{3/8}\). For the moment,
\[
            D_\ell\le 2\sqrt{D_0}\,T^{1-\beta/2}/m_2
                                           +3K\sqrt\delta .         \tag{A47}
\]
For the contribution from \(P\) sum on \(T2^{-i-1}<|j|\le T2^{-i}\), \(i\ge0\). The sum of \(|j|^2 |P_j|^2\) is bounded by
\[
 D_0 T^{2-\beta} 2^\beta\sum_{i\ge0}2^{-(2-\beta)i}
                                 \le4D_0 T^{2-\beta}.
\]
For the error use the maximum distance 3 on the annulus. This proves (A47). Combining (A46), (A47) and (A36) proves (A38), since \(150+270\le500\), \(C_0\ge1\) and the constants fit into \(M_{10005}\).

## 5. Small tests and limitations

**Numerical.** [aperture.py](scripts/aperture.py) samples joint radii on the two shells, the disk and outer-ring conditions, and the radial trace factor. It also evaluates (S10) on matrices with 87 labels at each pole, 125 different transfers, and a nondiagonal perturbation in each block, using enlarged parameters. The measured ratios in the rank estimate on matrix trace norms were at most .852. See [output](output/aperture.txt) and the prism and sector tests in Theorems 15 and 7. [rough_axes.py](scripts/rough_axes.py) checks the singular direction and Fourier estimates with lacunary profiles. For three choices of \(\beta\), including \(20/23\), the numerical ratio in (A46) with variable prefactor and randomly sampled lengths obeying the period and volume conditions was at most .953. See [output](output/rough_axes.txt). The period, filter, and large-axis estimates are tested with the corresponding earlier theorems.

**Limit.** The endpoint \(20/23\) arises from (A46) only. This argument gives no evidence of a sharp regularity threshold. It does not use the angular distribution of coefficients within the sets at fixed reference length. The large constants in (A36) and (A38) come from the filtered energy estimate of Theorem 26.
