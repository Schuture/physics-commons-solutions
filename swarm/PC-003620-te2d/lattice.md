# Prescribed period lattice and material fraction

**Proved, computer assisted via the polygon estimates.** For any fixed filling fraction strictly between zero and one, the common \(4/3\) law holds with exactly the two prescribed materials on every sufficiently large prescribed lattice, with that lattice the full group of periods. This holds also when several test energies are prescribed. The minority material can occupy identical disks with controlled radii and separation. We also prove a bound uniform down to arbitrarily dilute mixtures, allowing disks of different sizes. At extreme dilution, the two effective indices can shift the gap positions by much more than the width we construct. We use two lists of target energies in the same polygon construction, allowing collisions between lists. We derive the effective limits directly using coated disks. The status label applies through §7.

## 1. The results

Let \(0<\delta\le\exp(-10^{14})\), take \(0<f<1\) as the required area fraction with dielectric \(1+\delta\), and write
\[
 \begin{gathered}
     p=\min(f,1-f),\quad s=p\delta,\quad B=10^{800},\\
 N=\text{least integer}\equiv1\bmod4\text{ at least }(10^{11}/s)^{2/3},
                       \qquad h=\pi/N .
 \end{gathered}
\]
Let \(E_*>0\), \(m\ge1\) an integer, \(B^{2m}\le N^{10^{-6}}\). Prescribe energies with
\[
 \begin{split}
       &(1+10^{-9}) E_*\ge\lambda_0>\cdots>\lambda_{m-1}\ge E_* ,\\
       &|\lambda_i/\lambda_j-1|\ge B^{20000m}h^2\qquad (i\ne j).
 \end{split}                                                       \tag{I1}
\]
There is room for such a list since \(B^{20000m}\le N^{.01}\) and \(m\le\log N\). For a prescribed full-rank period lattice \(\Lambda\) let
\[
                \mathcal L=\frac{\sqrt{E_*}}{2\pi}
                        \min_{v\in\Lambda\setminus\{0\}}|v| .
\]

**Theorem I.** Put \(J_*=2m\) if \(p\ge\delta\), and \(J_*=10^5m^2\) otherwise. It suffices that
\[
                     \mathcal L\ge10^{45}B^{J_*}s^{-4/3}.          \tag{I2}
\]
There is a dielectric taking only \(1,1+\delta\), with the exact fraction \(f\) and full period group \(\Lambda\), for which the intervals
\[
    \lambda_j(1-\eta,1+\eta),\qquad
                \eta=10^{-30}B^{-J_*}s^{4/3}                     \tag{I3}
\]
are in distinct complete gaps, also distinct gaps for each polarization. A finite family of disjoint disks per cell, periodically repeated, suffices for the minority material. If \(p\ge\delta\) the disks can be identical with radius at least \(10^{-7}\sqrt p\) and boundary separation at least \(10^{-8}\) in **each** set of midgap wavelength units.

**Shorter lattice threshold for one gap.** If \(p\ge\delta,\ m=1,\ \delta\le\exp(-10^{411})\), then with \(\beta=10^{-400}\) it suffices that \(\mathcal L\ge10^{45}s^{-(4-2\beta)/3}\), and we may take \(\eta=10^{-30}s^{4/3}\), with identical disks.

The period cell is prescribed exactly. In units of \(2\pi/\sqrt{\lambda_{\rm mid}}\) each generator is multiplied by \(\sqrt{\lambda_{\rm mid}}/(2\pi)\), with
\(\lambda_j/(1+\delta/2)\le\lambda_{\rm mid}\le\lambda_j/(1-\delta/2)\) for the corresponding gap by [NOTES.md](NOTES.md) §2. In particular one can take a square at the indicated threshold or scale any lattice shape. For fixed \(f,m\) the powers of \(\delta\) in the width match the general upper bound. When \(p\) also tends to zero there is a difference between the lower power of \(p\) in (I3) and the upper bound \(\min(2^{300}(\delta\sqrt p)^{4/3},2^{1100}p\delta)\) from [variance.md](variance.md) and [dilute.md](dilute.md). We make no optimality claim in that variable.

## 2. Putting polygons on the prescribed lattice

Normalize space by \(y=\sqrt{E_*}x\), so energies are in units of \(E_*\). The desired lattice \(\Lambda'=\sqrt{E_*}\Lambda\) has reciprocal \(\Gamma'\) using dot products in \(2\pi\mathbb Z\). Its covering radius is at most \(2/\mathcal L\). Indeed use the reduced basis in (A2) of [area.md](area.md) for \(\Lambda'\) with \(\rho=2\pi\mathcal L\). The reciprocal basis has lengths \(2\pi/\Delta\) and \((2\pi/\rho)\sqrt{1+(\theta/\Delta)^2}\), both at most \(2/(\sqrt3\mathcal L)\). Round the two coordinates.

For a desired mesh parameter \(\gamma\) with \(\gamma\mathcal L\ge10^6\), round the two columns of \(\gamma I/2\) in \(\Gamma'\). This gives
\[
 \Gamma_0=\gamma D\mathbb Z^2\subset\Gamma',\qquad
 \|D-I/2\|\le10^{-5},\qquad
 C=D^{-T}/2,\qquad\|C-I\|\le3\cdot10^{-5}.                         \tag{I4}
\]
The corresponding periods are \(\Lambda_0=C(P\mathbb Z^2)\) with \(P=4\pi/\gamma\), so \(\Lambda'\subset\Lambda_0\) with finite index. Ordinary rounding to \(\Gamma_0\) costs at most \(\gamma\). We first build a smooth target with the possibly extra periods \(\Lambda_0\).

Here are the estimates we use from [multigap.md](multigap.md). Take an integer \(N'\equiv1\bmod4,\ N\le N'\le 2NB^{40000m^2}\), write \(h'=\pi/N'\), and take \(r\le 2m\) targets
\[
  1\le\mu_{r-1}<\cdots<\mu_0\le 1+10^{-8},\qquad
        |\mu_i/\mu_j-1|\ge B^{8000r}(h')^2\quad(i\ne j).
                                                                    \tag{I5}
\]
Use \(n_i\) least \(\equiv1\bmod4\) with \(n_i\ge N'B^i\), \(h_i=\pi/n_i\), \(s_i=\sqrt{\mu_i}\) and
\[
          \gamma=10^{-12}\min_i s_i h_i^2,\qquad
          \delta' =10^9/(N')^{3/2}\le s/100.
\]
These are the parameters of (M17) with base \(N'\) and normalized free radius \(s_i\), setting the mean material factor there to one and using only the mass \(\rho\). All the construction estimates there use the bounds on ratios of the \(s_i\), the mesh and \(N'\). We have \(\log N'\ge 10^{12}\), \(\delta'\le\exp(-10^{14})\), \(B^r\le(N')^{10^{-6}}\). Use \(N'=N,\ r=m\) when \(p\ge\delta\). Thus in either application
\[
       h_i^2\ge10^{-17} B^{-J_*}s^{4/3},\qquad
                       \gamma\mathcal L\ge10^6.                  \tag{I6}
\]
In fact \(N\le2(10^{11}/s)^{2/3}\) and \(n_i\le2N'B^i\), with \(80000m^2+4m\le10^5m^2\) in the larger range.

Use (M17) with lattice \((\gamma/s_i)D\mathbb Z^2\) for source \(i\). We record why no square-grid assumption is needed.

* All ideal angles and all errors in vertex positions are as in §§2–4 there, with rounding \(\le\gamma/s_i\). This also suffices in [lower.md](lower.md). The label shifts, signs and assignments use only lattice addition, including negation. Every momentum estimate on a translate still holds.
* In the proof of (M15) there is a cell contained in a square of side \(20\pi s_i/\gamma\) using \(\|C\|\le2\). The mesh with spacing \(\le n_i^{-3}\) still needs at most \(n_i^{12}\) points since \(\gamma/s_i\ge n_i^{-2.01}\). The rank count in (13) of [product.md](product.md) uses at most \((1+24 n_i s_i/\gamma)^2\le n_i^8\) possible labels by applying \(D^{-1}\). In the weight comparison for arbitrary translates the base point may be taken to have length at most \(\gamma/s_i\). The one- and three-shift counts refer to the ideal regular angular grid with the same errors. Thus (M15) and the full estimates of §6 there hold.

Use
\[
       u_0(y)=-\sum_{i=0}^{r-1} h_i^2 Q_i(s_i y),\qquad
                       u=u_0-\langle u_0\rangle .
\]
Then
\[
      \|u\|_\infty\le .06\delta',\qquad
                    |\langle u_0\rangle|\le10^{-20}h_i^2
                               \quad\text{for every }i .          \tag{I7}
\]
In fact \(|\langle Q_j\rangle|\le1/n_j+n_j^{-1/10000}\) by testing (M15) at \(a=1\) on a momentum on the unit circle in a suitable translate. Only the constant in (2) of lower.md has zero frequency, by distinct vertices and their opposite pairing. Summing after multiplication by \(h_j^2/h_i^2\le4 B^{2r}\) proves (I7), using \(8r B^{2r}(N')^{-1/10000}<10^{-20}\).

## 3. Allowing a change of slope in the effective mass

At each target use the coordinates \(s_i y\) and weight
\(J_i=1+\big||\xi|^2-1\big|/h_i^2\). Write \(\mathcal T_u\) for multiplication by \(u\) in Fourier coordinates after this change of scale. In addition to the lower bound we have
\[
           \|J_i^{-1/2}\mathcal T_u J_i^{-1/2}\|
                            \le 10^{130} h_i^2.                  \tag{I8}
\]
For every other source this follows from the absolute norm sums over sources in §6 of multigap.md, and the error estimate there covers \(Q_i-P_i\) as well. For the term \(P_i\) itself, the first estimate of (M4) holds also at **exactly** \(a=1,\ D=0\). Indeed §2.2 there handles \(\max(T,U)\ge n_i^{.01}\), and §2.3 handles every smaller pair with \(R=\max(T,U)\) and \(Z=10^4R\), since \(R\ge10^{-12}D^2\). The shared part has norm at most two and the remaining lag restriction gives the same logarithm in \(2TU\). The dyadic summation giving (M3) at \(b=1\) gives the bound \(10^{120}\). This use of shared terms avoids a logarithm of the polygon size. Add the mean bound in (I7).

Consequently for either polarization and any real periodic mass
\[
           \rho=1+\chi u+e,\qquad |\chi-1|\le2\delta,\qquad
                                \|e\|_\infty\le10(\delta')^2,     \tag{I9}
\]
with the indicated periods \(\Lambda_0\) and constant \(\chi\), the spectrum avoids
\[
                  \mu_i(1-10^{-7}h_i^2,1+10^{-7}h_i^2) .          \tag{I10}
\]
To check this, use the parallel weighted lower bound \(9\cdot10^{-6}\) of §6 of multigap.md at \(\mu_i\), before centering and changing the slope. After dividing by \(h_i^2\), the three further errors are at most
\[
         10^{-20},\qquad 2\delta\,10^{130},
                    \qquad 10(\delta')^2/h_i^2<10^{-18}.
\]
The last uses \(n_i\le2(N')^{1+10^{-6}}\). The TE parallel compression never increases these norms. Perpendicular elimination has error \(\le2(\delta')^2/h_i^2\) since \(\|\rho-1\|_\infty\le\delta'\). The same inverse argument as in NOTES.md §3 proves (I10), with room for the stated smaller interval. Passing to \(\Lambda'\) leaves each spectrum unchanged by the whole-space identification in NOTES.md §2.

## 4. Identical disks when the minority fraction is at least the contrast

Put \(A=1+\delta f\). Use \(r=m,\ N'=N,\ \mu_i=A\lambda_i/E_*\), satisfying (I5) by (I1). Thus (I10) holds for the normalized density \(\rho_0=1+u\). Write \(d=1\) if the minority material is high, \(d=-1\) otherwise, choosing the former in a tie. We seek the unit-mean mass
\[
          \rho_1=1+\frac{d\delta}{A}({\bf1}_{\mathcal D}-p)
\]
with the minority material in \(\mathcal D\). Then \(A\rho_1\) takes exactly the two required values.

Use coordinates \(y=Cz\) with \(C\) in (I4), so \(z\) has a square of side \(P=4\pi/\gamma\) as cell. Apply the moment construction of [disks.md](disks.md) §2 with density
\[
                         g(z)=1+d\,A u(Cz)/s .
\]
It has mean one and \(|g-1|\le .02\) by (I7). Set \(a=P/\lceil10^4 P\rceil\). In \(y\) use circular disks of radius
\[
                         R=a\sqrt{p\det C/\pi}.
\]
In \(z\) the averaging set of (D2) is the ellipse \(\{|Cz|\le R\}\) of area \(p a^2\), contained in \(|z|<.4a\) by (I4). Use bandwidth 5 in \(z\) since the test frequencies \(C^T q\) for \(|q|\le4\) have length at most 5.

Here are the changes in that proof. The bound in (D3) is now 16, since \(1.02\cdot 2\sqrt2\cdot5\exp(20a)<16\). The same rectangles, centroids and clearance work, because the averaging set is centered and lies in the stated ball. The initial dual residual is at most \(8(.55+.16)a^2<6a^2\). The derivative image contains the dual ball of radius \(1/2\) by \(.98-32a>1/2\). Each Newton step moves centers by at most twice the current dual residual \(E\) and gives residual at most \(32E^2\). The ratio stays below .001 and total motion below \(.02a\). This proves (D2) with these changes. Multiplication of the moment identity by \(p\) gives
\[
                 (\rho_0)_q=(\rho_1)_q\quad (|q|\le4)
\]
on \(\Gamma_0\), and thus on \(\Gamma'\) since extra coefficients of both are zero. The exact area fraction is \(p\).

To make the period group exact, work on the larger cell of \(\Lambda'\). Change the location of one disk by an arbitrarily small amount, maintaining the radius and all clearances except for reducing the guaranteed boundary separation to \(.08a\) in \(y\). A translation preserving this medium even almost everywhere must permute the disk centers on the torus, since the closed disks are separated and are the support of the minority measure. There are at least three disks. For a nonzero translation one unmoved center must go to another unmoved center, and the changed center must go to an unmoved one. The first condition gives a finite list of translations, the second a finite list of forbidden new centers. Avoid those points. Use \(\rho_1,\mathcal D\) henceforth for the changed configuration.

For \(\Pi\) the projection to \(|\xi|\le2\) in any fiber, we may require
\[
      \|\Pi(\rho_1-\rho_0)\Pi\|\le p\delta^2,\qquad
                  \|{\bf1}_{\mathcal D}\Pi\|^2\le 2p .            \tag{I11}
\]
Indeed make the sum of the changes to the Fourier coefficients of \(\rho_1\) at \(|q|\le4\) at most \(p\delta^2\). This is possible by continuity and finiteness for the prescribed lattice. The second estimate follows by compressing \({\bf1}_{\mathcal D}=p+d A(\rho_1-1)/\delta\) and using \(\|u\|_\infty\le.001s\).

The spectral transfer in (D1) of disks.md now costs at most \(24p\delta^2\) in either direction. In the interval \([3/4,5/4]\) the high inverses still have norm at most 2. Each off-diagonal part of the two pencils has norm at most \(2\delta\sqrt p\) by (I11) for \(\rho_1\), and by the full amplitude bound for \(\rho_0\). Thus the Schur difference is at most \((5/4+16)p\delta^2\). The same mass conjugation and null-vector argument prove the claimed transfer. This error is \(<10^{-10}\min_i h_i^2\), since
\[
        p\delta^2/s^{4/3}\le\delta^{1/3},\qquad
        B^{2m}\le N^{10^{-6}},\qquad N\le 2(10^{11}/\delta^2)^{2/3}.
\]
Using (I6),(I10) and dividing energies by \(A\) gives (I3) after undoing the spatial normalization. The disk and separation bounds follow from \(a\ge1/10001\), (I4) and \(\sqrt{\lambda_{\rm mid}/E_*}/(2\pi)\ge .1\).

To see distinctness, the target \(\rho_0\) after constant scaling has range within \([1,1+s]\), so both individual spectra have no gap wider than \(2^{170}s^{4/3}\) by (1) of NOTES.md. Between adjacent normalized targets use the middle third of their interval. By (I1) that third has relative width larger than \(2^{170}s^{4/3}\), since \(h^2\ge10^{-17}s^{4/3}\). Thus it contains a spectral point for each polarization. These points stay between targets after transfer by (I11). This proves distinctness for both spectra and for their union.


## 5. Shortening the lattice requirement in the identical-disk case

Use one polygon as in [warped.md](warped.md), still with \(N,h\) of §1. This is precisely the choice of \(N\) in Theorem W at contrast \(s/1000\) under the stated smaller-\(\delta\) hypothesis. In the coordinates \(\sqrt{\mu_0} y\), use \(\gamma_W D\mathbb Z^2\) with \(B_W=h^{-\beta}\), \(\gamma_W=h^2 B_W\). Choose \(D\) by (I4) with \(\gamma=\sqrt{\mu_0}\gamma_W\). Indeed \(h^2\ge10^{-17}s^{4/3}\) gives \(\gamma\mathcal L\ge10^6\) even with the shorter threshold. The following checks extend Theorem W to these lattices.

* For the exceptional directions \(\mathcal C\) in (W3) take the nonzero vectors of \(D^{-T}\mathbb Z^2\) of length at most \(B_W^2\), again counting directions without repetitions. The shortest length is at least one, and the absolute determinant of any two independent vectors is at least one by \(\det D<1\). Also each comes from an integer vector of norm at most \(B_W^2\). Thus the same count \(9B_W^4\), angular separation \(B_W^{-4}\) and antipodal symmetry hold. In the dual test of (W4), the vector denoted by \(m\) there belongs to this dual lattice before the common mesh scaling. Its components obey exactly the same two bounds. This gives the same contradiction away from \(\mathcal C\), and ordinary rounding costs at most \(\gamma_W\) near \(\mathcal C\).
* The proofs from (W5) through (W20) require only the indicated spacing properties, geometry and additive shifts, now unchanged in their bounds. For the product in §6 there, the mesh and rank bounds hold as in §2 above. Translating to an arbitrary fiber still uses a shift of norm \(\le\gamma_W\). Thus the final weight comparison there costs at most \(20B_W\) as before.

Take \(u_0=-h^2 Q(\sqrt{\mu_0} y)\) and subtract its mean to obtain \(u\). The bound on \(\|Q\|_\infty\) gives \(\|u\|_\infty\le.001s\). The mean of \(Q\) has modulus \(\le10^{-8}+1/N\) by the weighted product error at any unit momentum and the constant in (W13). The shift due to subtracting this mean costs at most \(2\cdot10^{-8}h^2\) in the unscaled pencil, compared to its lower bound \(10^{-6}h^2\) at 1 in the polygon coordinates. Thus (I10) still holds for \(1+u\) at this single target with \(h_0=h\), without any need for (I8). Apply §4 to get the shorter threshold assertion.

## 6. Two effective mass functions from a variable filling

For the rest, allow \(p\) arbitrarily small. Denote the majority and minority dielectric values by \(b,c\), respectively, with \(c-b=d\delta,\ d=\pm1\). For \(0\le v\le1\) put
\[
     t=\frac{c-b}{c+b},\qquad
     A(v)=b+(c-b)v,\qquad F(v)=b\frac{1+tv}{1-tv}.
\]
In particular \(A(p)=1+\delta f\). For a smooth \(\Lambda'\)-periodic filling function \(v(y)\) of mean \(p\) with \(.98p\le v\le1.02p\), we will realize the following two limiting problems by a single sequence of exact binary media.
\[
 \begin{array}{ll}
     \mathrm{TM} &-\Delta u=\lambda A(v)u,\\
     \mathrm{TE} &-\nabla\cdot(F(v)^{-1}\nabla u)=\lambda u .
 \end{array}                                                       \tag{I12}
\]
We prove the convergence needed for gaps in both directions, including varying quasi-momenta for the exclusion.

### 6.1. Local fields

Take a disk of radius \(R\) centered at the origin with core radius \(R\sqrt{v_j}\), \(0<v_j<1\). Give the core dielectric \(c\), the shell \(b\), and write \(\varepsilon_j\) for this coefficient on the disk. For any real unit vector \(e\) the function
\[
 w(y)=
   \frac{e\cdot y}{1+tv_j}
       \begin{cases}
          1+t,& |y|\le R\sqrt{v_j},\\
          1+t v_j R^2/|y|^2,& R\sqrt{v_j}<|y|\le R
       \end{cases}                                                \tag{I13}
\]
equals \(e\cdot y\) on the outer boundary, is continuous and harmonic within each part, and has continuous normal component of \(\varepsilon_j^{-1}\nabla w\) across the inner circle. Indeed \((1+t)/c=(1-t)/b\) and the radial derivative of \((e\cdot y)/|y|^2\) on each circle is \(-e\cdot n/|y|^2\). The outer normal flux is \(F(v_j)^{-1} e\cdot n\). Also \(|\nabla w|\le2\) piecewise since the dipole gradient is the reflection of \(e\) times \(|y|^{-2}\), and \(|w-e\cdot y|\le2 R\). Thus
\[
       \varepsilon_j^{-1}\nabla w-F(v_j)^{-1}e
\]
extended by zero off the disk is divergence free in distributions. It has integral zero, by testing with coordinate functions times a cutoff equal to one near the disk. The mean dielectric on the disk is \(A(v_j)\).

### 6.2. From disks to the two operators

On the torus with lattice \(\Lambda'\), for every sufficiently large integer \(n\) take finitely many disjoint closed outer disks of radii \(\le1/n\), leaving relative area \(<1/n\). Take at least two. For instance in the open cell take a sufficiently fine square grid so that the squares with closures inside cover at least half of the open area, by pointwise exhaustion except on the boundary of measure zero. Place a disk of radius one third of the pitch in each. Continue on the open remainder, removing a fixed fraction of the remaining area at each step. Choose \(v_j\) as the average of \(v\) over disk \(j\), times a common factor making the total core area equal to \(p\) times the cell area. The factor tends to one by the area estimate, so these numbers are positive and \(<.6\) for large \(n\). Make the largest core unique by increasing the fraction in one maximal core and decreasing one other, preserving area and changing both fractions by at most \(1/n\). This is possible by taking the change small enough. The largest core per cell forces period group exactly \(\Lambda'\), since any period permutes the separated core disks on the torus.

Set \(\varepsilon_n=c\) in the cores and \(b\) elsewhere, \(a_n=\varepsilon_n^{-1}\). The fractions \(v_j\) approximate \(v(y)\) uniformly inside the outer disks by uniform continuity. Thus \(\varepsilon_n\to A(v)\) weakly against every cell \(L^1\) function. Test first against continuous functions using their oscillation on each disk, the mean on that disk and the vanishing uncovered area, then use boundedness and density. For each \(e\), use coordinates centered at each disk in (I13) and let \(\psi_n=w-e\cdot y\) there in these local coordinates, zero elsewhere. Then \(\psi_n\in H^1\) by continuity across the finitely many circles and integration by parts, \(\|\psi_n\|_\infty\le2/n\), and
\[
       a_n(e+\nabla\psi_n)=G_n+J_n,\qquad
       G_n\longrightarrow F(v)^{-1}e\ \text{in }L^2,\qquad
       \operatorname{div} J_n=0,\quad J_n\rightharpoonup0
                                              \ \text{in }L^2.    \tag{I14}
\]
Here \(G_n=F(v_j)^{-1}e\) in each disk and \(b^{-1}e\) outside. For \(J_n\) use the uniform bounds and its zero integral in each disk as in the dielectric test.

Use the periodic gauge so \(D_k=\nabla+\mathrm i k\). If \(k_n\to k\), \(u_n\) are uniformly bounded in \(H^1\) and \(u_n\to u\) in \(L^2\), with \(j_n=a_n D_{k_n}u_n\) satisfying a uniform \(L^2\) bound on \(\operatorname{div} j_n\), then
\[
                          j_n\rightharpoonup F(v)^{-1}D_k u
                                            \quad\text{in }L^2.   \tag{I15}
\]
Indeed test the component along \(e\) against a smooth scalar \(\phi\) using ordinary bilinear dot products. Adding \(\int \phi j_n\cdot\nabla\psi_n\) to the integral costs \(o(1)\) by integration by parts, the divergence bound and \(\|\psi_n\|_\infty\). By (I14) the resulting integral is
\(\int \phi D_{k_n}u_n\cdot(G_n+J_n)\). The \(G_n\) part has the required limit by weak convergence of the gradients and strong convergence of \(G_n\). For \(J_n\), move the gradient onto \(\phi\) using its zero divergence and then use strong convergence of \(u_n\) and weak convergence of \(J_n\), also for the \(k_n\) term. Density proves (I15).

### 6.3. Gap convergence

First, any bounded convergent sequence of spectral points of either polarization along \(n\to\infty\) limits to a spectral point of its operator in (I12). Work along a subsequence in one polarization on which the quasi-momenta converge in a fixed closed reciprocal cell. Use normalized eigenfunctions, or unit approximate eigenfunctions with \(L^2\) residual tending to zero, in the respective scalar equations. This is possible by the spectral theorem and the uniform mass bounds for TM, using the mass conjugation of NOTES.md §2. Testing with the functions gives a uniform \(H^1\) bound. After passage to a further subsequence they converge strongly in \(L^2\) and weakly in \(H^1\), by taking Fourier coordinates and using the uniform square tail bound \(O(R^{-2})\) for \(L^2\) at frequencies above \(R\). The limit has norm one. For TM pass to the weak equation by strong convergence of the functions and the dielectric test above. For TE the equation bounds \(\operatorname{div} j_n\) in \(L^2\), including the bounded quasi-momentum term. Use (I15). Both limit equations hold on smooth tests and hence throughout the form domain.

Second, every spectral point of either limit problem is approached by spectral points of that polarization. At a corresponding fixed quasi-momentum take a scalar eigenfunction \(u\ne0\) for \(\lambda\). Its existence follows also by the same compactness argument on approximate unit eigenfunctions with fixed coefficients. For TM solve
\[
           (D_k^*D_k+\varepsilon_n) z_n
                               =(\lambda+1)\varepsilon_n u ,
\]
and for TE solve \((D_k^* a_n D_k+1) z_n=(\lambda+1)u\). These are the coercive form equations of NOTES.md §2. Again the energy bound gives \(H^1\) compactness into \(L^2\) and in TE the divergence bound holds. The same passage to the limit shows that every \(L^2\) limit is \(u\), by uniqueness in the corresponding shifted equation of (I12). Thus \(z_n\to u\) strongly in \(L^2\). Subtracting the eigenvalue equation at \(\lambda\) on \(z_n\) now gives residual tending to zero, bounded by \(2(\lambda+1)\|z_n-u\|_2\). This implies the claimed approximation by spectral distance, using mass conjugation in TM.

In particular any compact intervals avoided by the respective limiting spectra are also avoided for all sufficiently large \(n\), by subsequence compactness. Any finite list of spectral points strictly between such intervals can be retained to arbitrary accuracy. No quantitative convergence rate in \(n\) is required since the lattice is fixed first.


## 7. Aligning the targets at arbitrary dilution

We now treat the case \(p<\delta\). The following two lists account for the different means in (I12) as follows.
\[
                   A(p)\lambda_i/E_*,\qquad F(p)\lambda_i/E_* ,
                     \qquad 0\le i<m .
\]
All entries lie in \([1,1+10^{-8}]\). Indeed \(F(p)\) lies between the two material values by its monotonicity and endpoints. Sort the \(2m\) entries in decreasing order, with ties allowed. We must control possible near coincidences across the two lists.

Put \(R=B^{20000m}\). For \(k=0,\ldots,2m-1\) consider the closed intervals
\[
        [\,B^{-100m} h^2 R^{-2k},\ 2 B^{16000m} h^2 R^{-2k}\,].
\]
They are disjoint since \(R^2>2B^{16100m}\). At least one of them contains none of the \(2m-1\) successive relative spacings, taken as larger divided by smaller minus one. Fix such a \(k\), put \(H=h R^{-k}\), and let \(N'\) be the least integer \(\equiv1\bmod4\) at least \(N R^k\). Then \(H/2\le h'\le H\) and \(N'\) is in the range of §2.

Group successive entries if the spacing is below \(B^{-100m}H^2\), taking connected groups. Every group has diameter at most \(4m B^{-100m}H^2\) in absolute energy by summing the differences. By (I1) at most one entry from each list is in it. Choose one representative per group. The resulting \(r\le2m\) targets satisfy (I5) in both orders, because successive groups have spacing \(>2 B^{16000m} H^2\), all ratios are below 2 and \(8000r\le16000m\). For a representative \(\mu_i\), its entire group is within
\[
        4m B^{-100m} H^2 \le10^{-12} h_i^2
\]
of \(\mu_i\), since \(n_i\le2N'B^{2m}\). Construct \(u\) with (I7)–(I10) on these targets. Take
\[
                   v(y)=p+\frac{A(p)u(y)}{c-b}.
\]
It has mean \(p\) and lies between \(.98p\) and \(1.02p\) by (I7). The two normalized masses in (I12) are
\[
 \begin{split}
    \frac{A(v)}{A(p)}&=1+u,\\
    \frac{F(v)}{F(p)}
          &=1+\frac{\chi u}{1-t(v-p)/(1-tp)},\qquad
    \chi=\frac{2A(p)}{(b+c)(1-t^2 p^2)} .
 \end{split}                                                       \tag{I16}
\]
Both obey (I9). Indeed \(|2A(p)-(b+c)|\le\delta\), \(|t|\le\delta/2\) and \(|t(v-p)/(1-tp)|\le2|u|\), giving \(|\chi-1|\le2\delta\) and error after the linear term at most \(10|u|^2\). This calculation matters when \(p\) is very small. A uniform estimate of the change of slope times \(\|u\|_\infty\) alone can be larger than \(s^{4/3}\). Estimate (I8) treats that change at the right scale.

Thus the normalized spectra for these masses avoid (I10). Divide the TM and TE energies by \(A(p)\) and \(F(p)\), respectively, to get the spectra in (I12). By (I6) and the group diameter estimate both avoid the **closed** versions of (I3) after division of the \(\lambda_j\) by \(E_*\). Indeed an energy in either such normalized target interval maps to within \(10^{-12}h_i^2+2\eta<10^{-7}h_i^2\) of the respective representative. Each mass in (I16) has variation small enough to lie in \([1,1+s]\) after constant scaling by (I7),(I9). As in §4, (I1) and the width bound of NOTES.md give points of each limiting spectrum in the middle third between successive prescribed energies in units of \(E_*\). Use §6.3 for the finitely many exclusions and intervening spectral points simultaneously, and undo the spatial scaling. This gives one actual binary medium with all assertions in Theorem I.

## 8. Diagnostics and limits

**Numerical.** [lattice.py](scripts/lattice.py) checks the rounding, distorted cells and dual directions, moment construction with prescribed sign and filling, removal of extra periods, compressed spectral estimates, coated fields and flux tests, target grouping and logarithmic size comparisons ([output](output/lattice.txt)). The experiments use finite matrices and illustrative pitches. The tests for (M4) including the source-circle case are in [multigap.py](scripts/multigap.py) ([output](output/multigap.txt)). The short-lattice comparison uses the checks in [warped.md](warped.md).

**Limits.** The equal-disk transfer incurs a bound \(24p\delta^2\) which need not be small relative to the desired width for arbitrarily small \(p\). The variable-disk argument avoids this issue by treating the two lists separately. It gives no uniform control of the minimum feature size for \(p<\delta\). Neither argument settles the least necessary period scale.

