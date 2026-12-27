# A two-material consequence and a spectral transfer estimate

**Proved.** The common-gap exponent remains \(4/3\) even for two materials occupying equal areas, with the high dielectric in **identical disjoint disks**. Their radius and minimum boundary separation are bounded below in midgap wavelengths independently of contrast. We use the disk moment idea of the supplied seed2/wg3-lower2d/disks.md, with the proof given here. The spectral step below is a general comparison for the two polarizations together. The status label applies through §4.

## 1. What Fourier data suffice?

For a positive periodic mass \(\rho\), use \(\Sigma(\rho)\) for either normalized spectrum of NOTES.md §2, or their union. Let \(0<\delta\le1/10\). Suppose that \(|\rho_i-1|\le\delta,\ i=0,1\), and both have the same lattice of periods. If
\[
          (\rho_0)_q=(\rho_1)_q\qquad (|q|\le4),
\]
then
\[
          \lambda\in\Sigma(\rho_i)\cap[3/4,5/4]
       \quad\Longrightarrow\quad
        \operatorname{dist}(\lambda,\Sigma(\rho_{1-i}))
                                                \le 8\delta^2 .  \tag{D1}
\]
This estimate uses the same polarization on both sides. In the TE case we use the vector pencil of NOTES.md, so a discontinuity of \(\rho_i\) presents no derivative problem.

Indeed in each fiber split \(A-\lambda\rho_i\) into low momenta \(|p|\le2\) and their complement. The high diagonal of \(A-\lambda\) has modulus at least \(3/4\), including the perpendicular direction for TE. The high block after perturbation thus has inverse norm at most 2, and off-diagonal blocks have norm at most \(5\delta/4\). The Schur complements on the low coordinates differ in norm by at most \(4(5\delta/4)^2\le7\delta^2\) because their direct low blocks agree. At an indicated spectral point the corresponding Schur complement in some fiber is singular by §2 of NOTES.md and the high inverse. Take its unit null vector, use it on the other side, and solve the other high equation exactly. The full vector has norm at least one and residual at most \(7\delta^2\). The mass conjugation costs at most \(1/(1-\delta)\), and a possible extra zero from the TE reversal is too far away to count. This proves (D1).

## 2. Realizing low coefficients

On a periodic square of side \(P\ge1\), let \(m=\lceil10^4 P\rceil\), \(a=P/m\), and \(r=a/\sqrt{2\pi}\). Thus \(1/10001\le a\le10^{-4}\). Given any real density \(f\) of mean one with \(|f-1|\le.02\), we construct \(m^2\) disk centers \(z_j\) so that
\[
 \sum_j a^2\,\frac{1}{\pi r^2}\int_{|t|\le r} p(z_j+t)\,dt
                    =\int_{\rm cell} p(x) f(x)\,dx                 \tag{D2}
\]
for all real trigonometric polynomials \(p\) of frequencies of length at most 4. The disks have distance at least \(.09a\) between boundaries, including across the square edges.

Use the finite-dimensional space of these test polynomials modulo constants with norm \(\int|\nabla p|\). We need the bound
\[
              1.02\int\sup_{|t|\le2a}\|p''(x+t)\|\,dx
                                    \le 13\int|\nabla p| .         \tag{D3}
\]
In fact \(\|\partial_i g\|_1\le B\|g\|_1\) for a trigonometric polynomial with frequencies of length at most \(B=4\). To see this, take the odd period-\(4B\) triangle wave equal to \(u\) on \([-B,B]\) and reflected about \(B\) to the right. Its sine coefficients at \((2n+1)\pi/(2B)\) are \(8B(-1)^n/(\pi^2(2n+1)^2)\) for \(n\ge0\) by integration, with even modes zero. The absolutely convergent series agrees with the function by Fourier completeness, and the sum of the absolute coefficients is \(B\) by evaluation at \(B\). Multiplication by \(i\) times each sine in the frequency variable implements half the difference of two translates in the spatial coordinate. This proves the derivative bound. For (D3) sum the absolute Hessian entries and expand the translates in Taylor series, which converge everywhere for a finite Fourier sum. The integrated bound grows by at most \(\exp(4Ba)\) using the derivative bound at each order and \(|t_i|\le2a\). The initial sum of Hessian \(L^1\) norms is at most \(2B\sum_i\|\partial_i p\|_1\le2\sqrt2 B\int|\nabla p|\). This proves (D3).

Partition the square into \(m\) horizontal rows by rounding the mass below each height \(ja\) to the nearest multiple of \(a^2\), moving the boundary to realize this mass exactly. The displacement is at most \(a^2/(2\cdot.98P)<.0005a\) by positivity. Heights are in \([.999a,1.001a]\). Divide each row by vertical cuts into rectangles \(R_j\) of mass \(a^2\), hence widths in \([.97a,1.04a]\) by the height and density bounds. All cuts exist by continuity of cumulative mass. The center of mass \(c_j\) in each rectangle is at distance \(>.47a\) from each side. Indeed the displacement from the midpoint in one coordinate divided by the corresponding width is at most \(.02/(4\cdot .98)\), by integrating the absolute deviation against the bound on \(f-1\). When \(|z_j-c_j|\le.02a\) the disks stay inside their rectangles at distance \(>.05a\) from the sides since \(r<.4a\).

Write \(D_j=\sup_{R_j}\|p''\|\). The diameter of each rectangle is less than \(1.5a\), so (D3) integrated against \(f\) on the rectangles gives \(\sum_j a^2 D_j\le13\int|\nabla p|\). The residual of (D2) is a functional on the quotient since constants have exact mass. At \(z=c\) its dual norm is at most \(5a^2\). Taylor expansion cancels linear terms. The mean squared distance from \(c_j\) in \(R_j\) is at most \((1.04^2+1.001^2)a^2/4<.55a^2\) by comparison to the midpoint, and the disk uses at most \(.16a^2\). Thus the error factor is at most \((13/2)(.55+.16)\).

Throughout the allowed neighborhoods, the derivative in the center displacements \(v_j\) is the functional
\[
       p\longmapsto
           \sum_j a^2 v_j\cdot
                 \frac1{\pi r^2}\int_{|t|\le r}\nabla p(z_j+t)\,dt .
\]
The image of \(\max_j |v_j|\le1\) contains the dual ball of radius \(1/2\). Indeed the maximum of this expression at \(p\) is the sum of \(a^2\) times the norms of the disk-averaged gradients, at least
\(\int f|\nabla p|-2a\sum_j a^2D_j\ge(.98-26a)\int|\nabla p|\).
We used the line segments inside the rectangles to compare gradients. If a functional of norm at most \(1/2\) were outside the compact convex image, the direction from a nearest point in any Euclidean norm would strictly separate it from the image. The separating functional on the dual is evaluation at some test \(p\), contradicting the bound.

For residual norm \(E\), choose a displacement of maximum norm at most \(2E\) canceling the residual to first order. The new residual norm is at most \((13/2)(2E)^2=26E^2\) by Taylor expansion. Starting at \(5a^2\) or less, the ratio is below .001. Total movement including the next step is bounded by \(10a^2/(1-.001)<.02a\), verifying inductively that every step stays in the allowed region. The centers converge and (D2) follows by continuity.

## 3. Applying the transfer

Suppose \(\rho_0=1+w\) on this square with \(\|w\|_\infty\le .002\delta\). Let \(\mu\) be the mean of \(w\), \(\epsilon=\delta/(2+\delta)\). Use (D2) with
\[
        f=1+\frac{w-\mu}{(1+\mu)\epsilon} .
\]
The deviation from one is below .02 since \((1+\mu)\epsilon\ge .39\delta\). With \(D\) the union of the disks, set
\[
          V=2{\bf1}_D-1,\qquad \rho_1=(1+\mu)(1+\epsilon V).
\]
Each disk has area \(a^2/2\), so exactly half of the square is occupied. By (D2), \(\rho_1\) and \(\rho_0\) agree in Fourier coefficients through radius 4. Also \(|\rho_1-1|\le\delta\). This realizes (D1) with a single set of disks for the two polarizations. The actual dielectric is
\(\varepsilon=(1+\delta/2)(1+\epsilon V)\), taking exactly \(1,1+\delta\). Its spectrum is that of \(\rho_1\) multiplied by
\(\lambda_0=(1+\mu)/(1+\delta/2)\), by constant scaling in both equations.

For the common lower bound take \(0<\delta\le\exp(-3\cdot10^8)\) and use the normalized construction of NOTES.md §3 at contrast \(\delta/100\) as \(\rho_0=1-h^2 Q\). The required amplitude bound holds and the square has \(P=2\pi/\gamma\). Here \(N\le2(10^{10}/\delta)^{2/3}\), so \(8\delta^2\le10^{-8}h^2\) in this range. The construction avoids \((1-5\cdot10^{-7}h^2,1+5\cdot10^{-7}h^2)\) in both spectra. Thus \(\rho_1\) avoids at least \((1-10^{-7}h^2,1+10^{-7}h^2)\) by (D1), giving relative width
\[
               w\ge2\cdot10^{-7}h^2
                        \ge\exp(-3\cdot10^8)\delta^{4/3}.
\]
The matching upper bound is (5) of NOTES.md. In wavelengths the period side is \(\sqrt{\lambda_{\rm mid}}/\gamma\), and the radius and boundary separation are \(r\sqrt{\lambda_{\rm mid}}/(2\pi)\) and at least \(.09a\sqrt{\lambda_{\rm mid}}/(2\pi)\). Here
\(\lambda_0/(1+\delta/2)\le\lambda_{\rm mid}\le\lambda_0/(1-\delta/2)\)
by the general width estimate and containment of \(\lambda_0\). Thus the two geometric lower bounds are independent of \(\delta\). We make the exact two-endpoint claim only on the stated small-contrast range.

## 4. Optional extension of the spectral comparison to any lattice

Suppose \(\rho_0\) in §3 has arbitrary periods generated by vectors \(v_1,v_2\). The comparison with square-periodic disks still works on \([.9,1.1]\) with distance loss \(50\delta^2\) in place of \(8\delta^2\), for both directions of (D1). The comparison is in normalized mass units. Choose
\[
              P\ge \max(1,2(|v_1|+|v_2|)\delta^{-2}).
\]
For each coordinate axis round the lattice coordinates of \(P e_j\) to integers and use the resulting two lattice vectors divided by \(P\) as columns of \(C\). Then \(\|C-I\|\le\delta^2\). The mass \(\rho_0(Cx)\) is \(P\)-periodic in both axes, so §3 applies to it.

To check the deformation, use its lattice \(C^{-1}\Lambda\) before passing to the square supercell. Each original momentum \(p\) becomes \(C^T p\) and the multiplication entries are unchanged. For TM the free multiplier changes in modulus by at most \(3\delta^2 |p|^2\), and the reverse bound with \(|C^T p|^2\) is at most \(5\delta^2 |C^T p|^2\) since \(\|C^{-1}-I\|\le2\delta^2\). A unit eigenvector at \(\lambda\in[3/4,5/4]\) satisfies \(\|A u\|\le(5/4)(1+\delta)\), so its residual transfers within \(7\delta^2\). For TE the deformed free matrix is \(C^T A C\). On a new eigenvector \(u\), test \(C u\) in the original pencil. Its residual is
\[
                  \lambda\rho_0\big(C^{-T}-C\big)u ,
\]
because the mass is scalar. This has norm at most \(5\delta^2\|u\|\), and \(\|C u\|\ge .99\|u\|\). In reverse use \(C^{-1}\) in place of \(C\) with the same estimates. These vector tests lie in the indicated maximal domains by the eigenvector identities. Positive spectral points do have fiber eigenvectors, for example by the low-block elimination of §1. The spectral distance comparisons by mass conjugation are therefore within \(10\delta^2\) for this step. Passing to a supercell does not change the spectrum by the whole-space identification of NOTES.md §2. The intermediate points stay in \([3/4,5/4]\) when starting in \([.9,1.1]\), so (D1) finishes the claim with room.

## 5. Numerical tests

**Numerical.** [disks.py](scripts/disks.py) tests the geometry, angular derivative estimate, moment matching and residual steps, the two Schur comparisons, the change of lattice and the contrast scaling ([output](output/disks.txt)). The disk samples use coarser pitches and a finite frequency set. The geometry and moment diagnostics adapt the script from the supplied scalar disk construction. Special functions used there are solely for numerical integration checks.

