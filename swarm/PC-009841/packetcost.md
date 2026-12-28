# Polynomial contractions and sampling the auxiliary integrals

**Proved analytically.** We give the implementation theorem needed for (1) in [packetspin.md](packetspin.md). All logarithmic cutoffs and all polynomial accuracies in this file have fixed exponents. We allow arithmetic on the network to a sufficiently large polynomial number of bits. A final paragraph addresses the sensitivity to the auxiliary continuous data.

## 1. Reduced tensors

Use $r,s,B,X$ as in (2) of packetspin.md with $|r-s|\le K_2\log m$. For $i-j=r-s$ with $i+j\le d_0=\lceil K_3\log m\rceil$, set $l=r-i=s-j$. Use the bidegree $(i,j)$ coefficient of
\[
                   \operatorname{tr} X e^{a^\dagger Z} e^{Y a}
\]
in $Q$, in factorial norm as in Section 3 of logdegree.md. Here $a$ in an operator denotes annihilation and $Z,Y$ are formal variables. The coefficient represents $\sqrt{\binom ri\binom sj}$ times the particle reduction $(E^*)^l X$, with the transpose convention dictated by the trace. This follows by applying the annihilators on normalized number vectors, or by testing coherent outer products. Project to the harmonic tensors, denoting the result by $H_{ij}$. Analogously use $I_{ij}$ for the input operator $|\chi_s\rangle\langle\chi_r|$, transported by the rotation when needed. The projected scalar in (2) of packetspin.md is the sum of their Hilbert–Schmidt pairings after rotation, multiplied at this label by
\[
                   \frac{\sqrt{D_r(B)D_s(B)}}{D_l(B+i+j)} .
\]
Indeed $\lambda_{ji}(l)\binom ri\binom sj=D_l(B+i+j)$ with (1)–(2) of rectangular.md. By the leading coefficient formula of (12) in packetspin.md, $\|I_{ij}\|^2$ is the coefficient $c_{ij}$ in the corresponding input two-color expansion. With $d=\max(d_0,1)$, it satisfies
\[
              \|I_{ij}\|^2\le m^{C_1}(m/d)^{(i+j)/2}.            \tag{1}
\]
To see this, evaluate at the real transverse boost with $\tanh(\lambda'/2)=\sqrt{d/m}$. Its spin coefficients have moduli at most $\omega_J$ by trace Cauchy–Schwarz, or the exchange argument of thirdstep.md. The input tail of (7) in packetspin.md gives a polynomial bound by completing the square. All terms in the expansion are nonnegative, and the flat and diagonal factors are at least one.

Thus an approximation to each $H_{ij}$ with
\[
             \mathbb E\|\widehat H_{ij}-H_{ij}\|^2
                                 \le m^{-A_1}(m/d)^{(i+j)/2}      \tag{2}
\]
suffices, with a large enough fixed $A_1$, if the randomness in those tensors is independent of the final isometry. Indeed by Schur orthogonality multiply this error by (1), the squared prefactor above, and the reciprocal harmonic dimension
$(D_i(B)D_j(B)-D_{i-1}(B)D_{j-1}(B))^{-1}$ with negative-index dimensions zero. The dimension is comparable with $B^{i+j}/(i!j!)$ and the prefactor costs at most a fixed constant to power $1+i+j$ by shifting factorials with arguments of order $m$. Since $i!j!\le d^{i+j}$ this costs only a fixed polynomial after the two powers of $(m/d)^{(i+j)/2}$. This is the mean square amplification under Haar rotation. No uniform bound on every individual tensor pairing is needed for (2).

## 2. Product formula with a vacuum projection

Write $\mathcal Y$ for the complex isometry of the three matched columns. To compute the unprojected measurement tensor embed $Z,Y$ in the ambient $m$ coordinates of $Q$, using the conjugate action on dual variables. Extract its bidegree from
\[
 \int e^{-ir\omega-|v'|^2/2}
    \prod_{i'=1}^m B_{i'}(Z_{i'},Y_{i'};\omega,v')\,
                 \frac{d\omega}{2\pi}\frac{d^6 v'}{\pi^3},
\quad
 B_{i'}=\operatorname{tr}
      W_{2,i'}^\dagger W_{1,i'} e^{i\omega N}
                     D_{(\mathcal Y v')_{i'}} e^{a^\dagger Z_{i'}}e^{Y_{i'}a}.
                                                                    \tag{3}
\]
Here $i'$ is a site. This is the vacuum resolution of packet.md, with the selected total on the $r$ side and the other total enforced by bidegree. It is valid to apply the embedding **after** tensor approximation in the ambient variables, since the embedding restricts tensors by contractions of norm one. We describe the estimates first for fixed retained angles and counts of the two packets.

Use the weighted factorial norm of Section 3 of logdegree.md with squared weight $\delta^b$ on total degree $b$, $\delta=\sqrt{d/m}$. We prove (2) in this weighted norm before selecting degrees. Let $\theta_j,\varphi_j$ be the two matched angles with $\theta_j$ close to zero by shifting the phase by $\pi$ if necessary. In each site the unnormalized coherent and translation arguments of the two maps, after removing the phases $\varphi_j$, are within distances $\Delta_{i'}$ of $(C_{i'},M_{i'})$ with
\[
                    \sum_{i'} \Delta_{i'}^2=O(\log m).
\]
This uses the angular and radial windows of packetspin.md. The distinct phases can be arbitrary.

We record uniform coefficient bounds for (3). Write $b_i=(\mathcal Y v')_i$ locally, and suppress the prime on site indices. For powers $p,q$ the coefficient multiplied by $\sqrt{p!q!}$ has squared modulus at most
\[
        \operatorname{tr}\nu_{1i}'\binom Np\
                          \operatorname{tr}\nu_{2i}\binom Nq ,
\]
where $\nu_{2i}=W_{2,i}^\dagger W_{2,i}$ and $\nu_{1i}'$ is $W_{1,i}^\dagger W_{1,i}$ conjugated by the input number phase and displacement. This is Hilbert–Schmidt Cauchy–Schwarz after moving the annihilator to the second vector. For each sufficiently small $\tau>0$ it gives the bound
\[
         C\tau^{-p-q}\exp[C\Delta_i^2+C\tau |b_i|^2]             \tag{4}
\]
on the square, uniformly also for $\tau$ tending to zero. Use the binomial theorem with $(1+\tau)^N$, and the thermal upper bound of (2) of recenter.md, with displacement changed by at most $C\Delta_i+|b_i|$ from a bounded value in its positive term. The displaced thermal number transform is displayed in Section 3 of opposite.md. At vacuum use the coherent formula. In degree zero use the better universal bound one.

The integral can be truncated to $|v'|\le\log^2m$ with negligible error at the requested degrees. Indeed use (4) with $\tau=m^{-1/10}$, multiplying $e^{C\Delta_i^2+C\tau |b_i|^2}$ over the selected sites. The number of monomials and the remaining coefficient cost through degree $d$ are $\exp[O(\log^2m)]$. The bare Gaussian therefore beats the tail. On this ball drop phases outside
\[
         |\omega|,\ |\varphi_1-\varphi_2|_{\rm circle}
                                                  \le m^{-0.44}. \tag{5}
\]
At each of a positive fraction of compact clicked sites as in Section 3 of packet.md, the zeroth coefficient in (3) has a quadratic modulus loss in the two phases with a perturbation costing $O((\log m)^4/m)$ in log. Indeed the two central maps differ by a phase conjugation, so the same number coefficient proof there applies by rotating the common phase out. Perturbations at such sites are of order $O((\log m)^2/\sqrt m)$ in operator Hilbert–Schmidt norm or displacement. A monomial through degree $d$ uses at most $d$ sites with nonconstant terms. Thus the deleted phases give negligible error after (4), since $m^{0.12}\gg(\log m)^4$. This reasoning is for each pair of integrands. If the second inequality of (5) fails the tensor can simply be set to zero.

## 3. Keeping only a bounded number of non-Gaussian site factors

Inside (5) and the displacement ball put
\[
 t_i=\Delta_i+|b_i|+|\omega|+
                 |\varphi_1-\varphi_2|_{\rm circle}(1+|A_i|).
\]
Then $\sum_i t_i^2=O(m^{0.12}+(\log m)^4)$. Let $Q_i$ be the homogeneous quadratic of the centered test at the first phase (both maps aligned, $\Delta_i=0,\omega=0,b_i=0$). It is the quadratic in Section 3 of logdegree.md for the corresponding phase-rotated state. Put
\[
                   D_i=B_i-B_i(0,0)e^{Q_i}.
\]
On $t_i\le c$ for a sufficiently small fixed $c$ the linear and quadratic coefficients of $D_i$ are $O(t_i)$, and the remaining normalized coefficients are bounded by $C^{p+q+1}$. For the latter use (4) at fixed $\tau$. For the former, the local normalized maps near the central arguments are Lipschitz up to an overall phase in Hilbert–Schmidt norm even after multiplying by a fixed monomial on their input side. To check this, use the analytic operator in Section 3 of packet.md with its scalar linear exponential removed. Cauchy estimates there still hold with a fixed power of the input number, by the displaced-state number bound (4) for bounded perturbations. Norm normalization costs a bounded factor on this disk after removing the linear term, by the same Hessian bound for the log squared norm. A phase change of the arguments costs $O((1+|A_i|)|\varphi_1-\varphi_2|_{\rm circle})$. The remaining scalar phase multiplies every coefficient, including $B_i(0,0)$, and does not affect the estimates. Small number phase and displacement changes use the same fixed moments. This proves the asserted bounds.

In the weighted norm, for $|\lambda'|\le m^{0.08}$, orthogonality of degrees to the constant term gives on these small sites
\[
     \|B_i(0,0)e^{Q_i}+\lambda' D_i\|_\delta^2
          \le 1+C\{\delta^2+|\lambda'|^2(\delta t_i^2+\delta^3)\}.
\]
On the other sites use (4) at $\tau=m^{-1/10}$ and $D_i(0,0)=0$ to bound the square by
\[
          e^{C\Delta_i^2+C\tau |b_i|^2}
                       (1+C\delta^2+C|\lambda'|^2\delta/\tau).
\]
There are at most $O(m^{0.12}+(\log m)^4)$ of the latter sites. Since the norms multiply across disjoint variables, the entire product has weighted squared norm bounded by a polynomial $m^{C_2}$, with exponent independent of the eventual number of corrections. Indeed $m\delta^2=d$, $m^{1.16}\delta^3=o(1)$ and $m^{0.16+0.12}\delta/\tau=o(1)$. Also $\sum_i\tau |b_i|^2\le m^{-1/10}\log^4m$. By Cauchy in $\lambda'$ the terms at $\lambda'=1$ using more than a sufficiently large **fixed** number $k_0$ of $D_i$ factors have arbitrarily small inverse polynomial weighted norm. This proves the deterministic approximation in (2) after integration and contraction.

There is no need to enumerate the tensor. The truncated product terms are polynomials in the variables at at most $k_0$ sites times quadratic exponentials, after expanding the differences. First integrate by Monte Carlo in (3), using the indicated ball and the full angle circle with zero value on the deleted region. Uniform proposals on a containing box with the bounded weight and polynomial volume suffice. The second moment in weighted norm of the approximated integrand is bounded by a fixed polynomial by the same estimates, since a Taylor sum through fixed order in $\lambda'$ is bounded by the contour maximum times a constant. Polynomially many independent samples thus give (2) with arbitrary fixed $A_1$. The choices can be made independently of the complementary isometry. Orthogonal projection onto the harmonics can follow this approximation.

## 4. Computing the scalar from these terms

For each sampled product the procedure in Section 5 of logdegree.md applies with the following details.

* There are at most polynomially many choices of exceptional sites and powers through degree $d$ at them. Their local coefficients, and the zero-variable factors on other sites, follow from (3) by a constant-dimensional Gaussian calculation. Explicitly use the coherent kernels of $S_i$ in packet.md, writing the click kernel as the unprojected kernel minus the vacuum kernel. Compose the kernels with the number phase, Weyl shift and the two source exponentials by inserting the normalized Gaussian coherent resolution at each product. Equivalently first write the kernel of $S_{2,i}^\dagger S_{1,i}$, which is the difference of the exponential and vacuum terms with the two arguments drawn from their respective packets. The operator following it sends a coherent ket to a translated rotated one times an explicit exponential linear in that ket and the sources. Thus the final trace is one ordinary complex Gaussian integral with quadratic coefficient of modulus at most $a<1$ against the Gaussian weight. Its generating function is an exponential quadratic in the two formal sources times a scalar, or the difference of two such terms. This gives polynomial-time coefficient extraction and the required normalized scalar factors, without Fock truncation.
* Use degree markers for $i,j$ on the two sides. The harmonic projection formula now has successive coefficient divisor $-(l'+1)(B+i+j-l'-2)$ at contraction index $l'$, by the same commutator as in logdegree.md. Internal contractions and the factorial pairing can again be done by a single formal Gaussian. On the input side use different bra and ket pair variables for the two counts $r,s$ and the appropriate normalized pair matrices in the rotated complement. Embedding the formal variables of $Q$ in the ambient space is just a linear substitution in the measurement exponential and its exceptional monomials. The number of scalar markers, including one for each exceptional linear source, stays bounded. A determinant of polynomial dimension and truncated polynomials of polynomial order compute each scalar. This is exactly the argument after (10) of logdegree.md with possibly different bra and ket degrees.
* The embedding and the pairing need no continuous choice of basis in $Q$. Pair matrices may be padded into the full space. Use the projection onto $Q$ on the spatial contraction lines, which represents the sum over any orthonormal basis of that space. The projected input matrix is the physical pair matrix with the two matched active terms removed and the common squeeze factor separated. All denominators for the finite Gram operations on the matched data are bounded away from zero on the stated records.

Finally integrate (5) of packet.md in its angles for the two copies by independent uniform angle samples, setting the deleted integrands to zero. Combine the known scalar factors as in Section 1 of packetspin.md. For each fixed choice of retained angles, (1)–(2) here and (4)–(6) there give a polynomial second moment of the computed scalar, in units of $W_*$ including all packet factors, over the completion and inner coins. The omitted harmonic error and inner approximation are arbitrarily small inverse powers in the same units in mean square. Conditional Monte Carlo variance followed by averaging over the completion gives arbitrary inverse powers with polynomially many independent outer samples as well. The number of counts and pairs is polynomial. This proves the computation claim for (1) of packetspin.md.

## 5. Accuracy of real arithmetic

The polynomials above can be computed to additive error $2^{-m^C}$ with polynomially many bits for every fixed $C$. The formal series and derivatives have bounds $2^{\operatorname{poly}(m)}$ by the argument in Section 5 of logdegree.md. Exponents in the site kernels and normalizations are bounded by polynomials, and the nontrivial site denominators in the log factors are bounded below at bounded-away-from-zero $a,1-a$. All continuous inputs on the designated ranges have the same type of first derivative bounds for the expanded finite computations. For the inner integral use uniform box draws with a cutoff at the box itself instead of the ball if convenient, enlarging the ball in the estimates by a fixed factor. Unitary phases, elementary functions and logarithms with polynomial bit accuracy use Taylor series after range reduction, or the elementary logarithm series after bringing the input into $[1,2]$ by powers of two. Coupling all uniform samples to fine dyadic grids gives exponentially accurate results outside the discontinuity tests. Every angle truncation has threshold independent of the angular variables tested, so the probability of a mesh-scale ambiguity at any of the polynomially many tests is negligible at arbitrarily large prescribed exponential precision. For count-window cutoffs involving fitted data one may take independent thresholds uniformly on fixed-factor intervals around the chosen window widths. All proofs hold over these ranges by choosing the lower endpoints large enough and using the upper endpoints in polynomial prefactors. This also gives negligible ambiguity. Any discrete number-only tests can alternatively use deterministic rational thresholds of the allowed orders. Scalar outputs may be clipped to $[0,1]$ when estimating physical probabilities. These provisions allow the computations to use exponentially precise estimates of the root from field.md with a sufficiently large fixed exponent.

