# What precision does a long cell require?

**Status: proof.** This supplement strengthens the worst-case readout result of [short-windows.md](short-windows.md). There is a finite power of the **cell length alone** sufficient for accuracy. In particular the required number of digits in this bound grows at most logarithmically with cell length, even for measurements in the middle of a much longer train. The exponent is not optimized or estimated for an instrument. The practical tests in this submission use much bigger errors and specific error models.

Use the setting of the [main proof](proof.md). Let \(\ell\to\infty\) be a cell length, bounded above by a constant times \(N\), and keep macroscopic endpoints and propagation times bounded. Fix a compact spectral probe region strictly above the real axis and any finite list of fixed circles in such a region.

**Theorem.** For any \(k>0\) there exists a finite \(D>0\) such that, with probability tending to one, perturbing the complex field on the cell by *any* error of \(L^1\) norm at most \(\ell^{-D}\) changes \(\log|a|\) by at most \(\ell^{-k}\) in \(L^1\) of the probe area and in \(L^1\) of normalized angle on each specified circle. The assertion applies to integrable perturbed fields. It implies the corresponding stability of smooth compact spectral sums with factor \(\|\Delta\psi\|_\infty/(2\pi)\) and of the two-circle tests with factor \(1/\log(r_2/r_1)\). Also imposing the same bound in field \(L^2\) gives the intensity assertion with a sufficiently large exponent. The perturbation is applied **at measurement**. There is no forward propagation stability claim here.

For cells in the range of [the main proof](proof.md) or [short-windows.md](short-windows.md) the needed leading spectral gap follows from those arguments or the estimates below. For all other growing lengths it is proved independently of the perturbation conclusion in [mesoscopic.md](mesoscopic.md). The estimates in §§1–3 below are used there. They require only finite identities and probabilities.

## 1. Exponential tails for the projection losses

At any given cut and propagation time take the exact global maximizing signs in [the local-law proof](local-law.md), §2. Write
\[
 g_a(z)=\sum_{i\text{ in channel }a}G(z,z_i),\quad
 g=g_1,\qquad E=D_{\rm dress}\operatorname{diag}(1/B_+,1/B_-).
\]
Here \(D_{\rm dress}\) is the finite matrix (8) of the main proof. We use (L6)–(L9), (L13) and the **finite** quotient factorization in §6 of the local-law proof. No infinite-field limit is used. For any fixed probe \(z\) in the specified compact, uniformly in its choice, for \(R\ge1\) except with probability \(C e^{-cR}\),
\[
 \|E(z)\|\le e^{C R},\qquad |E_{aa}(z)|\ge e^{-C R},\quad a=1,2.    \tag{P1}
\]
The lower bound is a scalar projection estimate. All probability constants below can change from line to line.

Here are details. Call labels with \(d_i\le R\) active, using (L7) at this cut. At a fixed probe \(z\),
\[
 \sum_{i\,\mathrm{active}}G(z,z_i)\le C R
\]
with the stated probability, by the exponential Markov bound. Indeed expand the product of \(1+1_{d_i\le R}(e^{\theta G(z,z_i)}-1)\) and apply (L9) termwise with divisor \(k!\), giving expectation at most \(e^{C_\theta R}\) for \(0<\theta<2\). The same estimate holds simultaneously at all \(z_j\) of active labels, omitting the self term. Distinguish one active index in (L9) and sum over it, at cost \(CR\) in front of the exponential bound.

In (L3) and (L8) keep just the inactive marks with unchanged residues. With the stated probability the resulting \(E_{\rm tail}\) is within \(1/2\) of the identity at \(z\) and at all active \(z_j\). Indeed the forcing norm and operator norm in (L3) are exponentially small by (L13) and Markov. For evaluation in (L8) the additional sums
\[
 \sum_{i:\ d_i>R} e^{-d_i/4}
       \left(1/|w-\alpha_i|+1/|w-\bar\alpha_i|\right)
\]
are also exponentially small with the same probability at \(w=z\) and all active \(w=z_j\), by (L9) with one or two labels. These estimates continue to hold if every tail \(d_i\) is replaced by any number at least \(d_i/2\), and phases are arbitrary, by taking absolute bounds from the start with \(d_i/2\) in (L13). Multiplying by the quotient of §6 of the local proof costs at most \(\exp(\sum_{\rm active}G(z,z_i))\), since the elementary upper-half-plane factors are contractive and the scalar Blaschke product is divided out. This proves the norm bound. If no label is active we already have the two lower bounds.

For deletion of one active label \(j\), use the full original raw data on the remaining labels and retain their signs. They need not maximize the reduced problem. The new signed distances are \(d_i+s_i s_j G_{ij}\). Except with probability \(C e^{-cR}\), all these are at least \(d_i/2\) on the inactive set, simultaneously in active \(j\). Indeed the expected number of offending pairs is bounded by \(C R\int_R^\infty e^{-u}\,du\) by (L9) and planar area of the Green singularity. The preceding estimates therefore give the bound \(e^{C R}\) for the corresponding normalized deleted matrix at \(z,z_j\), dropping the deleted term from the Blaschke factors. Its inverse has the identical norm since its determinant is 1.

Fix a proposed active index, its spectral point and a proposed sign. With the other raw data fixed, the remaining signs are forced by reduced maximization, as in (L9). Write \(D_-\) for the raw dressing matrix without this index. Put
\[
 H_j=\sum_{i\ne j}s_iG_{ij},\qquad
 A=D_-(z_j)\operatorname{diag}(e^{H_j},1),\qquad
 \chi=e^{-(\lambda_j-H_j)-i\theta_j}.
\]
The two diagonal moduli multiplying the normalized deleted matrix in \(A\) are equal since \(H_j=g_1^-(z_j)-g_2^-(z_j)\), with minus denoting omission. Thus the condition number is bounded by \(e^{C R}\). Also \(p'=D_-(z)e_a\) has norm at least \(e^{-g_a^-(z)-C R}\). These are now inequalities involving only the remaining raw variables and the proposed spectral point and sign. We can restrict to them when bounding the bad event, even though their high probability above was proved for the actual active labels.

In (10),(20) of the proof use \(y=A(1,\chi)^t\). The numerator of the measured component times \(\|y\|^2\), that is \((D_{\rm dress})_{aa}\|y\|^2\), is the same quadratic polynomial there with \(p'\) in place of \(p\). One of its real or imaginary coefficients has magnitude at least \(c s_{\min}(A)^2\|p'\|\). On the disk \(|\chi|\le e^R\) the area where its modulus is below this coefficient bound times \(e^{-K R}\) is at most \(C e^{2R-KR/4}\), by scaling to the unit disk and using the elementary polynomial estimate after (20). Scaling up the variable cannot reduce the maximal coefficient. For an active label, \(|\chi|\ge e^{-R}\), so the change of variables from \(d\lambda_j\,d\theta_j\) to planar area costs at most \(e^{2R}\). The raw density including the spectral location is at most \(C/N\) by (L6). Integrating over the bounded spectrum and summing over \(N\) choices and both signs gives an exponentially small failure probability for large fixed \(K\). Outside that event, \(\|y\|^2\le(1+e^{2R})\|A\|^2\) yields
\[
 |(D_{\rm dress})_{aa}|\ge \exp[-g_a^-(z)-C R]\ge\exp[-g_a(z)-C R].
\]
This proves (P1). The argument uses the full distribution of log ratios and phase at the cut. In particular it does not condition on the values of the random maximizing signs and then treat the original data as independent.

The finite quotient argument also gives, uniformly over cuts,
\[
 \int_{-\infty}^{x}|q_N|^2=4\sum_{i:s_i=+1}\eta_i+O_{\Pr}(1).          \tag{P2}
\]
Indeed the first Laurent coefficient of \(E\) is tight by §6 of the local-law proof, and (11) gives the identity with the additional term \(2i(E_1)_{11}\).

## 2. Changes between two cuts

Consider any two points in space-time with differences bounded by \(C\ell\), \(\ell\ge 2\). Let \(J\) be the set of labels whose maximizing signs change. With probability \(1-O(\ell^{-P})\) for any fixed \(P\), as \(\ell\to\infty\),
\[
 |J|\le C'\ell,\qquad \sum_{i\in J}d_i\le C'\ell^2                    \tag{P3}
\]
where distances refer to the first cut. To see this, the log ratios change by at most \(C_0\ell\), so the initial loss on reversing the changed set is at most \(C_0\ell |J|\). For size \(k\), the circle bound of §3 of the local proof implies
\[
 \sum_{i\in J}d_i\le C_0\ell k+\sum_{i\in J}\log(C_1/r_i)
\]
with nearest-neighbor radii in that set. Apply the exponential bound with parameter \(1/\ell\) to this event and integrate by (L9) and (L14)'s **finite-set predecessor** in §3, the red-blue integral bound. The probability of any such set of size \(k\) is at most
\[
                   \frac{(C\ell)^k k^{2k/\ell}}{k!}.
\]
Here \(\ell\) can be taken large and the constants in the red-blue estimate are uniform for exponents at most \(1/4\). To require also \(\sum d_i>C'\ell^2\), retain half the exponential decay in the \(d\) integral, increasing \(C\) and gaining \(e^{-C'\ell/2}\). For \(k>C_2\ell\) with large \(C_2\), Stirling's lower bound makes the displayed bound at most \(2^{-k}\) since \(k^{1-2/\ell}\) is increasing. Up to that cutoff its sum is at most \(e^{C_3\ell}\) by the exponential series. This proves (P3). All labels with \(d_i\le C'\ell^2\) are mutually separated and separated from a deterministic probe by at least \(\ell^{-b}\), except with probability \(O(\ell^{-P})\), for sufficiently large \(b\), by (L9) and the area bound. These statements permit any fixed polynomial number of tests by increasing \(P\).

For two positions \(c\le d\) at the same time with \(d-c\le\ell\), put
\(\delta_i=1_{s_i^d=+1}-1_{s_i^c=+1}\), with superscripts indicating the positions. If \(\delta_i=1\), the signed log-ratio margin in parentheses in (L7) increases, so
\[
 \sum_{j\ne i} \delta_j G_{ij}\le\eta_i(d-c).
\]
For \(\delta_i=-1\) it decreases, giving the opposite inequality. Replace only the changed labels by circles of radius \(\ell^{-2b-10}\), using separation above. The new potential at a charge center differs from the sum excluding self by \(O(\log\ell)\), and varies over its small circle by at most \(O(1)\), since all other singularities are at distance at least \(\ell^{-b}\). Subtract the harmonic barrier \(\eta(d-c)\) for the upper bound. Off positive charges this difference is subharmonic, with nonpositive boundary upper limits on the real axis and at infinity. On positive circles it is at most \(C\log\ell\). For the lower bound use the negative of the potential and the negative charges, without the barrier. The probe is outside the tiny circles, so this proves
\[
 -C\log\ell\le g_d(z)-g_c(z)\le \eta(d-c)+C\log\ell,                  \tag{P4}
\]
where the subscript now denotes position and \(g\) counts the first channel. This bound, with the indicated probability, holds simultaneously for all pairs in a fixed mesh of \(O(\ell)\) positions.

## 3. From signs to a measured log

Let \(x,x'\) be the two ends of the measured cell, \(G_{\rm inc}=g_{x'}-g_x\). For the rest of this proof use the gap condition
\[
 \eta\ell-G_{\rm inc}(z)\ge c_*\ell                                      \tag{P5}
\]
on the fixed compact, apart from a set of area and specified angular measures at most \(\ell^{-P}\), with probability tending to one, for each desired \(P\). Include an auxiliary disk of positive area inside the half-plane. In [mesoscopic.md](mesoscopic.md) this is established using sign estimates alone. If \(\ell\gg\sqrt N\log^2 N\) it also follows directly by (15) of the main proof, since at most \(C\sqrt N\log N\) signs differ from the reference and the fixed-probe concentration and separation bounds apply, then Fubini and Markov as in §6 there.

By (P1),(P4) with \(R=C_P\log\ell\), and the same Fubini argument to discard an exceptional set as small as any fixed inverse power, (12) yields
\[
               \log|a|=-G_{\rm inc}+O(\log\ell)                         \tag{P6}
\]
off that set. Indeed the exponents of the two terms have upper bounds \(-G_{\rm inc}\) and \(-2\eta\ell+G_{\rm inc}\), up to the logarithmic errors, with a matching lower bound for the first. This conclusion is prior to any perturbation estimate. It holds in integrated absolute error \(O_{\Pr}(\log\ell)\) as well. For the scalar log use the disk and Harnack argument of §6 of the main proof, and its arc variant in [fluctuations.md](fluctuations.md). For \(G_{\rm inc}\) use (P3) and the uniform \(L^2\) bound for each logarithm, giving \(O(\ell)\) in \(L^2\). In particular a measured spectral sum against a fixed smooth or circle test equals the corresponding signed sum over changed labels up to \(O_{\Pr}(\log\ell)\).

## 4. Worst-case errors

At every mesh point in the cell with gaps at most one, apply (P1) with the same logarithmic choice of \(R\). Use (P4) on all pairs, enlarging the fixed constants as needed. As above these tests hold off a common probe-exception set of measure at most \(\ell^{-P}\) with probability tending to one. The normalized transfer \(T(c,d)\), the fundamental matrix times \(e^{iz(d-c)}\), is a contraction between arbitrary points. On mesh points its representation is
\[
 D_d\operatorname{diag}(1,e^{2iz(d-c)})D_c^{-1},
\]
where \(D\) denotes dressing. The first row of the inverse has norm equal to the norm of the second column divided by the determinant modulus, and conversely. Thus the two rank-one terms have log norms at most \(-(g_d-g_c)\) and \(-2\eta(d-c)+(g_d-g_c)\), up to \(C\log\ell\). By (P4),
\[
                     \|T(c,d)\|\le \ell^C e^{-(g_d-g_c)}.
\]
Insert a complex field error of \(L^1\) norm \(\epsilon\) by the ordered Duhamel series. Each term with \(j\) insertions has \(j+1\) free subintervals. On each take its largest mesh subinterval, using contraction on leftover pieces. Uncovered gaps have total length at most \(2(j+1)\) and at most \(j+2\) components between mesh points. By (P4) the retained increments sum to at least \(G_{\rm inc}-C(j+1)\log\ell\). The inserted matrices have norms equal to the absolute field errors. Their ordered integral costs \(\epsilon^j/j!\). Divide by the lower bound from (P6) to get total relative error at most
\[
                  \ell^{C'}\big(\exp(\epsilon\ell^{C'})-1\big).
\]
Choose \(D\) sufficiently large, then off the exceptional set both the relative and the absolute log error are smaller than \(\ell^{-k-1}\) times any fixed constant for large \(\ell\). The entire-function upper bound (13) remains valid for every integrable focusing field. The good point in the auxiliary disk works for all the perturbations. Hence the same \(O(\ell)\) bound in \(L^2\) of area and angle works uniformly, and the omitted log contribution is \(O(\ell^{1-P/2})\). Choose \(P>2k+4\) at the outset. This proves the theorem. For intensity the unperturbed cell integral is \(O_{\Pr}(\ell)\) by (P2),(P3), so Cauchy–Schwarz suffices.
