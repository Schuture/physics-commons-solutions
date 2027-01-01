# Arbitrary phases and errors in placing the solitons

**Status: proof.** Random phases are convenient for a short proof of the launch theorem. The limiting measurements on growing cells are in fact insensitive even to malicious choices of all the phases. What is needed here is random sampling of the spectrum and the requested positions. The result is uniform in the choice of phases *after* seeing those samples. It does not imply that the waveform or its peak statistics are insensitive to phases.

## 1. Statement

Draw \((U_i,z_i)\) as in [proof.md](proof.md) and set \(Y_i=h_0(U_i,z_i)\). Omit the annulus altogether. Take arbitrary simple poles \(z'_i\) and nonzero norming parameters \(b'_i\) satisfying
\[
       |z'_i-z_i|\le\epsilon_N/N,\qquad
       \left|\log|b'_i|-2\eta_i L Y_i\right|\le D_N,\qquad
       \epsilon_N\downarrow0 .
                                                                         \tag{R1}
\]
The phase of every \(b'_i\) is unrestricted. Both errors can be chosen using the full data. There is no requirement to perturb the poles, and keeping them fixed gives exact isospectral coupling with this same freedom.

For a deterministic core window, attachment budget \(H\), and compact probes as in [taper.md](taper.md), suppose \(D_N+H=o(\ell)\). Compare to a reference draw with the same \((U_i,z_i)\), the original poles and normings of the main proof, and no attachments. Simultaneously for **all** choices in (R1) and all allowed attachments, the difference between the two measurements is
\[
                     O_{\Pr}(1+D_N+H)                                  \tag{R2}
\]
in each of the following senses.

* Integrated absolute difference of the two scalar log moduli in spectral area or on each prescribed circle.
* Difference of measured spectral sums with fixed smooth compact weights, two-circle weights, or hard bins isolating spectral components with boundaries in the gaps in a compact subset of the open half-plane.
* Difference of the two integrated intensities.

The statement holds jointly at any fixed finite set of bounded Euler positions and times, allowing each window its own growing length satisfying the assumptions. With \(D_N=H=0\), every phase choice therefore gives the same weak local spectral limit, intensity and leading fluctuations. The same holds for bounded errors in **physical** positions and for the second fluctuation on macroscopic windows. To retain just the leading law it suffices to have physical errors little-oh of the window length. These are errors in preparing the discrete data of an exact reflectionless field. Perturbations of the *waveform* are a different issue, treated in [propagation.md](propagation.md).

## 2. Using the original signs

At each of the two core ends find the maximizing signs using the unperturbed data with nominal \(\log|b_i|=2\eta_i L Y_i\). These signs and marks require no optical phases. In (L6) in [local-law.md](local-law.md) set \(|\zeta|=1\), so the finite mark intensity bound (L9) holds without the phase coordinate. The estimates (P3)–(P5) of [readout.md](readout.md) and [mesoscopic.md](mesoscopic.md) hold for the resulting first-channel potential increments \(G_{\rm inc}\). Indeed (P3),(P4) use (L9), and the proof of (P5) uses only the sign estimates, with the bounded radial shift in (L6) set to zero. In the large-length range it suffices to use (15) of the main proof with the same substitution. No phase estimate enters these steps.

For all perturbed data retain these same signs, using (L7) to define **new** margins \(d'_i\) and phases. Formulae (L3),(L8) are finite identities for all sign choices. The \(d'_i\) may be negative. With probability tending to one,
\[
                      \max_i |d'_i-d_i|\le D_N+1 .                     \tag{R3}
\]
To verify this, the change in the raw log ratios at a cut is bounded by \(D_N+C\epsilon_N\) by (2), since physical positions and times are \(O(N)\). The probability of any mutual distance below \(6\epsilon_N/N\) is \(O(\epsilon_N^2)\) by bounded planar density. There are almost surely no collisions when \(\epsilon_N=0\). On the separated event the change of the interaction sum is bounded by
\[
       C\epsilon_N\left(1+\max_i \frac1N
                            \sum_{j\ne i}|z_i-z_j|^{-1}\right).
\]
The maximum of the averages is tight. Truncate the summands at \(N^{4/5}\). Conditional on the row point their means are bounded and their second moments are \(O(\log N)\). Bernstein and a union bound give bounded averages with probability tending to one. The probability that any row has two terms above cutoff is \(O(N^3 N^{-16/5})\), and the largest single term is \(O_{\Pr}(N)\) by the pair bound. This proves (R3).

Write \(G'_{\rm inc}\) for the increment using the same signs but moved poles. Uniformly over the moves, on fixed probe areas and circles,
\[
                       \|G'_{\rm inc}-G_{\rm inc}\|_2=O_{\Pr}(1).        \tag{R4}
\]
For detail, set \(\delta=\epsilon_N/N>0\), omitting the trivial zero case. For a probe \(z\) the reflected logs change by \(O(N\delta)\) in total. Direct logs from indices at distance \(>2\delta\) are bounded in total change by \(C\sum_i\delta/(|z-z_i|\vee \delta)\). The second moment of this majorant is \(O(N^2\delta^2+N\delta^2(1+|\log\delta|))\) uniformly at a fixed probe, by independence. Integrate in the probe. The disks of radius \(2\delta\) about \(z_i\) are disjoint on the separated event. On each disk the squared difference of the two logs has integral \(O(\delta^2)\) in area and \(O(\delta)\) in length along a fixed circle, uniformly over the moves. Rescale the disk by \(\delta\), cancel \(\log\delta\), and use the logarithmic integral estimate of the taper proof. Sum over at most \(N\) disks. This proves (R4), with an \(O_{\Pr}(\ell^{-2})\) additional exceptional measure in the propagation gap (P5), by reducing its gap constant by half.

## 3. Uniform bounds for projections

We detail the changes needed in the projected amplitude lemma (A2) of [taper.md](taper.md), because the pointwise bound (P1) for random phases cannot be used for adaptive ones. All probability statements below are simultaneous choices on events for the *original* inputs. Write \(D_0=1+D_N\). Use \(E'\) for the normalized matrix with moved marks and unchanged signs.

Take an initial threshold \(t_*=C_0 D_0\), with a large constant \(C_0\) giving arbitrarily high fixed probability. Use a sequence \(R_j=\lambda^j R_0\) with \(R_0=C_*(D_0+H)\), and additional thresholds \(t=bR_j\), with \(b\) sufficiently large. Use old \(d_i\le t\) for the active set in each truncation, and the primed marks in all matrix calculations. With arbitrarily high probability, at every threshold \(t\),

* there are at most \(C t\) active labels,
* the forcing and operator norms in (L3) for the inactive tail are at most \(C e^{-ct}\), and \(\sum_{d_i>t}e^{-d_i/8}\le C e^{-ct}\).

Indeed the count follows as in the taper proof. For the others, \(d'_i\ge d_i/2\) in the tail by (R3) for \(C_0,C_*\) large, and all the denominators \(|\alpha'_i-\bar\alpha'_j|\) there are at least half the old ones by separation and the height bound. Use the absolute sums in (L13) with half the old margins and (L9), then exponential Markov thresholds as after (A3). Here the probability bounds follow by ordinary Markov on expectations decaying exponentially, and sum over the geometric sequence. These estimates did not involve the phases.

For the normalized tail matrix, denote the norm difference from identity by \(J_t(z)\). Uniformly for the choices of perturbations and phases,
\[
        \int J_t(z)^{1/2}\,d\omega(z)\le C e^{-ct},\qquad
        \omega=\text{area or prescribed arc length}.                    \tag{R5}
\]
Use (L8), bounding the tail solutions by the sequence norms just obtained and each \(|\sqrt{c'_i}|\le C e^{-d_i/4}\), then subadditivity of the square root and the uniform integral of \(|z-\alpha|^{-1/2}\) over the probes. The inverse tail matrix has the same assertion by the two-dimensional adjugate formula. These integral bounds allow exceptional sets to move with the primed marks. In particular the primed tail and its inverse differ from \(I\) by at most \(e^{-c't}\) off sets of measure \(Ce^{-c't}\) for some \(c'>0\).

At \(t=t_*\), factor \(E'\) as the active quotient times its tail as in §2 of the taper proof. The inner factorization gives, for each fixed \(p\ge1\),
\[
        \|\log^+\|E'\|\|_{L^p(d\omega)}
           \le C_p t_*, \qquad \|(E')_1\|\le C t_* .                     \tag{R6}
\]
The first estimate follows by summing \(L^p\) norms of individual Green functions and using \(\log^p(1+J)\le C_p J^{1/2}\). For the second, \((E')_1\) denotes its first Laurent coefficient at infinity. The \(O(t_*)\) elementary and scalar factors and (L8) for the small tail give the bound. For the quotient \(W'_R\) using threshold \(t=bR\), both \(\log^+\|W'_R\|\) and its inverse counterpart have the first bound of (R6), since \(W'_R=E'(E'_{\rm tail})^{-1}\) and (R5) holds. In particular the integral required for the submean step after (A3) is now bounded by \(C t_*\) in place of \(R^{1/2}\). It still gives the desired log upper bound \(R/\lambda\) on the smaller disks, by taking \(C_*\) sufficiently large compared to \(C_0\lambda/r_0^2\).


For accuracy of the approximants in (A3), one further tail estimate is useful. Off a set of measure \(C e^{-cR}\) we can bound \(\|E'\|\le e^R\) simultaneously for every scale \(R=R_j\), with the sets again allowed to depend on the choice of data. In the bound by the quotient at \(t_*\) and the tail, \(\log(1+J_{t_*})>R/2\) has such small measure by (R5). For the Green sum over \(d_i\le t_*\), each probe outside the disks \(|z-z_i|\le2\delta\) admits the upper bound \(G(z,z'_i)\le G(z,z_i)+C\). At most one term is inside the disks. Bound its possible excess by \(R/4\) outside disks of radius \(C e^{-R/4}\) about the **moved** active points. These last disks have exponentially small combined measure since \(t_*=O(R)\). For the sum of \(G(z,z_i)+C\) use (L9). Its exponential moment at parameter 1 is at most \(e^{C t_*}\). Exponential Markov at threshold \(R/4\), Fubini and Markov in the measures give exponentially small discarded measure with exponentially small failure if \(C_*\) is large relative to \(C_0\). This also applies unchanged for zero displacement. For the **local** sum in (A3), the same argument uses the \(bR\) active threshold, radius \(21r_0\) on the old locations and thresholds \(R/(2\lambda)\) for the old sum with the added constant per local label and the possible one excess. The exponential moment bound is \(e^{C bR r_0}\), so decreasing \(r_0\) after fixing \(b,\lambda\) gives the result.

Combining \(\|E'\|\le e^R\) with (R5) at \(t=bR\) gives the projected error in (A3), taking \(b\) sufficiently large for the exponential rates. These rates are chosen by the exponential decay in the margins, before fixing \(r_0\) or the horizontal size of the rectangle. Only constants in the integral estimates depend on that size. Union bounds over all \(R_j\) work as in the taper proof. Thus the entire local small-value and covering argument there applies to the primed projections, giving (A2) with right side \(O_{\Pr}(D_0+H)\). The argument permits choice-dependent exceptional sets of uniformly controlled measure.

Finally repeat §3 of the taper proof using (R4), (R6) and the projected bounds. The additional exceptional measure \(O_{\Pr}(\ell^{-2})\) costs \(O_{\Pr}(1)\) after the \(L^2\) disk estimate. We obtain \(\|\log|a_e'|+G_{\rm inc}\|_1=O_{\Pr}(D_0+H)\). For intensity, (11) at each end and (R6) give the signed sum of \(4\Im z'_i\) with error \(O_{\Pr}(D_0)\), and moving the poles in that sum costs at most \(4\epsilon_N\). The reference waveform is itself an allowed choice with the budget enlarged by \(\log 2\). Subtracting proves (R2). The passage to the stated tests is the same as after (A1).

### Consequence for reproducibility

For the leading law with unperturbed poles, one may fix every \(\arg b_i\) to zero and every \(\log|b_i|\) to the nearest integer to \(2\eta_i L Y_i\). This version still uses randomly sampled conditional positions. Its long-window predictions are the same as for the fully randomized protocol, including the two fluctuation scales. The bound is in probability for those measurements, without the very high probability rate of the short independent proof (5)–(7). Stationarity, edge statistics and pointwise moment predictions in [local-law.md](local-law.md) and [edges.md](edges.md) retain their own hypotheses.

