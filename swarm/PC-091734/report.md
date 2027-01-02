**Verdict — proved.** The proposed law holds up to powers of log, uniformly in the persistent register dimension. A swept search realizes a logarithmic speedup. For example at $D=\lfloor\sqrt M\rfloor$ the optimal time is $\Theta(M^{3/4}/\log(2+M))$ in units of $1/B$. The least dimension for literal square-root time is linear in $M$. With longitudinal Markovian dephasing we also get the exact rate threshold for that time, and a second memory law. At fixed positive scaled dephasing, $BT_*=\widetilde\Theta(\max\{M^{2/3},M/\log(2D)\})$ for every $D$.

# How much quantum memory does a broadband magnetometer need?

## The result

**Proved** in [the proofs](proofs.pdf), Theorems 1 and 4. Page 3 gives a guide to the results. Write $\tau_\epsilon$ for the infimum of $BT$ with both errors at most $\epsilon$, and set
\[
 \ell=\log(2+M/D),\qquad A=\max\{\sqrt M,M/(\sqrt D\,\ell)\},
 \qquad S=\max\{A,M/D\}.
\]
There are universal positive constants such that for every $M\ge1$ and integer $D\ge1$,
\[
                 cA\le \tau_{1/3}\le CS .
\]
All controls and measurements are parameter-independent given the record. Elapsed time includes all branches and waits. At a signal interaction the bound is on the entire accessible quantum dimension $2D$. The lower bound permits joint controls, adaptive instruments, arbitrary classical memory and persistent quantum state across measurements, including pointwise output-probability limits of such strategies with the same deadline. The upper bound has a perfect null and works for all promised amplitudes, frequencies and phases on a running clock. The explicit constants in the bounds are loose. The results concern asymptotic resources with ideal fast controls.

|Consequence|Status|
|---|---|
|Uniform benchmark up to logarithms and threshold dimension exponent one|Proved|
|$O(\sqrt M)$ iff $D=\Omega(M)$, including subpolynomial deficits|Proved|
|$\widetilde O(\sqrt M)$ iff $D\ge cM/\log^k(2+M)$ for some fixed $k$|Proved|
|$\Theta(S)$ whenever $\sqrt D\ge\ell$, and for every $D$ with full resets between coherent blocks|Proved|
|Uniform lower bound $cM/\sqrt D$ without the log|Refuted by the swept protocol, for instance at $D=\lfloor\sqrt M\rfloor$|
|$\Theta(S)$ also with persistent small registers throughout $\sqrt D<\ell$|Conjecture|

The strongest goal was to close the constant-factor law in all dimensions and extend it to confidence and dephasing. Intermediate goals were the proposed polylogarithmic law and S1–S3. All four intermediate goals are proved. The table and the bounds below give the extent of the stronger results.

## Where the improvement comes from

**Proved, Sections 2–3.** For a fixed signal phase and unit scaled amplitude, the integral over any frequency set of length $F$ of the squared probability difference of any final event is at most
\[
 C\tau\min\{1+\tau,\sqrt D\log(2+F/D)\}.
\]
The finite-tree proof controls the squared displacement of isometric outputs. Every classical record has its own live space. Only for the analysis, restart on a null component if the deviation relative to its norm exceeds $1/\sqrt{2D}$ or a sum of squared operator norms exceeds a constant. An adjoint estimate on descending subtrees sums the errors in quadrature. A scalar maximal Fourier theorem handles partial intervals at these parameter-dependent cuts. Null weights inside the proof are fixed before integrating over frequency. One sum over dyadic depths survives. Limiting the time slabs to order $1+F/(2D)$ gets the argument of the log right even when $D/M$ vanishes very slowly. Section 3.5 gives the measurable record and limit argument. No frequency discretization is imposed on the sensor.

**Proved, Section 4.** The upper bound uses a common input level and three levels per reference. Opposite rotating phases and one stationary auxiliary level give an exact zero eigenvalue of each three-level subsystem in the slow frame. Its normalized eigenvector couples with one sign to the common input on both sides of resonance. Sweep each reference across its own interval. The integral of the coupling is proportional to the integral of $1/\sqrt{g^2+x^2}$, which gives the log. Two explicit correction vectors bound the dynamical error. Disjoint swept intervals control the sum of their variations. Fast terms are bounded before rotating the slow Hamiltonian, and the tested ray is fixed by the frame change. All extra levels and the spin fit in $2D$. No inverse signal or replay is used.

**Proved, Section 5.** A second estimate, for a coherent block with arbitrary controls, is
\[
 \int_{\mathbb R}\mathbb E_\phi\|v_{\rm signal}-v_{\rm null}\|^2\,d\omega
 \le 2\pi(2D)b^2 T .
\]
Lift the unknown phase to its Fourier modes. Two exterior powers fill all negative modes and then add one vector at zero. A half-plane contraction inequality bounds the disturbance of each filled state by the coupling across the boundary, independently of the truncation. Their difference recovers the actual input's motion.

* **S1 proved with $c=0$**, even without periodicity. A single spin gives $4\pi B^2T$ at $b=B$.
* **S2 proved with $c=1$**, also with a fractional cell, and this power is sharp uniformly in $D$. Theorem 7 gives actual commuting-cell examples. A chirp within each cell selects a subband. Alternating a reflection between cells and sweeping in frequency modulo $2\pi$ gives constant infidelity on a positive fraction of the band at $D\asymp\log^2 M$ and $BT\asymp M/\log^2 M$.
* **Stronger S2 construction proved, Appendix B, Theorem 11.** For every fixed $0<\delta<1$ and $D\le M^{1-\delta}$, the $O(S h)$ detector can use integer cells with exactly the stipulated commuting structure, with constants depending on $\delta$. Here $h=\log(1/\epsilon)$. A finite set of offsets covers every frequency, including the edges. A real rotation in five dimensions separates the uniform input from one oscillating spectator. Eliminating finitely many harmonics leaves a three-dimensional skew matrix with an exact zero eigenvalue when the weak input coupling is omitted. This protects the sweep over polynomially many cells. No uniform constant in $\delta$ is asserted.
* **S3 proved conditionally and unconditionally.** Stop likelihood ratios at four, sum conditional Hellinger losses with null weights and account for the possible loss of common mass after stopping. There is only one prior on the original pair of parameters. This implication also follows from Allen et al., supplemental Theorem S4. Using the exterior-power bound gives the additional $\Omega(M/D)$ for arbitrary fully reset coherent blocks.

## Confidence and a specified noise model

**Proved, Theorem 8, arbitrary instruments.** For $h=\log(1/\epsilon)$ and $0<\epsilon\le1/3$,
\[
 c\max\{A,h,Mh/(D\ell^2)\}\ \le\ \tau_\epsilon\ \le\ CSh .
\]
Analytic continuation in amplitude controls logarithmic losses on individual outcomes weighted by their null probabilities. For bounded $D$ this pins down the full confidence dependence up to bandwidth logarithms even for very small $\epsilon$. Matching confidence bounds for growing registers remain open.

**Proved, Theorem 16, complete resets.** For adaptive trees of coherent blocks the lower bound improves to $c\max\{S,h,Mh/(D\ell)\}$. To bound a block's complex growth, expand a product using both exact prefixes and exact suffixes. A scalar extrapolation inequality with a quadratic remainder then bounds the relative entropy even on arbitrarily short blocks. The chain rule adds costs at the actual starting times weighted by the null probabilities.

**Proved, Theorem 17, no intermediate measurements.** A deterministic, pure, coherent single spin with only a terminal measurement has optimal time between $cMh$ and $CMh(1+\log(2+h)/M^2)$. In particular this is $\Theta(Mh)$ whenever $\log(2+h)=O(M^2)$. The lower bound uses a pair of compressed determinants. The upper bound is a single chirp with a smoothly switched envelope. A spectral projection in the phase Fourier space follows the desired eigenstate with an error estimate in supremum norm, keeping the fast oscillation exactly. For even smaller errors the general single-spin upper bound with resets is still $O(Mh)$.

**Proved, Theorems 10 and 12–15.** A dephasing rate requires a choice of channel. I assumed parallel Markovian dephasing of the spin with physical generator $(\Gamma/2)(Z\rho Z-\rho)$, a noiseless register and no environment access. Let $r=\Gamma/(2B)$ and let $\tau_{\epsilon,r}$ use this channel. For $u=\min\{M/D,1/(r\sqrt D)\}$ (use $M/D$ at zero) let $S_r=\max\{\sqrt M,M/D,Mr,M/(\sqrt D\log(2+u))\}$. Then
\[
\begin{aligned}
 \tau_{\epsilon,r}&\ge c\max\{\tau_\epsilon,\sqrt{Mr},r(\log(2+Mr)+h), M^{2/3}r^{1/3}\},\\
 \tau_{\epsilon,r}&\le C\begin{cases}
 S_r h & r\le1,\\
 (M+r)(\log(2+r)+h)&r\ge1.
 \end{cases}
\end{aligned}
\]
Optimizing the swept batch width preserves the sharp upper bound up to constants for $rS\le1$. The high-rate answer for $r\ge M$ matches up to constants. Weak noise $r\le1/\sqrt{\min(M,D)}$ preserves the benchmark up to logarithms at constant error. **Refuted** as a law independent of noise, already for $D=M$, $r=M^\alpha$ with fixed $0<\alpha<1$. These statements do not address other noise axes, correlated noise or access to a noise trajectory.

**Proved, a second memory law (Theorem 15).** With $k=\log(2D)$ the additional lower bound is
\[
 M\le C \tau_{\epsilon,r}\big(\log^2(2+r)+k/r^2\big),\qquad r>0 .
\]
Hence for each fixed $r>0$ and every $D$, at constant error
\[
 \tau_{1/3,r}=\widetilde\Theta_r\big(\max\{M^{2/3},M/k\}\big).
\]
The subscript allows constants depending on this fixed rate. The count of noiseless **qubits** needed for $\widetilde O(M^{2/3})$ is $M^{1/3}$ up to logarithms, compared with order $\log M$ qubits for the best noiseless time. At $D=M^c$ for fixed $c>0$ and fixed positive $r$, the time exponent returns to one.

**Proved, noisy threshold.** At constant error, literal $O(\sqrt M)$ time now holds if and only if **both** $D=\Omega(M)$ and $r=O(M^{-1/2})$. In particular even a factor diverging arbitrarily slowly above the rate threshold precludes literal square-root time.

**Proved, large-register noisy law.** Put $l=\log(2+M)$ and $T_0=M^{2/3}r^{1/3}$. In $M^{-1/2}\le r\le M$, if $\log D\ge C(l^4+rT_0 l^2)$, then
\[
 \tau_{\epsilon,r}\le C T_0 l(l+h).
\]
**Proved, smaller memory using resets of auxiliary levels.** Put $L_0=(Mr^2)^{1/3}$. For any $1\le S'\le\max(1,\sqrt{r L_0})$ the sharper register guarantee of Theorem 14 is
\[
 \log D\ge C l^3\big(1+r L_0/(S')^2\big)
 \quad\Longrightarrow\quad
 \tau_{\epsilon,r}\le C (S')^2 T_0 l^7(l+h).
\]
The first construction uses fewer logarithmic factors in time. This second one sets $S'=1$ to attain the same exponent using $O(M^{1/3}\log^3(2+M))$ qubits at fixed positive scaled dephasing. A polylogarithmic number of qubits suffices across $M^{-1/2}\le r\le M^{-1/5}$.

**Proved, polynomial dimension in a weak-noise regime (Theorem 18).** When $r=M^{-\beta}$ for fixed $1/5<\beta\le1/2$, the least number of noiseless qubits for $\widetilde O(T_0)$ time is $\Theta_\beta(\log M)$. More generally, for fixed $0<\delta<1/2$ and $r L_0\le M^{-\delta}$ in the intermediate range, $D\ge (2+M)^{C_\delta}$ suffices for time $C_\delta T_0 l^7 h$. Appendix I encodes the receiver on exterior powers through a fixed degree. In the frame that removes the degree-preserving rotations, a jump can add just one auxiliary excitation. On tracing out the auxiliary modes, the remaining rotation has zero first-order cost after averaging the unknown sign. No jump record is visible to the protocol. The degree cutoff and hence the constant in the qubit count can grow as $\beta$ decreases towards $1/5$.

**Proved, memory threshold across rates (Corollary 20).** For any fixed $0<\gamma<1$ and $M^{-1/2}\le r\le M^{1-\gamma}$, the least number of noiseless qubits that attains $\widetilde O(T_0)$ time at constant error is, up to bandwidth logarithms,
\[
 \max\{\log(2+M),\,M^{1/3}r^{5/3}\}.
\]
The least qubit exponent at $r=M^{\alpha+o(1)}$ is $\max\{0,(1+5\alpha)/3\}$. In particular a positive power of $M$ is needed above the rate exponent $-1/5$ in this range. At $r=M^{-1/5}$ the qubit count lies between order $\log M$ and order $\log^2 M/\log\log M$.

Thus the constant-error time exponent is fixed throughout this range with sufficiently many qubits. In particular, at fixed positive scaled dephasing, the optimum with unrestricted registers is $\widetilde\Theta(M^{2/3})$. Here is the resulting unrestricted phase diagram.

|Rate|Time at constant error|Status|
|---|---|---|
|$0\le r\le M^{-1/2}$|$\Theta(\sqrt M)$|Proved, already with $D=\Omega(M)$|
|$M^{-1/2}\le r\le M$|$\widetilde\Theta(M^{2/3}r^{1/3})$|Proved, sufficiency with the above $\log D$|
|$r\ge M$|$\Theta(r\log(2+Mr))$|Proved, even with $D=1$|

For the upper bound, the memory holds weakly coupled four-level systems with a different reference for each. A bounded transfer function implemented through the spin permits an analysis by product rotations, with the very same random jump acting on all labels. The number of occupied labels remains small enough to truncate the product space. The test checks for a label recurring across fresh trials. The physical implementation operates directly inside the truncated space. The last paragraph of Appendix C gives a subband tradeoff. Appendix E goes further by using detuned pulses. Two levels per label retain coherence across pulses while the other two are emptied. At zero field, a single random jump from the input cannot populate the retained target. This second-order suppression at the pulse boundaries is what makes the smaller memory possible.

For the lower bound, evolve the yes-effect $A$ backwards under the signal and use the resolvent $(3I-A)^{-1}$. The chain rule for a double commutator supplies a positive quadratic term under the null. This term pays for the frequency-dependent feedback on the first variation inside intervals of length of order $\sqrt{r\tau}$. A dyadic estimate on shorter intervals handles large $r$. The proof gives $M\le C(\tau^{3/2}/\sqrt r+\tau\log^2(2+r))$ with no dimension constraint. A separate Gaussian score estimate on the shortest intervals, combined with a Gaussian mixture test bound, proves the log-free lower bound $\tau\ge c M^{2/3}r^{1/3}$ for every $r>0$. Appendix F then separates the score already in the classical record from the derivative of the conditional quantum state. An auxiliary Gaussian observation of the undisplaced noise, ignored by the protocol, makes the latter cost at most $C\log(2D)/r$ per cut on integrating over frequency and the observation variance. The identity comes from differentiating the conditional von Neumann entropy under Gaussian smoothing. A second convexity estimate charges changes of the conditional decision value, permitting arbitrary feedback.

**Proved, varying rates.** Throughout $M^{-1/2}\le r\le M$ the constant-error answer up to powers of $\log(2+M)$ is
\[
 \max\{T_0,\,\min(M,Mr^2/k)\}
\]
whenever $k\ge C l^2/\log(2+l)$ or $r\ge1$. The lower bound follows from Theorems 13 and 15. For $k\ge C_0 l^3$, use $S'^2=\max(1,C' r L_0 l^3/k)$ in Theorem 14 when $r^2\le k$, with a single-spin fallback for higher rates. For smaller registers, **Corollary 19** gives the following adjustable guarantee for $r\le1$ and integers $4\le K\le l$,
\[
 D\ge (2+M)^{C K}\qquad\Longrightarrow\qquad
 \tau_{\epsilon,r}\le C h l^{14}\max\{T_0,Mr^2 M^{1/K}\}.
\]
Taking $K$ of order $l/\log(2+l)$ yields the claimed logarithmic accuracy. Taking $K$ tending to infinity proves agreement within $M^{o(1)}$ whenever $k/l\to\infty$. For $r\ge1$ with $k<C_0 l^3$, the single-spin upper bound suffices up to logarithms. For smaller $k$ and a rate tending to zero, the individual bounds above still apply. A gap can remain there, as can one in the full confidence dependence.

## Independent referee audit

The supplied proof is **verified** to its claimed precision. I examined the Markdown and typeset versions and rederived the arguments before using them. The independent reconstruction in Appendix A and Section 5.3 includes the original log losses. My stronger proof is separate.

|Supplied step|Status and reason|
|---|---|
|Fine histories, padding, record and time model|Correct. The direct sum is mathematical. A coherent apparatus still counts. I also give an explicit finite-net argument for measurable instruments.|
|(2)–(5), Duhamel, Parseval, dyadic leaves|Correct. Propagation on both sides is null for the first variation. Integrate absolute times, including the phase. The leaf remainder has a second-order bound.|
|(6), split identity|Correct, including the order of the noncommuting maps.|
|(7)–(9), backward estimate and dimension|Correct. Descendants of distinct records are orthogonal. The Hilbert–Schmidt charge uses $2D$ in one fiber only. No inversion of zero null mass is needed.|
|(10)–(12), descent, energy, test|Correct. One log comes from summing changes of the backward vector, a second from the final pairing. The new suffix estimate removes one.|
|Part II, bins, modulation and removal of the fast term|Correct. Small detuning events are excluded only in the chosen successful color. Other batches retain a perfect null.|
|Gaussian leakage and (13)|Correct. Integrate the common Gaussian mean first in the odd Dyson terms. Keep the exact diagonal phase. Its algebraic error in (13) is used to estimate size and sign only.|
|Inverse by conjugation, reflection search, repetition and batching|Correct, including a one-label batch, worst-case phase and clock, and the sum of all elapsed times. The supplied construction costs at most a cubic log overhead.|
|Part III, resets|Correct. Threshold exits include all signal-only outcomes, and rephasing at a prescribed node preserves the single joint prior.|
|Scripts|Numerical checks reproduced independently. In the original Gaussian ODE the leakage at detuning 20 is below solver accuracy. The branch comment about time zero refers to a projection after the first interval. Neither affects an inequality.|

## Prior work and novelty assessment

**Bibliographic assessment, limited to the searches described below.** The supplied private certificate already has the adaptive law up to logarithms. I found no external source in this search proving that dimension-dependent converse. The sharper log power, linear threshold for literal square-root time, paired sweeps and coherent exterior-power bound are distinctions from the checked sources. I make no priority claim. These are research proofs for independent scrutiny. The Lean verification covers only the finite lemmas listed below.

* Closest external result — A. M. Polloreno and G. Smith, [Simple broadband signal detection at the fundamental limit](https://arxiv.org/pdf/2601.19816), v3, 30 November 2026. Appendix A, (A8), gives a dimension-independent integrated finite-signal bound of order $b^2T(1+bT)$. Appendix H, (H1)–(H4), treats running tones in a window of width $xB$ with $O(\sqrt{x\log x})$ scaled time, order $x/\log x$ labels and a bus, perfect null and constant success. For the amplitude window here, batching with $x$ of order $\min(M,D\log(2+D))$, adjusting constant dimensions by direct scans, gives $O(\sqrt{M\log(2+M)}+M/\sqrt D)$. The new converse charges persistent dimension. The swept search removes the overhead at linear dimension and can beat that batching time by a log.
* R. R. Allen, F. Machado, I. L. Chuang, H.-Y. Huang and S. Choi, [Quantum Computing Enhanced Sensing](https://arxiv.org/pdf/2501.07625), v1, Theorems 1, 2, 4, supplemental (48), (49), (106)–(109) and Theorem S4 (158). Continuous search, an unrestricted bound, lifetime bounds with resets, noise batching and the conditional S3 principle are precedents. Lifetime between resets and dimension during persistent operation are different resources.
* B. Chen, A. Coladangelo, J. Li and H. Zhang, [Sensing frequencies at the discrete Grover-Heisenberg limit using a single qubit](https://arxiv.org/pdf/2611.15057), v2, Theorems 1.1 and 8.1. Their discrete list upper bound for one spin and separated-list lower bound are compatible with our result. They flag the continuous problem on p. 4. Y.-J. Liu et al., [Optimal Quantum Sensing Algorithms for Discrete-Frequency Spectroscopy](https://arxiv.org/pdf/2611.21560), v3, p. 8 and supplemental Theorems 4 and 5, also treat given modes. The distinction matters since a coherent search's frequency resolution can be much finer than $B$.
* I. Kannan, A. Venkatesh and J. Cotler, [Algorithmic Quantum Sensing](https://arxiv.org/pdf/2611.25572), Definition 1, Theorem 9 and Observation 2. The noise-robust results concern specified spectral modes. Their spin transduction in (IV.8)–(IV.9) is a close precedent for the random rotations used in Appendix C. Our receiver uses reference pairs for a continuous frequency and truncates the joint excitation count. A reference marked in preparation gives no theorem available to check. A. M. Polloreno et al., [Phys. Rev. Applied 19, 014029](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=934530), Sections II–VII, analyze integrated local amplitude information. A derivative at a parameter need not bound finite-signal infidelity linearly in interrogation time.
* Other leads screened included [Tao and Shen](https://arxiv.org/pdf/2612.21355) on copies and many observables with persistent memory, [Ding and Kwek](https://arxiv.org/pdf/2612.44295) on Floquet mode pairs, [Bond et al.](https://arxiv.org/pdf/2612.25434) on displacement sensing, [Pandey et al.](https://arxiv.org/pdf/2612.28325) on noisy classification, [Bao et al.](https://arxiv.org/pdf/2611.14629) and [Bogorad and Harnik](https://arxiv.org/pdf/2611.14641) on dark matter, and the experiments of [Xu et al.](https://arxiv.org/pdf/2609.07613) and [Ouellet et al.](https://arxiv.org/pdf/2609.35016). These are leads on related models and applications.
* The heat-flow argument is related to G. De Palma and S. Huber, [The conditional entropy power inequality for quantum additive noise channels](https://arxiv.org/pdf/1803.00470), v2, Theorem 1, on the integral conditional de Bruijn identity with classical noise and quantum memory. Appendix F differentiates the conditional entropy of a finite quantum output given a noisy classical observation, then uses the estimate for a conditional state derivative at each adaptive cut. I also checked broader noise and search queries, including [fault-ignorant quantum search](https://doi.org/10.1088/1367-2630/16/7/073033) and [Quantum Search with Noisy Oracle](https://arxiv.org/abs/2309.14944). Discrete oracle failures and continuous spin dephasing are different noise models.
* For the single-spin chirp, R. Robin, N. Augier, U. Boscain and M. Sigalotti, [Ensemble qubit controllability with a single control via adiabatic and rotating wave approximations](https://arxiv.org/pdf/2003.05831), v2, Theorem 3 and Corollary 4, analyze chirps for a qubit ensemble and give an algebraic error estimate in duration. In Appendix H an unknown real tone multiplies a controlled spin axis. The fast term is kept in a second phase coordinate, with a uniform gap and endpoint switching chosen for the requested confidence.
* The real-variable input to the one-log converse is the scalar maximal Fourier inequality. [Oberlin, Seeger, Tao, Thiele and Wright](https://arxiv.org/pdf/0910.1555), Theorem 1.2 at $p=2$, variation exponent 3, implies it by taking a single increment. See also [Lacey](https://arxiv.org/abs/math/0307008). Related nonlinear Fourier work such as [Muscalu, Tao and Thiele](https://arxiv.org/abs/math/0108156) motivated checking the analytic method. A related static-detuning precedent is [Magland, Discrete Inverse Scattering Theory for NMR Pulse Design](https://arxiv.org/pdf/0903.4363), Theorem 1.7.1, which relates pulse energy to a logarithmic integral of the scattering reflection coefficient and a bound-state term. The finite exterior-power argument here handles the two frequency signs of a running tone and arbitrary coherent controls.

### Search scope and limitations

Public keyword searches included broadband AC sensing, Grover-Heisenberg sensing, quantum memory tradeoffs, one-qubit frequency detection, dephasing and quantum search, finite-signal sum rules, fermionic transduction, matrix scattering, adiabatic chirps and maximal Fourier inequalities. I used web and scholarly search, arXiv PDFs with local text extraction, journal searches including APS and Nature, catalogue queries, and GitHub code search. The following are observations from this run, not a completeness certificate.

* Independent HTML parsing of [November](https://arxiv.org/list/quant-ph/2026-11?show=2000) and [December 2026](https://arxiv.org/list/quant-ph/2026-12?show=2000) arXiv quant-ph listings, including the second page of each, gave 2,227 and 2,776 distinct records, 239 original keyword matches and seven extra. The monthly fingerprints agree with the supplied script. These are title screens, supplemented by direct checks of relevant versions and cross-category searches.
* [Hexagon quant-ph](https://hexagonmath.org/search?per_page=100&subject=quant-ph) yielded 100 records. I screened [Mingus, 2612.12543v1](https://hexagonmath.org/2612.12543v1) on independent process calls. Direct keyword queries and the next-page fetch returned HTTP 403. Direct Google Scholar, Semantic Scholar and OpenAlex API or page requests were rate-limited (429). Crossref returned unrelated titles. The broader scholarly and web searches remained available.

## Weakest step and next question

The most delicate part of the main argument is Lemma 3 and its application to history-dependent stop sets. The estimate must hold for the actual set of paths crossing a midpoint, including a block that began inside a left half and ends differently on each descendant. The proof first fixes that set and bounds the adjoints on the resulting finite tree. It then returns to the original null measure before integrating over frequency. The Lean induction checks the finite energy accounting given the local inequalities. The passage from the physical operations to those inequalities and the limit argument are analytic.

The most demanding additional checks are Appendices E, F and I. In E, the sparse-space bound must hold inside each pulse as well as after the reset. This is why the proof conditions on all jump magnitudes and uses reverse-time sign concentration for the local trajectory beginning at the initial ray. In F, the entropy derivative applies to a Gaussian observation built from undisplaced increments. Conditioning on the actually shifted increments would introduce extra classical information and invalidate the classical score budget. In I the sign cancellation after a jump requires tracing over auxiliary modes ordered before the retained modes. The product can be compared with full exterior rotations because the degree stays strictly below the cutoff on all the retained jump counts.

The most important open refinement is the $M/D$ lower bound for persistent adaptive instruments at very small $D$, or a protocol beating it. Filling the negative phase modes works for a unitary block. Applying an exterior power separately to each Kraus map does not preserve the null outcome probabilities. This prevents a direct iteration across partially measured blocks. A second direction is the simultaneous tradeoff at vanishing dephasing and smaller qubit counts. The conditional entropy estimate and the exterior-algebra receiver cover large regions, but constants in the polynomial dimension bound can matter when $k$ is proportional to $\log M$.

## Reproduction and status

Use the [complete source](proofs.tex) and [PDF](proofs.pdf). From the run root build with

    (cd submission && tectonic proofs.tex)
    python3 check.py submission

The checker tests format only. The [numerical README](code/README.md) gives the rerun, independent programs, observed outputs and bibliographic screen commands. **Numerical** evidence is diagnostic only. The [Lean README](lean/README.md) describes three **computer-assisted** checks of finite algebra and induction lemmas, built with warnings treated as errors. No part of the mathematical proof requires a numerical inequality from the scripts. [NOTES.md](NOTES.md) records the investigation.
