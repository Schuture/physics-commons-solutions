# Detector errors against passive networks with auxiliary photons

**Theorem 19. Proved.** An isolated dark count can mimic a missing photon even after interference with a large auxiliary state and adaptive counting. We show that the heralded dark floor of [DETECTION](DETECTION.md) survives this much larger receiver class. For pairs we obtain a joint law of loss, false counts, number of extra photons and motion. In particular, the $q+2$ rank upper bound from linear optics is **attainable** at leading log order with $q$ additional single photons, without entangled inputs or adaptive gates. The cost of our elementary projection method can be exponential in $q$. This is kept in the estimates.

## 1. Detectors, resources and law

One tagged gate contains either one source photon as in A4 model H, or one tagged pair as in C1 or C3. Gates are independent. Use total signal survival $\eta\in(0,1]$ per photon and survival $\zeta\in[\eta,1]$ per separately supplied auxiliary photon. Loss is independent, uniform and unreported. For example $\zeta$ can be detector efficiency and $\eta/\zeta$ transmission of the signal ahead of the network. Other optics are ideal. The motions, survival probabilities and dark means are known. There is no advance notice of the random errors.

Allow a passive linear-optical network within the gate, with destructive photon-number-resolving measurement of orthogonal sets of modes, arbitrary vacuum ports, recalculation of the optics from the observed counts, and separate auxiliary inputs in unoccupied rails. Each live count register, possibly summing several modes, adds its own independent Poisson dark count of mean $0\le d_0\le1$. Ignored modes can be discarded. Allow any finite number of stages and registers, and classical adaptation within and across gates. No quantum system is shared between gates. Count **all** supplied auxiliary photons on every branch. We allow up to $q$ of them per gate, with arbitrary initial state on the auxiliary inputs within this photon-number cap, and fresh states chosen by past outcomes. Auxiliary sources are independent of the signal and of the unobserved counts and losses. The upper bounds will use only fixed single-photon inputs.

This model places uniform loss at the inputs. It also covers uniform detector inefficiency $\zeta$ at every output followed by independent electronic dark counts, with the stated extra signal loss. Indeed commuting identical beam-splitter losses on all outputs of a passive transformation to its inputs just mixes the vacuum environment by another passive transformation. Equivalently both orders send the vector of input annihilation operators to $\sqrt{\zeta}\,U a+\sqrt{1-\zeta}\,b$ with $b$ a vector of vacuum modes in the same state. For the adaptive version work backwards from the final detections. On every continuation the remaining rails first undergo the same loss. It can be moved before the preceding destructive measurement and its classical feedback, which act on the removed rails and classical records. Together with loss on the removed modes this gives uniform loss before that step. Include loss on discarded rails, which has no effect on the retained distribution. This induction does not assert commutation for nonuniform losses or for data-dependent efficiencies.

Write
$$
      D=\frac{(1-\eta)d_0}{\eta},\qquad
                    L=m\log(1/a),\qquad a=\Delta/m .
$$
Count incident source photons, including failures, as before. The bounds can also count all auxiliary photons in addition at the stated precision. Assume $q\le C_0m$ for a fixed $C_0$, with an extension below.

* **Single photon.** The H law (D1) holds unchanged. This includes the A8 extensions and the optical terms in A4, with the same worst-case quantifiers. The dark lower bound also applies after any fixed optical channel on the one-photon signal. It uses only the trace-norm contrast bound. The upper bound allows the arbitrary one-body optics of A4, or the corresponding previously specified sorter.
* **Pair.** In C1 put $F_1=w_1^{2l}$ and $G_j=w_1^{2(l-s_j)}w_2^{2s_j}$ for $s_j=\min(j+1,l)$, $l=\lfloor m/2\rfloor$. In C3 take $F_1$ and $G_j=F_{[j+2]}$ of (J1). Then
$$
 \boxed{\displaystyle
 \begin{split}
 \mathcal I_q&=\frac{\eta}{F_1+D}
           +\eta^2\max_{0\le j\le q}\frac{\zeta^j}{G_j+D},\\
          \log n_{\rm pass}&=2L-\log\mathcal I_q+o(L) .
 \end{split}}                                                     \tag{N1}
$$
The upper bound holds with $+Cm$ in place of $o(L)$. If $\zeta$ is bounded below by a fixed positive constant, the factor $\zeta^j$ can be dropped at this precision, and the result holds for any polynomial cap on auxiliary photons. With that efficiency and $q\ge l-1$ the remainder is $O(m)$ on both sides. The single-photon result holds for any polynomial cap and arbitrary allowed efficiency.

### A phase diagram

Let $\Delta$ be fixed, take a fixed shared motion of exponential power $p$, no residual motion, and put $\beta=1-1/p$. Let $q/m\to\alpha\ge0$, $\zeta=m^{-\nu+o(1)}$ with $\nu\ge0$, $\log(1/\eta)=o(L)$ and $D=e^{-\lambda L+o(L)}$, $\lambda\ge0$ (use $\lambda=\infty$ for zero). Then
$$
 \frac{\log n_{\rm pass}}{L}\longrightarrow
   2-\min(\lambda,\beta)-
      (2/p-\nu)_+\min\left\{\alpha,\frac12,
                              \frac p2(\lambda-\beta)_+\right\}.    \tag{N2}
$$
Indeed a choice $j/m\to x\le1/2$ replaces the one-member reduction $\min(\lambda,\beta)$ from 2 by $\min(\lambda,\beta+2x/p)-\nu x$. Maximizing gives (N2). Larger $j$ cannot improve that maximum. At fixed efficiency and shared Laplace motion the coefficient is $2-\min(2\alpha,1,\lambda)$. To get coefficient 1 one needs the half-order supply of extra photons, control of the missing-photon dark floor to log order $e^{-L}$ or better, and $\nu=0$. Even without dark counts a detector efficiency of order $m^{-2/p}$ removes the leading advantage of interference over single-member measurements in this model with a linear resource cap. The camera coefficient is 2 at bounded effective dark-to-signal ratio and subleading loss, as in A4 and C1.

## 2. A likelihood inequality independent of the number of detectors

Consider one designated input occupied by a photon in a normalized wave $\psi$ or by vacuum. Let $Q$ other photons at most be supplied, in a state or adaptive scheme independent of that input. Denote the two record laws by $P_\psi,P_0$. In this paragraph the designated photon is present with certainty under the first law. Other input losses can already be included. If $d_0>0$, then
$$
         \sum_y\frac{P_\psi(y)^2}{P_0(y)}
              \le \frac{(Q+1)(Q+1+d_0)}{d_0}.                    \tag{N3}
$$
All statements extend to classical randomness by conditioning and then Cauchy–Schwarz. We can include the record of passive discards by giving them a fictitious independent dark-counted register. Returning to a coarser record can only decrease the left side.

For a specified reported record $y$ freeze all the branch choices. Removed modes are never acted on again. One can propagate the input through the resulting passive transformation and defer all counting, prepending any fresh independent auxiliary states in separate input modes. This gives exactly the probability of the specified path by the product rule for conditional measurement. To see the point with electronic errors, fix the underlying occupation record as well. Each later unitary uses the reported history even when the underlying photon counts differ from it. The common deferred probability is multiplied by the independent probabilities of just those dark counts that produce the reports. The equality persists on summing the unreported occupations. A finite number of measured groups can contain countably many orthogonal modes, using sums by monotone convergence.

For a pure other input, write $b_n$ for its amplitude on a microstate of occupations $n$ after this frozen network with the designated input empty. Inserting the extra photon amounts to applying $\sum_i a_i c_i^\dagger$ at output, where $\sum_i|a_i|^2=1$. The signal mode was unoccupied. Hence the probability at $n$ with the photon inserted is bounded by
$$
 \left|\sum_{i:n_i>0} a_i\sqrt{n_i}\,b_{n-e_i}\right|^2
     \le (Q+1)\sum_{i:n_i>0}|a_i|^2|b_{n-e_i}|^2 .                \tag{N4}
$$
We used $\sum n_i\le Q+1$. The same comparison holds for mixtures.

Let $A_j=\sum_{i\in j}|a_i|^2$ for register $j$. In a term on the right the occupation reduced by one in register $j$ needs one additional dark count to yield $y$. If $k$ dark counts occurred there in the left probability, the ratio of Poisson masses at $k,k+1$ is $(k+1)/d_0\le y_j/d_0$. For each fixed $i$, sum over the reduced occupations and enlarge to all possibilities. This proves
$$
              P_\psi(y)\le \frac{Q+1}{d_0}P_0(y)\sum_j A_j y_j .   \tag{N5}
$$
In particular the vacuum reference covers the entire observed law.

Although the coefficients depend on the record, $A_j$ is known **before** the measurement of register $j$. Passive changes on later unused modes preserve the already removed component of a one-particle wave. The nonnegative weights sum to 1 on every path. Thus the expected sum of the weighted dark counts under $P_\psi$ equals $d_0$, by conditioning on past records. The true counts contribute at most $Q+1$ pathwise. Multiply (N5) by $P_\psi/P_0$ and sum to obtain (N3). This step avoids any dependence on the expected maximum of many independent dark counts.

For a signed change $H$ in the one-photon input, write $\mathcal P(H)$ for the signed change in the record with this input present. By the triangle inequality in weighted $\ell^2$ applied to the absolutely summable spectral decomposition,
$$
       \sum_y\frac{|\mathcal P(H)(y)|^2}{P_0(y)}
            \le \frac{(Q+1)(Q+1+d_0)}{d_0}\|H\|_1^2 .              \tag{N6}
$$
This estimate allows arbitrary interference with the other photons, including a second source photon, provided its input is independent of the designated wave.


## 3. Lower bounds

Use the alternatives of A1 §3. For a single gate with one incident photon the input difference before loss has trace norm $\le e^{Cm}a^m$ by (D2). The signed change of record law is multiplied by $\eta$, and the negative record dominates $(1-\eta)P_0$. Hence for $D>0$ the one-step chi-squared divergence is at most
$$
              e^{Cm}(q+2)^2 a^{2m}\eta/D .                        \tag{N7}
$$
The optical lower bounds still apply. The A4 upper bound needs no extra photons. A binary one-photon effect $E$ can be implemented by a passive isometry with components $\sqrt E,\sqrt{I-E}$ into separate port spaces, extended to a unitary with vacuum inputs. Thus (N7), the adaptive argument of A4 and optical data processing prove the single-photon assertion.

### Coarse bound for two incident photons

First reveal the displacements for this bound alone. Conditional on them the two one-photon states $R_{\pm,i}$ are independent, with
$$
      R_{+,i}\le3R_{-,i},\qquad \|R_{+,i}-R_{-,i}\|_1\le e^{Cm}a^m .
$$
The first inequality follows from domination of the two object densities in A1 §3. The second follows from moment matching and translation invariance of the norm. Both hold also for the domination or norm of a common mixture as appropriate. Let $T_{\pm,i}$ denote the mixtures of $R_{\pm,i}$ with vacuum at survival $\eta$. Telescope the two-input contrast as
$$
 (T_{+,1}-T_{-,1})\otimes T_{-,2}
                 +T_{+,1}\otimes(T_{+,2}-T_{-,2}).
$$
In each term regard the unchanged partner as one of at most $q+1$ other photons in (N6). The negative record dominates $(1-\eta)P_0/3$, using $T_{+,1}\le3T_{-,1}$ in the second term. Thus (N7) still holds up to absolute factors. Average over the tilts by Cauchy–Schwarz. This suffices in (N1) when $D\ge F_1$.

### Combining loss, auxiliary resources and dark counts

Assume $D<F_1$. First take the linear cap. We may refine the record by giving the numbers of auxiliary photons sent and surviving, **without revealing signal losses**. This refinement is used only in bounding distinguishability. To justify it even for auxiliary number superpositions, a complete occupation list after passive operations fixes total photon number. The signal is a mixture of number sectors. The environment of uniform auxiliary loss can also be refined by number of lost photons. Thus, branchwise, the total supplied auxiliary number is fixed by the total surviving and lost auxiliary numbers. Cross terms between different total input numbers do not enter the probabilities. For fresh inputs whose number is in superposition, total number over the entire frozen branch suffices. There is no need to measure separate input numbers that could erase coherences. Sectors can be taken in the deferred network of §2.

Write $h$ for total auxiliary survivors, $k$ for total auxiliary photons supplied. On each refined path all probabilities from this sector scale under a change of auxiliary efficiency from $1/2$ to $\zeta$ by
$$
                  2^k \zeta^h (1-\zeta)^{k-h}
                    \le 2^q\zeta^h .                              \tag{N8}
$$
This follows by the beam-splitter expansion in the lost modes. Each contributing amplitude contains the same factor $\zeta^{h/2}(1-\zeta)^{(k-h)/2}$, also when supplies at later stages depend on the reported history. Use $0^0=1$. The reference experiment uses exactly the same decision rules on the observations. Its refined probabilities sum to one, since summing the sectors on each branch gives the ordinary deferred probability there. In particular, for a fixed number of source photons present, the sum of the positive input effects on all paths with $h$ survivors is at most $2^q\zeta^h I$. Refinement by $h,k$ does not give recipients side information for their feedforward.

For clarity, when used in (N6) this refinement fixes **auxiliary** numbers only. Inserting a designated source photon is independent of these numbers and does not change the sector or auxiliary loss amplitude on a fixed reported path. In (N4) it changes one of the output occupations. Thus (N5) holds also on these refined paths with $Q=q+1$. After multiplying by $P_\psi/P_0$, sum over paths with $h$ survivors. Use (N8) to dominate their weighted expectation of $\sum_j A_j y_j$ by $2^q\zeta^h$ times the expectation in the unconditioned reference network at auxiliary efficiency $1/2$. Predictability is only used in the latter, **without** restricting its future numbers. This proves (N6) on the $h$ stratum with an extra factor $2^q\zeta^h$. The argument also applies with no refinement and factor 1 if the cap is polynomial and $\zeta$ is bounded below, as explained below.

Split the signed change of probabilities into its two singleton contributions and its double-survival contribution, with their prior weights. The double loss contributes zero. The square of the sum is at most three times the sum of squares. Throughout, the denominator is the full negative probability, with the auxiliary refinement but no signal loss flag.

* For each singleton, use its negative weighted probability alone in the denominator. The one-body optical bound of C1 or C3 gives total divergence contribution at most $e^{Cm}a^{2m}\eta/F_1$. Indeed, a fixed loss pattern leaves just the marginal motion and an arbitrary measurement of one input. The other input is vacuum. The refinement, with probabilities summing to one, is allowed in this bound.
* For double survival with $h$ auxiliary survivors, restrict the denominator first to the negative double contribution of weight $\eta^2$. Each effect on the two source inputs is in the rank-$h+2$ cone by the output amplitude expansion of C4 §1. Coarse register counts, forgotten dark histories and mixtures only sum positive effects. By (J3) for C3 or the witness in C6 §4 for C1, and the effect sum bound after (N8), the divergence contribution on this stratum is at most
$$
              e^{o(L)}a^{2m}\eta^2\zeta^h/G_h .                   \tag{N9}
$$
Where the unrestricted motion bound is used, the same positive witness follows directly from the two-copy factorization and $4YY^*$ as in C3 §2. The factor $2^q$ fits inside $e^{Cm}$.
* For the **same double contribution** when $D>0$, reveal the shifts in the squared numerator and denominator by Cauchy–Schwarz. Telescope $R_{+,1}\otimes R_{+,2}-R_{-,1}\otimes R_{-,2}$ as before, now with no source loss in this numerator. For each part use just the negative probability with its changed photon **missing**. It dominates $\eta(1-\eta)P_0/3$. By the stratum version of (N6), the doubled probability weight $\eta^4$ in the squared numerator gives the bound
$$
       e^{Cm}a^{2m}\zeta^h\frac{\eta^4}{\eta(1-\eta)d_0}
             =e^{Cm}a^{2m}\eta^2\zeta^h/D .                       \tag{N10}
$$
The unused signal rail in the denominator is empty, and the retained partner is always present, exactly matching (N6). No division by the probability of two simultaneous dark counts is needed.

Take the smaller of (N9) and (N10) for each $h$, then sum. Use $\min(1/x,1/y)\le2/(x+y)$, treating zero by its limit. Since $D<F_1$ this gives a one-gate bound $e^{o(L)}a^{2m}\mathcal I_q$. For a polynomial cap and $\zeta$ bounded below, omit auxiliary refinement and use $G_q$ for all outcomes. The dark penalty in (N6) is only polynomial in the cap. The optimizing $j$ in (N1) need never exceed $l-1$, so $\zeta^j\ge e^{-Cm}$ for the relevant resources. When $q\ge l-1$, the ideal double-survival optical bound in this argument is the unrestricted one of C1 or C3 with $e^{Cm}$ precision.

These conditional bounds hold at every classical history. Relative entropy adds by the chain rule and is at most chi-squared divergence at each step. Apply the same testing argument as in A4. This proves the lower half of (N1), including all the stated precisions.


## 4. Reaching the passive rank limit with single photons

This method is closely related to the $r-2$-photon protocols and extra-mode corrections of [Luo et al., Extended Data Fig. 1](https://arxiv.org/pdf/1906.09697) and [Ustun et al., §IV](https://arxiv.org/pdf/2505.16816). We need a specified projection, including its weights and a complete pattern on which to correct detector noise. We give a nonadaptive alternative to the higher-success optical design in [PAIR_OPTICS](PAIR_OPTICS.md). Fix $j\ge0$ and let $r=j+2$. Consider a unit vector of Schmidt rank at most $r$, in local orthonormal sets of size $r$ after padding zeros. Use their product basis so the desired overlap on an input $\psi$ is $\sum_i s_i\psi_{ii}$ with $s_i\ge0$, $\sum_i s_i^2=1$. All unneeded modes go to an extra number-resolving dump. This includes light refused by the two local pupil restrictions.

Use $j$ single photons in distinct additional input modes. For $j>0$ send the equal superposition of these modes to one common path, sending its orthogonal complement to the dump. Split this path equally into $r$ paths $C_i$. For $j=0$ use vacuum there. At each index $i$ combine $C_i$ and the corresponding two signal paths $A_i,B_i$ on a three-mode unitary, choosing one output with field gain $1/\sqrt3$ from each path. All its other outputs feed the dump. The selected pattern is one photon in each chosen output and zero in the dump.

Let $J_r$ denote the all-ones matrix, and $M=J_r-I$. Before a final input adjustment, the amplitude on the selected pattern, conditional on no losses, is
$$
       \kappa_j \sum_{a,b} M_{ab}\psi_{ab},
         \qquad \kappa_j=3^{-r/2}\frac{j!}{(jr)^{j/2}}             \tag{N11}
$$
with the factorial ratio 1 at $j=0$. Indeed the signal photons must take **different** slots. Each auxiliary input has amplitude $1/\sqrt{3jr}$ at every selected slot, and every one of the $j!$ assignments to the remaining slots contributes with the same phase. All selected occupations are one, so no output factorials remain.

$M$ has eigenvalues $r-1,-1,\ldots,-1$. Precede the second signal arm by the contraction $M^{-1}\operatorname{diag}(s_i)$ into its designated slots, using vacuum ports and sending unused outputs to the dump. It is a contraction by the eigenvalues and $s_i\le1$. A singular value decomposition, beam splitters with those transmission amplitudes and two unitary changes of basis implement it. Then (N11) is $\kappa_j\sum_i s_i\psi_{ii}$. For both pupil restrictions the full ideal success probability is $g_j P$, where $P$ denotes the desired projection probability conditional on those restrictions and
$$
     g_j=\lambda^{2d}3^{-r}\frac{(j!)^2}{(jr)^j}
                          \ge e^{-C(j+1)} .                       \tag{N12}
$$
Here $\lambda=1/4$ is the aperture of C2. Use $j!\ge(j/e)^j$ and $(j/r)^j\ge e^{-2}$ for $j\ge1$. Unrestricted pupil projections can use $\lambda=1$. Every input photon is necessary for the pattern. All single-particle changes require polynomially many two-mode elements in the finite subspaces of C7 by ordinary unitary elimination. As in C2 the assumed mode sorters separate the chosen pupil functions from their complement. This attains the maximum rank with exactly $j$ auxiliary single photons.

## 5. Reading the projection in noise

Let $y_0$ be the measured dump count and $y_1,\ldots,y_r$ those of the selected slots. For observed counts use the real statistic
$$
 V=e^{(r+1)d_0}{\bf1}_{y_0=0}
         \prod_{i=1}^r\left({\bf1}_{y_i=1}-d_0{\bf1}_{y_i=0}\right).
                                                                    \tag{N13}
$$
It is zero if the true dump is nonempty or any true selected count exceeds one. Given true zero dump and a binary selected pattern with $k$ empty slots,
$$
      \mathbb E V={\bf1}_{k=0},\qquad
                    \mathbb E V^2=e^{(r+1)d_0}(d_0+d_0^2)^k .
$$
For a missing slot the zero and one dark outcomes cancel in the first moment. The true number missing equals the number of erased inputs under the conditioning. In particular at unit survival the dark counts change the multiplier of the variance, with no additive floor.

The projection estimate is $V/(\eta^2\zeta^j g_j)$. It is unbiased even when the dark-only process can mimic the whole selected pattern. For its variance use its second moment. Put $D_a=(1-\zeta)d_0/\zeta\le D$. By independence of losses, including **all** patterns with missing photons for an upper bound, we have
$$
 \mathbb E V^2\le e^{(r+1)d_0}\eta^2\zeta^j
    \left\{g_j P+(1+2D)^2(1+2D_a)^j-1\right\}.                   \tag{N14}
$$
For $D\le1$ the last two terms in braces are bounded by $e^{C(j+1)} D$, by the binomial formula. Thus the corrected variance per trial is at most
$$
                     \frac{e^{C(j+1)}(P+D)}{\eta^2\zeta^j}.
$$
Only the selected event in the absence of loss contributes the $P$ term in (N14). Replacing the estimate by a postselected raw indicator without handling the dark offsets would in general introduce image-dependent bias.

Choose $j$ maximizing (N1), never needing $j>l-1$. By (J5) and (J11), using each of the C7 projectors with the required $j+2$ slot apparatus, a budget $e^{Cm}a^{-2m}(G_j+D)/(\eta^2\zeta^j)$ suffices. The one-member method uses $e^{Cm}a^{-2m}(F_1+D)/\eta$ by A4 and A8, since the marginal is the C1 or C3 displacement. It can ignore the other photon, and suffices on its own for $D>1$. Taking the cheaper method proves the upper half of (N1). Charging also the auxiliary photons increases the total by at most a linear factor in the construction.

**Limits.** This is a passive counting theorem with independent per-register dark counts, ideal modal control, indistinguishable photons during interference, and no optical coupling between different gates. A coherent displacement reference with indefinite unbounded photon number, time-sharing of detectors with a different dark process, saturation, hidden mismatch of the auxiliary wave packets or an inter-gate quantum memory changes the experiment. The projection efficiency (N12) can be very small. The finite tests D1 and D4 do not assume high-order auxiliary projections.

