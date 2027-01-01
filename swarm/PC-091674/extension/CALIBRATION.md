# Calibration photons in the minimax budget

**Proved.** The logarithmic phases are attainable without being handed the transfer matrix, the jitter width, a known sky, or offsets and efficiencies. One needs stable operation and known calibration inputs. We give the statistical and physical assumptions explicitly. Exact calibration parameters in a converse are a concession to the observer.

## 1. Theorem 3

Consider either dimension, the optical model (1) of [THEORY.md](THEORY.md), with optional random rotations (S2) or a channel in the tolerance class (S1) of [SORTING.md](SORTING.md), and the binary mode readout of [DETECTION.md](DETECTION.md). The error class (S1) is taken about the nominal identity, in a known coordinate system. Assume the statistics are the **same** for the unknown image and for point probes anywhere on the known support. In particular the mixture fractions and dark rates do not change. The settings are commanded projections onto known modes *downstream* of the common channel. A fixed exact setting family is specified below. A setting-dependent error not representable by that channel needs a separate stability check. Incident fluxes or gate counts are known. A reference photon and a scene photon each cost one. Point probes may be attenuated and gated in exactly the same way as the scene.

Let $n_{\rm cal}$ be the required **total**, with unknown parameters and access to point probes. More precisely, there is a *single* procedure (given $m,\Delta,n$ and the type of clock) such that at every allowed parameter value, for all
$$
 n\ \ge\ e^{Cm}\frac{a^{-2m}}{\eta}
        (F_{\rm opt}+d_{\rm eff}),                               \tag{K1}
$$
the risk is at most $\tau^2$. Here $F_{\rm opt},d_{\rm eff}$ are exactly as in (D1). The procedure does not need them to set the weights, nor does it have to learn the physical error distribution. A budget for a specified range can use the worst right side. For a known pure phase or other known rotation outside the small class, compensate it first. Both $d_0$ and $\eta$ can be unknown. The same statistical method works with different dark means or detector gains across settings if the success functions have the form used in the proof with comparable slopes and upper-bounded offsets.

The lower bounds without pilots remain valid for each specified experiment or worst-case class. Indeed with the law supplied, reference data are independent of the unknown image and can be simulated from their model even in an adaptive strategy. Giving all the photons to the scene can only help. Thus (K1) has the right exponent in the same senses as the earlier theorems. It is a **sufficiency** theorem with exponentially slack factors, not a lab allocation. A finite example with a separate error analysis is given in [EXPERIMENT.md](EXPERIMENT.md).

## 2. The response functions and a stability witness

Use the polynomial pupil basis $|J\rangle$ through degree $4m$. Probe the probabilities of the following rank-one projectors against their complements, each in a separate setting:
$$
 |J\rangle,\qquad (|I\rangle\pm|J\rangle)/\sqrt2,\qquad
 (|I\rangle\pm i|J\rangle)/\sqrt2,\qquad I<J .
$$
Fix any ordering in this display. There are polynomially many settings $s$. Write $S(u)$ for the whole optical output when the signal is at $\Delta u$, including background and mode error, and $p_s(u)$ for its probability at the indicated port. Let $V_s=\sup_{u\in B}p_s(u)$. For any Hermitian matrix on this space the mean is a real linear combination of the $p_s$, by subtracting pairs to get real and imaginary parts. Each multiplier is bounded by a constant times the modulus of the corresponding entry. For a pair $p_s\le S_{II}+S_{JJ}$ by positivity.

Put $B_0=(F_{\rm opt})^{1/(2l)}$ capped at one, with $m\ge2$. A constant factor in $F_{\rm opt}$ can be absorbed in $e^{Cm}$. Uniformly,
$$
 S_{JJ}(u)\le e^{Cm}B_0^{2\min(j,l)}.                             \tag{K2}
$$
This follows by the moment argument of (S8), including in the case of no mode noise. In case (S1), for a pure vector $x$ use
$\mathbb E|\langle J|U x\rangle|^2\le2|\langle J|x\rangle|^2+2c$,
then average. Thus $B_0\ge w$ in all cases.

We prove that for **each** monomial $u^\alpha$ of degree $s_0\le m$ there are real weights $q_s$ and a constant $q_0$ such that
$$
 \begin{split}
 \sup_u\left|q_0+\sum_s q_s p_s(u)-u^\alpha\right|
       &\le e^{Cm}a^{m+1},\\
 \sum_s |q_s|&\le e^{Cm}a^{-m},\\
 \sum_s |q_s|\sqrt{V_s}&\le e^{Cm}a^{-m} \sqrt{F_{\rm opt}}.
 \end{split}                                                     \tag{K3}
$$
This is a stability witness. None of the $q$'s have to be known in the procedure. For $K$ of THEORY, without mode error, (S7) and (K2) imply the two weight bounds by the polynomial size and
$$
 (p-\min(i,j))_++\min(i,j,l)\ge p,\qquad
 a^{-s_0} B_0^p\le a^{-m}B_0^l,\quad p=\lfloor s_0/2\rfloor.
$$
Means have the asserted error by (5)–(6), using the constant to subtract the background and scaling by $1/(1-\epsilon)$. The larger $V_s$ for noisy optics can be used even in this estimate of the weight sums.

For mode errors let $\mathcal P$ and $M$ be as in (6). Solve the finite linear equation
$$
 \mathcal P(M\,\mathcal E^*(L))=O,\qquad L\in\operatorname{ran}\mathcal P.    \tag{K4}
$$
Here $M$ multiplies the full kernel, *after* applying the adjoint channel. For case (S1), $\|\mathcal E^*-I\|_{{\rm HS}\to{\rm HS}}\le2\sqrt c$ by expanding $U^* K U-K=U^* K(U-I)+(U^*-I)K$, using Cauchy–Schwarz (the two second-moment operators for $U-I$ are equal). For (S2) the analogous bound is $2\sqrt{2t}$. Both bounds are strictly below $e^{-1/8}$. Thus (K4) has inverse of bounded Hilbert–Schmidt operator norm by (6), and the same mean error proof applies. For case (S1), $\|L-K\|_{\rm HS}\le C\sqrt c\,\|K\|_{\rm HS}$. Its contribution to (K3) is sufficient even with all $V_s=1$.

In case (S2) start with the infinite $L$ of (S4) inversion, here denoted $L_\infty$. Its finite block obeys the weight bounds by (S7), (K2) and the $L_{00}$ estimate in SORTING. The tail is diagonal of Hilbert–Schmidt norm at most $2t|(L_\infty)_{00}|$, since $\sum p_J^2\le1$. This is at most $e^{Cm}a^{-m} B_0^l$. Truncating to the block and correcting by the bounded inverse of (K4) therefore costs at most $e^{Cm}a^{-m} B_0^l$ in Hilbert–Schmidt norm. Here $\mathcal E^*$ is contractive in Hilbert–Schmidt norm by unitary averaging. The corrected block satisfies both weight bounds with the exact projected means. This proves (K3), including the possible case $a\ll w$. Simply discarding the tail in the mean need not work.

## 3. Training on the entire instrument

In H record successes of exactly one click in the designated port and zero in its complement, and in P record the rate in the designated port. Write their respective expectations
$$
 f_s(u)=g_s[p_s(u)+d_{\rm eff}],\qquad
 g_s=e^{-2d_0}\eta\ \text{in H},\quad g_s=\eta\ \text{in P}.
$$
A constant offset per setting suffices. These functions act affinely under mixtures, since the mass is known. We show how to compare whole response curves from finitely many references, using only these numbers.

Take a fixed cube $[-r,r]^d\subset B$ with $r=1/(2\sqrt d)$ and tensor equispaced nodes of degree $D=4m$ in each variable in this cube, including endpoints. Let $\mathcal I$ be tensor polynomial interpolation. For the norm on all of $B$, $\|\mathcal I\|_{\infty\to\infty}\le e^{Cm}$. In 1D on $[-1,1]$ the Lagrange polynomial for node $i$ has numerator bounded by $2^D$ and absolute denominator $(2r/D)^D i!(D-i)!$. Sum and use $D!\ge(D/e)^D$, then take products. This argument allows extrapolation outside the small cube.

Each $f_s$ is approximated uniformly by a polynomial of total degree $D$ to error at most $g_s(2\Delta)^{D+1}/(D+1)!$. Indeed only the translated projector depends on $u$. Taylor-expand along $z\mapsto e_{z\Delta u}$ and its adjoint as in (D2). Jitter, mode mixing and the final effect do not increase the trace-norm remainder. Interpolation fixes the polynomial, so
$$
 \|\mathcal I f_s-f_s\|_\infty\le g_s e^{Cm}a^{4m+1}.                \tag{K5}
$$
This remains true for offsets large compared to a dark-mode probability. Accuracy of the command coordinates of these probes is part of the experiment.

## 4. Data-dependent weights and reconstruction

Allocate an equal budget $N$ to each setting on the scene and at each node, using the integer floor in H. This loses at most a polynomial factor in $n$ for the budgets of interest. Let $\widehat f_s$ denote the node sample means (rates in P) and $\widehat y_s$ the scene means. Use the positive numbers
$$
 H_s=\max(\widehat y_s,\max_{\rm nodes}\widehat f_s),\qquad
 G=\max(1/N,\max_s H_s),\qquad W_s=\sqrt{H_s+1/N+a^{4m+1}G}.
$$
Use any probability measure $\widehat\mu$ on $B$ minimizing
$$
 \max_s\ \frac{|\widehat y_s-\int\mathcal I\widehat f_s\,d\widehat\mu|}{W_s}.
                                                                    \tag{K6}
$$
Return its target coefficients. This is a finite convex moment fit on the compact convex hull of a finite vector of continuous functions (include the targets). The minimizer exists. For an explicit measurable choice without any selection theorem, enumerate finitely supported measures on a countable dense grid with rational weights and take the first within $1/\sqrt N$ of the infimum, using continuity and the measurable countable infimum. This variant has identical bounds. No smoothness constraint or training prior appears.

Here is a probability bound to verify the normalization. With probability at least $1-e^{-K m}$ simultaneously for every recorded mean $\widehat z$ of true value $z$,
$$
 |\widehat z-z|\le 2\sqrt{z x/N}+2x/N,\qquad x=C_K m .             \tag{K7}
$$
For a binomial or Poisson total the log mgf of its centered value is bounded by $Nz(e^t-1-t)\le Nz t^2$ for $|t|\le1$ by the Taylor series. Apply the exponential bound at $t=\pm\min(1,\sqrt{x/(Nz)})$ (zero mean is deterministic), then take a union bound over polynomially many entries. In particular $z\le 2\widehat z+C x/N$ and $\widehat z\le2z+C x/N$ by $2\sqrt{z x/N}\le z/2+2x/N$. All sample errors in setting $s$ are bounded by $C x W_s/\sqrt N$, and
$$
 W_s\le C\{\sqrt{\eta(V_s+d_{\rm eff}+a^{4m+1})}+\sqrt{x/N}\}.
$$

In the last bound we used $V_s\le1$ for all settings in bounding $G$. The common floor in $W_s^2$ ensures $\max_s W_s/\min_s W_s\le\sqrt3\,a^{-(4m+1)/2}$ on **every** dataset, with no absolute lower bound on $\eta$. By (K5), (K7) and the interpolation norm, the true image therefore attains objective at most
$$
 e^{Cm}\left(N^{-1/2}+\eta a^{4m+1}/\min_s W_s\right).
$$
The estimate attains this up to the stated optimization tolerance. By the triangle inequality, the same node error and interpolation bounds apply to integrals against either probability. Since $g_s\ge e^{-2}\eta$, subtract the two model means and obtain
$$
 \left|\int p_s\,d(\widehat\mu-\mu)\right|\le
 e^{Cm}\left[
 \sqrt{\frac{V_s+d_{\rm eff}+a^{4m+1}}{\eta n}}
 +\frac{1}{\eta n}+a^{(4m+1)/2}\right].                          \tag{K8}
$$
Use (K3), the coefficient bound of THEORY and $F_{\rm opt}\ge a^{2l}$ to conclude that on the good event the Euclidean error is at most
$$
 e^{Cm}a^{-m}
 \left[\sqrt{\frac{F_{\rm opt}+d_{\rm eff}}{\eta n}}
      +\frac1{\eta n}+a^{2m}\right].
$$
Under (K1) the second term is covered by the first: $\eta n(F_{\rm opt}+d_{\rm eff})\ge a^{-2m}a^{4l}\ge1$. The last term after multiplication vanishes uniformly. On the exceptional event the squared loss is at most $e^{C_0 m}$ by the polynomial coefficient bound and both measures having mass one. First choose $K>C_0+1$ in (K7), then a large enough exponential constant in (K1). The total expected squared error is at most $\tau^2$. This completes the proof.

### What is actually required of the apparatus

Only (K2)–(K3), or directly the last two weighted and unweighted bounds of (K3) with the indicated approximation error, and (K5) enter the fit argument. The physical channel gives sufficient conditions. Optical freedom to implement the downstream tests or their equivalent matters. The data do not have to determine the whole channel. The reference coordinates, stability of the response between references and unknowns, and the supply of reference flux are physical resources. The proof does not estimate an unknown common displacement of *both* the reference coordinate system and the signal coordinate system relative to the desired origin.
