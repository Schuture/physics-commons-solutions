# When can calibration be replaced by more scene photons?

**Theorem 26. Proved.** In the 1D model of [SHARP](SHARP.md) consider two independent budgets. Write $N=\eta n$ for detected scene resources and $P=\eta_0 n_0$ for detected reference resources, with known independent efficiencies. Use fixed incident counts with flagged erasures or independent Poisson streams of known mean. We compare the following experiments on fresh photons. All scene measurements may be joint. Write $\rho_\mu$ for the ideal optical state.

1. **Unknown background.** Each scene state is $(1-z)\rho_\mu+z B$, $0\le z\le1/4$, with known $z$ and arbitrary unknown state $B$. A blank exposure supplies the background state $B_0$ with probability $z$ per surviving reference opportunity and a flag otherwise. Equivalently there is an independent Poisson sample of mean $zP$ in the Poisson version. A known bound $\|z(B-B_0)\|_1\le b$, $0\le b\le z$, allows a change since calibration. Take $b=0$ for a stable background.
2. **Unknown random rotations.** The same unknown independent unitary law acts on the scene and reference inputs, $\|U-I\|^2\le z\le1/64$ in every realization. The converse also holds with only the mean power constrained. Here $b=0$. Give the receiver any chosen product of individual probe inputs, even with separate idlers, and joint output measurements. Probe inputs can also be drawn at random with the commands recorded. The proof of necessity allows separate pilot uses selected by classical feedback as explained below. We do not grant coherent multiple passes of a probe.

Define the following, with $P=0$ giving $\omega=z$, and $\omega=0$ for $z=0$,
$$
 \omega=\min\{z,b+\sqrt{z/P}\},\qquad
 y=z+N\omega^2,\qquad
 h(y)=\min\{i\ge0:s_i\le\sqrt y\},\qquad d_y=(l-h(y))_+ .
$$
Use the infinite cutoff at zero. For either experiment a necessary condition for worst-case total mean squared error $\le\tau^2$ is
$$
 \begin{aligned}
    \sqrt N&\gtrsim T_m(y),\\
    T_m(y)&\asymp
    \frac{1}{s_k}+\frac{\sqrt{m y}}{(1+d_y)S}.                     \tag{J1}
 \end{aligned}
$$
In experiment 1, $\sqrt N\ge C_\tau T_m(y)$ also **suffices**, with the same $y$ computed at the actual resources. These are uniform comparisons with different fixed constants on the two sides. In experiment 2, [TRAINING](TRAINING.md) gives a matching total-cost result at comparable efficiencies. [SPLIT](SPLIT.md) proves sufficiency of (J1) at **all** splits and [POINTS](POINTS.md) proves that ordinary in-support point probes always suffice.

[B15](ENTANGLED.md) strengthens the rotation obstruction to arbitrary adaptive entangled references with a fresh random unitary per use. It also proves (J1) with point-response drift $b$ as in (Z58). [B16](DISK_PILOTS.md) gives the two-budget disk law up to powers of $m$.

### Consequences

* Even with unlimited scene data, one must have $\omega\lesssim\sqrt m\,S$. In particular once $z/(\sqrt m S)$ is sufficiently large, a stable instrument in either experiment requires **at least** $P\gtrsim z/(m S^2)$, regardless of $N$. At $z\ge e^{-\gamma L}$ for fixed $\gamma<1$ that is the full order of the calibrated cost. The converse for rotation noise holds with the almost-sure cap. In experiment 1 a drift $b>C\sqrt m\,S$ prevents the desired precision even with unlimited data of both types.
* On the other hand in experiment 1, $\omega\le c_\tau s_l s_k$ suffices at the calibrated scene cost. Indeed $T_m(y)\le\sqrt2\max(T_m(z),T_m(N\omega^2))$ by monotonicity and scaling of (S5.1). Use (J1), taking $N$ at least a sufficiently large constant times $T_m(z)^2$.
* To see the intervening law take **no references** in experiment 1 and write $z=G s_l s_k$. For large enough fixed $G_0$ and small enough fixed $c_\tau$, uniformly in $G_0\le G\le c_\tau m$,
$$
 \boxed{\displaystyle
     \log(N_{\rm required}\,s_k^2)\asymp_\tau G\log(m/\Delta).}    \tag{J2}
$$
In particular $G$ proportional to $m$ with a small constant already increases the leading exponent, even though the calibrated exponent is still 1. This range is narrow on a log plot of the contamination. Both sides of (J2) hold for experiment 2 by B9.

For the last statement, (J1) forces $1+d_y\gtrsim G$ by $s_l s_k\asymp S/\sqrt m$, and also $N\gtrsim s_k^{-2}$. Thus $\sqrt y\le2\sqrt N z$ since $Nz\gtrsim G s_l/s_k$. Reaching $d_y\ge D$ with $D$ a small constant times $G$ rounded down requires $\sqrt y\ge s_{l-D}$, and $s_{l-D}/s_l\ge(m/\Delta)^D$ for $D\le l/2$. This proves the log lower bound. Conversely set $D$ to a sufficiently large constant times $G$ rounded up with $D\le l/2$. Use $\sqrt N=s_{l-D}/z$. Then $d_y\ge D$, $\sqrt y\le 2\sqrt N z$ and both terms in $T_m(y)/\sqrt N$ are sufficiently small by (J1). The upper factorial ratio is at most $(2m/\Delta)^D$. This proves (J2).

## 1. The background upper bound

Apply B2 §2 with its objective weight $y$ in place of $z$. The actual scene variance for an observable $K$ after division by the signal fraction is bounded by
$$
       C\{r(K)^2+z\|K\|^2\}/N
$$
before setting allocation. If $b+\sqrt{z/P}\ge z$, ignore the background expectation, at bias $\le C z\|K\|$. Otherwise subtract the calibration count estimate for $z B_0$ with the same signal normalization. Its variance contribution is at most $C z\|K\|^2/P$ and its residual bias at most $C b\|K\|$. These estimates use the flagged samples divided by the expected exposure, so no inverse random count is needed.

More explicitly, B2 provides a collection of observables $K_i$ with vector multipliers $v_i$ and a known vector offset. For the ideal image their combined bias tends to zero and
$$
   \sum_i\|v_i\|\left(r(K_i)+\sqrt y\|K_i\|\right)\lesssim T_m(y).
                                                                  \tag{J3}
$$
This follows from (L5) and (L10) as in B2, also at $y>1$ by scaling the objective and choosing the top row at $y=1$. Use probabilities proportional to these summands for both scene and blank settings, weighting inversely as in B1. Then the root variance and the norm of the added bias together are at most $C T_m(y)/\sqrt N$, proving the asserted sufficiency.

## 2. A traceless hidden part in the optical contrast

For necessity it suffices to rule out $\sqrt N\le c_* T_m(y)$ with a sufficiently small absolute $c_*$. If $N\omega^2\le z$, use $T_m(y)\le\sqrt2 T_m(z)$ and the calibrated bound of B2, since known channels can simulate reference data. Henceforth $N\omega^2>z$.

Use the two positive alternatives and dual construction in B2 §3 with $y$ in place of the tolerance and $T=T_m(y)$ for $y\le1$. Write their full ideal state difference as
$$
        \rho_+-\rho_-=A+Z+E,\qquad \operatorname{tr}Z=0,
 \quad \|Z\|_1\le C\sqrt y/T\le C' c_*\omega .                      \tag{J4}
$$
Here $A$ has a factorization $VY^*+YV^*$ through the common probability component of both states with $\|Y\|_{\rm HS}\lesssim1/T$, and $\|E\|_1=o(T^{-2})$. To enforce the displayed trace condition subtract the trace of the B2 trace-norm part times $\rho(P_0)$ from that part and add it to $A$, including the fixed mixture factor. The trace itself is $O(1/T)$ because the full difference has trace zero. The added part factors through the common state with that cost, and the trace-norm bound increases by at most a factor two.

For $y>1$ use (L9) directly in the same two-point construction, taking any common $P_0$. Put $A=E=0$ and the entire difference into $Z$. Its trace norm is at most $C\sqrt m S\lesssim\sqrt y/T$ by (F1). The target distance is $>0.7$ in both constructions. As in B2, atomic components can be approximated by densities at any fixed budgets. The channel and blank states used for the chosen pair may be held fixed during this approximation.

If $Z$ is cancelled between the scene laws while the common part continues to supply the indicated factorization, the scene outputs have TV at most $C(\sqrt N/T+N/T^2)+o(1)$ under arbitrary joint measurement, by B2 §3. In particular for $y>1$ cancellation makes the two scene outputs identical. Small total TV, say at most $1/2$, contradicts the target risk by nearest-point testing. We now realize the cancellation and simultaneously control the probes.

## 3. Unknown replacement

For nonzero $Z$ put $M=|Z|/\|Z\|_1$ and take
$$
              B_\pm=M\mp (1-z)Z/(2z).
$$
They are positive states by (J4) for sufficiently small $c_*$. Their difference cancels $(1-z)Z$ in the scenes. If $b\ge\omega/2$ use the same blank state $M$ in both alternatives. Otherwise $P\omega^2/z\le4$, and use $B_{0,\pm}=B_\pm$. They commute and are bounded below by $M/2$. Their summed squared difference of square roots is at most $C\|Z\|_1^2/z^2$, directly in a common eigenbasis. The flag and efficiency give squared root distance at most $C P\|Z\|_1^2/z=O(c_*^2)$ on the full blank experiment, by tensorizing affinities or using the Poisson identity in B2. Thus the desired joint TV bound follows by a triangle inequality, also when arbitrary quantum measurements of both samples are allowed. At $Z=0$ no cancellation is needed.


## 4. Realizing the cancellation with small random rotations

This construction uses no replacement state. Let $\rho=(\rho_++\rho_-)/2$, and choose a top eigenvector $e$ of $\rho$, writing $P_e=|e\rangle\langle e|$. Then
$$
     \rho=\lambda P_e+R,\quad R e=0,\qquad
     \|R\|_1=1-\lambda\le\Delta^2/3\le1/48 .
$$
Indeed projection onto the constant pupil gives a failure probability at most $\int |\Delta u t|^2d\lambda_{\rm pupil}(t)\le\Delta^2/3$ for every object point. The positive trace-class average has a maximal eigenvalue.

Put $t=z/2$, $r=\sqrt{1-t}$ and $\varepsilon=\min(1,(Pz)^{-1/2})$, taking one for zero $P$. Thus $z\varepsilon=\omega$. We construct two rotation laws with channels $\mathcal E_\pm$, average $\mathcal E_0$, satisfying
$$
       (\mathcal E_+-\mathcal E_-)(\rho)=-\mathcal E_0(Z).          \tag{J5}
$$
Their probability vectors will differ by relative factors $O(c_*\varepsilon)$, on the same countable list of rotations, all obeying the cap. The scene difference is then exactly $\mathcal E_0(A+E)$. Since $\mathcal E_-(\rho_-)\ge\mathcal E_0(\rho_-)/2$, the factorization of §2 is transported by the common channel with at most a constant loss.

### 4.1. Elementary rotations and a linear inverse

For any unit $v\perp e$ set
$$
 Q_v=|v\rangle\langle v|,\quad
 H_v=|v\rangle\langle e|-|e\rangle\langle v|,\quad
 D_v=I+(r-1)(P_e+Q_v),\quad
 U_{v,\pm}=D_v\pm\sqrt t\, H_v .
$$
These are rotations with $\|U_{v,\pm}-I\|^2=2(1-r)\le z$. Denote their conjugation channels by $T_{v,\pm}$. Put
$$
 B_v=(T_{v,+}+T_{v,-})/2-I,\qquad
 C_v=(T_{v,+}-T_{v,-})/2 .
$$
The trace-norm operator bounds are $\|B_v\|_{1\to1}\le3t$ and $\|C_v\|_{1\to1}\le2\sqrt t$ by expansion, using $1-r\le t$. On the dominant component they give
$$
 B_v(P_e)=t(Q_v-P_e),\qquad
 C_v(P_e)=r\sqrt t(|v\rangle\langle e|+|e\rangle\langle v|).
$$

Given a traceless Hermitian trace-class residual $Y$, expand its compression to $e^\perp$ in eigenvectors $v$ with signed eigenvalues $a_v$. The diagonal blocks are $\sum a_v(Q_v-P_e)$ with $\sum|a_v|\le\|Y\|_1$. The off-diagonal blocks use a single unit direction, chosen with its phase, with coefficient at most $\|Y\|_1$. Hence a signed combination of $B_v,C_v$ applied to $\lambda P_e$ gives exactly $Y$, with sums of absolute multipliers at most $\|Y\|_1/(\lambda t)$ and $\|Y\|_1/(\lambda r\sqrt t)$ respectively. Applied instead to $\rho$ the trace-norm error is at most
$$
         (3+2/r)\|R\|_1\,\|Y\|_1/\lambda\le\|Y\|_1/8 .
$$
The total sum of absolute multipliers is at most $2\|Y\|_1/t$.

### 4.2. Positive probability laws

Let $\delta=K c_* \varepsilon$ with $K$ a large fixed number and $c_*$ so small that $\delta\le1/4$. For each signed multiplier $\alpha$ on $B_v$ or $C_v$, allocate average probability $|\alpha|/\delta$ to this pair, equally to its signs. In the difference of the laws use $\alpha/2$ on each sign for $B_v$, subtracting $\alpha$ at the identity, and use opposite differences $\pm\alpha/2$ for $C_v$. The actual laws are the average plus and minus half that signed difference. For this increment the difference channel has the desired term. The average channel changes by $(|\alpha|/\delta)B_v$, taking its mass from the identity.

Start with identity on both sides. At each step use §4.1 on the residual $-\mathcal E_0(Z)-(\mathcal E_+-\mathcal E_-)(\rho)$. The change to the right side of (J5) costs at most $6\|Y\|_1\|Z\|_1/\delta$ by the preceding bounds. Since $\|Z\|_1\le C c_* z\varepsilon$, a sufficiently large absolute $K$ makes the total contraction at most $1/2$. The total average probability allocated is then at most $4\|Z\|_1/(t\delta)\le1/4$ by increasing $K$ if necessary. Thus even the identity has relative differences $O(\delta)$, all probabilities are nonnegative, and the absolutely convergent countable limit satisfies (J5). At $Z=0$ take the identity.

### 4.3. Pilot indistinguishability

For a pure pilot $|\psi\rangle$, possibly with its own idler, purify each output with a label for the rotation. Write $a_\pm$ for the real unit vectors of square roots of the two probability lists. They differ by norm $O(\delta)$ by their relative bound. A plane rotation $W$ on the label space maps $a_-$ to $a_+$ with $\|W-I\|=O(\delta)$. After applying it to the minus purification, the two common identity contributions agree exactly. In the remaining sums with $(U_i-I)|\psi\rangle$ in place of $U_i|\psi\rangle$ the difference in amplitudes costs at most $\sqrt z\|a_+-a_-\|$, and the label rotation costs at most $\sqrt z\|W-I\|$. The resulting distance is $O(\sqrt z\,\delta)$ uniformly over all probes. Independent erasure multiplies the squared distance bound by $\eta_0$ by using the same lost state. Adjust a common phase at each input to make the overlap real nonnegative. For the full independent pilot list the purified distance is $O(\sqrt{Pz}\,\delta)=O(K c_*)$, including the Poisson case by conditioning on its length. This proves the desired TV bound for unrestricted collective readout on the product experiment.

The same bound holds for a protocol with classical feedback choosing fresh, unentangled probes. To see this, first replace the scene states by common ones at their TV cost, using the purified tensor bound of B2 and trace contraction. For the pilot comparison retain a copy of each classical history in an inaccessible register and dilate each common processing operation to an isometry (for a measurement use Kraus columns with an outcome copy). The next independent pilot is appended conditionally on the history with the two purifications above. The total inner product changes by at most $C\eta_0 z\delta^2$ per issued probe, since each conditional overlap differs from one by at most that amount and the sum of the absolute prior block overlaps is at most one by Cauchy–Schwarz. Integrals give the same estimate for continuous histories. Sum through the allowed budget and take a square root. Equivalently one may grant the full streams in advance for fixed commands. No measurement of a hidden label of the actual rotation law is allowed.

Taking $c_*$ small after $K$ proves the rotation converse and finishes (J1). The need for references follows from an explicit pair of different admissible instruments and scenes. For an individual calibrated channel the ambiguity need not occur.

