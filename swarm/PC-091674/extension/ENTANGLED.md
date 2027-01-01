# A pilot lower bound with full coherent control

**Theorem 33. Proved.** The necessity of (J1) in [B7](REFERENCES.md) for unknown independent rotations holds even if all the following resources are granted together.

* Keep every scene output in a quantum memory. Prepare arbitrary entangled probes and use unlimited separate idlers.
* Use the unknown channel on a one-photon input register once per reference opportunity, with a fresh random unitary on each use. Between uses, process all accessible systems jointly by arbitrary quantum operations, including reusing an output as a future input. Each pass counts.
* Include flagged reference erasures of known independent efficiency $\eta_0$. Use a fixed maximum number of reference opportunities or an independent Poisson number with prescribed mean, even revealing that number first.

Thus the point commands in [B11](POINTS.md) already attain the sharp two-budget condition for this larger **reference** experiment, up to constant factors, under the same worst-case power specification. The hardest channels in this proof satisfy the almost-sure cap. The instrument does not reveal the unitary on a use. The scene is still supplied in independent copies of its noisy state. We do not allow a coherent superposition of preparations inside an inaccessible source or access to the channel's environment. A systematic error that is the same realized unitary on every pass is outside this fresh-noise statement.

**Method and precedent.** Bounding the distinguishability of channels by following purifications through a controlled protocol is an established strategy. See e.g. [Pereira et al.](https://arxiv.org/pdf/2104.11292) on relative fidelity and [Sieniawski and Demkowicz-Dobrzański](https://arxiv.org/pdf/2510.15506v3) on the relation to adaptive metrology. Here the required ingredient is an *adverse pair of optical instruments*. They must carry out the exact cancellation (J5), remain close to the identity for every realized unitary, and admit **one common choice of dilations**, uniform over different input states on the two sides, with a quadratic operator overlap bound. Closeness of their outputs on identical probes alone need not imply this last property.

## 1. A strengthened cancellation lemma

Use the notation of B7 §4. Let $\rho=\lambda P_e+R$ with $R\ge0$, $R e=0$, $\operatorname{tr} R\le1/48$ and $\operatorname{tr}\rho=1$. For $0<z\le1/64$, $0<\varepsilon\le1$, consider any traceless Hermitian trace-class $Z$ satisfying
$$
                     \|Z\|_1\le c_0 z\varepsilon .
$$
For a sufficiently small absolute $c_0$, there are two random rotation laws with channels $\mathcal E_\pm$, average $\mathcal E_0$, and isometries $V_\pm$ dilating them with a common environment, such that
$$
 \begin{gathered}
   \|U-I\|^2\le z\quad\text{on every branch},\qquad
         \mathcal E_-(X)\ge\tfrac12\mathcal E_0(X)
                                           \quad (X\ge0),\\
    (\mathcal E_+-\mathcal E_-)(\rho)=-\mathcal E_0(Z),\\
       \boxed{\displaystyle
       \|I-V_+^*V_-\|\le C c_0^2 z\varepsilon^2 .}                \tag{Z55}
 \end{gathered}
$$
The constants are independent of dimension. The upper bound on $\|Z\|_1$ may be used with any smaller $c_0$.

Put $t=z/2$ and $\delta=K c_0\varepsilon$ for a large absolute $K$, taking $c_0$ small enough that $\delta\le1/4$. Use the rotations $U_{v,\pm}=D_v\pm\sqrt t\,H_v$ and maps $B_v,C_v$ defined in B7 §4.1. Recall its linear inverse. A traceless residual $Y$ can be achieved up to trace error $\le\|Y\|_1/8$ on $\rho$ by signed coefficients $\alpha$ of $B_v,C_v$ with
$$
        \sum_B|\alpha|\le C\|Y\|_1/t,\qquad
        \sum_C|\alpha|\le C\|Y\|_1/\sqrt t .                      \tag{Z56}
$$
We change the allocation of probability and the dilation for each coefficient. Give the two channels the **same** total mass on each of the blocks below. Within each block the two conditional laws are different.

### Symmetric rotation block

For a $B_v$ coefficient put total mass $|\alpha|/\delta$ on this block. Conditionally, on the two sides use the identity with probability $1-a_\pm$ and an equal mixture of the two rotations with probability $a_\pm$, where
$$
               a_\pm=(1\pm\operatorname{sgn}(\alpha)\delta)/2 .
$$
The weighted difference gives $\alpha B_v$. The average differs from the identity by $B_v/2$ conditionally. Write $D=D_v,H=H_v$. An isometry for probability $a$ has three Kraus rows
$$
            S(a)=
       \begin{pmatrix}\sqrt{1-a}\,I\\ \sqrt a\,D\\
                       \sqrt{at}\,H\end{pmatrix} .
$$
The last two rows are the sum and difference of the sign rows. Rotate the first two environment coordinates on the minus side by a real orthogonal matrix $O$ sending $(\sqrt{1-a_-},\sqrt{a_-})$ to $(\sqrt{1-a_+},\sqrt{a_+})$ with $\|O-I\|\le C\delta$, using the identity on the third row. For $S_+=S(a_+)$ and $S_-=(O\oplus1) S(a_-)$ the norm of $S_+-S_-$ is at most $C\sqrt t\,\delta$. Indeed the contributions with $D$ replaced by $I$ cancel in the first two rows. The remaining coefficients differ by $O(\delta)$ multiplying $D-I$ of norm at most $t$, and in the third row the difference is $O(\sqrt t\,\delta)$.

Importantly, $S_+^*S_-$ is **self-adjoint**. It is a real combination of $I,D,D^2,H^*H$ within this single direction $v$. Consequently
$$
        I-S_+^*S_-=(S_+-S_-)^*(S_+-S_-)/2,
              \qquad \|I-S_+^*S_-\|\le C t\delta^2 .               \tag{Z57}
$$
The block has its own identity mass. Mixing labels of different directions at this step could introduce a commutator.

### Antisymmetric rotation block

For a $C_v$ coefficient put mass $|\alpha|/(\delta\sqrt t)$ on the block. With $\zeta=\operatorname{sgn}(\alpha)\delta\sqrt t/2$, conditionally give the positive rotation weight $(1\pm\zeta)/2$ on the two sides and the negative rotation the remaining weight. The weighted difference is $\alpha C_v$ and the conditional average is the identity channel plus $B_v$. Use the two sign rows multiplied by square roots of the probabilities. Now $S_+^*S_-=\sqrt{1-\zeta^2}\,I$, also giving (Z57)'s norm bound. The extra probability assigned by the factor $1/\sqrt t$ makes the sign imbalance sufficiently hard to detect. Equation (Z56) pays for that factor.

### Iteration and limit

Start both channels at the identity. At each step take
$$
      Y=-\mathcal E_0(Z)-(\mathcal E_+-\mathcal E_-)(\rho).
$$
Use (Z56) and the blocks above, taking their total mass from the unassigned identity branch. It is at most $C\|Y\|_1/(t\delta)$. Since $\|B_v\|_{1\to1}\le3t$, the average-channel change on $Z$ costs at most $C\|Y\|_1\|Z\|_1/\delta$. Take $K$ large enough that this and the inverse error sum to at most $\|Y\|_1/2$. The total mass required over the iteration is then at most $C\|Z\|_1/(t\delta)\le1/2$ by further increasing $K$. This estimate on the geometric majorant justifies each allocation. All maps converge in trace-class operator norm by absolute summability. The probabilities on each side are at least half their conditional averages on every underlying rotation and identity branch, proving the positive domination in (Z55).

Use disjoint environment coordinates for all blocks with identical square root mass multipliers on the two sides, and the remaining common identity row. The cross operator is the convex combination of the conditional cross operators. Equation (Z57) and the sign-block estimate give (Z55), with $K$ absorbed into the constant. The countable column of all the Kraus rows is an isometry by the total probability one.

## 2. Consequence for any adaptive pilot experiment

Use B7 §§1–2's lower-bound reduction, with $\omega=z\varepsilon$ and $\varepsilon=\min(1,(Pz)^{-1/2})$. The case $z=0$ is immediate by simulating ideal reference operations. The known-law lower bound needs no limitation on pilot inputs. In the hard case of (J4), the small constant in the hypothesized insufficient scene budget can be taken small enough for any prescribed sufficiently small $c_0$ in (Z55). The average state meets the eigenvalue condition in B7 §4. Use the strengthened lemma. The scene difference after the channels is $\mathcal E_0(A+E)$ in (J4) by cancellation. Domination on positive operators transports the purification factor exactly as in B7, so the scene states can be replaced by a common input to the pilot experiment at the same small trace-distance cost as there. Contraction applies to the entire pilot protocol on each side, regardless of its dependence on the scene.

For flagged erasure, split each dilation into an orthogonally flagged transmitted part of amplitude $\sqrt{\eta_0}$ and a lost part of amplitude $\sqrt{1-\eta_0}$ with the same isometric transfer of the input to the environment on both sides. The latter gives the erasure channel after tracing the environment, also for entangled inputs. The new bound on the cross operator minus identity is $C\eta_0 c_0^2 z\varepsilon^2$. Start the adaptive experiments with identical purifications including the common scene. Between calls, common processing can be dilated by the same isometry with fresh inaccessible environments. These operations preserve the inner product. On one call with current unit vectors $\Psi_\pm$, its change is the matrix element between $\Psi_+,\Psi_-$ of the cross operator minus identity, tensored with identity on the memory and prior environments. This has modulus at most the stated operator bound **even when the two probe inputs differ**.

Thus the purified squared distance after $n_0$ calls is at most $C\eta_0 n_0 c_0^2 z\varepsilon^2$. An early stop can be padded with unused calls. In the Poisson version average this squared bound conditionally on the known number of calls. In both cases the resulting trace distance is at most $C c_0\sqrt{Pz}\,\varepsilon\le C c_0$. Taking $c_0$ sufficiently small proves the same testing obstruction as B7. Approximation by densities at fixed budgets holds by contraction as before, since the channels may be held fixed. This proves the theorem.


## 3. A sharp drift requirement on the point responses

**Corollary 33.1. Proved.** Let $\mathcal E$ be the unknown scene rotation channel in the theorem, $\mathcal F$ the channel on references. Both are stable within their own exposures, with independent uses. Assume only the following drift control for the upper bound, writing $p_x=|e_x\rangle\langle e_x|$:
$$
     \sup_{|x|\le\Delta}\|\mathcal E(p_x)-\mathcal F(p_x)\|_1
                              \le b .                             \tag{Z58}
$$
The reference is a channel and need not itself be a mixture of small rotations. Then in one dimension the necessary and sufficient condition up to constants is (J1) with
$$
           \omega=\min(z,b+\sqrt{z/P})                            \tag{Z59}
$$
just as for the replacement experiment. At $P=0$ put $\omega=z$. The lower bound holds even when $\mathcal F$ is itself a mixture under the same almost-sure cap and the drift limit $b$ applies on all inputs including arbitrary idlers. The upper bound uses only in-support point probes. In particular for $z$ sufficiently large compared with $\sqrt m S$, drift larger than a sufficiently large constant times $\sqrt m S$ precludes the fixed accuracy no matter how many photons of either type are available. A sufficiently small constant times that scale is tolerable with adequate resources. These are worst-case conclusions from a known upper bound on drift. The instrument in a particular laboratory can be more informative.

### Necessity

The proof for stable instruments applies when $b<\omega/2$. Indeed in this case $P\omega^2/z\le4$ so Section 2 applies with $\varepsilon=\omega/z$, with a changed absolute constant. Otherwise give both alternatives the same reference channel $\mathcal E_0$ of Section 1. To check the drift budget note that
$$
     \|(\mathcal E_+-\mathcal E_-)\otimes I_{\rm idler}\|_{1\to1}
                        \le C\|Z\|_1 .                            \tag{Z60}
$$
The bounds on $B_v,C_v$ in B7 §4.1 hold also after tensoring with an arbitrary identity by the same expansion. Apply these bounds and (Z56) to each step and sum over the residuals. This proves (Z60). Thus the cost in the drift constraint is at most $C c_0\omega\le b$ for sufficiently small $c_0$. In this case every reference experiment agrees exactly under the two hypotheses after replacing the scene by the common input. The calibrated obstruction and the reduction of B7 §2 are unchanged.

### Sufficiency for $z<e^{-0.999L}$

Use B9 with (Z59), including $y=z+N\omega^2$ in place of the former $y$. Define $\alpha=\min(\sqrt z,P^{-1/2})$ as in B9. The estimates of B9 §1 still hold because $\alpha^2\le\omega$, and $v=\sqrt{z/N}+\omega+e^{-1.004L}$ uses the new $\omega$. The preliminary estimation and (J15)–(J18) are scene calculations, with (J18)'s right-hand measurement mean still referring to $\mathcal E$. When $\omega=z$ omit the pilots. The bias calculation in B9 §4 with $\sqrt z$ is then required even if $P$ is large. In that case one must set **$\alpha=\sqrt z$** for the B10 objective, i.e. set available $P$ to zero in the implementation. This leaves $\omega=z$, $\alpha^2\le\omega$ and all the estimates of B9 §1 unchanged.

When $\omega<z$ we have $Pz>1$, $b\le z$ and $\alpha=1/\sqrt P$. On an actual point pilot $\phi=e_x$, the bias change in (J18) for the statistic $B_\phi$ is at most $3b\|K\|$ by (Z58). Its root second moment increases by at most $3\sqrt b\|K\|$ by applying the same argument to $B_\phi^2$. Thus the two added costs sum to at most $C(b+\sqrt{z/P})\|K\|=C\omega\|K\|$ after calibration averaging. This is included in $v\|K\|$ of B9. The proof of (J13) follows with only a constant change.

### Sufficiency for $z\ge e^{-0.999L}$

In this range (J1) requires both $N,P$ at least a sufficiently large constant times $z/(mS^2)$ in the sufficiency assertion, and
$$
                   b\le c\sqrt m S ,
$$
where $c$ can be made as small as necessary by increasing that constant in (J1). This follows from $d_y\le l$ and $z/(\sqrt m S)\to\infty$. Use batches of size $M=C_0 z/(m S^2)$ as in B11, fixing $C_0$ large first, then making $b\le\sqrt{z/M}$ by the sufficiency constant. In particular $b\le z$. A point-probe probability changes by at most $b$ between the two channels, and its actual standard deviation as a binary outcome is at most the square root of its probability under $\mathcal E$ plus $\sqrt b$. Therefore in B8 §1 the deterministic discrepancy is at most $\sqrt z/\sqrt M$ before interpolation. It is absorbed in the error bound there, including its polynomial multiplier. All occurrences of the channel to be estimated can continue to refer to $\mathcal E$. The interpolation error applies to the linear response of that channel at the nodes, with the new data errors. The same reasoning, integrating against $C_i d\nu$ with absolute mass bounded by $\sqrt2$, gives (P2) and the extra estimates immediately after it. The loose power $m^{12}$ there absorbs the fixed factors.

When $z\le e^{-L/2}$ the construction in B8 §2.1 works unchanged, using (J8) with $M$. For $e^{-L/2}<z\le a^{1200}$ use B11 §1. In both cases the final matched reference for $K$ has added bias at most $b\|K\|\le w(K)/\sqrt M$ and root variance still $O(w(K)/\sqrt M)$ by the second-moment calculation above. Thus (J3) and (F1) prove sufficiency by choosing $C_0$ large. For $z>a^{1200}$ B11 §§2–3 use only the preliminary estimates, which still hold for the **scene** channel. In B11 §4 the estimates of $f_r$ and $g_{ri}$ have bias errors $O_d(b)$, since $\|K_r\|$ and $|C_i|$ are bounded. The second moments on reference points are still $O_d(z)$. Thus each rms error remains $O_d(\sqrt{z/M})$ and the bound on $\mathcal R$ there is unchanged. This completes the sufficiency proof.

**A narrower experimental meaning of (Z58).** In this upper bound the drift condition is only used against the stated pilot observables. A trace-norm bound at all the relevant commands suffices even without measuring a complete channel. Verifying such a bound with additional noisy data, or promising stability into the future from past checks, is a separate task.

