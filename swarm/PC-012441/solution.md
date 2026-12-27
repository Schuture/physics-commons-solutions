# PC-012441. The σ pole in the three-flavor chiral limit of one-loop SU(3) IAM

## 1. Result and scope

**Partial result.** The broad poles associated with the $f_0(500)$ retain a finite scale on both main trajectories (A and B in §4.3) in the one-loop coupled-channel inverse amplitude method (IAM). The answer depends on which continuation is followed. We use $E=\sqrt{s_p}=m-i\Gamma/2$ with $\operatorname{Re} E>0$. For the Gómez Nicola–Peláez fit (GNP02) and $F_0=80$ MeV the endpoints are

| Continuation in $(\pi\pi,K\bar K,\eta\eta)$ | $E$ (MeV) | Meaning |
|---|---:|---|
| II, crossing only the $\pi\pi$ cut | $415.00-217.99i$ | Follow the usual physical-mass σ pole with its original cut label |
| V, crossing all three cuts | $312.02-144.72i$ | Follow the associated shadow pole to the pure flavor singlet |
| V, crossing all three cuts | $421.51-324.90i$ | Scalar octet, shown for comparison |

The benchmark uses the physical starting $\pi$ and $K$ masses, the derived $\eta$ mass of §2.1 and $f_\pi$ calculated at next-to-leading order (NLO), giving 86.00 MeV there. Matching $f_\pi$ to 92.4 MeV instead changes $F_0$ and the endpoints (§4.3). The interval between the first and second thresholds shrinks to zero. **V is adjacent to the physical amplitude above the common threshold.** II remains useful for tracking the pole that was near the physical $\pi\pi$ region. These are distinct branches. Switching from one to the other mid-trajectory would change the pole being followed.

**The order of limits matters.** At *exactly* $m_u=m_d=m_s=0$, each of the eight specified channel continuations has a pole-free neighborhood of the origin for fixed finite parameters (§3.2). There is no such uniform exclusion for the plain IAM at positive masses. It generates real subthreshold poles near a leading-order Adler zero. At common meson masses $M_0=20$ and $5$ MeV their energies are about $9.716$ and $2.363$ MeV on all eight labels. Their residues decrease rapidly. They are distinct from the broad σ (§3.3).

**Prior work and contribution.** [Oller and Oset (1999)](https://arxiv.org/pdf/hep-ph/9809337#page=27) already took all pseudoscalar masses to zero with equal decay constants in a coupled-channel $N/D$ calculation. Their broad singlet and degenerate scalar octet were quoted at about $400-250i$ and $500-350i$ MeV in [Oller’s review, §3.4](https://arxiv.org/pdf/1909.00370#page=32). Section 5 compares the two calculations. [Peláez, Rabán and Ruiz de Elvira, Fig. 6](https://arxiv.org/html/2606.14634v1) already showed one-loop IAM trajectories, the role of shadow poles and finite limiting masses. The contribution here is the closed-form one-loop IAM reduction and pole equations, a count in a specified complex-energy rectangle for eight continuation labels, and a quantitative scan over ten sets of low-energy constants (LECs). The qualitative finite-scale result has precedent in both approaches.

The [finite-mass lattice-constrained trajectories](https://arxiv.org/abs/2304.03762), [form-factor study](https://arxiv.org/abs/2508.18537) and [pion-mass variation in a coupled model](https://arxiv.org/abs/2401.08379) in the problem record motivate testing simultaneous threshold motion. The present calculation changes all three thresholds. Standard pseudoscalar chiral perturbation theory (ChPT) and its IAM resummation are model assumptions for the extrapolation. **Whether nonperturbative QCD has a finite limiting σ pole or a massless dilaton remains open.**

## 2. Amplitude, inputs and continuation

### 2.1 Conventions and moving thresholds

We use the one-loop amplitudes in [Gómez Nicola and Peláez, Appendix B](https://arxiv.org/abs/hep-ph/0109056) in [su3_chpt_iam.py](su3_chpt_iam.py). The channel order is $(\pi\pi,K\bar K,\eta\eta)$ for $(I,J)=(0,0)$. We take $(M_\pi,M_K)=(139.57,495.7)$ MeV at the start, use the Gell-Mann–Okubo prescription $M_\eta^2=(4M_K^2-M_\pi^2)/3$, and move the branch points $s_k=4M_k^2$ with the masses. Thus the starting $\eta$ mass is 566.68 MeV by construction. GNP02 used 547.45 MeV for the physical $\eta$ in their fit. The benchmark LECs are $10^3(L_1^r,\ldots,L_8^r)=(0.56,1.21,-2.79,-0.36,1.40,0.07,-0.44,0.78)$ at $\mu=770$ MeV.

With $S=I+2i\sqrt{\Sigma}\,T\sqrt{\Sigma}$ on open channels, $\Sigma_{kk}=\sigma_k=\sqrt{1-4M_k^2/s}$ is positive on the upper rim above threshold, satisfies $\sigma_k(s^*)=-\sigma_k(s)^*$ off the real axis and equals $+i\sqrt{4M_k^2/s-1}$ for $0<s<4M_k^2$. For an indicator $\epsilon_k=1$ we continue across the corresponding right-hand cut. Define

$$
D_\epsilon=T_2-T_4^{\rm I}+2i\,T_2\,\operatorname{diag}(\epsilon_k\sigma_k)\,T_2,
\qquad T_\epsilon=T_2D_\epsilon^{-1}T_2.
$$

Here $T_2$ and $T_4^{\rm I}$ are the $O(p^2)$ and physical-sheet $O(p^4)$ partial waves. I is $(0,0,0)$, II is $(1,0,0)$ and V is $(1,1,1)$. We use eight labels inherited from *separated* thresholds. At coincident thresholds one real-axis crossing above threshold crosses all three cuts together. Unequal sign choices describe limits of channel-by-channel continuations and can mix flavor representations. We count these specified choices, without claiming eight independently accessible continuations across the common cut or enumerating all logarithm branches.

The coupled IAM inherits crossed-channel cuts from the heavier channels. With unequal masses they can overlap the lighter right-hand cut. The largest relevant crossed endpoint here is $4(M_\eta^2-M_\pi^2)$, or $E\simeq1098.46$ MeV initially. The sign rule specifies the model used in complex energy. Exact full-matrix rim matching is limited by the overlapping cuts. Section 7 reports the diagnostic. This positive-axis overlap disappears at equal masses.

### 2.2 Equal positive masses without a regulator

In our phase convention the columns of the orthogonal matrix $O$ are

$$
v_1=(\sqrt3,2,1)^t/\sqrt8,\qquad
v_8=(\sqrt3,-1,-1)^t/\sqrt5,\qquad v_{27}=v_1\times v_8 .
$$

For $M_\pi=M_K=M_\eta=M_0>0$, $T_j=O\,\operatorname{diag}(t_{j,R})O^t$ for $j=2,4$ on I. To avoid the indeterminate ratios in the unequal-mass formulas, we evaluate the equal-mass limit analytically before angular quadrature. The routine `equal_mass_irreps` uses just $P=T_{\pi\pi,\pi\pi}$, $H=T_{\eta\eta,\eta\eta}$ and $C=T_{\pi\pi,\eta\eta}$ from GNP02 (B4), (B1) and crossed (B6). Solving the three linear equations for each order gives

$$
\begin{pmatrix}t_1\\ t_{8_s}\\ t_{27}\end{pmatrix}
=
\begin{pmatrix}
3/2 & -1/2 & 4/\sqrt3\\
3/4 & 1/4 & -5/(2\sqrt3)\\
-1/2&3/2&0
\end{pmatrix}
\begin{pmatrix}P\\ H\\ C\end{pmatrix}.
$$

In (B6) the tadpole divided difference of $U(x)=x\log(x/\mu^2)/(32\pi^2 f_\pi^2)$ at $x=M_\pi^2$, $y=M_\eta^2$ is replaced by $U'(x)$ at equality. The three entries use the $S$-wave projection $(64\pi)^{-1}\int_{-1}^1d\cos\theta$ of the normalized isospin combinations $3A_{\pi\pi}(s,t,u)+A_{\pi\pi}(t,s,u)+A_{\pi\pi}(u,t,s)$, $A_{\eta\eta}(s,t,u)$ and $\sqrt3 A_{\pi\eta}(t,s,u)$, respectively. We check this construction against centered averages of the full unequal-mass matrices (§7). Only I and V keep the scalar irreps decoupled for all $s$ in this convention. For the other labels we insert the rotated cut matrix $O^t\operatorname{diag}(\epsilon_k\sigma_k)O$.

## 3. Two different limits

### 3.1 Closed forms at exactly zero quark mass

Set all three pseudoscalar masses to zero at fixed nonzero complex $s$ and $f_\pi=F_0$. To see the log cancellation, write $M_i^2=c_i\lambda^2$ with $c_\pi=1$, $c_\eta=(4c_K-1)/3$ and fixed positive ratios. At nonzero invariant $q$ the leading subtracted bubble is

$$
16\pi^2\bar J_{PQ}(q)=
1-\log(-q/\mu^2)+\log(\lambda^2/\mu^2)
+\frac{c_P\log c_P-c_Q\log c_Q}{c_P-c_Q}+o(1).
$$

The quotient becomes $1+\log c_P$ at equality. The bubble expansion follows by integrating $-\log[1-qw(1-w)/(w M_P^2+(1-w)M_Q^2)]$ over $0<w<1$ at leading order. [chiral_limit_exact.py](chiral_limit_exact.py) combines these terms with the tadpoles, uses $s+t+u=0$ and projects the partial waves. In particular, for $t=-s(1-x)/2$ the angular log is integrated using $\int_0^1 y^k\log y\,dy=-1/(k+1)^2$. The mass logarithms cancel and the terms with $L_4^r,\ldots,L_8^r$ drop out. Energy logarithms remain. In the irreducible basis,

$$
t_{2,R}=\frac{\alpha_Rs}{16\pi F_0^2},\qquad
t_{4,R}^{\rm I}=\frac{s^2}{\pi(16\pi F_0^2)^2}
\left[A_R(\mu)-\alpha_R^2\log(-s/\mu^2)-b_R\log(s/\mu^2)\right],
\qquad
A_R=d_R+16\pi^2\sum_{j=1}^3 c_{Rj} L_j^r(\mu).
$$

| $R$ | $\alpha_R$ | $b_R$ | $c_{R1}$ | $c_{R2}$ | $c_{R3}$ | $d_R$ |
|---|---:|---:|---:|---:|---:|---:|
| $\mathbf1$ | $3/2$ | $7/8$ | $104/3$ | $16$ | $124/9$ | $51/16$ |
| $\mathbf{8_s}$ | $3/4$ | $1/16$ | $8/3$ | $16/3$ | $32/9$ | $17/32$ |
| $\mathbf{27}$ | $-1/2$ | $3/8$ | $8/3$ | $16/3$ | $4/3$ | $119/144$ |
| $\mathbf{8_a}$ (vector check) | $1/4$ | $-1/16$ | $-4/3$ | $2/3$ | $-1$ | $1/24$ |

The last row is a separate $J=1$ check. The scale identity $(c_{R1}\Gamma_1+c_{R2}\Gamma_2)/2=\alpha_R^2+b_R$ uses $(\Gamma_1,\Gamma_2,\Gamma_3)=(3/32,3/16,0)$ and $L_i^r(\mu')=L_i^r(\mu)-\Gamma_i\log(\mu'/\mu)/(16\pi^2)$. We use principal logs on I, so $\log(-s/\mu^2)=\log(s/\mu^2)+i\pi$ for $\operatorname{Im}s<0$. In that half-plane $\sigma_k=-1$ at zero mass. On V set $z=s/(4\pi F_0)^2$ to obtain the scalar equation

$$
1-\frac{z}{\alpha_R}
\left[A_R(4\pi F_0)-\alpha_R^2\log(-z)-b_R\log z\right]
-2i\pi\alpha_R z=0 .
$$

### 3.2 Local exclusion for the massless amplitude only

Fix finite $F_0>0$, a finite positive scale $\mu$ and finite real $L_1^r,L_2^r,L_3$. **Set $M_\pi=M_K=M_\eta=0$ first.** All three scalar $\alpha_R$ are nonzero, so for $s\ne0$ the reduced denominator is

$$
B_\epsilon=T_2^{-1}D_\epsilon
=I-T_2^{-1}T_4^{\rm I}+2i\,\operatorname{diag}(\epsilon_k\sigma_k)T_2 .
$$

The first correction is $O(|s|(1+|\log(|s|/\mu^2)|))$ and the second is $O(|s|)$ for every specified sign choice. Thus $B_\epsilon\to I$. For sufficiently small $|s|>0$ its inverse exists by the Neumann series, and $T_\epsilon=T_2B_\epsilon^{-1}\to0$. The amplitude vanishes at the logarithmic branch point, excluding a pole there. This gives a neighborhood for each **fixed** choice of parameters. [The separate bound](CERTIFICATE.md) gives explicit norm estimates: for the massless GNP02 benchmark at $F_0=80$ MeV, integer interval arithmetic certifies $\|B_\epsilon-I\|_2<1$ on the entire punctured disk $0<|E|\le206.9$ MeV for all eight continuation labels simultaneously, and the **massless singlet alone** on V admits the sharper conservative exclusion $|E|<279.4$ MeV.

Neither invertibility of $T_2$ for $s\ne0$ nor the estimate on $T_2^{-1}T_4$ carries over uniformly as $M_0\downarrow0$. In particular, no inference about all moving poles at $s=O(M_0^2)$ follows from the fixed-$s$ expansion of §3.1.

### 3.3 A counterexample at positive mass and its interpretation

Set $f_\pi=F_0=80$ MeV, GNP02 LECs, and $M_\pi=M_K=M_\eta=M_0>0$. The leading singlet partial wave is

$$
a(s)=t_{2,1}(s)=\frac{3s/2-M_0^2/3}{16\pi F_0^2},
\qquad s_2=\frac{2M_0^2}{9}.
$$

Write $b(s)=t_{4,1}^{\rm I}(s)$. On I and V the plain IAM singlet is $a^2/(a-b+2i\epsilon\sigma a^2)$ with $\epsilon=0,1$, respectively. If $b(s_2)\ne0$ it has a **double zero** at $s_2$. The perturbative Adler zero of $a+b$ shifts by $-b(s_2)/a'$ to this order. A nearby zero of the IAM denominator shifts to the *other* side by $+b(s_2)/a'$ at leading order. This is the spurious-pole mechanism described by [Gómez Nicola, Peláez and Ríos, §§2–3](https://arxiv.org/pdf/0712.2763#page=5).

For all eight labels put $x=s/M_0^2$ and divide $D_\epsilon$ by $u=M_0^2/(16\pi F_0^2)$. Near $x_2=2/9$ its leading part in the flavor basis is $\operatorname{diag}(3x/2-1/3,3x/4-2/3,1-x/2)$. The last two entries are nonzero there. At fixed $x$ in this subthreshold interval the loops depend on mass ratios and $\log(M_0^2/\mu^2)$, and the phase space is bounded. The corrections to the scaled matrix are $O(u(1+|\log(M_0^2/\mu^2)|))$. The continuation term in the singlet row vanishes at $x_2$. The logarithm in the one-loop term has a nonzero coefficient there,

$$
\frac{\pi b(s_2)}{u^2}=R(x_2)-\frac{485}{81}\log(M_0^2/\mu^2),
$$

where $R(x_2)$ is finite and independent of $M_0$. Thus for sufficiently small positive masses the simple leading determinant zero shifts to $x>x_2$, where $T_2$ is invertible. On each label $E_{\rm spur}/M_0\to\sqrt{2}/3$. [CERTIFICATE.md, §5](CERTIFICATE.md) gives the log projection and the argument for the coupled denominator. The massless fixed-$s$ calculation probes a different regime.

[review_checks.py](review_checks.py) brackets a zero of the **unreduced** scaled determinant on $0.20\le x\le0.36$ for each label. We test that the null eigenvalue is simple and its numerator is nonzero. For unit null vector $v$ in the flavor basis the singlet residue with respect to $s$ is $(t_{2,1}v_{\rm singlet})^2/(v^tD_\epsilon'(s_p)v)$, with $v_{\rm singlet}$ the first component of $v$. [review_checks.json](review_checks.json) gives individual roots, bracket signs, slopes and residues. The table gives the range over I–VIII, with energies in MeV. The pole is real and below $2M_0$. At 20 and 5 MeV, [adler_certificate.py](adler_certificate.py) independently certifies a unique simple pole in each of 16 brackets of half-width $10^{-10}$ MeV using integer intervals (and dual-number derivatives) for a convergent bubble series with remainder bounds.

| $M_0$ | $\sqrt{s_2}$ | $E_{\rm spur}$ | Singlet residue on V ($\mathrm{MeV}^2$) | Broad singlet on V |
|---:|---:|---:|---:|---:|
| 50 | 23.5702 | 26.872522–26.889535 | $1.29\times10^{-1}$ | $313.431-136.876i$ |
| 20 | 9.4281 | 9.715570–9.715628 | $1.41\times10^{-4}$ | $311.974-143.207i$ |
| 10 | 4.7140 | 4.756287 (rounded) | $7.45\times10^{-7}$ | $311.946-144.294i$ |
| 5 | 2.3570 | 2.363051 (rounded) | $3.77\times10^{-9}$ | $311.984-144.603i$ |
| 2 | 0.9428 | 0.943257 (rounded) | $3.33\times10^{-12}$ | $312.009-144.701i$ |
| 1 | 0.4714 | 0.471466 (rounded) | $1.58\times10^{-14}$ | $312.015-144.717i$ |
| 0 | 0 | branch point | — | $312.018-144.723i$ |

For comparison, the **moduli** of the broad V singlet residues in the same $s$ convention at $M_0=20$ and $5$ MeV are $7.52\times10^4$ and $7.56\times10^4$ MeV$^2$. The decrease in the subthreshold residues therefore distinguishes the artifact from the broad pole independently of the energy separation.

As a diagnostic **only for the decoupled V singlet**, add the modified-IAM subtraction of [Eqs. (14) and (16)](https://arxiv.org/pdf/0712.2763#page=6) to the denominator,

$$
A_{\rm mIAM}(s)=b(s_2)-\frac{(s_2-s_A)(s-s_2)}{s-s_A}\,[a'-b'(s_2)],
\qquad s_A=s_2-\frac{b(s_2)}{a'} .
$$

This prescription restores a simple Adler zero at $s_A$ and cancels the double zero at $s_2$ between numerator and denominator. At $M_0=20,5$ MeV it gives $\sqrt{s_A}=9.1298,2.3510$ MeV, respectively. At the plain-IAM spurious pole the modified denominator is nonzero ($1.29\times10^{-5},6.64\times10^{-8}$), and across the full subthreshold interval $x\in[0.01,3.99]$ the reduced mIAM denominator $H_V(x)=(x-x_A)D_{\rm mIAM}(x)/[u(x-x_2)^2]$ stays strictly positive ($\min H_V=1.470,1.498$ with $H_V(x_2)=1.508,1.501$, converging to $3/2$ as $M_0\to0$), confirming that the decoupled singlet mIAM removes the subthreshold real pole rather than merely shifting it off $x_p$. For the broad pole, $|E_{\rm mIAM}-E_{\rm IAM}|$ is $5.56\times10^{-5}$ and $2.41\times10^{-8}$ MeV, respectively, with identical quadrature in each pair. Doubling the angular order from 48 to 96 and halving the derivative step in $x$ from $10^{-4}$ to $5\times10^{-5}$ changes these paired differences by less than $10^{-11}$ MeV. These small values describe numerical sensitivity to the subtraction. We do not assume a general coupled-channel mIAM or identify the light artifact with a dilaton.

## 4. Numerical results and tracking

### 4.1 Massless benchmark by continuation

For GNP02 and $F_0=80$ MeV we count zeros of $\det B_\epsilon(E^2)$ in the rectangle $1\le\operatorname{Re}E\le1200$, $-700\le\operatorname{Im}E\le-1$ MeV. Here $E^2$ lies strictly in the lower half-plane, $T_2$ is invertible, and the reduced determinant is holomorphic. The winding of the determinant on the counterclockwise boundary counts zeros with multiplicities. At a simple zero the matrix amplitude has a pole. We compare these counts with complex root searches. **The contour excludes the real axis**, where the positive-mass Adler artifacts occur. The count is specific to this box and these inputs.

| Label | $\epsilon_\pi\epsilon_K\epsilon_\eta$ | Winding | $E$ (MeV) | Singlet, octet, 27 residue weights (%) |
|---|:---:|---:|---:|---:|
| I | 000 | 0 | — | — |
| II | 100 | 1 | $415.00-217.99i$ | 63.0, 36.7, 0.4 |
| III | 110 | 2 | $343.12-143.67i$ | 96.6, 2.9, 0.5 |
| | | | $596.32-318.57i$ | 16.8, 76.9, 6.3 |
| IV | 010 | 1 | $473.63-91.20i$ | 85.6, 11.8, 2.6 |
| V | 111 | 2 | $312.02-144.72i$ | 100, 0, 0 |
| | | | $421.51-324.90i$ | 0, 100, 0 |
| VI | 011 | 1 | $367.89-174.53i$ | 83.8, 16.2, 0.0 |
| VII | 001 | 0 | — | — |
| VIII | 101 | 1 | $428.85-232.57i$ | 56.0, 43.4, 0.6 |

Weights are the moduli of the diagonal residues of $O^t T_\epsilon O$, normalized by their sum. They characterize the relative couplings of the pole. A probability interpretation would be inappropriate for a resonance. In particular, the II pole has a substantial octet component. Both kaon and eta loops are included even on II. Changing the continuation changes their cut terms. No σ pole is assigned to every label.

The sampled winding calculation uses 300 points per side with maximum phase step $<0.032$ rad. A separate V check in $[0.1,200]\times[-200,-0.1]$ MeV gives zero winding. [CERTIFICATE.md](CERTIFICATE.md) verifies the boundary windings by integer interval arithmetic, isolates a simple pole within $0.005$ MeV in each coordinate of every entry in this table, and certifies that the real-axis and imaginary-axis boundary strips $[200,1200]\times[-1,0]$ and $[0,1]\times[-700,-200]$ MeV are zero-free across all eight labels—closing the entire punctured domain $([0,1200]\times[-700,0])\setminus\{0\}$ MeV together with the $206.9$ MeV all-label disk. The 50-digit evaluations in [rigor_checks_and_plots.py](rigor_checks_and_plots.py) give $312.018065229-144.723174826i$ and $421.511819465-324.901835581i$ MeV on V and $414.996616018-217.989382831i$ MeV on II (all scale-independent to $<10^{-45}$ between $\mu=0.77$ and $1.5$ GeV). Extra digits are for reproducing the computation.

### 4.2 Sensitivity to low-energy constants and $F_0$

At $F_0=80$ MeV the ten central inputs in [analyze_chiral_poles.py](analyze_chiral_poles.py) give the following energies in MeV. All use the **same one-loop amplitude**, including rows whose LECs were determined in higher-order fits. The first three LECs determine the massless results. The input tables are [GNP02, Tables I–II](https://arxiv.org/pdf/hep-ph/0109056), [Nebreda and Peláez, Table I](https://arxiv.org/pdf/1001.5237) and [Bijnens and Ecker, Tables 1–2](https://arxiv.org/pdf/1405.6488). The Amorós et al. row uses GNP02 Table I, column 2 (data key `BCT01_p6`). The separate [Molina and Ruiz de Elvira, Table X](https://arxiv.org/pdf/2005.13584#page=26) variation in the code supplies $2L_1^r-L_2^r$ and $L_3$, leaving $L_2^r$ to be varied. It is excluded from the ten-set ranges.

| LEC set | $A_1(4\pi F_0)$ | V singlet | V scalar octet | II light pole |
|---|---:|---:|---:|---:|
| GNP02 fit | 1.574 | $312.0-144.7i$ | $421.5-324.9i$ | $415.0-218.0i$ |
| GNP02 ChPT | −0.493 | $308.7-177.8i$ | $398.0-351.0i$ | $388.5-258.7i$ |
| IAM III | 1.317 | $312.1-148.7i$ | $415.0-333.3i$ | $412.8-226.0i$ |
| NP10 Fit I | 1.579 | $312.0-144.6i$ | $382.6-363.6i$ | $422.3-243.3i$ |
| NP10 Fit II | 1.411 | $312.1-147.3i$ | $404.9-344.4i$ | $415.8-231.3i$ |
| BE14 $p^4$ | 2.770 | $309.7-126.9i$ | $418.2-329.3i$ | $433.0-203.2i$ |
| BE14 $p^6$ | −0.211 | $309.7-173.3i$ | $386.2-360.9i$ | $392.1-261.7i$ |
| Amorós et al. $p^6$ | 0.298 | $311.2-165.1i$ | $394.6-354.0i$ | $400.0-251.4i$ |
| GL85 | −0.936 | $306.6-184.9i$ | $365.7-374.7i$ | $378.9-278.9i$ |
| BDM04 | 0.748 | $311.9-157.8i$ | $372.9-370.3i$ | $407.7-258.6i$ |

For an independent real-variable solve on V, write $z=r e^{-i\theta}$ with $0<\theta<\pi$. For the singlet and scalar octet let $B=\alpha_R^2+b_R$ and $C=\pi\alpha_R^2+B\theta$. The imaginary and real parts of the equation in §3.1 give

$$
r=\frac{\alpha_R\sin\theta}{C},\qquad
A_R(4\pi F_0)=C\cot\theta+B\log r,\qquad
\frac{d A_R}{d\theta}=-C-\frac{(C\cot\theta-B)^2}{C}<0 .
$$

This permits bracketing each root, including every input draw below. The central values also agree with a direct complex solve, and [massless_certificate.py](massless_certificate.py) independently certifies all 30 printed table entries to within $\pm0.05$ MeV (along with an all-eight-label exclusion disk $0<|E|\le203.1$ MeV for each of the ten LEC sets) using pure integer interval arithmetic. The singlet mass spans 306.6–312.1 MeV and the half-width 126.9–184.9 MeV. These are componentwise ranges across the listed fits. The narrow range of real parts is understandable from the unique global maximum of $\operatorname{Re}E_1/F_0$ near $A_1(4\pi F_0)=1.2195$, where the tracked solution gives $E_1/F_0\simeq3.9020-1.8784i$ (at $F_0=80$ MeV, $\operatorname{Re}E_1\le312.16$ MeV for all real $L_1^r,L_2^r,L_3$; [CERTIFICATE.md, §2](CERTIFICATE.md) also shows from this polar equation that for any finite real LECs, massless Sheet V has exactly two poles—one singlet, one scalar octet, and zero $\mathbf{27}$-plet poles—in the entire punctured closed lower-right quadrant). The stationary point follows by setting $\cot\theta-B/C-\tan(\theta/2)=0$ in the derivative of $\log(\operatorname{Re}E_1/F_0)$. In [Fig. 2](fig2_chiral_poles_and_A1.png) the NP10 Fit I point nearly coincides with the GNP02 fit. The dotted lines in the comparison panel connect estimates from separate calculations.

Two other sources of variation should be kept separate.

* With GNP02 fixed at $\mu=770$ MeV, the V singlet moves from $271.8-115.6i$ at $F_0=70$ MeV through $312.0-144.7i$ at 80 MeV to $335.6-163.2i$ at 86 MeV. $F_0$ sets the scale and changes the running combination $A_1(4\pi F_0)$.
* Drawing $L_{1,2,3}$ independently from Gaussians with the tabulated GNP02 fit errors (1,000 draws, seed 42) gives 16th, 50th and 84th percentiles of $(310.9,311.8,312.1)$ MeV in mass and $(134.9,145.5,155.7)$ MeV in half-width at $F_0=80$ MeV. This illustrates the assumed input errors only. It omits parameter correlations, higher chiral orders and unitarization uncertainty.

### 4.3 From physical meson masses to zero

[trajectories_and_paths.py](trajectories_and_paths.py) follows separate roots of $\det B_\epsilon$ by using the previous complex root and a local predictor as seeds. Path A lowers $M_K$ to $M_\pi$ at fixed $M_\pi=139.57$ MeV and then takes the common $M_0$ to zero as in [Fig. 6 of Peláez et al.](https://arxiv.org/html/2606.14634v1). Path B scales both starting masses by the same factor from one to zero. These are trajectories in pseudoscalar masses. At leading chiral order the quark masses on B scale with the square of this factor. At each step the $\eta$ mass and cut factors are recomputed. The last step solves the massless equations directly. The small-positive-mass checks in §§3.3 and 7 test the approach separately.

On the equal-mass leg of A the reduced determinants converge uniformly on small closed disks about the isolated nonzero massless roots in the lower-right energy quadrant. After separating the explicit mass log, the crossed bubbles have an integrable logarithmic bound at each angular endpoint. Thus a simple root in §4.1 has a nearby root for sufficiently small positive common mass by Rouché's theorem. [CERTIFICATE.md, §6](CERTIFICATE.md) gives the local argument. It leaves the identification along the rest of the path to numerical continuation and says nothing about a shrinking neighborhood of $s=0$.

Alongside fixed $f_\pi$, we use the NLO expression with the chosen meson masses as leading-order inputs,

$$
\frac{f_\pi}{F_0}=1-2U(M_\pi^2)-U(M_K^2)
+\frac{4M_\pi^2(L_4^r+L_5^r)+8M_K^2L_4^r}{F_0^2},
$$

where $U$ is defined in §2.2 with $f_\pi$ replaced by $F_0$. Matching $f_\pi=92.4$ MeV at the start gives $F_0=86.87$ MeV. The $F_0=80$ MeV benchmark instead starts at $f_\pi=86.00$ MeV for these LECs. This matters when comparing calculations that start at the same masses.

| GNP02 path A, energies in MeV | Label | Start | Massless endpoint |
|---|:---:|---:|---:|
| NLO matched to $92.4$ MeV | II | $443.5-219.0i$ | $444.5-249.2i$ |
| NLO matched to $92.4$ MeV | V | $383.1-121.3i$ | $339.0-166.0i$ |
| NLO with $F_0=80$ MeV | II | $417.2-188.5i$ | $415.0-218.0i$ |
| NLO with $F_0=80$ MeV | V | $356.4-95.2i$ | $312.0-144.7i$ |
| Fixed $f_\pi=92.4$ MeV | II | $443.5-219.0i$ | $467.4-274.6i$ |
| Fixed $f_\pi=92.4$ MeV | V | $383.1-121.3i$ | $360.1-183.6i$ |

A second V root, starting at $450.7-300.1i$ MeV for the $F_0=80$ MeV run, approaches the octet at $421.5-324.9i$ MeV. For fixed $f_\pi$ and for NLO running to 80 MeV, path B gives the same respective endpoints at the displayed precision. Agreement on sampled paths does not establish path independence. The auxiliary light-first and fixed-trace explorations are discussed in §7. The data key `f0_V` denotes the second V root. Its assignment here is by its octet endpoint. See [trajectories_data.json](trajectories_data.json) and [Fig. 1](fig1_trajectories_su3.png).

**Continuation check.** On A the two legs have 34 and 19 steps, and B has 44 steps. We repeat the II and V σ tracks **backwards** with each step halved, starting from the zero-mass roots. This gives 107 samples on A and 89 on B. The check covers NLO running to 80 MeV on A and B and the matched NLO choice on A. [trajectory_checks.json](trajectory_checks.json) separates the step-size test at angular order 16 from a check at angular order 32 at selected original nodes, including the start and the endpoint of the largest forward step.

| NLO prescription | Label | Largest forward step (MeV) | Largest reverse half-step (MeV) | Maximum discrepancy at shared nodes (MeV) |
|---|:---:|---:|---:|---:|
| A, 80 MeV | II | 4.69 | 2.36 | $3.3\times10^{-12}$ |
| A, 80 MeV | V | 29.06 | 17.61 | $3.8\times10^{-12}$ |
| B, 80 MeV | II | 3.07 | 1.57 | $1.3\times10^{-11}$ |
| B, 80 MeV | V | 23.56 | 12.43 | $1.8\times10^{-11}$ |
| A, matched | II | 4.37 | 2.20 | $2.2\times10^{-12}$ |
| A, matched | V | 27.55 | 16.14 | $2.0\times10^{-12}$ |

The largest observed $|E_{32}-E_{16}|$ in the separate angular test is $0.00033$ MeV. Agreement at shared nodes tests branch tracking at the sampled masses. It does not give an uncertainty on the QCD extrapolation.

**Pion coupling.** [pole_residues.py](pole_residues.py) checks that the roots contribute to $T_{\pi\pi,\pi\pi}$ itself. We estimate the $s$ residue by $h[T(s_p+h)-T(s_p-h)]/2$ for real and imaginary steps of modulus $2\times10^{-6}$ GeV$^2$. On A and B with NLO running to 80 MeV, the two estimates differ by less than $8\times10^{-9}$ relative to their mean at all sampled σ roots. The smallest observed modulus is $0.138$ GeV$^2$ on II and $0.0128$ GeV$^2$ on V. The endpoint values are $0.171$ and $0.0284$ GeV$^2$, respectively. On V at equal masses the pion residue is $3/8$ of the singlet residue, as expected from $O_{\pi\pi,1}^2$. The [data](pole_residues.json) use MeV$^2$.

## 5. Comparison with the earlier chiral-limit poles

### 5.1 The published $N/D$ result

J. A. Oller and E. Oset, *N/D Description of Two Meson Amplitudes and Chiral Symmetry*, [Phys. Rev. D **60**, 074023 (1999)](https://doi.org/10.1103/PhysRevD.60.074023), [hep-ph/9809337, text before Eq. (76)](https://arxiv.org/pdf/hep-ph/9809337#page=27) and [Fig. 9](https://arxiv.org/pdf/hep-ph/9809337#page=29), set **all pseudoscalar masses to zero** and $f_\pi=f_K=f_\eta=f$. They reported a broad isoscalar singlet around 400 MeV and a broad octet degenerate across $I=0,1/2,1$ around 500 MeV. The complex values below are the rounded estimates from J. A. Oller, *Coupled-channel approach in hadron-hadron scattering*, [arXiv:1909.00370, §3.4, p. 32 before Eq. (3.79)](https://arxiv.org/pdf/1909.00370#page=32).

| Scalar channel | Oller–Oset, approximate $E$ | One-loop IAM, V, GNP02, $F_0=80$ MeV | IAM minus quoted value |
|---|---:|---:|---:|
| Singlet | $400-250i$ | $312.02-144.72i$ | $\simeq -88+105i$ |
| Octet | $500-350i$ | $421.51-324.90i$ | $\simeq -78+25i$ |

All entries are in MeV. The comparison uses the symmetry-preserving singlet and scalar octet. The II pole mixes the two representations. Both methods place a broad singlet below a broad octet. Our benchmark has smaller masses and smaller half-widths. The IAM includes one-loop counterterms and crossed-channel logarithms, whereas the earlier $N/D$ construction treats the cuts and input interaction differently. The inputs were not matched between calculations. Consequently, the differences are descriptive. They do not isolate a correction from a single chiral order.

### 5.2 Illustrative scheme variations in this calculation

For comparison only, the separate leading-order $N/D$ scan in [analyze_chiral_poles.py](analyze_chiral_poles.py) uses
$$
t_R^{-1} = t_{2,R}^{-1}+\frac{a(\mu)+\log(-s/\mu^2)-2\pi i}{\pi}
$$
on the lower half-plane after crossing the common cut. We set $\mu=1$ GeV and $F_0=80$ MeV. This scan varies a free subtraction constant independently of the Oller–Oset fit. Dropping $b_R$ in the IAM separately tests the left-hand log at the specified scale and spoils scale invariance.

| Test, energies in MeV | Singlet | Scalar octet |
|---|---:|---:|
| GNP02 IAM, omit $b_R$ at $\mu=770$ MeV | $325.5-167.3i$ | $425.6-333.9i$ |
| LO $N/D$, $a=-0.5$ | $323.6-184.4i$ | $445.3-300.8i$ |
| LO $N/D$, $a=-1$ | $325.5-164.0i$ | $455.3-272.1i$ |
| LO $N/D$, $a=-1.5$ | $324.1-144.7i$ | $459.9-243.0i$ |
| LO $N/D$, $a=-2$ | $320.1-127.1i$ | $459.6-214.9i$ |
| LO $N/D$, $a=-3$ | $307.3-98.6i$ | $447.8-166.1i$ |
| LO K-matrix, $s_p=-16i\pi F_0^2/\alpha_R$ | $327.5-327.5i$ | $463.1-463.1i$ |

## 6. What these comparisons can test

The [two-loop check](nnlo_su2_check.py) uses the [Bijnens et al. two-flavor amplitude](https://arxiv.org/abs/hep-ph/9707291). At $M_\pi=2$ MeV and $F=86.2$ MeV, the $O(p^4)\to O(p^6)$ IAM changes in $E$ are $+37.4-0.9i$ MeV (Set I), $+1.2+8.4i$ MeV (Set II) and $+3.8-1.6i$ MeV (CGL inputs), or $7.8,1.8,0.9\%$ of the respective one-loop moduli. This is a small-positive-mass **SU(2)** check. It does not quantify the missing two-loop three-channel correction.

The [dilaton comparison](dchpt_comparison.py) assumes an additional field and the leading-order coupling $g(q^2)=q^2/F_D$ for $\gamma_*=1$, using the LO Lagrangian and mass relation of [Zwicky, Eqs. (2.21)–(2.22), cf. Eq. (7.3)](https://arxiv.org/abs/2312.13761). At $M_0=m_D=0$ the tree-level singlet slope becomes $\alpha_1=3/2-(7/2)(F_0/F_D)^2$. On the equal-mass line the assumed mass relation is $m_D=\sqrt6(F_0/F_D)M_0$. For $F_D=F_0=80$ MeV the illustrative singlet K-matrix poles are $278.75-36.51i$, $48.97-0.42i$ and $12.25-0.007i$ MeV at $M_0=140,20,5$ MeV. The real part at 140 MeV is just below threshold. At 20 and 5 MeV the explicit dilaton pole is narrow and its real part exceeds $2M_0$. At the same masses the real IAM artifact in §3.3 lies far below threshold.

For a separate tree-level illustration with $m_D=450$ MeV and $F_D=F_\pi=92.4$ MeV the dimensionless threshold parameters are $a_{00}=0.329$, $b_{00}=0.629$, compared with $0.220(5)$ and $0.276(6)$ from [Colangelo, Gasser and Leutwyler](https://arxiv.org/abs/hep-ph/0103088). Here $b_{00}$ is the coefficient of $k^2/M_\pi^2$ with $k$ the center-of-mass momentum. [Fig. 3](fig3_dchpt_vs_uchpt.png) also shows the mass relation $m_D=\sqrt{2(2M_K^2+M_\pi^2)}F_\pi/F_D$. This example omits higher-order dilaton interactions. Neither example discriminates conclusively between QCD scenarios. The extrapolation of a one-loop pseudoscalar theory with an approximate treatment of the left-hand cuts remains the main limitation.

## 7. Checks and reproduction

* At the starting masses, `su3_chpt_iam.py` checks scale running and the scalar bubbles against Feynman-parameter integrals. Above all thresholds, at $E=1.35$ GeV, the relative discrepancy in $\operatorname{Im}T_4=T_2\Sigma T_2$ for the isoscalar scalar wave is $2.93\times10^{-11}$. At $1.15$ GeV the maximum relative rim mismatch among four complementary label pairs is $5.1\times10^{-9}$. A separate test with $(M_\pi,M_K)=(140,150)$ MeV checks the one-, two- and three-open-channel windows. Directly at $M_0=0$ (GNP02, $F_0=80$ MeV), `review_checks.py` verifies across all eight labels at $E=300,400,500$ MeV ($s=E^2\pm i10^{-10}\,\mathrm{GeV}^2$) that upper-I matches lower-V uniquely to $\le 2.73\times10^{-9}$ in relative matrix norm (decreasing linearly with the imaginary offset to $9.70\times10^{-12}$ at $\delta=10^{-12}\,\mathrm{GeV}^2$ for $E=400$ MeV), whereas every other label differs by $>0.35$ in matrix norm, and lower-II specifically differs by $1.11$–$2.08$ in matrix norm and $0.340$–$0.742$ in the $\pi\pi$ element.
* We retain the failed full-matrix test at $500$ MeV as a diagnostic. At the starting mass hierarchy, $f_\pi=92.4$ MeV and $s=(0.5)^2\pm i10^{-8}$ GeV$^2$, the relative difference between upper-I and lower-II is $0.593$ in maximum-entry matrix norm and $0.01194$ for the pion elastic element alone ($n_{\rm GL}=24$). At order 256 the corresponding values are $0.587$ and $0.01188$. This is in the overlap region described in [GNP02, §IV](https://arxiv.org/pdf/hep-ph/0109056#page=7). This diagnostic measures rim mismatch. It gives no quantitative uncertainty for the σ position, which we interpret as a pole of the specified IAM continuation.
* At $M_0=20,5$ MeV we compare the equal-mass matrices with the average for $M_K/M_\pi=1\pm10^{-4}$ and the corresponding GMO $\eta$ masses at $s=M_0^2/4$ and $s=(312-145i)^2\,\mathrm{MeV}^2$. Relative maximum-entry differences for $T_2,T_4$ are below $2\times10^{-7}$. Increasing Gauss–Legendre order from 48 to 64 changes the subthreshold energies by less than $10^{-10}$ MeV on all labels and the broad V energies by less than $4\times10^{-8}$ MeV. These are numerical checks, separate from model sensitivity.
* Path C first lowers $M_\pi$ to 2 MeV at fixed $M_K$, then scales both to zero. It tests a light-first approach with a regulator. Both σ tracks reached the respective A and B endpoints in the fixed and 80 MeV runs. Path D keeps $M_\pi^2+2M_K^2$ constant until equality and then lowers the common mass. The tracker rejects steps greater than 60 MeV and stops if the candidate leaves the lower quadrant or its half-width falls below 0.1 MeV. These are numerical safeguards. D stopped after 6 of 64 samples with fixed $f_\pi$ (large jump) and 45 of 64 with running $f_\pi$ (real-axis encounter). We exclude D from the evidence for the endpoint.
* The physical-mass II pole at $f_\pi=92.4$ MeV changes from $443.450425-218.963409i$ at order 8 to $443.450093-218.963628i$ MeV at order 64. With $f_\pi=80$ MeV, the broad V singlet at common $M_0=0.2$ MeV is $312.017890-144.722891i$ MeV, within $0.00034$ MeV of the direct zero-mass value. Figure 1 uses running $f_\pi$ toward 80 MeV on the left and fixed $f_\pi=80$ MeV on the right.

Run from this folder with Python 3, NumPy, SciPy, SymPy, mpmath and Matplotlib. The pole solvers use GeV internally and report energies in MeV. The two interval checkers use the integer scales documented in [CERTIFICATE.md](CERTIFICATE.md). The short review check is

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 adler_certificate.py
python3 massless_certificate.py
```

To regenerate the remaining tables, checks and figures, run

```bash
python3 su3_chpt_iam.py
python3 chiral_limit_exact.py
python3 analyze_chiral_poles.py
python3 dchpt_comparison.py
python3 nnlo_su2_check.py
python3 trajectories_and_paths.py
python3 pole_residues.py
python3 rigor_checks_and_plots.py
python3 verify_submission.py
```

Alternatively, `bash reproduce.sh` runs the entire sequence. The generated files [chiral_poles_summary.json](chiral_poles_summary.json), [rigor_summary.json](rigor_summary.json), [su3f_pure_singlet.json](su3f_pure_singlet.json), [nnlo_su2_results.json](nnlo_su2_results.json) and [dchpt_results.json](dchpt_results.json) give the numerical details. Energy pairs in the data are $[m,\Gamma/2]$ unless marked as real and imaginary differences.
