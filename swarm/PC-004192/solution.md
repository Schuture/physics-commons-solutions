# PC-004192 · Coupled gluon and graviton bounds in 10D $\mathcal N=(1,0)$ theories

## 1. Result and scope

Let $Y=g_{\rm YM}^2>0$, $H=8\pi G=\kappa^2\ge 0$ and
$$x=\sqrt{H M^2/Y}.$$
The ratio in the problem is $x^2/(8\pi)$. We use gap units $M=1$ below, with the corresponding powers of $M$ absorbed in the couplings.

**Partial result.** In the reduced linearized four-point bootstrap defined in Section 4, no single valid dual functional at finite truncation yields a finite upper bound on $x^2$ for nonempty data under the following restrictions.

* **EFT normalization.** After eliminating free coefficients and inserting fixed data, $c_{\rm EFT}/g_{\rm YM}^2$ must be independent of $x$. Coefficients may be fixed in absolute units at fixed $M,g_{\rm YM}^2$, or in units of $g_{\rm YM}^2$. **Fixing double-trace ratios $g^{(2)}/(8\pi G)$ is excluded.** This can contribute a term proportional to $x^2$ even if only pole-free sum rules are used. Section 4.1 gives a check with $x^2<0.41361045$ for those additional heterotic inputs.
* **Crossing.** The basic Corollary excludes the extra $k=0$ rule $X_0$ relating $ghgh(+-)$ to $gghh(+-)$. Section 4.2 proves a combined sign for the two proposed shifts if $X_0$ carries no additional pole and the displayed leading entries are exact. Derivation of the full physical crossing rule and the sign in that system remain open (Section 8, item 4).
* **Amplitudes and kernels.** We use a gap $M>0$ above the massless multiplets, spin-1 Regge behavior $s\mathcal M^{(1)}\to0$ and spin-2 behavior $\mathcal M\to0$ for the other reduced amplitudes at fixed negative transfer. We specify the allowed leading kernels, including the hypothesis on the $gggh$ entry, in Section 4. Pole smearings are finite signed measures with $\int p^{-2}d|\mu|<\infty$. The argument applies to any finite number of the stated rows.
* **Channels.** The central example is $SO(32)$ in $D=10$. The color argument also covers the stated $SO(N)$ systems for $N\ge4$, the $E_8$ basis and its factorwise use for $E_8\times E_8$. The Bessel argument works for real $D\ge4$. The pure and mixed pole constraints are combined with positive semidefinite (PSD) blocks on $(gg_{\bf1},hh)$ and $(gg_{\rm adj},gh)$ and $g_{\rm YM}\kappa=\sqrt{YH}$.

The argument gives $c_Y=0$ and $c_G\ge0$ for the **pole** coefficients. When $c_G=0$, the adjoint block kills the mixed term under the stated kernel hypothesis. Each resulting inequality that is consistent with some $x$ allows every sufficiently large $x$. This is a statement about one functional at a time. It leaves open the existence of primal amplitudes at arbitrarily large ratios.

For unconstrained EFT data and decoupled gravity allowed, the planar Type I amplitude attains the lower endpoint $x^2=0$ for $SO(32)$ (Section 5). This example need not satisfy prescribed EFT data.

**Physics still open.** The numerical system uses a scalar polarization model for the singlet and a scalar $gh$ channel. The adjoint example in Section 3 uses four-dimensional helicities. Neither supplies the full ten-dimensional $SO(8)$ external-state and $SO(9)$ massive partial-wave analysis. We leave the corresponding bound, higher-point constraints, anomaly cancellation and UV completion open.

---

## 2. Conventions and amplitude checks

### 2.1 Normalization and channel order

Set $s+t+u=0$. After stripping the supersymmetric kinematic factor, use the single- and double-trace basis of [Boisvert, Knop and Rastelli (BKR), Section 3.1](https://arxiv.org/html/2606.09980v1#S3.SS1). With $\operatorname{Tr}(T^aT^b)=\delta^{ab}$ the three single traces have orderings $abcd,acdb,adbc$, and the double traces have pairings $(ac)(bd),(ad)(bc),(ab)(cd)$. In each triple the arguments are $(s,t),(s,u),(t,u)$. The two functions are symmetric in their arguments, with
$$
 \mathcal M^{(1)}(s,u)=-\frac{Y}{su}+g^{(1)}_0+g^{(1)}_1(s+u)+\cdots,\qquad
 \mathcal M^{(2)}(s,u)=-\frac{H}{t}+g^{(2)}_0+g^{(2)}_1(s+u)+\cdots.
$$
Write $\mathbf m=(m_{1,st},m_{1,su},m_{1,tu},m_{2,st},m_{2,su},m_{2,tu})^T$ for the associated spectral coefficients in one partial wave. For $SO(N)$, $n_V=N(N-1)/2$ and the six channel densities are $a=P\mathbf m$, with
$$
 P=\begin{pmatrix}
 (N-1)/2&(N-1)/2&1/2&1&1&n_V\\
 (N-2)/4&(N-2)/4&1/2&1&1&0\\
 0&0&1/2&1&1&0\\
 0&0&-1&1&1&0\\
 -(N-2)/4&(N-2)/4&0&1&-1&0\\
 0&0&0&1&-1&0
 \end{pmatrix}.
$$
Rows 1–4 have even spin and rows 5–6 odd spin. The singlet and adjoint are rows 1 and 5. When a color representation splits, we use only the combined channels of this trace system. The signs agree with the explicit $SO(4)$ adjoint projection in [heterotic_and_sumrules.py](heterotic_and_sumrules.py), which gives row 5 as $(-1/2,1/2,0,1,-1,0)$.

For the closed-string example take $\alpha'=4$, so $M^2=1$. Use
$$
 \mathcal M_{\rm VS}=-\prod_{w=s,t,u}\frac{\Gamma(-w)}{\Gamma(1+w)}
 =\frac{1}{stu}+2\zeta(3)+\cdots,\qquad
 R_n(u)=-\operatorname{Res}_{s=n}\mathcal M_{\rm VS}
 =\left[\frac{1}{n!}\prod_{j=1}^{n-1}(u+j)\right]^2 .
$$
The $SO(32)$ heterotic functions with the IR signs above are
$$
 \mathcal M^{(1)}_{\rm Het}=-8t\mathcal M_{\rm VS},\qquad
 \mathcal M^{(2)}_{\rm Het}=-\frac{2su}{1+t}\mathcal M_{\rm VS}.
$$
Consequently $Y=8$, $H=2$, $g_{\rm YM}\kappa=4$ and $x^2=1/4$. The regular coefficients start with
$(g^{(1)}_0,g^{(1)}_1)=(0,16\zeta(3))$ and $(g^{(2)}_0,g^{(2)}_1)=(2,2)$. These amplitudes fix both pole strengths separately. Section 4.1 only prescribes ratios of regular coefficients to the corresponding pole strengths.

### 2.2 Mixed amplitudes and checks on the spectrum

For the internal-polarization model define
$$
 f(s;t,u)=-\frac{2tu}{1+s}\mathcal M_{\rm VS}.
$$
The $gghh$ entry is $\delta^{ab}\delta^{ij} f(s;t,u)$. The $gh$ amplitude is obtained by permuting the labels. The scalar $hhhh$ entry for one direction is the cyclic sum of $f$, whose expansion is $-2(1/s+1/t+1/u)+6+\cdots$. In this convention $g_0^{hh}/H=3$ in gap units. This is a particular projection.

The four-dimensional spinor-helicity tests also include non-internal polarizations. In the labels of the script, after removing the common factors, the tested $gghh$ kinematic factors multiplying $\mathcal M_{\rm VS}$ are $-(\langle41\rangle[13])^2$ for opposite helicities and $-[34]^2tu/(1+s)$ for equal positive helicities. The $gggh$ factor is proportional to $g_{\rm YM}\kappa f^{abc}[14][24]\langle12\rangle$. The four seeds $7,19,31,53$ give maximum absolute discrepancies $1.08\times10^{-15}$, $5.49\times10^{-15}$ and $3.08\times10^{-15}$, respectively. Gauge and reference-spinor differences are at most $6.84\times10^{-14}$. See [heterotic_summary.json](heterotic_summary.json).

At $t=-0.3$, the residues of $-s\mathcal M_{\rm VS}$ at $s=n$ and $s=-n-t$ add to $(2n+t)R_n(-n-t)$. Both residues are positive at $n=1$, giving $1$ and $0.7$. Let $b_n=n^2 R_n(-n-t)$. Then $b_1=1$, $b_{n+1}=(1+t/n)^2 b_n$ and
$$
 b_n-b_{n+1}=-t(2n+t)R_n(-n-t).
$$
Thus $b_n\to0$ for this $t$ and the tail from $n=120$ on is $-b_{120}/t$. The $ghgh$ test has twice this normalization.

| Fixed-transfer check | Pole side | Sum for $1\le n<120$ | Tail |
|---|---:|---:|---:|
| $gggh(+)$ | 3.333333 | 3.221080 | 0.112253 |
| $ghgh(+-)$ | 6.666667 | 6.442161 | 0.224506 |

These are separate residue checks. They do not determine the extra crossing row $X_0$.

The four-gluon moments on the heterotic spectrum through $n=34$ give $C_1M^6/Y=38.973$ in BKR's notation, $g_1^{(1)}=19.226191$ (full expansion $16\zeta(3)\simeq19.232910$), $g_1^{(2)}=2.00000000$ and $g_0^{(2)}=2.00000000$. For Type I through $n=39$, the same $C_1$ ratio is $50.627$.

### 2.3 Matching the reference conventions

The following comparisons use [BKR v1](https://arxiv.org/html/2606.09980v1). They specify the choices needed to reproduce the calculations.

1. The pole structure in Eq. (15) is $H(s/(tu)+t/(us)+u/(st))=-2H(1/s+1/t+1/u)$. For a cyclic scalar amplitude with $f\sim-H/s$, the pole is instead $-H(1/s+1/t+1/u)$. Denote the coefficient multiplying $-H\sum 1/s$ by $\omega$. We use $\omega=1$ in the coupled scalar model and $\omega=2$ in the separate Eq. (15) benchmark. At $\alpha'=4$ the numerator of Eq. (18) times $\mathcal M_{\rm VS}$ gives half the cyclic expression of Section 2.2, hence $-\sum 1/s+3+\cdots$. In the convention of Eq. (15) this corresponds to $H=1/2$ and $g_0=3$. Eq. (19) lists $H=1/4$ and $g_0=6$. We use the explicit expansion.
2. The improved gravity row in Eq. (29) has $2H/p^2$ for $u=-p^2$. Eqs. (30) and (34) use a factor of one. For the standalone Eq. (37) comparison we follow Eq. (29).
3. With the sign of Eq. (17), the two positive prefactors in Eq. (56) reverse the massless residues relative to Eqs. (55) and (57). The signs in Section 2.1 give $Y=8$ and $H=2$ as in Eq. (57).
4. For $\mathcal Y_{1,0}^{(1)}$ in Eq. (80), write $L=J(J+7)$ at $D=10$. The residue in Eq. (71) gives $(0,L,-L-20,20,4-L,L-4)$ in the normalization of Eq. (80). The printed third entry is $20-L$. For $J=4$ the two entries are $-64$ and $-24$. On the heterotic spectrum through $n=34$ the corrected null evaluates to zero to the displayed precision, compared with $17.014141$ for the printed one. The $308/155$ in Eq. (79) and $312/155$ in Eq. (80) belong to different rows.

---

## 3. Tests of the two matrix blocks

### 3.1 Singlet

Use $a_s$ for the partial-wave coefficient of the $s$-channel residue of $f(s;t,u)$, $a_{tu}$ for those of its two crossed terms added together and $a_{\rm tr}$ for the single-trace contribution to the gluon singlet. The scalar model with $n_H$ internal directions tests
$$
 \rho_{\bf1}(n,J)=
 \begin{pmatrix}
 n_V a_s+a_{tu}+a_{\rm tr}&\sqrt{n_V n_H}\,a_s\\
 \sqrt{n_V n_H}\,a_s& n_H a_s+a_{tu}
 \end{pmatrix}\succeq0.
$$
At $(n,J)=(1,0)$, $a_s=-(D-2)/(4(D-1))$, $a_{tu}=4$ and $a_{\rm tr}=4(N-2)$. This gives
$$\det\rho_{\bf1}(1,0)=(N-1)\left[16-\frac{D-2}{D-1}\left(\frac N2+n_H\right)\right].$$

* In $D=4$, the $SO(32)$ checks through $n=8$ found no violations for $n_H=1,6,8$. The last value is a formal multiplicity test, with zero determinant at $(1,0)$. Six internal directions are available for the four-dimensional kinematics.
* In $D=10$, exact polynomial projections for $SO(32)$ give nonnegative pure-gluon residues in all six channels through $n=6$. The **naive fixed-polarization** singlet with $n_H=1$ fails already at $(2,0)$ and $(3,0)$, with determinants $-124/2673$ and $-31/30888$. At $(2,0)$ both diagonals equal $62/297$ and $a_s=-4/297$. The fixed internal direction does not define a covariant ten-dimensional projection. A negative determinant in this test is not an exclusion of the heterotic string.
* Other finite checks include a negative gluon singlet at $(3,0)$ for $SO(33)$ in $D=10$ (about $-0.00466$). The $E_8$ model has no observed negative gluon coefficient through $n=6$ in $D=10$ or negative $n_H=1$ singlet determinant through that level in $D=4,10$. For $SO(32)$ and $n_H=1$ the $D=6,8,9$ tests through $n=8$ found no violations.

The output under `psd_blocks.SO32_D10_exact` in [heterotic_summary.json](heterotic_summary.json) uses rational polynomial decomposition. The other scans described above use quadrature at the cutoffs indicated.

### 3.2 Adjoint

For the $D=4$ helicity test of $SO(32)$, project onto $d^J_{00},d^J_{01},d^J_{11}$ for $(gg_{\rm adj},gh)$. For $n=1,\dots,6$ the computed matrices satisfy the PSD inequalities within the tolerances in [heterotic_and_sumrules.py](heterotic_and_sumrules.py). The ratio $a_{\rm mix}^2/(a_{gg}a_{gh})$ at $(n,J)=(2,1),(3,3),(6,9)$ is $0.15,0.25974026,0.45023444$, respectively.

On the leading spins $J=2n-1$ in this test the ratio is one. To see the equality, let $c$ be the coefficient of the top power of the scattering cosine in $R_n$ and let $l=2^{-J}\binom{2J}{J}$, $m=2^{1-J}\binom{2J}{J-1}$ be the leading coefficients of the Legendre polynomial and the two degree-$J-1$ Jacobi polynomials used in the script. Comparing top powers, with the elementary angular factors of $d^J_{01},d^J_{11}$ removed, gives
$$
 a_{gg}=2(N-2)n^3 c/l,\qquad
 a_{gh}=2n^4 c/m,\qquad
 a_{\rm mix}=\sqrt{8(N-2)}\,n^{7/2}\sqrt{J/(J+1)}\,c/m.
$$
The ratio is $2Jl/[(J+1)m]=1$. This four-dimensional check does not fix the ten-dimensional mixed dispersive kernels.

---

## 4. Dual obstruction in the reduced system

### Setup and assumptions on the rows

The statement concerns the following class of linear combinations of sum rules. We list the large-mass inputs explicitly since additional rows of the same order could change the argument. In particular **the extra $ghgh(+-)\leftrightarrow gghh(+-)$ crossing rule $X_0$ is absent**.

For each allowed mass and partial wave, tree-level factorization gives a Gram matrix $\rho_{ij}=\sum_\alpha v_{i\alpha}v_{j\alpha}^*$ of on-shell couplings to the heavy states $\alpha$. Here $i,j$ label external pairs with the same conserved quantum numbers. Use the two blocks
$$
 \rho_{\bf1}=\begin{pmatrix}\rho_{gg,gg}^{1}&\rho_{gg,hh}\\
 \rho_{hh,gg}&\rho_{hh,hh}\end{pmatrix},\qquad
 \rho_{\rm adj}=\begin{pmatrix}\rho_{gg,gg}^{\rm adj}&\rho_{gg,gh}\\
 \rho_{gh,gg}&\rho_{gh,gh}\end{pmatrix}
$$
and nonnegative scalar densities for the remaining channels. A sum rule equates an IR linear form to a positive-measure sum/integral of $\operatorname{tr}(W\rho)$ and scalar pairings. For example, the off-diagonal terms of a real symmetric block contribute $2W_{12}\rho_{12}$. A valid dual combination has $W\succeq0$ on each block and nonnegative weights on all scalar channels at **every** allowed $(m,J)$, including the diagonal entries for both spin parities where present. This yields
$$0\le c_Y Y+c_G H+c_{\rm mix}\sqrt{YH}+c_{\rm EFT}.$$
Here $c_Y$ and $c_G$ denote the coefficients from the gauge and gravity **poles only**, before any EFT substitution. Free Wilson coefficients must be eliminated. We permit fixed inputs in the Corollary only when $c_{\rm EFT}/Y$ is independent of $x$.

Take any finite truncation with the following properties.

* Pole rows can be paired with finite signed Borel measures on $(0,1]$ satisfying $\int p^{-2}d|\mu|(p)<\infty$, with $u=-p^2$. This includes integrable densities with this weighted moment, for example $p^{k+1/2}dp$ for integers $k\ge1$, and point evaluations at positive $p$ wherever the row is defined. We require well-defined pairings, using removable endpoint limits when appropriate.
* The $gggg$ rows are the $\mathcal U_k^{(i)},\mathcal V_k^{(i)}$ fixed-transfer contours of [Boisvert, Knop and Rastelli, Section 3.2](https://arxiv.org/html/2606.09980v1#S3.SS2). The unique growing diagonal row is $\mathcal U^{(1)}_{-1}$, the only source of $c_Y$. The remaining leading rows are the four $k=0$ rows, including the improved graviton row $\mathcal V_0^{(2)}$. The latter is denoted by $D$ as a subscript. We allow regular forward Taylor coefficients for the pole-free rows. Higher rows and nulls are included when their leading parts have the displayed channel structure and the remainder is $o(1)$ at fixed $b=2J/m$. In particular fixed finite forward moments with $k\ge1$ are $O(m^{-2k})$ there.
* Use $K=\mathcal K_0^{gh}$ and $C=\mathcal C_0^{hh}$ for the other pole rows. In the reduced system the $gh$ diagonal has limit $2h_K$ in both parities and the $hh$ diagonal has limit $2h_C$. No other row changes these limits. The coefficients of $H/p^2$ in $(D,K,C)$ are $(1,1,\omega)$, with $\omega=1$ in the cyclic scalar model and $\omega=2$ for the gravity convention of Eq. (15) of the reference. See Sections 2.3 and 6. Both are positive. No assumption on the sign of the singlet off-diagonal entry is needed.
* **Mixed-kernel hypothesis.** If a $gggh$ pole row is used, we require that after cancellation of growing terms the adjoint off-diagonal has a finite limit $W_{\rm mix}(b)$ that detects this pole, in the sense $W_{\rm mix}\equiv0\Rightarrow c_{\rm mix}=0$. One sufficient kernel form is given below. Without this row $c_{\rm mix}=0$ directly. PSD bounds the size of the off-diagonal once the diagonals are bounded. The detection property is a separate hypothesis for a spinning extension. We do not infer it for general ten-dimensional helicities from the four-dimensional residue tests.

For $\nu=(D-4)/2\ge0$ write
$$g_\nu(z)=\Gamma(\nu+1)\frac{J_\nu(z)}{(z/2)^\nu},\qquad
h_\mu(b)=\int_{(0,1]}g_\nu(bp)\,d\mu(p),\qquad
h_i=h_{\mu_i}\quad\text{for each smeared row }i.$$
In particular $h_K$ is the transform **before** the diagonal factor of two. The kernel is the Fourier transform of a probability density proportional to $(1-t^2)^{\nu-1/2}$ on $-1<t<1$, as follows by expanding the exponential and integrating its even powers. Thus $g_\nu(0)=1$, $|g_\nu|\le1$ and $g_\nu(z)\to0$ as $z\to+\infty$. At fixed $b=2J/m$, the normalized Gegenbauer polynomial $\mathcal P_J^{(D)}(1-2p^2/m^2)$ tends to $g_\nu(bp)$. Indeed its $u^r$ coefficient is
$$\frac{\prod_{j=0}^{r-1}(J-j)(J+D-3+j)}{m^{2r}r!(\nu+1)_r}
\longrightarrow \frac{(b/2)^{2r}}{r!(\nu+1)_r}.$$
The series at $u=-p^2$ is dominated for bounded $J/m$ and $p\le1$ by a summable series since $(J-j)(J+D-3+j)\le J(J+D-3)$ for $0\le j<J$. Either parity can approach any $b$, including $b=0$ by fixed spin. These limits commute with finite smearings of the displayed kernels.

We will also use injectivity. Vanishing of $h_\mu$ on $b\ge0$ sets all moments $\int p^{2r}d\mu$ to zero by its Taylor series at zero. Polynomials in $p^2$ are dense on $[0,1]$ because $p\mapsto p^2$ is a homeomorphism there. Extending the measure by zero at zero proves $\mu=0$.

In particular the mixed-kernel hypothesis holds if the only surviving mixed pole row has
$$
 W_{\rm mix}(b)=b^q\int_{(0,1]} g_{\nu+q}(bp)\,w(p)\,d\mu_{\rm mix}(p)
$$
with $q\ge0$, $w$ nonzero on the support, $w\mu_{\rm mix}$ finite and $c_{\rm mix}$ linear in this same smearing measure. If the left side vanishes for $b>0$, divide by $b^q$ and use continuity and injectivity for $\nu+q$. This forces $w\mu_{\rm mix}=0$ and hence $\mu_{\rm mix}=0$. With more independent leading kernels one must check this implication anew.

[prove_nogo.py](prove_nogo.py) checks the color algebra symbolically and the integral identity at sample points. The limiting and measure arguments are given here.

### Theorem 1 (Exact vanishing of $c_Y$)

*In the stated dual class for $D\ge4$ and either $SO(N)$ ($N\ge4$) or the factorwise $E_8$ system below, the $k=-1$ measure vanishes, $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$, and hence $c_Y = \int_{(0,1]} p^{-2}\,d\mu_{\mathcal{U}_{-1}^{(1)}}(p) = 0$.*

**Proof.** In the $SO(N)$ system take $\eta_R=(+,+,+,+,-,-)$ and invert $P$ of Section 2.1. At fixed $b=2J/m$, the unique growing diagonal row $\mathcal U_{-1}^{(1)}$ has the channel coefficients of $m_{1,su}-\eta_R m_{1,tu}$,
$$u^{(-1)}_{SO(N)} = \left(0,\;\frac{2}{N-2},\;-\frac{2(N+1)}{3(N-2)},\;\frac{2}{3},\;\frac{2}{N-2},\;-\frac{2}{N-2}\right).$$
Both $R = 2$ (even $J$, $u_2 = \frac{2}{N-2} > 0$) and $R = 6$ (odd $J$, $u_6 = -\frac{2}{N-2} < 0$) are **pure scalar channels**, untouched by either the singlet ($R=1$) or adjoint ($R=5$) $2\times 2$ blocks. Taking $m \to \infty$ with fixed $b = 2J/m$ and dividing $W_2, W_6 \ge 0$ by $m^2$ yields
$$+\frac{2}{N-2}\,h_{\mathcal{U}_{-1}^{(1)}}(b) \ge 0 \quad \text{and} \quad -\frac{2}{N-2}\,h_{\mathcal{U}_{-1}^{(1)}}(b) \ge 0 \qquad \forall\, b \ge 0.$$
Thus $h_{\mathcal{U}_{-1}^{(1)}}(b) \equiv 0$ for all $b \ge 0$. By injectivity on $(0,1]$ as shown above, $\mu_{\mathcal{U}_{-1}^{(1)}} \equiv 0$, so $c_Y = 0$.

For the $E_8$ check we specify the five-column color system explicitly. Use the order $(\mathbf1,\mathbf{3875},\mathbf{27000},\mathbf{248},\mathbf{30380})$ with parities $(+,+,+,-,-)$. Set $t_R=(-1,-1/5,1/30,-1/2,0)_R$, $u_R=-\eta_R t_R$, $s_R=t_R+u_R$. The color matrix has rows
$$
 P^{E_8}_{R\cdot}=(u_R+s_R,-t_R-s_R,1,\eta_R,248\delta_{R1}).
$$
The first two columns are the independent structure-constant tensors in this basis. The three remaining columns are the double traces, with any symmetric trace ambiguity absorbed in this sector. Normalize the growing single-trace row by taking the second row of the inverse. In the $k=0$ limit the two single-trace vectors lie in the span of the first two inverse rows, and $v_{u_2}^{(0)},v_{2m_{2,st}}$ are obtained from the last three rows as for $SO(N)$. These are the color assumptions of this extension. Direct inversion in [prove_nogo.py](prove_nogo.py) gives
$$u^{(-1)}_{E_8}=\left(0,\frac{15}{7},-\frac{15}{7},\frac13,-\frac13\right).$$
The opposite signs on the two nonsinglet even channels imply $\mu_{\mathcal U_{-1}^{(1)}}=0$ by the same argument. For $E_8\times E_8$ this applies factor by factor when only these leading rows are used. No independent mixed-factor row is inferred here. $\square$

The singlet coefficient in the growing row is zero. Section 4.2 will use the singlet at order one instead.

### Theorem 2 (signs of the three transforms without $X_0$)

In the reduced system $h_D(b),h_K(b),h_C(b)\ge0$ for every $b\ge0$.

**Proof.** With $\mu_{\mathcal U_{-1}^{(1)}}=0$ by Theorem 1, the leading $gg$ diagonals have the form
$$W_R(b)=v_{u_1,R}^{(0)} F_1(b)+v_{v_1,R}^{(0)} F_2(b)+v_{u_2,R}^{(0)} F_3(b)+v_{2m_{2,st},R}h_D(b).$$
Here $F_i$ are scalar functions common to all channels, from $\mathcal U^{(1)}_0,\mathcal V^{(1)}_0,\mathcal U^{(2)}_0$, respectively. They may include finite polynomials in $b^2$ from forward Taylor coefficients. The improved $D$ row subtracts a forward term $-v_{u_2}^{(0)}\int d\mu_D$ at this order, absorbed into $F_3$. To see this, with $z=m^2$ and $P=\mathcal P_J^{(D)}(1+2u/z)$ its heavy kernel is
$$m_{2,st}\frac{2z+u}{z+u}P-m_{2,su}\frac{z}{z+u}-\eta_Rm_{2,tu}\frac{z}{z-u},$$
where each $m_{i,ab}$ denotes the inverse color coefficient in channel $R$. The $O(1)$ coefficients of the other rows are those of $m_{1,su}+\eta_R m_{1,tu}$, $2m_{1,st}$ and $m_{2,su}+\eta_R m_{2,tu}$. For $SO(N)$ the vectors are
- $v_{u_1}^{(0)} = \left(0,\;\frac{2}{N-2},\;\frac{2(N-5)}{3(N-2)},\;-\frac{2}{3},\;\frac{2}{N-2},\;-\frac{2}{N-2}\right)$,
- $v_{v_1}^{(0)} = \left(0,\;\frac{4}{N-2},\;-\frac{4}{N-2},\;0,\;-\frac{4}{N-2},\;\frac{4}{N-2}\right)$,
- $v_{u_2}^{(0)} = \left(\frac{2}{N(N-1)},\;-\frac{4}{N(N-2)},\;\frac{N^2-3N+8}{3(N-2)(N-1)},\;\frac{1}{6},\;0,\;-\frac{1}{2}\right)$,
- $v_{2m_{2,st}} = \left(0,\;0,\;\frac{2}{3},\;\frac{1}{3},\;0,\;1\right)$.

Only three rows of these vectors are needed. Denote the two odd representations by $a,a'$ (the first is the adjoint) and their gluon diagonals by $W_a,W_{a'}$. At every impact parameter $b$,
$$
 W_1=F_3/n_V,\qquad W_a+W_{a'}=h_D-F_3/2.
$$
For $SO(N)$ the last two components of each single-trace vector sum to zero and the corresponding sums for the other two vectors are $-1/2$ and $1$. In the $E_8$ basis the same identities follow by contracting the inverse columns with $(124,0,0,1,1)$, with $n_V=248$. Thus in either case
$$
 h_D=\frac{n_V}{2}W_1+W_a+W_{a'}\ge0.
$$
The first two terms use **diagonal** positivity of the singlet and adjoint blocks. The even singlet and odd channels are evaluated on sequences approaching the same $b$. Their finite spins need not coincide. The color identity holds for arbitrary $F_i$, so it is unaffected by any finite number of regular forward moments.

Without $X_0$ the $gh$ diagonal has limit $2h_K$ and the $hh$ diagonal has limit $2h_C$. Positivity therefore gives the other two signs. $\square$

For a check that avoids the singlet, at $N=32$ one can also contract with
$$
 \lambda=\left(0,\frac{116}{5535},\frac{3937}{11070},\frac{1598}{5535},0,\frac{247}{738}\right).
$$
This gives $\lambda\cdot W=(493/738)h_D$. The other nonnegative weights with $\lambda_1=0$ for $N\ge7$, $N=4,5,6$ and $E_8$ are retained in [nogo_certificates.json](nogo_certificates.json). The identity using $W_1$ will be essential to the separate calculation in Section 4.2.

### Theorem 3 (Green–Bessel sign lemma for $D \ge 4$)

*Let $\mu$ be any finite signed Borel measure on $(0, M]$ with $\int_{(0,M]} p^{-2}\,d|\mu|(p) < \infty$. If its normalized Bessel transform $h_\mu(b) = \int_{(0,M]} g_\nu(bp)\,d\mu(p)$ ($\nu = (D-4)/2 \ge 0$) satisfies $h_\mu(b) \ge 0$ for all $b \ge 0$, then*
$$\int_{(0,M]} \frac{d\mu(p)}{p^2} \ge 0.$$
*Moreover, if $\int_{(0,M]} p^{-2}\,d\mu(p) = 0$, then $h_\mu(b) \equiv 0$ for all $b \ge 0$ and hence $\mu \equiv 0$.*

**Proof.** For $B>0$ use the radial Green function with weight
$$K_{D,B}(b) \equiv \begin{cases} b \ln(B/b), & D = 4, \\[4pt] \dfrac{b}{D-4}\left(1 - (b/B)^{D-4}\right), & D > 4. \end{cases}$$
Set $K_{D,B}(0)=0$ by continuity. Then $K_{D,B}(b) > 0$ for all $b \in (0, B)$ and $K_{D,B}(B) = 0$. Note that $g_\nu(bp)$ satisfies the radial Bessel equation $\left[\partial_b^2 + \frac{D-3}{b}\partial_b + p^2\right]g_\nu(bp) = 0$ with $g_\nu(0) = 1$, $g_\nu'(0) = 0$. Writing $\frac{1}{b^{D-3}}\partial_b\bigl(b^{D-3}\partial_b g_\nu(bp)\bigr) = -p^2 g_\nu(bp)$ and integrating first from $0$ to $t$ and then over $0<t<B$ (the weight after reversing the integrations is $b^{D-3}\int_b^B t^{3-D}\,dt=K_{D,B}(b)$) gives, for all $D\ge4$, $B,p>0$,
$$\int_0^B K_{D,B}(b)\,g_\nu(bp)\,db = \frac{1 - g_\nu(Bp)}{p^2}.$$
As a numerical check, [nogo_certificates.json](nogo_certificates.json) reports maximum absolute discrepancy $2.94\times10^{-39}$ at 40 digits over three $(p,B)$ pairs for each integer $D=4,\ldots,10$. For $p^{3/2}dp$ and $B=80$ the integrated identity agrees within $10^{-20}$ in $D=4,10$.

Since $h_\mu(b) \ge 0$, $K_{D,B}(b) > 0$, and $\int_0^B \int_{(0,M]} K_{D,B}(b)|g_\nu(bp)|\,d|\mu|(p)\,db \le \int_0^B K_{D,B}(b)\,db \cdot |\mu|((0,M]) < \infty$, Fubini's theorem yields
$$0 \le I(B) \equiv \int_0^B K_{D,B}(b)\,h_\mu(b)\,db = \int_{(0,M]} \frac{1 - g_\nu(Bp)}{p^2}\,d\mu(p).$$
Because $|1 - g_\nu(Bp)| \le 2$, $\int_{(0,M]} p^{-2}\,d|\mu|(p) < \infty$, and $\lim_{B\to\infty} g_\nu(Bp) = 0$ for every $p \in (0, M]$, the Dominated Convergence Theorem gives
$$0 \le \lim_{B\to\infty} I(B) = \int_{(0,M]} \frac{d\mu(p)}{p^2}.$$
Finally, note $\partial_B K_{4,B}(b) = b/B > 0$ and $\partial_B K_{D,B}(b) = (b/B)^{D-3} > 0$ ($D > 4$) for all $b \in (0, B)$. Thus $I(B)$ is nondecreasing in $B$. If $\lim_{B\to\infty} I(B) = 0$, then $I(B) = 0$ for every $B > 0$. Since $K_{D,B} > 0$ and $h_\mu \ge 0$ is continuous, $h_\mu(b) \equiv 0$ for all $b \ge 0$, and by the moment argument above (rescaled to $[0,M]$) we have $\mu \equiv 0$. $\square$

**Application without $X_0$.** Apply the lemma separately to the three measures using the hypotheses and Theorem 2. With pole weights $1,1,\omega$, this gives
$$c_G=\int_{(0,1]}\frac{d\mu_D(p)+d\mu_K(p)+\omega\,d\mu_C(p)}{p^2}\ge0.$$
Equality holds if and only if all three measures vanish. This application requires the three signs. The lemma by itself says nothing about a measure whose transform is allowed to be negative.

### Corollary (upper bounds from one functional)

In the reduced system above, **without $X_0$**, assume the input data are consistent for some $x\ge0$. For each fixed functional assume
$$a_0=\frac{c_{\rm EFT}}{g_{\rm YM}^2}\quad\text{is independent of }x\qquad (M=1).$$
This includes coefficients fixed in absolute units at fixed $M,Y$, or as ratios to $Y$, as well as free EFT coefficients eliminated by the functional. No such functional yields a finite upper bound on $x^2$.

**Proof.** Divide the inequality by $Y>0$ and use $g_{\rm YM}\kappa/Y=x$ in gap units. Theorem 1 gives $c_Y=0$, so
$$0\le c_G x^2 + c_{\rm mix}x + a_0.$$
Theorems 2 and 3 give $c_G\ge0$. If $c_G>0$, the inequality holds for every sufficiently large $x$. If $c_G=0$, the separate nonnegative pole integrals vanish. In particular $\mu_K=0$ and $W_{gh}^o(b)=2h_K(b)=0$ in the impact-parameter limit. The PSD adjoint block obeys
$$|W_{\rm mix}(b)|^2\le W_a(b) W^o_{gh}(b)=0.$$
By the mixed-kernel assumption above, this gives $c_{\rm mix}=0$. The remaining condition $a_0\ge0$ is independent of $x$. A negative constant would exclude all the data, contrary to the hypothesis. $\square$

A finite list of such inequalities also admits a common tail, by taking the largest of finitely many thresholds. The proof does not interchange the large-$x$ limit with optimization over an infinite family, and makes no assertion of primal unboundedness.

**Excluded normalization.** Suppose instead that the double-trace input is $g^{(2)}_j=H\,d_j$ and the single-trace input is $g^{(1)}_i=Y\,a_i$, with $d_j,a_i$ fixed in gap units. For dual weights $\ell_i,q_j$, one then has
$$\frac{c_{\rm EFT}}{Y}=\sum_i\ell_i a_i+\frac{H}{Y}\sum_j q_jd_j=A+B x^2,\qquad
0\le(c_G+B)x^2+c_{\rm mix}x+A.$$
The positivity argument controls only the explicit pole coefficient $c_G$. It imposes no sign on $B$ by itself. A negative total quadratic coefficient can give a finite upper bound even for $c_G=c_{\rm mix}=0$. In particular the Corollary **excludes fixing $g^{(2)}/(8\pi G)$**, including the heterotic prescription through order four.

### 4.1 Check of the excluded heterotic ratios

To test the normalization restriction, take $SO(32)$, $D=10$, $M=1$ and impose the heterotic **ratios** $g^{(1)}/Y$ and $g^{(2)}/H$ through total degree four. Allow $H/Y$ to vary. Take $H>0$ when forming the ratios. The substitutions $g_i^{(2)}=H d_i$ also make sense at $H=0$. Assume the usual pole-free four-gluon forward moments through that degree, including convergence of the indicated Taylor coefficients of the spectral integrals. This check uses a subset with $k\ge2$ of the $k\ge1$ sum rules. It is independent of the modeling of external gravitons.

Write $Z_j=\zeta(j)$, $Q=s^2+su+u^2$ and $t=-s-u$. The prescribed regular parts of $\mathcal M^{(1)}/Y$ and $\mathcal M^{(2)}/H$ are, through degree four,
$$
 P_1=-2t(Z_3+Z_5 Q+Z_3^2stu),\qquad
 P_2=\sum_{j=0}^{4}(-t)^j-2su\,[Z_3(1-t+t^2)+Z_5 Q].
$$
Indeed $\log(stu\mathcal M_{\rm VS})=2Z_3stu+2Z_5stu Q+O(\text{degree }7)$ from the gamma functions in Section 2.1. Expanding the exponential and subtracting the two massless poles gives these polynomials.

Take $U^{(i)}_{k,r}$ and $V^{(i)}_{k,r}$ to be the $u^r$ coefficients of the $s^{-k-1}ds$ sum rules for $\mathcal M^{(i)}(s,u)$ and $\mathcal M^{(i)}(s,-s-u)$, respectively. The pole terms make zero contribution for the listed $k$ after summing the IR residues at $0,-u$. Thus after dividing by $Y$, each single-trace IR entry is $[s^ku^r]P_1(s,u)$ or $[s^ku^r]P_1(s,-s-u)$, and each double-trace entry is $x^2$ times the corresponding coefficient of $P_2$.

Use the following multipliers. A row combines the single- and double-trace moments of the indicated type.

| Type | $k$ | $r$ | Single | Double |
|:---:|---:|---:|---:|---:|
| U | 2 | 0 | 605 | 8917 |
| V | 2 | 0 | 277 | 4462 |
| U | 2 | 1 | −460 | −8867 |
| V | 2 | 1 | −107 | 900 |
| U | 3 | 0 | 2046 | −30742 |
| U | 2 | 2 | 636 | 7345 |
| V | 2 | 2 | −79 | 4233 |
| U | 3 | 1 | −1897 | 6599 |
| U | 4 | 0 | 3970 | −1023 |
| V | 4 | 0 | 730 | −4113 |

The IR combination is $A+B x^2$ with
$$A=1092Z_3^2+2466Z_5,\qquad B=21017-9254Z_3-19182Z_5<0.$$
Here $c_G=0$ and the entire coefficient $B$ comes from the fixed double-trace ratios.

**Heavy-state check.** Let $z=m^2\ge1$, $L=J(J+7)$, and $(p_0,p_1,p_2)=(1,L/4,L(L-8)/40)$ be the first coefficients of $\mathcal P_J^{(10)}(1+2y)$. Define
$$T_{k,r}=[y^r]\,(-1)^k(1+y)^{-k-1}\mathcal P_J^{(10)}(1+2y).$$
For trace $i$ and channel $R$ let $(s_t,s_u,t_u)$ denote the three inverse color entries $(m_{i,st},m_{i,su},m_{i,tu})$ from [Eqs. (48)–(49)](https://arxiv.org/html/2606.09980v1#S3.E48) in the ordering of Theorem 1. With the positive spectral measure of Eq. (64) the two kernels are
$$
 U:\ z^{-k-r}\big(s_u p_r+\eta_R t_u T_{k,r}\big),\qquad
 V:\ z^{-k-r}s_t\big(p_r+T_{k,r}\big).
$$
The crossed term follows from the pole at $s=-z-u$ and expansion in $y=u/z$. The $t_u$ entries vanish for the odd channels here.

For each $R$ the weighted sum $W_R$ has
$$z^4W_R=a_R v^2+b_R(L)v+d_R(L),\qquad v=z-1\ge0.$$
Positivity follows from $a_R>0$, $d_R\ge0$, and either $b_R\ge0$ or $\Delta_R=4a_R d_R-b_R^2\ge0$. For each channel check the low spins separately. For all larger allowed spins set $L=J_0(J_0+7)+\lambda$ and check that the indicated polynomials have nonnegative coefficients in $\lambda$.

| $R$ | Low $J$ checked separately | $J_0$ | Polynomials checked on the tail |
|---:|:---:|---:|:---|
| 1 | 0, 2 | 4 | $d_1,\Delta_1$ |
| 2 | 0 | 2 | $d_2,\Delta_2$ |
| 3 | 0 | 2 | $d_3,\Delta_3$ |
| 4 | 0 | 2 | $d_4,\Delta_4$ |
| 5 | 1 | 3 | $d_5,\Delta_5$ |
| 6 | 1, 3 | 5 | $d_6,b_6$ |

For example, in the adjoint $R=5$, $a_5=17/5$ and at $J=1$ one has $b_5=89$, $d_5=0$. At $L=30+\lambda$,
$$d_5=\frac{11}{15}+\frac{2186}{75}\lambda+\frac{397}{300}\lambda^2,\qquad
\Delta_5=\frac{128}{15}+\frac{144958}{375}\lambda+\frac{1781}{1500}\lambda^2.$$
[fixed_ratio_certificate.py](fixed_ratio_certificate.py) constructs and checks all six polynomials with rational arithmetic. [fixed_ratio_certificate.json](fixed_ratio_certificate.json) lists every coefficient and the low-spin values. For the zeta values the script uses only rational enclosures. With $N_*=10^4$, $Q_*=10^{20}$ and $s_j=Q_*^{-1}\sum_{n=1}^{N_*}\lfloor Q_*/n^j\rfloor$, the integral test gives
$$
 s_j+\frac{(N_*+1)^{1-j}}{j-1}
 \le Z_j \le s_j+\frac{N_*}{Q_*}+\frac{N_*^{1-j}}{j-1}\qquad(j=3,5).
$$
Both $A$ and $-B$ increase in each positive $Z_j$. Use the lower estimate of $A$ and upper estimate of $-B$ for the lower endpoint of the quotient, and reverse them for the upper endpoint.

Thus $0\le A+B x^2$ and
$$\boxed{\displaystyle x^2\le\frac{A}{-B}<0.41361045},\qquad
0.41361044<\frac{A}{-B}.$$
This is one conditional upper bound, consistent with the heterotic $x^2=1/4$ and the approximate $0.41$ in the review. We do not claim optimality. If the same double-trace coefficients were instead fixed in units of $Y$, their contribution to this functional would be constant and the inference would disappear.

**Independent arithmetic check.** [audit_fixed_ratio.py](audit_fixed_ratio.py) reads the multipliers from this table. It uses the three-term Gegenbauer recurrence through $y^2$, solves the transposed color system and reconstructs $z^4 W_R$ from $z=1,2,3$. From $k+r\le4$ the degrees in $L$ of $a_R,b_R,d_R$ are at most $0,1,2$, respectively. Thus three successive allowed spins on each tail suffice to verify the polynomial coefficients of $d_R$ and $\Delta_R$ (or $b_R$) by interpolation. The script also checks the IR coefficients by evaluating homogeneous polynomials and independently encloses the quotient. It requires only the Python standard library.

**Independent normalization check.** [crosschecks.py](crosschecks.py) sums the two heavy residues of each contour directly from $R_n(u)$ at the heterotic point. This bypasses the color inversion. The maximum absolute difference over the twenty moments divided by $Y$ falls from $2.82\times10^{-4}$ at 256 levels to $2.35\times10^{-6}$ at 4096 and $1.96\times10^{-7}$ at 16384. The weighted sum at 16384 levels is $1635.642649$ against $A+B/4=1635.643501$. These are finite partial sums. The bound above uses the algebraic sign check and the prescribed low-energy data, with no truncation of the heavy spectrum.

### 4.2 What follows for the two proposed crossing shifts

A separate argument handles the precise algebraic shifts discussed in Section 8, item 4. It is useful because an argument starting from $c_G=0$ cannot prove $c_G\ge0$.

**Hypotheses for this check only.** Assume $X_0$ is a crossing null with no extra IR pole. Keep the $gg$ diagonals of Theorem 2, take $S$ to be the limiting singlet dual block, and suppose the relevant entries are exactly
$$
 S=\begin{pmatrix}W_1&-\alpha h_X\\-\alpha h_X&2h_C\end{pmatrix}\succeq0,
 \qquad W_{gh}^o=2h_K+h_X\ge0.
$$
In particular the entire leading singlet off-diagonal is displayed. We do **not** use an unshifted even-spin $gh$ diagonal in this test. The shifts considered in Section 8 use $\alpha=1$. We keep $\alpha$ visible to track the off-diagonal normalization. For a Hermitian block the argument uses the real part of the off-diagonal. No sign on $h_X$ or $h_K$ is assumed. The pole weights remain $(1,1,\omega)$ as in the setup.

The color identity in Theorem 2 is unchanged because it only involves $gg$ entries. Thus $h_D=(n_V/2)S_{11}+W_a+W_{a'}$ with $a$ the adjoint.

**Combined sign.** Define
$$T=\begin{pmatrix}n_V/2 & 1/(4\alpha)\\1/(4\alpha)&\omega/2\end{pmatrix}.$$
For $\alpha=1$, $\det T=n_V\omega/4-1/16>0$. At $SO(32)$ this is $1983/16$ for $\omega=1$ and $3967/16$ for $\omega=2$. The argument also works if the shift $-h_X$ is in the scalar sum rule before conversion to a matrix entry, so that $\alpha=1/(2\sqrt{n_V})$ for one $hh$ direction. Then $\det T=n_V(\omega-1)/4\ge0$ for $\omega=1,2$. In both normalizations $T\succeq0$. Direct substitution gives
$$
 \boxed{\ h_D+h_K+\omega h_C
   =W_a+W_{a'}+\tfrac12 W_{gh}^o+\operatorname{tr}(TS)\ \ge0.\ }
$$
The trace contains $-h_X/2$, canceling $+h_X/2$ from the shifted diagonal. All four terms on the right are nonnegative by scalar or matrix positivity. In particular $\operatorname{tr}(TS)=\operatorname{tr}(T^{1/2}ST^{1/2})\ge0$.

Apply Theorem 3 **once** to $\mu_D+\mu_K+\omega\mu_C$. Its transform is the left side above and its inverse-square moment is $c_G$ by the no-extra-pole hypothesis. This proves $c_G\ge0$ for these shifts without assigning a sign to $h_K$. If $c_G=0$, the combined transform vanishes identically, so in particular $W_{gh}^o=W_a=0$. Adjoint PSD and the same mixed-kernel hypothesis as in the Corollary imply $c_{\rm mix}=0$. The Corollary's argument now applies under its unchanged EFT restriction. Separate vanishing of all pole measures is unnecessary.

[prove_nogo.py](prove_nogo.py) checks the color contractions, trace identity and determinants symbolically (keys `singlet_plus_odd` and `two_shift_check` in [nogo_certificates.json](nogo_certificates.json)). This calculation does not derive the physical $ghgh(+-)\leftrightarrow gghh(+-)$ crossing kernel. If that kernel changes the pole combination or the assumed matrix entries, the sign requires a new check.

---

## 5. Lower endpoint and finite tests at $Y=0$

**Free EFT data and $H=0$ allowed.** For $SO(32)$ in $D=10$ the lower endpoint $x^2=0$ follows from $H\ge0$ and is attained in the reduced problem. Use the [planar Type I disk amplitude, BKR Eq. (58)](https://arxiv.org/html/2606.09980v1#S3.E58) with $\alpha'=2$ for the open-string gap,
$$
 \mathcal M^{(1)}_{\rm I}(s,u)=-\frac{\Gamma(-s)\Gamma(-u)}{\Gamma(1+t)}.
$$
Set the double trace and all amplitudes involving $h$ to zero. The disk gives $Y=1$ in these units. At an $s$-channel pole $\mathcal M^{(1)}(t,u)$ has no residue. The other two orderings give the usual even and odd open-string residues in the gluon block with positive color factors from Section 2.1. We use tree-level open-string unitarity as in [BKR, Section 3.1.4](https://arxiv.org/html/2606.09980v1#S3.SS1.SSS4). Both matrix extensions then have zero second row and column and the mixed pole is zero. This is a decoupled endpoint. We draw no conclusion here about attainment with gravity required to interact or with fixed Wilson coefficients.

**Candidate at $Y=0$.** Retain the heterotic double-trace function, the mixed internal-polarization function $f$ and its cyclic sum, but set the single trace and $gggh$ to zero. The following tests in [heterotic_summary.json](heterotic_summary.json) concern only the specified channels.

* For the four-gluon singlet through level 15 in $D=10$, no negative projection was detected at $n_V=6,10,15,16$. For $n_V=17$ the first negative value is about $-0.006734$ at $(2,0)$. At $n_V=19$ the $(1,0)$ value is $-0.222222$.
* In $D=4$ the corresponding singlet test through level 15 found no negative projection at $n_V=16,24$. At $n_V=25$ the $(1,0)$ value is $-0.166667$.
* With $n_V=15,n_H=1$, the scalar two-by-two singlet passed the tests through level 8 in $D=4,10$.

These are finite checks. They do not establish an all-level solution, a sharp threshold in $n_V$, or an example for $n_V=496$ or $248$. The ratio $H/Y$ itself is undefined at $Y=0$.

---

## 6. Numerical diagnostics in $D=10$

The results here are **sampled optimizations**. They are separate from the analytic statements in Section 4. In particular the scans of $g_0^{(2)} M^2/H$ have a different objective from $x^2$. Their negative objective values do not exclude other inequalities.

### 6.1 Rows in the scalar model

Write $z=m^2$, $u=-p^2$, $P=\mathcal P_J^{(10)}(1+2u/z)$ and $\eta=(-1)^J$. There is one $hh$ direction in the numerical coupled runs. The scalar mixed amplitude $F(s;t,u)=F(s;u,t)$ has pole $-H/s$ and regular expansion $\sum f_{ab}s^a(tu)^b$. Here $F$ is a variable amplitude. The $f$ in Section 2.2 is an example.

* The two mixed contours use $F(s;t,u)$ and $F(u;s,t)$, called $\mathcal H$ and $\mathcal K$ in the code. In each $k\ge1$ row of $\mathcal H$, the singlet off-diagonal uses $z^{-k}P/(2\sqrt{n_V})$ and the $gh$ diagonal uses $\eta(-1)^k zP/(z+u)^{k+1}$. For $\mathcal K$, the $gh$ weight is $[z^{-k}+(-1)^k z/(z+u)^{k+1}]P$. Taylor coefficients are taken at $u=0$. The factor $1/(2\sqrt{n_V})$ follows from the two off-diagonal terms in the trace pairing and the normalization of the singlet.
* The improved $K$ row subtracts $\sum_{k\ge1}u^k\mathcal H_k(0)$ from $\mathcal K_0$. Its IR side is $H/p^2+f_{00}$. The $gh$ weight is $[(2z+u)P+\eta u]/(z+u)$ and the singlet off-diagonal is $-u/[2\sqrt{n_V}(z-u)]$. In the impact-parameter limit these approach $2g_\nu(bp)$ and zero. The numerical systems do not include the $gggh$ row or $X_0$.
* The improved $C$ row has IR side $\omega H/p^2+g_0^{hh}$ and $hh$ weight
  $$(2z+u)P/(z+u)-2u^2/(z^2-u^2).$$
  The limit is $2g_\nu(bp)$. The code uses $\omega=1$ in the coupled scalar convention of Section 2.2 and $\omega=2$ for the standalone gravity comparison. For $k=2a\ge2$, the $hh$ weight before Taylor expansion is
  $$\frac{(2z+u)P}{(z+u)[z(z+u)]^a}
    =z^{-k}P\left[(1+u/z)^{-a}+(1+u/z)^{-a-1}\right].$$
  This follows from the $ds/[s(s(s+u))^a]$ contour with heavy measure $dz/z$, as in [BKR Eq. (24)](https://arxiv.org/html/2606.09980v1#S2.E24). The revision removes an extra factor $1/z$ from these higher $hh$ weights in both numerical scripts. At $k=2,u=0,z=2$ the weight is $1/2$. In [crosschecks.json](crosschecks.json) the largest scaled discrepancy of either evaluator from direct series expansion is below $4.2\times10^{-15}$.

When $\mathcal M^{(1)}=0$, Section 2.1 gives one singlet and one common nonsinglet density per parity. Denote them by $a_1,a_e,a_o$. The double-trace entries obey
$$
 (m_{2,st},m_{2,su},m_{2,tu})=
 \begin{cases}
 (a_e/2,a_e/2,(a_1-a_e)/n_V) & J\text{ even},\\
 (a_o/2,-a_o/2,0) & J\text{ odd}.
 \end{cases}
$$
In particular the $\mathcal U_k^{(2)}$ weight on $a_o$ has a **minus** sign. The earlier reduction used a plus sign here. The solver now uses these triples in the same formulas as the full color system. [crosschecks.py](crosschecks.py) checks them by summing the inverse columns for the equal densities in the $N=4,32$ runs. The verifier implements the three-channel weights directly.

With $\mathcal M^{(1)}$ free the full six-channel matrix of Section 2.1 is used. The separate `f_stu` ansatz identifies $F(s;t,u)$ with $\mathcal M^{(2)}(t,u)$ and takes $hhhh$ to be its cyclic sum. This ansatz and the numerical singlet projection impose additional restrictions. They are not assumptions of the four-gluon certificate in Section 4.1.

### 6.2 Interpretation of the grids

[coupled_bootstrap_numerics.py](coupled_bootstrap_numerics.py) uses QR-orthogonalized $p^{k+1/2}$ smearings through $k_{\max}$, a derivative cutoff $n_{\max}$, sampled finite-mass and impact-parameter rows, leading monomial sign checks and iterative cutting planes. CLARABEL solves the finite programs. The kernels use 150 quadrature points. The cut grid samples 50 squared masses up to $10^4$, 60 spins through $401$ and 180 values of $b$ through $5000$. The code adds at most ten scalar and five matrix constraints per round, using a threshold of $-5\times10^{-7}$ on the rescaled rows. The gluon programs include an explicit cancellation of the forward subtraction in the improved $D$ row. When $\mathcal M^{(1)}$ is free they **impose** zero weights on $\mathcal U^{(1)}_{-1}$ from Theorem 1.

For the gluon and coupled $g_0$ scans, if the direct solve gives neither a candidate nor the status `infeasible`, the code retries with the same linear equalities parameterized by a particular solution plus the null space from a singular value decomposition. The fields `before_retry` and `affine_equalities` record this. Solver status refers to the final finite program at the stated cutoff.

[verify_certificates.py](verify_certificates.py) evaluates the saved candidate vectors on a separate grid using 180 quadrature points and the stored basis transformations. The gravity grid uses 65 masses, the common-function ansatz 55 and the other systems 41, extending to $m^2=10^5$. The largest test spins are 1000 or 1001 according to parity. The respective impact-parameter grids have 350, 280 and 280 points, reaching $b=5000$. The two scripts share some numerical kernel utilities. The verifier also checks the analytic pole and constant integrals in the saved basis, reconstructs equality residuals from low-energy polynomials and computes the higher $hh$ weights by a separate series expansion. It reports the forward subtraction residual with both the original quadrature (`ev0_err`) and integrated powers (`ev0_analytic_err`).

### 6.3 Objective and residual checks

The table pairs the scan in [bootstrap_results.json](bootstrap_results.json) with the second-grid checks in [verification_report.json](verification_report.json) for every vector saved in [dual_certs.npz](dual_certs.npz). The gravity objective is the proposed lower endpoint for $g_0^{hh}M^2/H$. The other rows test a lower endpoint for $g_0^{(2)}M^2/H$.

Here “zero” or “free” refers to the single-trace function.

| System | $(k_{\max},n_{\max})$ | Status | Objective | Cut grid min | Test grid min | Equality residual |
|:---|:---:|:---|---:|---:|---:|---:|
| Gravity | $(3,4)$ | `optimal` | -11.5459 | -2.86e-9 | -1.05e-8 | 2.22e-16 |
| Gravity | $(4,5)$ | `optimal` | -8.0466 | -6.92e-10 | -2.38e-5 | 1.11e-16 |
| Gravity | $(5,7)$ | `optimal` | -7.1874 | -5.50e-10 | -8.69e-5 | 2.22e-16 |
| Gravity | $(6,7)$ | `optimal` | -7.0901 | -8.37e-11 | -1.51e-5 | 2.22e-16 |
| Gravity | $(7,8)$ | `optimal` | -7.0841 | -5.17e-10 | -6.09e-4 | 1.11e-16 |
| Common $F$ | $(7,5)$ | `optimal` | -3.7234 | -6.87e-8 | -4.11e-6 | 6.18e-12 |
| Common $F$ | $(8,6)$ | `optimal` | -3.6694 | -2.89e-7 | -1.03e-4 | 2.66e-10 |
| Gluons $N=4$, zero | $(6,5)$ | `optimal` | -3.7681 | -2.33e-7 | -4.65e-4 | 1.76e-7 |
| Gluons $N=32$, zero | $(6,5)$ | `optimal_inaccurate` | -3.7190 | -2.52e-7 | -3.04e-4 | 2.21e-13 |
| Coupled $N=32$, zero | $(6,4)$ | `optimal` | -3.9431 | -3.30e-7 | -6.00e-4 | 9.43e-8 |
| Coupled $N=32$, zero | $(6,5)$ | `optimal` | -3.6959 | -4.99e-7 | -2.64e-4 | 4.29e-7 |
| Gluons $N=32$, free | $(6,4)$ | `MAX_ITER(optimal)` | -66.5509 | -7.58e-7 | -7.58e-7 | 7.24e-6 |

A minimum is the smallest tested scalar value or matrix eigenvalue after rescaling each row or block by its largest absolute coefficient. The equality residual is the maximum absolute violation after scaling the constraint rows by $\max(1,\|\mathrm{row}\|_\infty)$. The solver selects additional constraints on the cut grid. It never uses the second grid to choose cuts. Negative dips, finite spin and mass sampling, quadrature for rapidly oscillating kernels, and any solver inaccuracies limit what can be inferred. A small residual gives no error estimate for the objective. Rows marked `MAX_ITER` reached the cutting-plane cap.

**Quadrature check.** For all four saved gluon or coupled vectors with $\mathcal M^{(1)}=0$ the test minimum occurs on the gluon Bessel row near $b=25.62626$. Re-evaluating that row with 70-digit arithmetic and the same stored vectors tests the quadrature separately. For the monomial with index $k$ use
$$
 \int_0^1 p^{k+1/2} g_3(bp)\,dp =
 \sum_{j=0}^\infty \frac{(-b^2/4)^j}{j!\,(4)_j\,(k+3/2+2j)} .
$$
The 90- and 120-term evaluations agree to the displayed digits. Each rescaled minimum differs from the test quadrature by less than $2.6\times10^{-12}$. In particular the coupled $(6,5)$ value remains negative at $-0.00026400126$. This check is local to those four dips. It does not control quadrature at arbitrarily large $b$.

The corrected $SO(32)$ scans with $\mathcal M^{(1)}=0$ illustrate why these objectives should be treated cautiously. At $(6,4)$ the pure and coupled objectives are $-3.9392$ and $-3.9431$, respectively. On a common exact constraint set a pure functional extends to the coupled problem by setting all extra weights to zero, so the best lower objective cannot decrease. The reversed ordering in these runs reflects the limitations of the separately generated cuts and numerical tolerances. At $(6,5)$ the corresponding objectives are $-3.7190$ and $-3.6959$. The pure solve there needed the affine retry and returned `optimal_inaccurate`. The $(3,2)$ pure runs at both $N=4$ and $32$ returned `infeasible` on retry and supply no candidate. These low-cutoff failures concern the $g_0^{(2)}$ objective.

With $\mathcal M^{(1)}$ free at $(6,4)$, the pure gluon run stopped at the 20-round cap with a scaled equality residual of $7.24\times10^{-6}$. The coupled solve failed at iteration 17, and the affine retry failed at iteration zero. No coupled objective or vector is reported for this case. The separate common-$F$ run at $(4,3)$ reached its 30-round cap with `optimal_inaccurate` status.

### 6.4 Direct tests for an upper bound

For $SO(32)$ the code also searches for $c_G=-1$ with the free EFT data eliminated. The modes are `bound_G_over_Y` with single trace free and `feas_G8` with single trace zero. Each is tested on both the pure gluon and coupled scalar systems at $(k_{\max},n_{\max})=(3,2),(4,3),(5,4),(6,4)$. All 16 programs return `infeasible` at iteration zero. These are solver reports in a restricted ansatz that uses Theorem 1 when applicable. They do not independently prove the dual obstruction or test the heterotic ratios. Section 4.1 instead has $c_G=0$ and a negative contribution to $x^2$ from EFT data.

---

## 7. Relation to earlier work

1. Boisvert, Knop and Rastelli, [*Where is tree-level heterotic string theory?*](https://arxiv.org/abs/2606.09980), distinguish trace data from representation-channel positivity in their four-gluon analysis (Sections 3.1–3.3). Section 4 here uses the fixed-impact-parameter limit and the diagonals of two coupled PSD blocks to obtain a restricted dual obstruction. The result depends on the selected rows and on how EFT data are normalized.
2. Chiang, Huang and Weng, [*Cornering the Heterotic String*](https://arxiv.org/abs/2610.12318), impose six-point factorization and a scalar parity condition in four-dimensional $\mathcal N=4$ Einstein–Yang–Mills theory. Their bounds along a heterotic trajectory use relations among Wilson coefficients. The present analysis concerns four-point data with external gluon and gravity channels in a reduced model. It does not cover the additional higher-point conditions.
3. Albert, Knop and Rastelli, [*Where is tree-level string theory?*](https://arxiv.org/abs/2406.12959), study the planar supergluon bootstrap used for comparison in Section 5.

---

## 8. Limitations and open questions

1. **Numerical accuracy.** The second grid in [verification_report.json](verification_report.json) shows negative values down to $-6.09\times10^{-4}$ for the pure $hhhh$ candidate at $(7,8)$ and $-6.00\times10^{-4}$ for the coupled candidate with $\mathcal M^{(1)}=0$ at $(6,4)$. These are residuals on rescaled rows. They do not bound the error in an optimized objective. The sampled tests in Section 6 are diagnostics.
2. **Incomplete convergence.** With $\mathcal M^{(1)}$ free at $(6,4)$, the pure gluon run reached the cutting-plane cap and the coupled solver failed. The earlier coupled objective is withdrawn. The analytic argument in Section 4 uses no solver status or numerical tolerances.
3. **Primal question.** We have no construction here of a $Y=0,H>0$ amplitude for $SO(32)$ or $E_8$ in $D=10$. Tests of the small-$n_V$ candidate cover only finitely many levels. Even an isolated point at $Y=0$ would require a further argument about access from $Y>0$ in the presence of the nonlinear mixed pole relation.
4. **Additional mixed crossing rule.** With $ghgh(+-)\leftrightarrow gghh(+-)$ crossing, $2h_K+h_X\ge0$ alone does **not** imply $h_K\ge0$. For example, $h_K=-1$ and $h_X=2$ saturate just that inequality. Even at $c_G=0$ the old inference $h_C\equiv0$ would require excluding cancellations first. In Section 4.2 we prove $c_G\ge0$ for precisely the proposed shifts $W_{gh}^o=2h_K+h_X$, $S_{12}=-h_X$ with no added pole and the stated $gg$ and $hh$ diagonals unchanged. The proof uses the gluon color identity and singlet PSD to test the **sum** of the three transforms. **The full physical crossing case remains open.** We have not established that its kernel and pole content satisfy those hypotheses, or that $c_G\ge0$ for a more general extension.
5. **Color scope.** The six-channel calculation excludes $SO(3)$. The factorwise $E_8$ calculation assumes the leading color rows in Section 4.
6. **Polarizations.** The fixed-$e^i$ singlet model fails the $SO(32)$ heterotic check at $(n,J)=(2,0),(3,0)$ in $D=10$. A covariant $SO(9)$ projection and the full $SO(8)$ external-graviton matrices, including the high-energy behavior of the $gggh$ kernels, remain to be treated.

The open problem is whether the full coupled four-point amplitudes bound $G M^2/g_{\rm YM}^2$ without extra EFT input. Higher-point factorization, the Green–Schwarz anomaly constraint and other UV conditions are separate questions.

---

## 9. Files and reproduction

Run the following from the folder containing this document. The scripts write their outputs beside the source. The read-only audit uses this document and the certificate JSON.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 heterotic_and_sumrules.py
python3 prove_nogo.py
python3 fixed_ratio_certificate.py
python3 audit_fixed_ratio.py
python3 crosschecks.py
python3 coupled_bootstrap_numerics.py
python3 verify_certificates.py
python3 verify_certificates.py --series
```

* [heterotic_and_sumrules.py](heterotic_and_sumrules.py) produces [heterotic_summary.json](heterotic_summary.json) for Sections 2, 3 and 5.
* [prove_nogo.py](prove_nogo.py) produces [nogo_certificates.json](nogo_certificates.json) for Section 4.
* [fixed_ratio_certificate.py](fixed_ratio_certificate.py) produces [fixed_ratio_certificate.json](fixed_ratio_certificate.json) for the excluded normalization in Section 4.1. It can be run on its own with SymPy.
* [audit_fixed_ratio.py](audit_fixed_ratio.py) checks the table, sign tests and quotient in Section 4.1 using rational arithmetic independently of SymPy.
* [crosschecks.py](crosschecks.py) produces [crosschecks.json](crosschecks.json) with the heterotic moment sums and numerical kernel comparisons.
* [coupled_bootstrap_numerics.py](coupled_bootstrap_numerics.py) produces [bootstrap_results.json](bootstrap_results.json) and [dual_certs.npz](dual_certs.npz).
* [verify_certificates.py](verify_certificates.py) reads those last two files and produces [verification_report.json](verification_report.json). It can also be run on the supplied arrays without solving the programs again. The optional `--series` command reads that report and checks the four Bessel dips of Section 6.3.

The floating-point optimizations can vary with solver and linear algebra versions. See [README.md](README.md) for the environment and scope.
