# PC-008104 — Weight-four NMHV six-gluon symbols at order $(N_f/N_c)^2$

**Partial result.** Let $\rho=N_f/N_c$ and let $\mathcal H_6^{(2,2)}$ denote the coefficient of $\rho^2$ in the planar two-loop six-gluon hard function. Its weight-four symbol vanishes for `---+++` and `--+-++`. For `-+-+-+` it is a cyclic sum of three products of one-mass boxes with the rational spinor prefactor in Section 2.3. The three tensors have disjoint word supports, giving **1,056 words in 21 letters**. We specify an overall normalization and helicity phase below.

This addresses the quadratic flavour coefficient of the three NMHV orderings in the posted problem. The $\rho^0$ and $\rho^1$ weight-four tensors and their full prefactors remain open here. The MHV comparison and the cut tests in Section 3 serve as checks and constraints on the interpretation of the result.

## 1. Conventions and subtraction

**Kinematics.** All six gluons are outgoing, $p_i^2=0$, $\sum_i p_i=0$, with metric $(+,-,-,-)$. We write $s_{i\ldots j}=(p_i+\cdots+p_j)^2$ for consecutive legs and $s_{ij}=(p_i+p_j)^2$ for a pair. The operation $\mathcal T$ increases all labels by one modulo six. In the [six-point alphabet](https://arxiv.org/src/2602.02783v2/anc/definitions.m) we use

$$
(W_1,\ldots,W_9)=(s_{12},s_{23},s_{34},s_{45},s_{56},s_{61},s_{123},s_{234},s_{345}),
$$

$$
W_{15+i}=s_{i,i+1}-s_{i,i+1,i+2},\qquad
W_{21+i}=s_{i,i+1}-s_{i-1,i,i+1},\qquad 1\le i\le6.
$$

Complementary triples have the same invariant. Multiplicative constants in a letter drop out of the ordinary symbol. Rational prefactors sit outside the tensor, and period terms are invisible to the length-four symbol.

**Spinors and phases.** Use the momentum matrix $p_i=\lambda_i\tilde\lambda_i^T$ with $\det P=P^2$, and put

$$
J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
\langle ij\rangle=\lambda_i^T J\lambda_j,\qquad
[ij]=\tilde\lambda_j^T J\tilde\lambda_i,\qquad
s_{ij}=\langle ij\rangle[ji].
$$

Our polarization matrices are $\varepsilon_i^+=\lambda_r\tilde\lambda_i^T/\langle ri\rangle$ and $\varepsilon_i^-=\lambda_i\tilde\lambda_r^T/[ir]$, with common normalization factors suppressed. In [`rho2_weight4_symbols.py`](rho2_weight4_symbols.py) the determinant `sb(i,j)` is $[ji]$ in this notation. Thus the code uses the opposite sign for each negative-helicity polarization. Its `sP` in `K_kb_pmp_mpm` is $-P^2$, supplying the same overall minus sign for three negative helicities. Both sides of the cut comparison carry this phase. All relative signs between the three alternating channels are positive.

**Hard function.** We use massless fundamental Dirac quarks, leading colour with $\rho$ fixed, four-dimensional external helicities and the 't Hooft–Veltman prescription $D_s=D=4-2\epsilon$. In the normalization of [Liu et al., Section 3.3, Eqs. (3.7)–(3.11)](https://arxiv.org/pdf/2612.28225v1#page=12), the $\overline{\mathrm{MS}}$-renormalized amplitudes $\mathcal A^{(L)}$ give

$$
\mathcal H^{(2)}
=\lim_{\epsilon\to0}\big[
\mathcal A^{(2)}-\mathbf I^{(1)}(\epsilon)\mathcal A^{(1)}
-\mathbf I^{(2)}(\epsilon)\mathcal A^{(0)}\big].
$$

With $\beta_0=11/3-2\rho/3$, $N(\epsilon)=e^{\gamma_E\epsilon}/\Gamma(1-\epsilon)$, $L_i=\log(\mu^2/(-s_{i,i+1}-i0))$ and $\mu^2=1$, the Catani operators are

$$
\begin{aligned}
\mathbf I^{(1)}(\epsilon)
&=-N(\epsilon)\left(\frac{1}{\epsilon^2}+\frac{\beta_0}{2\epsilon}\right)\sum_{i=1}^6 e^{\epsilon L_i},\\
\mathbf I^{(2)}(\epsilon)
&=-\tfrac12(\mathbf I^{(1)}(\epsilon))^2
-\frac{\beta_0}{\epsilon}\mathbf I^{(1)}(\epsilon)
+\frac{N(\epsilon)}{N(2\epsilon)}
 \left(\frac{\beta_0}{\epsilon}+K_{\rm IR}\right)\mathbf I^{(1)}(2\epsilon)
+\frac{6H_g N(\epsilon)}{\epsilon}.
\end{aligned}
$$

Only the coefficients $[\rho]K_{\rm IR}=-10/9$ and $[\rho^2]H_g=5/27$ of these constants are needed here. The $\rho$ term of $\mathbf I^{(1)}$ starts at a simple pole. Thus $[\rho^2]\mathbf I^{(2)}$ has at most a double pole with rational leading coefficient, giving at most two kinematic logarithms at finite order. The $\rho^2$ part of $\mathbf I^{(1)}\mathcal A^{(1)}$ uses the one-quark-loop amplitude only through $O(\epsilon)$, of weight at most three. This bound also applies to the UV counterterm proportional to $\beta_0/\epsilon$ times the bare one-loop amplitude. The remaining UV term at this flavour order is proportional to $\beta_0^2/\epsilon^2$ times the tree. Consequently the length-four symbol in this sector comes from the bare two-loop diagrams.

For the supporting tests of Section 3 we use the roots of [Liu et al., Eq. (2.19)](https://arxiv.org/pdf/2612.28225v1#page=8),

$$
\begin{aligned}
r_1&=\sqrt{\lambda(s_{12},s_{34},s_{56})},& r_2&=\mathcal T(r_1),\\
r_3&=\sqrt{\lambda(s_{12},s_{36},s_{45})},&
r_4&=\mathcal T(r_3),\qquad r_5=\mathcal T^2(r_3),
\end{aligned}
$$

where $\lambda(a,b,c)=a^2+b^2+c^2-2ab-2ac-2bc$.

---

## 2. The quadratic flavour coefficient at weight four

### 2.1 Why only the kissing-box topology can contribute at weight four

Each factor of $N_f$ in a bare gluon diagram requires a closed quark loop. Two such loops exhaust the loop count. Shrinking each to a vertex therefore gives a tree. There is a unique gluon path between the loops, and their integrations factorize. Each gluon attachment to a loop away from this path consumes at least one external leg. Extra tree vertices may group external legs together or attach them along the path.

To see the weight bound, recall the [massless scalar integrals in Britto, Eqs. (3)–(6) and (10)](https://arxiv.org/pdf/1012.4493#page=5). A bubble has a simple pole and at most a single logarithm at finite order. A quark triangle with a massless external gluon also has finite weight at most one. Write $\gamma(v)=v_\mu\gamma^\mu$. Then for propagators $\ell+p,\ell,\ell-q$ with $p^2=0$, the shifted loop momentum is $\ell=k-x_1p+x_3q$. At $k=0$ the numerator vanishes when $x_3=0$, since the two momenta straddling the gluon are parallel to $p$ and

$$
\gamma(p)\gamma(\varepsilon_p)\gamma(p)=2(p\cdot\varepsilon_p)\gamma(p)-p^2\gamma(\varepsilon_p)=0.
$$

The factor $x_3$ cancels the corresponding endpoint factor in the Feynman denominator $-x_3(x_1(p+q)^2+x_2q^2)$. If also $q^2=0$, a second zero supplies $x_1$ by the same argument. Otherwise integrating the remaining linear denominator in the ratio $x_1/(x_1+x_2)$ yields at most one logarithm. The terms quadratic in $k$ after symmetric integration have a simple $\Gamma(\epsilon)$ pole and at most one finite logarithm. In the two-massless-leg case the vanishing constant term on the two triple-cut branches $\ell=c|p\rangle[q|$ and $\ell=c|q\rangle[p|$ is checked for all four helicity pairs by `rho2_weight4_symbols.py`.

A bubble or such a triangle times a second quark loop can give at most weight three. The finite product has weight at most $1+2$, and a simple pole selects at most weight three from the $O(\epsilon)$ coefficient of the other one-loop factor. The quark loops have no double soft-collinear pole. A soft quark propagator brings a power of its momentum in the numerator, and the collinear numerator at a massless gluon vanishes by the identity above. A self-energy on a massless external leg is scaleless.

Thus both loops need at least three external legs away from the connecting path. A triangle with three massive corners would need at least four on its side, leaving at most two for its partner. With six legs, both loops must therefore be boxes, each with three single external gluons, joined by one gluon propagator. Planarity gives the three partitions

$$
612\mid345\ (P^2=W_9),\qquad
456\mid123\ (P^2=W_7),\qquad
234\mid561\ (P^2=W_8).
$$

Each box has three massless corners. In its scalar reduction, the pole terms proportional to $(-Q^2)^{-\epsilon}/\epsilon^2$, $Q^2=s,t,P^2$, also occur in the one- and two-mass triangles. Their leading coefficients cancel for each scale because the quark current has no $\log(-Q^2)/\epsilon$ collinear pole. This removes the associated squared logarithms from the pole expansions. At generic kinematics the tensor reduction of a box uses at most three independent external vectors and is regular in $D$ at four dimensions. Coefficient corrections of order $\epsilon$ multiplying these poles leave at most a single logarithm. Hence the weight-two symbol comes from the finite one-mass box function times the four-dimensional box cut.

**Box convention.** Up to additive constants we take

$$
F^{1m}(s,t;P^2) = -\mathrm{Li}_2(1-s/P^2) - \mathrm{Li}_2(1-t/P^2) - \log(s/P^2)\log(t/P^2).
$$

For $x=s/P^2$ and $y=t/P^2$, the form with inverse ratios,
$\mathrm{Li}_2(1-1/x)+\mathrm{Li}_2(1-1/y)+\frac12\log^2(x/y)$, gives the same relative sign. Indeed $\mathrm{Li}_2(1-z)+\mathrm{Li}_2(1-1/z)=-\frac12\log^2 z$ for $z>0$, so the two individual squared logarithms cancel, leaving $-\log x\log y$ [Bern, Dixon and Kosower, Eqs. (4.38) and (4.40)](https://arxiv.org/pdf/hep-ph/9306240#page=20).

The rule $\mathcal S(\mathrm{Li}_2(1-x))=-x\otimes(1-x)$ gives

$$
\begin{aligned}
\mathcal S(F^{1m})
&=x\otimes(1-x)+y\otimes(1-y)-x\otimes y-y\otimes x\\
&=x\otimes\frac{1-x}{y}+y\otimes\frac{1-y}{x}.
\end{aligned}
$$

The function `F1m_std` in [`rho2_weight4_symbols.py`](rho2_weight4_symbols.py) returns **$-\mathcal S(F^{1m})$**. Its first loop adds the log shuffle and the next two subtract the dilogarithm tensors shown on the first line. The two overall minus signs cancel by bilinearity in

$$
\mathcal S(F_L^{1m} F_R^{1m})=\mathrm{sh}\big(\mathcal S(F_L^{1m}),\mathcal S(F_R^{1m})\big).
$$

Section 2.4 checks this convention against both ancillary files.

### 2.2 Quadruple cuts and helicity selection

Take three consecutive legs $(a,b,c)$ and $P=p_a+p_b+p_c$. Write the cut momenta with $q_1-q_2=p_a$, $q_2-q_3=p_b$, $q_3-q_4=p_c$. In the normalization used here the box current is

$$
C^\mu=\frac{1}{2s_{ab}s_{bc}}\sum_{\text{solutions}}
\mathrm{tr}\!\left[
\gamma(q_1)\gamma(\varepsilon_a)\gamma(q_2)\gamma(\varepsilon_b)
\gamma(q_3)\gamma(\varepsilon_c)\gamma(q_4)\gamma^\mu\right].
$$

The half-sum extracts the scalar-box coefficient and $s_{ab}s_{bc}$ strips the kinematic box denominator. Gauge invariance on the cut follows from $\gamma(q_i)\gamma(q_i-q_{i+1})\gamma(q_{i+1})=0$ for null $q_i,q_{i+1}$. Also $P=q_1-q_4$ implies $P\cdot C=0$.

For the first solution put

$$
u=\frac{\langle bc\rangle}{\langle ac\rangle},\qquad
v=-\frac{\langle ab\rangle}{\langle ac\rangle},\qquad
q_2=u\lambda_a\tilde\lambda_b^T,\qquad
q_3=v\lambda_c\tilde\lambda_b^T.
$$

The second exchanges undotted and dotted spinors, including in the two ratios. On the first solution the adjacent cut lines at $a,c$ share the undotted spinors of those legs, and at $b$ they share the dotted spinor. With the opposite polarization at any of these corners the neighboring slash product vanishes by antisymmetry. Thus only `+-+` survives on the first solution and only `-+-` on the second. This accounts for the six vanishing patterns `+++`, `++-`, `+--`, `-++`, `--+` and `---`.

For clarity, the surviving trace can be reduced using $\operatorname{adj}(\lambda\tilde\lambda^T)=(J\tilde\lambda)(J\lambda)^T$ in the two chiral blocks. With $\tilde q_1=\tilde\lambda_a+u\tilde\lambda_b$ and $\tilde q_4=v\tilde\lambda_b-\tilde\lambda_c$, the two terms in the current matrix on the first solution are

$$
C_{+-+}=\frac{\langle ab\rangle^2\lambda_c\tilde q_1^T
             +\langle bc\rangle^2\lambda_a\tilde q_4^T}{\langle ac\rangle^3}.
$$

Since $P=\lambda_a\tilde q_1^T-\lambda_c\tilde q_4^T$, this and the second solution can be written

$$
C_{+-+}=-U_{abc}JP,\qquad C_{-+-}=PJ\widetilde U_{abc},\qquad
U_{abc}=\frac{\langle ab\rangle^2\lambda_c\lambda_c^T+
                  \langle bc\rangle^2\lambda_a\lambda_a^T}{\langle ac\rangle^4},
$$

where $\widetilde U$ uses dotted spinors and square brackets. [`verify_cut_identities.py`](verify_cut_identities.py) checks these formulas and both contractions in Section 2.3 as symbolic matrix identities. For nonzero $\langle ac\rangle$ and $[ac]$, two independent spinor frame choices put the $a,c$ columns on the coordinate axes. The determinants, middle spinors and reference spinors remain symbolic. The trace calculation `C_box_dirac` checks both chiralities, the two branches, transversality and two choices of reference spinors at seed 3.

Joining the two currents with momenta $P$ and $-P$ gives $K^{\mathrm{kb}}=2 C_L\cdot C_R/P^2$ in our normalization. Both triples must alternate. The last column reports the **letter** counts in [Liu et al., Table 5](https://arxiv.org/pdf/2612.28225v1#page=18). Their word counts are in the text of Section 3.5.

| Helicity | `612\|345` ($W_9$) | `456\|123` ($W_7$) | `234\|561` ($W_8$) | Words | Letters | Table 5 |
|---|:-:|:-:|:-:|---:|---:|---:|
| `++++++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `-+++++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `--++++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `-+-+++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `-++-++` | nonzero | 0 | 0 | 352 | 9 | 9 |
| `---+++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `--+-++` | 0 | 0 | 0 | 0 | 0 | 0 |
| `-+-+-+` | nonzero | nonzero | nonzero | 1,056 | 21 | 21 |

### 2.3 Spinor prefactors and weight-four tensors

For rank-one matrices $X=x\tilde x^T$ and $Y=y\tilde y^T$ we have $2X\cdot Y=(x^TJy)(\tilde x^TJ\tilde y)$ by expanding $\det(X+Y)$. Thus the two terms in each current give four terms in the prefactor. Write

$$
\langle i|P|j]=\sum_{k\in\{a,b,c\}}\langle ik\rangle[kj].
$$

**NMHV.** For $(a^+,b^-,c^+)\mid(d^-,e^+,f^-)$ each contraction supplies a squared sandwich $(\lambda_i^T J P J\tilde\lambda_j)^2=\langle i|P|j]^2$. This gives

$$
\begin{aligned}
K_{\rm NMHV}(a,b,c\mid d,e,f)
=\frac{1}{P^2\langle ac\rangle^4[df]^4}
\big[&\langle ab\rangle^2[ef]^2\langle c|P|d]^2
     +\langle ab\rangle^2[de]^2\langle c|P|f]^2\\
    +{}&\langle bc\rangle^2[ef]^2\langle a|P|d]^2
     +\langle bc\rangle^2[de]^2\langle a|P|f]^2\big].
\end{aligned}
$$

Define the seed tensor

$$
B_9=\mathcal S\!\left(F^{1m}(s_{61},s_{12};s_{345})\,F^{1m}(s_{34},s_{45};s_{345})\right).
$$

In the conventions of Section 1 the NMHV answer is

$$
\begin{aligned}
\mathcal S_4\!\left(\mathcal H_6^{(2,2)}(---+++)\right)
&=\mathcal S_4\!\left(\mathcal H_6^{(2,2)}(--+-++)\right)=0,\\
\mathcal S_4\!\left(\mathcal H_6^{(2,2)}(-+-+-+)\right)
&=\sum_{j\in\{0,2,4\}}\mathcal T^j
\left[K_{\rm NMHV}(6,1,2\mid3,4,5)\,B_9\right].
\end{aligned}
$$

The even shifts preserve the external helicities. The table order $W_9,W_7,W_8$ corresponds to $j=0,4,2$. For the pure tensor alone, shifting by three just exchanges the two box factors. Thus the one-step shift of $B_9$ used in the code for $W_7$ agrees with $\mathcal T^4 B_9$. The prefactor must be shifted with its helicities.

**MHV normalization check.** For $(a^+,b^-,c^+)\mid(d^+,e^-,f^+)$ we use $P J P^T=P^2 J$. The contraction cancels the bridge denominator, giving

$$
\begin{aligned}
K_{\rm MHV}(a,b,c\mid d,e,f)
=-\frac{1}{\langle ac\rangle^4\langle df\rangle^4}
\big[&\langle ab\rangle^2\langle ef\rangle^2\langle cd\rangle^2
     +\langle ab\rangle^2\langle de\rangle^2\langle cf\rangle^2\\
    +{}&\langle bc\rangle^2\langle ef\rangle^2\langle ad\rangle^2
     +\langle bc\rangle^2\langle de\rangle^2\langle af\rangle^2\big].
\end{aligned}
$$

For `-++-++` the result is $K_{\rm MHV}(6,1,2\mid3,4,5) B_9$. The overall normalization is chosen so this $K_{\rm MHV}$ equals

$$
\mathrm{PT}_{14}\left[\frac{\langle23\rangle\langle56\rangle}
  {\langle25\rangle\langle36\rangle}(T_1+T_2)+T_3+T_4\right],\qquad
\mathrm{PT}_{ij}=\frac{\langle ij\rangle^4}{\prod_{k=1}^6\langle k,k+1\rangle}.
$$

Here $T_1,\ldots,T_4$ are the terms in `Rf2[12]` of [`ggggggmppmppNf2.m`](ref_data/ggggggmppmppNf2.m). The square bracket is the replacement given by [Liu et al., Eqs. (4.11)–(4.12)](https://arxiv.org/pdf/2612.28225v1#page=25). The script's historical labels `Eq60` and `Eq61` denote the uncorrected and corrected expressions respectively. Symbolic simplification gives zero for the difference with the corrected result. Dividing by $\mathrm{PT}_{14}\sum_iT_i$ instead gives $0.848551$ at the chosen undotted spinors. The MHV four-quark sewing check at seed 3 gives a common ratio $-1$ for the four orientations relative to their respective corrected terms.

### 2.4 Checks of the signs, coefficients and limits

**Single boxes.** [`verify_box_sign.py`](verify_box_sign.py) reads the relative sign in Section 2.1, the `F1m_std` docstring and [`result.json`](result.json). It expands the symbol by multilinearity and checks the signed rows `W9_left` and `W9_right` in that file. For example, the left factor of $B_9$ is

$$
\frac{W_6}{W_9}\otimes\frac{W_{21}}{W_1}
+\frac{W_1}{W_9}\otimes\frac{W_{22}}{W_6}.
$$

The left and right factors each give eight signed words. They agree respectively with the tensors multiplying `Nf[3]` and `Nf[4]` in `oneloopmppmppNf1` of [`ggggggoneloop.m`](ref_data/ggggggoneloop.m). The program checks `F1m_std` against the negative of each individual factor in all three channels.

**Counting the words.** Each factor has four words starting with the mass letter $m=W_9$ and four without $m$. The two alphabets share only $m$, which never occurs in the second slot. Unless both words start with $m$, the letters identify their factor uniquely. For each pair $(m,A),(m,B)$ there are four distinct interleavings instead of six, since $mmAB$ and $mmBA$ each occur twice with equal signs. Thus $6\cdot8^2-2\cdot4^2=352$ words survive.

**Coefficient check.** The program enumerates all six interleavings, adds multiplicities and drops zero coefficients. All **352 signed coefficients** of $B_9$ agree with the tensor in [`ggggggmppmppNf2.m`](ref_data/ggggggmppmppNf2.m). Its nine letters have indices $\{1,3,4,6,9,18,21,22,25\}$. This comparison is independent of the rational prefactor correction in Section 2.3.

| Sign of log product with both dilogs negative | Words per channel | Pairwise overlaps | Distinct words | Coefficient of $W_9^{\otimes4}$ in the seed |
|---|---:|:-:|---:|---:|
| Minus, Section 2.1 | 352 | $(0,0,0)$ | 1,056 | 0 |
| Plus, control only | 589 | $(0,0,0)$ | 1,767 | 96 |

For a short diagnostic, reversing only the log sign adds $2(x\otimes y+y\otimes x)$. This gives each seed factor coefficient $4$ on $W_9\otimes W_9$, generating $6\cdot4^2=96$ on the all-$W_9$ word. The reference has no such word. In the corrected alternating sum the first entries are $W_1,\ldots,W_9$, and all 21 letters $\{W_1,\ldots,W_9,W_{16},\ldots,W_{27}\}$ occur as second entries.

**Integrability.** Each dilogarithm gives $d\log x\wedge d\log(1-x)=0$ or its $y$ analogue. The two mixed wedges cancel. Shuffling preserves integrability, and the projection modulo products vanishes. [`rho2_weight4_symbols.py`](rho2_weight4_symbols.py) checks the weight-two wedges symbolically and records the product checks in [`rho2_results.json`](rho2_results.json).

**Prefactors.** At seeds `1, 3, 7, 13, 23, 37` the ratio of the cut contraction $2C_L\cdot C_R/P^2$ to its closed form equals 1 in exact arithmetic for `-++-++` and all three `-+-+-+` channels. The undotted spinors are fixed across seeds. At seed 3 the code checks the little-group factor $\prod_j t_j^{-2h_j}$, parity with box interchange, and simultaneous reflection of the two boxes.

**Limits.** For $p_6\to\tau p_6$ with both spinors scaled by $\sqrt{\tau}$, the three prefactors in table order scale as $\tau^{-1},\tau^{-1},\tau$. In the first two channels the box containing leg 6 has $(x,y)\to(0,1)$ or $(1,0)$ and tends to $-\pi^2/6$ in the convention of Section 2.1. The constant has zero symbol, so there is no length-four contribution to the leading $1/\tau$ coefficient. In the third channel the prefactor suppresses the logarithmic growth. In the separate holomorphic collinear test $\langle12\rangle\to0$ with $[12]$ fixed, the script adjusts $\tilde\lambda_4,\tilde\lambda_5$ to conserve momentum. At $\langle12\rangle=10^{-6}$ it gives $|K_{\rm NMHV}|\simeq0.00121,0.815,0.000530$ in the same channel order.

---

## 3. Supporting cuts and the limits of the classification

These tests concern possible structures in the other flavour sectors. They are independent of the product in Section 2. The calculations use [`nmhv_ls_classification.py`](nmhv_ls_classification.py) and are recorded in [`nmhv_ls_results.json`](nmhv_ls_results.json).

### 3.1 One-loop box cuts

At the rational point `make_6pt(3)` we sum the products of corner trees on each cut solution and take their half-sum. The calibration uses the first solution of the `-+-+++` two-mass-easy box $(2,(3,4),5,(6,1))$. With $R,S$ the `R[3]` and `Nf[3]` expressions of [`ggggggoneloop.m`](ref_data/ggggggoneloop.m), $B$ the box normalization `box_norm`, and $\mathrm{PT}=\mathrm{PT}_{13}$, the ratios are

$$
\frac{g}{\mathrm{PT}\,R B}=-1,\qquad
\frac{q}{\mathrm{PT}\,S B}=1,\qquad
\frac{g-4q+6s}{\mathrm{PT}\, B}=-1.
$$

Here $g,q,s$ are the gluon, quark and scalar state sums in the code, and the combination $g-4q+6s$ is the supersymmetric check. A one-mass gluon cut also gives $g/(\mathrm{PT}\,B)=-1$.

The table counts nonzero half-sums at this point for each of the six one-mass, six two-mass-hard and three two-mass-easy planar boxes, in that order.

| Helicity | Gluon `(1m, 2mh, 2me)` | Quark `(1m, 2mh, 2me)` | Scalar `(1m, 2mh, 2me)` | $\mathcal{N}=4$ `(1m, 2mh, 2me)` |
|---|:-:|:-:|:-:|:-:|
| `---+++` | `(6, 6, 0)` | **`(0, 0, 0)`** | **`(0, 0, 0)`** | `(6, 6, 0)` |
| `--+-++` | `(6, 6, 0)` | `(2, 3, 0)` | `(2, 3, 0)` | `(6, 6, 0)` |
| `-+-+-+` | `(6, 6, 0)` | `(6, 6, 0)` | `(6, 6, 0)` | `(6, 6, 0)` |
| `--++++` | `(6, 0, 3)` | `(0, 0, 0)` | `(0, 0, 0)` | `(6, 0, 3)` |
| `-+-+++` | `(6, 0, 3)` | `(2, 0, 1)` | `(2, 0, 1)` | `(6, 0, 3)` |
| `-++-++` | `(6, 0, 3)` | `(2, 0, 2)` | `(2, 0, 2)` | `(6, 0, 3)` |

The absence of two-mass-easy cuts for these NMHV orderings has a helicity explanation. On a generic cut the two opposite three-point corners have the same chirality. For example, if the cut line at the first massless corner shares its undotted spinor with that leg, the null condition at the opposite corner generically selects the same type of solution. Opposite chiralities would require the intervening massive momentum $K$ to obey $\langle i|K|j]=0$ or its parity conjugate. Each four-point corner needs two negative signs. Two three-point corners of the same type supply either two or four negative signs in total. Subtracting one negative sign per internal line leaves two or four external negatives, excluding NMHV. For a quark or scalar loop, the two massless legs must have the same helicity and each four-point corner needs one negative and one positive external gluon, with the same consequence.

For `---+++` a one-mass quark or scalar box would need three alternating consecutive helicities, and a two-mass-hard one would need two disjoint mixed-sign adjacent pairs at its massive corners. The two sign boundaries of `---+++` leave legs 2 and 5, which are not adjacent as required for the remaining two corners. Thus neither configuration is available.

### 3.2 Numerical three-mass triangle tests

At the same point the two groupings $(12\,|\,34\,|\,56)$ and $(23\,|\,45\,|\,61)$ have $\lambda=r_i^2$ equal to $73744$ and $29169$, respectively. For each species the script estimates the constant term on each branch of the [Forde triple cut](https://arxiv.org/abs/0704.1835) by a 48-node Cauchy sum on $|t|=10^6$ at 160 decimal digits. It uses $c_3=-(b_1+b_2)/2$ for the two estimates $b_1,b_2$. The following are rounded absolute values. The last two columns are denominator valuations of the PSLQ candidates in gluon, quark, scalar order, as explained below.

| Helicity | Root | $\lvert c_3^g\rvert$ | $\lvert c_3^q\rvert$ | $\lvert c_3^s\rvert$ | $\lvert c_3^g-4c_3^q+6c_3^s\rvert$ | $v_p(\mathrm{den}\,c_3)$ | $v_p(\mathrm{den}[(b_1-b_2)r_i])$ |
|---|---|---:|---:|---:|---:|:-:|:-:|
| `---+++` | `r_1`, `r_2` | $\le 2\times 10^{-162}$ | `0` | `0` | $\le 2\times 10^{-162}$ | — | — |
| `--+-++` | `r_1` | $1.3\times 10^{-163}$ | `0` | `0` | $1.3\times 10^{-163}$ | — | — |
| `--+-++` | **`r_2`** | `94.69` | `81.55` | `38.59` | $1.6\times 10^{-144}$ | **3, 3, 3** | **0, 0, 0** |
| `-+-+-+` | **`r_1`** | `0.5244` | `0.1861` | `0.03664` | $2.8\times 10^{-142}$ | **3, 3, 3** | **0, 0, 0** |
| `-+-+-+` | **`r_2`** | `2.194` | `1.224` | `0.4507` | $5.2\times 10^{-145}$ | **3, 3, 3** | **0, 0, 0** |
| All 3 MHV | `r_1`, `r_2` | `0` | `0` | `0` | `0` | — | — |

The script applies PSLQ to the real parts of $c_3$ and $(b_1-b_2)r_i$ with tolerance $10^{-65}$ and coefficient bound $10^{45}$. For each of the nine nonzero entries it finds a rational candidate without rescaling by $\lambda$. The largest prime factors of $73744=2^4\cdot11\cdot419$ and $29169=3^2\cdot7\cdot463$ are $419$ and $463$. In all nine cases the exponent of that prime in the candidate denominator is 3 for $c_3$ and 0 for $(b_1-b_2)r_i$. The largest residual in the supersymmetric combination is about $2.8\times10^{-142}$.

As a check on the estimates, [`verify_triangle_point.py`](verify_triangle_point.py) works at this same point in $\mathbb Q(\sqrt{\lambda})$. With $v=1/t$ each internal angle spinor is linear in $v$ and the product of the three tree denominators is $v^3 D(v)$ with $D(0)\ne0$. For a numerator $N(v)$ the branch constant is therefore $[v^3]\,N(v)/D(v)$. For all nine nonzero coefficients, exact series division on both branches gives magnitudes that round to the stored values and confirms the denominator exponents. The tiny gluon entries for `---+++` and for `--+-++` at $r_1$ correspond to exact zeros at this point.

At a single rational point, $\lambda^{-3}\mathbb Q=\mathbb Q$ for $\lambda\ne0$. The valuations do not establish a generic pole order. In the normalization $\Phi^{(1)}=r_i I_3^{3m}$ the coefficient of $\Phi^{(1)}$ is $c_3/r_i$. A further $\lambda^{-3}$ pole in $c_3$ would give a factor $r_i^{-7}$, which remains conditional.

As a tree-level check at the same point, the `[1,6>` and `[3,4>` BCFW shifts for `---+++` give a ratio of 1, and the ratio to the two-term expression `t_a + t_b` in the script is also 1.

### 3.3 Double-triangle helicity counts and the eleven additional letters

We use the five-propagator double triangles of [Liu et al., Fig. 4 and Table 6](https://arxiv.org/pdf/2612.28225v1#page=19). The representative `DP 197` has momenta grouped as $(12\,|\,45\,|\,3,6)$ with root $r_3$. The next two cyclic images have groupings $(23\,|\,56\,|\,4,1)$ and $(34\,|\,61\,|\,5,2)$ and roots $r_4,r_5$. They correspond to `DP 187` and a relabelled `DP 197` respectively.

For the representative, let $e_i=\pm1$ be the six external helicity signs. The five internal signs $h_j=\pm1$ carry the propagator indices $j=1,3,5,7,9$. A cut line has opposite outgoing signs at its two ends. The four vertices require

$$
\begin{aligned}
e_1+e_2-h_1+h_3&=0,&e_4+e_5-h_7+h_9&=0,\\
e_3-h_3-h_5-h_9&=0,&e_6+h_1+h_5+h_7&=0.
\end{aligned}
$$

The sum forces $\sum e_i=0$. In a vertex with one quark pair the two fermionic signs must also be opposite. This gives $h_1=h_3=-h_5$ for a left quark triangle and $h_7=h_9=-h_5$ for a right one. For a quark loop on the perimeter the outgoing pairs are $(-h_1,h_3)$, $(-h_3,-h_9)$, $(h_9,-h_7)$ and $(h_7,h_1)$, hence **$h_3=h_1=-h_9=-h_7$**. In particular, both paired external corners must have opposite helicities in that case. The other two external signs then fix $h_5$, leaving two choices for the perimeter signs.

The tuples count assignments for gluons, a left quark triangle, a right quark triangle and a perimeter quark loop, in that order. `dt_valid_assignments` enumerates the $2^5$ sign choices. These are necessary helicity tests before colour projection. In particular the perimeter count alone does not imply a leading-colour contribution.

| Helicity | $r_3$ | $r_4$ | $r_5$ |
|---|:-:|:-:|:-:|
| `---+++` | `(1, 0, 0, 0)` | `(1, 0, 0, 0)` | `(3, 2, 2, 2)` |
| `--+-++` | `(2, 0, 2, 0)` | `(2, 2, 0, 0)` | `(3, 2, 2, 2)` |
| `-+-+-+` | `(3, 2, 2, 2)` | `(3, 2, 2, 2)` | `(3, 2, 2, 2)` |
| All three MHV | `(0, 0, 0, 0)` | `(0, 0, 0, 0)` | `(0, 0, 0, 0)` |

There is no pair of edge-disjoint quark cycles in this cut graph. Its cycles have edge sets $\{1,3,5\}$, $\{5,7,9\}$ and $\{1,3,7,9\}$, which intersect pairwise. Thus this cut cannot support the two independent quark loops of Section 2.

For the letters of [Liu et al., Eqs. (3.19)–(3.20)](https://arxiv.org/pdf/2612.28225v1#page=19), momentum conservation gives $s_{36}=s_{12}+s_{45}-s_{123}-s_{345}$. Consequently

$$
r_3^2=(s_{123}+s_{345})^2-4s_{12}s_{45}.
$$

Writing $W=(A-r_3)/(A+r_3)$, the product of numerator and denominator is $A^2-r_3^2$. Taking $A=s_{123}+s_{345}$, $s_{123}-s_{345}$ and $s_{123}+s_{345}-2s_{12}$ gives $4s_{12}s_{45}$, $-4W_{49}$ and $4s_{12}s_{36}$ for $W_{167}, W_{170}, W_{173}$ respectively, with $W_{49}=s_{123}s_{345}-s_{12}s_{45}$. The script factors these expressions symbolically.

The middle columns below give the root and one source integral per group from [Liu et al., Table 6](https://arxiv.org/pdf/2612.28225v1#page=19). The last column summarizes the separate checks here.

| Letters | Root | DP integral and first weight | Cut evidence |
|---|---|---|---|
| $W_{118}$ | $r_1$ | `257`, $D_1 D_3 D_5^2 D_8$, $w=3$ | One-loop three-mass signal in `-+-+-+` |
| $W_{119}$ | $r_2$ | `249`, $D_2 D_4 D_5^2 D_7$, $w=3$ | One-loop three-mass signal in `--+-++` and `-+-+-+` |
| $W_{167},W_{170},W_{173}$ | $r_3$ | `197`, $D_1 D_3 D_5 D_7 D_9$, $w=4$ | Gluon assignments in all three NMHV cases |
| $W_{168},W_{171},W_{174}$ | $r_4$ | `187`, $D_2 D_4 D_5 D_6 D_8$, $w=4$ | Gluon assignments in all three NMHV cases |
| $W_{169},W_{172},W_{175}$ | $r_5$ | `197` with permutation `165432`, $w=4$ | Gluon assignments in all three NMHV cases |

The first two integrals have numerators $r_i/\epsilon$ and the last three have numerators $r_i$, up to the basis normalization. Neither the one-loop tests nor the assignment counts determine the residues of these two-loop integrals.

---

## 4. Reproduction

Run from the directory containing `solution.md` with Python 3.9 or later, SymPy and mpmath. The checks were run with Python 3.10.19, SymPy 1.14.0 and mpmath 1.3.0. Leave assertions enabled. The first command checks the box sign, using the bundled data.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B verify_box_sign.py
python3 -B verify_cut_identities.py
python3 -B rho2_weight4_symbols.py
python3 -B nmhv_ls_classification.py
python3 -B verify_triangle_point.py
```

| Program | Checks and output |
|---|---|
| [`verify_box_sign.py`](verify_box_sign.py) | Single-box signs, both log signs in Section 2.4 and the signed $W_9$ coefficients. |
| [`verify_cut_identities.py`](verify_cut_identities.py) | Symbolic branch, chirality, transversality and current contraction checks in Sections 2.2–2.3. |
| [`rho2_weight4_symbols.py`](rho2_weight4_symbols.py) | Cuts, prefactors, symmetry and limit tests, symbol checks in [`rho2_results.json`](rho2_results.json). |
| [`nmhv_ls_classification.py`](nmhv_ls_classification.py) | Supporting cut tests and letter identities in [`nmhv_ls_results.json`](nmhv_ls_results.json). |
| [`verify_triangle_point.py`](verify_triangle_point.py) | Compares the numerical triangle table with exact Laurent coefficients at the same point. |

The inputs [`ggggggmppmppNf2.m`](ref_data/ggggggmppmppNf2.m) and [`ggggggoneloop.m`](ref_data/ggggggoneloop.m) are bundled in `ref_data/` from the ancillary files of [arXiv:2602.02783v2](https://arxiv.org/abs/2602.02783v2). No Mathematica installation or network access is needed.

---

## 5. Relation to earlier results and open questions

[Carrôlo et al.](https://arxiv.org/abs/2510.20565v2) bootstrapped the adjacent-negative MHV case. Their [extended MHV calculation](https://arxiv.org/abs/2602.02783v2) gives the `-++-++` product used here as a comparison. [Liu et al., Section 3.5](https://arxiv.org/pdf/2612.28225v1#page=20) report numerical-point symbols at $P_1,P_2$, including the quadratic-flavour vanishing pattern, the two word counts and the vanishing projection modulo shuffles. The comparison here uses these counts and the MHV tensor and prefactor. We have not compared the full NMHV coefficients at $P_1,P_2$.

The contribution here is the analytic spinor prefactor and tensor for the alternating NMHV ordering at $\rho^2$, together with the cut explanation of the two zeros. The overall convention is stated in Sections 1 and 2.3. This analysis does not fix the $\rho^0$ or $\rho^1$ weight-four NMHV symbols or their possible algebraic prefactors. It also leaves lower weights and period terms outside the claim. The supporting tests in Section 3 do not amount to a two-loop leading-singularity classification.
