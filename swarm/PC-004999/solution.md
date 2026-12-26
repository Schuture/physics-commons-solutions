# PC-004999. Modular quark flavor and a conditional cancellation of the strong CP phase

**Verdict — partial result**

## 1. Summary

An $S'_4$ quark texture with generalized CP can fit the quark data and give a real matched holomorphic invariant. For the representations in Section 5, the two determinants are
$$
\det Y^u=-\frac{288}{5}\alpha_u\beta_{u2}\gamma_u\,\eta^{24},\qquad
\det Y^d=-288\alpha_d\beta_d\gamma_{d2}\,\eta^{24}.
$$
Neither requires a relation among the real coefficients. The same texture, **after canonical normalization**, fits the eight dimensionless GUT-scale targets and the top and bottom masses at $\tau_*=-0.47462628480304647+0.9234481320858098i$. It gives $\delta_{\rm CKM}=+69.30^\circ$, $J=+2.87651\times10^{-5}$ and an eight-term $\chi^2=1.18735\times10^{-21}$. The largest absolute canonical coefficient ratio in this basis is $748.71$.

In the level-one supergravity example with a threshold-free pure $\mathrm{SU}(3)_h$ condensate, $\mathcal A_3=27$, $\chi_3^\rho=1$, $\widetilde B_3=24$ and $\delta_{\rm GS}=-3$. The specified metric and condensate yield $F^\tau=0$. With real gauge and condensate constants, the positive overall sign, aligned gluino phase, real Higgs product and no independent colored threshold phase, the matched angle vanishes at this order. The positive normalization factors do not change this phase.

For a nonzero hidden threshold $\widetilde B_h=-12$ the two anomaly tests give $\widetilde B_3=12$ and $\delta_{\rm GS}=-15$. At $\tau_*$ the tree expression for the gluino contribution $3\arg(M_3\mathscr W_0)$ gives $+9.53\times10^{-5}$ rad. The Kähler and matter-metric combination in Section 6.2 cancels this phase in the stated ansatz when **both** moduli derivatives are included. The isolated derivative terms in two quark-mass insertions give $3.65\times10^{-6}$ and $1.36\times10^{-5}$. With the matter-metric terms and an aligned gluino at fixed mass magnitude, the same splitting and running estimates become zero and $1.64\times10^{-5}$. These are checks of individual terms, with no full soft-term matching.

**What remains open.** The data do not establish that flavor requires these particular weights and representations. The example also needs vacuum stabilization, phase alignment and control of allowed Higgs-sector operators. Even with $F^\tau=0$, a modular-invariant Giudice–Masiero term can shift the angle by order unity. Thus this construction does not demonstrate $|\bar\theta|\lesssim10^{-10}$ as a radiatively stable consequence of the independent flavor explanation.

## 2. Relation to the problem and prior work

The problem asks whether the structure needed for an independent phenomenon also protects strong CP. We address the quark-flavor route. The zero-weight approach of [Feruglio et al. (2024)](https://arxiv.org/abs/2406.01689) and the string-inspired approach of [Feruglio et al. (2025)](https://arxiv.org/abs/2505.20395) illustrate the role of modular assignments and gauge thresholds. The dark-sector model of [Câmara, Joaquim and Valle](https://arxiv.org/abs/2303.00705) concerns a different route. We draw no conclusion about dark-matter constructions.

We use the finite-character test, supergravity invariant and condensate matching of [Liu, Ratz and Stewart](https://arxiv.org/html/2608.13796v1). Their example ties cusp hierarchies to strong CP, with only two quark coefficients and a complex modulus. Here we check some existing textures (Section 4) and give one explicit $S'_4$ texture with four real coefficients per sector (Section 5). The mathematical point of Section 3 is to distinguish two mechanisms. A modular-form space may force a power of $\eta$, or the row structure may enforce that power even when the ambient space is larger. Our weight-12 determinants use the second mechanism.

## 3. Conventions, modular forms and anomaly matching

Use the generators $S_{\rm mod}=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ and $T=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$, with $j_\gamma=c\tau+d$, $q=e^{2\pi i\tau}$ and
$\eta(\tau)=e^{i\pi\tau/12}\prod_{m\ge1}(1-q^m)$.
In representations we shorten $S_{\rm mod}$ to $S$, distinct from the chiral dilaton $S$. We use
$$
\eta^2(\gamma\tau)=\chi_\eta(\gamma)j_\gamma\eta^2(\tau),\qquad
\chi_\eta(T)=e^{i\pi/6},\qquad \chi_\eta(S_{\rm mod})=-i.
$$
The convention $-S_{\rm mod}$ gives $+i$ on that generator and the same character congruences. $E_4,E_6$ denote the normalized Eisenstein series and $\Delta=\eta^{24}=(E_4^3-E_6^2)/1728$.

**Theorem 1.** For integer $K\ge0$ and $0\le n\le11$, the space of weight-$K$ forms on $\mathrm{SL}(2,\mathbb Z)$ with character $\chi_\eta^n$, holomorphic also at the cusp, satisfies
$$
M_K(\mathrm{SL}(2,\mathbb Z),\chi_\eta^n)=\mathbb C\,\eta^{2K}
\quad\Longleftrightarrow\quad K\le11\ \text{and}\ n\equiv K\pmod{12}.
$$

*Proof.* Membership of $\eta^{2K}$ requires $n\equiv K$ by $T$. Since $\eta$ has no zero in the upper half-plane and the expansion of a holomorphic form starts at $q^{n/12}$ or later, division by $\eta^{2n}$ gives an ordinary holomorphic form of weight $K-n$. If $K\le11$ and $n=K$, the quotient has weight zero and is constant on the compactified modular curve. For $K\ge12$ and $n\equiv K$, $\eta^{2(K-12)} E_4^3$ belongs to the same space and has lower cusp order than $\eta^{2K}$. The two forms are independent. $\square$

The script also checks the criterion for $0\le K\le24$ using the $E_4,E_6,\eta^2$ monomials of [Liu et al., Appendix A](https://arxiv.org/html/2608.13796v1#A1). The statement specifies the spanning form. One-dimensional spaces with other spanning forms can occur.

**Corollary 1 (color and hidden matching).** Use
$$
\begin{aligned}
K&=K_0+\sum_I y^{-k_I}|\Phi^I|^2,\qquad
K_0=-\ln Y-\ln y,\qquad y=2\,\mathrm{Im}\,\tau,\\
Y&=S+\bar S-\frac{\delta_{\rm GS}}{8\pi^2}\ln y,\qquad
f_3=S+\frac{\widetilde B_3}{8\pi^2}\ln\eta^2+c,
\end{aligned}
$$
with $Y>0$, real $c$, $k_{\mathscr W}=1$, weight-zero trivial Higgs multiplets and $\kappa_3=1$. In the explicit Green–Schwarz frame $S$ shifts by $-\delta_{\rm GS}\ln j_\gamma/(8\pi^2)$. For the minimal colored matter of the supersymmetric Standard Model define
$$
K_Y=K_u+K_d=\sum_{i=1}^3(2k_{Q_i}+k_{u^c_i}+k_{d^c_i}-2),
$$
where $K_q$ is the weight of $\det Y^q$. With fundamental index $1/2$, $C_3=3$ and total matter index $6$, the continuous anomaly coefficient is
$$
\mathcal A_3=3-6+\sum_i(2k_{Q_i}+k_{u^c_i}+k_{d^c_i})=K_Y+3.
$$
For $\det Y^q=c_q\eta^{2K_q}$ with real nonzero $c_q$, covariance gives $(\chi_3^\rho)^{-1}=\chi_\eta^{K_Y}$. The two conditions of [Liu et al., Eqs. (13a)–(13b)](https://arxiv.org/html/2608.13796v1#S2.SS2) therefore require
$$
\widetilde B_3\equiv K_Y\pmod{12},\qquad
\widetilde B_3-\delta_{\rm GS}=K_Y+3 .
$$
These fix a congruence and a difference. Shifting all $k_Q$ by the same amount and shifting all $k_{q^c}$ oppositely changes neither.

For the threshold-free pure $\mathrm{SU}(3)_h$ example at level one the hidden equation fixes $\delta_{\rm GS}=-3$, hence $\widetilde B_3=K_Y$. With real nonzero $A$, $\mathscr W_0=A e^{-8\pi^2S/3}$ and no other divisors, the holomorphic invariant is
$$
A_{\rm SG}=e^{-8\pi^2 f_3}\det(Y^uY^d)\mathscr W_0^{-3}
          =c_uc_d\,e^{-8\pi^2c} A^{-3}.
$$
For a nonzero hidden threshold its $\eta$ dependence must be included in $\mathscr W_0$ as in Section 6.2. In the angle convention used here the additional phases, before further mass corrections, are $3\arg(M_3\mathscr W_0)$ and $3\arg(v_uv_d)$ relative to $\arg A_{\rm SG}$. Alignment modulo $\pi$ leaves a discrete sign to fix. A zero determinant would make the phase test inapplicable.

## 4. Determinant checks on existing flavor textures

The comparisons use holomorphic Yukawas with real row scales and Higgs vevs stripped off, in the bases implemented in `verify_pc004999.py`. The phase of a displayed factor is a diagnostic before gauge and gluino matching. A power of $\eta$ generally has a phase at complex $\tau$. The cancellation requires the other factors in $A_{\rm SG}$.

| Source | Determinant or factor in this normalization | Check |
|---|---|---|
| [Okada and Tanimoto](https://arxiv.org/html/1905.13421v6), down sector | $E_6$ | $\arg E_6=0.52680$ rad at $-0.038+1.05i$ |
| [Petcov and Tanimoto, near $\omega$](https://arxiv.org/html/2212.13336v2) | $E_4^3$ per sector for arbitrary $g_q$ | $\arg E_4^6=0.96491$ rad at $\omega+0.03188+0.02151i$, $\omega=e^{2\pi i/3}$ |
| [Petcov and Tanimoto, near the cusp](https://arxiv.org/html/2306.05730v2) | $+1728\,\eta^{24}$ per sector for arbitrary $g_q$ | $J=1.95\times10^{-10}$ with the rounded real inputs of Table 2 |
| [Liu, Yao and Ding](https://arxiv.org/html/2006.10722v2), VII/VIII down texture | $-\sqrt2\,\gamma_{d2} E_6\eta^6$ in the weight-6 basis of Section 5.1 | $\arg(E_6\eta^6)=0.08197$ rad at $0.0617+1.5127i$ |
| [Centelles Chuliá et al.](https://arxiv.org/html/2606.25027v2), H1–H5 | Proportional to $\eta^{12}$ | H2 and H5 give $32\eta^{12}$ in the tested basis at $0.21+1.37i$ |
| [Feruglio et al.](https://arxiv.org/html/2505.20395v2#S2.SS2), illustrative Eisenstein matrix | $-\frac{250}{691}(E_4^3-E_6^2)^2$ | $\propto\Delta^2$ at the specified coefficient ratios, checked at $-0.286+1.096i$ |

For the $A_4$ rows the polynomial relation is $Y_2^2+2Y_1Y_3=0$. In the cusp model's Eq. (31), the $g_q$ term in the first row is $g_q E_4$ times the third row. Removing it leaves determinant $-(Y_3^2+2Y_1Y_2)^3$ by reduction with this relation. The bracket has weight 4, character $\chi_\eta^4$ and leading term $-12 q^{1/3}$, so Theorem 1 gives $-12\eta^8$. Restoring the row constants yields $1728\,v_q^3\hat\alpha'_q\hat\beta_q\hat\gamma_q\eta^{24}$. At $\tau=-0.493+2.459i$, using the row scales $(1,\beta_q/(\alpha'_q y),\gamma_q/(\alpha'_q y^2))$ and $(\beta_q/\alpha'_q,\gamma_q/\alpha'_q,g_q)=(2.43,1.07,-11.8)$ for up and $(3.33,0.98,-0.70)$ for down, the script gives $(|V_{us}|,|V_{cb}|,|V_{ub}|)=(0.22459,0.07863,0.003660)$. The small $J$ here is a property of this point.

For the level-4 comparison the row weights are $(1,2,6)$. We use the basis in Section 5.1 so that the term proportional to $\gamma_{d1}$ repeats the second row times $E_4$. Coefficient labels and the numerical prefactor depend on the choice of the two weight-6 basis vectors. The $E_6$ zero is independent of that choice. An $E_6$ or $E_4$ factor introduces an interior zero, so an $\eta$ threshold alone does not remove its divisor.

For H1–H5, Table 2 of Centelles Chuliá et al. gives the leading singular-value powers in $|q|^{1/N}$. Their sums are $4$ for $N=8$ and $8$ for $N=16$, including the common power in H3. Thus the determinant has order $1/2$ at the cusp and weight 6. Its character is fixed by the leading $q^{1/2}$ term, and Theorem 1 applies. This is an example of a determinant power tied to a hierarchy pattern. No general exclusion of quark fits follows from parameter counting.

For the last row the special Hankel matrix has $E_8=E_4^2$, $E_{10}=E_4 E_6$ and $E_{12}=(441 E_4^3+250 E_6^2)/691$. The weights alone permit other coefficient choices. We compare the given example without assigning any particular number of independent tunings.

## 5. A ten-real-parameter $S'_4$ quark example

### 5.1 Basis of level-4 modular forms

Use the level-4 space of [Liu, Yao and Ding, Eqs. (14)–(19) and Appendix B](https://arxiv.org/html/2006.10722v2#S3), in a basis diagonalizing $T$. Define
$$
e_1=\frac{\eta^4(4\tau)}{\eta^2(2\tau)},\qquad
e_2=\frac{\eta^{10}(2\tau)}{\eta^4(4\tau)\eta^4(\tau)},\qquad
e_3=\frac{\eta^4(2\tau)}{\eta^2(\tau)},\qquad
(x,w,z)=(e_2,2\sqrt2\, e_3,4 e_1).
$$
The denominator of $e_3$ here follows Eq. (14) and the $q^{1/4}$ term of Eq. (18). Using $\eta^2(2\tau)$ as printed in Eq. (17) would give $q^{1/6}$. The relation $w^2=2xz$ follows immediately. We use $w$ in these polynomials to distinguish it from $y=2\,\mathrm{Im}\,\tau$.

For $X=(x,w,z)^T$, $X(\gamma\tau)=j_\gamma\rho_0(\gamma)X(\tau)$, with
$$
\rho_0(T)=\operatorname{diag}(1,i,-1),\qquad
\rho_0(S)=-i\begin{pmatrix}
1/2&1/\sqrt2&1/2\\
1/\sqrt2&0&-1/\sqrt2\\
1/2&-1/\sqrt2&1/2
\end{pmatrix}.
$$
Use $\chi_n=\chi_\eta^n$ and $\mathbf3_m$ for $\rho_m=\chi_m\rho_0$. Our singlet labels $(\mathbf1,\hat{\mathbf1},\mathbf1',\hat{\mathbf1}')$ refer to $n=(0,3,6,9)$ and our triplet labels $(\hat{\mathbf3}',\mathbf3',\hat{\mathbf3},\mathbf3)$ to $m=(0,3,6,9)$. These character definitions specify the conventions independently of the irrep names. With
$$
P=\begin{pmatrix}0&0&1\\0&-1&0\\1&0&0\end{pmatrix},\qquad
r(V)=(PV)^T=(V_3,-V_2,V_1),
$$
one checks $\rho_9^T P\rho_9=P$ on both generators. Thus $r(V)Q$ for $Q\sim\mathbf3_9$ and $V\sim\mathbf3_m$ has finite character $\chi_{m-9}$.

The scalar polynomials used below are
$$
E_4=x^4+14x^2z^2+z^4,\quad
E_6=x^6-33x^4z^2-33x^2z^4+z^6,\quad
h=w(x^2-z^2)=2\sqrt2\,\eta^6.
$$
The first two have trivial character and constant term one. For the third, substitution gives weight 3 and $\chi_3$, so Theorem 1 and the leading Fourier coefficient give the stated value. Write the basic triplets as columns
$$
\begin{aligned}
V_2 &= (-wz,\,(-x^2+z^2)/2,\,xw)^T,\\
V_3 &= \left(x(-x^2/5+z^2),\,2w(x^2+z^2)/5,\,z(x^2-z^2/5)\right)^T,\\
W_3 &= \left(z(3x^2+z^2),\,-4xwz,\,x(x^2+3z^2)\right)^T,\\
V_4 &= \left(wz(-7x^2-z^2),\,x^4-z^4,\,xw(x^2+7z^2)\right)^T.
\end{aligned}
$$
Here the subscript denotes weight. The required triplet spaces are

| Weight | $m$ | Basis |
|---:|---:|---|
| 1 | 0 | $X$ |
| 2 | 9 | $V_2$ |
| 3 | 0 | $V_3$ |
| 3 | 6 | $W_3$ |
| 4 | 9 | $V_4$ |
| 5 | 0 | $E_4 X,\ hV_2$ |
| 6 | 3 | $hV_3$ |
| 6 | 9 | $E_4 V_2,\ hW_3$ |

The generator equations computed in [the row-space certificate](CERTIFICATE.md) verify that the displayed vectors span the allowed spaces. The script also tests their $S,T$ transformations numerically at the fitted modulus.

### 5.2 Field assignments and determinant identities

Take $Q\sim(\mathbf3,1)$, $H_u,H_d\sim(\mathbf1,0)$ and $k_{\mathscr W}=1$. The right-handed fields in row order are

| Fields | Finite representations | Weights |
|---|---|---|
| $u^c,c^c,t^c$ | $\hat{\mathbf1}',\hat{\mathbf1}',\mathbf1'$ | $(1,5,6)$ |
| $d^c,s^c,b^c$ | $\mathbf1,\mathbf1,\mathbf1$ | $(2,4,6)$ |

The required row weight is $k_Q+k_{q_i^c}+k_H-k_{\mathscr W}=k_{q_i^c}$, and each row obeys $n_{q_i^c}+m-9\equiv0\bmod12$. The central element $-\mathbb1$ acts by $-1$ on $Q$ and $+1$ on $q^c,H_q$ including the weights, giving the required superpotential sign. In this basis generalized CP acts by $\tau\mapsto-\bar\tau$ and complex conjugation. The real Fourier and polynomial coefficients allow all eight independent superpotential coefficients to be real. We assume $\tau$ is the only source of weak CP violation.

In the RL convention $\mathscr W_q=(q^c)^T Y^q Q H_q$, use $\tilde\beta=\beta/\alpha_q$ and $\tilde\gamma=\gamma/\alpha_q$ within each sector. The holomorphic matrices are
$$
\begin{aligned}
Y^u&=\alpha_u\begin{pmatrix}
r(X)\\
\tilde\beta_{u1} E_4 r(X)+\tilde\beta_{u2} h r(V_2)\\
\tilde\gamma_u h r(V_3)
\end{pmatrix},\\
Y^d&=\alpha_d\begin{pmatrix}
r(V_2)\\
\tilde\beta_d r(V_4)\\
\tilde\gamma_{d1}E_4 r(V_2)+\tilde\gamma_{d2} h r(W_3)
\end{pmatrix}.
\end{aligned}
$$

**Proposition 1.** For these matrices,
$$
\begin{aligned}
\det Y^u&=-\frac{288}{5}\alpha_u^3\tilde\beta_{u2}\tilde\gamma_u\,\eta^{24},\\
\det Y^d&=-288\alpha_d^3\tilde\beta_d\tilde\gamma_{d2}\,\eta^{24}.
\end{aligned}
$$

*Proof.* Subtract $\tilde\beta_{u1}E_4$ times the first row from the second in $Y^u$ and $\tilde\gamma_{d1}E_4$ times the first row from the third in $Y^d$. Factoring out $h^2$ and $h$, respectively, leaves determinants of weights 6 and 9 and characters $\chi_6$ and $\chi_9$. Theorem 1 fixes their $\eta$ dependence. Direct expansion modulo $w^2-2xz$ gives
$$
\det\!\begin{pmatrix}r(X)\\r(V_2)\\r(V_3)\end{pmatrix}=-\frac{9}{10}h^2,\qquad
\det\!\begin{pmatrix}r(V_2)\\r(V_4)\\r(W_3)\end{pmatrix}=-\frac{9}{2}h^3.
$$
Using $h^4=64\eta^{24}$ gives the two coefficients. The identities extend polynomially to zero as well as complex couplings when written without ratios. Real couplings are used for the phase claim. $\square$

In particular these weight-12 determinants lie in a space that also contains $E_4^3$. It is the structure of the allowed rows that selects the $\eta^{24}$ direction.

### 5.3 Matching for the threshold-free example

Here $\det\rho_9=1$, $K_u=K_d=12$ and
$$
\mathcal A_3=(3-6)+(6+12+12)=27,\qquad
\chi_3^\rho=(\det\rho_9)^2\chi_9^2\chi_6=\chi_{24}=1.
$$
With $\widetilde B_h=0$, $C_h=3$, $\widetilde B_3=24$ and $\delta_{\rm GS}=-3$,
$$
A_{\rm SG}=\frac{288^2}{5}e^{-8\pi^2c}A^{-3}
 \alpha_u^3\alpha_d^3\tilde\beta_{u2}\tilde\gamma_u\tilde\beta_d\tilde\gamma_{d2}.
$$
For positive $A$, $M_3\mathscr W_0$ and $v_uv_d$ we take the overall sign giving $A_{\rm SG}>0$. Multiplying the entire up matrix by $-1$ reverses its determinant without changing masses or CKM parameters. This is a choice of real coupling signs, which matters for distinguishing $0$ from $\pi$ at fixed microscopic angle.

For an electroweak anomaly check only, choose $L\sim(\hat{\mathbf1}',2)\oplus(\mathbf1,0)\oplus(\mathbf1,0)$ and $e^c\sim(\mathbf1,2)\oplus(\mathbf1,1)\oplus(\mathbf1,1)$. The script sums the multiplet indices. With $\kappa_2=1$, $\mathcal A_2=6$, $n_2=9$ and $\widetilde B_2=3$, the character exponent sums to 12. With index $Y_{\rm hyp}^2$ and $\kappa_Y=5/3$, $\mathcal A_Y=40$ and $\widetilde B_Y=35$ (GUT-normalized $\mathcal A_1=24$, $\widetilde B_1=21$). The stated lifts of the finite exponents give $n_Y=64+9=73$. While $73+35=108$ is divisible by 12, rational charges make the lift significant. For integral charges $6Y_{\rm hyp}$ the two exponents scale by 36 and sum to a multiple of 12 without a lift ambiguity. These checks do not constitute a lepton fit.

**Scope of the discrete choice.** For $Q\sim\mathbf3_9$, singlet right-handed fields and three distinct (effective weight, character) types with weights 1 through 6, exactly 12 of $\binom{10}{3}=120$ unordered triples force such a pure-$\eta$ determinant with generically nonzero coefficient. Seven have three real coefficients and five have four. The corresponding $A_4$ comparison for weights $2,4,6,8$ gives 6 of $\binom{12}{3}=220$ triples. [CERTIFICATE.md](CERTIFICATE.md) gives the conventions and exact basis test. These counts describe the restricted spaces. We make no claim that this is the only pair that fits the data.

### 5.4 Benchmark with canonical kinetic terms

The matrices in Section 5.2 are holomorphic. The left-handed mixing matrices come from the **physical** Yukawas. Write $Y$ for the real dilaton combination in Section 3, $y=2\,\mathrm{Im}\,\tau$ and $Z_I=y^{-k_I}$. For the diagonal metric at vanishing matter fields,

$$
\widehat Y^q_{ij}
= \frac{e^{K_0/2}}{\sqrt{Z_{q^c_i} Z_Q Z_{H_q}}}\,Y^q_{ij}
= \frac{1}{\sqrt{Y}}\,y^{k_{q^c_i}/2}Y^q_{ij}.
$$

Here $e^{K_0/2}=(Yy)^{-1/2}$ and $k_Q=1$, $k_H=0$. Thus the row matrices are
$$
D_u=\operatorname{diag}(y^{1/2},y^{5/2},y^3),\qquad
D_d=\operatorname{diag}(y,y^2,y^3).
$$
In particular,
$$
\det(\widehat Y^u\widehat Y^d)=\frac{y^{12}}{Y^3}\det(Y^uY^d).
$$
The factor is positive. It preserves the determinant phase, whereas unequal row factors affect singular values and mixing. Under a modular transformation $y\mapsto y/|j_\gamma|^2$, the factors in $D_q$ cancel the magnitudes $|j_\gamma|^{k_i}$ of the holomorphic row transformations. Only unitary row phases and a common unitary transformation of the columns remain. The independent numerical check tests this on $S_{\rm mod}$ and $T$.

Here we take the positive kinetic rescalings in the frame of Section 3. A convention that also rotates the gravitino mass to be real, as in [Brignole, Ibáñez and Muñoz, Eq. (27)](https://arxiv.org/pdf/hep-ph/9707209#page=9), must account for the corresponding phase rotations consistently in the angle. At the threshold-free benchmark we can take $S$ real and $A>0$.

**Parameters.** At a fixed vacuum write $\alpha_q^{\rm red}=\alpha_q/\sqrt{Y}$, absorbing the common positive factor into the two scales. The tildes in Section 5.2 are ratios of superpotential coefficients, unchanged by this common rescaling. The previous fit determined the ratios of coefficients multiplying the polynomials *after* row normalization. For a row of weight $k_i$, the ratio in the superpotential is the fitted ratio divided by $y^{(k_i-k_1)/2}$. In the order $(\tilde\beta_{u1},\tilde\beta_{u2},\tilde\gamma_u,\tilde\beta_d,\tilde\gamma_{d1},\tilde\gamma_{d2})$ the divisors are
$(y^2,y^2,y^{5/2},y,y^2,y^2)$. This is a change of coordinates at the benchmark. The superpotential coefficients are constants when $\tau$ varies.

We use the original value
$$
\tau_*=-0.47462628480304647+0.9234481320858098\,i,\qquad
y_*=1.8468962641716196,\qquad |\tau_*|=1.03828,\qquad |q_*|=0.00302091.
$$

| Coefficient | Reduced scale or superpotential ratio | Effective coefficient or ratio after row normalization |
|---|---:|---:|
| $\alpha_u^{\rm red}$ | $-0.00087218287143866154896$ | $-0.001185301420416681$ |
| $\tilde\beta_{u1}$ | $-12.937247971606741732$ | $-44.1292867494265$ |
| $\tilde\beta_{u2}$ | $219.49634337521011038$ | $748.7076925875951$ |
| $\tilde\gamma_u$ | $0.0018344057700052815628$ | $0.008503577317622342$ |
| $\alpha_d^{\rm red}$ | $0.0092935859597217097869$ | $0.017164289189767843$ |
| $\tilde\beta_d$ | $0.022516597832008595414$ | $0.041585820417791464$ |
| $\tilde\gamma_{d1}$ | $-3.4144281442556104686$ | $-11.646702528532796$ |
| $\tilde\gamma_{d2}$ | $-0.0043892699712827659410$ | $-0.01497191316178569$ |

Use the middle column with $D_q$, or the right column directly as effective polynomial coefficients and ratios. For the literal superpotential at $\mathrm{Re}\,S=2$, $\delta_{\rm GS}=-3$, $Y=4.02331045312$, the two scales before absorption are $\alpha_u=-0.00174944110379$, $\alpha_d=+0.0186412526684$. The absolute *canonical* ratios span $0.00850$ to $748.71$ for up and $0.01497$ to $11.65$ for down. They refer to the polynomial basis of Section 5.1. The determinant identity does not explain these hierarchies.

**Numerical check.** For a control, treating the previous fitted ratios as superpotential inputs and applying $D_q$ gives $m_u/m_c=0.00894671$ and $m_c/m_t=0.000826731$. With the middle column the physical matrices recover the fitted matrices entry by entry. We match $m_t=87.5$ GeV and $m_b=0.97$ GeV by dividing each target by $v_q$ times the largest singular value at unit reduced scale, choosing the sign in Section 5.3. Here $(v_u,v_d)=174(10,1)/\sqrt{101}$ GeV. The data are from [Feruglio et al., Table 1 and Eq. (41)](https://arxiv.org/html/2505.20395v2#S2.SS3), around $2\times10^{16}$ GeV for $M_{\rm SUSY}=10$ TeV and $\tan\beta=10$, neglecting supersymmetric threshold shifts to the targets.

| Observable | Target $\pm1\sigma$ | Canonical result |
|---|---:|---:|
| $m_u/m_c$ | $0.00193\pm0.00060$ | $0.001930$ |
| $m_c/m_t$ | $0.00282\pm0.00012$ | $0.002820$ |
| $m_d/m_s$ | $0.0505\pm0.0062$ | $0.05050$ |
| $m_s/m_b$ | $0.0182\pm0.0010$ | $0.01820$ |
| $\sin^2\theta_{12}$ | $0.0508\pm0.0003$ | $0.05080$ |
| $\sin^2\theta_{13}$ | $(1.22\pm0.09)\times10^{-5}$ | $1.220\times10^{-5}$ |
| $\sin^2\theta_{23}$ | $0.00161\pm0.00005$ | $0.001610$ |
| $\delta_{\rm CKM}/\pi$ | $0.385\pm0.017$ | $0.38500$ |

With $U_q$ the ascending-order eigenvectors of $\widehat Y^{q\dagger}\widehat Y^q$, $V=U_u^\dagger U_d$ gives
$(|V_{us}|,|V_{cb}|,|V_{ub}|)=(0.225387,0.0401246,0.00349285)$,
$\delta_{\rm CKM}=+69.30^\circ$ and
$J=\mathrm{Im}(V_{us}V_{cb}V_{ub}^*V_{cs}^*)=+2.8765120\times10^{-5}$.
The singular values are $(2.75059\times10^{-6},0.00142518,0.505382)$ and $(5.14927\times10^{-5},0.00101966,0.0560252)$. A direct SVD agrees to relative error below $10^{-40}$.

The sum $\chi^2=\sum_{i=1}^{8}[(O_i-\mu_i)/\sigma_i]^2$ is $1.18735\times10^{-21}$ using the decimal inputs in `verify_pc004999.py`. The eight inputs for these eight targets are six ratios and two components of $\tau$. This residual measures numerical agreement at one point and has no statistical predictive significance. The sign of the determinant coefficient is positive. At 50 decimal digits the relative errors against Proposition 1 are $1.30\times10^{-48}$ for the holomorphic product and $1.19\times10^{-48}$ for the physical product including its positive factor.

### 5.5 Convergence of the canonical calculation

At each precision the script parses the same input strings, uses exactly $N$ product factors per $\eta$ and matches the two heavy masses. The reference uses 100 decimal digits and $N=300$. The identity column compares the physical determinant to its analytic expression at the same cutoff. The other columns compare to the reference.

| Decimal digits | $N$ | Relative identity error | Relative determinant error | Relative $J$ error | Absolute $\delta_{\rm CKM}$ error (degrees) |
|---:|---:|---:|---:|---:|---:|
| 50 | 4 | 3.14e-11 | 1.66e-11 | 3.18e-12 | 7.79e-10 |
| 50 | 8 | 2.61e-21 | 1.61e-21 | 5.52e-22 | 6.60e-20 |
| 50 | 16 | 1.81e-41 | 1.23e-41 | 3.11e-42 | 1.76e-42 |
| 30 | 60 | 2.07e-29 | 5.13e-29 | 9.63e-27 | 4.86e-25 |
| 30 | 120 | 2.07e-29 | 5.13e-29 | 9.63e-27 | 4.86e-25 |
| 50 | 120 | 1.19e-48 | 1.02e-48 | 8.67e-46 | 3.36e-44 |
| 50 | 180 | 1.19e-48 | 1.02e-48 | 8.67e-46 | 3.36e-44 |
| 80 | 240 | 9.35e-79 | 3.80e-79 | 1.18e-75 | 8.83e-74 |

The short products exhibit truncation error. At $N=120$ and 180 the 50-digit results agree to the displayed precision. These checks concern numerical evaluation, separate from uncertainties of the inputs and the effective theory.

## 6. What survives matching and what remains unprotected

### 6.1 Restricted protection

**Canonical normalization and holomorphy.** In the supersymmetric theory a positive Hermitian square root for each matter metric gives field redefinitions with positive real determinants. In the RL convention these act on both sides of the Yukawas. They leave the determinant phase unchanged, even when the singular values and mixing change. Section 5.4 uses only the specified diagonal metric for the fit. Perturbative superpotential nonrenormalization does not constrain all corrections to the Kähler potential, gauge kinetic function or soft terms.

**Higgs insertions.** Each factor $(H_uH_d)^n/\Lambda^{2n}$ multiplying $Q q^c H_q$ is modular neutral. With real coefficients, a real Higgs product, and the same holomorphic form spaces, such insertions just shift the real coefficients in Proposition 1. They preserve its phase statement away from zeros and on the same sign branch. This argument covers this operator family. A complex Higgs product or additional spurion need not obey it.

**Colored matching.** For a heavy fundamental and antifundamental with a supersymmetric mass $M(\tau)$, $f_3^{\rm IR}=f_3^{\rm UV}-(8\pi^2)^{-1}\ln(M/\mu)$ at real reference scale $\mu$. Hence $e^{-8\pi^2 f_3^{\rm IR}}$ picks up exactly the mass factor removed from the ultraviolet determinant, up to a positive scale. This preserves the same $\arg A_{\rm SG}$ across the threshold [as in Liu et al., Appendix E](https://arxiv.org/html/2608.13796v1#A5). It does not remove an independent phase already in the ultraviolet determinant.

**Threshold-free auxiliary fields.** At zero matter fields set $K_0=-\ln Y-\ln y$, $a=\delta_{\rm GS}/(8\pi^2)$ and $G=K_0+\ln|{\mathscr W}_0|^2$. For $\widetilde B_h=0$, $C_h=-\delta_{\rm GS}=3$,
$$
G=-\frac{8\pi^2}{3}Y-\ln Y+\ln|A|^2.
$$
The inverse metric then gives $F^\tau=0$, as seen explicitly below. The gluino mass is aligned with $\overline{\mathscr W}_0$ for the couplings considered here. With only $F^S$ breaking supersymmetry, $S$-independent matter metrics and $S$-independent Yukawas, the tree scalar masses are universal and the trilinears proportional to the Yukawas. Even the universal scalar mass includes a vacuum-energy contribution in supergravity. No stabilized vacuum with small vacuum energy is assumed to follow from these equations.

### 6.2 Thresholds, phases and other limitations

#### Allowed threshold choices

Write $b=\widetilde B_h$ and $B=\widetilde B_3$ in the explicit Green–Schwarz frame of Section 3. Keep $\kappa_3=\kappa_h=1$, $C_h=C_3=3$, $k_{\mathscr W}=1$, and take a pure hidden gauge sector with
$$
f_h=S+\frac{b}{8\pi^2}\ln\eta^2,\qquad
\mathscr W_0=A e^{-8\pi^2 S/3}(\eta^2)^{-b/3}.
$$
The simultaneous conditions are
$$
B-\delta_{\rm GS}=K_Y+3,\qquad b-\delta_{\rm GS}=3,\qquad
B\equiv b\equiv0\pmod{12}.
$$
The last two congruences follow separately from the trivial color and pure-hidden determinant characters. Thus for $K_Y=24$ the examples use $B=24+b$, $\delta_{\rm GS}=b-3$ and $b\in12\mathbb Z$. The exponent of $\eta^2$ in $A_{\rm SG}$ is $K_Y-B+b=0$, and the exponent of $S$ cancels as well.

For clarity, label the condensate branches by $\mathscr W_j=e^{2\pi i j/3}\mathscr W_0$ with $j\bmod 3$. After the common weight factor $j_\gamma^{-1}$, their multiplier is $\chi_\eta^{-b/3}$. Under $T$ this sends $j$ to $j-b/12$, and under $S_{\rm mod}$ it leaves $j$ unchanged. Thus $\mathscr W_j^{-3}$ is branch independent, as required for $A_{\rm SG}$ [Liu et al., Appendix C, Eqs. (49)–(53)](https://arxiv.org/html/2608.13796v1#A3). The $b=-36$ row also has trivial multiplier on each branch separately.

These are tests of color and hidden matching, with no claim of an ultraviolet realization of the thresholds. The illustrative electroweak coefficients in Section 5.3 are for $b=0$. For comparison only, we put the weight-48 determinant product of Section 4 at $\tau_{\rm cmp}=-0.286+1.096i$ in the same supergravity convention, so $\mathcal A_3=51$ and $B=48+b$. This comparison assigns no hidden sector to the authors of that flavor fit.

#### Auxiliary fields and gluino phase

Define $R^I$ by $F^I=-e^{K_0/2}\overline{\mathscr W}_0 R^I$. For $I=(S,\tau)$ solve $K_{I\bar J}\overline{R^J}=G_I$ with
$$
K_{I\bar J}=
\begin{pmatrix}
Y^{-2} & -ia/(yY^2)\\
ia/(yY^2) & (1-a/Y+a^2/Y^2)/y^2
\end{pmatrix},\quad
G_S=-1/Y-8\pi^2/3,\quad
G_\tau=\frac{i}{y}(1-a/Y)-\frac{i\pi b}{18}E_2.
$$
Here $E_2=1-24\sum_{n\ge1}\sigma_1(n)q^n$ and $\widehat E_2=E_2-6/(\pi y)$. The first row and then the second give
$$
R^S+\frac{ia}{y}R^\tau=Y^2G_S\in\mathbb R,\qquad
R^\tau=i\,\frac{\pi b\,y^2}{18(1-a/Y)}\overline{\widehat E_2}.
\tag{1}
$$
Thus $b\ne0$ generally produces a modulus auxiliary field. Its phase matters for soft terms even though the holomorphic invariant is constant.

Strip the common factor $-e^{K_0/2}\overline{\mathscr W}_0$ and real normalizations from the mass. In these units the gluino contribution $3\arg(M_3\mathscr W_0)$ becomes $\Delta(M)=3\arg(-M)$ in radians, on the branch continuous from $b=0$ where $-M>0$. The Wilsonian contribution including the $\eta$ threshold is
$$
M_{\rm tree}=R^S+\frac{i B}{48\pi}R^\tau E_2.
$$
For a direct comparison, the expression formerly labeled Kaplunovsky–Louis retained the $\tau$ derivative of $K_0$ only. With $c_3=C_3-\sum_i T_i=-3$ (multiplicities included), it reads
$$
M_{\tau\rm\,only}=R^S+
R^\tau\left[\frac{iB}{48\pi}\widehat E_2+
\frac{ia}{y}+\frac{ic_3a}{8\pi^2yY}\right].
$$
It is important to use **both** derivatives in the moduli-dependent Kähler and matter-metric terms. In the normalization of $M_{\rm tree}$, the combination we test is
$$
\begin{aligned}
M_{\rm KL,F}
&= M_{\rm tree}-\frac{1}{8\pi^2}
 \left[c_3 R^I K_{0,I}+2\sum_i T_i R^I\partial_I\ln Z_i\right]\\
&=M_{\tau\rm\,only}+\frac{c_3}{8\pi^2Y}R^S\\
&=\left(1+\frac{c_3}{8\pi^2Y}\right)\left(R^S+\frac{ia}{y}R^\tau\right)
  +\frac{iB}{48\pi}R^\tau\widehat E_2 .
\end{aligned}
\tag{2}
$$
Here $K_{0,S}=-1/Y$, $\partial_\tau\ln Z_i=i k_i/y$ and $2\sum_i T_i k_i=\mathcal A_3-c_3$. Both terms in the last line are real by (1). Keeping the $a/Y$ term in $K_{0,\tau}$ but dropping $K_{0,S}$ produces a spurious residual.

One can see why the two derivatives must be paired directly from [Kaplunovsky and Louis, Eqs. (2.8)–(2.9)](https://arxiv.org/pdf/hep-th/9502077#page=8). With $c_3$ here the negative of their $c_a$, the relevant field-dependent terms of the inverse squared coupling are
$$
\begin{aligned}
\mathcal G_3
&=\mathrm{Re}\, f_3-\frac{c_3}{16\pi^2}K_0-\frac{1}{8\pi^2}\sum_i T_i\ln Z_i\\
&=\frac{Y}{2}+c+\frac{c_3}{16\pi^2}\ln Y+\frac{B}{16\pi^2}\ln(y|\eta|^4).
\end{aligned}
$$
The second line uses $\delta_{\rm GS}+\mathcal A_3=B$. Each function on that line is modular invariant. Contracting $2R^I\partial_I\mathcal G_3$ gives (2), consistent with the moduli terms of [Choi and Nilles, Eqs. (11)–(14)](https://arxiv.org/pdf/hep-ph/0702146#page=7). We keep the running scale fixed. The implicit $\ln g_3^{-2}$ term in the coupling equation would multiply the differentiated result by a real factor. We omit further threshold functions.

This cancellation concerns (2) for this $K_0$, diagonal $Z_i$ and single condensate only. The table keeps the truncated expression for comparison. Its columns give alternative evaluations of the same phase and should not be added. A separate term proportional to $e^{K_0/2}\overline{\mathscr W}_0$ with a real coefficient would also be aligned. We have not calculated a full pole mass, other ultraviolet thresholds, or the effects of stabilization. In particular the tree value by itself is not a lower bound on the physical angle.

For $\mathrm{Re}\,S=2$ and the real additive constant in $f_3$ set to zero, direct inversion gives the following. The last column is zero analytically, with numerical residuals below $10^{-50}$ radians.

| Point | $b$ | $\delta_{\rm GS}$ | $B$ | $\lvert F^\tau/F^S\rvert$ | $\Delta_{\rm tree}$ | $\Delta_{\tau\rm\,only}$ | $\Delta_{\rm KL,F}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\tau_*$ | 0 | $-3$ | 24 | 0 | 0 | 0 | 0 |
| $\tau_*$ | $-12$ | $-15$ | 12 | 5.85100e-4 | +9.52794e-5 | +4.88517e-7 | 0 |
| $\tau_*$ | $+12$ | 9 | 36 | 6.91317e-4 | −1.12552e-4 | +3.62757e-7 | 0 |
| $\tau_*$ | $-36$ | $-39$ | $-12$ | 1.50864e-3 | +2.45629e-4 | +3.13200e-6 | 0 |
| $\tau_{\rm cmp}$ | 0 | $-3$ | 48 | 0 | 0 | 0 | 0 |
| $\tau_{\rm cmp}$ | $-12$ | $-15$ | 36 | 2.87098e-3 | +4.44343e-4 | +1.19579e-6 | 0 |

As a check, under $\tau\mapsto-1/\tau$, $S\mapsto S-a\ln\tau$, the reduced components transform as $(R^S-aR^\tau/\tau,R^\tau/\tau^2)$. For $b=-12$ at the modular image of $\tau_*$, the truncated phase is $-1.57985\times10^{-6}$ rad instead of $+4.88517\times10^{-7}$ rad. The mass combination in (2) agrees at the two representatives to absolute error below $10^{-40}$ in the reduced units. This also shows why quoting the truncated value as a modular-invariant physical shift would be misleading.

#### Dependence on $\mathrm{Im}\,\tau$

Here $b=-12$, $B=12$, $\delta_{\rm GS}=-15$, $\mathrm{Re}\,S=2$ and $\mathrm{Re}\,\tau=0.25$. We keep the same color and hidden data throughout. The last angle in (2) vanishes at every scan point. The parameter $\varepsilon_{16}=|q|^{1/16}$ illustrates the scale of a level-16 expansion.

| $\mathrm{Im}\,\tau$ | $\lvert q\rvert$ | $\varepsilon_{16}$ | $\lvert F^\tau/F^S\rvert$ | $\Delta_{\rm tree}$ (rad) | $\Delta_{\tau\rm\,only}$ (rad) |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 1.8674e-3 | 0.6752 | 0.001126 | −4.0614e-4 | −2.0747e-6 |
| 1.5 | 8.0700e-5 | 0.5549 | 0.01394 | −2.5444e-5 | −1.2741e-7 |
| 2.0 | 3.4873e-6 | 0.4559 | 0.03479 | −1.4331e-6 | −7.0746e-9 |
| 2.5 | 1.5070e-7 | 0.3747 | 0.06311 | −7.6163e-8 | −3.7178e-10 |
| 3.0 | 6.5124e-9 | 0.3079 | 0.09876 | −3.9023e-9 | −1.8872e-11 |
| 3.5 | 2.8143e-10 | 0.2530 | 0.1416 | −1.9499e-10 | −9.3541e-13 |
| 4.0 | 1.2162e-11 | 0.2079 | 0.1916 | −9.5670e-12 | −4.5571e-14 |
| 4.5 | 5.2555e-13 | 0.1708 | 0.2487 | −4.6298e-13 | −2.1913e-15 |
| 5.0 | 2.2711e-14 | 0.1404 | 0.3127 | −2.2165e-14 | −1.0430e-16 |
| 5.5 | 9.8143e-16 | 0.1153 | 0.3837 | −1.0521e-15 | −4.9242e-18 |

The small imaginary part $\mathrm{Im}\,E_2=-24|q|\sin(2\pi\,\mathrm{Re}\,\tau)+O(|q|^2)$ suppresses the tree phase. Its magnitude first drops below $10^{-10}$ on this grid at $\mathrm{Im}\,\tau=4.0$. The auxiliary-field ratio grows. For example $|F^\tau|^2/(y^2m_{3/2}^2)\simeq149.5$ there, far outside a small mass-insertion expansion about $m_{3/2}^2$. This is a scan of phase expressions, with no spectrum or quark fit at the cusp. It gives no bound on the other contributions to $\bar\theta$.

#### Single-insertion estimates at the flavor point

Use the same $b=-12$, $B=12$, $\delta_{\rm GS}=-15$, $\mathrm{Re}\,S=2$, now at $\tau_*$. Hold the physical Yukawas of Section 5.4 fixed across the threshold examples by using the same reduced scales. For the two original diagnostic estimates set
$$
r=\frac{F^\tau}{M_3^{\rm tree}}=
2\,\mathrm{Re}\,f_3\,\frac{R^\tau}{M_{\rm tree}},
\qquad s=\frac{|F^\tau|^2}{y^2m_{3/2}^2}=\frac{|R^\tau|^2}{y^2}.
$$
We obtain $\mathrm{Re}\,f_3=1.927417$, $r=0.000661297+0.00215645i$, $|r|=0.00225557$, $s=0.0203318$. The nonuniversal mass-squared piece from [the matter-metric curvature](https://arxiv.org/pdf/hep-ph/9707209#page=9) is $-k_i s\,m_{3/2}^2$.

Define $U=\widehat Y^u$, $D=\widehat Y^d$, $K_q^{\rm row}=\operatorname{diag}(k_{q_i^c})$ and $P_q=Y^{-1/2}D_q\,\partial_\tau Y^q$. The derivative is of the holomorphic Yukawa at fixed coefficients. It isolates the explicit derivative contribution to the soft trilinear. Normalization factors multiply the derivative at the vacuum. With real centered differences at step $10^{-15}$, changing the step to $10^{-12}$ changes the following traces by less than $10^{-20}$ relatively.
$$
\begin{aligned}
T_u&=\mathrm{Tr}(K_u^{\rm row}P_u U^{-1})=-0.367001+34.76674 i,\\
T_d&=\mathrm{Tr}(K_d^{\rm row}P_d D^{-1})=-0.331484+31.40221 i,\\
T_Q&=\mathrm{Tr}[(U^\dagger U)D^{-1}P_d]=-5.46427-6.07596i .
\end{aligned}
$$
The diagonal row factors cancel in $T_{u,d}$ by cyclicity and in $D^{-1}P_d$ directly. They must be retained in $U^\dagger U$. The unweighted traces are $2\pi i E_2$ by Jacobi's identity, checked to relative error below $10^{-26}$ at the smaller step.

Taking $\alpha_s=0.04$ and the illustrative running logarithm $L=32$ gives
$$
\begin{aligned}
E_{\rm split}&=\frac{\alpha_s}{3\pi}\,s\,|\mathrm{Im}[r(T_u+T_d)]|
 \simeq 3.646\times10^{-6},\\
E_{\rm RG}&=\frac{\alpha_s}{3\pi}\frac{L}{16\pi^2}\,|\mathrm{Im}(rT_Q)|
 \simeq 1.359\times10^{-5}.
\end{aligned}
$$
These numbers isolate the explicit holomorphic derivative in a one-loop splitting insertion and a two-loop running insertion. Both vanish for $b=0$ in this ansatz. They are sensitive to the treatment of the other terms in the soft coupling.

**Check with the matter metrics.** For the trilinear in [Brignole et al., Eq. (23)](https://arxiv.org/pdf/hep-ph/9707209#page=9), the same contraction after stripping the common auxiliary-field factor uses
$$
R^\tau P_q^\nabla-\frac{R^S+ia R^\tau/y}{Y}\widehat Y^q,\qquad
P_q^\nabla=P_q-\frac{i}{y}K_q^{\rm row}\widehat Y^q .
$$
Indeed $K_{0,\tau}-\partial_\tau\ln(Z_iZ_QZ_H)=-i(k_i+a/Y)/y$. The term proportional to $\widehat Y^q$ has a real coefficient by (1). Its contractions reduce to real multiples of $\operatorname{Tr}K_q^{\rm row}$ and $\operatorname{Tr}(U^\dagger U)$ for an aligned gluino. To isolate the change, take the phase of (2) with the same mass magnitude as before, i.e. $r_\parallel=-2\,\mathrm{Re}\,f_3 R^\tau/|M_{\rm tree}|$. Use $P_q^\nabla$ in the three traces.

For each row $i$, replacing only that holomorphic row by its Serre derivative $(\partial_\tau-i\pi k_i E_2/6)Y^q_{i\cdot}$ gives a weight-14 determinant with trivial character. The derivative raises the weight by two and preserves the finite representation. Its constant term in the determinant is zero because differentiation kills the row's constant term and the original determinant is cuspidal. Dividing by $\Delta$ therefore gives a holomorphic weight-two form for the full group, which vanishes since $\mathbb C[E_4,E_6]$ contains no weight-two element. Row expansion then yields, for nonzero masses,
$$
(P_q(\widehat Y^q)^{-1})_{ii}=\frac{i\pi k_i}{6}E_2,\qquad
T_u^\nabla+T_d^\nabla=\frac{i\pi}{6}\widehat E_2\sum_{q,i}k_i^2
=\frac{118\,i\pi}{6}\widehat E_2.
$$
There is also an exact polynomial check. The graded derivation $\mathcal D_k=6\partial_\tau/(\pi i)-kE_2$ sends $X$ to $5V_3$ by the weight-three, $m=0$ space and the first constant term. The script applies the product rule and reduces each of the six row-replaced determinants to zero modulo $w^2-2xz$.

Thus $r_\parallel(T_u^\nabla+T_d^\nabla)$ is real by (1). The splitting estimate in this check is zero (numerical residual $4.0\times10^{-34}$). The running trace is $T_Q^\nabla=-6.72830-6.83381i$, giving $1.6365\times10^{-5}$ in the same estimate. This tests the two specified contractions only. A physical prediction or lower bound on $|\bar\theta|$ would require the spectrum, loop functions, full matrix running and matching in a specified vacuum.

#### Other ultraviolet limitations

**Stabilization.** A weight-zero multiplier $H(\tau)$ of the threshold-free $\mathscr W_0$ that is invariant and holomorphic on the compactified modular curve is constant by the maximum principle. With the other factors held fixed it would enter $A_{\rm SG}$ as $H^{-3}$. A nonconstant meromorphic multiplier generally requires new divisor matching. For $H=1$, (1) gives the scalar potential in Planck units
$$
V=|A|^2 e^{-8\pi^2 Y/3}Y^{-1}\left[(1+8\pi^2Y/3)^2-3\right].
$$
It is flat in $\mathrm{Re}\,\tau$ and tends to zero at large $Y$. It does not select $\tau_*$. No stabilization or uplift preserving the assumed phases has been constructed here.

**Higgs phase.** The allowed Giudice–Masiero term
$$
K\supset(c_0+c_{\rm GM} f)H_uH_d+\mathrm{h.c.},\qquad
f=y^{12} E_4^3\overline{E_6^2}
$$
has real $c_0,c_{\rm GM}$. The modular weights cancel and $f(-\bar\tau)=\overline{f(\tau)}$, so the term respects the gauge, modular, central $R$ and CP transformations. At $F^\tau=0$ with $S$-independent $f$, the purely Kähler-induced $B\mu$ is proportional to $c_0+c_{\rm GM} f$ with a real common coefficient for the stated Higgs metrics [Brignole et al., Eq. (24)](https://arxiv.org/pdf/hep-ph/9707209#page=9). Suppose this contribution dominates the Higgs phase. Minimization then gives a shift $3\arg(v_uv_d)=-3\arg(B\mu)$ on the chosen real-sign branch. At $\tau_*$ with $c_0=c_{\rm GM}=1$, $|f|=294.75$ and $-3\arg(1+f)=3.597$ radians modulo $2\pi$. Replacing $f$ by
$E_4^3\overline{E_6^2}/(|E_4|^6+|E_6|^4)$, whose magnitude is at most $1/2$, gives $|f|=0.0059294$ and a shift of $0.01656$ radians. These are examples of an allowed source of misalignment. The symmetry assumptions alone do not ensure a real Higgs product.

**Flavor selection.** The determinant identities hold throughout the chosen coefficient spaces, subject to nonzero masses and a sign choice for the matched phase. They rely on the weights and representations in Section 5.2. The fit demonstrates compatibility of this choice with quark data. It does not establish that an independent explanation of flavor requires the choice or the hidden and Higgs assumptions. This is the unresolved part of PC-004999.

## 7. Reproduction

From the folder containing this document, using Python 3.10 or later with `mpmath` and `sympy`, run

```bash
python3 -B verify_pc004999.py --check
python3 -B crosscheck.py
```

Omit `--check` from the first command to regenerate `results_data.json` beside the script. The first command recomputes the data from its own inputs before comparing with the stored file. Neither command needs a network connection or an optimizer. The stored roundoff residuals use the Python backend of mpmath 1.3.0. If an optional GMP backend is installed, set `MPMATH_NOGMPY=1` for the exact file comparison. Decimal strings in `TAU_BF` and `FIT_RATIOS` specify the fixed point in effective coordinates. The script converts to superpotential ratios, builds the holomorphic matrices and applies `physical_rows` before computing either mass scale or any fitted observable.

- `S4p_benchmark` contains both coefficient conventions, the control with the old interpretation, all eight observables and pulls, masses, singular values, CKM tests and determinant checks. `input_decimals` provides extra digits for recomputation starting directly from the corrected parameters.
- `convergence_table` and `convergence_reference` specify the physical-matrix convergence test.
- `full_SM_anomaly_embedding` gives the sums for Section 5.3. `radiative_and_UV_audit` gives the threshold coefficients and the residual of each matching equation, the scan, the two insertion estimates, their `connection_check` and the Higgs example. `dth_KL_tau_only` repeats the truncated expression. `dth_KL_both_F` uses Eq. (2). Roundoff near analytic zeros is retained.
- `row_spaces` records the exact enumeration from `row_spaces.py`, also runnable on its own. See [CERTIFICATE.md](CERTIFICATE.md) for its scope.
- `published_model_audit` and `theorem1_check` give the auxiliary comparisons. The symbolic assertions use the polynomial relations in Sections 4 and 5.

As a separate check, `crosscheck.py` takes the corrected superpotential ratios and reduced scales directly from both the stored decimals and the **printed** table. It checks the rounding in the convergence, threshold and scan tables. It evaluates the level-4 basis with theta series, uses a direct SVD and obtains $J$ from the commutator of the two Hermitian Yukawa products. It also differentiates the Kähler potential and the modular-invariant gauge-coupling expression numerically, checks the $S_{\rm mod},T$ action on all three condensate branches and every scan point, and recomputes the two insertion estimates with and without the matter-metric terms. It imports no functions from the main verifier.

For an optional local refit, add `--refit` to the first command. Starting from a nearby seed, `mpmath.findroot` solves the eight equations in the two components of $\tau$ and six superpotential ratios, applying the row factors at each trial point. At 42 digits and $N=30$ the maximum relative difference from the benchmark parameters is $1.95\times10^{-12}$. This check leaves the tabulated inputs and $\chi^2$ unchanged. No global minimum, uniqueness of the flavor assignment, or ultraviolet completion is inferred.
