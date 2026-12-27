# Suppressed axion–nucleon cooling couplings from an F-theory compactification (PC-008094)

**Partial result.** A local four-stack charge assignment adapted from [Ibáñez, Marchesano and Rabadán](https://arxiv.org/abs/hep-th/0105155) can suppress the **derivative** couplings of the QCD axion to both nucleons. The same open-string phase couples a second light field to quarks. Once its top coupling is run to low energy, **none of the six quiver benchmarks passes the vacuum or conservative coupling test**. A separate QCD emission channel survives even perfect derivative cancellation. We do not establish a viable compactification or an evasion of SN1987A cooling.

At the 72.8 meV benchmark B3, the direct quark sum is $C^0_{auu}+C^0_{add}=0.95756$. The QCD axion has vacuum $(c_p,c_n)=(-0.02071,-0.01139)$. The residual field $A=\mathrm{ALP}_1$ has $(C_p,C_n)=(0.44335,-0.02571)$ per unit open phase. The first four rows below compare the sum of squared nucleon couplings for both species to $3.6\times10^{-19}$. The last two compare derivative emission in a schematic stellar profile to a vacuum KSVZ reference. Section 4.3 defines the conservative proxy and both shell weights.

| Derivative diagnostic | B3 (72.8 meV) | B2 (96.2 meV) |
|---|---:|---:|
| Vacuum, relative to $3.6\times10^{-19}$ | 1.063 | 1.094 |
| Peak with $A$ fixed at evolved vacuum values | 1.079 | 1.109 |
| Peak with both species in medium (default) | 0.749 | 0.780 |
| Conservative proxy | 1.256 | 1.397 |
| Shell sum / vacuum KSVZ(15 meV), without $np$ | 0.588 | 0.626 |
| Same shell comparison with schematic $np$ | 0.276 | 0.290 |

Only B2, B3 and B6 fall below one in the default peak test. None of B1–B6 falls below one at the peak with $A$ fixed in vacuum. The shell sums omit the shift-symmetry-breaking interaction studied by [Springmann, Stadlbauer, Stelzl and Weiler](https://arxiv.org/pdf/2410.19902v2). B3 and B2 lie beyond that paper’s central mass limit of $53^{+73}_{-13}$ meV at 68% C.L. but within its quoted uncertainty. The separate shift-breaking estimate gives $L_{\rm br}/L_\nu\simeq1.97$ for B3 and $3.44$ for B2 at one second (§4.4).

Section 2 gives a complementary, conditional result for unmixed closed-string $C_4$ axions. For the two classes of surfaces specified there, the leading large-volume direct sum has magnitude at most $1/\pi$ under the assumed curve metrics. A scan of 400 small toric examples is a numerical check on selected curves. Neither the analytic argument nor the scan covers general F-theory bases.

## 1. Conventions and relation to the open problem

We use the convention

$$
\mathcal L \supset
\frac{\alpha_s}{8\pi}\frac a{f_a}G\widetilde G+
\frac{\alpha_{\rm em}}{8\pi}\left(\frac EN\right)_{\rm eff}\frac a{f_a}F\widetilde F+
\sum_q \frac{C^0_{aqq}}{2 f_a}\,\partial_\mu a\,\bar q\gamma^\mu\gamma_5 q .
$$

Thus $g_{aN}=m_N c_N/f_a$, $m_a=(5.7\times10^9\,{\rm GeV}/f_a)\,{\rm meV}$ and a **positive** direct sum near one helps cancel the gluon contribution. We set $m_p=m_n=m_N=0.93827$ GeV in the numerical comparisons. The anomaly coefficient of $a$ is one. The orthogonal $A$ has zero QCD anomaly. Its dimensionless coefficients are denoted by capital $C_N$ with the phase projection $a_q$ factored out, so $g_{AN}=m_N a_q C_N$.

[Fallon et al., Eq. (5) and Fig. 3](https://arxiv.org/pdf/2606.14575) use the gluon-induced $C_{app}=-0.47(3)$ and neglect the small neutron term in obtaining an approximate 15 meV ceiling. In their ensemble at least 95% of the models in each bin with $h^{1,1}(B_3)\ge 8{,}791$ exceed this mass. Here 15 meV corresponds to $f_{15}=3.80\times10^8$ GeV. The separate $g_{ap}^2+g_{an}^2<3.6\times10^{-19}$ reference from [Di Luzio et al., p. 4](https://arxiv.org/pdf/1712.04940#page=4) is an approximate single-axion test. Extending it to two light, freely escaping species and evaluating it at a representative density are diagnostics, with no assigned confidence level.

[Chen, Lou and Wang](https://arxiv.org/abs/2605.03963v4) derive gauge-anomaly and potential data in F-theory examples with a chiral Standard Model sector. [Benabou et al.](https://arxiv.org/abs/2609.20911v3) compute matter couplings using metrics and wavefunction overlaps in heterotic line-bundle models. Determining the fermion couplings, strong-CP quality and cooling rate in one weakly curved F-theory compactification remains open. Here the geometry estimate and the local M1 matter model are two distinct calculations.

## 2. Conditional estimates for an unmixed $C_4$ axion

### 2.1 Projecting the tree-level matter metric

Let $T^b=\tau^b+i\theta^b$ and $K=K_0+\sum_I \hat K_I|\phi^I|^2$ with diagonal matter metrics depending on $T+\bar T$. We isolate the fermion current from the Kähler and matter connections, ignoring further contributions from Yukawa phases, flavor rotations and mixing with massive vectors or open phases. Since $\partial_{T^b}=\partial_{\tau^b}/2$, the current for a canonical left-handed fermion is, in our spinor convention,
$$
\mathcal L\supset-\tfrac12\sum_b
  \partial_{\tau^b}\ln(e^{-K_0/2}\hat K_I)
  (\partial_\mu\theta^b)\,\chi^{I\dagger}\bar\sigma^\mu\chi^I .
$$
See the supergravity expression in [Benabou et al., Eqs. (2.31)–(2.32)](https://arxiv.org/pdf/2609.20911v3#page=10). The axial current of a Dirac field is minus the sum of the left-handed $q_L$ and $q_R^c$ currents. Take the QCD divisor $D_3$ as a basis direction and write $2\pi\theta^b=\sigma r_b a/f_a$ with $r_3=1$. The sign $\sigma$ tracks the orientation of this coordinate relative to the positive $G\widetilde G$ convention of §1. For this contribution
$$
 C_{aqq}^0=\frac{\sigma}{4\pi}\sum_b r_b
 \partial_{\tau^b}\ln\!\left(e^{-K_0}\hat K_{q_L}\hat K_{q_R^c}\right).
$$
We bound its magnitude. The local charges in §3 fix their own signs through the color anomaly.

For the Kähler threefold base, put $\mathcal V=\kappa_{abc}t^at^bt^c/6$, $\tau_a=\partial_{t^a}\mathcal V$ and $M_{ab}=t_{ab}=\kappa_{abc}t^c$. For $K_0=-2\ln\mathcal V$, using $Mt=2\tau$ and $\tau^Tt=3\mathcal V$ gives
$$
 K=\tfrac14\left(-\frac{M^{-1}}{\mathcal V}
          +\frac{tt^T}{2\mathcal V^2}\right),\qquad
 K^{-1}=4(\tau\tau^T-\mathcal V M).
$$
Assume the QCD potential selects its direction in this full metric with no prior projection onto a subspace of light axions. Then $r_b=K^{3b}/K^{33}$. A heavy instanton or Stückelberg direction can change this projection. For $t_C=c_k t^k$, $c_k=D_k\cdot C$, use $K^{3b}(M^{-1})_{bk}=4(\tau_3 t^k/2-\mathcal V\delta^3_k)$ to obtain
$$
\begin{aligned}
 R_{\rm exact}(C)&=\sum_b r_b\partial_{\tau^b}\ln t_C
  =\frac{-D_3\cdot C+\tau_3 t_C/(2\mathcal V)}
         {t_C(-t_{33}+\tau_3^2/\mathcal V)},\\
 B_{\rm vol}&=\sum_b r_b\partial_{\tau^b}(-K_0)
  =\frac{\tau_3}{\tau_3^2-\mathcal V t_{33}} .
\end{aligned}
$$
These are identities for this metric, at any number of moduli. At large $\mathcal V$ with fixed local data and $-t_{33}>0$, $B_{\rm vol}\to0$ and $R_{\rm exact}\to R(C)=-D_3\cdot C/[t_C(-t_{33})]$. The limiting comparison does not assume that such a path in moduli space exists for each sampled divisor.

On a two-curve blow-up of $\mathbb P^3$ the largest absolute error of the central-difference check of $M$ is $5.84\times10^{-10}$ at step $10^{-6}$. The relative maximum-entry error in the inverse metric is $2.03\times10^{-16}$. The two evaluations of $R_{\rm exact}$ agree to $3.33\times10^{-16}$ in absolute value. These are numerical checks of identities, without an estimate of corrections to $K_0$.

### 2.2 Matter ansatz and two surface bounds

For each of the four Weyl entries $(u_L,u_R^c,d_L,d_R^c)$ assume $\hat K_I=\mathcal V^{-2/3} k_I(\phi)$ times either $\tau_3^{\lambda_I}$ or $t_{C_I}^{\gamma_I}$, with $0\le\lambda_I,\gamma_I\le1$ and $k_I$ constant along this direction. The volume scaling is motivated by [Conlon, Cremades and Quevedo, Eqs. (3.9), (3.23)](https://arxiv.org/pdf/hep-th/0609180#page=12). The range of exponents and the extension to curves are assumptions. They would need testing with actual matter wavefunctions.

For $U=C_{auu}^0+C_{add}^0$ the bulk and curve cases respectively give
$$
\begin{aligned}
4\pi\sigma U_{\rm bulk}&=\tfrac23 B_{\rm vol}+\sum_I\lambda_I/\tau_3,\\
4\pi\sigma U_{\rm curve}&=\tfrac23 B_{\rm vol}+\sum_I\gamma_I R_{\rm exact}(C_I).
\end{aligned}
$$
At finite volume the first line retains a positive volume correction. In the large-volume limit $\lvert U_{\rm bulk}\rvert\le1/(\pi\tau_3)$, about $0.01294$ at $\tau_3=24.6$ ([Chen et al., Eq. (2.48)](https://arxiv.org/pdf/2605.03963v4#page=12)) and $0.01600$ at $\tau_3=19.9$ (§3.2, rounded).

For curve matter take the 1-stretched cone, so generator curves have area at least one.

**Projective plane.** On $\mathbb P^2$ with normal bundle $\mathcal O(-3h)$, $C=kh$ with $k>0$ gives $-D_3\cdot C=3k$, $t_C=kt_h$ and $-t_{33}=3t_h$. Hence $R=1/t_h^2=1/(2\tau_3)\le1$, or $\le0.025$ for $\tau_3\ge20$.

**Hirzebruch surface.** On $\mathbb F_n$ let $s^2=-n$, $s\cdot f=1$, $f^2=0$. Assume $-D_3|_{D_3}=a s+b f$ is nef and nonzero, so $a\ge0$, $b\ge na$. Write $J|_{D_3}=t_f s+(t_s+nt_f)f$ with $t_s,t_f\ge1$. For $C=p s+q f\ne0$ effective, $p,q\ge0$ and $t_C=pt_s+qt_f$ since the $n$ terms cancel. Put $b'=b-na$. Then $-t_{33}=b't_f+a(t_s+nt_f)$ and
$$
0\le R(C)=\frac{p b'+qa}{(p t_s+q t_f)[b't_f+a(t_s+nt_f)]}
       \le \frac{1}{t_s t_f}\le1 .
$$
The denominator contains $p b't_s t_f+qa t_s t_f$ and only nonnegative additional terms.

Thus for these surfaces $\lvert U_{\rm curve}\rvert\le 4/(4\pi)=1/\pi$ at leading large volume. This leaves the direct sum far from one. For orientation, if we independently set $C_{auu}^0-C_{add}^0=(1-z_0)/(1+z_0)$ and all other quark currents to zero, the vacuum matching in §4.1 gives $(-0.2095,-0.2168)$ at $U=0.0129$ and $(-0.1423,-0.1496)$ at $U=1/\pi$. This deliberately favorable split need not be realized by the metrics. These comparisons imply no cooling mass bound.

### 2.3 What the toric sample tests

The original 400 trials use biased curve and point blow-ups of $\mathbb P^3$ (seed 2026, up to 30 attempts per step). Each accepted fan passes the code’s toric $(4,6)$ screen on divisors, curves and points. All 400 have positive volumes and positive metric at the tested tip. We call a divisor a non-Higgsable cluster (NHC) candidate here when $\mathrm{ord}_f\ge2$ and $2\le\mathrm{ord}_g\le3$. This selection does not test the full gauge or matter content.

For the stretched region $W_B x\ge\mathbf1$, $W_B$ maps Kähler coordinates $x$ to invariant curve volumes. “Negative” means the numerical minimum of $-t_{dd}$ is at least $10^{-6}$. It is a test of that linear form, weaker than requiring a strictly negative normal bundle on every curve. We sample incident curves with $D_d\cdot C<0$ at a tip minimizing the sum of all curve volumes. For each feasible slice $t_C=1$, a linear program (LP) minimizes $-t_{dd}$ there, maximizing $R$ **on that slice**. We do not optimize the product $t_C(-t_{dd})$ on the whole cone.

The smooth fans give integral wall relations. Restoring and checking these integers before sign tests removes spurious tiny negative intersections. It also resolves one numerical solver failure (trial 232, divisor 9). The integer primal and dual data in `part1.lp_audit` independently certify a minimum of 100 there, bringing the negative count to 883. The largest sampled $R$ is unchanged at the reported precision. The mixed column counts other selected divisors with a feasible $-t_{dd}=0.25$ slice. For these we minimize the **sum of incident curve volumes** and evaluate $\tau_d$ at the returned point.

| $h^{1,1}$ bin | Trials | Negative | Mixed | Largest $R$ at tip | Largest $R$ on slices | Smallest sampled mixed $\tau_d$ |
|---|---:|---:|---:|---:|---:|---:|
| 5–10 | 52 | 23 | 6 | 1.0000 | 1.0000 | 54.5 |
| 11–16 | 172 | 304 | 29 | 1.0000 | 1.0000 | 180.0 |
| 17–22 | 122 | 352 | 21 | 1.0000 | 1.0000 | 465.8 |
| 23–28 | 54 | 204 | 9 | 1.0000 | 1.0000 | 2294.0 |

| First trials | Valid | Negative | Mixed | Largest $R$ at tip | Largest $R$ on slices |
|---:|---:|---:|---:|---:|---:|
| 50 | 50 | 114 | 7 | 0.7500 | 0.7500 |
| 100 | 100 | 231 | 18 | 0.7500 | 0.7500 |
| 200 | 200 | 444 | 28 | 1.0000 | 1.0000 |
| 400 | 400 | 883 | 65 | 1.0000 | 1.0000 |

There are 3,392 negative-intersection divisor–curve pairs at the tips and 2,350 feasible $t_C=1$ slices. The median and 95th percentile of $R$ are 0.0476 and 0.3750 at the tips, and 0.0909 and 0.5000 on the slices. Filtering returned points at $\tau_d\ge20$ leaves 1,586 tip and 953 slice pairs, with maxima 0.1739 and 0.1765. This cut is applied after optimization.

Among the 65 mixed NHC sample points, the smallest $\tau_d$ is 54.5. This does not exclude smaller values elsewhere on the slices. For divisors outside the NHC selection we retained the original search on trials 0–179 only. Two returned points have $\tau_d\le45$ and $R>1$.

| Trial | $h^{1,1}$ | Divisor | $\tau_d$ | $\mathcal V$ | $t_C$ | Neighbor $\tau_j$ | $R$ | $R_{\rm exact}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 141 | 7 | 1 | 39.281 | 146.81 | 1.00 | 5.50 | 4.0000 | 0.1054 |
| 153 | 7 | 4 | 30.500 | 68.12 | 6.75 | 26.25 | 1.1852 | 0.0374 |

These formal large-volume ratios are much larger than the actual finite-volume derivatives. Trial 141 also sits at $t_C=1$ and has a small neighboring divisor, where corrections and a possible heavy instanton require attention. We have not realized a tuned color sector or controlled matter metric on these divisors.

## 3. A local four-stack matter model

### 3.1 From the spectrum to axial charges

We ask what follows if the matter comes from four D7 stacks in the orientifold description of a Sen limit, with gauge group $U(3)_a\times U(2)_b\times U(1)_c\times U(1)_d$. The four-stack charge structure, the four electroweak Higgs doublet varieties, the hypercharge embedding $Y=Q_a/6-Q_c/2+Q_d/2$, and the identification of $Q_b$ as a gauged **generation-dependent Peccei–Quinn symmetry** are adapted from [Ibáñez, Marchesano and Rabadán (IMR), Tables 1 and 3 and §§1, 2, 4 and 9](https://arxiv.org/abs/hep-th/0105155) ([Table 1, p. 7](https://arxiv.org/pdf/hep-th/0105155#page=8); [Eq. (2.6), p. 8](https://arxiv.org/pdf/hep-th/0105155#page=9); [Table 3, p. 26](https://arxiv.org/pdf/hep-th/0105155#page=27)). In that construction, cancelling $U(2)_b$ anomalies with three quark–lepton generations places two quark doublets in one $U(2)_b$ orientation and the third in the opposite orientation; the two representations are equivalent as weak doublets and have opposite $Q_b$, yielding the quark family pattern of [M1](https://arxiv.org/abs/1712.04940).

All chiral multiplets are written left-handed. The last column gives an illustrative oriented string with initial charge $+1$, final charge $-1$ and reversed sign at an image (prime). The $b'b$ singlet uses the conjugate antisymmetric projection. The charges determine possible sectors, without specifying their intersection numbers.

| Field | Copies | $SU(3)\times SU(2)$ | $(Q_a,Q_b,Q_c,Q_d)$ | $Y$ | $3(B-L)$ | Ends |
|---|---:|---|---|---:|---:|---|
| $Q_{1,2}$ | 2 | $(3,2)$ | $(1,-1,0,0)$ | $1/6$ | $1$ | $a\to b$ |
| $Q_3$ | 1 | $(3,2)$ | $(1,1,0,0)$ | $1/6$ | $1$ | $a\to b'$ |
| $u^c$ | 3 | $(\bar3,1)$ | $(-1,0,1,0)$ | $-2/3$ | $-1$ | $c\to a$ |
| $d^c$ | 3 | $(\bar3,1)$ | $(-1,0,-1,0)$ | $1/3$ | $-1$ | $c'\to a$ |
| $L_{1,2}$ | 2 | $(1,2)$ | $(0,1,0,-1)$ | $-1/2$ | $-3$ | $b\to d$ |
| $L_3$ | 1 | $(1,2)$ | $(0,-1,0,-1)$ | $-1/2$ | $-3$ | $b'\to d$ |
| $e^c$ | 3 | $(1,1)$ | $(0,0,-1,1)$ | $1$ | $3$ | $d\to c$ |
| $\nu^c$ | 3 | $(1,1)$ | $(0,0,1,1)$ | $0$ | $3$ | $d\to c'$ |
| $H_u^{(1)}$ | 1 | $(1,2)$ | $(0,1,-1,0)$ | $1/2$ | $0$ | $b\to c$ |
| $H_u^{(2)}$ | 1 | $(1,2)$ | $(0,-1,-1,0)$ | $1/2$ | $0$ | $b'\to c$ |
| $H_d^{(1)}$ | 1 | $(1,2)$ | $(0,-1,1,0)$ | $-1/2$ | $0$ | $c\to b$ |
| $H_d^{(2)}$ | 1 | $(1,2)$ | $(0,1,1,0)$ | $-1/2$ | $0$ | $b\to c'$ |
| $\bar\Phi$ | 1 | $(1,1)$ | $(0,-2,0,0)$ | $0$ | $0$ | $b'\to b$ |

Here $Y=Q_a/6-Q_c/2+Q_d/2$, $3(B-L)=Q_a+3Q_d$. The parity $(-1)^{3(B-L)}$ is odd on matter and even on the Higgs fields and $\bar\Phi$. This is a perturbative charge assignment. Its survival in a compact model depends on the remaining sectors.

**Relation to IMR (`hep-th/0105155`) and changes made.** Our $(Q_a,Q_b,Q_c,Q_d,Y)$ assignments for $u^c,d^c,e^c,\nu^c$ match IMR Table 1 verbatim, and our four Higgs doublets $(H_u^{(1)},H_d^{(1)},H_u^{(2)},H_d^{(2)})$ have the exact charges of $(h_1,h_2,H_1,H_2)$ in IMR Table 3 (with the same neutral bilinears $h_1h_2$ and $H_1H_2$ as in IMR Eq. (7.3)). Relative to IMR, we make four explicit changes:

1. **Stack-$b$ orientation ($b\leftrightarrow b'$).** [IMR Eq. (2.3) and Table 1](https://arxiv.org/pdf/hep-th/0105155#page=8) give $I_{ab}=1$, $I_{ab^*}=2$, $I_{bd^*}=-3$ ($1\,Q_L$ with $Q_b=-1$, $2\,q_L$ with $Q_b=+1$, $3\,L$ with $Q_b=-1$), where IMR’s orientifold-image label $b^*$ corresponds to our $b'$. We adopt the equivalent $b\leftrightarrow b^*$ ($Q_b\to -Q_b$) convention noted in [IMR footnote 6](https://arxiv.org/pdf/hep-th/0105155#page=7) ($I_{ab}=2$, $I_{ab^*}=1$, $I_{bd}=3$, $I_{bd^*}=0$), which places $Q_{1,2}$ at $Q_b=-1$ and $Q_3$ at $Q_b=+1$ ($N_{\rm PQ}=-1$) while leaving the four-Higgs set of Table 3 invariant (swapping $(h_1,h_2)\leftrightarrow(H_1,H_2)$).
2. **Reversed orientation of one lepton doublet ($L_3$).** In IMR (Table 1 and footnote 6), all three lepton doublets live in a single sector ($3(1,2)$ at $b\to d$ with $Q_b=+1$ under $b\leftrightarrow b^*$), so all three charged leptons couple to one Higgs doublet as in [IMR Eq. (8.1)](https://arxiv.org/pdf/hep-th/0105155#page=30) and carry identical tree-level PQ couplings ($C^0_{e,\mu,\tau}=-s_\beta^2$, which unitary lepton flavor rotations cannot cancel). We flip the orientation of one lepton doublet ($L_3$) from $b\to d$ ($Q_b=+1$) to $b'\to d$ ($Q_b=-1$), splitting the leptons $2+1$ ($(I_{bd},I_{bd^*})=(3,0)\to(2,-1)$). This produces generation-dependent lepton Yukawas ($L_{1,2}e^c H_d^{(1)}$, $L_3 e^c H_d^{(2)}$), matching the M1 lepton charge pattern ($C^0_{e,\mu}=-s_\beta^2$, $C^0_\tau=c_\beta^2$, which permits tree-level electron cancellation via lepton mixing $\delta_e=s_\beta^2$, §4.5) and changing the SM fermion anomaly ratio from IMR’s $E_{\rm PQ}/N_{\rm PQ}=-4/3$ to $+2/3$.
3. **Added $U(2)_b$ antisymmetric singlet $\bar\Phi$.** Flipping $L_3$ leaves a net fundamental $U(2)_b$ chiral deficit of $-2$. Whereas IMR excluded antisymmetric representations ([§2, footnote 2](https://arxiv.org/pdf/hep-th/0105155#page=6)) and had no PQ-breaking singlet, we add one conjugate antisymmetric chiral multiplet $\bar\Phi\sim(1,1)$ with $(0,-2,0,0)$ from sector $b'\to b$ ($n_A=-1$). With $N_b=2$, $(N_b-4)n_A=+2$ restores local $U(2)_b$ chiral-index cancellation ($-2+2=0$). Physically, $\bar\Phi$ allows the gauge-invariant coupling $\bar\Phi H_u^{(1)}H_d^{(2)}$ ($\bar\Phi h_1 H_2$, mixing the two Higgs pairs that are uncoupled in IMR Eq. (7.3)) and supplies the PQ-breaking VEV $v_{\bar\Phi}$ and open-string phase $\alpha_{\bar\Phi}$.
4. **Modified $U(1)_b$ anomalies, shifts, and $\mathcal N=1$ D7/F-theory context.** Together, flipping $L_3$ and adding $\bar\Phi$ shift $(A_{SU(2)^2 U(1)_b}, A_{\rm grav}(Q_b), \mathrm{Tr}\,Q_b^3)$ from IMR’s $(0,0,0)$ to $(-1,-6,-12)$ and change the $b$-row of the local Green–Schwarz shift matrix from IMR’s $(2,0,0,-6)$ (corresponding to [IMR Eq. (4.4)](https://arxiv.org/pdf/hep-th/0105155#page=18)’s $F^a\wedge F^a-3F^d\wedge F^d$) to $(2,2,0,-2)$ plus the open shift $-2$ on $\alpha_{\bar\Phi}$, while keeping $Y$ and $3(B-L)$ anomaly-free and unshifted. Finally, whereas IMR constructed explicit non-supersymmetric Type IIA D6-brane models on $T^6$ with $M_s\sim 1$–few TeV and massive $\mathcal N=2$ Higgs hypermultiplets, here we treat the modified spectrum only as a local $\mathcal N=1$ chiral-multiplet ansatz for four D7 stacks at $m_s\sim 4\times10^9$ GeV, without a global compact realization of the $b'\to b$ singlet or modified shifts.

| Feature | IMR (`hep-th/0105155`, Tables 1 & 3, $b\leftrightarrow b^*$) | Modified local model (§3.1) |
|---|---|---|
| Quark doublets | $Q_{1,2}$ ($Q_b=-1$), $Q_3$ ($Q_b=+1$) | Unchanged |
| Lepton doublets | $3\,L$ at $b\to d$ ($Q_b=+1$) | $L_{1,2}$ at $b\to d$ ($Q_b=+1$), $L_3$ at $b'\to d$ ($Q_b=-1$) |
| $u^c,d^c,e^c,\nu^c$ and 4 Higgses | Table 1 and Table 3 $(h_1,h_2,H_1,H_2)$ | Unchanged: $(H_u^{(1)},H_d^{(1)},H_u^{(2)},H_d^{(2)})$ |
| Stack-$b$ antisymmetric singlet | Absent ($n_A=0$) | Added $\bar\Phi\sim(1,1)$ at $b'\to b$ ($Q_b=-2$, $n_A=-1$) |
| $U(2)_b$ local chiral index | $0+(-2)(0)=0$ | $-2+(-2)(-1)=0$ |
| Charged-lepton Yukawas and $C^0_{e,\mu,\tau}$ | All $L e^c H_d^{(1)}$; $(-s_\beta^2,-s_\beta^2,-s_\beta^2)$ | $L_{1,2}e^c H_d^{(1)}$, $L_3 e^c H_d^{(2)}$; $(-s_\beta^2,-s_\beta^2,+c_\beta^2)$ |
| Higgs-pair mixing term | None ($h_1 H_2$ has $Q_b=+2$) | $\bar\Phi H_u^{(1)}H_d^{(2)}$ ($\bar\Phi h_1 H_2$) |
| SM anomaly ratio $E_{\rm PQ}/N_{\rm PQ}$ | $-4/3$ ($E_{\rm PQ}=+4/3$, $N_{\rm PQ}=-1$) | $+2/3$ ($E_{\rm PQ}=-2/3$, $N_{\rm PQ}=-1$) |
| $U(1)_b$ anomalies $(A_{SU(2)^2}, A_{\rm grav}, \mathrm{Tr}\,Q_b^3)$ | $(0,0,0)$ | $(-1,-6,-12)$ |
| $Q_b$ closed shift row $(q_{ba},q_{bb},q_{bc},q_{bd})$ | $(2,0,0,-6)$ | $(2,2,0,-2)$ (plus open shift $-2$ on $\alpha_{\bar\Phi}$) |

**Selection rules.** Writing $\ell=1,2$ for the replicated left-handed families, the eleven neutral operator types are
$$
\begin{aligned}
&Q_\ell u^c H_u^{(1)},\quad Q_3 u^c H_u^{(2)},\quad
 Q_\ell d^c H_d^{(2)},\quad Q_3 d^c H_d^{(1)},\\
&L_\ell e^c H_d^{(1)},\quad L_3 e^c H_d^{(2)},\quad
 L_\ell\nu^c H_u^{(2)},\quad L_3\nu^c H_u^{(1)},\\
&\bar\Phi H_u^{(1)}H_d^{(2)},\quad H_u^{(1)}H_d^{(1)},\quad H_u^{(2)}H_d^{(2)}.
\end{aligned}
$$
The four quark Yukawas with the other Higgs, the two off-diagonal Higgs bilinears and $\bar\Phi H_u^{(2)}H_d^{(1)}$ are charged. These rules allow general quark Yukawa matrices. They do not compute their entries. The neutrinos may be Dirac. A Majorana operator would require a source of $(0,0,-2,-2)$, for example a suitable fluxed instanton, which is not supplied here.

**Deriving the open current.** Put $v_i^2=v_{ui}^2+v_{di}^2$ and $\tan\beta=v_2/v_1$. Projecting out the neutral electroweak Goldstone gives $\mathcal Q_b=Q_b-2(c_\beta^2-s_\beta^2)Y$. Indeed the VEV-weighted ratio $\sum_H v_H^2 Q_b(H)Y(H)/\sum_H v_H^2 Y(H)^2$ equals $2(c_\beta^2-s_\beta^2)$. The color and electromagnetic anomalies of $Q_b$ on Standard Model fermions are $N_{\rm PQ}=-1$ and $E_{\rm PQ}=-2/3$, with color fundamental index $1/2$, hence $E/N=2/3$.

In the sign convention of §1 the axial coefficient per unit open phase is the chiral charge sum divided by $2N_{\rm PQ}=-2$. For the first two families, the up pair has $Q_b=-1$, $Y=-1/2$ in total, so the sum is $-1+(c_\beta^2-s_\beta^2)=-2s_\beta^2$. The down pair has $Q_b=-1$, $Y=1/2$, giving $-2c_\beta^2$. Changing $Q_b$ to $+1$ for the third family gives
$$
 C^0_{u,c}=s_\beta^2,\quad C^0_{d,s}=c_\beta^2,\quad
 C^0_t=-c_\beta^2,\quad C^0_b=-s_\beta^2,\quad
 C^0_{e,\mu}=-s_\beta^2,\quad C^0_\tau=c_\beta^2 .
$$
These are the mixing-independent parts as in [Di Luzio et al., Eq. (11)](https://arxiv.org/pdf/2410.04613v2#page=3). We assume quark rotations that leave the diagonal entries approximately unchanged. The physical QCD axion takes $w_{\rm open}$ times these coefficients, so $C^0_{auu}+C^0_{add}=w_{\rm open}$. The orthogonal light field retains the same top charge per unit open phase.

**Local consistency checks.** The code sums the local chiral indices $\mathrm{fund}_{\rm net}+(N_I-4)n_A$ for $N_I=(3,2,1,1)$. They vanish on all stacks, with $-2+(-2)(-1)=0$ on $b$. The cubic color anomaly vanishes. In stack order the $SU(3)^2$, $SU(2)^2$ and gravitational mixed anomaly vectors are $(0,-1,0,0)$, $(9/2,-1,0,-3/2)$ and $(0,-6,0,0)$. For local Green–Schwarz factorization take the shifts of the four closed angles to be
$$
 q_{IJ}=\begin{pmatrix}0&-9&18&0\\2&2&0&-2\\0&0&0&0\\0&3&-6&0\end{pmatrix}.
$$
For all 64 ordered triples the spectrum gives
$$
 \mathrm{Tr}(Q_I Q_J Q_K)=
 -\left(N_J q_{IJ}\delta_{JK}
       +N_K q_{JK}\delta_{KI}
       +N_I q_{KI}\delta_{IJ}\right)
$$
with no summation on $I,J,K$. In particular $\mathrm{Tr}(Q_b^3)=-12$. The shift vanishes along $Y$ and $3(B-L)$, and the anomaly polynomial restricted to these two directions vanishes. Mixed coefficients involving massive generators need the shift mechanism.

In §3.3 we assume the associated flux couplings implement this matrix, hypercharge stays massless and $3(B-L)$ becomes massive through a separate orientifold-odd axion. Geometric and flux-induced Stückelberg terms are discussed in [Grimm et al., §2](https://arxiv.org/pdf/1107.3842). A compact model would need brane and image classes and fluxes that give precisely these masses and shifts. Local anomaly factorization and charge conservation alone do not supply them.

### 3.2 Scales and a conditional strong-CP quality check

For the illustrative one-loop running, take $\alpha^{-1}_{1,2,3}(M_Z)=(59.0,29.6,8.5)$, with $\alpha_1=5\alpha_Y/3$, $M_Z=91.1876$ GeV and all four Higgs doublets light. Use $b=(44/10,-16/6,-7)$ below $M_{\rm SUSY}$ and $b'=(36/5,2,-3)$ above it. Subtract $[b\ln(M_{\rm SUSY}/M_Z)+b'\ln(\mu/M_{\rm SUSY})]/(2\pi)$ from the inverse couplings. In the absence of gauge kinetic mixing the hypercharge embedding gives $(\tau_c+\tau_d)/2=\alpha_Y^{-1}-\alpha_3^{-1}/6$, matching the tree-level relation in [Ibáñez, Marchesano and Rabadán, Eq. (8.9)](https://arxiv.org/pdf/hep-th/0105155#page=33). The values below use $\mu=4\times10^9$ GeV.

| $M_{\rm SUSY}$ (GeV) | $\alpha_3^{-1}$ | $\alpha_2^{-1}$ | $\alpha_Y^{-1}$ | $(\tau_c+\tau_d)/2$ |
|---:|---:|---:|---:|---:|
| $10^4$ | 19.89 | 27.49 | 68.22 | 64.90 |
| $10^6$ | 22.82 | 30.91 | 71.64 | 67.83 |
| $10^7$ | 24.29 | 32.62 | 73.35 | 69.30 |
| $4\times10^9$ | 28.10 | 37.07 | 77.80 | 73.11 |

The [Fallon et al. volume fit, Fig. 1](https://arxiv.org/pdf/2606.14575#page=2), $\log_{10}\mathcal V=4.7\log_{10}N-2.1$, gives $\mathcal V\simeq2.74\times10^{16}$ at $N=8{,}791$. With $M_{\rm pl}=2.435\times10^{18}$ GeV and $g_s=1$, $m_s=g_s M_{\rm pl}/\sqrt{4\pi\mathcal V}=4.15\times10^9$ GeV. B2 and B3 use the original rounded choice $\mathcal V=2.5\times10^{16}$, $m_s=4.34\times10^9$ GeV.

For a hypothetical additional Euclidean D3 instanton of unit charge, use the non-QCD scale in [Fallon et al., Eq. (4)](https://arxiv.org/pdf/2606.14575#page=3), with $C_2=1$, $W_0/M_{\rm pl}^3=\mathcal A/M_{\rm pl}=1$, $g_s=1$ and the rounded volume. Then
$$
\Lambda_{\rm E3}^4=\frac{8\pi\tau M_{\rm pl}^4}{128\mathcal V^2}e^{-2\pi\tau},
\qquad \chi_{\rm QCD}=(75.5\,{\rm MeV})^4.
$$

| $\tau$ | $\Lambda_{\rm E3}^4$ (GeV$^4$) | $\Lambda_{\rm E3}^4/\chi_{\rm QCD}$ |
|---:|---:|---:|
| 16.0 | $3.87\times10^{-3}$ | $1.19\times10^{2}$ |
| 17.0 | $7.67\times10^{-6}$ | $2.36\times10^{-1}$ |
| 20.0 | $5.88\times10^{-14}$ | $1.81\times10^{-9}$ |
| 22.0 | $2.25\times10^{-19}$ | $6.94\times10^{-15}$ |
| 22.8 | $1.53\times10^{-21}$ | $4.72\times10^{-17}$ |
| 22.82 | $1.35\times10^{-21}$ | $4.16\times10^{-17}$ |
| 67.0 | $1.10\times10^{-141}$ | $3.40\times10^{-137}$ |

Equality occurs at $\tau\simeq16.77$. At the illustrative $\tau=22.82$ the ratio is well below $10^{-10}$. For a perturbing cosine of the same period this ratio controls the maximum first-order shift of the QCD minimum. The $U(1)_b$ charges forbid bare perturbative powers of $\bar\Phi$. A contribution involving a shifting closed phase must also be gauge invariant and may require charged insertions. This scale comparison supplies neither the spectrum of allowed instantons nor their prefactors.

### 3.3 QCD direction and the residual phase

Write $v=v_{\bar\Phi}$ and $\vartheta=(\theta_a,\theta_b,\theta_c,\theta_d,\alpha_{\bar\Phi})$ in gauge-angle units (the closed angles here absorb $2\pi$). Assume a diagonal kinetic term $\frac12\lVert F\partial\vartheta\rVert^2$, with $F={\rm diag}(f_3,f_b,f_c,f_d,v)$. The two gauge shifts in this sector are
$$
q_b=(2,2,0,-2,-2),\qquad q_a=(0,-9,18,0,0).
$$
The QCD angle $\theta_a+\alpha_{\bar\Phi}$ from the color stack and the anomalous matter current is invariant under both. For $g=(1,0,0,0,1)$, the unit QCD direction in canonical coordinates is $f_a F^{-1}g$. Its projection on the open phase gives
$$
f_a^{-2}=f_3^{-2}+v^{-2},\qquad
w_{\rm open}=\frac{f_a^2}{v^2}=\frac{f_3^2}{f_3^2+v^2}.
$$
With a dominant QCD potential $\chi_{\rm QCD}[1-\cos(\bar\theta+a/f_a)]$ this field relaxes $\bar\theta+a/f_a$ to zero modulo $2\pi$. This requires the other sources of breaking to be negligible or suitably aligned. The single-instanton comparison in §3.2 cannot certify that condition for an unspecified compactification.

The two-dimensional space orthogonal to $Fq_a,Fq_b,F^{-1}g$ has $\theta_a=-\alpha_{\bar\Phi}$. Choose $A$ along the residual projection of $e_5/v$, with positive coefficient $a_q$ of dimension GeV$^{-1}$. In a gauge without the eaten fields,
$$
\alpha_{\bar\Phi}=\frac{w_{\rm open}}{f_a}a+a_q A.
$$
The other residual field, $A_2$, has zero open projection. For the derivative estimate, both residual directions are assumed light on the scale of the core temperature. We neglect the closed-sector matter currents in this local model. Within that approximation $A_2$ has no direct nucleon coupling. If the light fields mix with each other, the sum of their squared projections is unchanged as long as they are equally accessible.

There is a useful direct check on the numerical diagonalization. Define
$$
S=f_3^2+v^2,\qquad H=f_d^2+\frac{4 f_b^2 f_c^2}{f_b^2+4 f_c^2}.
$$
Removing the QCD projection from $e_5/v$ leaves squared norm $1/S$. The vector $Fq_a$ is orthogonal to $e_5/v$. After projecting $Fq_b/2$ off $Fq_a$, its squared norm is $S+H$ and its dot product with $e_5/v$ is $-1$. Hence
$$
a_q^2=\frac1S-\frac1{S+H}.
$$
The code checks this against the singular-value decomposition at each point. In particular, $a_q$ already includes the residual mixing. Multiplying it by $w_{\rm open}$ again would change the physical coupling.

For the diagonal approximation, $f_I^2\simeq M_{\rm pl}^2/(8\pi^2\mathcal V\lvert t_{II}\rvert)$ implies $\lvert t_{II}\rvert\simeq m_s^2/(2\pi g_s^2 f_I^2)$. We retain $2\tau_I\simeq(45.6,61.8,135.7,135.7)$ as a heuristic scale at $\mu=4\times10^9$ GeV and $M_{\rm SUSY}=10^6$ GeV. For instance $\mathbb F_0$ with antinormal class $-K_{\mathbb F_0}$ and $t_s=1$ gives $2(\tau_I+1)$, so $2\tau_I$ is no geometric upper bound.

The five inputs and $f_a$ below are in $10^8$ GeV, and $a_q$ is in $10^{-9}$ GeV$^{-1}$. B4 uses the volume fit at $N=8{,}791$ and B5 at $N=10{,}000$. The other rows use the rounded volume at $N=8{,}791$. These are scale choices, with no explicit base at these $N$.

| Point | $(f_3,f_b,f_c,f_d,v)$ | $\mathcal V/10^{16}$ | $\lvert t_{II}\rvert$ | $f_a$ | $m_a$ (meV) | $w_{\rm open}$ | $a_q$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| B1 | (3.8, 3.8, 3.8, 3.8, 0.5) | 2.50 | 20.8, 20.8, 20.8, 20.8 | 0.49573 | 114.98 | 0.98298 | 2.085489 |
| B2 | (3.8, 2.21, 1.49, 1.49, 0.6) | 2.50 | 20.8, 61.5, 135.3, 135.3 | 0.59266 | 96.18 | 0.97568 | 1.341336 |
| B3 | (3.8, 2.21, 1.49, 1.49, 0.8) | 2.50 | 20.8, 61.5, 135.3, 135.3 | 0.78284 | 72.81 | 0.95756 | 1.319697 |
| B4 | (3.2, 2.11, 1.43, 1.43, 0.6) | 2.74 | 26.8, 61.7, 134.3, 134.3 | 0.58972 | 96.66 | 0.96604 | 1.730293 |
| B5 | (2.3, 1.55, 1.06, 1.06, 0.5) | 5.01 | 28.3, 62.4, 133.4, 133.4 | 0.48859 | 116.66 | 0.95487 | 2.428723 |
| B6 | (3.8, 2.4, 1.7, 1.7, 0.6) | 2.50 | 20.8, 52.1, 103.9, 103.9 | 0.59266 | 96.18 | 0.97568 | 1.453627 |

B2 and B6 have the same $f_3$ and $v$, hence the same QCD mass and quark couplings. Their other three scales differ. The resulting change in $a_q$ shifts the combined peak ratio from 0.780 to 0.871 (§4.3).

The electromagnetic angle used for the ancillary estimates is
$$
\theta_{\rm em}=\tfrac16\theta_a+\theta_b+\tfrac12(\theta_c+\theta_d)
                +\tfrac23\alpha_{\bar\Phi}.
$$
Its contraction with either gauge shift vanishes. Thus $(E/N)_{\rm eff}=(1-w_{\rm open})/6+2w_{\rm open}/3$ along $a$. Along the residual directions one substitutes $\theta_a=-\alpha_{\bar\Phi}$. Section 4.1 gives the resulting quark and nucleon coefficients and §4.5 lists the photon couplings.

## 4. Low-energy matching and SN1987A

### 4.1 One top-Yukawa correction for both fields

Factor the dimensional couplings as in §1. For each field $X$, let $\eta_X$ multiply the open current and $h_X$ be its color anomaly in these units. Then $(\eta_a,h_a)=(w_{\rm open},1)$ and $(\eta_A,h_A)=(1,0)$. The open current includes the top quark even when $h_X=0$. The original calculation used a fixed, unevolved ALP current in both the mixing and cooling routines. Both now use the benchmark’s angle and the common matching below.

Applying [Di Luzio et al., Eqs. (4) and (11)](https://arxiv.org/pdf/2410.04613v2#page=2) with $s_\beta=\sin\beta$ and $c_\beta=\cos\beta$ gives
$$
\begin{aligned}
(u_X^0,d_X^0,s_X^0,t_X^0)&=\eta_X(s_\beta^2,c_\beta^2,c_\beta^2,-c_\beta^2),\\
q_X(2\,{\rm GeV})&=q_X^0+r_q^t t_X^0,\qquad
(r_u^t,r_d^t,r_s^t)=(-0.2276,0.2290,0.2290),\\
(u_X,d_X,s_X)&=\eta_X\big(s_\beta^2+0.2276c_\beta^2,\ 0.7710c_\beta^2,\ 0.7710c_\beta^2\big).
\end{aligned}
$$
The top term raises $u_X$ and lowers both $d_X$ and $s_X$. We use the same reference coefficients at $10^8$ GeV throughout. These coefficients approximate the leading one-loop top-Yukawa contribution. The cited calculation takes the heavy scalar scale to be of order $f_a$. We keep its reference coefficients fixed even though the scalar thresholds of a four-Higgs compactification are undetermined.

For $z=m_u/m_d$, $w_s=m_u/m_s$ (strange quark) and $D=1+z+w_s$, write the nucleon sum and difference as
$$
\begin{aligned}
S_X &= \left(u_X+d_X-h_X\frac{1+z}{D}\right)g_0^{ud}
       +2\left(s_X-h_X\frac{w_s}{D}\right)\Delta_s,\\
I_X &= \left(u_X-d_X-h_X\frac{1-z}{D}\right)g_A,\\
(c_p^X,c_n^X)&=\tfrac12(S_X+I_X,S_X-I_X).
\end{aligned}
$$
Here $c_N^a=c_N$ and $c_N^A=C_N$. Only $a$ needs the gluon-induced chiral rotation. We use $z_0=0.465$, $w_{s0}=0.0233$, $\Delta_s=-0.035$, $g_0^{ud}=\Delta_u+\Delta_d=0.847-0.407=0.440$, and the beta-decay value $g_A(0)=1.2754$ for **both** species. Using the separate central lattice values to reconstruct the isovector charge for just one field would give a different matching. As a check at each density, the signed coefficients satisfy
$$
(c_p,c_n)=(c_p,c_n)_{\rm KSVZ}+w_{\rm open}(C_p,C_n).
$$

For each point we keep the original $\tan\beta$ grid from 0.5 to 2.5 in steps of 0.0005. We minimize $\lvert I_a\rvert$ at the hottest shell, $n/n_0=0.98$, $Y_p=0.25$. The angle is then fixed for both particles, in vacuum, at every density and for the sensitivity tests. We perform no separate ALP optimization. For instance B3 has $t_A^0=-0.40963$ and $t_a^0=-0.39225$.

**QCD axion.** The first two coefficient columns are ultraviolet couplings in the convention of §1. The next two are at 2 GeV. The final columns give the matched coefficients in vacuum and at the peak of the temperature profile.

| Point | $\tan\beta$ | $C_{auu}^0$ | $C_{add}^0$ | $u_a$ | $d_a=s_a$ | $(c_p,c_n)_{\rm vac}$ | $(c_p,c_n)_{\rm pk}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| B1 | 1.1850 | 0.57413 | 0.40886 | 0.66718 | 0.31523 | $(-0.01570,-0.00612)$ | $(-0.01223,-0.01212)$ |
| B2 | 1.1895 | 0.57165 | 0.40402 | 0.66361 | 0.31150 | $(-0.01708,-0.00769)$ | $(-0.01365,-0.01365)$ |
| B3 | 1.2005 | 0.56531 | 0.39225 | 0.65459 | 0.30242 | $(-0.02071,-0.01139)$ | $(-0.01729,-0.01734)$ |
| B4 | 1.1950 | 0.56817 | 0.39787 | 0.65872 | 0.30676 | $(-0.01912,-0.00955)$ | $(-0.01565,-0.01556)$ |
| B5 | 1.2020 | 0.56430 | 0.39057 | 0.65320 | 0.30113 | $(-0.02132,-0.01187)$ | $(-0.01787,-0.01785)$ |
| B6 | 1.1895 | 0.57165 | 0.40402 | 0.66361 | 0.31150 | $(-0.01708,-0.00769)$ | $(-0.01365,-0.01365)$ |

**Residual ALP₁.** The quark entries are at 2 GeV. The final two columns give $G_A=(g_{Ap}^2+g_{An}^2)^{1/2}=m_N a_q(C_p^2+C_n^2)^{1/2}$ in units of $10^{-10}$. The capital $G_A$ denotes a coupling norm, distinct from the hadronic axial charge $g_A$.

| Point | $u_A$ | $d_A=s_A$ | $(C_p,C_n)_{\rm vac}$ | $(C_p,C_n)_{\rm pk}$ | $G_{A,\rm vac}$ | $G_{A,\rm pk}$ |
|---|---:|---:|---:|---:|---:|---:|
| B1 | 0.67873 | 0.32069 | $(0.43697,-0.01968)$ | $(0.33257,0.08472)$ | 8.5592 | 6.7155 |
| B2 | 0.68015 | 0.31927 | $(0.43884,-0.02144)$ | $(0.33361,0.08379)$ | 5.5295 | 4.3290 |
| B3 | 0.68360 | 0.31583 | $(0.44335,-0.02571)$ | $(0.33611,0.08153)$ | 5.4989 | 4.2825 |
| B4 | 0.68188 | 0.31754 | $(0.44110,-0.02358)$ | $(0.33486,0.08266)$ | 7.1714 | 5.5996 |
| B5 | 0.68406 | 0.31536 | $(0.44396,-0.02628)$ | $(0.33645,0.08122)$ | 10.1346 | 7.8873 |
| B6 | 0.68015 | 0.31927 | $(0.43884,-0.02144)$ | $(0.33361,0.08379)$ | 5.9924 | 4.6914 |

At B3 the evolved up and down coefficients give $u_A-d_A\simeq0.368$. The ALP has no gluon-induced isovector term to cancel this difference. The medium reduces $I_A$ from about 0.469 to 0.255 at the peak, while $S_A\simeq0.418$ stays fixed for $\kappa=0$. Thus $C_n=(S_A-I_A)/2$ changes sign and $C_p=(S_A+I_A)/2$ falls. This explains the sensitivity of the peak comparison to the ALP treatment.

**Vacuum checks.** Setting $\eta_a=0$ gives $(-0.4452,+0.0132)$ for KSVZ in this prescription. For $w_{\rm open}=0.983$, $\tan\beta=\sqrt2$ and the top term switched off as a check, we find $(-0.0315,+0.0091)$, compared with $(-0.0344,-0.0005)$ from the UV fit of [Grilli di Cortona et al., Eq. (50)](https://arxiv.org/pdf/1511.02867). At $\tan\beta=1.19$ including the top term we find $(-0.0137,-0.0080)$. Inserting the evolved light coefficients into the older UV fit gives $(-0.0161,-0.0170)$ and is only a numerical comparison since that fit already includes running. It is unused in the cooling estimates.

### 4.2 Finite-density prescription

Set $x=n/n_0$, $n_0=0.16\,{\rm fm}^{-3}$, $y=Y_p$ and $(b_1,b_2,b_3)=(0.35,-0.022,0.017)$. Following [Di Luzio et al., Eqs. (18)–(24)](https://arxiv.org/pdf/2410.04613v2#page=4), we use
$$
\begin{aligned}
z &= z_0[1-2b_2(1-2y)x],\\
w_s &= w_{s0}[1-(b_1+b_2(1-2y)-b_3)x],\\
g_0^{ud}(n) &= 0.440(1+\kappa x),\qquad \Delta_s(n)=-0.035,\\
\frac{g_A(n)}{g_A(0)} &= 1+\frac{n}{f_\pi^2\Lambda_\chi}
 \left[\frac{c_D}{4g_A(0)}-\frac{I(m_\pi/k_F)}{3}
 \left(2\hat c_4-\hat c_3+\frac{\Lambda_\chi}{2m_N}\right)\right],\\
I(u)&=1-3u^2+3u^3\arctan(1/u).
\end{aligned}
$$
We take $k_F=270x^{1/3}$ MeV, $m_\pi=135$ MeV, $f_\pi=92.2$ MeV, $\Lambda_\chi=700$ MeV, $c_D=-0.85$, $2\hat c_4-\hat c_3=9.1$ and $\hbar c=197.327$ MeV fm. The default uses this Park prescription and $\kappa=0$. For $A$, the $z,w_s$ terms drop out since $h_A=0$, but $g_A(n)$ and $g_0^{ud}(n)$ still enter.

At B2 with $y=0.25$, the density dependence is as follows. The last column keeps just one quarter of the shift $g_A(n)-g_A(0)$ as a sensitivity check.

| $n/n_0$ | $g_A(n)/g_A(0)$ | $(c_p,c_n)$ | $(C_p,C_n)$ | $(c_p,c_n)$, quarter shift |
|---|---:|---:|---:|---:|
| 0.00 | 1.000 | $(-0.0171,-0.0077)$ | $(0.4388,-0.0214)$ | $(-0.0171,-0.0077)$ |
| 0.50 | 0.798 | $(-0.0149,-0.0112)$ | $(0.3924,0.0250)$ | $(-0.0152,-0.0109)$ |
| 0.98 | 0.543 | $(-0.0136,-0.0137)$ | $(0.3336,0.0838)$ | $(-0.0136,-0.0137)$ |
| 1.50 | 0.246 | $(-0.0137,-0.0149)$ | $(0.2654,0.1520)$ | $(-0.0123,-0.0163)$ |
| 2.00 | -0.049 | $(-0.0152,-0.0147)$ | $(0.1974,0.2200)$ | $(-0.0114,-0.0186)$ |

The negative extrapolation at $2n_0$ warns against precision claims at high density. It is shown solely as a check. The ten sampling points reach $1.80n_0$, where this approximation is already uncertain. The mild shift is a proxy, without a fit to an alternative many-body calculation.

### 4.3 Derivative emission from the QCD axion and ALP₁

**Prescription.** We treat the two light particles as distinct, freely escaping final states. We add their contributions after squaring. Our main estimates use the same in-medium matrix elements for both particles at each density. The alternative labelled “fixed $A$” keeps the ALP at its **RG-evolved** vacuum coefficients while the QCD axion still uses the local medium. There is no second tuning of $\tan\beta$.

Let $Q$ denote the QCD axion in the following ratios. Set $G_Q^2=g_{ap}^2+g_{an}^2$, $G_A^2=g_{Ap}^2+g_{An}^2$ and $B=3.6\times10^{-19}$. Subscripts $v$ and $*$ denote vacuum and the temperature peak at $r=8.5$ km, $x=0.98$, $y=0.25$, $T=36$ MeV. The comparisons are
$$
\begin{aligned}
 R_{\rm vac}&=(G_{Q,v}^2+G_{A,v}^2)/B,&
 R_{\rm pk}^{A\,{\rm vac}}&=(G_{Q,*}^2+G_{A,v}^2)/B,\\
 R_{\rm pk}&=(G_{Q,*}^2+G_{A,*}^2)/B,&
 R_{\rm cons}&=(r_Q G_{Q,v}^2+G_{A,v}^2)/B.
\end{aligned}
$$
Here $r_Q$ is the ratio of the in-medium to the vacuum **QCD-only** shell sum with no $np$ term. The “conservative” proxy retains the original definition. It is a sensitivity measure, with no guarantee of bounding a physical rate.

| Point | $m_a$ (meV) | $R_{\rm vac}$ | $R_{\rm pk}^{A\,{\rm vac}}$ | $R_{\rm pk}$ | $R_{\rm cons}$ | $r_Q$ |
|---|---:|---:|---:|---:|---:|---:|
| KSVZ15 | 15.00 | 3.360 | 2.102 | 2.102 | 3.461 | 1.030 |
| B1 | 114.98 | 2.318 | 2.330 | 1.548 | 2.742 | 2.502 |
| B2 | 96.18 | 1.094 | 1.109 | 0.780 | 1.397 | 2.240 |
| B3 | 72.81 | 1.063 | 1.079 | 0.749 | 1.256 | 1.865 |
| B4 | 96.66 | 1.750 | 1.771 | 1.213 | 2.079 | 2.023 |
| B5 | 116.66 | 3.463 | 3.507 | 2.382 | 3.971 | 1.833 |
| B6 | 96.18 | 1.242 | 1.257 | 0.871 | 1.545 | 2.240 |
| Q-only | 45.41 | 0.278 | 0.295 | 0.295 | 0.388 | 1.399 |

For B3, the four norms $(G_{Q,v},G_{A,v},G_{Q,*},G_{A,*})$ in units of $10^{-10}$ are $(2.8329,5.4989,2.9349,4.2825)$. The vacuum numerator in these units is $2.8329^2+5.4989^2$, to be compared with 36. The larger residual proton coupling offsets the suppression of the QCD current. **No B1–B6 point is below one for $R_{\rm vac}$, $R_{\rm pk}^{A\,{\rm vac}}$ or $R_{\rm cons}$. Only B2, B3 and B6 are below one for $R_{\rm pk}$** with the default inputs.

As a check on the angle grid, write $t=\tan\beta$. The continuous zero of $I_a$ at the peak satisfies
$$
w_{\rm open}\left(1-\frac{1.5434}{1+t^2}\right)=\frac{1-z}{1+z+w_s}.
$$
Using this zero for both particles in place of the minimizing grid point changes $R_{\rm pk}$ by less than 0.00017 in each of B1–B6. The set below one is unchanged. This checks the numerical step size only.

KSVZ15 and Q-only are controls. The latter uses $f_3=3.8\times10^8$ GeV, $v=1.33\times10^8$ GeV and sets $a_q=0$ by hand. Its mass is 45.41 meV. It is below one in all four columns, but it omits the residual field and does not represent another five-phase benchmark.

**Shell comparison.** The ten points in `PNS_SHELLS` give an illustrative proto-neutron star profile motivated by [Di Luzio et al., Fig. 1 and Eq. (27)](https://arxiv.org/pdf/2410.04613v2#page=7). They are schematic samples at one time, with no fitted radial widths, nuclear response or transport calculation. For kernel $j=0,1$ and $X=Q,A$, set $\lambda_Q=1/f_a$, $\lambda_A=a_q$, $P=c_p^X$ and $N=c_n^X$. The sum is
$$
\begin{aligned}
 W_j(P,N;y)&=y^2P^2+(1-y)^2N^2
       + j\,2y(1-y)(P^2+N^2),\\
 \mathcal S_{X,j}&=\lambda_X^2\sum_i x_i^2 T_i^{7/2}r_i^2
                      W_j(P_i,N_i;y_i).
\end{aligned}
$$
Here $j=0$ omits the $np$ term and $j=1$ includes a schematic version. Each column is divided by $\mathcal S_{{\rm KSVZ15},j}$ with **vacuum** KSVZ coefficients at every point. Thus $r_Q=\mathcal S_{Q,0}^{\rm med}/\mathcal S_{Q,0}^{\rm vac}$. The KSVZ15 row in the numerator is evaluated in medium, so it need not be one. The “fixed $A$” columns give the sum for the alternative treatment. Entries are rounded after addition.

| Point | $Q_0$ | $A_0$ | Sum 0 | $Q_1$ | $A_1$ | Sum 1 | Fixed $A$, sum 0 | Fixed $A$, sum 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| KSVZ15 | 1.0299 | 0.0000 | 1.0299 | 0.6877 | 0.0000 | 0.6877 | 1.0299 | 0.6877 |
| B1 | 0.4376 | 0.5774 | 1.0150 | 0.1380 | 0.4045 | 0.5425 | 1.0490 | 0.7444 |
| B2 | 0.3883 | 0.2380 | 0.6263 | 0.1218 | 0.1678 | 0.2896 | 0.6441 | 0.3750 |
| B3 | 0.3598 | 0.2286 | 0.5883 | 0.1124 | 0.1637 | 0.2761 | 0.6148 | 0.3631 |
| B4 | 0.5106 | 0.3945 | 0.9051 | 0.1604 | 0.2803 | 0.4407 | 0.9427 | 0.5865 |
| B5 | 0.9799 | 0.7733 | 1.7533 | 0.3067 | 0.5549 | 0.8616 | 1.8473 | 1.1584 |
| B6 | 0.3883 | 0.2795 | 0.6678 | 0.1218 | 0.1971 | 0.3189 | 0.6888 | 0.4191 |
| Q-only | 0.4454 | 0.0000 | 0.4454 | 0.1387 | 0.0000 | 0.1387 | 0.4454 | 0.1387 |

Under either ALP prescription, B2, B3, B4 and B6 are below one for $j=0$. For $j=1$, all six are below one with both species in medium. Holding $A$ fixed at its evolved vacuum values pushes B5 to 1.1584, leaving the other five below one. Adding the positive $np$ term also increases the denominator. It gives more weight to the proton coupling, which is large in the KSVZ reference. The vacuum KSVZ15 coupling ratio in the preceding table is 3.360, so the two reference tests are numerically quite different.

**Sensitivity to the medium.** The next table varies $\kappa$ in both species together, at fixed angle. The quarter-shift column uses $\kappa=0$. These are illustrative choices of hadronic inputs, without statistical weights.

| Point | $R_{\rm pk}(-0.3)$ | $R_{\rm pk}(+0.3)$ | $R_{\rm pk}$, quarter shift | Sum 0 at $-0.3$ | Sum 0 at $+0.3$ |
|---|---:|---:|---:|---:|---:|
| B1 | 1.042 | 2.232 | 2.091 | 0.643 | 1.674 |
| B2 | 0.546 | 1.090 | 1.008 | 0.435 | 0.940 |
| B3 | 0.500 | 1.075 | 0.978 | 0.374 | 0.929 |
| B4 | 0.815 | 1.741 | 1.601 | 0.579 | 1.440 |
| B5 | 1.568 | 3.457 | 3.163 | 1.073 | 2.856 |
| B6 | 0.601 | 1.229 | 1.139 | 0.453 | 1.026 |

Taking $\kappa=+0.3$ moves B2, B3 and B6 above one at the peak. The two shell weights and the choices of density response probe different uncertainties. No confidence interval is inferred from them.

### 4.4 Shift-symmetry breaking and the scope of the cooling test

The derivative sums omit a process that can **dominate for astrophobic QCD axions**. The chiral rotation of $aG\widetilde G$ gives the quark mass matrix an axion-dependent phase. The isospin-breaking part of the chiral Lagrangian then contains the vertex of [Springmann, Stadlbauer, Stelzl and Weiler (SSSW), Eq. (5) and Fig. 2](https://arxiv.org/pdf/2410.19902v2#page=2),
$$
\mathcal L_{\pi N}^{(2)}
\supset -\hat c_5 m_\pi^2\frac{4z}{(1+z)^2}
          \frac{a\,\pi^i}{f_a f_\pi}\,\bar N\tau^i N .
$$
Here $N$ is the nucleon doublet and $[\hat c_5]={\rm GeV}^{-1}$ in the SSSW convention. One exchanged pion and this vertex allow **tree-level $NN\to NN a$**, even when $c_p=c_n=0$. The source is fixed by QCD breaking of the shift symmetry. There is no suppression by $w_{\rm open}$ beyond its role in determining the physical $f_a$. The field $A$ has zero QCD anomaly, so this contribution is counted once for $a$. It is distinct from the loop-induced nucleon electric dipole interaction and does not require a population of real pions.

[SSSW, Eqs. (9)–(16) and Fig. 4](https://arxiv.org/pdf/2410.19902v2#page=3) include the tree process and higher-order contributions in their LO+NLO luminosity. Their calculation integrates nucleon phase space with Pauli blocking and a stellar profile with redshift and fluid-motion corrections. They use $L_a\lesssim L_\nu$ at one second, with $L_\nu=5.5\times10^{52}$ erg/s. At **68% C.L.** they quote
$$
f_a>(1.1^{+0.4}_{-0.6})\times10^8\ {\rm GeV},
\qquad m_a<(53^{+73}_{-13})\ {\rm meV}.
$$
The error estimate includes input parameters and truncation of the chiral expansion. The stellar model is another source of dependence (their Appendix B).

We can estimate the importance of this channel without assigning an absolute luminosity to the schematic shell sums. For $m_a\ll T$ in the free-streaming regime, the squared amplitudes scale as $f_a^{-2}$. Keeping the stellar calculation fixed, normalize to the published value $f_\star$ at which the channel saturates the one-second criterion. Then
$$
\frac{L_{\rm br}(f_a)}{L_\nu}\simeq \left(\frac{f_\star}{f_a}\right)^2,\qquad
 f_\star=1.1\times10^8\ {\rm GeV}.
$$
We use the quoted **decay-constant** limit for this rescaling and vary it to $0.5$ and $1.5$ in units of $10^8$ GeV. The published mass and decay-constant limits are rounded. We do not invert one rounded endpoint to redefine the other.

| Point | $f_a$ ($10^7$ GeV) | $m_a$ (meV) | $L_{\rm br}/L_\nu$ | At the two $f_\star$ endpoints | $L_{\rm br}$ ($10^{53}$ erg/s) |
|---|---:|---:|---:|---:|---:|
| B2 | 5.927 | 96.18 | 3.44 | 0.71, 6.41 | 1.89 |
| B3 | 7.828 | 72.81 | 1.97 | 0.41, 3.67 | 1.09 |

All six B points are on the high-mass side of the central 53 meV limit. **B2 and B3 are beyond the central limit but within its quoted uncertainty** in both $m_a$ and $f_a$. The 40–126 meV range describes uncertainty in the upper limit. It is not an allowed mass interval. The endpoint columns likewise show sensitivity to the published threshold. They are not a confidence interval from a fit to this model.

The rescaling uses the published shift-breaking calculation, including its higher-order terms. It does not isolate the $\hat c_5$ diagram numerically. Its central value alone exceeds $L_\nu$ for B2 and B3. We do **not** add $L_{\rm br}/L_\nu$ to the ratios in §4.3. The denominators, nuclear treatment and stellar profiles differ. A physical total requires the QCD amplitudes in a common calculation, including any interference, plus emission of distinct light particles with consistent transport. We make no joint exclusion or cooling-viability claim.

### 4.5 Other residual couplings and assumptions

**Pions.** A small isovector derivative coefficient alone does not calculate $\pi N\to Na$. For example, the vacuum proxy $[(c_p^X-c_n^X)\lambda_X f_{15}/(c_p-c_n)_{\rm KSVZ}]^2$ at B2 is 0.0172 for the QCD axion and 0.262 for $A$. At B3 it is 0.00974 and 0.263. Neither this quantity nor its near-zero QCD value in the dense inner sample is a pion emissivity. The $\hat c_5$ vertex also allows conversion of real pions if they are abundant. [SSSW, Appendix A](https://arxiv.org/pdf/2410.19902v2#page=5) discuss this separately. We have no pion distribution or full conversion calculation here.

**Photons and leptons.** For comparison with the original estimates, let $P_X$ be the projection of $\theta_{\rm em}$ onto a canonical field, in GeV$^{-1}$. In particular $P_a=(E/N)_{\rm eff}/f_a$. Put $D_a=1.92/f_a$ and $D_A=D_{A_2}=0$. We report magnitudes in the convention $\mathcal L\supset g_{X\gamma}XF\widetilde F/4$. The photon-induced electron contribution alone is estimated with separate UV and IR logarithms,
$$
\begin{aligned}
 |g_{X\gamma}|&=\frac{\alpha_{\rm em}}{2\pi}|P_X-D_X|,\\
 |g_{Xe}^{\gamma}|&=\frac{3\alpha_{\rm em}^2m_e}{4\pi^2}
 \left|P_X\ln\frac{f_a}{m_e}-D_X\ln\frac{1\,{\rm GeV}}{m_e}\right|.
\end{aligned}
$$
Here $\alpha_{\rm em}=1/137.036$ and $m_e=0.511$ MeV. For the open lepton current, the choice $\delta_e=s_\beta^2$ cancels the tree coefficient $-s_\beta^2+\delta_e$ for both fields. Without that choice the ALP contribution $m_e a_q s_\beta^2$ is about $4.0\times10^{-13}$ at B2 and B3. The photon-induced terms below exclude other electroweak running, including possible top-induced lepton couplings, and the unknown Kähler currents. The table therefore cannot establish electrophobia at low energy.

Photon entries are in $10^{-12}$ GeV$^{-1}$, electron terms in $10^{-17}$ and $\mathcal B_K$ in $10^{-10}$. Dashes mark controls with no ALP.

| Point | $(E/N)_{\rm eff}$ | $g_{a\gamma}$ | $g_{ae}^{\gamma}$ | $\mathcal B_K$ | $g_{Ae}^{\gamma}$ | $(g_{A\gamma},g_{A_2\gamma})$ |
|---|---:|---:|---:|---:|---:|---:|
| KSVZ15 | 0.0000 | 5.87 | 7.92 | 0.000 | — | — |
| B1 | 0.6582 | 29.56 | 8.75 | 4.109 | 8.54 | $(1.90,3.57)$ |
| B2 | 0.6545 | 24.80 | 7.41 | 2.875 | 13.27 | $(2.93,7.19)$ |
| B3 | 0.6454 | 18.91 | 5.47 | 1.648 | 13.38 | $(2.92,7.19)$ |
| B4 | 0.6497 | 25.02 | 7.00 | 2.904 | 14.36 | $(3.17,7.51)$ |
| B5 | 0.6441 | 30.33 | 7.34 | 4.230 | 19.43 | $(4.32,10.18)$ |
| B6 | 0.6545 | 24.80 | 7.41 | 2.875 | 12.24 | $(2.70,6.46)$ |
| Q-only | 0.6121 | 12.10 | 2.47 | 0.641 | — | — |

**Flavor.** To expose the alignment assumption, the table retains the unmixed M1 estimate $\mathcal B_K\simeq10^{-2}(m_a/200\,{\rm meV})^2\lvert\omega_{12}\rvert^2$ with $\lvert\omega_{12}\rvert=0.0086\times0.041$ for a CKM-like rotation. This is the scale estimate from [Di Luzio et al., Eq. (11)](https://arxiv.org/pdf/1712.04940#page=4). At B2 and B3 it exceeds the $7.3\times10^{-11}$ comparison used there. At B2 it would require $\lvert\omega_{12}\rvert^2\lesssim 3.2\times10^{-8}$. The analogous lepton estimate $f_a/\sqrt{\delta_e\delta_\mu}\gtrsim 2\times10^9$ GeV gives $\delta_\mu\lesssim 1.5\times10^{-3}$ at B2. These are indicative single-field tests. The quiver does not compute the rotations or a joint flavor limit for all light states.

## 5. Reproduction and checks

Run from the directory containing [analyze_ftheory_axion.py](analyze_ftheory_axion.py). The calculation uses Python 3, NumPy and SciPy. The recorded run used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3, with one CPU core.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_ftheory_axion.py
python3 tables.py
python3 verify_results.py
```

The full run writes [results_data.json](results_data.json). It replays the 400 sequences of blow-ups in [toric_paths.json](toric_paths.json) and recomputes the geometry and linear programs. Use `python3 analyze_ftheory_axion.py --verify-paths` to regenerate the sequences from seed 2026 and compare them before the scan. The archived sequences keep the sample fixed if the iteration order or random sampler changes across versions. Solver choices among degenerate optima can affect diagnostics evaluated at the returned points.

For a quick rerun of the charge checks and all cooling results, use `python3 analyze_ftheory_axion.py --matching-only`. It leaves the full file intact. To verify a fresh quick run, use `python3 analyze_ftheory_axion.py --matching-only --output quick.json` followed by `python3 verify_results.py quick.json`. No external simulation files are required.

- `part1` contains the finite-difference and toric checks.
- `part2.imr_comparison` records the quantitative comparison between Ibáñez, Marchesano and Rabadán (`hep-th/0105155`) and the modified local spectrum. `part2.axion_benchmarks` contains the five inputs, mixing projection, $\tan\beta$, running and ALP coefficients. The entries `g_ap_res` and `g_an_res` are magnitudes. Signed coefficients are given as `Cp_ALP1_vac` and `Cn_ALP1_vac`.
- `part3.conventions` records the shell profile and normalization. `part3.m1_table` contains both treatments for every benchmark and both controls. The default peak and shell fields use both species in medium. The suffix or infix `vac_alp` explicitly freezes $A$. The field `g_tot_worst_medvac_over_3p6em19` is $R_{\rm cons}$. The separate `SSSW` entries use `part3.SSSW_inputs`.
- [tables.py](tables.py) checks all 17 solution tables, `issue.md`, `README.md`, `result.json` and `report.md` against the saved output, including verifying that none of the previously withdrawn values appear. Add `--print` to render the tables. [verify_results.py](verify_results.py) independently checks (using only the Python standard library) the IMR (`hep-th/0105155`) vs modified-spectrum comparison and 64-entry cubic anomaly factorization, the 1-loop RG table, Gram–Schmidt photon/electron couplings, the finite-density sweep, and the benchmark calculations using an independent projection and direct matching. With the full file it also reconstructs the fan for trial 232 and verifies the integer LP certificate. The platform format check does not verify physics.

## 6. Scope and remaining work

1. The analytic closed-string estimate uses leading matter metrics, a specified light direction and restricted surfaces. The small-$h^{1,1}$ samples cannot settle the large-$h^{1,1}$ question.
2. The four-stack model supplies local chiral charges and selection rules. A compact elliptic fourfold with suitable divisors and matter curves (including the $b'\to b$ antisymmetric singlet $\bar\Phi$), quantized fluxes, D3 tadpole cancellation, the required modified Green–Schwarz and Stückelberg couplings and moduli stabilization remains to be constructed. We assume the gauge-invariant QCD direction survives other instantons. A full potential is required to test strong CP.
3. The diagonal kinetic matrix, $v$ and flavor alignment are inputs. For B2, $v^2/m_s^2\simeq1.9\times10^{-4}$ indicates the needed scale of a Fayet–Iliopoulos term. The assumed light Higgs spectrum needs a small superpotential coupling ($\lambda v$ of order $10^2$ GeV gives $\lambda\sim1.7\times10^{-6}$), or tuned soft terms. Mixing, additional matter currents and actual threshold running could change the cancellations.
4. The corrected derivative tests, including $A$, and the separately normalized shift-breaking channel give no demonstrated cooling escape. A calculation in a common stellar model must account for the residual light spectrum, the nucleon and pion channels, the medium response and propagation. The approximate 15 meV ceiling is a reference for gluon-only couplings. This analysis establishes no revised ceiling in mass or in $h^{1,1}$.
