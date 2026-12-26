# PC-014495: Axion-Charged Cosmic Superstrings from D-Brane Inflation (Analytic Partial)

**Verdict scope:** `partial` (rigorous analytic classification, explicit Calabi–Yau threefold orientifold topology + Green–Schwarz + tadpole verification, generalized Kähler stability-wall theorem, and quantitative cosmological/obstruction audit). **Explicitly NOT claimed:** a globally complete Calabi–Yau flux compactification with solved period equations $D_A W_{\rm flux} = 0$, 10D-derived perturbative Kähler coefficients $(\alpha, \beta, L)$, full Kähler-sector mass matrix, and backreacted warped-throat embedding.

**Reproduction command** (1 CPU core, $<1\text{ GB}$ RAM, $\approx 15\text{ s}$):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-014495 python3 submission/PC-014495/verify_pc014495.py
```
Outputs: [`results.json`](results.json), [`classification_table.csv`](classification_table.csv), [`stability_wall_benchmarks.csv`](stability_wall_benchmarks.csv).

---

## 0. Summary of Results

1. **Exact Orientifold-Parity & Wess–Zumino Classification (Sec. 1):** Using the Type IIB orientifold parities verified against GKP (`hep-th/0105097`), CMP (`hep-th/0312067`), Grimm–Louis (`hep-th/0403067`), and Benabou et al. (`2312.08425`), we prove:
   - **Smooth O3/O7 no-go for unwrapped D3–$\overline{\text{D3}}$:** Both $B_2(x)$ and $C_2(x)$ are odd under $\mathcal{O}_{(1)} = (-1)^{F_L}\Omega_p\sigma^*$ with $\sigma^*|_{\mathbb{R}^{1,3}} = +1$ and $H^0_-(X) = 0$; hence no F1, D1, or $(p,q)$ string couples to a massless 4D 2-form.
   - **Exact survival rule for D$(3+2k)$–$\overline{\text{D}(3+2k)}$ tachyon vortices ($k=0,1,2$):** Wrapping a brane–antibrane pair on an internal $2k$-cycle $\Sigma_{2k}$ (plus orientifold image) cancels net D$(3+2k)$ charge identically and leaves a cosmic string D$(1+2k)$ in net homology class $[\Sigma_{2k}] + \eta_{2+2k}[\sigma(\Sigma_{2k})]$, where $\eta_{2+2k} = \mathcal{O}(C_{2+2k}) = \mathcal{O}(C_{4+2k})\mathcal{O}(F_{\rm wv}) \in \{\pm 1\}$ matches the required $\sigma^*$ eigenvalue of the surviving 4D 2-form. In **O3/O7**, the surviving channels are:
     - **(i) D5–$\overline{\text{D5}}$** on $\Sigma_2$ with $[\Sigma_2+\sigma(\Sigma_2)] \neq 0 \in H_2^+(X)$ $\to$ $\text{D3}|_{\Sigma_2+\sigma(\Sigma_2)}$ coupled to $D_2^\alpha(x)$ (dual to even $C_4$ Kähler axion $\rho_\alpha$);
     - **(ii) D7–$\overline{\text{D7}}$** on $D$ with $[D-\sigma(D)] \neq 0 \in H_4^-(X)$ $\to$ $\text{D5}|_{D-\sigma(D)}$ coupled to $\tilde c_2^a(x)$ (dual to odd $C_2$ axion $c^a$);
     - **(iii) Fractional D3–$\overline{\text{D3}}$** in a pair of $\mathbb{Z}_2$-image orbifolded warped throats (extending CMP `hep-th/0312067`, Sec. 4.3, with Standard Model branes separated outside the inflationary throat).
   - **O5/O9 flux obstruction:** Under $\mathcal{O}_{(2)} = \Omega_p\sigma^*$ ($\sigma^*\Omega = +\Omega$), $C_2(x)$ survives (universal linear multiplet $(\phi, C_2)$), as do $D_2^a$ ($H^{1,1}_-$) and $\tilde c_2^\alpha$ ($H^{2,2}_+$). However, $\sigma^* F_3 = +F_3$ and $\sigma^* H_3 = -H_3$ with orientation-preserving holomorphic $\sigma$, forcing $\int_X F_3 \wedge H_3 = 0$ and forbidding standard GKP $G_3 = F_3 - \tau H_3$ warped-throat D3-tadpole stabilization.

2. **Explicit Compact CY$_3$ Orientifold Verification (Sec. 2):** Starting from the three explicit $h^{1,1}=3$ divisor-exchange examples of Gao & Shukla (`1307.1139`, Secs. 4.1 & 4.3), we verify GLSM involution matrices $M\in GL(3,\mathbb{Z})$, $\sigma^*\Omega$ signs, Chern classes, $\chi(X)$, and divisor Euler characteristics (and record two minor typographical factors in GS's printed $I_3(D_+, D_-)$ expansions). Our **primary explicit model** is **GS 4.3b** (double cover of $\mathbb{P}^1_2\times\mathbb{P}^1_3\times\mathbb{P}^1_6$ branched over a $\sigma$-symmetric $(4,4,4)$ polynomial; $(h^{2,1},h^{1,1})=(115,3)$, $\chi=-224$, $h^{1,1}_+=2$, $h^{1,1}_-=1$, $h^{2,1}_+=47$, $h^{2,1}_-=68$):
   - We exhibit an explicit integer-coefficient $\sigma$-symmetric $f_{4,4,4}$ and verify by exact Gröbner bases that its O7-plane (4 affine charts over $\mathbb{Q}$) and CY$_3$ branch locus (8 affine charts over $\mathbb{F}_{101}$, hence over $\mathbb{C}$ by properness of $(\mathbb{P}^1_{\mathbb{Z}})^3$) are everywhere smooth, with $N_{O3}=0$, $[O7]=[D_3+D_6]$, $\chi(O7)=48$, $\int D_{O7}^3=0$, and exact BBHL coefficient $\xi = 14\zeta(3)/\pi^3 \approx 0.542755$ ($\beta/\sqrt{g_s}=7/2$ identically).
   - With an $SO(8)$ D7 stack on $O7$ ($\mathcal{F}=0$), the D7 tadpole $[D_{\rm D7}]=8(D_3+D_6)$ and D3 tadpole ($Q_{O7}=8$, $Q_{D7}=16$, $Q_{D3}^{\max}=24$ in the covering space, `0811.2936` eqs. (1084)–(1106)) cancel exactly, and the inflationary pair $\text{D7}(D_3)+\overline{\text{D7}}(D_3)$ (+ images on $D_6$) contributes exactly $0$ to all D7, D5, and D3 tadpoles.
   - Using Jockers–Louis (`hep-th/0409098`, CS eq. (3.36), $\mathcal{B}^b = b^b - \ell f^b$ eq. (3.17), $P_-$ eq. (3.12), Stueckelberg gauging eq. (4.14)), we verify the exact gauging structure: $c^-$ and $\rho_2$ are uncharged under the $SO(8)$ background stack on $O7$ (no $U(1)$, $P=0$) and under any $\sigma$-invariant spectator/SM D7 stack with $[S^{(1)}]-[S^{(2)}]=0$ ($P=0$), whereas a **non-invariant** spectator D7 stack ($P\neq 0$, e.g. on $D_3$ + image $D_6$) Higgses $c^-$ even at $f^-=0$ (and gauges $\rho_2$ linearly in $\mathcal{B}^-$ via $\mathcal{K}_{2--}=-1$). During inflation, the relative $U(1)_-=(A_1-A_2)/2$ on the mobile $\text{D7}(D_3)$–$\overline{\text{D7}}(D_3)$ pair (+ images) Stueckelberg-eats $c^-$ while $T=0$; upon complete annihilation (Sen vacuum $V(T)\to 0$), the open-string $U(1)_1\times U(1)_2$ disappears from the closed-string EFT, leaving $c^-$ un-Higgsed and ultra-light ($m_{c^-}/H_{\rm inf}\ll 10^{-10^4}$, $S_{\rm ED1}=4\pi t_p/g_s$) around the $\text{D5}|_{D_3-D_6}$ vortex.
   - **Honest quantitative tensions on unwarped GS 4.3b D7–$\overline{\text{D7}}$:** Exact canonical reduction yields $f_{c^-}/M_{\rm P} = g_s/(4\pi t_p)$, $G\mu_q = g_s/(8\pi t_p)$, $\mu_q/(f_{c^-} M_{\rm P}) = 4\pi$ (reflecting cover winding $q_-=2$ and the non-factorizable double-cover factor $\sqrt{2}$), and $V_0/M_{\rm P}^4 = g_s^3/(2\pi t_2 t_p^3)$. On a round $\mathbb{P}^1_3$, the codimension-2 log potential $V = V_0[1 + (g_s/2\pi)\ln(r/R)]$ has $\varphi_{\max}/M_{\rm P} = \sqrt{\pi g_s}/2$, giving $N_{e,\max} = \pi^2/4 \approx 2.467 \ll 56$ for single-brane motion ($\pi^2/8 \approx 1.234$ for symmetric brane+antibrane reduced mass $m/2$, ignoring antipodal image-charge flattening) and $n_s \simeq 1 - 1/N_e \approx 0.982$; at $V_0 \sim 8\times 10^{-17}\,M_{\rm P}^4$ ($g_s=0.1, t_2=2, t_p=10^4$), $G\mu_q \approx 3.98\times 10^{-7}$ (above stable-string PTA bounds); and $t_2$ requires separate stabilization.

3. **Generalized Kähler Stability Wall Theorem (Sec. 3):** Extending Singh (`2611.08491`, App. B), we solve $U_\sigma = U_{\sigma\sigma} = 0$ in closed form with a single-parameter elementary uniformization for **all** anti-brane volume weights $n\in(0,4)$ in $U(\sigma,a) = a\sigma^{-n} + \alpha\sigma^{-4} - \beta\sigma^{-9/2}(\ln\sigma - L)$, covering warped $\overline{\text{D3}}$ / GS 4.3a $\overline{\text{D7}}$ ($n=2$), GS 4.3b $\overline{\text{D7}}$ at fixed $t_2$ ($n=9/4$), unwarped bulk $\overline{\text{D5}}$ ($n=5/2$), and unwarped $\overline{\text{D3}}$ ($n=3$). Both $R_{\max} = (\alpha/\beta)\sqrt{\sigma_c}|_{a_c=0} = 9/4$ and $u_1 = (\ln\sigma_c - L)|_{a_c=0} = 20/9$ are universal (independent of $n$), and all saddle-node normal-form exponents remain $(1/2, 1/2, 3/2, -1/2)$. We reproduce `2611.08491` Table 1/2/4 exactly (`y_c = 0.3189688111`, `sigma_c = 460.6194988`, `a_c = 1.3460268e-7`, `rho_min = 7.6529957`, `24/6400` flux survivors at $L_{\rm eff}=320$) and verify all five benchmarks ($n=2, 9/4, 5/2, 3$) to $|U_\sigma|,|U_{\sigma\sigma}| \le 3.2\times 10^{-30}$.

4. **Sharp Tadpole Obstruction for Warped Channel (iii) (Sec. 4):** Combining `2611.08491`'s conifold filter $g_s M^2 \ge 46$ with the critical-tension warping bound $\rho > \rho_{\min} = 7.6530$ gives the $g_s$-independent continuous bound $MK \ge Q_{\rm th}^{\rm cont} = 3 C_{\rm cf}\rho_{\min}/(2\pi) = 168.09$ (integer minimum $190\text{–}198$ across $g_s\in[0.1,0.8]$). Consequently, **no smooth $SO(8)$ O7 orientifold with $\chi(O7) < 337$** (including GS 4.3b with $\chi(O7)=48, Q_{D3}^{\max}=24$, yielding $0/6400$ survivors) can host a `2611.08491`-benchmark KS throat. Where a larger-tadpole orientifold ($L_{\rm eff}\ge 192$) hosts a $\mathbb{Z}_2$-image pair of orbifolded warped throats with $\rho\in[8,15]$, both $G\mu \sim 10^{-11}\text{–}10^{-17}$ and CMP tunneling stability ($B_{\min} = (2\pi^2/g_s)e^{2\rho} \ge 8.8\times 10^8 \gg 100$) are comfortably satisfied.

---

## 1. Exact Orientifold-Parity and Wess–Zumino Classification

### 1.1 Intrinsic Parities and Consistency Checks
Following Grimm & Louis (`hep-th/0403067`, Secs. 3–4), the two $\mathcal{N}=1$-preserving Type IIB orientifold projections with holomorphic involution $\sigma$ ($\sigma^2 = \mathbf{1}$, $\sigma^* J = +J$, $\sigma^*|_{M_4} = +1$) are:
- **O3/O7 projection:** $\mathcal{O}_{(1)} = (-1)^{F_L}\Omega_p\sigma^*$, with $\sigma^*\Omega = -\Omega$.
- **O5/O9 projection:** $\mathcal{O}_{(2)} = \Omega_p\sigma^*$, with $\sigma^*\Omega = +\Omega$.

Under worldsheet parity $\Omega_p$, $(\hat g, \hat\phi, \hat C_2, \hat C_6, \hat C_{10})$ are even ($+1$) and $(\hat B_2, \hat B_6, \hat C_0, \hat C_4, \hat C_8, F_{\rm wv})$ are odd ($-1$). Under $(-1)^{F_L}$, all NS–NS fields and $F_{\rm wv}$ are even ($+1$) while all RR potentials $\hat C_{2m}$ are odd ($-1$). Hence the required $\sigma^*$ eigenvalues of invariant fields are:

| Field | $\hat g,\hat\phi$ | $\hat B_2,\hat B_6$ | $\hat C_0$ | $\hat C_2$ | $\hat C_4$ | $\hat C_6$ | $\hat C_8$ | $\hat C_{10}$ | $F_{\rm wv}$ |
|---|---|---|---|---|---|---|---|---|---|
| $\mathcal{O}_{(1)}$ (O3/O7) | $+1$ | $-1$ | $+1$ | $-1$ | $+1$ | $-1$ | $+1$ | $-1$ | $-1$ |
| $\mathcal{O}_{(2)}$ (O5/O9) | $+1$ | $-1$ | $-1$ | $+1$ | $-1$ | $+1$ | $-1$ | $+1$ | $-1$ |

All parities satisfy three independent checks (asserted in `verify_pc014495.py`):
1. **Wess–Zumino chain:** $\mathcal{O}(\hat C_{p+1}) = \mathcal{O}(\hat C_{p-1})\,\mathcal{O}(\hat B_2 + 2\pi\alpha' F_{\rm wv})$, since $\mathcal{O}(\hat B_2) = \mathcal{O}(F_{\rm wv}) = -1$ flips the sign at every shift $p\to p+2$.
2. **10D Hodge duality:** $d\hat C_{8-p} = \star_{10} d\hat C_p$ and $d\hat B_6 = \star_{10} d\hat B_2$, giving $\mathcal{O}(\hat C_p) = \mathcal{O}(\hat C_{8-p})$ and $\mathcal{O}(\hat B_2) = \mathcal{O}(\hat B_6)$.
3. **BPS O-plane invariance:** $\mathcal{O}_{(1)}(\hat C_4)=\mathcal{O}_{(1)}(\hat C_8)=+1$ (O3/O7) and $\mathcal{O}_{(2)}(\hat C_6)=\mathcal{O}_{(2)}(\hat C_{10})=+1$ (O5/O9).

### 1.2 Tachyon-Vortex Charge Rule for D$(3+2k)$–$\overline{\text{D}(3+2k)}$ Annihilation
Consider a space-filling $\text{D}(3+2k)$–$\overline{\text{D}(3+2k)}$ pair wrapping an internal $2k$-cycle $\Sigma_{2k}$ ($k\in\{0,1,2\}$), together with its orientifold image. On $\Sigma_{2k}$:
- The orientifold maps $\text{D}(3+2k)(\Sigma_{2k}) \mapsto \eta_{4+2k}\,\text{D}(3+2k)(\sigma(\Sigma_{2k}))$, where $\eta_q \equiv \mathcal{O}(\hat C_q) \in \{\pm 1\}$ (sign $-1$ denotes an anti-brane). For the brane–antibrane pair, net $\hat C_{4+2k}$ charge vanishes identically: $[\Sigma_{2k}] - [\Sigma_{2k}] + \eta_{4+2k}([\sigma(\Sigma_{2k})] - [\sigma(\Sigma_{2k})]) = 0$.
- Tachyon condensation creates a vortex with relative worldvolume flux $\int_{\mathbb{R}^2_\perp} (F^+ - F^-) = 2\pi$ (in $2\pi\alpha' F$ units). By the Wess–Zumino coupling $\mu_{3+2k}(2\pi\alpha')\int_{\mathbb{R}^{1,1}\times\Sigma_{2k}} \hat C_{2+2k}\wedge (F^+-F^-) = \mu_{1+2k}\int_{\mathbb{R}^{1,1}\times\Sigma_{2k}} \hat C_{2+2k}$, the vortex is a $\text{D}(1+2k)$ string wrapping $\Sigma_{2k}$.
- Including the image pair, $\mathcal{O}(F_{\rm wv}) = -1$ combines with the brane/anti-brane swap factor $\eta_{4+2k}$ to yield image vortex sign $\eta_{4+2k}\,\mathcal{O}(F_{\rm wv}) = \eta_{2+2k}$. Thus the total cosmic-string homology class is
  $$[\Sigma_{\rm str}] = [\Sigma_{2k}] + \eta_{2+2k}\,[\sigma(\Sigma_{2k})] \in H_{2k}^{\eta_{2+2k}}(X),$$
  which **automatically** lies in the exact $\sigma^*$-eigenspace retained by the expansion of $\hat C_{2+2k}$ into 4D 2-forms $\int_{\Sigma_{2k}^{\eta}} \hat C_{2+2k}$!

This yields the complete classification (also saved in [`classification_table.csv`](classification_table.csv)):

| Proj. | Parent pair ($k$) | Vortex string | $\eta_{2+2k}$ | Net class | Dual 4D 2-form / axion | Status |
|---|---|---|---|---|---|---|
| O3/O7 | D3–$\overline{\text{D3}}$ ($0$) | D1 (S-dual F1, $(p,q)$) | $-1$ | $[\text{pt}]-[\sigma(\text{pt})]=0$ | $C_2(x), B_2(x)$ need $H^0_-(X)$ | **No-go** ($H^0_-(X)=0$) |
| O3/O7 | D5–$\overline{\text{D5}}$ on $\Sigma_2$ ($1$) | D3$\|_{\Sigma_2+\sigma(\Sigma_2)}$ | $+1$ | $[\Sigma_2]+[\sigma(\Sigma_2)]$ | $D_2^\alpha\in H^{1,1}_+ \leftrightarrow \rho_\alpha$ ($C_4$) | **Survives** if even class $\neq 0$ |
| O3/O7 | D7–$\overline{\text{D7}}$ on $D$ ($2$) | D5$\|_{D-\sigma(D)}$ | $-1$ | $[D]-[\sigma(D)]$ | $\tilde c_2^a\in H^{2,2}_- \leftrightarrow c^a$ ($C_2$) | **Survives** if odd class $\neq 0$ |
| O3/O7 | Frac. D3–$\overline{\text{D3}}$ (image throats) | Frac. D1/D3/D5 | $\pm 1$ (tw.) | $[\Sigma_2]+\sigma([\Sigma_2])$ / $[\Sigma_4]-\sigma([\Sigma_4])$ | Twisted $C_4|_{\Sigma_2^+}, C_6|_{\Sigma_4^-}$ | **Survives** if un-Higgsed, SM outside |
| O5/O9 | D3–$\overline{\text{D3}}$ ($0$, non-BPS) | D1 | $+1$ | $2[\text{pt}]$ | $C_2(x)\in H^0_+ \leftrightarrow C_6|_X$ | 2-form survives; D3 unstable; no GKP |
| O5/O9 | D5–$\overline{\text{D5}}$ on $\Sigma_2$ ($1$) | D3$\|_{\Sigma_2-\sigma(\Sigma_2)}$ | $-1$ | $[\Sigma_2]-[\sigma(\Sigma_2)]$ | $D_2^a\in H^{1,1}_- \leftrightarrow \rho_a$ ($C_4$) | 2-form survives; no GKP $F_3\wedge H_3$ |
| O5/O9 | D7–$\overline{\text{D7}}$ on $D$ ($2$) | D5$\|_{D+\sigma(D)}$ | $+1$ | $[D]+[\sigma(D)]$ | $\tilde c_2^\alpha\in H^{2,2}_+ \leftrightarrow c^\alpha$ ($C_2$) | 2-form survives; no GKP $F_3\wedge H_3$ |

**Proof of O3/O7 smooth bulk D3–$\overline{\text{D3}}$ no-go:** On any connected smooth CY$_3$, $H^0(X)=\mathbb{C}$ is generated by the constant function $1$, which obeys $\sigma^*(1)=+1$, so $H^0_-(X)=0$. Under $\mathcal{O}_{(1)}$, $\sigma^*\hat B_2 = -\hat B_2$ and $\sigma^*\hat C_2 = -\hat C_2$ (Grimm–Louis `hep-th/0403067`, eq. (3.7)/(3.10); GKP `hep-th/0105097`), projecting out both 4D 2-forms $B_2(x)$ and $C_2(x)$. (As noted by CMP `hep-th/0312067` L505–508, this obstruction also persists in F-theory due to $SL(2,\mathbb{Z})$ 7-brane holonomy.) The surviving odd axions $b^a, c^a$ from $H^{1,1}_-(X)$ are dual to $\tilde B_2^a = \int_{D^a} B_6$, $\tilde c_2^a = \int_{D^a} C_6$ ($D^a \in H_4^-(X)$), which couple to wrapped NS5/D5 strings, not to F1 or D1.

**Proof of O5/O9 GKP flux obstruction:** Under $\mathcal{O}_{(2)}$, $\sigma^* F_3 = +F_3$ and $\sigma^* H_3 = -H_3$ (and $\sigma^* C_0 = -C_0$, so $G_3 = F_3 - \tau H_3$ does not transform homogeneously). Because $\sigma$ is holomorphic, it preserves the 6D volume orientation, so
$$\int_X F_3 \wedge H_3 = \int_X \sigma^*(F_3 \wedge H_3) = (+1)(-1)\int_X F_3 \wedge H_3 \implies \int_X F_3 \wedge H_3 = 0.$$
Thus standard GKP flux-induced D3-tadpole stabilization and KS warping cannot operate in O5/O9 orientifolds. (This agrees with Grimm–Louis `hep-th/0403067`, eq. (4.3) and Sec. 4.2, where $H_3$ fluxes instead gauge the shift symmetries of $C_2$ dual fields.)

*Remark on O3/O7 D9–$\overline{\text{D9}}$:* $\mathcal{O}_{(1)}(\hat C_{10}) = -1$ and $\mathcal{O}_{(1)}(\hat C_8) = +1$, with no O9-planes available to cancel D9 tadpoles.

---

## 2. Explicit Compact Calabi–Yau Threefold Orientifold Topology

We audited all three $h^{1,1}=3$ divisor-exchange CY$_3$ orientifolds presented in Gao & Shukla (`1307.1139`, Secs. 4.1 & 4.3) directly from their GLSM charge matrices $Q$, Stanley–Reisner (SR) ideals, and permutations $P_\sigma$. In each case `verify_pc014495.py` confirms the CY condition ($\sum_j Q_{ij} = d_i$), uniqueness and integrality of $M\in GL(3,\mathbb{Z})$ with $M Q = Q P_\sigma$, $M^2 = I$, $M\mathbf{d}=\mathbf{d}$, the required polynomial parity $\sigma(P) = -\det(P_\sigma)\det(M)\,P$ for $\sigma^*\Omega = -\Omega$, $c_1(T_X) = 0$, $\chi(X) = \int c_3(T_X)$, and all divisor Euler characteristics:

| Model (`1307.1139`) | $(h^{2,1}, h^{1,1})$, $\chi$ | Involution $\sigma$ | $\det P_\sigma, \det M$, req. $\sigma(P)$ | Exchanged divisors ($\chi$) | Key note |
|---|---|---|---|---|---|
| **GS 4.3b** (primary) | $(115,3)$, $-224$ | $x_3\leftrightarrow x_6, x_4\leftrightarrow x_7$ | $+1,-1$, $+P$ | $D_3,D_6$: K3 ($24$) | Double cover of $(\mathbb{P}^1)^3$; smooth O7, $N_{O3}=0$ |
| GS 4.3a | $(72,3)$, $-138$ | $x_1\leftrightarrow x_2, x_3\leftrightarrow x_5, x_4\leftrightarrow x_6$ | $-1,-1$, $-P$ | $D_1,D_2$: SD2 ($36$); $D_7$: $dP_6$ ($9$) | Swiss-cheese $\mathcal{V}=\frac{1}{9}(\tau_+^{3/2}-\sqrt{6}\tau_7^{3/2})$; $n=2$ for D7–$\overline{\text{D7}}$ |
| GS 4.1 | $(45,3)$, $-84$ | $x_1\leftrightarrow x_2, x_3\leftrightarrow x_4$ | $+1,-1$, $+P$ | $D_3,D_4$: $dP_8$ ($11$); $D_5$ ($23$) | Disjoint rigid $dP_8$ pair ($x_3 x_4\in\text{SR}$) |

*Minor printed-basis typos caught in `1307.1139`:* In GS 4.3a, $I_3 = 3 D_1^2 D_2 + 3 D_1 D_2^2 + 3 D_7^3$ gives $6 D_+^3 - 6 D_+ D_-^2 + 3 D_7^3$ under $D_1=D_++D_-, D_2=D_+-D_-$ (or $\frac{3}{4} D_+^3 - \frac{3}{4} D_+ D_-^2 + 3 D_7^3$ under $D_\pm = D_1\pm D_2$), rather than the printed $18 D_+^3$. In GS 4.1, $I_3 = D_3^3+D_4^3-D_3^2 D_5-D_4^2 D_5+D_3 D_5^2+D_4 D_5^2+D_5^3$ gives $D_5^3 + 2D_5^2 D_+ - 2D_5 D_+^2 + 2D_+^3 - 2D_5 D_-^2 + 6 D_+ D_-^2$ under $D_3=D_++D_-, D_4=D_+-D_-$ (rather than $+2 D_+ D_-^2$).

### 2.1 Primary Explicit Model: GS 4.3b (Double Cover of $\mathbb{P}^1_2\times\mathbb{P}^1_3\times\mathbb{P}^1_6$)
With GLSM weights $Q = \begin{pmatrix}2&0&0&0&0&1&1\\2&1&0&0&1&0&0\\2&0&1&1&0&0&0\end{pmatrix}$, degrees $(4,4,4)$, and $\mathrm{SR} = \{x_3 x_4,\, x_6 x_7,\, x_1 x_2 x_5\}$, completing the square puts the CY$_3$ hypersurface into double-cover form
$$P(x) = x_1^2 - f_{4,4,4}(x_2,x_5;\,x_3,x_4;\,x_6,x_7) = 0,$$
where $f_{4,4,4}$ is symmetric under $\sigma: (x_3,x_4)\leftrightarrow(x_6,x_7)$ (so $\sigma(P) = +P$ and $\sigma^*\Omega = -\Omega$). In the basis $\{H_2=D_2, H_3=D_3, H_6=D_6\}$, $H_i^2 = 0$ on $X$ (at $x_2=x_5=0$, $f_{4,4,4}=0\implies x_1=0$, hitting $\mathrm{SR}$) and $H_2 H_3 H_6 = 2$, so $\mathcal{V}_S^{\rm cov} = 2 t_2 t_3 t_6$.

**Explicit smooth symmetric realization:** Taking
$$\begin{aligned}
f_{4,4,4} &= x^4\bigl(u^4 s^4 + 2 v^4 t^4 + 3(u^4 t^4 + v^4 s^4)\bigr) + y^4\bigl(5 u^4 s^4 + 7 v^4 t^4 + 11(u^4 t^4 + v^4 s^4)\bigr) \\
&\quad + x^2 y^2\bigl(13(u^4 t^4 + v^4 s^4) + 17 u^2 v^2 s^2 t^2\bigr)
\end{aligned}$$
with $(x,y)=(x_2,x_5)$, $(u,v)=(x_3,x_4)$, $(s,t)=(x_6,x_7)$, `verify_pc014495.py` proves:
- Symmetry and bidegree $(4,4,4)$ hold identically.
- The O7 diagonal restriction $f_{\rm diag}(x,y;u,v) = f_{4,4,4}(x,y;u,v;u,v)$ has Gröbner basis $[1]$ for $(f_{\rm diag},\nabla f_{\rm diag})$ over $\mathbb{Q}$ in all 4 affine charts of $\mathbb{P}^1_2\times\mathbb{P}^1_\Delta$; hence $O7$ is smooth over $\mathbb{C}$.
- All 8 affine charts of $(\mathbb{P}^1)^3$ have Gröbner basis $[1]$ for $(f_{4,4,4},\nabla f_{4,4,4})$ over $\mathbb{F}_{101}$. Because the singular subscheme $S \subset (\mathbb{P}^1_{\mathbb{Z}})^3$ is proper over $\operatorname{Spec}\mathbb{Z}$, $S(\overline{\mathbb{F}}_{101}) = \emptyset \implies S(\mathbb{C}) = \emptyset$; hence $X$ is everywhere smooth (the $\mathbb{P}(2,1,1)$ orbifold locus $x_2=x_5=0$ misses $X$ since $f_{4,4,4}(0,0;\cdot)=0$ hits $\{x_1 x_2 x_5\}\in\mathrm{SR}$).

**Fixed-point locus, Hodge splitting, and tadpoles:**
- **O7-plane & inherited stabilizer check:** $\sigma$ swaps $\mathbb{P}^1_3\leftrightarrow\mathbb{P}^1_6$, fixing only the smooth diagonal $\Delta = \{x_3 x_7 - x_4 x_6 = 0\}\cap X$ in class $[O7] = H_3 + H_6 = D_+$, with $N_{O3} = 0$. Moreover, `verify_pc014495.py` confirms that all 7 nontrivial $(\lambda_1,\lambda_2,\lambda_3)\in\{\pm 1\}^3$ ambient toric stabilizers either force a generator of $\{x_3 x_4,\, x_6 x_7\}\subset\mathrm{SR}$ to vanish or (for $(1,-1,1)$) force $x_2=x_5=0$, which misses $X$ via $\{x_1 x_2 x_5\}\in\mathrm{SR}$ — confirming both zero inherited orbifold singularities and $N_{O3}=0$.
- **O7 topology (2 independent checks):** Adjunction yields $\chi(O7) = \int_X (c_2(X) + D_+^2) D_+ = 48$, $\chi(\mathcal{O}_{O7}) = 4$, $D_+^3 = 0$. Independently, $O7$ is a double cover of $\mathbb{P}^1_2\times\mathbb{P}^1_\Delta$ branched over a smooth $(4,8)$ curve of genus $g = (4-1)(8-1) = 21$, giving $\chi(O7) = 2(4) - (2-42) = 48$.
- **Lefschetz check & polynomial count:** With $h^{1,1}_+ = 2$, $h^{1,1}_- = 1$, $L(\sigma) = \chi(O7) + N_{O3} = 48 = 4 + 2(h^{1,1}_+-h^{1,1}_-) - 2(h^{2,1}_+-h^{2,1}_-)$ yields $h^{2,1}_+ - h^{2,1}_- = -21$, hence $(h^{2,1}_+, h^{2,1}_-) = (47, 68)$. Directly counting $\sigma$-symmetric $(4,4,4)$ polynomials modulo $\mathrm{PGL}(2)_\Delta\times\mathrm{PGL}(2)_{2,5}\times\mathbb{C}^*$ gives $\dim\mathrm{Sym}^2(S^4\mathbb{C}^2)\cdot\dim(S^4\mathbb{C}^2) - 3 - 3 - 1 = 15\cdot 5 - 7 = 68$ (and $5^3 - 9 - 1 = 115 = h^{2,1}$ unrestricted).
- **Exact RR tadpoles** (Blumenhagen, Braun, Grimm & Weigand, `0811.2936`, eqs. (1084)–(1106)): Canceling $[D_{\rm D7}] = 8[O7] = 8(D_3+D_6)$ with an $SO(8)$ stack ($4$ D7 + $4$ image D7 on $O7$, $\mathcal{F}=0$) gives covering-space D3 tadpole budget
  $$N_{D3}^{\rm tot} + N_{\rm flux} = Q_{O7} + Q_{D7}^{SO(8)} = \frac{\chi(O7)}{6} + \frac{8\chi(O7)}{24} = \frac{\chi(O7)}{2} = 8 + 16 = 24.$$
  Adding a mobile inflationary pair $\text{D7}(D_3)$ at $p_1\in\mathbb{P}^1_3$ and $\overline{\text{D7}}(D_3)$ at $p_2\in\mathbb{P}^1_3$ (plus images $\text{D7}(D_6),\overline{\text{D7}}(D_6)$ on $\mathbb{P}^1_6$) contributes $(1-1)(D_3+D_6)=0$ to the D7 tadpole, $0$ to the D5 tadpole, and $(1-1)\chi(D_3)/24 + (1-1)\chi(D_6)/24 = 0$ to the D3 tadpole.
- **Exact BBHL parameters** (`2410.00097`, eqs. (31), (35)): Because $D_{O7}^3 = 0$, the O7-plane shift vanishes identically:
  $$\xi = -\frac{\zeta(3)}{2(2\pi)^3}(-224) = \frac{14\zeta(3)}{\pi^3} \approx 0.542755, \qquad c = \frac{\zeta(3)}{\pi^3} \approx 0.038768, \qquad \frac{\beta}{\sqrt{g_s}} = \frac{\xi}{4c} = \frac{7}{2}.$$

### 2.2 Green–Schwarz Matrix, Surviving Axion Charge, and Stability Against Breakage
Working in the orientifold basis $\omega_2 = H_2$, $\omega_+ = H_3+H_6$, $\omega_- = \frac{1}{2}(H_3-H_6)$ (normalized so $\int_{C_A}\omega_- = 1$ on $C_A = D_2\cap D_6$), the triple intersection numbers are $\mathcal{K}_{2++}=4$, $\mathcal{K}_{2--}=-1$, and all others $0$ ($\mathcal{K}_{+--}=\mathcal{K}_{2+-}=0$).
- **Cosmic string charge:** Upon tachyon condensation of $\text{D7}(D_3)+\overline{\text{D7}}(D_3)$ and its image pair, the vortex is $\text{D5}(D_3)+\overline{\text{D5}}(D_6)$ in net class $D_3-D_6 \in H_4^-(X)$. With $\tilde\omega^- = \frac{1}{2}(H_2 H_3 - H_2 H_6)$ ($\int_X\omega_-\wedge\tilde\omega^-=1$), $\int_{D_3-D_6}\tilde\omega^- = -2$ (covering space; unit brane in the quotient), coupling electrically to $\tilde c_2^-(x)$ dual to the odd $C_2$ axion $c^-$.
- **Exact Green–Schwarz check** (Jockers & Louis, `hep-th/0409098`, CS eq. (3.36), $\mathcal{B}^b = b^b - \ell f^b$ in eq. (3.17), and covariant derivatives in eq. (4.14)):
  $$\nabla c^a = \partial_\mu c^a\,\mathrm{d}x^\mu - 4\kappa_4^2\mu_7\ell\,\delta^a_P A, \qquad \nabla\rho_\alpha = \partial_\mu\rho_\alpha\,\mathrm{d}x^\mu - 4\kappa_4^2\mu_7\ell\,\mathcal{K}_{\alpha b P}\mathcal{B}^b A,$$
  where $P$ indexes the **odd 4-cycle class** $[S^P] = [S^{(1)}] - [S^{(2)}] \in H_4^-(X)$ (with $P_- = +1$ on $S^{(1)}$ and $-1$ on $S^{(2)}$, eq. (3.12)), and here $\mathcal{K}_{2--}=-1$, $\mathcal{K}_{+--}=0$.
  - **Background / spectator stacks:** The $SO(8)$ background stack on $O7$ has no $U(1)$ and $P=0$; likewise any **$\sigma$-invariant** spectator/SM D7 stack ($[S^{(1)}]-[S^{(2)}]=0$, $P=0$, e.g. wrapping $D_2$ or $D_3+D_6$) leaves $c^-$, $\rho_2$, and $\rho_+$ completely uncharged even for $\mathcal{B}^-\neq 0$. By contrast, a **non-invariant** spectator D7 stack ($P = [D_3]-[D_6]\neq 0$, e.g. wrapping $D_3$ with image on $D_6$) **would** Stueckelberg-Higgs $c^-$ even at $f^-=0$ (and also gauge $\rho_2$ linearly in $\mathcal{B}^-$, while leaving $\rho_+$ uncharged since $\mathcal{K}_{+--}=0$).
  - **Inflationary D7–$\overline{\text{D7}}$ pair before vs. after annihilation:** On the mobile $\text{D7}(D_3)$ (gauge field $A_1$, image $A_1'=-A_1$ on $\text{D7}(D_6)$) and $\overline{\text{D7}}(D_3)$ (gauge field $A_2$, opposite WZ sign, image $A_2'=-A_2$ on $\overline{\text{D7}}(D_6)$), both have $P=[D_3]-[D_6]\neq 0$. Thus the symmetric combination $A_+=(A_1+A_2)/2$ decouples from $\tilde c_2^-$, while the relative combination $A_-=(A_1-A_2)/2$ (under which the open-string tachyon $T$ has charge $+2$, matching vortex flux $\int_{\mathbb{R}^2_\perp}(F_1-F_2)=2\pi$) couples as $\nabla c^- = dc^- - 8\kappa_4^2\mu_7\ell\,A_-$ and $\nabla\rho_2 = d\rho_2 - 8\kappa_4^2\mu_7\ell\,\mathcal{K}_{2--}\mathcal{B}^- A_-$ (with $\nabla\rho_+=d\rho_+$). Therefore **during inflation** ($T=0$), $A_-$ Stueckelberg-eats $c^-$. Upon **complete annihilation** in the Sen tachyon vacuum ($V(T)\to 0$), the open-string DBI kinetic term vanishes and $U(1)_1\times U(1)_2$ drops out of the low-energy closed-string EFT, while the topological CS term localizes to $\mu_5\int_{\mathbb{R}^{1,1}}\tilde c_2^-$ on the vortex core — leaving the closed-string odd axion $c^-$ **massless and un-Higgsed** (provided all surviving spectator D7 stacks are $\sigma$-invariant, $P=0$), winding around the $\text{D5}|_{D_3-D_6}$ cosmic string.
- **Axion mass and string breakage:** Perturbative $\alpha'$ and $g_s$ corrections respect the continuous shift symmetry of $c^-$ to all orders, and tree-level GKP fluxes and ED3 instantons on $D_2, D_+$ do not depend on $c^-$. The leading mass arises from ED1 instantons wrapping $C_A = D_2\cap D_6$ (volume $2 t_p$ in $\ell_s^2$ units), with action $S_{\rm ED1} = 4\pi t_p/g_s$, giving $\log_{10}(m_{c^-}/H_{\rm inf}) \sim -\log_{10}(H_{\rm inf}/M_{\rm P}) - S_{\rm ED1}/(2\ln 10) \ll -10^4$ in the large-$t_p$ benchmarks below. Because $[D_3]-[D_6]\in H_4^-(X)$ is a conserved $\mathbb{Z}$-valued RR charge coupled to an un-Higgsed 4D 2-form and no light state carries odd $H_4^-(X)$ charge, the $\text{D5}(D_3)+\overline{\text{D5}}(D_6)$ string cannot break by Gauss's law (it is only bounded by exponentially suppressed ED1 domain walls; note intersections along $T^2 = D_3\cap O7$ have $\mathrm{ND}=4$, producing worldsheet modes rather than tachyonic breakage, while the $\overline{\text{D7}}(D_3)$–$\text{D7}(D_6)$ $\mathrm{ND}=4$ intersection along $D_3\cap D_6$ has a non-BPS 1-loop force requiring further analysis — listed as open below).

### 2.3 Canonical Scales and Honest Cosmological Audit of Unwarped GS 4.3b D7–$\overline{\text{D7}}$
Using $M_{\rm P}^2 = (4\pi/g_s^2)\mathcal{V}_S^{\rm quot} M_s^2 = (4\pi/g_s^2) t_2 t_p^2 M_s^2$ ($\ell_s = 2\pi\sqrt{\alpha'} = M_s^{-1}$), $T_p = 2\pi/(g_s\ell_s^{p+1})$, and $\int_{X_{\rm cov}}\omega_-\wedge\star\omega_- = t_2$, we obtain in the orientifold quotient:
$$\frac{f_{c^-}}{M_{\rm P}} = \frac{g_s}{4\pi t_p}, \qquad \frac{\mu_q}{M_{\rm P}^2} = \frac{g_s}{t_p}, \qquad G\mu_q = \frac{g_s}{8\pi t_p}, \qquad \frac{\mu_q}{f_{c^-} M_{\rm P}} = 4\pi, \qquad \frac{V_0}{M_{\rm P}^4} = \frac{g_s^3}{2\pi t_2 t_p^3}.$$
(The ratio $4\pi = 2\sqrt{2}\cdot(\sqrt{2}\pi)$ reproduces `2312.08425` eq. (62) with the exact double-cover non-factorizability factor $\sqrt{V_\Omega V_\perp / V_X^{\rm cov}} = \sqrt{2}$ and cover charge $q_- = 2$.)

| $g_s$ | $t_2$ | $t_p$ | $\mathcal{V}_S^{\rm quot}$ | $V_0/M_{\rm P}^4$ | $H_{\rm inf}/M_{\rm P}$ | $G\mu_q$ | $f_{c^-}$ (GeV) | $S_{\rm ED1}$ | $\log_{10}(m_{c^-}/H_{\rm inf})$ |
|---|---|---|---|---|---|---|---|---|---|
| $0.10$ | $2$ | $10^3$ | $2\times 10^6$ | $7.96\times 10^{-14}$ | $1.63\times 10^{-7}$ | $3.98\times 10^{-6}$ | $1.94\times 10^{13}$ | $1.26\times 10^5$ | $-2.73\times 10^4$ |
| $0.10$ | $2$ | $10^4$ | $2\times 10^8$ | $7.96\times 10^{-17}$ | $5.15\times 10^{-9}$ | $3.98\times 10^{-7}$ | $1.94\times 10^{12}$ | $1.26\times 10^6$ | $-2.73\times 10^5$ |
| $0.05$ | $2$ | $3\times 10^3$ | $1.8\times 10^7$ | $3.68\times 10^{-16}$ | $1.11\times 10^{-8}$ | $6.63\times 10^{-7}$ | $3.23\times 10^{12}$ | $7.54\times 10^5$ | $-1.64\times 10^5$ |
| $0.05$ | $2$ | $10^4$ | $2\times 10^8$ | $9.95\times 10^{-18}$ | $1.82\times 10^{-9}$ | $1.99\times 10^{-7}$ | $9.69\times 10^{11}$ | $2.51\times 10^6$ | $-5.46\times 10^5$ |

**Exact slow-roll & tension obstructions for unwarped GS 4.3b D7–$\overline{\text{D7}}$:**
- **Codimension-2 log potential:** From the 10D D7 harmonic function $-\nabla^2(\delta H) = 2\kappa_{10,S}^2 T_7\delta^{(2)} = g_s\delta^{(2)}$, a probe $\overline{\text{D7}}$ experiences $V(r) = 2 T_7 V_4 H^{-1} \simeq V_0\bigl(1 + \alpha_c\ln(r/R)\bigr)$ with $\alpha_c = g_s/(2\pi)$. On a round $\mathbb{P}^1_3$ of area $t_p\ell_s^2 = 4\pi R_3^2$, the antipodal canonical excursion is $\varphi_{\max}/M_{\rm P} = \sqrt{T_7\operatorname{Vol}(D_3)}\,\pi R_3 / M_{\rm P} = \sqrt{\pi g_s}/2$, so $g_s$, $t_2$, and $t_p$ all cancel from the maximum number of e-folds:
  $$N_{e,\max} = \frac{\varphi_{\max}^2}{2\alpha_c} = \frac{\pi^2}{4} \approx 2.4674 \ll 56, \qquad n_s \simeq 1 - \frac{1}{N_e} \approx 0.982 \text{ (at } N_e=56\text{)}.$$
  For symmetric motion of both $\text{D7}$ and $\overline{\text{D7}}$ (reduced mass $m/2$), this halves further to $N_{e,\max} = \pi^2/8 \approx 1.2337$. (Both estimates use the flat-space log approximation on a round $\mathbb{P}^1_3$ and ignore antipodal image-charge flattening near the maximum separation.) Thus unwarped D7–$\overline{\text{D7}}$ on a round $\mathbb{P}^1$ fails both $N_e \ge 56$ and Planck $n_s$ without warping or an additional flattening mechanism.
- **String tension / GW tension:** At $V_0\sim 10^{-17}\,M_{\rm P}^4$, $G\mu_q \sim (2\text{–}4)\times 10^{-7}$ exceeds stable-string PTA/CMB bounds (requiring either warping or early collapse by a heavier axion, cf. `2312.08425` Sec. VII.3, where unwarped networks must be collapsed well before matter–radiation equality).
- **Modulus $t_2$:** Because $V_0 \propto t_2^{-1} t_p^{-3}$, fixing $\sigma = \mathcal{V}_S^{2/3} = t_2^{2/3} t_p^{4/3}$ gives $V_0 \propto t_2^{1/2}\sigma^{-9/4}$ ($n=9/4$), leaving a runaway in $t_2$ unless stabilized by a fiber-specific loop/$\alpha'$ term. (By contrast, isotropic GS 4.3a has $\tau_1/\mathcal{V}^2 \propto \sigma^{-2}$, i.e. $n=2$.)

---

## 3. Generalized Kähler Stability Wall for Arbitrary Anti-Brane Weight $n\in(0,4)$

Extending Singh (`2611.08491`, App. B, eqs. (204)–(207)), consider the leading perturbative nilpotent potential
$$V = 3|W_0|^2 U(\sigma, a), \qquad U(\sigma, a) = a\sigma^{-n} + \alpha\sigma^{-4} - \beta\sigma^{-9/2}(\ln\sigma - L), \qquad n\in(0,4).$$
Solving $U_\sigma = U_{\sigma\sigma} = 0$ (equivalently $\sigma P'' + (n+1)P' = 0$ and $a_c = \frac{\sigma^{n+1}}{n}P'$) yields the closed critical locus:
$$\ln\sigma_c - L = \frac{4\bigl[(9-n)\beta + 4(4-n)\alpha\sqrt{\sigma_c}\bigr]}{9\beta(9-2n)}, \qquad a_c(\sigma_c) = \frac{\sigma_c^{n-9/2}\bigl(9\beta - 4\alpha\sqrt{\sigma_c}\bigr)}{n(9-2n)}.$$
Both the zero-tension endpoint $R_{\max} \equiv (\alpha/\beta)\sqrt{\sigma_c}\big|_{a_c=0} = 9/4$ and $u_1 \equiv (\ln\sigma_c - L)\big|_{a_c=0} = 20/9$ are **independent of $n$**. Setting $(\alpha/\beta)\sqrt{\sigma_c} = \frac{9}{4} y$ with $y\in(0,1)$ gives the exact elementary uniformization:
$$\theta_n(y) \equiv \frac{4\alpha}{9\beta}e^{(L+20/9)/2} = y\exp\!\left[\frac{2(4-n)}{9-2n}(1-y)\right], \qquad \sigma_c(y) = \exp\!\left[L + \frac{20}{9} - \frac{4(4-n)}{9-2n}(1-y)\right],$$
$$a_c(y) = \frac{9\beta(1-y)}{n(9-2n)}\,\sigma_c(y)^{n-9/2}, \qquad U_{\sigma\sigma\sigma,c} = -\frac{9}{4}\beta\,\Xi_n(y)\,\sigma_c^{-15/2}, \qquad \Xi_n(y) \equiv (9-2n) - 2(4-n)y > 1.$$
For $a = a_c - \mu$ ($\mu > 0$ metastable), with canonical volume coordinate $\chi = \sqrt{3/2}\ln\sigma$ ($G^{\sigma\sigma} = \frac{2}{3}\sigma^2$), the saddle-node normal-form observables are:
$$\Delta\chi = \frac{4\sqrt{3n}}{3\sqrt{\beta\Xi_n}}\,\sigma_c^{\frac{9}{4}-\frac{n}{2}}\,\mu^{1/2}, \qquad m_\chi^2 = 3\sqrt{2n\beta\Xi_n}\,|W_0|^2\,\sigma_c^{-\frac{9}{4}-\frac{n}{2}}\,\mu^{1/2},$$
$$\Delta V_B = \frac{8n\sqrt{2n}}{3\sqrt{\beta\Xi_n}}\,|W_0|^2\,\sigma_c^{\frac{9}{4}-\frac{3n}{2}}\,\mu^{3/2}, \qquad \Delta V_{\rm eff}'' = -\frac{n\sqrt{2n}}{\sqrt{\beta\Xi_n}}\,|W_0|^2 a_{\phi,c}^2\,\sigma_c^{\frac{9}{4}-\frac{3n}{2}}\,\mu^{-1/2}.$$
At $n=2$, `verify_pc014495.py` confirms exact symbolic identity (difference $= 0$) with `2611.08491` eqs. (182)–(195). Numerical benchmarks (all at $\theta=0.55$, $L=5.0$, $|W_0|=10^{-4}$; full table in [`stability_wall_benchmarks.csv`](stability_wall_benchmarks.csv)):

| Benchmark | $n$ | $g_s$ | $\beta$ | $y_c$ | $\Xi_c$ | $\sigma_c$ | $a_c$ | $\max(|U_\sigma|,|U_{\sigma\sigma}|)$ | Log-log slopes ($\mu/a_c = 10^{-5}\text{–}10^{-6}$) |
|---|---|---|---|---|---|---|---|---|---|
| `2611.08491` Table 1 ($\overline{\text{D3}}_w$) | $2$ | $0.2000$ | $1.0000$ | $0.31896881$ | $3.7241$ | $460.6195$ | $1.3460\times 10^{-7}$ | $3.2\times 10^{-30}$ | $(0.5000, 0.5019, 1.5000, -0.4999)$ |
| GS 4.3a $\overline{\text{D7}}$ ($\chi_{\rm CY}$-only $\beta$) | $2$ | $0.0881$ | $0.6398$ | $0.31896881$ | $3.7241$ | $460.6195$ | $8.6125\times 10^{-8}$ | $2.4\times 10^{-30}$ | $(0.5000, 0.5019, 1.5000, -0.4999)$ |
| GS 4.3b $\overline{\text{D7}}$ (fixed $t_2$) | $9/4$ | $0.0881$ | $1.0386$ | $0.32547590$ | $3.3608$ | $479.6048$ | $5.7850\times 10^{-7}$ | $1.6\times 10^{-30}$ | $(0.5000, 0.5021, 1.5000, -0.4996)$ |
| Unwarped bulk $\overline{\text{D5}}$ | $5/2$ | $0.0881$ | $1.0386$ | $0.33367814$ | $2.9990$ | $504.0822$ | $2.4511\times 10^{-6}$ | $2.4\times 10^{-30}$ | $(0.5000, 0.5024, 1.5000, -0.4993)$ |
| Unwarped $\overline{\text{D3}}$ | $3$ | $0.0881$ | $1.0386$ | $0.35865218$ | $2.2827$ | $582.3617$ | $4.7397\times 10^{-5}$ | $3.9\times 10^{-31}$ | $(0.5000, 0.5033, 1.5000, -0.4984)$ |

The first benchmark matches `2611.08491` eqs. (170)–(172) to all quoted digits ($y_c = 0.3189688111$, $\sigma_c = 460.6194988$, $\alpha_c = 0.03343948486$, $a_c = 1.3460268\times 10^{-7}$). Note that in the $n=9/4, 5/2, 3$ rows, $\beta = \frac{7}{2}\sqrt{g_s}$ and $g_s = \sqrt{c/5} = 0.088055$ are fixed topologically by GS 4.3b (zero free $\xi$ tuning).

---

## 4. Warped Channel (iii): Tadpole Obstruction and Viable Regime

In Channel (iii), a pair of $\mathbb{Z}_2$-image orbifolded warped throats (extending CMP `hep-th/0312067`, L682–713, with SM branes outside the inflationary throat and no residual un-annihilated fractional branes to Green–Schwarz Higgs the twisted 2-forms $C_4|_{\Sigma_2^+}, C_6|_{\Sigma_4^-}$) directly uses the $n=2$ potential of `2410.00097` and `2611.08491`.

- **Exact tadpole obstruction for small-$\chi(O7)$ orientifolds:** For the `2611.08491` Table 1 benchmark ($a_0 = e^{-4\rho}/(12\pi|W_0|^2) < a_c$), $\rho_{\min} = 7.6530$ (matching `2611.08491` eq. (174)). Combining $\rho = 2\pi K/(3g_s M) > \rho_{\min}$ with $g_s M^2 \ge C_{\rm cf} = 46$ gives the $g_s$-independent continuous minimum
  $$MK \ge Q_{\rm th}^{\rm cont} = \frac{3 C_{\rm cf}\rho_{\min}}{2\pi} = 168.09 \quad (\text{matching `2611.08491` eq. (176)}).$$
  At $L_{\rm eff}=320, g_s=0.2$, our scan reproduces exactly $24/6400$ passing pairs (first: $(M,K)=(16,12), MK=192$). For $g_s\in\{0.1, 0.2, 0.3, 0.5, 0.8\}$, the discrete minimum $MK_{\min}$ is $\{198, 192, 195, 190, 192\}$. Therefore **GS 4.3b with an $SO(8)$ stack ($Q_{D3}^{\max}=24$, $\chi(O7)=48$) admits $0/6400$ surviving throats** — any smooth $SO(8)$ O7 orientifold hosting this benchmark KS throat requires $\chi(O7) \ge 2 Q_{\rm th}^{\rm cont} = 336.17$ (i.e. $\chi(O7)\ge 338$, or $\ge 384$ for $MK=192$).
- **Tension and CMP stability where $L_{\rm eff}\ge 192$ exists:** Using `2410.00097` eq. (74) ($M_{s,w} = g_s^{1/4}/(\sqrt{4\pi}\sigma^{1/2})\,e^{-\rho} M_{\rm P}$), $G\mu_w = e^{-2\rho}/(16\pi\sqrt{g_s}\sigma)$, $V_{\rm inf} = e^{-4\rho}/(4\pi\sigma^2)$ (`2611.08491` eq. (32)), and CMP's Schwinger tunneling action $B_{\min} = (2\pi^2/g_s)e^{2\rho}$ (`hep-th/0312067` eq. (`schwing`), conservatively setting $R_{\rm bulk}=\ell_s$) at $g_s=0.2, \sigma_{\min}=460.62$:

| $\rho$ | $G\mu_w$ | $V_{\rm inf}/M_{\rm P}^4$ | $B_{\min}^{\rm CMP}$ |
|---|---|---|---|
| $8.0$ | $1.09\times 10^{-11}$ | $4.75\times 10^{-21}$ | $8.77\times 10^8$ |
| $10.0$ | $1.99\times 10^{-13}$ | $1.59\times 10^{-24}$ | $4.79\times 10^{10}$ |
| $12.0$ | $3.65\times 10^{-15}$ | $5.35\times 10^{-28}$ | $2.61\times 10^{12}$ |
| $15.0$ | $9.04\times 10^{-18}$ | $3.28\times 10^{-33}$ | $1.05\times 10^{15}$ |

---

## 5. Literature Check (through 2026-12-25)

Checked arXiv HTML/TeX sources and InspireHEP/Semantic Scholar citations of `2312.08425` (22 S2 hits), `2410.00097` (22 S2 hits), and `2611.08491` (0 Inspire hits), plus InspireHEP queries for `D5`/`D7`/`fractional D3` + `cosmic string`/`axion string`/`superstring` (2024–2026) and `brane-antibrane`/`D-brane inflation` + `odd axion`/`C2`/`C4`. No published paper resolves PC-014495 (`2504.20994`, `2510.06359`, `2607.26124` study cosmological overshoot/GWs with time-varying tension; `2606.08767` studies the post-inflation Hagedorn phase; `2503.18707` uses a boundary complex scalar; `2606.15957`/`2606.16445` study 5D monopole-core strings).

## 6. What Remains Open

1. **Global period-vector flux stabilization:** Solving $D_A W_{\rm flux} = 0$ on an explicit CY$_3$ orientifold (e.g. with $\chi(O7) \ge 384$ or Whitney-brane tadpole enhancement) to produce explicit $(W_0, g_s, M, K)$ while canceling all RR tadpoles.
2. **10D derivation of $(\alpha,\beta,L)$ and full Kähler Hessian:** Deriving the perturbative coefficients (including $D_{O7}^3$ and loop/$\alpha'$ terms) from the compact geometry and testing the nested Schur complement $\mathcal{H}_{\chi\chi}^{\rm red}>0$ (`2611.08491` eq. (161)), as well as stabilizing the fiber modulus $t_2$ in GS 4.3b.
3. **Inter-throat / ND$=4$ dynamics:** Evaluating the 1-loop potential and recombination dynamics between $\overline{\text{D7}}(D_3)$ and $\text{D7}(D_6)$ in GS 4.3b, and constructing an explicit compact CY$_3$ orientifold containing a pair of $\mathbb{Z}_2$-image deformed orbifolded throats (beyond non-deformable $\mathbb{C}^3/\mathbb{Z}_3$) with a verified KS-like cascade, complete absence of residual fractional branes, and $L_{\rm eff}\ge 192$.
4. **Inflationary flattening for unwarped D7–$\overline{\text{D7}}$:** Overcoming $N_{e,\max} = \pi^2/4$ and $n_s\simeq 0.982$ on round $\mathbb{P}^1_3$, and reducing $G\mu_q \sim 2\times 10^{-7}$ below PTA/CMB bounds (or collapsing the network early as in `2312.08425` Sec. VII.3).

## References (all opened and read directly)

1. J. N. Benabou, Q. Bonnefoy, M. Buschmann, S. Kumar, and B. R. Safdi, *The Cosmological Dynamics of String Theory Axion Strings*, Phys. Rev. D **110**, 035021 (2024), `arXiv:2312.08425` (HTML: Secs. III, IV.2, VI.1–VI.2, VII.3, VIII, ref. [43]).
2. E. J. Copeland, R. C. Myers, and J. Polchinski, *Cosmic F and D strings*, JHEP **06**, 013 (2004), `arXiv:hep-th/0312067` (TeX: Secs. 4.1.1, 4.3, 5).
3. M. Cicoli, C. Hughes, A. R. Kamal, F. Marino, F. Quevedo, M. Ramos-Hamud, and G. Villa, *Back to the origins of brane-antibrane inflation*, Eur. Phys. J. C **85**, 315 (2025), `arXiv:2410.00097` v2 (HTML: Secs. 3, 4.2, 5, 6, App. A).
4. S. K. Singh, *The Kähler Stability Wall in Perturbative Brane–Antibrane Inflation*, `arXiv:2611.08491` v1 (2026) (HTML: Secs. II, X, XI, XII, App. B).
5. S. B. Giddings, S. Kachru, and J. Polchinski, *Hierarchies from Fluxes in String Compactifications*, `arXiv:hep-th/0105097` (TeX: Sec. 4).
6. T. W. Grimm and J. Louis, *The effective action of $N=1$ Calabi–Yau orientifolds*, `arXiv:hep-th/0403067` (TeX: Secs. 3.1, 4.1–4.2).
7. H. Jockers and J. Louis, *The effective action of D7-branes in $\mathcal{N}=1$ Calabi–Yau orientifolds*, `arXiv:hep-th/0409098` (TeX: Secs. 3.4, 4.1–4.3).
8. X. Gao and P. Shukla, *On Classifying the Divisor Involutions in Calabi–Yau Threefolds*, `arXiv:1307.1139` (TeX: Secs. 4.1, 4.3, 5).
9. R. Blumenhagen, V. Braun, T. W. Grimm, and T. Weigand, *GUTs in Type IIB Orientifold Compactifications*, `arXiv:0811.2936` (TeX: Sec. 3.3, eqs. (1084)–(1106)).
