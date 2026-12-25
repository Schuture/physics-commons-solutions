# PC-003682: Perturbative Test of Modified Crossing in Mass-Deformed ABJM Theory

**Recommended Verdict:** `partial` (rigorous finite-$(N,k)$ WZW crossing rules, $O(1/k)$ tree verification, $O(1/k^2)$ coupled-channel unitarity restoration via $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$, and exact $O(1/k^3)$ `cos`-cross-term vanishing / `1107.2710` cut diagnosis are complete; full two-loop $O(1/k^3)$ massive Feynman diagrams, the $D=3-2\epsilon$ $O(\epsilon)\times 1/\epsilon$ cut, and a direct relativistic covariant/light-cone distributional proof of $-\frac{\pi^2}{2}\nu_a^2\cdot 2\pi\delta(\theta)$ remain open.)

## Summary of Main Results

We derive the exact finite-$(N, k)$ modified crossing matrix, anyonic phases, and framing/sheet-shift phases for $2\to 2$ scattering of bifundamental particles $Z \in (\mathbf{N}, \bar{\mathbf{N}})$ and antiparticles $\bar Z \in (\bar{\mathbf{N}}, \mathbf{N})$ in $U(N)_k \times U(N)_{-k}$ (and $SU(N)_k \times SU(N)_{-k}$) mass-deformed ABJM theory in the unbroken-gauge vacuum, and test them perturbatively in $1/k$ through the order at which the two-loop unitarity cut appears ($O(1/k^3)$).

1. **Exact finite-$(N,k)$ modified crossing rules & anyonic phases (`crossing_wzw.py`)**:
   - Applying the WZW conformal-block construction of Mehta–Minwalla–Patel–Prakash–Sharma (arXiv:2210.07272, Eqs. (10), (110)–(124), (196)–(206)) to both gauge factors with opposite renormalized levels $\kappa_1 = +\kappa$, $\kappa_2 = -\kappa$ ($q_1 = q = e^{2\pi i/\kappa}$, $q_2 = q^{-1}$) yields the exact $4\times 4$ phase-free crossing matrix $M_{FF\to FA}(N,\kappa) = C(N,q)\otimes C(N,q^{-1})$, with $C(N,q^{-1}) = C(N,q)$ because $\lfloor x\rfloor_{q^{-1}} = \lfloor x\rfloor_q = \frac{\sin(\pi x/\kappa)}{\sin(\pi/\kappa)}$.
   - All differences between Type I $U(N)$, Type II $U(N)$, and $SU(N)$ cancel identically in $h_Z = 0$ and in **every** anyonic phase $\nu_a = \nu_{R_1}^{(1)} + \nu_{R_2}^{(2)}$ (and in the sheet-shift phases provided $n_1 = n_2$; for $n_1 \neq n_2$, the $(I,\mathrm{Adj})$ phase over $i\pi$ differs by $\frac{2(n_2-n_1)}{N\kappa}$ for $SU(N)$ and $\frac{2(n_2-n_1)}{\kappa(N-\kappa)}$ for Type II relative to Type I):
     - $ZZ\to ZZ$ basis $\{(s,\bar s), (s,\bar a), (a,\bar s), (a,\bar a)\}$: $\nu_{FF} = \big(0,\; -\frac{2}{\kappa},\; +\frac{2}{\kappa},\; 0\big)$.
     - $Z\bar Z\to Z\bar Z$ basis $\{(I,I), (I,\mathrm{Adj}), (\mathrm{Adj},I), (\mathrm{Adj},\mathrm{Adj})\}$: $\nu_{FA} = \big(0,\; +\frac{N}{\kappa},\; -\frac{N}{\kappa},\; 0\big)$.
     - Sheet-shift / framing phases for the shared geometric braid ($n_1 = n_2 = n$): $e^{i(2n-1)\pi\nu_a}$ (trivial $=1$ in $(I,I)$ and $(\mathrm{Adj},\mathrm{Adj})$, nontrivial $e^{\pm i(2n-1)\pi N/\kappa}$ in $(I,\mathrm{Adj})$ and $(\mathrm{Adj},I)$).
     - Both single-factor and **product-group** level-rank duality hold identically: $M(\kappa-N,-\kappa) = \mathrm{diag}(1,-1,-1,1)\,M(N,\kappa)\,P_{s\leftrightarrow a,\bar s\leftrightarrow \bar a}$ (verified symbolically in `crossing_wzw.py`, where the `TypeII` helper guards the $|\kappa| > N$ regime assuming symbolic $\kappa > N > 0$).
   - **Abelian $N=1$ BF trap**: At $N=1$, $\lfloor N-1\rfloor_q = 0$, so all antisymmetric and adjoint channels have zero quantum dimension and vanish; $h_Z = 0$, $\nu_{(s,\bar s)} = \nu_{(I,I)} = 0$, and the crossing matrix collapses to the trivial $1\times 1$ identity $[1]$. Nontrivial modified crossing and anyonic phases require **$N \ge 2$**.
   - **Even-in-$1/\kappa$ $q$-deformation**: $M_{FF\to FA}(N,\kappa) = M_{\mathrm{cl}}(N) + \frac{1}{\kappa^2} M_2(N) + O(\kappa^{-4})$ (no $O(1/\kappa)$ or $O(1/\kappa^3)$ terms). Because the analytic amplitude $\tau$ starts at $O(1/k)$, the $q$-deformation enters $\tau$ first at **$O(1/k^3)$** (two loops), whereas the modified identity term $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}} = \big(1 - \frac{\pi^2\nu_a^2}{2} + O(\kappa^{-4})\big)\mathcal{S}_{\mathrm{id}}$ enters first at **$O(1/k^2)$** (one loop).
   - **Minor errata noted in arXiv:2210.07272**: (i) Eqs. (205)–(206) omit the $+\frac{1}{N\kappa}$ ($SU(N)$) and $-\frac{1}{|k|\kappa}$ (Type II) shifts in $\nu_s, \nu_a$, which are required by Eqs. (199), (201), (203), and the Skein ratios (209)–(210) (all cancel in the bifundamental product group); (ii) Eq. (108) prints $e^{-i\pi(4h_F - h_s - h_a)}$ (and half in the numerator), where the sign must be $+$ to work for $SU(N)$ and Type II (invisible for Type I, where $4h_F - h_s - h_a = 0$).

2. **Exact mass-deformed ABJM action, level renormalization, and $O(1/k)$ tree amplitudes (`abjm_action_and_tree.py`)**:
   - Constructed the explicit $U(N)_k\times U(N)_{-k}$ realization of the $\mathcal{N}=6$ HLLLP/ABM action (arXiv:0812.3367 App. B.2) with canonical metric $K_{MN} = \mathrm{diag}(+\frac{1}{2}I, -\frac{1}{2}I)$, $K^{MN} = \mathrm{diag}(+2I, -2I)$ matching $\mathrm{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$ and 0812.3367 Eq. (5.9). Checked all four Jacobi identities including the fundamental identity (error $\le 4.2\times 10^{-16}$ for $N=1,2,3,4$), checked $\Upsilon^{(0)}_{AC,BD} = K_{MN} M^M_{AC} M^N_{BD} = -2 C_t^{FF}$ identically, and verified exact equivalence of the mass-deformed quartic potential of Gomis et al. (arXiv:0807.1074 Eq. (2.11)) with ABM Eq. (B.5) **including $R \neq 0$**: $V_Q/(-L_Q) = 1.000000000000$, $V_R/(+L_R) = 1.000000000000$ (opposite sign, matching the twisted-sector $-\frac{1}{6}m K_{MN}\tilde{\mathcal M}^M\tilde{\mathcal M}^N$ term), and mixed $Q,R$ quartic cancellation $|V_{\mathrm{mixed},QR}| \le 1.3\times 10^{-13}$ for $N=1,2,3,4$ (with $V_Q = V_R = L_Q = L_R = 0$ identically at $N=1$).
   - **Level shift $\kappa = k$**: In mass-deformed ABJM, the matter fermions comprise two complex Dirac bifundamentals of mass $+m$ ($\psi_{\dot a}$) and two of mass $-m$ ($\tilde\psi_a$), so the 1-loop matter fermion shift cancels ($\Delta k_1 = \Delta k_2 = 0$). In $\mathcal{N}=2,3$ YM regularization (Kao–Lee–Lee, hep-th/9506170), the auxiliary gauginos cancel the gluon+ghost shift completely, giving $\kappa_1 = k, \kappa_2 = -k$ (the dim-red level $k$ equals the renormalized level $\kappa$; the IR pure $\mathcal{N}=0$ CS theory has WZW level $k_{\mathrm{WZW}} = \mathrm{sgn}(k)(|k|-N)$ for $|k|>N$, and strictly positive quantum dimensions require $|k| > N+1$, i.e. $|k| \ge N+2$). For reference, 0812.3367 Eq. (5.51) is the 1-loop *fermion* propagator renormalization ($\delta Z_f = ig^2\pi^2$, zero mass shift), while the unnumbered gluon self-energy paragraph two paragraphs after Eq. (5.51) (citing [65, 66]) notes that gluon and ghost loops cancel into a parity-even YM-like correction. Our $O(1/k^2)$ check confirms $\kappa = k$ (whereas $\kappa = k+N$ would predict a spurious $+\frac{\pi N^2}{k^2}\cot\frac{\theta}{2}$ term in $(I,\mathrm{Adj})$ inconsistent with $\tau^{(2)}=0$).
   - Computed tree-level $O(1/k)$ color factors and kinematics in all color channels for $Z^1 Z^1$, $Z^1 Z^2$ (including the $m/k$ quartic contact term), $Z^1 W^1$, $Z^1\bar Z_1$, $Z^1\bar Z_2$, and $Z^1\bar Z_1\to Z^2\bar Z_2$, and matched moduli of all 8 row-0 amplitudes of $Z^1\bar Z_1$ (plus exact relative minus signs `vals[2]=-vals[3]`, `vals[6]=-vals[7]`), Eq. (5.20) amplitudes $D, C/2, F/2$, $Z^1 W^1$, and $Z^1 Z^1$ triplet against 0812.3367 Eqs. (3.6), (5.8), (5.14)–(5.23) (max error $1.4\times 10^{-10}$ on 8-channel $Z^1\bar Z_1$, $1.2\times 10^{-11}$ on Eq. (5.20) $D, C/2, F/2$, $6.8\times 10^{-14}$ on $Z^1 W^1$, $1.9\times 10^{-12}$ on $Z^1 Z^1$, including the massless limit $m\to 0$; individual spinor entries carry unit coordinate-dependent little-group phases from Eq. (A.9), and we note the twisted-multiplet slot swap $W\leftrightarrow\tilde\psi$ in Eq. (5.20), so $\psi\bar\psi\to\tilde\psi\bar{\tilde\psi}$ is $\frac{1}{2}F = r\sin\theta$, not $\frac{1}{2}(D+E)$). Verified exact $O(1/k)$ crossing between $ZZ$ and $Z\bar Z$ for **both** the Aharonov–Bohm $\cot(\theta/2)$ term (using $M_{\mathrm{cl}}^{(2\leftrightarrow 3)} = M_{\mathrm{cl}}^{(2\leftrightarrow 4)}\,\mathrm{diag}(1,-1,-1,1)$, which absorbs the kinematic sign flip $\varepsilon(p_1,p_2,p_3)\to\varepsilon(p_1,-p_4,p_3)=-\varepsilon(p_1,p_2,p_3)$ and maps $C_t^{FF}=(0,+1,-1,0)$ to $C_t^{FA}=(0,-\frac{N}{2},+\frac{N}{2},0)$ matching $-\pi\nu_{FA}$) and the non-flipping $m/k$ quartic contact terms and $C_u\to C_s$ gluon term (using $M_{\mathrm{cl}}^{(2\leftrightarrow 4)}$).

3. **One-loop ($O(1/k^2)$) forward term, unitarity, and crossing (`one_loop_and_two_loop_cut.py`)**:
   - **Forward $\delta(\theta)$ term**: Verified the regularized Poincaré–Bertrand identity $\frac{1}{2\pi}\int_0^{2\pi} d\beta\,\cot\frac{\beta}{2}\cot\frac{\alpha-\beta}{2} = 1 - 2\pi\delta(\alpha)$ (and Hadamard finite part $\mathrm{FP}\int_0^{2\pi}\frac{d\theta}{2\pi}\cot^2\frac{\theta}{2} = -1$) with a smooth $\epsilon$-regulator. Combined with the 2D Aharonov–Bohm partial-wave expansion $h_n = e^{i\pi\nu_a}$ ($n>0$), $\cos\pi\nu_a$ ($n=0$), $e^{-i\pi\nu_a}$ ($n<0$), the $O(1/k^2)$ term in every partial wave is identically $-\frac{\pi^2}{2}\nu_a^2$, which in angle space is the forward distribution $-\frac{\pi^2}{2}\nu_a^2 \cdot 2\pi\delta(\theta)$ from $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$.
   - **Answers to the two core questions through $O(1/k^2)$**:
     - *Unitarity at $O(1/k^2)$*: **Yes, restored exactly in all tested channels.** Without $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$, unitarity is violated at $O(1/k^2)$ by $\pi^2\nu_a^2$ in every channel with $\nu_a \neq 0$ (e.g. $0.09869604 = (\pi\cdot 2/20)^2$ for $N=2, k=20$ in $(I,\mathrm{Adj})$ and $(s,\bar a)$; $0.22206610$ for $N=3, k=20$ in $(I,\mathrm{Adj})$). Including $-\frac{\pi^2}{2}\nu_a^2\cdot 2\pi\delta(\theta)$ restores exact coupled-channel partial-wave unitarity to $\le 1.1\times 10^{-16}$ (consistent with the vanishing analytic 1-loop 4-pt amplitude $\tau^{(2)} = 0$ in strict $D=3$ from $\Upsilon^{(1)\circ} = \Upsilon^{(1)\tilde\circ}$ in 0812.3367 Eqs. (5.61)–(5.64)) in the following tested channels:
       - $Z^1\bar Z_1$ full $8\times 8$ multiplet (4 scalars + 4 fermion channels, block-diagonalizing under $SU(2)_Z\times SU(2)_W$ into four $2\times 2$ involutions for $Z\bar Z$ triplet/$Z^1\bar Z_2$, $Z\bar Z$ singlet, $W\bar W$ triplet/$W^1\bar W_2$, and $W\bar W$ singlet): $\mathbf{H}_n^2 = \mathbf{I}_8$ identically for $n=0$, $n=+1$, $n=-1$, and $|n|\ge 2$ (and angle-by-angle $\sum_{X=1}^8 |h_X(\theta)|^2 = \cot^2(\theta/2) + 1 = \csc^2(\theta/2)$ identically, both for $m>0$ and $m\to 0$).
       - $Z^1\bar Z_2$ flavor triplet $2\times 2$ block (with $m/k$ contact term, extracted from $\mathbf{H}_0^{FA}$): $\mathbf{H}_0 = \begin{pmatrix} -m/E & p/E \\ p/E & m/E \end{pmatrix}$, $\mathbf{H}_0^2 = \mathbf{I}_2$ (tested at $n=0,1$).
       - $Z^1 Z^2$ flavor singlet $A_f = (Z^1 Z^2 - Z^2 Z^1)/\sqrt{2}$ coupled to $\tilde\psi_A$ (with $m/k$ contact term): $\mathbf{H}_0 = \begin{pmatrix} m/E & p/E \\ p/E & -m/E \end{pmatrix}$, $\mathbf{H}_0^2 = \mathbf{I}_2$.
       - $Z^1 W^1$ (and $Z^1\bar W_1$) coupled to two-fermion states: $\mathbf{H}_0 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$, $\mathbf{H}_0^2 = \mathbf{I}_2$.
       - $Z^1 Z^1$ flavor triplet (odd $n$ only, no $n=0$ mode): pure AB odd-wave series $2\pi\cos(\pi\nu)(\delta(\theta)-\delta(\theta-\pi)) - \sin(\pi\nu)(\cot\frac{\theta}{2}+\tan\frac{\theta}{2})$, verified numerically at $n=\pm 1, 3$.
       - This resolves the $O(1/k^2)$ negative-cross-section / forward-deficit puzzle of 0812.3367 Eqs. (6.25)–(6.26). In **pure $\mathcal{N}=4$** (where twisted states are absent), the untwisted sum gives $\pi^2\nu^2(\cot^2\frac{\theta}{2} + \frac{m^2}{E^2}) = \pi^2\nu^2(\cot^2\frac{\theta}{2} + 1 - \frac{p^2}{E^2})$, so $\cos(\pi\nu)\mathcal{S}_{\mathrm{id}}$ cancels the $n\neq 0$ deficit while the $s$-wave bubble $I_m(s)$ supplies the remaining $n=0$ piece $+\pi^2\nu^2 p^2/E^2$ matching Eq. (6.25).
     - *Crossing at $O(1/k^2)$*: **Consistent, but trivial on $\tau^{(2)}=0$.** Because $M_{FF\to FA}(N,\kappa)$ is even in $1/\kappa$, the first nontrivial $q$-deformation of crossing on $\tau$ appears at $O(1/k^3)$, not $O(1/k^2)$.

4. **Two-loop cut order ($O(1/k^3)$): sharp diagnosis of the 0812.3367 / 1107.2710 / 1107.3139 paradox**:
   - **$O(1/k^3)$ $q$-deformed crossing check (AB & $m/k$ contact terms)**: Applying $M_{FF\to FA}(N,\kappa)$ to the all-orders AB coefficient $\tau_{FF}^{\mathrm{AB}} = (0, \sin\frac{2\pi}{\kappa}, -\sin\frac{2\pi}{\kappa}, 0)^T(\frac{1}{t}-\frac{1}{u})\sqrt{-stu}$ gives **exact** $\tau_{FA}^{\mathrm{AB}} = (0, -\sin\frac{\pi N}{\kappa}, +\sin\frac{\pi N}{\kappa}, 0)^T(\frac{1}{t}-\frac{1}{u})\sqrt{-stu}$ to all orders in $1/\kappa$ (and with opposite overall sign for the $m/E$ contact term in $Z^1 Z^2\to Z^2 Z^1$ crossed to $Z^1\bar Z_1\to Z^2\bar Z_2$, giving $+\sin\frac{\pi N}{\kappa}$ in $(I,\mathrm{Adj})$). At $O(1/k^3)$ in $(I,\mathrm{Adj})$, the exact split for the **AB term** ($-\sin\frac{\pi N}{k} = -\frac{\pi N}{k} + \frac{\pi^3 N^3}{6k^3} + O(k^{-5})$) is:
     $$\underbrace{+\frac{\pi^3 N(N^2-4)}{6k^3}}_{M_2\,\tau_{FF}^{(1),\mathrm{AB}}} \;+\; \underbrace{\frac{2\pi^3 N}{3k^3}}_{M_{\mathrm{cl}}\,\tau_{FF}^{(3),\mathrm{AB}}} \;=\; +\frac{\pi^3 N^3}{6k^3},$$
     while for the **$m/E$ contact term** ($+\sin\frac{\pi N}{k} = +\frac{\pi N}{k} - \frac{\pi^3 N^3}{6k^3} + O(k^{-5})$) all three terms carry the opposite sign: $-\frac{\pi^3 N(N^2-4)}{6k^3} + \big(-\frac{2\pi^3 N}{3k^3}\big) = -\frac{\pi^3 N^3}{6k^3}$. Notice this $O(1/k^3)$ term is purely **anti-Hermitian** in $\mathcal{S}$ (Hermitian in $\tau$) and has **no** $s$-channel branch cut.
   - **$O(1/k^3)$ optical-theorem / unitarity cut**: Expanding $\mathcal{S} = \cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}} + i\tau_a$ in $\mathcal{S}^\dagger\mathcal{S} = \mathcal{S}_{\mathrm{id}}$ gives, at $O(1/k^3)$,
     $$-i\big(\tau^{(3)} - \tau^{(3)\dagger}\big) = \tau^{(1)\dagger}\tau^{(2)} + \tau^{(2)\dagger}\tau^{(1)} + \frac{i\pi^2\nu_a^2}{2}\big(\tau^{(1)\dagger} - \tau^{(1)}\big).$$
     - The cross term between $-\frac{\pi^2\nu_a^2}{2}\mathcal{S}_{\mathrm{id}}$ and $i\tau^{(1)}$ **vanishes identically** (verified numerically to $0.0$ across all tested channels, $N=1,2,3,4$, and arbitrary sheet-shift integer $n$), because the tree amplitude is Hermitian ($\tau^{(1)\dagger} = \tau^{(1)}$; under the Feynman $t+i\epsilon$ prescription, $\mathrm{Im}\big[\sin\theta/(\sin^2(\theta/2)+i\epsilon)\big]$ vanishes distributionally as $O(\sqrt{\epsilon})$, verified numerically via $\int_{-\pi}^\pi \mathrm{Im}[\cdots]\theta\,d\theta = -1.6485, -0.5493, -0.1765, -0.0561$ for $\epsilon = 10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}$) and all 8 states in a fixed color channel carry the same $\nu_a$ so $\mathbf{B}_n = -\frac{\pi^2\nu_a^2}{2}\mathbf{I}_8$ commutes with $\mathbf{A}_n$.
     - The sheet-shift phase $e^{i(2n-1)\pi\nu_a}$ cancels identically in $\mathcal{S}^\dagger\mathcal{S}$.
     - In strict $D=3$, $\tau^{(2)} = 0 \implies \tau^{(1)\dagger}\tau^{(2)} + \tau^{(2)\dagger}\tau^{(1)} = 0$. (By contrast, in pure $\mathcal{N}=4$ where $\Upsilon^{(1)\circ} \neq \Upsilon^{(1)\tilde\circ}$, $T^{(1)} = 2ip^2 I_m(s_E - i\epsilon) \neq 0$ produces a nonzero $O(1/k^3)$ cut, e.g. $4m\frac{\pi^2 p^2}{E}\ln\frac{E+m}{E-m} = 57.6390$ at $m=1, p=1.3$.)
     - **Key negative/diagnostic conclusion**: Contrary to the tentative suggestion in arXiv:2210.07272 fn. 55, the modified forward term $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$ **does not by itself generate a nonzero $O(1/k^3)$ $s$-channel branch-cut discontinuity** (such as the massless ABJM 2-loop cut $\mathrm{Disc}_s \mathcal{A}_4^{\text{2-loop}} \propto (N/K)^2 \mathcal{A}_4^{\text{tree}}[i\pi/\epsilon - 2\pi i\ln(-t/\tilde\mu^2)]$ of arXiv:1107.2710 Eq. (4), where we verify explicitly that $\ln s$ cancels identically). Resolving the $O(1/k^3)$ two-loop cut paradox in mass-deformed ABJM therefore still requires an explicit dimensional-reduction ($D=3-2\epsilon$) calculation of the $O(\epsilon)$ 1-loop amplitude against $1/\epsilon$ soft-gluon IR poles (as proposed in arXiv:0812.3367 Sec. 6.6) and the full 2-loop massive Feynman diagrams (which are outside our scope).

---

## Reproduction Command

All scripts run on 1 CPU core and `<1 GB` RAM:

```bash
cd submission/PC-003682 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c 'python3 crossing_wzw.py && python3 abjm_action_and_tree.py && python3 one_loop_and_two_loop_cut.py'
```

Outputs generated:
- `crossing_wzw_results.json` (symbolic & numerical WZW crossing, $\nu_a$, sheet phases, Taylor expansions through $O(1/\kappa^4)$, level-rank duality, 't Hooft limit, exact AB crossing)
- `abjm_tree_results.json` (Jacobi errors, $K_{MN}$ normalization, $\Upsilon^{(0)}=-2C_t^{FF}$, $V_Q/(-L_Q)=1$, $V_R/(+L_R)=1$, $V_{\mathrm{mixed},QR}\approx 0$, projectors, $M_{\mathrm{cl}}$, $M_{\mathrm{cl}}^{(2\leftrightarrow 3)}$, tree color eigenvalues for $N=1,2,3,4$)
- `one_loop_two_loop_results.json` (Poincaré–Bertrand convergence table, Hadamard FP table, 0812.3367 spinor match, finite-$N$ unitarity tables, $\kappa=k$ vs $k+N$ diagnostic, $O(1/k^3)$ cut & crossing split)

---

## Exact Formulas

### 1. Exact Finite-$(N,k)$ Bifundamental Crossing Matrix for $U(N)_k \times U(N)_{-k}$

With $\lfloor x \rfloor_q = \frac{q^{x/2}-q^{-x/2}}{q^{1/2}-q^{-1/2}} = \frac{\sin(\pi x/\kappa)}{\sin(\pi/\kappa)}$, $q = e^{2\pi i/\kappa}$, and $\kappa = k$ (for ABJM; $\kappa = \mathrm{sgn}(k_{\mathrm{WZW}})(|k_{\mathrm{WZW}}|+N)$ in pure CS):

$$C_{FF\to FA}(N,\kappa) = \begin{pmatrix} \frac{\lfloor N+1\rfloor_q}{\lfloor 2\rfloor_q} & \frac{\lfloor N-1\rfloor_q}{\lfloor 2\rfloor_q} \\ \frac{1}{\lfloor 2\rfloor_q} & -\frac{1}{\lfloor 2\rfloor_q} \end{pmatrix}, \qquad C_{FA\to FF}(N,\kappa) = \begin{pmatrix} \frac{1}{\lfloor N\rfloor_q} & \frac{\lfloor N-1\rfloor_q}{\lfloor N\rfloor_q} \\ \frac{1}{\lfloor N\rfloor_q} & -\frac{\lfloor N+1\rfloor_q}{\lfloor N\rfloor_q} \end{pmatrix}.$$

For bifundamentals $Z\in(\mathbf{N},\bar{\mathbf{N}})$, the ordered bases are $FF = \{(s,\bar s), (s,\bar a), (a,\bar s), (a,\bar a)\}$ and $FA = \{(I,I), (I,\mathrm{Adj}), (\mathrm{Adj},I), (\mathrm{Adj},\mathrm{Adj})\}$, with:
$$M_{FF\to FA} = C(N,q)\otimes C(N,q^{-1}) = C(N,q)\otimes C(N,q), \qquad M_{FA\to FF} = C_{FA\to FF}(N,q)\otimes C_{FA\to FF}(N,q).$$
In the quantum-dimension-normalized basis $\hat\tau_R = \sqrt{D_R^q}\,\tau_R$, where $D_F^q = \lfloor N\rfloor_q$, $D_s^q = \frac{\lfloor N\rfloor_q\lfloor N+1\rfloor_q}{\lfloor 2\rfloor_q}$, $D_a^q = \frac{\lfloor N\rfloor_q\lfloor N-1\rfloor_q}{\lfloor 2\rfloor_q}$, $D_I^q = 1$, $D_{\mathrm{Adj}}^q = \lfloor N+1\rfloor_q\lfloor N-1\rfloor_q$, the crossing matrix $\hat M = \hat C \otimes \hat C$ with
$$\hat C = \frac{1}{\sqrt{\lfloor N\rfloor_q\lfloor 2\rfloor_q}}\begin{pmatrix} \sqrt{\lfloor N+1\rfloor_q} & \sqrt{\lfloor N-1\rfloor_q} \\ \sqrt{\lfloor N-1\rfloor_q} & -\sqrt{\lfloor N+1\rfloor_q} \end{pmatrix}$$
is real, symmetric, orthogonal, and involutive ($\hat M^2 = I_4$, $\hat M^T \hat M = I_4$) for all $N \ge 2$ and $|\kappa| > N+1$.

Taylor expansion in $\epsilon = 1/\kappa$ (verified through $O(\epsilon^4)$):
- $\frac{1}{\lfloor 2\rfloor_q} = \frac{1}{2}\left(1 + \frac{\pi^2}{2}\epsilon^2 + O(\epsilon^4)\right)$,
- $\frac{\lfloor N\pm 1\rfloor_q}{\lfloor 2\rfloor_q} = \frac{N\pm 1}{2}\left(1 - \frac{\pi^2((N\pm 1)^2 - 4)}{6}\epsilon^2 + O(\epsilon^4)\right)$,
- **Exact `t<->u` braiding eigenvalues in $ZZ\to ZZ$**: $R_{(s,\bar s)} = 1$, $R_{(s,\bar a)} = -e^{2\pi i/\kappa}$, $R_{(a,\bar s)} = -e^{-2\pi i/\kappa}$, $R_{(a,\bar a)} = 1$.
- **In the tensor product**, the two gauge factors' $O(\epsilon^2)$ deformations **add** (never cancel) because $\lfloor x\rfloor_{q^{-1}} = \lfloor x\rfloor_q$: e.g., $M_{3,3} = \frac{1}{\lfloor 2\rfloor_q^2} = \frac{1}{4}(1 + \pi^2\epsilon^2 + O(\epsilon^4))$, $M_{0,0} = \frac{\lfloor N+1\rfloor_q^2}{\lfloor 2\rfloor_q^2} = \frac{(N+1)^2}{4} - \frac{\pi^2(N-1)(N+1)^2(N+3)}{12}\epsilon^2 + O(\epsilon^4)$, and $M_{1,1} = -\frac{N+1}{4} + \frac{\pi^2(N+1)(N^2+2N-6)}{24}\epsilon^2 + O(\epsilon^4)$ (giving $-15\pi^2/4, -16\pi^2, -175\pi^2/4$ for $M_{0,0}^{(2)}$ at $N=2,3,4$).

't Hooft large-$N$ limit ($N,\kappa\to\infty$, $\lambda = N/\kappa$ fixed):
$$\tau_{(I,I)} = N^2\left(\frac{\sin\pi\lambda}{\pi\lambda}\right)^2\frac{\tau_{s\bar s}+\tau_{s\bar a}+\tau_{a\bar s}+\tau_{a\bar a}}{4}, \quad \tau_{(I,\mathrm{Adj})} = N\frac{\sin\pi\lambda}{\pi\lambda}\frac{\tau_{s\bar s}-\tau_{s\bar a}+\tau_{a\bar s}-\tau_{a\bar a}}{4},$$
$$\tau_{(\mathrm{Adj},I)} = N\frac{\sin\pi\lambda}{\pi\lambda}\frac{\tau_{s\bar s}+\tau_{s\bar a}-\tau_{a\bar s}-\tau_{a\bar a}}{4}, \quad \tau_{(\mathrm{Adj},\mathrm{Adj})} = \frac{\tau_{s\bar s}-\tau_{s\bar a}-\tau_{a\bar s}+\tau_{a\bar a}}{4}.$$

### 2. Full $S$-matrix Normalization and Exact $O(1/k^2)$ Identity Check

In $(2+1)$D CM kinematics ($s = 4E^2$, $t = -4p^2\sin^2\frac{\theta}{2}$, $u = -4p^2\cos^2\frac{\theta}{2}$, $E^2 - p^2 = m^2$), with $\langle p'|p\rangle = 2E_p(2\pi)^2\delta^2(\mathbf{p}'-\mathbf{p})$, two-body phase space for distinct particles is $d\Phi_2 = \frac{1}{8E}\frac{d\theta}{2\pi}$. Defining $h(\theta)$ by $\mathcal{S} = 8E\,h(\theta)$ (so $\mathcal{S}_{\mathrm{id}} = 8E\cdot 2\pi\delta(\theta)$ and unitarity is $\int_0^{2\pi}\frac{d\beta}{2\pi}h^*(\beta-\theta)h(\beta) = 2\pi\delta(\theta) \iff \sum_X |h_n^{i\to X}|^2 = 1$ for every $n\in\mathbb{Z}$):
$$h_a(\theta) = 2\pi\delta(\theta)\cos(\pi\nu_a) - \sin(\pi\nu_a)\cot\frac{\theta}{2} + f_a(\theta).$$
For $U(N)_k\times U(N)_{-k}$ with CS propagator normalization $\frac{k}{4\pi}\int \mathrm{Tr}(AdA + \frac{2}{3}A^3)$ and $\mathrm{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$ ($K_{MN} = \mathrm{diag}(+\frac{1}{2}I, -\frac{1}{2}I)$, $K^{MN} = \mathrm{diag}(+2I, -2I)$), the tree-level $t$-channel gluon exchange gives $h_t^{(1)} = \frac{2\pi}{k} C_t \cot\frac{\theta}{2}$ (with $C_t = 0,+1,-1,0$ on $FF$ and $0,-\frac{N}{2},+\frac{N}{2},0$ on $FA$, matching $-\pi\nu_a\cot\frac{\theta}{2}$ identically in every channel!).

---

## Numerical Verification Summary

### Poincaré–Bertrand Convergence (`K_eps(theta) = sin(theta)/(1 - cos(theta) + eps^2)`)

| $\epsilon$ | Grid $M$ | $\rho = 1+\epsilon^2-\sqrt{\epsilon^4+2\epsilon^2}$ | Conv at $\alpha=\pi$ (exact $\to 1$) | Peak integral on $[-10\epsilon, 10\epsilon]$ minus bg | Exact finite-window Poisson integral |
|---|---|---|---|---|---|
| 0.100 | 4096 | 0.868226 | 0.859629 | -5.277338 | -5.277339 |
| 0.050 | 4096 | 0.931745 | 0.929422 | -5.204653 | -5.204655 |
| 0.020 | 4096 | 0.972113 | 0.971724 | -5.189393 | -5.189402 |
| 0.005 | 8192 | 0.992954 | 0.992929 | -5.193688 | -5.193725 |

(Note: the finite window $[-10\epsilon, 10\epsilon]$ corresponds to $\approx 5$ Lorentzian half-widths, so the window integral sits at $\approx -4\arctan 5 \approx -5.49$ and approaches $-2\pi \approx -6.2832$ only as both $\epsilon\to 0$ and $W/\epsilon\to\infty$; the grid value matches the exact analytic Poisson window integral to $10^{-4}$–$10^{-6}$ throughout.)

### Hadamard Finite Part of $\frac{1}{2\pi}\int_0^{2\pi} \cot^2\frac{\theta}{2}\,d\theta$

| Cutoff $\delta$ | $\frac{1}{\pi}\int_\delta^\pi \cot^2\frac{\theta}{2}\,d\theta - \frac{2}{\pi}\cot\frac{\delta}{2}$ | Exact limit |
|---|---|---|
| 0.100 | -0.968169 | -1.0 |
| 0.030 | -0.990451 | -1.0 |
| 0.010 | -0.996817 | -1.0 |
| 0.003 | -0.999045 | -1.0 |

### Finite-$N$ $O(1/k^2)$ Unitarity Table ($k=20$, $m=1, p=1.3$)

| $N$ | Channel | Partial wave $n$ | Violation *without* $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$ | Residual *with* $\cos(\pi\nu_a)\mathcal{S}_{\mathrm{id}}$ | Exact unitarity error | $O(1/k^3)$ $\cos$-cross term |
|---|---|---|---|---|---|---|
| 1 | $(I,I)$ / $(s,\bar s)$ | all $n$ | 0.0 (BF trap) | 0.0 | 0.0 | 0.0 |
| 2 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=0$ | 0.09869604 | $1.1\times 10^{-18}$ | $1.1\times 10^{-16}$ | 0.0 |
| 2 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=\pm 1$ | 0.09869604 | $2.8\times 10^{-17}$ | $2.2\times 10^{-16}$ | 0.0 |
| 2 | $Z^1\bar Z_2$ $(I,\mathrm{Adj})$ | $n=0$ | 0.09869604 | $9.5\times 10^{-19}$ | $1.1\times 10^{-16}$ | 0.0 |
| 2 | $Z^1\bar W_1$ $(I,\mathrm{Adj})$ | $n=0,1$ | 0.09869604 | 0.0 | $1.1\times 10^{-16}$ | 0.0 |
| 2 | $Z^1 W^1$ $(s,\bar a)$ | $n=0,1$ | 0.09869604 | 0.0 | $1.1\times 10^{-16}$ | 0.0 |
| 2 | $Z^1 Z^2$ $A_f$ $(s,\bar a)$ | $n=0$ | 0.09869604 | $9.5\times 10^{-19}$ | $1.1\times 10^{-16}$ | 0.0 |
| 2 | $Z^1 Z^1$ triplet $(s,\bar a)$ | $n=\pm 1$ | 0.09869604 | 0.0 | $1.1\times 10^{-16}$ | 0.0 |
| 3 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=0$ | 0.22206610 | $2.8\times 10^{-17}$ | $9.9\times 10^{-18}$ | 0.0 |
| 3 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=\pm 1$ | 0.22206610 | $2.8\times 10^{-17}$ | $1.1\times 10^{-16}$ | 0.0 |
| 4 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=0$ | 0.39478418 | $4.3\times 10^{-18}$ | $1.1\times 10^{-16}$ | 0.0 |
| 4 | $Z^1\bar Z_1$ $(I,\mathrm{Adj})$ | $n=1$ | 0.39478418 | $1.1\times 10^{-16}$ | $2.2\times 10^{-16}$ | 0.0 |

---

## Assumptions, Gauge/Framing Subtleties, and Scope

- **Assumptions**:
  1. Perturbative regime $|k| \gg N$ with $m > 0$ in the unbroken-gauge supersymmetric vacuum $Z^a = W^{\dot a} = 0$ of mass-deformed ABJM (so all matter excitations have mass $m$, gauge symmetry is unbroken $U(N)_k \times U(N)_{-k}$, and the IR TQFT is pure $U(N)_{k_{\mathrm{WZW}}, k} \times U(N)_{-k_{\mathrm{WZW}}, -k}$ CS theory with $k_{\mathrm{WZW}} = \mathrm{sgn}(k)(|k|-N)$).
  2. Dimensional-reduction / $\mathcal{N}=3$ YM regularization preserving $\mathcal{N}=6$ supersymmetry so $\kappa_1 = k, \kappa_2 = -k$ (no 1-loop shift of $k$, from hep-th/9506170 plus $+m/+m/-m/-m$ matter-fermion mass cancellation; cf. unnumbered gluon self-energy paragraph after 0812.3367 Eq. (5.51), noting Eq. (5.51) itself is the 1-loop fermion propagator correction).
  3. The single-factor crossing relations Eqs. (118)–(123) of arXiv:2210.07272 (which depend on their conjectures (118) and (120)) factorize across the two gauge groups with shared spacetime braid integer $n_1 = n_2 = n$.
  4. Strict $D=3$ vanishing of the analytic 1-loop 4-pt amplitude $\tau^{(2)} = 0$ is taken from the direct calculation of arXiv:0812.3367 Eqs. (5.61)–(5.64) and confirmed here via exact coupled-channel unitarity ($\mathbf{H}_n^2 = \mathbf{I}$).
- **Gauge / framing subtleties**:
  - In covariant/Landau gauge, naive evaluation of 1-loop Feynman diagrams at $\theta\neq 0$ (or dropping $\int d\beta/\sin^2(\beta/2)$ by Hadamard regularization as in 0812.3367 Eq. (6.26)) misses the distributional forward term $-\frac{\pi^2}{2}\nu_a^2 \cdot 2\pi\delta(\theta)$, which arises from the Poincaré–Bertrand identity and the static/eikonal box+crossed-box+seagull resummation (cf. Bergman–Lozano hep-th/9302116; Ruijsenaars; 2210.07272 App. A.3).
  - Independent branch integers $(n_1, n_2)$ on the two gauge factors would generate an unphysical phase $e^{2i(n_1-n_2)\pi N/\kappa}$ even in $(I,I)$ and $(\mathrm{Adj},\mathrm{Adj})$; coupling both gauge fields to the same particle worldlines sets $n_1 = n_2 = n$.
- **Weakest step**:
  - The $O(1/k^2)$ check of the forward delta-function term $-\frac{\pi^2}{2}\nu_a^2\cdot 2\pi\delta(\theta)$ is established via exact partial-wave/Aharonov–Bohm resummation, the regularized Poincaré–Bertrand identity, and unitarity — we did **not** evaluate the full relativistic 3D covariant-gauge 1-loop box+crossed-box+seagull Feynman integral directly at $t=0$ as a distribution (nor compare explicitly against a light-cone gauge 1-loop propagator evaluation).
  - Similarly, we did **not** verify the $O(1/k^2)$ vanishing of the analytic 1-loop 4-pt amplitude from scratch for all 1-loop Feynman diagrams (we relied on 0812.3367 Eqs. (5.61)–(5.64) plus our exact coupled-channel unitarity verification showing $\mathrm{Re}\,h_n^{(2)} = 0$ for all $n$ once $\cos\pi\nu_a\mathcal{S}_{\mathrm{id}}$ is included).
- **Still open**:
  - Explicit **two-loop ($O(1/k^3)$) massive non-planar Feynman-diagram evaluation** in mass-deformed ABJM at finite $N$ (to test the $O(1/k^3)$ $q$-deformed crossing relation $M_2\tau^{(1)} + M_{\mathrm{cl}}\tau^{(3)}$ on non-AB/finite pieces and check whether $\mathrm{Im}_s\tau^{(3)}$ vanishes or is nonzero in $4m^2 < s < 16m^2$).
  - Explicit **dimensional-reduction ($D=3-2\epsilon$)** calculation of the $O(\epsilon)$ 1-loop 4-pt amplitude in mass-deformed ABJM integrated against $1/\epsilon$ soft-gluon IR poles in the 2-loop unitarity cut (the mechanism proposed in 0812.3367 Sec. 6.6).
  - First-principles field-theoretic derivation of conjectures (118) and (120) of arXiv:2210.07272 (and the relativistic covariant/light-cone distributional proof of $-\frac{\pi^2}{2}\nu_a^2\cdot 2\pi\delta(\theta)$ at $m>0$).

---

## Closest Prior Results & Literature Search

- **Closest prior results**:
  1. Mehta, Minwalla, Patel, Prakash, Sharma, *Adv. Theor. Math. Phys.* 27 (2023) 193–310 (`arXiv:2210.07272`), Eqs. (9)–(12), (108)–(124), (196)–(210), Sec. 5 (fn. 55), App. A.3: derives the single-factor $U(N)_k$/$SU(N)_k$ crossing matrix and explicitly leaves the product-group $U(N)_k\times U(N)_{-k}$ generalization and perturbative test in mass-deformed ABJM open.
  2. Agarwal, Beisert, McLoughlin, `arXiv:0812.3367`: computes tree-level and 1-loop $2\to 2$ scattering in mass-deformed $\mathcal{N}\ge 4$ CS-matter (including ABJM), reports $T^{(1)} = 0$ in ABJM, flags the negative-cross-section forward-pole puzzle (Eqs. (6.25)–(6.26)), and flags the two-loop puzzle (Sec. 6.6) suggesting $O(\epsilon)\times 1/\epsilon$ in dim-reg.
  3. Jain, Mandlik, Minwalla, Takimi, Wadia, Yokoyama, *JHEP* 04 (2015) 129 (`arXiv:1404.6373`): solves large-$N$ fundamental CS-matter and notes the ABJM/ABJ 1-loop-vanishing vs 2-loop-cut paradox.
  4. Chen & Huang (`arXiv:1107.2710`), Bianchi, Leoni, Mauri, Penati, Santambrogio (`arXiv:1107.3139`, `arXiv:1110.0738`), Bargheer, Beisert, Loebbert, McLoughlin (`arXiv:1204.4406`): planar massless ABJM 1-loop vanishing and 2-loop 4-pt amplitude/cut (Eq. (4) of `1107.2710`).
  5. Gomis, Rodriguez-Gomez, Van Raamsdonk, Verlinde (`arXiv:0807.1074`): mass-deformed ABJM potential (Eq. (2.11)).
  6. Kao, Lee, Lee, *Phys. Lett. B* 373 (1996) 94 (`hep-th/9506170`): exact 1-loop cancellation of the CS level shift in $\mathcal{N}=2,3$ YMCS.
- **Searches performed** (from `.tmp/triage_qft.md`, Dec 25, 2026): Checked all 21 INSPIRE citations of `2210.07272` (`recid=2165688`), all 35 post-2022 citations of `1404.6373` (`recid=1292499`), all 11 post-2020 citations of `0812.3367` (`recid=805603`), plus keyword searches (`ABJM`+`crossing`/`unitarity`/`scattering`, `bifundamental`+`Chern-Simons`+`crossing`, `mass-deformed ABJM` post-2020). None solves PC-003682.
