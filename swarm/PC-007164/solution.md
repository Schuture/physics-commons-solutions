# PC-007164: Removing Central Symmetry from Four-Periodic Birkhoff Billiard Rigidity

## 0. Status and Literature Triage (as of December 2026)

The finite-smoothness ($C^2$, or $C^k$ for finite $k$) non-centrally-symmetric four-periodic Birkhoff–Poritsky rigidity problem remains **open** in full generality for both branches (i) and (ii). Based on search summaries of the listed and recent literature (no outbound HTTP download was available in the sandbox; only summaries returned by web search were inspected):

- **Bialy–Mironov (2022, *Annals of Math.* 196, arXiv:2008.03566):** proves both branches (i) and (ii) for $C^2$-smooth centrally symmetric strictly convex tables with an invariant curve $\alpha_4$ of $4$-periodic orbits using the non-standard generating function $S(\varphi,\varphi_1)=2h(\psi)\sin\delta$ and a reduction to Wirtinger's inequality.
- **Bialy–Tsodikovich (2022, arXiv:2203.15552):** studies when locally maximizing orbits for the standard ($L$) and non-standard ($S$) generating functions coincide (Theorems 1.1–1.2) and proves Theorem 1.4, bounding $\mu(\mathcal{A}_4 \setminus \mathcal{M})$ from below by $\frac{25\pi^2}{32}\beta^3 d^2(h^2, U)$ under central symmetry (formula confirmed directly in arXiv:2203.15552v2 during verification).
- **Kaloshin–Koudjinan–Zhang (2024, *GAFA*, arXiv:2306.12301):** proves perturbative rigidity for domains sufficiently close to centrally symmetric ones under rational integrability (equivalence with $C^0$-integrability).
- **Bialy–Mironov (2025, ICM survey, arXiv:2510.03790):** restates the asymmetric problem as open.
- **Two September 2026 preprints (alphaXiv summaries, OpenAI, Sept 24, 2026):** *"Continuous Phase Foliations Create Analytic Caustic Collars"* and *"Rigidity of Smooth Billiards with a Continuous Caustic Collar"* claim branch (i) without central symmetry for $C^\infty$ boundaries only (via real-analytic upgrade of the boundary and a continuous caustic collar, followed by physical-collar rigidity). Neither covers finite $C^k$/$C^2$ boundaries nor branch (ii).

---

## 1. Summary of Results

We give a complete, self-contained structural analysis of Bialy–Mironov's inequality without central symmetry, prove a **new $C^2$ non-centrally-symmetric rigidity theorem and quantitative defect bound** near a circle under the sharp missing-mode condition $\hat{h}(\pm 3) = 0$ (which in particular covers all $C_k$-symmetric $C^2$ tables with any odd $k \ge 5$, and allows nonzero ellipticity $\hat{u}(\pm 2)$), and prove an **exact $m = 3$ obstruction and no-go theorem** showing that *no* weighted Hopf second-variation inequality of order $O(\eps^2)$ on $\mathcal{A}_4$ can eliminate the third harmonic without central symmetry.

1. **Theorem 1 (Universal asymmetric inequality, self-contained $L \Rightarrow S$ reduction, and exact complement identity — $C^2$, no symmetry):**
   - For *any* $C^2$ strictly convex table $\gamma$ ($\rho = h+h'' > 0$, no symmetry) with an essential invariant curve $\alpha: \delta = \delta_0(\psi) \in (0,\pi)$ bounding the invariant band $\mathcal{A}$, branch (i) $\Rightarrow$ branch (ii) for $L$ (Weierstrass calibration), and branch (ii) for $L$ $\Rightarrow$ a uniformly bounded Borel $T$-invariant slope $\omega \in L^\infty(\mathcal{A})$ for the non-standard generating function $S$ (via discrete Sturm theory and the one-line optics identity $\ell_k\, d\varphi_{k+1} = \sin\delta_k\, ds_k + \sin\delta_{k+1}\, ds_{k+1}$).
   - Consequently, for *every* origin $O \in \mathrm{int}(\Omega)$ (and in fact every $O \in \mathbb{R}^2$),
     $$0 \ge I_0(\mathcal{A}; O) := \int_0^{2\pi}\!\int_0^{\delta_0(\psi)} 2 h(\psi)\rho(\psi)\sin^2\delta\Big[(h(\psi)h''(\psi)+2h'(\psi)^2)\cos^2\delta - h'(\psi)^2\sin^2\delta\Big]\,d\delta\,d\psi.$$
   - Moreover, $O \mapsto I_0(\mathcal{A}; O)$ is quadratic in $O$ (all cubic terms form an exact $T$-coboundary) with quadratic part $Q_{\mathcal{A}}(\langle O, n(\varphi)\rangle) \le 0$ on any locally $L$-maximizing band $\mathcal{A}$.
   - **Exact complement identity:** For *every* $C^2$ function $\delta_0:\mathbb{R}/2\pi\mathbb{Z}\to(0,\pi/2)$ and $R>0$, setting $h = R\sin\delta_0$, $\tilde h = R\cos\delta_0$, and $u = h^2$,
     $$I_0[h;\delta_0] + I_0[\tilde h;\tfrac{\pi}{2}-\delta_0] = \frac{\pi}{32}\int_0^{2\pi}\big((u'')^2 - 4(u')^2\big)\,d\psi,$$
     proved by an **explicit polynomial-trigonometric antiderivative** $H(\delta_0,\delta_0')$.
   - **Corollary (exact shift-complement rigidity without central symmetry):** If $\delta_0(\psi)=\arcsin(h(\psi)/R)$ and $h(\psi)^2 + h(\psi+\tau)^2 = R^2$ for some $\tau\in\mathbb{R}$, then $I_0(\mathcal{A};O) = \frac{\pi}{64}\int_0^{2\pi}((u'')^2 - 4(u')^2)\,d\psi$. For $\tau \equiv \pm\pi/2\pmod{2\pi}$ this forces central symmetry and recovers Bialy–Mironov (ellipse rigidity); for any $\tau$ with $e^{i\tau}\neq -1$ and $e^{2i\tau}\neq -1$ (e.g. $\tau = \pi/3$, $C_3$-symmetric, non-centrally-symmetric), or for $\tau \equiv \pi\pmod{2\pi}$ (constant quadratic width, non-centrally-symmetric) with $\hat u(\pm 1)=0$, it forces $\gamma$ to be a circle. *(Note: this is a conditional geometric replacement; we do not assert that non-circular tables with $\tau \neq \pm\pi/2$ admit a $4$-periodic invariant curve with $\sin\delta_0 = h/R$.)*

2. **Theorem 2 (Non-centrally-symmetric $C^2$ local rigidity and defect bound for $\hat h(\pm 3) = 0$):**
   There exists a universal constant $\eps_0 > 0$ such that if $\gamma$ is a $C^2$ strictly convex simple closed curve with a continuous essential invariant curve $\alpha_4$ of $4$-periodic orbits (rotation number $1/4$), normalized by translation placing the origin $O$ at its Steiner point ($\hat h(\pm 1) = 0$) and homothety so $\hat u(0) = \frac{1}{2\pi}\int_0^{2\pi} h^2\,d\psi = 1$, satisfying
   $$\|h - 1\|_{C^2} \le \eps_0 \qquad\text{and}\qquad \hat h(\pm 3) = 0,$$
   then (with $h_E = \sqrt{1 + 2\operatorname{Re}(\hat u(2) e^{2i\psi})}$ the unique centered ellipse matching $\hat u(0),\hat u(\pm 2)$) there is a constant $c > 0$ such that
   $$I_0(\mathcal{A}_4; O) \ge c\,\|h - h_E\|_{H^2}^2, \qquad \mu(\mathcal{A}_4 \setminus \mathcal{M}) \ge \frac{c}{C_{\max}}\,\|h - h_E\|_{H^2}^2,$$
   where $\mathcal{M} \subset \mathcal{A}_4$ is the set of orbits whose finite segments all locally maximize total chord length (and $C_{\max} = \sup_{\mathcal{A}_4}|p^2 S_{11} + p_1^2 S_{22} + 2pp_1 S_{12}|$). In particular, if $\mu(\mathcal{A}_4\setminus\mathcal{M})=0$ (hence under either branch (ii) or branch (i)), **$\gamma$ must be an ellipse** — with *no* central symmetry and *no* regularity beyond $C^2$.
   - **Immediate corollary ($C_k$-symmetry, odd $k \ge 5$):** Every $C_k$-symmetric $C^2$ table with any odd $k \ge 5$ (not centrally symmetric!) normalized to $\hat u(0)=1$ automatically satisfies $\hat h(\pm 1)=\hat h(\pm 2)=\hat h(\pm 3)=0$; if $\|h-1\|_{C^2}\le\eps_0$ and it satisfies branch (i) or (ii), it must be a **circle**.
   - **Note on cone relaxation:** The same proof works under $|\hat h(\pm 3)| \le \kappa \|h - h_E\|_{H^2}$ for sufficiently small $\kappa > 0$.

3. **Theorem 3 (Sharpness of $\hat h(\pm 3)=0$: exact $m=3$ failure of $I_0$, analytic $D_3$-symmetric example, and $O(\eps^2)$ Hopf no-go theorem):**
   - For any smooth family $h_\eps(\psi) = 1 + \eps\sum_{m\ge 1,\,m\not\equiv 0\,(4)}(a_m\cos m\psi + b_m\sin m\psi) + O(\eps^2)$ admitting $\alpha_4$,
     $$\lim_{\eps\to 0}\frac{I_0(\mathcal{A}_4; 0)}{\eps^2} = \pi\sum_{m\ge 1,\,m\not\equiv 0\,(4)} \lambda_m(a_m^2 + b_m^2), \qquad \lambda_m = \begin{cases} \frac{\pi}{16}(m^4 - 4m^2), & m\equiv 2\pmod 4,\\ \frac{\pi}{16}(m^4 - 4m^2) + \frac{(-1)^{(m-1)/2}}{2}m^3, & m\text{ odd}. \end{cases}$$
     Among all non-translation, non-elliptic modes ($m \ge 3,\, m\not\equiv 0\pmod 4$), **$m = 3$ is the *unique* mode with $\lambda_m < 0$**: $\lambda_3 = \frac{45\pi}{16} - \frac{27}{2} \approx -4.66427 < 0$, whereas for all $m \ge 5$ ($m\not\equiv 0\pmod 4$), $\lambda_m / m^4 \ge \lambda_5 / 5^4 = \frac{21\pi}{400} - \frac{1}{10} \approx 0.06493 > 0$.
   - **Real-analytic $D_3$-symmetric (non-centrally-symmetric) counterexample to sufficiency of $I_0 \le 0$:** By the Implicit Function Theorem in the Wiener Banach space $\mathcal{W}_\sigma = \{\sum_{k\ge 1} c_{12k}\cos(12k\psi) : \sum |c_{12k}|e^{12k\sigma}<\infty\}$, for all sufficiently small $\eps > 0$ there exists a unique $\eta_\eps\in\mathcal{W}_\sigma$ such that $h_\eps(\psi) = 1 + \eps\cos(3\psi) + \eps^4\eta_\eps(\psi)$ bounds a real-analytic, $D_3$-symmetric, strictly convex billiard table with an **exact** real-analytic $4$-periodic invariant curve $\alpha_4$, on which
     $$\sup_{O\in\mathbb{R}^2} I_0(\mathcal{A}_4; O) = I_0(\mathcal{A}_4; 0) = \pi\left(\frac{45\pi}{16}-\frac{27}{2}\right)\eps^2 + O(\eps^4) \approx -14.65324\,\eps^2 < 0.$$
     *(This table does **not** violate the conjecture itself: inside $\mathcal{A}_4$, the $q=6$ resonance splits by $\Delta L_6 = 9\eps^2 + O(\eps^4)$ with an elliptic $6$-periodic orbit at $\psi_0 = \pi/6$ having $\operatorname{tr}(DT^6) - 2 < 0$, violating branch (ii) and hence branch (i).)*
   - **No-go theorem for all $O(\eps^2)$ weighted Hopf second-variation inequalities on $\mathcal{A}_4$:** For $h_\eps(\psi) = 1 + \eps\cos(3\psi)$, the explicit real-analytic map $\Phi_\eps(\theta,\delta_0)=(\varphi(\theta,\delta_0),p(\theta,\delta_0))$ on $S^1\times[0,\pi/4]$ defined by $\psi = \theta - \eps a_1(\delta_0)\sin 3\theta$, $\delta = \delta_0 + \eps d_1(\delta_0)\cos 3\theta$, $d_1(\delta_0)=\cot\delta_0 - 3\cot(3\delta_0)$, $a_1(\delta_0)=-d_1(\delta_0)\cot(3\delta_0)$ has no poles on $[0,\pi/4]$ (first pole at $\delta_0=\pi/3$), satisfies $\det D\Phi_\eps = -\sin\delta_0 + O(\eps^2)$ and $S_1(\varphi,\varphi_+) + S_2(\varphi_-,\varphi) = O(\eps^2\delta_0)$, and forces
     $$Q_{\mathcal{A}_4, w}(v_\eps) := \int_{\mathcal{A}_4} w(\lambda)\big(S_{11} v_\eps^2 + S_{22}(v_\eps\circ T)^2 + 2S_{12} v_\eps(v_\eps\circ T)\big)\,d\mu \le O(\eps^3)$$
     for *every* $C^1$ family of test functions $v_\eps(\varphi,p) = v_0(p) + \eps v_1(\varphi,p) + O(\eps^2)$ with $v_0,v_1\in C^1$ (and strictly negative at $O(1)$ if $v_0$ depends non-trivially on $\varphi$ on $\operatorname{supp}(w)$) and *every* nonnegative $C^1$ weight $w(\lambda)\ge 0$ (where $\lambda := \cos\delta_0 = p - \eps p_1(\theta,\delta_0) + O(\eps^2)$ is the $O(\eps^2)$-conserved first integral). Thus no weighted second-variation Hopf inequality on $\mathcal{A}_4$ can detect $m=3$ at order $O(\eps^2)$.

*(Remark on eccentricity: numerically, for the $m=3$ perturbation on an ellipse $(a,1)$ with $4\mathbb{Z}$ modes tuned to preserve $\alpha_4$, $I_0/\eps^2$ turns from negative to positive above $a_c \approx 1.5$–$1.6$; see Table 4.)*

---

## 2. Coordinates and Proof of Theorem 1

### 2.1 Setup
Let $\gamma = \partial\Omega$ be a positively oriented $C^2$ simple closed curve with everywhere positive curvature $\kappa > 0$. Parameterizing by outer unit normal angle $\psi \in \mathbb{R}/2\pi\mathbb{Z}$, write $n(\psi) = (\cos\psi,\sin\psi)$ and $t(\psi) = (-\sin\psi,\cos\psi) = n'(\psi)$. Fix an origin $O \in \mathrm{int}(\Omega)$ and let $h(\psi) = \langle \gamma(\psi), n(\psi)\rangle > 0$ be the support function. Since $\gamma \in C^2$ with $\kappa>0$, the Gauss map is a $C^1$ diffeomorphism, $h'(\psi) = \langle\gamma(\psi), t(\psi)\rangle \in C^1$, and $h''(\psi) = \rho(\psi) - h(\psi) \in C^0$, where $\rho(\psi) = \kappa(\psi)^{-1} > 0$ is the radius of curvature. Thus $h \in C^2(\mathbb{R}/2\pi\mathbb{Z})$ with $\rho = h + h'' > 0$, and $\gamma(\psi) = h(\psi)n(\psi) + h'(\psi)t(\psi)$, $ds = \rho(\psi)\,d\psi$.

For a chord reflecting at $\gamma(\psi)$ with angle $\delta \in (0,\pi)$ from the positive tangent $t(\psi)$, the incoming and outgoing chord outward-normal angles are $\varphi = \psi - \delta$ and $\varphi_1 = \psi + \delta$, so $\psi = (\varphi_1+\varphi)/2$ and $\delta = (\varphi_1-\varphi)/2$. The signed distances from $O$ to the incoming and outgoing lines are
$$p = \langle\gamma(\psi), n(\varphi)\rangle = h(\psi)\cos\delta - h'(\psi)\sin\delta, \qquad p_1 = \langle\gamma(\psi), n(\varphi_1)\rangle = h(\psi)\cos\delta + h'(\psi)\sin\delta.$$
The non-standard generating function $S(\varphi,\varphi_1) := 2h(\psi)\sin\delta$ is $C^2$ on $\{0 < \varphi_1 - \varphi < 2\pi\}$ and satisfies (using $\partial_\varphi = \frac{1}{2}(\partial_\psi - \partial_\delta)$, $\partial_{\varphi_1} = \frac{1}{2}(\partial_\psi + \partial_\delta)$):
$$S_1 = -p, \quad S_2 = p_1, \quad S_{11} = \tfrac{1}{2}(h''-h)\sin\delta - h'\cos\delta, \quad S_{22} = \tfrac{1}{2}(h''-h)\sin\delta + h'\cos\delta, \quad S_{12} = \tfrac{1}{2}\rho(\psi)\sin\delta > 0.$$
The invariant Liouville area measure is $d\mu = \rho(\psi)\sin\delta\,d\psi\,d\delta = \sin\delta\,ds\,d\delta = ds\,dr = dp\,d\varphi$, where $r = -\cos\delta \in (-1,1)$.

For the standard chord-length generating function $L(s,s_1) = |\gamma(s_1) - \gamma(s)| =: \ell > 0$ (defined on $0 < s_1 - s < \mathrm{per}(\gamma)$), we have
$$L_1 = -\cos\delta = r, \qquad L_2 = \cos\delta_1 = -r_1, \qquad L_{12} = \frac{\sin\delta\sin\delta_1}{\ell} > 0,$$
$$L_{11} = \frac{\sin^2\delta}{\ell} - \frac{\sin\delta}{\rho(s)}, \qquad L_{22} = \frac{\sin^2\delta_1}{\ell} - \frac{\sin\delta_1}{\rho(s_1)}.$$
*(Notice that $S$ and $L$ both satisfy positive mixed partial derivatives $S_{12} > 0$, $L_{12} > 0$, and $T$ is a $C^1$ exact area-preserving twist map.)*

### 2.2 Proof of Branch (i) $\Rightarrow$ Branch (ii) (Weierstrass Calibration)
By Birkhoff's theorem for $C^1$ exact area-preserving twist maps, every continuous essential invariant curve $\Gamma$ in $\mathcal{A}$ is a Lipschitz graph $r = f(s)$ with $f: \mathbb{R} \to (-1,1)$ periodic of period $\mathrm{per}(\gamma)$ and projected dynamics $s \mapsto g(s)$ a bi-Lipschitz orientation-preserving circle homeomorphism. Define the $C^1$ primitive $F(s) := \int_0^s f(t)\,dt$ on the universal cover $\mathbb{R}$. Along $\Gamma$, $L_1(s,g(s)) = f(s)$ and $L_2(s,g(s)) = -f(g(s))$, so the Lipschitz function $s \mapsto L(s,g(s)) + F(g(s)) - F(s)$ has derivative $0$ a.e. and is therefore a constant $c$. Set $W(s,s_1) := L(s,s_1) + F(s_1) - F(s) - c$. For fixed $s$ and any $s_1 \in (s, s+\mathrm{per}(\gamma))$,
$$\frac{\partial W}{\partial s_1}(s,s_1) = L_2(s,s_1) + f(s_1) = L_2(s,s_1) - L_2(g^{-1}(s_1), s_1).$$
Since $L_{12} > 0$, we have $\partial_{s_1} W > 0$ for $s_1 < g(s)$ and $\partial_{s_1} W < 0$ for $s_1 > g(s)$. Hence $W(s,s_1) \le W(s,g(s)) = 0$ with strict inequality for $s_1 \neq g(s)$. Summing over any finite orbit segment $(s_0,\dots,s_N)$ on $\Gamma$ and any competitor $(s_0',\dots,s_N')$ with $s_0'=s_0$, $s_N'=s_N$ and $0 < s_{n+1}'-s_n' < \mathrm{per}(\gamma)$ gives $\sum_{n=0}^{N-1} L(s_n',s_{n+1}') \le \sum_{n=0}^{N-1} L(s_n,s_{n+1})$ strictly unless $s_n'=s_n$ for all $n$. Since $\mathcal{A}$ is foliated by such curves, branch (ii) follows. $\square$

### 2.3 Proof of $L$-Maximality $\Rightarrow$ $S$-Slope $\omega \in L^\infty$ $\Rightarrow$ $I_0(\mathcal{A};O) \le 0$
*(Self-contained version of the Bialy–Tsodikovich Theorems 1.1–1.2 and Bialy–Mironov Theorem 5.1, with zero symmetry assumption.)*

**Step 1 (Positive $L$-Jacobi field).** Let $\mathcal{M} \subset \mathcal{A}$ be the $T$-invariant Borel set of points whose bi-infinite orbit $\{T^k x\}_{k\in\mathbb{Z}}$ satisfies $\delta^2\mathcal{L}(v) \le 0$ on every finite segment $[-M,M]$ with $v_{-M}=v_M=0$. Fix $x \in \mathcal{M}$, and put $a_k = L_{22}(s_{k-1},s_k) + L_{11}(s_k,s_{k+1})$ and $b_k = L_{12}(s_k,s_{k+1}) > 0$. For each $M \ge 1$, the symmetric tridiagonal matrix $A_M$ on $\{-M+1,\dots,M-1\}$ with diagonal $a_k$ and positive off-diagonal $b_k$ is negative semidefinite. In fact, $A_M$ is *strictly* negative definite: if its largest eigenvalue were $0$, then since $A_M$ is irreducible with positive off-diagonals, Perron–Frobenius (applied to $A_M + \lambda I$ for large $\lambda$) gives an eigenvector $u > 0$ on $\{-M+1,\dots,M-1\}$; extending by $0$ and testing $A_{M+1}$ on $u + t e_M$ yields $\langle A_{M+1}(u+te_M), u+te_M\rangle = 2t b_{M-1} u_{M-1} + t^2 a_M > 0$ for small $t > 0$, contradicting $x\in\mathcal{M}$. In particular, $a_k < 0$ for all $k\in\mathbb{Z}$.

For each $M \ge 1$, let $(u_k^{(M)})_{k\ge -M}$ solve the $L$-Jacobi equation $b_{k-1}u_{k-1} + a_k u_k + b_k u_{k+1} = 0$ with $u_{-M}^{(M)}=0$, $u_{-M+1}^{(M)}=1$. Then $u_k^{(M)} > 0$ for all $-M+1 \le k \le M$: if $j$ were the first index in $\{-M+2,\dots,M\}$ with $u_j^{(M)} \le 0$, then $w := u^{(M)}\mathbf{1}_{[-M+1,j-1]}$ satisfies $\langle A_M w, w\rangle = -b_{j-1} u_{j-1}^{(M)} u_j^{(M)} \ge 0$, contradicting strict negative definiteness of $A_M$. Set $r_k^{(M)} := u_{k+1}^{(M)}/u_k^{(M)} > 0$. The discrete Wronskian $W_k = b_k(u_k^{(M)}u_{k+1}^{(M+1)} - u_{k+1}^{(M)}u_k^{(M+1)})$ is independent of $k$ and equals $W_{-M} = -b_{-M}u_{-M}^{(M+1)} < 0$, so $r_k^{(M+1)} < r_k^{(M)}$. Since $b_k r_k^{(M)} + b_{k-1}/r_{k-1}^{(M)} = -a_k$ with all terms positive, we obtain
$$\frac{b_k}{-a_{k+1}} < r_k^{(M)} < \frac{-a_k}{b_k}.$$
Hence $r_k^+(x) := \lim_{M\to\infty} r_k^{(M)}(x) \in [\frac{b_k}{-a_{k+1}}, \frac{-a_k}{b_k}]$ exists, is strictly positive, Borel measurable, and shift-covariant ($r_k^+(x) = r_0^+(T^k x)$). Defining $u_0^+ = 1$ and $u_{k+1}^+/u_k^+ = r_k^+$ yields a strictly positive $L$-Jacobi field $(u_k^+)_{k\in\mathbb{Z}}$.

**Step 2 (One-line optics identity $\Rightarrow$ positive $S$-Jacobi field).** Along any chord $\gamma(s_{k+1}) - \gamma(s_k) = \ell_k t(\varphi_{k+1})$, differentiating $\langle \gamma(s_{k+1})-\gamma(s_k), n(\varphi_{k+1})\rangle = 0$ along any tangent vector $\xi_k = (ds_k, dr_k)$ to the billiard map $T$ (with $dT(\xi_k)=\xi_{k+1}$ and $d\Phi(\xi_k)=(d\varphi_k, dp_k)$) yields, using $\langle t(s_k), n(\varphi_{k+1})\rangle = \sin\delta_k$ and $\langle t(s_{k+1}), n(\varphi_{k+1})\rangle = -\sin\delta_{k+1}$:
$$\ell_k\, d\varphi_{k+1} = \sin\delta_k\, ds_k + \sin\delta_{k+1}\, ds_{k+1}.$$
Applying this to the tangent vector generated by $ds_k = u_k^+ > 0$ (where $dr_k = L_{11}(s_k,s_{k+1})u_k^+ + L_{12}(s_k,s_{k+1})u_{k+1}^+$ satisfies $dT(\xi_k)=\xi_{k+1}$ precisely because $u^+$ solves the $L$-Jacobi equation) gives $d\varphi_k > 0$ for all $k\in\mathbb{Z}$, with Borel measurable shift-covariant ratio
$$\rho_0^+(x) := \frac{d\varphi_1}{d\varphi_0} = \frac{\ell_{-1}}{\ell_0}\cdot\frac{\sin\delta_0 + \sin\delta_1\, r_0^+(x)}{\sin\delta_{-1}/r_{-1}^+(x) + \sin\delta_0} > 0.$$

**Step 3 (Bounded $S$-Riccati slope and Hopf inequality).** Differentiating $p_0 = -S_1(\varphi_0,\varphi_1)$ and $p_1 = S_2(\varphi_0,\varphi_1)$ along $d\Phi(\xi_0)$ gives
$$\omega(x) := \frac{dp_0}{d\varphi_0} = -S_{11}(\varphi_0,\varphi_1) - S_{12}(\varphi_0,\varphi_1)\rho_0^+(x) = S_{22}(\varphi_{-1},\varphi_0) + \frac{S_{12}(\varphi_{-1},\varphi_0)}{\rho_{-1}^+(x)}.$$
Since $S_{12} > 0$ and $\rho_0^+, \rho_{-1}^+ > 0$, the Borel function $\omega: \mathcal{M} \to \mathbb{R}$ satisfies the uniform bound
$$S_{22}(\varphi_{-1},\varphi_0) < \omega(x) < -S_{11}(\varphi_0,\varphi_1).$$
Because $h\in C^2$, both bounds are continuous and bounded on $\overline{\mathcal{A}}$, so $\omega \in L^\infty(\mathcal{M}, d\mu)$. Setting $A := \omega(Tx) - S_{22}(\varphi_0,\varphi_1) = S_{12}/\rho_0^+ > 0$ and $B := -(\omega(x) + S_{11}(\varphi_0,\varphi_1)) = S_{12}\rho_0^+ > 0$, we have $AB = S_{12}^2$, and AM–GM yields for all $p, p_1 \in \mathbb{R}$:
$$p_1^2 A + p^2 B \ge 2|pp_1|\sqrt{AB} = 2|pp_1|S_{12} \ge 2pp_1 S_{12} \iff p_1^2\omega(Tx) - p^2\omega(x) \ge p^2 S_{11} + p_1^2 S_{22} + 2pp_1 S_{12}.$$
Integrating over the $T$-invariant finite-measure set $\mathcal{M}$ gives
$$0 = \int_{\mathcal{M}}\big(p_1^2\omega(Tx) - p^2\omega(x)\big)\,d\mu \ge \int_{\mathcal{M}}\big(p^2 S_{11} + p_1^2 S_{22} + 2pp_1 S_{12}\big)\,d\mu.$$
Substituting $p = h\cos\delta - h'\sin\delta$, $p_1 = h\cos\delta + h'\sin\delta$, and the formulas for $S_{11}, S_{22}, S_{12}$ yields the exact pointwise identity (verified symbolically in `verify_pc007164.py`):
$$p^2 S_{11} + p_1^2 S_{22} + 2pp_1 S_{12} = 2h(\psi)\sin\delta\Big[\big(h(\psi)h''(\psi)+2h'(\psi)^2\big)\cos^2\delta - h'(\psi)^2\sin^2\delta\Big].$$
Since $d\mu = \rho(\psi)\sin\delta\,d\psi\,d\delta$, setting $\mathcal{M} = \mathcal{A}$ (or $\mathcal{A} \setminus \Delta$ for the defect bound) and integrating $\delta \in [0,\delta_0(\psi)]$ gives
$$I_0(\mathcal{A}; O) = \int_0^{2\pi} 2h\rho\Big[(hh''+2h'^2)A(\delta_0) - h'^2 B(\delta_0)\Big]\,d\psi \le C_{\max}\,\mu(\mathcal{A}\setminus\mathcal{M}),$$
where
$$A(\delta) := \int_0^\delta \sin^2 x\cos^2 x\,dx = \frac{\delta}{8} - \frac{\sin 4\delta}{32}, \qquad B(\delta) := \int_0^\delta \sin^4 x\,dx = \frac{3\delta}{8} - \frac{\sin 2\delta}{4} + \frac{\sin 4\delta}{32},$$
and $C_{\max} := \sup_{\mathcal{A}} |p^2 S_{11} + p_1^2 S_{22} + 2pp_1 S_{12}|$. (Note: Birkhoff's theorem ensures $\alpha$ is a Lipschitz graph $\delta = \delta_0(\psi)$ with values in $(0,\pi)$.)

### 2.4 Origin Dependence and Exact Complement Identity
**Origin dependence.** Translating the origin by $O \in \mathbb{R}^2$ replaces $h(\psi) \mapsto h(\psi) - \langle O, n(\psi)\rangle$, $p(\varphi) \mapsto p(\varphi) - v(\varphi)$ with $v(\varphi) := \langle O, n(\varphi)\rangle$ (note $v''' = -v'$), and $S(\varphi,\varphi_1) \mapsto S(\varphi,\varphi_1) + v'(\varphi_1) - v'(\varphi)$, since $n'(\varphi_1) - n'(\varphi) = -2\sin\delta\, n(\psi)$. Thus $S_{O,11} = S_{11} - v''' = S_{11} + v'$, $S_{O,22} = S_{22} + v_1''' = S_{22} - v_1'$, and $S_{O,12} = S_{12}$. Expanding $p_O^2 S_{O,11} + p_{O,1}^2 S_{O,22} + 2p_O p_{O,1} S_{12}$, the cubic term $v^2 v' - v_1^2 v_1'$ and the quadratic cross-term $-2(pvv' - p_1v_1v_1')$ are exact $T$-coboundaries whose integrals over the $T$-invariant finite-measure set $\mathcal{A}$ vanish identically. The remaining quadratic term in $O$ is $Q_{\mathcal{A}}(v) := \int_{\mathcal{A}}(v^2 S_{11} + v_1^2 S_{22} + 2vv_1 S_{12})\,d\mu$. When $\mathcal{M} = \mathcal{A}$ (full measure), applying the same AM–GM inequality with $v, v_1$ in place of $p, p_1$ gives $Q_{\mathcal{A}}(v) \le 0$ for all $O \in \mathbb{R}^2$, so $O \mapsto I_0(\mathcal{A}; O)$ is concave on all of $\mathbb{R}^2$.

**Exact complement identity.** Let $F[h;\delta] := 2h(h''+h)\big[(hh''+2h'^2)A(\delta) - h'^2 B(\delta)\big]$ be the $\psi$-integrand of $I_0$. For any $C^2$ function $\delta: \mathbb{R}/2\pi\mathbb{Z} \to (0,\pi/2)$ and $R > 0$, put $h = R\sin\delta$, $\tilde h = R\cos\delta$, and $u = h^2 = R^2\sin^2\delta$. Define
$$H(\delta,\delta') := \frac{\pi}{16}\delta'\sin 2\delta\big((\delta')^2\sin^2\delta - \cos^2\delta\big) - \delta'\big((\delta')^2 - 1\big)\sin 2\delta\, A(\delta).$$
Direct differentiation (verified symbolically to exact zero residual modulo $\sin^2\delta + \cos^2\delta - 1$ in `verify_pc007164.py`, Part 1) yields the pointwise identity
$$F[h;\delta] + F[\tilde h;\tfrac{\pi}{2}-\delta] - \frac{\pi}{32}\big((u'')^2 - 4(u')^2\big) = R^4 \frac{d}{d\psi} H(\delta,\delta').$$
Integrating over $\mathbb{R}/2\pi\mathbb{Z}$ proves $I_0[h;\delta] + I_0[\tilde h;\frac{\pi}{2}-\delta] = \frac{\pi}{32}\int_0^{2\pi}((u'')^2 - 4(u')^2)\,d\psi$. (If $\delta\in W^{1,\infty}$ only, approximation by smooth periodic functions extends the integral identity to $C^2$ curves with $h = R\sin\delta$.)

**Proof of Corollary.** If $\delta_0(\psi) = \arcsin(h(\psi)/R)$ and $h(\psi)^2 + h(\psi+\tau)^2 = R^2$ for some $\tau\in\mathbb{R}$, then $\tilde h(\psi) = h(\psi+\tau)$ and $\frac{\pi}{2}-\delta_0(\psi) = \delta_0(\psi+\tau)$, so $I_0[\tilde h;\frac{\pi}{2}-\delta_0] = I_0[h;\delta_0]$ by translation invariance. Hence
$$I_0(\mathcal{A};O) = \frac{\pi}{64}\int_0^{2\pi}\big((u'')^2 - 4(u')^2\big)\,d\psi = \frac{\pi^2}{32}\sum_{m\in\mathbb{Z}}(m^4 - 4m^2)|\hat u(m)|^2.$$
The condition $u(\psi)+u(\psi+\tau)=R^2$ forces $(1+e^{im\tau})\hat u(m)=0$ for all $m\neq 0$:
- If $\tau\equiv\pm\pi/2\pmod{2\pi}$, only $m\equiv 2\pmod 4$ survive (hence $h(\psi+\pi)=h(\psi)$, central symmetry), so $m^4-4m^2\ge 0$ with equality iff $\hat u(m)=0$ for $|m|\ge 6$, i.e. $u(\psi)=R^2/2 + c_2\cos(2\psi-2\theta_0)$ (ellipse, recovering Bialy–Mironov).
- If $e^{i\tau}\neq -1$ and $e^{2i\tau}\neq -1$, then $\hat u(\pm 1)=\hat u(\pm 2)=0$ automatically, so $m^4-4m^2 > 0$ for every surviving $m\neq 0$, forcing $u\equiv R^2/2$ (circle).
- If $\tau\equiv\pi\pmod{2\pi}$ and $\hat u(\pm 1)=0$, all nonzero even modes vanish (hence $\hat u(\pm 2)=0$), again forcing $u\equiv R^2/2$ (circle). $\square$

---

## 3. Proof of Theorem 2 (Non-Symmetric $C^2$ Local Rigidity for $\hat h(\pm 3) = 0$)

We use Fourier convention $f(\psi) = \sum_{m\in\mathbb{Z}}\hat f(m)e^{im\psi}$, $\|f\|_{L^2}^2 = 2\pi\sum|\hat f(m)|^2$, $\|f\|_{H^2}^2 = \|f\|_{L^2}^2 + \|f'\|_{L^2}^2 + \|f''\|_{L^2}^2$, and $\|f\|_{C^2} = \|f\|_{C^0} + \|f'\|_{C^0} + \|f''\|_{C^0}$. Note the elementary 1D Sobolev bound $\|f\|_{C^1} \le 2\|f\|_{H^2}$ on $S^1$. Throughout, $C > 0$ denotes a universal constant (independent of $h$ and $\eps_0$) that may change from line to line.

### 3.1 Ellipse Reference and 4-Term Projection Decomposition
Let $h \in C^2(\mathbb{R}/2\pi\mathbb{Z})$ satisfy $\hat h(\pm 1) = 0$, $\hat h(\pm 3) = 0$, $\hat u(0) = 1$ (where $u = h^2$), and $\|h - 1\|_{C^2} \le \eps_0$ (with $\eps_0 \le 1/20$ small enough to absorb all $C\eps_0$ terms below). Set
$$u_E(\psi) := 1 + 2\operatorname{Re}\big(\hat u(2) e^{2i\psi}\big), \qquad h_E := \sqrt{u_E}, \qquad \delta_E := \arcsin(h_E/\sqrt{2}).$$
Then $c_2 := 2|\hat u(2)| \le 5\eps_0$, $h_E$ is a centered ellipse with $u_E(\psi) + u_E(\psi+\pi/2) = 2$ ($R = \sqrt{2}$), $\|h_E - 1\|_{C^4} \le C\eps_0$, $\|\delta_E - \pi/4\|_{C^4} \le C\eps_0$, and $I_0[h_E;\delta_E]=0$. Put $w := u - u_E$, so $\hat w(0) = \hat w(\pm 2) = 0$ and $\|w\|_{C^2} \le C\eps_0$. Define the finite-average projections
$$w_{4\mathbb{Z}+2}(\psi) := \frac{1}{4}\sum_{j=0}^3 (-1)^j w(\psi + j\tfrac{\pi}{2}), \qquad w_{4\mathbb{Z}}(\psi) := \frac{1}{4}\sum_{j=0}^3 w(\psi + j\tfrac{\pi}{2}),$$
supported strictly on $\{|m|\ge 6,\, m\equiv 2\,(4)\}$ and $\{|m|\ge 4,\, m\equiv 0\,(4)\}$ respectively. Because they are 4-term averages, $\|w_{4\mathbb{Z}+2}\|_{C^2} \le \|w\|_{C^2} \le C\eps_0$ and $\|w_{4\mathbb{Z}}\|_{C^2} \le \|w\|_{C^2} \le C\eps_0$ with constant $1$.

Set $\tilde h := \sqrt{u_E + w_{4\mathbb{Z}+2}} \in C^2$, $\tilde\eta := \tilde h - h_E$ (even), and $\tilde\delta := \arcsin(\tilde h/\sqrt{2}) \in C^2$. Then $\tilde h$ is strictly positive, convex, and centrally symmetric, with $\|\tilde h - 1\|_{C^2} \le C\eps_0$ and $\tilde h(\psi)^2 + \tilde h(\psi+\pi/2)^2 = 2$. Writing $h = h_{\mathrm{even}} + h_{\mathrm{odd}}$ and $\zeta := h_{\mathrm{even}} - \tilde h$, we have
$$h = \tilde h + \zeta + h_{\mathrm{odd}}, \qquad 2 h_E\tilde\eta + \tilde\eta^2 = w_{4\mathbb{Z}+2}, \qquad 2\tilde h\zeta + \zeta^2 = w_{4\mathbb{Z}} - h_{\mathrm{odd}}^2.$$
Let $N := \|\tilde\eta\|_{H^2} + \|\zeta\|_{H^2} + \|h_{\mathrm{odd}}\|_{H^2}$. Note $\|h - h_E\|_{H^2} \le N$ and $\|\tilde\eta\|_{C^2} + \|\zeta\|_{C^2} + \|h_{\mathrm{odd}}\|_{C^2} \le C\eps_0$. Because $h_{\mathrm{odd}}$ has no modes $\pm 1, \pm 3$ and $w_{4\mathbb{Z}+2}, w_{4\mathbb{Z}}$ have no modes $0, \pm 2$:
1. $\|h_{\mathrm{odd}}\|_{H^2} \le 2\|h_{\mathrm{odd}}''\|_{L^2}$ (in fact factor $\sqrt{1 + 1/25 + 1/625} < 1.03$).
2. $\|2\tilde\eta - w_{4\mathbb{Z}+2}\|_{H^2} \le C\eps_0 \|\tilde\eta\|_{H^2}$ (using $\|fg\|_{H^2} \le C(\|f\|_{C^2}\|g\|_{H^2}+\|f\|_{H^2}\|g\|_{C^2})$), so $\|\tilde\eta\|_{H^2} \le 2\|\tilde\eta''\|_{L^2}$.
3. $\|2\zeta - w_{4\mathbb{Z}}\|_{H^2} \le \|h_{\mathrm{odd}}^2\|_{H^2} + \|2(\tilde h-1)\zeta + \zeta^2\|_{H^2} \le C\eps_0 N$, so $\|\zeta\|_{H^2} \le 2\|\zeta''\|_{L^2} + C\eps_0 N$, and also $\|2\zeta - w_{4\mathbb{Z}}\|_{H^1} \le C N^2 + C\eps_0\|\zeta\|_{H^1}$ (using $\|h_{\mathrm{odd}}^2\|_{H^1} \le C\|h_{\mathrm{odd}}\|_{C^1}\|h_{\mathrm{odd}}\|_{H^1} \le C N^2$).
4. By disjointness of Fourier supports of $w_{4\mathbb{Z}+2}$ and $w_{4\mathbb{Z}}$,
   $$\int_0^{2\pi}\tilde\eta''\zeta''\,d\psi = O(\eps_0 N^2), \qquad \int_0^{2\pi}(\tilde\delta - \delta_E)\zeta''\,d\psi = O(\eps_0 N^2).$$
   *(The second uses $\tilde\delta - \delta_E = \frac{1}{2\sqrt{2}\cos(\pi/4)} w_{4\mathbb{Z}+2} + O_{L^2}(\eps_0 N) = \frac{1}{2} w_{4\mathbb{Z}+2} + O_{L^2}(\eps_0 N)$.)*

### 3.2 Regularity and Sharp Fourier Bounds for the $4$-Periodic Curve $\alpha_4$
Since $\rho = h+h'' \in [1-2\eps_0, 1+2\eps_0]$, the exact identity
$$\int_0^{\delta_1}\rho(\phi_1+t)\sin t\,dt = h(\phi_1) - p_1 = \int_0^\delta\rho(\psi+t)\sin(\delta-t)\,dt$$
gives $\frac{1-2\eps_0}{1+2\eps_0}(1-\cos\delta) \le 1-\cos\delta_1 \le \frac{1+2\eps_0}{1-2\eps_0}(1-\cos\delta)$ for all $\delta\in(0,\pi)$. Since $\psi_4 - \psi = 2\sum_{j=0}^3 \delta_j$, every point of $\alpha_4$ (where $\psi_4 = \psi + 2\pi$) lies in $\{\delta \in [\pi/8, 3\pi/8]\}$ for $\eps_0$ small. On this region, differentiating $\langle\gamma(\psi_1)-\gamma(\psi), n(\phi_1)\rangle = 0$ yields the exact formulas (verified numerically in `verify_pc007164.py`, Part 2):
$$\frac{\partial\psi_1}{\partial\psi} = \frac{\ell - \rho(\psi)\sin\delta}{\rho(\psi_1)\sin\delta_1}, \qquad \frac{\partial\psi_1}{\partial\delta} = \frac{\ell}{\rho(\psi_1)\sin\delta_1}, \qquad \delta_1 = \psi_1 - \psi - \delta.$$
Hence $\|T - T_0\|_{C^1} \le C\eps_0$ and $\partial_\delta\psi_4 = 8 + O(\eps_0) \ge 4$. By the implicit function theorem, $\alpha_4$ is the unique graph $\delta = \delta_0(\psi)$ in $[\pi/8, 3\pi/8]$ with $\delta_0 \in C^1(\mathbb{R}/2\pi\mathbb{Z})$. Setting $g(\psi) := \psi_1(\psi) - (\psi + \pi/2)$ and decomposing $\delta_0 = \tilde\delta + \sigma + d_{\mathrm{odd}}$ ($\sigma$ even, $d_{\mathrm{odd}}$ odd), $g = g_{\mathrm{even}} + g_{\mathrm{odd}}$, the mean value theorem applied to $\psi_4(\psi,\delta_0) = \psi + 2\pi$ (relative to $h_E$, where $\delta = \delta_E$ and $g_E = 0$) and its $\psi$-derivative yield:
$$\|\sigma + d_{\mathrm{odd}}\|_{C^0} + \|g\|_{C^0} \le C N, \qquad \|\sigma + d_{\mathrm{odd}}\|_{H^1} + \|g\|_{H^1} \le C N, \qquad \|\sigma' + d_{\mathrm{odd}}'\|_{C^0} + \|g'\|_{C^0} \le C\eps_0.$$
*(Note: $\psi_4[h](\psi,\delta_E)$ depends only on $h, h'$, giving $C^0$ and $L^2$ bounds in terms of $\|h-h_E\|_{C^1}, \|h-h_E\|_{H^1} \le C N$; differentiating once involves $\rho - \rho_E$ with Jacobian $1+O(\eps_0)$, giving $H^1$ bounds in terms of $\|h-h_E\|_{H^2} \le N$ and $C^1$ bounds in terms of $\|h-h_E\|_{C^2} \le C\eps_0$.)*

Now set $\Delta h := \zeta + h_{\mathrm{odd}}$, $\Delta d := \sigma + d_{\mathrm{odd}}$, and $\psi_\perp := \psi + \pi/2$. The exact $4$-periodic orbit equations are
$$E_1(\psi) := \delta_0(\psi) + \delta_0(\psi_\perp + g(\psi)) - \tfrac{\pi}{2} - g(\psi) = 0,$$
$$E_2(\psi) := h(\psi)\cos\delta_0(\psi) + h'(\psi)\sin\delta_0(\psi) - h(\psi_\perp+g(\psi))\cos\delta_0(\psi_\perp+g(\psi)) + h'(\psi_\perp+g(\psi))\sin\delta_0(\psi_\perp+g(\psi)) = 0.$$
Notice that $(\tilde h, \tilde\delta, 0)$ satisfies $E_1 = E_2 = 0$ **identically** (since $\tilde\delta(\psi)+\tilde\delta(\psi_\perp)=\pi/2$, $\sin\tilde\delta = \tilde h/\sqrt{2}$, $\cos\tilde\delta = \tilde h(\psi_\perp)/\sqrt{2}$, and $\frac{d}{d\psi}(\tilde h^2 + \tilde h_\perp^2)=0$). Subtracting the $(\tilde h, \tilde\delta, 0)$ equations and linearizing at $(1, \pi/4, 0)$ gives:
$$\Delta d(\psi) + \Delta d(\psi_\perp) - g(\psi) = R_1(\psi),$$
$$\frac{1}{\sqrt{2}}\Big[\Delta h(\psi) + \Delta h'(\psi) - \Delta d(\psi) - \Delta h(\psi_\perp) + \Delta h'(\psi_\perp) + \Delta d(\psi_\perp)\Big] = R_2(\psi).$$
**Key $L^2$ bounds with zero derivative loss:** For any $f \in H^1(S^1)$ and $\|g\|_{C^1} \le 1/2$, Minkowski's integral inequality with Jacobian $1 + O(\eps_0)$ gives
$$\|f(\psi_\perp + g(\psi)) - f(\psi_\perp)\|_{L^2} \le 2\|g\|_{C^0}\|f'\|_{L^2}.$$
Applying this to $f = \Delta d, \Delta h, \Delta h'$ gives $\|f(\psi_\perp+g) - f(\psi_\perp)\|_{L^2} \le C N^2$ (using $\|g\|_{C^0}\le CN$ and $\|\Delta h\|_{H^2} + \|\Delta d\|_{H^1} \le CN$ — pure $C^2$, no $C^3$!). For the even $\tilde h,\tilde\delta$ shifts, Taylor expansion gives $\tilde f(\psi_\perp + g) - \tilde f(\psi_\perp) = \tilde f'(\psi_\perp) g + O(g^2 \|\tilde f''\|_{C^0})$ (for $\tilde f = \tilde\delta, \tilde h, \tilde h'$ — note for $\tilde h'$, the mean-value bound gives $|\tilde h'(\psi_\perp+g)-\tilde h'(\psi_\perp) - \tilde h''(\psi_\perp)g| \le C\eps_0 |g|$! Even better, in the even part, write $\tilde h'(\psi_\perp+g) - \tilde h'(\psi_\perp) = \big(\tilde h'(\psi_\perp+g) - \tilde h'(\psi_\perp)\big)$: since $\tilde h' = h_E' + \tilde\eta'$, the $h_E'$ part is $C^\infty$ with $\|h_E'''\|_{C^0}\le C\eps_0$, giving $h_E''(\psi_\perp)g_{\mathrm{even}} + O_{L^2}(\eps_0 N^2)$, while the $\tilde\eta'$ part is $\tilde\eta''(\psi_\perp) g + O$... wait: check $\|\tilde\eta'(\psi_\perp + g) - \tilde\eta'(\psi_\perp)\|_{L^2}$! By the same Minkowski inequality, it is $\le 2\|g\|_{C^0}\|\tilde\eta''\|_{L^2} \le C N^2$!! **EXACT — zero $\tilde\eta'''$ needed!!**).

Therefore, splitting into even and odd parts under $\psi \mapsto \psi + \pi$ (where linear terms in $(h_{\mathrm{odd}}, d_{\mathrm{odd}}, g_{\mathrm{odd}})$ drop out of the even part and vice versa!):
$$\|R_{1,\mathrm{even}}\|_{L^2} + \|R_{2,\mathrm{even}}\|_{L^2} \le C\eps_0\big(\|\zeta\|_{H^1} + \|\sigma\|_{L^2} + \|g_{\mathrm{even}}\|_{L^2}\big) + C N^2,$$
$$\|R_{1,\mathrm{odd}}\|_{L^2} + \|R_{2,\mathrm{odd}}\|_{L^2} \le C\eps_0 N.$$
Furthermore, $\sum_{j=0}^3 g(\psi_j(\psi)) = \psi_4(\psi) - \psi - 2\pi = 0$ gives $\sum_{j=0}^3 g(\psi+j\pi/2) = R_g$ with $\|R_g\|_{L^2} \le C N^2$, so $\|g_{\mathrm{even},4\mathbb{Z}}\|_{L^2} \le \frac{1}{4}\|R_g\|_{L^2} \le C N^2$ (here $4\mathbb{Z}$ includes $m=0$). Taking Fourier transforms of the even and odd parts:
- For $m\equiv 2\,(4)$ of $E_{1,\mathrm{even}}$: $-\hat g_{\mathrm{even}}(m) = \hat R_{1,\mathrm{even}}(m) \implies \|g_{\mathrm{even},4\mathbb{Z}+2}\|_{L^2} \le \|R_{1,\mathrm{even}}\|_{L^2}$. Combined with $g_{\mathrm{even},4\mathbb{Z}}$, this controls $\|g_{\mathrm{even}}\|_{L^2}$.
- For $m\equiv 0\,(4)$, $m\neq 0$, of $E_{2,\mathrm{even}}$: $\sqrt{2}\,im\,\hat\zeta(m) = \hat R_{2,\mathrm{even}}(m) \implies \|\zeta_{4\mathbb{Z}}\|_{H^1} \le C\|R_{2,\mathrm{even}}\|_{L^2}$. Combined with item (3) above (controlling all modes of $\zeta$ not in $4\mathbb{Z}\setminus\{0\}$ in $H^1$ by $C\eps_0\|\zeta\|_{H^1} + CN^2$), this controls $\|\zeta\|_{H^1}$.
- For $m\equiv 0\,(4)$ (incl. $m=0$) of $E_{1,\mathrm{even}}$: $2\hat\sigma(m) = \hat g_{\mathrm{even}}(m) + \hat R_{1,\mathrm{even}}(m)$. For $m\equiv 2\,(4)$ of $E_{2,\mathrm{even}}$: $\sqrt{2}(\hat\zeta(m)-\hat\sigma(m)) = \hat R_{2,\mathrm{even}}(m)$. Together these control $\|\sigma\|_{L^2}$.

Summing and absorbing $C\eps_0$ on the left (for $\eps_0$ small enough) yields the **key quadratic suppression estimate**:
$$\|\zeta\|_{H^1} + \|\sigma\|_{L^2} + \|g_{\mathrm{even}}\|_{L^2} \le C N^2 \le C\eps_0 N. \tag{1}$$
For the odd part, every odd $m$ has $\zeta_m = i^m \in \{i,-i\}$, $|\zeta_m - 1| = \sqrt{2}$, and $E_{2,\mathrm{odd}}$ yields
$$\hat d_{\mathrm{odd}}(m) = \big(1 - m\cot\tfrac{m\pi}{4}\big)\hat h_{\mathrm{odd}}(m) + \frac{\sqrt{2}}{\zeta_m - 1}\hat R_{2,\mathrm{odd}}(m), \quad\text{so}\quad \|d_{\mathrm{odd}} - \mathcal{L}(h_{\mathrm{odd}})\|_{L^2} \le \|R_{2,\mathrm{odd}}\|_{L^2} \le C\eps_0 N, \tag{2}$$
where $\mathcal{L}$ is the Fourier multiplier $m \mapsto 1 - m\cot(m\pi/4)$ on odd modes ($1-m$ for $m\equiv 1\,(4)$, $1+m$ for $m\equiv 3\,(4)$).

### 3.3 Coercivity of $I_0(\mathcal{A}_4; O)$
Expand $I_0[\tilde h + \zeta + h_{\mathrm{odd}};\, \tilde\delta + \sigma + d_{\mathrm{odd}}]$ around $(\tilde h, \tilde\delta)$:
1. **Base term:** Since $\tilde h^2 + \tilde h_\perp^2 = 2$ and $\tilde\delta = \arcsin(\tilde h/\sqrt{2})$, the Corollary to Theorem 1 gives
   $$I_0[\tilde h;\tilde\delta] = \frac{\pi}{64}\int_0^{2\pi}\big((w_{4\mathbb{Z}+2}'')^2 - 4(w_{4\mathbb{Z}+2}')^2\big)\,d\psi = \frac{\pi^2}{32}\sum_{|m|\ge 6,\,m\equiv 2\,(4)}(m^4-4m^2)|\hat w(m)|^2 \ge \frac{\pi}{72}\|w_{4\mathbb{Z}+2}''\|_{L^2}^2,$$
   since $1 - 4/m^2 \ge 8/9$ for $|m|\ge 6$. Using item (2) of §3.1, $\|w_{4\mathbb{Z}+2}''\|_{L^2} \ge 2\|\tilde\eta''\|_{L^2} - C\eps_0\|\tilde\eta\|_{H^2}$, hence
   $$I_0[\tilde h;\tilde\delta] \ge \left(\frac{\pi}{18} - C\eps_0\right)\|\tilde\eta''\|_{L^2}^2.$$
2. **First variation:** By exact parity $\psi\mapsto\psi+\pi$, $DI_0(\tilde h,\tilde\delta)[h_{\mathrm{odd}}, d_{\mathrm{odd}}] = 0$. For $(\zeta,\sigma)$, split $\tilde h = h_E + \tilde\eta$:
   - On the $C^\infty$ ellipse $h_E$, $DI_0(1,\pi/4) = 0$ and $\|h_E - 1\|_{C^4} \le C\eps_0$, so integrating by parts twice to remove derivatives from $\zeta$ gives $|DI_0(h_E,\delta_E)[\zeta,\sigma]| \le C\eps_0(\|\zeta\|_{L^2}+\|\sigma\|_{L^2}) \le C\eps_0 N^2$ by (1).
   - For $(DI_0(\tilde h,\tilde\delta) - DI_0(h_E,\delta_E))[\zeta,\sigma]$, expand around $(1,\pi/4)$: every term is at least bilinear in $(\tilde\eta,\tilde\eta',\tilde\eta'',\tilde\delta-\delta_E)$ and $(\zeta,\zeta',\zeta'',\sigma)$. Terms containing $\sigma,\zeta,\zeta'$ are $O(N\|\zeta\|_{H^1}+N\|\sigma\|_{L^2}) = O(\eps_0 N^2)$ by (1); the term $\frac{3\pi}{16}\int_0^{2\pi}\tilde\eta\zeta''\,d\psi = -\frac{3\pi}{16}\int_0^{2\pi}\tilde\eta'\zeta'\,d\psi$ is likewise $O(\eps_0 N^2)$ by (1); terms containing an extra factor of $(h_E-1)$ or $(\delta_E-\pi/4)$ are $O(\eps_0 N^2)$ since $\|h_E-1\|_{C^2}+\|\delta_E-\pi/4\|_{C^0}\le C\eps_0$; the remaining $O(1)$ bilinear terms are $\frac{\pi}{8}\int_0^{2\pi}\tilde\eta''\zeta''\,d\psi$ and $\frac{1}{2}\int_0^{2\pi}(\tilde\delta-\delta_E)\zeta''\,d\psi$, both of which are $O(\eps_0 N^2)$ by item (4) of §3.1. All cubic-and-higher terms contain at least one $C^0$-small factor $O(\eps_0)$ and two $L^2$-factors $O(N)$, hence are $O(\eps_0 N^2)$.
   Thus $|DI_0(\tilde h,\tilde\delta)[\zeta,\sigma]| \le C\eps_0 N^2$.
3. **Second variation:** Again by exact parity, the $(\zeta,\sigma)$–$(h_{\mathrm{odd}},d_{\mathrm{odd}})$ cross-term vanishes. Since $\|\tilde h - 1\|_{C^2} + \|\tilde\delta - \pi/4\|_{C^0} \le C\eps_0$, the second variation reduces (up to $O(\eps_0 N^2)$) to the circle quadratic form
   $$T_2^{(0)}[f, q] := \int_0^{2\pi}\left[\frac{\pi}{16}(f'')^2 + \left(\frac{1}{2} - \frac{\pi}{4}\right)(f')^2 + \frac{1}{2} q\,f''\right]\,d\psi.$$
   - For $(\zeta,\sigma)$: by (1), $\|\zeta'\|_{L^2}^2 + |\int \sigma\zeta''| \le C\eps_0 N^2$, so $T_2^{(0)}[\zeta,\sigma] \ge \frac{\pi}{16}\|\zeta''\|_{L^2}^2 - C\eps_0 N^2$.
   - For $(h_{\mathrm{odd}}, d_{\mathrm{odd}})$: substituting (2) gives $T_2^{(0)}[h_{\mathrm{odd}}, d_{\mathrm{odd}}] \ge T_2^{(0)}[h_{\mathrm{odd}}, \mathcal{L}(h_{\mathrm{odd}})] - C\eps_0 N^2$. By Parseval, since $\hat h_{\mathrm{odd}}(m) = 0$ for $|m| < 5$,
     $$T_2^{(0)}[h_{\mathrm{odd}}, \mathcal{L}(h_{\mathrm{odd}})] = 2\pi \sum_{\substack{|m|\ge 5 \\ m\text{ odd}}} \lambda_m |\hat h_{\mathrm{odd}}(m)|^2, \qquad \lambda_m = \frac{\pi}{16}(m^4 - 4m^2) + \frac{(-1)^{(m-1)/2}}{2} m^3.$$
     For every odd $m \ge 5$, $\frac{\lambda_m}{m^4} \ge \frac{\pi}{16} - \frac{\pi}{4m^2} - \frac{1}{2m}$, which is strictly increasing in $m$ and equals $c_0 := \frac{21\pi}{400} - \frac{1}{10} \approx 0.0649336 > 0$ at $m = 5$. Thus $T_2^{(0)}[h_{\mathrm{odd}}, \mathcal{L}(h_{\mathrm{odd}})] \ge c_0\|h_{\mathrm{odd}}''\|_{L^2}^2$.
4. **Cubic and higher remainder:** Every term in $F[h;\delta_0]$ is a degree-$4$ polynomial in $(h,h',h'')$ times $A(\delta_0)$ or $B(\delta_0)$. In the Taylor remainder of order $\ge 3$ around $(\tilde h,\tilde\delta)$, every product has at least one factor bounded in $C^0$ by $C\eps_0$ and at least two factors bounded in $L^2$ by $CN$, so the remainder is $O(\eps_0 N^2)$. *(Note: terms with $\ge 3$ factors of $\Delta d$ carry a coefficient from $2\tilde h\tilde\rho[(\tilde h\tilde h''+2\tilde h'^2)A^{(r)} - \tilde h'^2 B^{(r)}] = O(\eps_0)$, hence are $O(\eps_0^2 N^2)$.)*

Combining (1)–(4) and using $N^2 \le C(\|\tilde\eta''\|_{L^2}^2 + \|\zeta''\|_{L^2}^2 + \|h_{\mathrm{odd}}''\|_{L^2}^2)$ (from items (1)–(3) of §3.1 for $\eps_0$ small) and $c_0 < \frac{\pi}{18} < \frac{\pi}{16}$:
$$I_0(\mathcal{A}_4; O) \ge (c_0 - C\eps_0)\big(\|\tilde\eta''\|_{L^2}^2 + \|\zeta''\|_{L^2}^2 + \|h_{\mathrm{odd}}''\|_{L^2}^2\big) \ge c\,\|h - h_E\|_{H^2}^2$$
for $\eps_0 > 0$ sufficiently small. Combining with Theorem 1 gives $\mu(\mathcal{A}_4\setminus\mathcal{M}) \ge (c/C_{\max})\|h - h_E\|_{H^2}^2$. Under branch (i) or (ii), $\mu(\mathcal{A}_4\setminus\mathcal{M})=0$, forcing $h \equiv h_E$ (ellipse). For any $C_k$-symmetric table with odd $k \ge 5$ centered at the rotation center, $\hat h(\pm 1)=\hat h(\pm 2)=\hat h(\pm 3)=0$, so $h_E \equiv 1$ (circle). $\square$

---

## 4. Proof of Theorem 3 (The $m=3$ Obstruction and $O(\eps^2)$ No-Go Theorem)

### 4.1 Exact $O(\eps^2)$ Expansion of $I_0(\mathcal{A}_4; 0)$
For any smooth family $h_\eps(\psi) = 1 + \eps f(\psi) + O(\eps^2)$ with $f(\psi) = \sum_{m\not\equiv 0\,(4)}(a_m\cos m\psi + b_m\sin m\psi)$ admitting $\alpha_4$, equation (2) gives $d_0 = \frac{\pi}{4} + \eps\mathcal{L}(f) + O(\eps^2)$ with multiplier $m \mapsto 1 - m\cot(m\pi/4)$ on $m\not\equiv 0\,(4)$ (equal to $1$ for $m\equiv 2\,(4)$, $1-m$ for $m\equiv 1\,(4)$, $1+m$ for $m\equiv 3\,(4)$). Expanding $I_0(\mathcal{A}_4;0)$ to $O(\eps^2)$ yields $T_2^{(0)}[f, \mathcal{L}(f)] = \pi\sum_{m\ge 1,\,m\not\equiv 0\,(4)}\lambda_m(a_m^2+b_m^2)$, with
- $\lambda_m = \frac{\pi}{16}(m^4 - 4m^2)$ for $m\equiv 2\,(4)$ ($\lambda_2 = 0$; $\lambda_m > 0$ for $m\ge 6$),
- $\lambda_m = \frac{\pi}{16}(m^4 - 4m^2) + \frac{(-1)^{(m-1)/2}}{2}m^3$ for $m$ odd ($\lambda_1 = \frac{1}{2}-\frac{3\pi}{16} \approx -0.08905$; $\lambda_3 = \frac{45\pi}{16}-\frac{27}{2} \approx -4.66427 < 0$; $\lambda_m > 0$ for all $m \ge 5$).

### 4.2 Real-Analytic $D_3$-Symmetric Table with Exact $\alpha_4$ and $\sup_{O\in\mathbb{R}^2} I_0(\mathcal{A}_4; O) < 0$
For $\sigma > 0$, let $\mathcal{W}_\sigma = \{\eta(\psi) = \sum_{k=1}^\infty c_{12k}\cos(12k\psi) : \|\eta\|_\sigma := \sum_{k=1}^\infty |c_{12k}| e^{12k\sigma} < \infty\}$. Consider $h_{\eps,\eta}(\psi) := 1 + \eps\cos(3\psi) + \eps^4\eta(\psi)$ for small $|\eps|$ and $\eta\in\bar B_R(\mathcal{W}_\sigma)$. For small $\eps$, $\sigma$ fixed small enough (e.g. $\sigma = 0.05$), the equation $\psi_4(\psi,\delta_0)=\psi+2\pi$ has a unique real-analytic solution $\delta_0(\psi) = \pi/4 + O(\eps)$ extending holomorphically to $|\operatorname{Im}\psi| < 2\sigma$, defining a real-analytic circle diffeomorphism $\psi_1(\psi) = \psi + \pi/2 + O(\eps)$ with $\psi_1^4(\psi)=\psi+2\pi$, $\psi_1(\psi+2\pi/3)=\psi_1(\psi)+2\pi/3$, and reflection symmetry. Set
$$\theta(\psi) := \frac{1}{4}\sum_{j=0}^3 \big(\psi_j(\psi) - j\tfrac{\pi}{2}\big).$$
Then $\theta(\psi_1(\psi)) = \theta(\psi) + \pi/2$, $\theta(\psi+2\pi/3) = \theta(\psi)+2\pi/3$, and $\theta(-\psi)=-\theta(\psi)$. The perimeter $\tilde L_4(\theta) := L_4(\theta^{-1}(\theta))$ is even, $\pi/2$-periodic, and $2\pi/3$-periodic, hence $\pi/6$-periodic (purely cosine modes $12k$). At $\eta = 0$, replacing $\cos(3\psi)$ by $\operatorname{Re}(e^{i\alpha} e^{3i\psi})$ shows by equivariance under $\psi \mapsto \psi - \alpha/3$ that the coefficient of $\eps^r$ in $\tilde L_4(\theta)$ can contain only frequencies $|m|\le 3r$, so every mode $12k$ ($k\ge 1$) satisfies $3r \ge 12k \Rightarrow r \ge 4k$ (in particular $r \ge 4$). Thus $G(\eps,\eta) := \eps^{-4}(\tilde L_4(\theta) - \overline{\tilde L_4})$ is a real-analytic map from $(-\eps_*, \eps_*) \times B_R(\mathcal{W}_\sigma)$ into $\mathcal{W}_\sigma$, with $G(0,\eta) = 4\sqrt{2}\,\eta + \Phi_0$ (since at $\eps=0$, $\delta L_4 = \sqrt{2}\sum_{j=0}^3 \eta(\psi+j\pi/2) = 4\sqrt{2}\,\eta(\psi)$ on $\mathcal{W}_\sigma$). Because $D_\eta G(0,0) = 4\sqrt{2}\,\mathrm{Id}$ is invertible, the Banach-space Implicit Function Theorem yields, for all sufficiently small $\eps > 0$, a unique $\eta_\eps \in \mathcal{W}_\sigma$ with $L_4(\psi) \equiv \bar L_4$ constant.

Constant perimeter implies $\alpha_4$ is a genuine invariant curve of $4$-periodic orbits: differentiating $L_4(\psi) = \sum_{j=0}^3 L(s_j(\psi), s_{j+1}(\psi))$ gives $0 = (\cos\delta_4(\psi) - \cos\delta_0(\psi))\rho(\psi)$, hence $\delta_4(\psi) = \delta_0(\psi)$. (Numerically, Table 2 shows that the $q=6$ resonance inside $\mathcal{A}_4$ splits by $\Delta L_6 = 9\eps^2 + O(\eps^4)$ with an elliptic $6$-periodic orbit having $\operatorname{tr}(DT^6)-2 < 0$ at $\psi_0=\pi/6$, violating branch (ii) and hence branch (i); no analytic derivation of the $q=6$ splitting is claimed here.) On this table:
- By §2.4 and $D_3$-symmetry, the linear term in $O$ vanishes and the quadratic form is $|O|^2 Q_{\mathcal{A}_4}(\cos\varphi)$. On the unit circle, $Q_{\mathcal{A}_4}(\cos\varphi) = -2\pi(\frac{3\pi}{32}-\frac{1}{4}) = \frac{\pi}{2} - \frac{3\pi^2}{16} \approx -0.279754 < 0$, so for small $\eps > 0$, $Q_{\mathcal{A}_4}(\cos\varphi) < -1/4 < 0$.
- Therefore, for **every** $O \in \mathbb{R}^2$,
  $$I_0(\mathcal{A}_4; O) = I_0(\mathcal{A}_4; 0) + |O|^2 Q_{\mathcal{A}_4}(\cos\varphi) \le I_0(\mathcal{A}_4; 0) = \pi\left(\frac{45\pi}{16}-\frac{27}{2}\right)\eps^2 + O(\eps^4) \approx -14.65324\,\eps^2 < 0.$$

### 4.3 $O(\eps^2)$ No-Go Theorem for All Weighted Hopf Second-Variation Inequalities
For $h_\eps(\psi) = 1 + \eps\cos(3\psi)$ (or $h_\eps$ from §4.2, identical up to $O(\eps^4)$), define on $S^1 \times [0,\pi/4]$:
$$d_1(\delta_0) := \cot\delta_0 - 3\cot(3\delta_0) = \frac{8\tan\delta_0}{3-\tan^2\delta_0}, \qquad a_1(\delta_0) := -d_1(\delta_0)\cot(3\delta_0),$$
$$\psi = \theta - \eps a_1(\delta_0)\sin 3\theta, \quad \delta = \delta_0 + \eps d_1(\delta_0)\cos 3\theta, \quad \varphi(\theta,\delta_0) = \psi - \delta, \quad p(\theta,\delta_0) = h_\eps(\psi)\cos\delta - h_\eps'(\psi)\sin\delta.$$
Both $d_1$ and $a_1$ are real-analytic on $[0,\pi/4]$ ($d_1 = \frac{8}{3}\delta_0 + O(\delta_0^3)$ and $a_1 = -\frac{8}{9} + O(\delta_0^2)$ near $\delta_0=0$; first pole at $\delta_0 = \pi/3$). Writing $\varphi_{\pm 1} := \varphi(\theta\pm 2\delta_0,\delta_0)$ and $x = \Phi_\eps(\theta,\delta_0)$, note first that since $a_1\sin 3\delta_0 + d_1\cos 3\delta_0 = 0$, the outgoing angle $\varphi_1^{\mathrm{true}} := \psi(\theta,\delta_0) + \delta(\theta,\delta_0)$ equals $\varphi_1 = \varphi(\theta+2\delta_0,\delta_0)$ **identically** (so $S_{11}(\varphi,\varphi_1^{\mathrm{true}}) = S_{11}(\varphi,\varphi_1)$). Direct calculation further gives:
1. $E_\eps(\theta,\delta_0) := S_1(\varphi,\varphi_1) + S_2(\varphi_{-1},\varphi) = O(\eps^2\delta_0)$ uniformly on $S^1\times[0,\pi/4]$.
2. Setting $u := \partial_\theta\varphi = 1 + O(\eps)$ and $r(\theta,\delta_0) := u(\theta+2\delta_0,\delta_0)/u(\theta,\delta_0) = 1 + O(\eps)$, differentiating $E_\eps$ in $\theta$ yields $S_{22}(\varphi_{-1},\varphi) + S_{11}(\varphi,\varphi_1) + S_{12}(\varphi,\varphi_1)r + S_{12}(\varphi_{-1},\varphi)/r_{-1} = (\partial_\theta E_\eps)/u = O(\eps^2\delta_0)$.
3. The Jacobian of $\Phi_\eps(\theta,\delta_0) = (\varphi, p)$ satisfies $\det D\Phi_\eps = -\sin\delta_0 + O(\eps^2)$ (the $O(\eps)$ coefficient vanishes identically, verified symbolically!), so $d\mu = (\sin\delta_0 + O(\eps^2))\,d\theta\,d\delta_0$, and $\Phi_\eps^{-1}\circ T\circ \Phi_\eps(\theta,\delta_0) = (\theta + 2\delta_0, \delta_0) + O(\eps^2\delta_0)$ (since both maps agree at $\eps=0$ and reduce to the identity at $\delta_0=0$).
4. The function $\lambda(\varphi,p) := \cos\delta_0(\Phi_\eps^{-1}(\varphi,p)) = p - \eps p_1(\theta,\delta_0) + O(\eps^2)$, where $p_1 = 3\sin\delta_0(\cot 3\delta_0\cos 3\theta + \sin 3\theta)$, satisfies $\lambda\circ T = \lambda + O(\eps^2)$ (with $\lambda\circ T - \lambda = O(\eps^2\delta_0)$), and $\alpha_4$ lies at $\delta_0 = \pi/4 + O(\eps^2)$.

Now let $w \in C^1$, $w \ge 0$, and let $v_\eps(\varphi,p) = v_0(p) + \eps v_1(\varphi,p) + O(\eps^2)$ with $v_0, v_1 \in C^1$. (If the leading term $v_0(\varphi,p)$ depends non-trivially on $\varphi$ on $\operatorname{supp}(w)$, the $O(1)$ term of $Q_{\mathcal{A}_4,w}(v_\eps)$ is $-\frac{1}{2}\int_{\mathcal{A}_4} w(\cos\delta_0)\sin\delta_0\,(v_0(\varphi+2\delta_0,\cos\delta_0)-v_0(\varphi,\cos\delta_0))^2\,d\mu < 0$ strictly, since $\delta_0/\pi$ is irrational a.e.) Using the exact algebraic identity
$$S_{11}(x) v^2 + S_{22}(x) v_1^2 + 2 S_{12}(x) v v_1 = \big(S_{11}(x) + S_{12}(x)r(x)\big)v^2 + \left(S_{22}(x) + \frac{S_{12}(x)}{r(x)}\right)v_1^2 - S_{12}(x)\left(\sqrt{r(x)}\,v - \frac{v_1}{\sqrt{r(x)}}\right)^2$$
(with $v = v_\eps(x)$ and $v_1 = v_\eps(Tx)$), observe that $S_{22} + S_{12}/r = h_\eps''\sin\delta + h_\eps'\cos\delta + S_{12}(1/r - 1) = O(\eps)$ uniformly, and its partial derivatives in $(\psi,\delta)$ are $O(\eps)$ while $\partial_r(S_{22}+S_{12}/r) = -S_{12}/r^2 = O(1)$. Since $w(\lambda(x)) - w(\lambda(Tx)) = O(\eps^2)$, replacing $w(\lambda(x))$ by $w(\lambda(Tx))$ in the second term introduces only $O(\eps^2)\cdot O(\eps) = O(\eps^3)$. Shifting $Tx \mapsto x$ by $T$-invariance of $\mathcal{A}_4$ and $d\mu$ then yields the coefficient $\big(S_{22}(T^{-1}x) + S_{12}(T^{-1}x)/r(T^{-1}x)\big) v_\eps(x)^2$. Writing $(\theta_p,\delta_p) := \Phi_\eps^{-1}(T^{-1}x) = (\theta - 2\delta_0, \delta_0) + O(\eps^2\delta_0)$, since $\varphi_1^{\mathrm{true}}(T^{-1}x) = \varphi(x)$ identically we have $\varphi^{\mathrm{true}}(T^{-1}x) - \varphi_{-1}(x) = O(\eps^2\delta_0)$, hence $(\psi(T^{-1}x),\delta(T^{-1}x)) - (\psi_-,\delta_-) = O(\eps^2\delta_0)$, and since $\nabla u = O(\eps)$ we have $r(T^{-1}x) - r_{-1}(x) = O(\eps^3\delta_0)$. Therefore,
$$\left(S_{22}(T^{-1}x) + \frac{S_{12}(T^{-1}x)}{r(T^{-1}x)}\right) - \left(S_{22}(\varphi_{-1},\varphi) + \frac{S_{12}(\varphi_{-1},\varphi)}{r_{-1}(x)}\right) = O(\eps)\cdot O(\eps^2\delta_0) + O(1)\cdot O(\eps^3\delta_0) = O(\eps^3)$$
uniformly. Substituting (2), changing variables to $(\theta,\delta_0)$ via (3) (noting the $O(\eps^2)$ boundary strip $\delta_0 = \pi/4 + O(\eps^2)$ contributes $O(\eps^4)$ to the $\partial_\theta E_\eps$ integral because $\partial_\theta E_\eps = O(\eps^2)$), and noting $w(\lambda) = w(\cos\delta_0) + O(\eps)$, we obtain
$$Q_{\mathcal{A}_4,w}(v_\eps) = \int_0^{\pi/4}\!\int_0^{2\pi} w(\cos\delta_0)\left[\frac{\partial_\theta E_\eps}{u} v_\eps^2 - S_{12}\left(\sqrt{r}\,v_\eps - \frac{v_\eps(Tx)}{\sqrt{r}}\right)^2\right]\sin\delta_0\,d\theta\,d\delta_0 + O(\eps^3).$$
Since $\int_0^{2\pi}\partial_\theta E_\eps\,d\theta = 0$ identically and $v_\eps^2/u = v_0(\cos\delta_0)^2 + O(\eps)$ while $\partial_\theta E_\eps = O(\eps^2)$, the first term is $O(\eps^3)$ (and replacing $w(\lambda)$ by $w(\cos\delta_0)$ contributes $O(\eps)\cdot O(\eps^2) = O(\eps^3)$). The second term is $\le 0$ pointwise. Thus $Q_{\mathcal{A}_4,w}(v_\eps) \le O(\eps^3)$. $\square$

---

## 5. Numerical Verification and Convergence Tables

All checks are reproduced by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007164/verify_pc007164.py
```
Outputs are saved to `submission/PC-007164/results_data.json`.

### Table 1: Symbolic and Geometric Checks (Parts 1–2)
- $S_1, S_2, S_{11}, S_{22}, S_{12}$ and $p^2 S_{11}+p_1^2 S_{22}+2pp_1 S_{12} = 2h\sin\delta[(hh''+2h'^2)\cos^2\delta - h'^2\sin^2\delta]$: exact zero symbolic residual.
- Exact complement identity $F[h;\delta]+F[\tilde h;\frac{\pi}{2}-\delta]-\frac{\pi}{32}((u'')^2-4(u')^2) = R^4\frac{d}{d\psi}H(\delta,\delta')$: exact zero symbolic residual modulo $\sin^2\delta+\cos^2\delta-1$; numerical max error over 20 random asymmetric functions: $1.39\times 10^{-17}$.
- Asymmetric curve $h = 1 + 0.15\cos 2\psi + 0.05\cos 3\psi + 0.03\sin\psi$: $L_{11},L_{22},L_{12}$ finite-difference errors $4.36\times 10^{-6}, 1.14\times 10^{-8}, 2.94\times 10^{-7}$; $DT$ formula errors $1.87\times 10^{-9}, 1.89\times 10^{-10}$; optics identity error $1.05\times 10^{-9}$.
- Exact $\lambda_m$ verified symbolically for $m=1,\dots,14$ ($m\not\equiv 0\,(4)$): $\lambda_3 = -4.664271$, $c_0 = \lambda_5/5^4 = 0.0649336$.

### Table 2: Exact $D_3$-Symmetric Curve $h_\eps = 1 + \eps\cos 3\psi + \sum_{k=1}^{n_m} c_{12k}\cos(12k\psi)$ (Part 3)

| $\eps$ | $n_m$ | $N$ | $\mathrm{ptp}(L_4)$ | $\max|\delta_4-\delta_0|$ | $I_0(\mathcal{A}_4;0)/\eps^2$ | $Q_O$ ratio | $\Delta L_6/\eps^2$ | $\mathrm{tr}(DT^6)-2$ ($\psi_0=\pi/6$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.005$ | $2$ | $96$ | $1.07\times 10^{-14}$ | $8.77\times 10^{-15}$ | $-14.578155$ | $-0.279016$ | $8.9998$ | $-0.0971$ |
| $0.005$ | $3$ | $96$ | $1.07\times 10^{-14}$ | $3.99\times 10^{-14}$ | $-14.578155$ | $-0.279016$ | $8.9998$ | $-0.0971$ |
| $0.005$ | $4$ | $144$ | $1.51\times 10^{-14}$ | $2.63\times 10^{-14}$ | $-14.578155$ | $-0.279016$ | $8.9998$ | $-0.0971$ |
| $0.010$ | $2$ | $96$ | $2.05\times 10^{-13}$ | $5.80\times 10^{-12}$ | $-14.355788$ | $-0.276820$ | $8.9993$ | $-0.3874$ |
| $0.010$ | $3$ | $96$ | $1.33\times 10^{-14}$ | $1.50\times 10^{-13}$ | $-14.355788$ | $-0.276820$ | $8.9993$ | $-0.3874$ |
| $0.010$ | $4$ | $144$ | $1.42\times 10^{-14}$ | $8.44\times 10^{-14}$ | $-14.355788$ | $-0.276820$ | $8.9993$ | $-0.3874$ |
| $0.020$ | $5$ | $192$ | $3.14\times 10^{-9}$ | $1.95\times 10^{-7}$ | $-13.504557$ | $-0.268315$ | $8.9974$ | $-1.5239$ |

Exact $\eps\to 0$ limits: $I_0(\mathcal{A}_4;0)/\eps^2 \to \pi(\frac{45\pi}{16}-\frac{27}{2}) = -14.653238$, $Q_{\mathcal{A}_4}(\cos\varphi) \to \frac{\pi}{2}-\frac{3\pi^2}{16} = -0.279754$. The three origin probes $O=(0.3,0)$, $(0,0.3)$, $(0.5,0.5)$ agree identically on $(I_0(O)-I_0(0))/|O|^2$ (stored in `results_data.json`), confirming $I_0(\mathcal{A}_4; O) = I_0(\mathcal{A}_4; 0) + |O|^2 Q_{\mathcal{A}_4}(\cos\varphi) < 0$ for all $O\in\mathbb{R}^2$. Notice also $\mathrm{tr}(DT^6)-2 < 0$ at $\psi_0=\pi/6$ (elliptic $6$-periodic orbit inside $\mathcal{A}_4$, so the table violates branch (ii)).

### Table 3: $Q_{\mathcal{A}_4}(v_{\mathrm{fol}})$ Scaling and Quadrature Convergence for $h_\eps = 1 + \eps\cos 3\psi$ (Part 3)

Gauss–Legendre quadrature in $\delta_0\in[0,\pi/4]$ (`nd` nodes) and uniform trapezoidal rule in $\theta\in[0,2\pi)$ (`nth` nodes):

| $\eps$ | `(nth, nd)` | $Q_{\mathcal{A}_4}(v_{\mathrm{fol}})$ | $Q_{\mathcal{A}_4}(v_{\mathrm{fol}})/\eps^4$ |
|---:|---:|---:|---:|
| $0.002$ | `(200, 80)` | $-1.989441\times 10^{-8}$ | $-1243.4006$ |
| $0.002$ | `(400, 160)` | $-1.989476\times 10^{-8}$ | $-1243.4228$ |
| $0.004$ | `(200, 80)` | $-3.182481\times 10^{-7}$ | $-1243.1565$ |
| $0.004$ | `(400, 160)` | $-3.182501\times 10^{-7}$ | $-1243.1646$ |
| $0.008$ | `(200, 80)` | $-5.086640\times 10^{-6}$ | $-1241.8554$ |
| $0.008$ | `(400, 160)` | $-5.086644\times 10^{-6}$ | $-1241.8564$ |

This confirms the exact vanishing of the $O(\eps^2)$ (and $O(\eps^3)$) term in Theorem 3 (§4.3).

### Table 4: Exact Theorem 2 Checks ($C_5, C_7, C_9$, Mixed Asymmetric with $h_3=0$) and $m=3$ on Ellipses (Part 4)

Non-centrally-symmetric $C_k$-symmetric curves with $4$-periodic curve tuned via modes $4k, 8k$:

| Curve | $\eps$ | $\mathrm{ptp}(L_4)$ | $I_0/\|h''\|_{L^2}^2$ | Analytic $\lambda_k/k^4$ | Lower bound $c_0$ |
|---|---:|---:|---:|---:|---:|
| $C_5$ | $0.002$ | $7.99\times 10^{-14}$ | $+0.264836$ | $+0.264934$ | $0.064934$ |
| $C_5$ | $0.005$ | $3.56\times 10^{-13}$ | $+0.264331$ | $+0.264934$ | $0.064934$ |
| $C_7$ | $0.001$ | $4.35\times 10^{-14}$ | $+0.108997$ | $+0.108892$ | $0.064934$ |
| $C_7$ | $0.002$ | $5.68\times 10^{-14}$ | $+0.109305$ | $+0.108892$ | $0.064934$ |
| $C_9$ | $0.001$ | $1.60\times 10^{-14}$ | $+0.242051$ | $+0.242209$ | $0.064934$ |

Mixed asymmetric curves ($u_E = 1 + c_2\cos 2\psi$, plus $c_5\cos 5\psi + c_6\cos 6\psi + s_7\sin 7\psi$, with $4\mathbb{Z}$ modes tuned to suppress $L_4$ variation; no symmetry, $\hat h(\pm 3)=0$):

| $(c_2, c_5, c_6, s_7)$ | $\mathrm{ptp}(L_4)$ | $I_0/\|\eta''\|_{L^2}^2$ |
|---|---:|---:|
| $(0.05, 0.002, 0.001, 0)$ | $3.70\times 10^{-8}$ | $+0.23406$ |
| $(0.10, 0.002, 0.001, 0)$ | $4.00\times 10^{-8}$ | $+0.23423$ |
| $(0.10, 0.001, 0, 0.0005)$ | $6.52\times 10^{-7}$ | $+0.18994$ |
| $(0.20, 0.002, 0, 0)$ | $8.79\times 10^{-8}$ | $+0.26832$ |

Odd $m=3$ perturbation ($\eps = 5\times 10^{-4}$) on ellipses $(a, b=1)$ with $4\mathbb{Z}$ modes $\{4,8,12,16\}$ tuned:

| $a$ | $1.00$ | $1.10$ | $1.20$ | $1.40$ | $1.55$ | $1.65$ | $1.80$ | $2.00$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{ptp}(L_4)$ | $1.33\times 10^{-14}$ | $1.07\times 10^{-13}$ | $1.18\times 10^{-12}$ | $1.08\times 10^{-11}$ | $2.42\times 10^{-11}$ | $3.31\times 10^{-11}$ | $7.15\times 10^{-11}$ | $3.25\times 10^{-10}$ |
| $I_0/\eps^2$ | $-14.6525$ | $-15.1814$ | $-13.8843$ | $-6.2814$ | $+3.2492$ | $+11.1720$ | $+25.1226$ | $+47.1025$ |

*(Note: in the last two rows, the sign flips from negative to positive between $a=1.40$ and $a=1.55$.)*

---

## 6. What Remains Open and Weakest Step

- **What remains open:** Both branch (i) and branch (ii) of PC-007164 remain open for general $C^2$ (or finite $C^k$) non-centrally-symmetric tables when $\hat h(\pm 3) \neq 0$ (near a circle) or far from a circle without central symmetry (or the shift-complement relation $h^2(\psi)+h^2(\psi+\tau)=R^2$, $\sin\delta_0 = h/R$). Theorem 3 shows that overcoming the $m=3$ mode requires either $O(\eps^4)$ / nonlinear variational inequalities or exploiting higher-order resonances inside $\mathcal{A}_4$ (such as the $q=6$ elliptic island chain seen on $h_\eps$, or $q=9$ after tuning $c_6 = -\frac{3}{4}\eps^2$), rather than any $O(\eps^2)$ weighted Hopf inequality on $\mathcal{A}_4$.
- **Note on references:** Because outbound HTTP was unavailable in the sandbox, the author inspected only web search summaries (not full PDFs) for arXiv:2008.03566, arXiv:2203.15552, arXiv:2306.12301, arXiv:2510.03790, and the two Sept 24, 2026 alphaXiv preprints (*Continuous Phase Foliations Create Analytic Caustic Collars* and *Rigidity of Smooth Billiards with a Continuous Caustic Collar*). During independent verification, `pc011433` opened arXiv:2008.03566v4 and arXiv:2203.15552v2 directly and caught the typo in the quoted Theorem 1.4 formula of 2203.15552 (now corrected to $\frac{25\pi^2}{32}\beta^3 d^2(h^2, U)$). Every theorem proved in §§2–4 is self-contained from classical Birkhoff twist-map theory and elementary calculus/Fourier analysis, without relying on unverified internal lemmas from external papers.
- **Weakest step to double-check during verification:** The exact quadratic suppression bound (1) in Theorem 2 (§3.2), specifically the Sobolev accounting of $\tilde h'(\psi_\perp + g) - \tilde h'(\psi_\perp)$ and the even/odd splitting of $R_1, R_2$ (ensuring no hidden loss of derivative from $\tilde\eta''$ or $h_E'''$), and the $O(\eps^3)$ boundary/measure remainder in Theorem 3 (§4.3).
