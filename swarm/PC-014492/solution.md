# PC-014492: All-Multiplicity Energy-Pole Expansion and Double-Copy Structure of Pure Einstein Gravity in Euclidean $\mathrm{AdS}_4$

## Verdict and Exact Scope

**Verdict:** `result` — We settle both parts of PC-014492 at tree level in pure Einstein gravity ($\Lambda = -3$, AdS radius $\mathcal{R}=1$) on the Poincaré patch of Euclidean $\mathrm{AdS}_4$,
$$ds^2 = z^{-2}\bigl(\delta_{\mu\nu}\,dx^\mu dx^\nu + dz^2\bigr), \qquad \mu,\nu \in \{0,1,2\},\; z > 0,$$
with Dirichlet boundary conditions at $z=0$ and generic non-degenerate boundary momenta ($\sum_{i=1}^{N+1}\vec{k}_i = 0$, $k_P^2 \neq 0$, $S_\pi = k_P^2 - E_\pi^2 \neq 0$) for arbitrary symmetric transverse-traceless (TT) external graviton polarizations $\varepsilon_i = v_i \otimes v_i$ ($k_i \cdot v_i = v_i \cdot v_i = 0$, $v_i^\pm = e_1 \pm i e_2$ with $v_i^+\cdot v_i^- = 2$, $\varepsilon_i^+ : \varepsilon_i^- = 4$):

1. **Exact all-multiplicity energy-pole (amplitude) expansion (Theorems 1–3, proved analytically for all $N \ge 2$):** Using the Weyl-rescaled nonlinear Einstein equations in Fefferman–Graham (FG) gauge $g_{mn} = z^{-2}\,\mathrm{diag}(\gamma_{\mu\nu}(x,z), 1)$, we derive an explicit all-multiplicity recursive expansion of the renormalized tree-level $(N+1)$-point Dirichlet correlator $S_{\mathrm{ren}, N+1} = -\frac{3}{2}\,\mathcal{M}_{N+1}$ into energy-pole blocks $\mathcal{F}(\pi | N+1)$ indexed by set partitions $\pi = \{P_1,\dots,P_a\} \in \Pi(Q)$ ($\emptyset \subseteq Q \subseteq W \equiv \{1,\dots,N\}$, $|W\setminus Q| \neq 1$, $\pi \neq \{W\}$), plus the algebraic boundary-metric contact term $\mathcal{C}_{N+1}^{\mathrm{bdy}}$ from $\sqrt{g_{(0)}}\,g_{(0)}^{-1}g_{(3)}g_{(0)}^{-1}$. Every block is strictly free of spurious $(k_{N+1}-E_\pi)^{-1}$ poles and is given explicitly by a differential operator in $\partial_{E_\pi}$ acting on $E_{\pi,N+1}^{-1}$. In particular, the $Q = \emptyset$ ($\pi = \emptyset$) block equals $\mathcal{F}(\emptyset | N+1) = -\frac{k_{N+1}^3}{3}\,u_0^\emptyset$ (vanishing for $N \le 3$ and generically nonzero starting at $N=4$, i.e. 5 points, via the Dirichlet boundary condition). For every full-set partition $\pi \in \Pi(W)$ ($2 \le a < N$), $\mathcal{F}(\pi|N+1)$ factorizes recursively onto the unmerged $(a+1)$-point block evaluated on recursively merged null 4-momenta $k_{P_j}^m = (\vec{k}_{P_j}, i k_{P_j})$ and strictly TT merged graviton polarizations $\varepsilon^{(1)}_{\mu\nu}(P_j)$. The expansion is verified to $66$–$102$ decimal digits against independent 4D Einstein–Hilbert/ADM Witten diagrams at $N+1 = 3, 4, 5$ (all 3pt helicities, all 4pt helicities, and 5pt `(+++++)`, `(++++-)`, `(+++--)`), against the published 4-point de Sitter wavefunction of Bonifacio–Goodhew–Joyce–Pajer–Stefanyszyn (`arXiv:2212.07370`, all 4 helicities on two kinematic points), against $S_4/S_5$ permutation symmetry, the 5-point diffeomorphism Ward identity, and the 4- and 5-point flat-space KLT limits.
2. **Sharp answer on a differential-operator double copy from `arXiv:2606.23776`:**
   - *Where it works:* At **3 points** (in the exponential boundary metric $g_{(0)} = e^{H_{(0)}}$), $\mathcal{M}_3^{\mathrm{exp}} = \frac{1}{3}\hat{\mathcal{I}}_3(k_1,k_2,k_3)(A_3^{\mathrm{YM}})^2$ with $\hat{\mathcal{I}}_3 = -E^2 + e_2 - e_3\partial_E$ acting on $E^{-1}$ (with $\partial_E$ taken at fixed $e_2, e_3, A_3$). At **4 points**, the 2-particle TT merged mode $\varepsilon^{(1),\mathrm{exp}}_{\mu\nu}(12)$ is $-\frac{1}{4}$ times the exact TT projection of `arXiv:2606.23776`'s merged vector squared (Eq. `\label{eq:2particle-merged}`), and the $E_R^{-2}$ residue on $E_{12,3,4}=0$ is strictly pure graviton exchange (because $V_{34}\cdot\Pi_{12}\cdot V_{34} \equiv 0$ on $E_R=0$). On **every leading pole** $E_{\pi,N+1}^{-a}$ checked ($a=2,3,4$, including all 5pt merged partition types `(12,3,4|5)`, `(12,34|5)`, `(123,4|5)`), replacing `arXiv:2606.23776`'s unprojected merged vector $\mathcal{A}_m^{(1)}(P)$ with the strictly TT Einstein-gravity tensor $\varepsilon^{(1)}_{\mu\nu}(P)$ yields the exact flat-space $\mathrm{KLT}_{a+1}[A_{a+1}^{\mathrm{BG}}, A_{a+1}^{\mathrm{BG}}]$ amplitude.
   - *Where a direct `arXiv:2610.32957`-style prescription fails (4 quantified obstructions starting at 4 points):* No direct vertex-replacement differential-operator double copy of `arXiv:2606.23776`'s Yang–Mills amplitude expansion—using polarization-independent differential operators acting on its numerators/amplitudes without bulk TT projection, dilaton/conformal subtractions, ADM constraint solving, and $E=0$ Dirichlet contact terms—reproduces pure Einstein gravity at $N+1 \ge 4$. We prove and quantify all four obstructions: (i) off-shell dilaton non-decoupling at generic $E_T \neq 0$, (ii) canonical BCJ Jacobi and standard KLT $S_4$ symmetry violation without energy conservation, (iii) non-conformal Jordan-block $S_\pi^{-2}$ propagators, ADM $k_P^{-2}$ constraint modes, and helicity-dependent $E_T^{-2}/E_T^{-3}$ and $E_T^{-1}/E_T^{-3}$ Laurent ratios in `2212.07370`, and (iv) mandatory $E=0$ even Dirichlet polynomials $h^{(0)}(z)$ (producing 16 nonzero proper-subset blocks plus 1 nonzero empty-set block $\mathcal{F}(\emptyset|5)$ at 5pt) plus boundary-metric contact terms $\mathcal{C}_{N+1}^{\mathrm{bdy}}$.

**Scope limitations (explicitly stated):**
- Tree level only, pure Einstein gravity in Euclidean $\mathrm{AdS}_4$ (Wick-rotates to the Bunch–Davies late-time wavefunction in $\mathrm{dS}_4$ via $z \to -i\eta$). No matter, higher-derivative terms, $\theta$-term, or non-Dirichlet boundary conditions.
- The leading-pole KLT identification $\frac{1}{3} c_a^\pi k_{N+1}(a-1)! = \frac{(-1)^a(a-1)!}{3\cdot 4^{a-1}}(\prod k)\mathrm{KLT}_{a+1}$ is proved algebraically up to the identification of the highest-$z$ coefficient $c_a^\pi$ with $\mathrm{KLT}_{a+1}$, and verified numerically at $a=2,3,4$ (3pt, 4pt, 5pt, and all 5pt merged partitions); $a \ge 5$ (6pt and beyond) is not numerically verified.
- Absence of $E_{Q,N+1}$ poles in proper-subset blocks $\mathcal{F}(\pi|N+1)$ ($Q \subsetneq W$) is verified numerically at 5 points for representative `((1,),(2,))` (with analytic leading-pole cancellation $c_4/c_3 = S/(6E) + O(S^2)$), `((1,2),)`, and `((1,),)`, not proved for all $Q$ and all $N$.
- Our no-go conclusion rules out a *direct* `arXiv:2610.32957`-style polarization-independent differential-operator double copy of `arXiv:2606.23776`; it does *not* rule out a more elaborate double copy incorporating bulk TT projectors, dilaton/conformal subtractions (as Mei `arXiv:2305.13894` achieves at 4pt in Mellin–Momentum space via $\tilde{\mathcal{M}}_{\mathrm{AdS}}$), ADM constraint completion, and Dirichlet boundary terms.
- For soft-graviton checks, `verify_pc014492.py` checks the exact $3\to 2$ Maldacena soft theorem (linear and exponential metrics); 4$\to$3 and 5$\to$4 soft theorems are not included in the final script because matching linear-metric non-TT variations $e_a \to L e_a L$ requires a non-TT order-1 solver.

---

## 1. Conventions, Action, and Fefferman–Graham Equations

We work with the Euclidean Einstein–Hilbert + Gibbons–Hawking–York + holographic counterterm action (setting $M_{\mathrm{Pl}}^2/2 = 1$, $H = 1$):
$$S_{\mathrm{ren}}[g] = -\int_{z>\epsilon} d^3x\,dz\,\sqrt{g}\,(R^{(4)}+6) - 2\int_{z=\epsilon} d^3x\,\sqrt{h}\,\mathcal{K} + \int_{z=\epsilon} d^3x\,\sqrt{h}\,\bigl(4 + R^{(3)}[h]\bigr),$$
with outward normal $n = -z\partial_z$ and induced metric $h_{\mu\nu} = z^{-2}\gamma_{\mu\nu}$. Writing $D_{\mu\nu} = \partial_z \gamma_{\mu\nu}$, $A^\mu{}_\nu = (\gamma^{-1} D)^\mu{}_\nu$, and $\mathcal{K} = 3 - \frac{1}{2}z\,\mathrm{tr}(A)$, we have the exact identity (verified symbolically in SymPy against brute-force 4D Christoffel/Ricci tensors at a generic non-diagonal rational metric, `diff = 0`):
$$-\sqrt{g}\,(R^{(4)}+6) = \frac{\sqrt{\gamma}}{z^2}\left[\frac{1}{4}\bigl(\mathrm{tr}(A^2)-\mathrm{tr}(A)^2\bigr) - R^{(3)}[\gamma]\right] + \partial_z\!\left[\sqrt{\gamma}\left(-\frac{2}{z^3} + \frac{\mathrm{tr}(A)}{z^2}\right)\right].$$
The boundary term from the total derivative cancels the $\epsilon^{-3}$ and $\epsilon^{-2}\mathrm{tr}(A)$ GHY/counterterm divergences identically (`+2 - 6 + 4 = 0`, `-1 + 1 = 0`), yielding
$$S_{\mathrm{ren}} = \lim_{\epsilon\to 0}\left\{\int_{z>\epsilon}\frac{d^3x\,dz}{z^2}\sqrt{\gamma}\left[\frac{1}{4}\bigl(\mathrm{tr}(A^2)-\mathrm{tr}(A)^2\bigr) - R^{(3)}[\gamma]\right] + \frac{1}{\epsilon}\int_{z=\epsilon}d^3x\,\sqrt{\gamma}\,R^{(3)}[\gamma]\right\}.$$
By holographic renormalization, the on-shell variation is $\delta S_{\mathrm{ren}} = -\frac{3}{2}\int d^3x\,\sqrt{g_{(0)}}\,\mathrm{tr}\!\bigl(g_{(0)}^{-1}\delta g_{(0)}\,g_{(0)}^{-1} g_{(3)}\bigr)$, where $\gamma_{\mu\nu}(x,z) = g_{(0)\mu\nu} + z^2 g_{(2)\mu\nu} + z^3 g_{(3)\mu\nu} + \cdots$ ($g_{(1)} \equiv 0$). Expanding $g_{(0)\mu\nu} = \delta_{\mu\nu} + \sum_{i=1}^N \epsilon_i \varepsilon_{i\mu\nu} e^{i k_i\cdot x}$ (linear boundary metric) and defining the $(N+1)$-point correlator via the multilinear coefficient of $\epsilon_1\cdots\epsilon_N$:
$$\mathcal{M}_{N+1} \equiv \left[\sqrt{g_{(0)}}\,\mathrm{tr}\!\bigl(\varepsilon_{N+1}\,g_{(0)}^{-1}g_{(3)}g_{(0)}^{-1}\bigr)\right]_{\epsilon_1\cdots\epsilon_N}, \qquad S_{\mathrm{ren},N+1} = -\frac{3}{2}\,\mathcal{M}_{N+1}.$$
For the exponential boundary metric $g_{(0)} = e^{H_{(0)}}$ with $H_{(0)} = \sum_i \epsilon_i \varepsilon_i e^{i k_i\cdot x}$ ($\det e^{H_{(0)}} = 1$ since $\mathrm{tr}\,\varepsilon_i = 0$), $\delta g_{(0)}$ is replaced by $\partial_{\epsilon_{N+1}}(e^{H_{(0)}})$ and the 4-point correlator satisfies $\frac{3}{4}\mathcal{M}_4^{\mathrm{exp}} = \psi_4^{\mathrm{BGJPS}}$ (factor $4$ from $\varepsilon_i^+:\varepsilon_i^- = 4$ vs BGJPS's $2$; factor $3/4$ from the action normalization).

In FG gauge, the Weyl-rescaled Einstein equations $R_{mn}+3g_{mn}=0$ split into:
$$\begin{aligned}
E_{zz} &= -\tfrac{1}{2}\partial_z\mathrm{tr}(A) + \tfrac{1}{2z}\mathrm{tr}(A) - \tfrac{1}{4}\mathrm{tr}(A^2) = 0,\\
E_{z\mu} &= \tfrac{1}{2}\bigl(\nabla_\rho A^\rho{}_\mu - \partial_\mu \mathrm{tr}(A)\bigr) = 0,\\
H &= R^{(3)}[\gamma] + \tfrac{2}{z}\mathrm{tr}(A) + \tfrac{1}{4}\bigl(\mathrm{tr}(A^2) - \mathrm{tr}(A)^2\bigr) = 0,\\
E_{\mu\nu} &= R^{(3)}_{\mu\nu}[\gamma] - \tfrac{1}{2}\partial_z^2\gamma_{\mu\nu} + \tfrac{1}{z}\partial_z\gamma_{\mu\nu} + \tfrac{1}{2z}\mathrm{tr}(A)\gamma_{\mu\nu} + \tfrac{1}{2}(DA)_{\mu\nu} - \tfrac{1}{4}\mathrm{tr}(A)D_{\mu\nu} = 0.
\end{aligned}$$
Expanding $\gamma_{\mu\nu}(x,z) = \delta_{\mu\nu} + \sum_{\emptyset\neq w\subseteq W} \epsilon^w h_{w,\mu\nu}(z) e^{i k_w\cdot x}$ ($\vec{k}_w = \sum_{i\in w}\vec{k}_i$, $k_w = \sqrt{\vec{k}_w^2}$) and decomposing each multi-particle tensor orthogonally with respect to $\hat{k}_w = \vec{k}_w/k_w$ and $\Pi_{\mu\nu}(k_w) = \delta_{\mu\nu} - \hat{k}_{w\mu}\hat{k}_{w\nu}$ as
$$h_{w,\mu\nu} = h_{w,\mu\nu}^{\mathrm{TT}} + i\bigl(k_{w\mu} V_{w\nu} + k_{w\nu} V_{w\mu}\bigr) + \tfrac{1}{2}\tau_w \Pi_{\mu\nu} + \sigma_w \hat{k}_{w\mu}\hat{k}_{w\nu} \equiv h_w^{\mathrm{TT}} + h_w^{\mathrm{LT}},$$
with $k_w\cdot V_w = 0$, the linearized constraints and dynamical equation decouple cleanly:
$$\begin{aligned}
V_w' &= \frac{2}{k_w^2}\,\Pi\,S_z, \qquad \tau_w' = -\frac{2i}{k_w^2}\,k_w\cdot S_z, \qquad \sigma_w' = -\tau_w' - \frac{z}{2}\bigl(S_H + k_w^2\tau_w\bigr),\\
L_{k_w}\,h_w^{\mathrm{TT}} &= \left(-\partial_z^2 + \frac{2}{z}\partial_z + k_w^2\right) h_w^{\mathrm{TT}} = -2\,\mathcal{P}^{\mathrm{TT}}[S_{mn}],
\end{aligned}$$
where $S_z, S_H, S_{mn}$ collect all strictly lower-order nonlinear terms, and $\mathcal{P}^{\mathrm{TT}}[M] = \Pi M\Pi - \frac{1}{2}\Pi\,\mathrm{tr}(\Pi M)$. Note that $\mathcal{P}^{\mathrm{TT}}$ annihilates $\delta_{\mu\nu}$, $\Pi_{\mu\nu}$, and all $k_{w\mu}$-longitudinal terms. The exact Dirichlet condition $h_w(0) = 0$ for $|w| \ge 2$ fixes $V_w(0)=\tau_w(0)=\sigma_w(0)=0$ (introducing $E=0$ constant/polynomial terms $h_w^{(0)}(z)$) and fixes the homogeneous $L_{k_w}$ mode in $h_w^{\mathrm{TT}}$.

---

## 2. All-Multiplicity Energy-Pole (Amplitude) Expansion

### Theorem 1 (Graded FG Perturbiner Algebra)
For any energy $E \in \mathbb{C}$ and integer $d \ge 0$, define the vector space
$$\mathcal{B}(E; d) \equiv \operatorname{span}\bigl\{b_0(E;z),\, b_2(E;z),\, \dots,\, b_d(E;z)\bigr\}, \qquad b_0(E;z) = (1+Ez)e^{-Ez},\quad b_r(E;z) = z^r e^{-Ez}\;(r\ge 2),$$
with the convention $\mathcal{B}(E;0)=\mathcal{B}(E;1)=\operatorname{span}\{b_0(E;z)\}$ and $b_0(0;z)=1$, $b_r(0;z)=z^r$. Notice that $f\in\mathcal{B}(E;d)$ iff $f(z) = P(z)e^{-Ez}$ with $\deg P \le d$ and $f'(0)=0$ (i.e., $c_1 = E c_0$). This family forms a graded algebra:
$$\mathcal{B}(E_1; d_1)\cdot \mathcal{B}(E_2; d_2) \subseteq \mathcal{B}(E_1+E_2;\, d_1+d_2),$$
because $b_0(E_1)b_0(E_2) = b_0(E_{12}) + E_1 E_2 b_2(E_{12})$, $b_0(E_1)b_r(E_2) = b_r(E_{12}) + E_1 b_{r+1}(E_{12})$, and $b_r(E_1)b_s(E_2) = b_{r+s}(E_{12})$. Moreover, if $u_j \in \mathcal{B}(E_j; d_j)$, then $u_j'(z) = z\cdot(\deg \le d_j-1)\,e^{-E_j z}$, so any product $u_1' u_2'$ is divisible by $z^2$ and therefore lies in $\mathcal{B}(E_1+E_2; d_1+d_2)$.

*Statement:* Under the Dirichlet boundary condition $h_w(0)=0$ ($|w|\ge 2$), for every nonempty word $w\subseteq W$ and every generic kinematic configuration ($k_u^2 \neq 0$, $E_\pi \neq 0$ for all $\pi \neq \emptyset$ [automatic for real Euclidean momenta], and $S_\pi = k_w^2 - E_\pi^2 \neq 0$ for all $\pi \neq \{w\}$), the FG perturbiner solution expands uniquely as
$$h_{w,\mu\nu}(z) = \sum_{\substack{\emptyset \subseteq Q \subseteq w \\ |w\setminus Q| \neq 1}} \sum_{\pi \in \Pi(Q)} h_{w,\mu\nu}[\pi](z),$$
where $E_\pi = \sum_{P\in\pi} k_P$ ($E_\emptyset = 0$), and setting $R = w\setminus Q$ and $d(\pi,R) = |\pi| + |R|$:
1. $h_{w,\mu\nu}^{\mathrm{TT}}[\pi],\; h_{w,\mu\nu}^{\mathrm{LT}}[\pi] \in \mathcal{B}(E_\pi;\, d(\pi,R))$ (in particular, $f'(0)=0$ and $\deg_z \le |\pi| + |R| \le |w|$).
2. $z^{-1}\mathrm{tr}(A_w[\pi]) \in \mathcal{B}(E_\pi;\, d(\pi,R)-1)$ (so $\mathrm{tr}(A_w[\pi])(0)=0$).
3. The $E=0$ Dirichlet polynomial $h_w^{(0)}(z) \equiv h_w[\emptyset](z)$ is strictly **even in $z$** (all odd powers $z^{2m+1}$ vanish identically).

*Proof (by strong induction on $|w|$).*
Base case $|w|=1$: $h_{(i)}(z) = \varepsilon_i b_0(k_i; z) \in \mathcal{B}(k_i; 1)$, $\mathrm{tr}(A_{(i)})=0$, and $h_{(i)}^{(0)}=0$.

Inductive step ($|w|\ge 2$): Assume (1)–(3) hold for all proper subwords of $w$. Every proper split $w = w_1 \sqcup w_2$ contributes terms keyed by $\pi = \pi_1 \sqcup \pi_2 \in \Pi(Q_1\sqcup Q_2)$ with $R = R_1\sqcup R_2$ and $d(\pi,R) = d(\pi_1,R_1)+d(\pi_2,R_2)$. Note $|R| \neq 1$ since $|R_1|,|R_2| \neq 1$.
- **From $E_{zz}$:** Setting $f_\pi(z) \equiv z^{-1}\mathrm{tr}(A_w[\pi])$, the identity $(-\partial_z + z^{-1})(z f_\pi) = -z f_\pi'$ turns $E_{zz}=0$ into $f_\pi'(z) = -\frac{1}{2z}\sum_{w_1+w_2=w}\mathrm{tr}(A_{w_1}A_{w_2})[\pi]$. By induction, each $A_{w_j}[\pi_j] = z\cdot(\deg \le d_j-1)e^{-E_{\pi_j} z}$, so $\mathrm{tr}(A_{w_1}A_{w_2})/z$ vanishes at $z=0$ and has $\deg_z \le d(\pi,R)-1$. Integrating gives $f_\pi \in \mathcal{B}(E_\pi; d(\pi,R)-1)$ for $E_\pi \neq 0$ (and for $E_\pi = 0$, $f_\emptyset'(0)=0$ with $f_\emptyset(0) = -\frac{1}{2}S_H[\emptyset](0)$ fixed by $H$ at $z=0$, matching $\mathrm{tr}(g_{(2)}) = -\frac{1}{4}R[g_{(0)}]$). This proves (2).
- **From $E_{z\mu}$ and $\mathrm{tr}(A_w)$:** Every term in $S_z$ contains an $A_{w_j}$ factor (vanishing at $z=0$), so $S_z[\pi]$ vanishes at $z=0$ and has $\deg_z \le d(\pi,R)$. Integrating $V_w'[\pi]$ and $\tau_w'[\pi]$ (with $V_w(0)=\tau_w(0)=0$ for $E_\pi=0$) gives $V_w[\pi],\tau_w[\pi] \in \mathcal{B}(E_\pi; d(\pi,R))$. Since $\sigma_w' = \mathrm{tr}(A_w) - \mathrm{tr}(A_w^{\mathrm{nl}}) - \tau_w'$, every term on the RHS vanishes at $z=0$ and has $\deg_z \le d(\pi,R)$, so $\sigma_w[\pi] \in \mathcal{B}(E_\pi; d(\pi,R))$. Hence $h_w^{\mathrm{LT}}[\pi] \in \mathcal{B}(E_\pi; d(\pi,R))$.
- **From $E_{\mu\nu}$:** In $\mathcal{P}^{\mathrm{TT}}[S_{mn}]$, the $\frac{1}{2z}\mathrm{tr}(A_w^{\mathrm{nl}})\delta_{\mu\nu}$ term is annihilated identically by $\mathcal{P}^{\mathrm{TT}}$. Every remaining term lies in $\mathcal{B}(E_\pi; d(\pi,R))$: $R^{(3),\mathrm{nl}}$ by the graded algebra property; $\frac{1}{2z}\mathrm{tr}(A_{w_1})h_{w_2} \in \mathcal{B}(E_{\pi_1}; d_1-1)\cdot\mathcal{B}(E_{\pi_2}; d_2) \subseteq \mathcal{B}(E_\pi; d-1)$; and $-\frac{1}{4}\mathrm{tr}(A_{w_1})D_{w_2}$ and $\frac{1}{2}D_{w_1}A_{w_2}$ are products of first derivatives, hence in $\mathcal{B}(E_\pi; d)$.
- **Upper-triangular action of $L_{k_w}$:** On $\mathcal{B}(E;d)$ with $S = k_w^2 - E^2$,
  $$L_{k_w} b_0 = S b_0,\quad L_{k_w} b_2 = S b_2 + 2 b_0,\quad L_{k_w} b_3 = S b_3 + 4E b_2,\quad L_{k_w} b_r = S b_r + 2E(r-1)b_{r-1} - r(r-3)b_{r-2}\;(r\ge 4).$$
  For $S \neq 0$ (and $k_w^2 \neq 0$ at $E=0$), $L_{k_w}$ is invertible and strictly preserves $\mathcal{B}(E_\pi; d(\pi,R))$, proving (1). (Imposing $h_w^{\mathrm{TT}}(0)=0$ adds the homogeneous $b_0(k_w;z)$ mode, which belongs to $\pi=\{w\}$, $d=1$.)
- **Even $z$-parity of $h_w^{(0)}$:** At $E=0$, the $z\to -z$ parity assignment $h_{\mathrm{even}}$, $D_{\mathrm{odd}}$, $A_{\mathrm{odd}}$, $V_{\mathrm{even}}$, $\tau_{\mathrm{even}}$, $\sigma_{\mathrm{even}}$ is preserved by all four FG equations and by $h_w^{(0)}(0)=0$ (no $z^1$ term). Thus $h_w^{(0)}$ contains only even powers $z^{2m}$, proving (3). $\square$

### Theorem 2 (Strictly TT Merged Polarizations)
For every word $w\subseteq W$ with $|w|\ge 2$ and generic momenta, the $a=1$ single-word sector $\pi=\{w\}$ (energy $k_w$) receives no nonlinear source ($E_{\pi_1}+E_{\pi_2}\neq k_w$ for all proper splits). Hence $h_w^{\mathrm{LT}}[\{w\}] \equiv 0$ identically, and $h_w^{\mathrm{TT}}[\{w\}](z) = \varepsilon^{(1)}_{\mu\nu}(w)\,b_0(k_w; z)$, where the recursively merged polarization
$$\varepsilon^{(1)}_{\mu\nu}(w) \equiv -\sum_{\pi \neq \{w\}} h_{w,\mu\nu}^{\mathrm{TT}}[\pi](0)$$
is **strictly symmetric and transverse-traceless** ($k_w^\mu \varepsilon^{(1)}_{\mu\nu}(w) = 0$, $\delta^{\mu\nu}\varepsilon^{(1)}_{\mu\nu}(w) = 0$), pairing with the null 4-momentum $k_w^m = (\vec{k}_w, i k_w)$.

### Theorem 3 (Explicit All-Multiplicity Energy-Pole and Differential-Operator Expansion)
For $W = \{1,\dots,N\}$ ($\vec{k}_W = -\vec{k}_{N+1}$, $k_W = k_{N+1}$), write the TT source contracted with $\varepsilon_{N+1}$ as
$$-2\,\varepsilon_{N+1} : S_{mn,W}[\pi](z) = c_0^\pi\,b_0(E_\pi; z) + \sum_{r=2}^{d(\pi,R)} c_r^\pi\,z^r e^{-E_\pi z}.$$
Let $u[\pi](z) = \varepsilon_{N+1}:h_W^{\mathrm{TT}}[\pi](z) = u_0^\pi b_0(E_\pi;z) + \sum_{r=2}^{d} u_r^\pi z^r e^{-E_\pi z}$ solve $L_{k_{N+1}} u[\pi] = -2\,\varepsilon_{N+1}:S_{mn,W}[\pi]$. The Dirichlet homogeneous mode satisfies $u_0^{\{W\}} = -\sum_{\pi\neq\{W\}} u_0^\pi$. Since $3[z^3]b_0(E) = +E^3$, $3[z^3](z^2 e^{-Ez}) = -3E$, and $3[z^3](z^3 e^{-Ez}) = +3$, distributing $u_0^{\{W\}} k_{N+1}^3/3$ across all $\pi\neq\{W\}$ cancels every spurious $(k_{N+1}-E_\pi)^{-1}$ factor in $S_\pi = (k_{N+1}-E_\pi)(k_{N+1}+E_\pi)$ identically:
$$\mathcal{M}_{N+1} = \sum_{\substack{\emptyset\subseteq Q\subseteq W\\ |W\setminus Q|\neq 1}}\sum_{\substack{\pi\in\Pi(Q)\\ \pi\neq\{W\}}} \mathcal{F}(\pi | N+1) + \mathcal{C}_{N+1}^{\mathrm{bdy}},$$
where $\mathcal{C}_{N+1}^{\mathrm{bdy}}$ collects the purely algebraic lower-point terms in $[\sqrt{g_{(0)}}\,\mathrm{tr}(\varepsilon_{N+1} g_{(0)}^{-1} g_{(3)} g_{(0)}^{-1})]_{\epsilon_1\cdots\epsilon_N}$ involving $g_{(3),w}$ with $|w|<N$, and **every** energy-pole block (including $Q = \emptyset$, $\pi = \emptyset$!) takes the exact closed form (with $E_{\pi,N+1} \equiv E_\pi + k_{N+1}$):
$$\boxed{\mathcal{F}(\pi | N+1) = \frac{1}{3}\left[c_0^\pi\left(-E_{\pi,N+1} + \frac{E_\pi k_{N+1}}{E_{\pi,N+1}}\right) + \sum_{r=2}^{|\pi|+|R|} c_r^\pi\left(\frac{(r-2)!}{E_{\pi,N+1}^{r-1}} + \frac{k_{N+1}(r-1)!}{E_{\pi,N+1}^r}\right)\right]}$$
$$= \frac{1}{3}\left[-c_0^\pi E_{\pi,N+1} + \left(c_0^\pi E_\pi k_{N+1} + \sum_{r=2}^{|\pi|+|R|} c_r^\pi \Bigl((-\partial_{E_\pi})^{r-2} + k_{N+1}(-\partial_{E_\pi})^{r-1}\Bigr)\right)\frac{1}{E_{\pi,N+1}}\right].$$
*(Check on $Q = \emptyset$, $\pi = \emptyset$, $E_\emptyset = 0$, $E_{\emptyset,N+1} = k_{N+1}$: although $g_{(3),W}^{(0)} = 0$ by even $z$-parity of $h_W^{(0)}(z)$, the boundary value $u_0^\emptyset = \varepsilon_{N+1}:h_W^{\mathrm{TT}}[\emptyset](0)$ enters the Dirichlet homogeneous mode $u_0^{\{W\}} = -\sum_{\pi\neq\{W\}} u_0^\pi$ and contributes $\mathcal{F}(\emptyset|N+1) = -\frac{k_{N+1}^3}{3}\,u_0^\emptyset$ — identically matching the boxed formula evaluated at $E_\pi=0$ by telescoping of $L_{k_{N+1}}(z^{2m}) = k_{N+1}^2 z^{2m} - 2m(2m-3)z^{2m-2}$! For $N\le 3$, $u_0^\emptyset = 0$; starting at $N=4$ (5 points), $\mathcal{F}(\emptyset|5)$ is generically $O(1)$ and nonzero!)*
*Exact recursive factorization:* For every full-set partition $\pi = \{P_1,\dots,P_a\} \in \Pi(W)$ ($2 \le a < N$, $R=\emptyset$), only the $a=1$ single-word modes $h_{P_j}[\{P_j\}] = \varepsilon^{(1)}(P_j) b_0(k_{P_j}; z)$ (with $h^{\mathrm{LT}}[\{P_j\}] \equiv 0$) can contribute to the exact energy key $\pi$ inside $S_{mn,W}[\pi]$. Consequently,
$$\mathcal{F}(P_1,\dots,P_a | N+1) = \mathcal{F}_{a+1}^{\mathrm{unm}}\!\bigl(\{k_{P_j},\varepsilon^{(1)}(P_j)\}_{j=1}^a;\, k_{N+1},\varepsilon_{N+1}\bigr),$$
the unmerged $(a+1)$-point building block evaluated on the recursively merged on-shell data.

*Special case $N=2$ (3-point correlator):* With $E = k_1+k_2+k_3$, $e_2 = k_1k_2+k_2k_3+k_3k_1$, $e_3 = k_1k_2k_3$, $I_3 = -E + e_2/E + e_3/E^2 = \hat{\mathcal{I}}_3(E^{-1})$ where $\hat{\mathcal{I}}_3 = -E^2 + e_2 - e_3\partial_E$ ($\partial_E$ acting at fixed $e_2, e_3, A_3$), and $A_3 = (\varepsilon_1\cdot\varepsilon_2)(\varepsilon_3\cdot k_1) + \text{cyc}$:
$$\mathcal{M}_3^{\mathrm{lin}} = \frac{1}{3} I_3 A_3^2 - \frac{1}{3}(k_1^3+k_2^3+k_3^3)\,\mathrm{tr}(\varepsilon_1\varepsilon_2\varepsilon_3), \qquad \mathcal{M}_3^{\mathrm{exp}} = \frac{1}{3}\hat{\mathcal{I}}_3\bigl(A_3^2\cdot E^{-1}\bigr).$$

*Special case $N=3$ (4-point correlator, exponential metric):* The 2-particle TT mode in linear FG metric satisfies (for $t_{12}^\pm = v_{12}^\pm \otimes v_{12}^\pm$, $\mathrm{ee} = \mathrm{tr}(t_{12}^\pm \varepsilon_1 \varepsilon_2)$):
$$\mathrm{tr}\bigl(t_{12}^\pm h_{12}^{\mathrm{TT}}\bigr) = \left[\left(\frac{1}{S_{1,2}} - \frac{2k_1k_2}{S_{1,2}^2}\right)A_3^2 + \mathrm{ee}\right]b_0(E_{1,2};z) + \left[\frac{k_1k_2}{S_{1,2}}A_3^2 + k_1k_2\,\mathrm{ee}\right]b_2(E_{1,2};z) + \mathrm{tr}(t_{12}^\pm \varepsilon^{(1)}(12))\,b_0(k_{12};z).$$
In the exponential metric $\gamma = e^H$, subtracting $\frac{1}{2}(h_1 h_2 + h_2 h_1)$ cancels $\mathrm{ee}\,(b_0 + k_1k_2 b_2)$ identically (since $b_0(k_1)b_0(k_2) = b_0(E_{1,2}) + k_1k_2 b_2(E_{1,2})$). Feeding this into the boxed formula yields the exact $s$-channel TT exchange form factor (matching both Mei `arXiv:2305.13894` $I_{2,2}$ and BGJPS `arXiv:2212.07370` to $2.86\times 10^{-101}$):
$$I_{2,2} = \left(\frac{1}{S_{1,2}} - \frac{2k_1k_2}{S_{1,2}^2}\right)\Bigl[\hat{\mathcal{I}}_3(E_{1,2},k_3,k_4)\frac{1}{E_{1,2,3,4}} - \hat{\mathcal{I}}_3(s,k_3,k_4)\frac{1}{E_{12,3,4}}\Bigr] + \frac{k_1k_2}{S_{1,2}}\bigl(1 - E_{3,4}\partial_{E_{1,2}} + k_3k_4\partial_{E_{1,2}}^2\bigr)\frac{1}{E_{1,2,3,4}}.$$

---

## 3. Relation to `arXiv:2606.23776` and Differential-Operator Double Copy

In `arXiv:2606.23776` (Sec. "Yang-Mills Theory", `\label{eq:ym-Npcorrelator}`), tree-level color-ordered gluon correlators take the exact form $\mathcal{C}(1,\dots,n) = \frac{1}{n}\sum_{a=2}^{n-1}\sum_{1\cdots n-1 = P_1\cdots P_a} E_{P_1,\dots,P_a,n}^{-1} A(P_1,\dots,P_a,n) + \text{cyclic}$, where $A$ is built from Lorenz-gauge Berends–Giele currents $\mathcal{A}_m^{(a)}$ without energy conservation and merged 4-vectors $\mathcal{A}_m^{(1)}(P)$ (`\label{eq:YM-mergedpol}`). In `arXiv:2610.32957` (Sec. "Correlators in self-dual gravity" and "Color-kinematics duality", `\label{eq:SDG-vertex}`, `\label{eq:SDG-new-correlator}`), the scalar self-dual gravity model replaces each cubic SDYM vertex $X_{L|R}$ by the differential operator $V_{L|R} = X_{L|R}\bigl((k_R)_w - (k_L)_w - X_{L|R}\partial_{E_{L,R}}\bigr)$ acting on $S_\pi^{-1}$ and $E_{\pi,N+1}^{-1}$.

### 3.1 Positive Double-Copy Results
1. **Exact 3-point double copy (exponential metric):** $\mathcal{M}_3^{\mathrm{exp}} = \frac{1}{3}\hat{\mathcal{I}}_3(A_3^{\mathrm{YM}})^2$, with $\hat{\mathcal{I}}_3 = -E^2 + e_2 - e_3\partial_E$ acting on $E^{-1}$ at fixed $e_2, e_3, A_3$ (exact to $\sim 10^{-99}$).
2. **Exact 2-particle merged polarization (TT projection):** The exponential-metric merged tensor is $-\frac{1}{4}$ times the TT projection of `2606.23776`'s merged 4-vector squared (since $v_{12}\cdot V(1,2) = 2 A_3$ and $\varepsilon^{(1)} = -h^{\mathrm{TT}}(0)$): $\varepsilon^{(1),\mathrm{exp}}_{\mu\nu}(12) = -\frac{1}{4}(S_{1,2}^{-1} - 2k_1k_2 S_{1,2}^{-2})\,S_{1,2}^2\,\mathcal{P}^{\mathrm{TT}}[\mathcal{A}^{(1)}(12)\otimes\mathcal{A}^{(1)}(12)]$ (verified to `8.89e-100`).
3. **Exact leading-pole KLT relation (verified for $a=2,3,4$):** For every full-set partition $\pi = \{P_1,\dots,P_a\}$ checked ($n_{\mathrm{eff}} = a+1 \in \{3,4,5\}$, including all 5pt merged partition types `(12,3,4|5)`, `(12,34|5)`, `(123,4|5)`), in the limit $E_{\pi,N+1}\to 0$:
   $$\lim_{E_{\pi,N+1}\to 0} E_{\pi,N+1}^a\,\mathcal{F}(\pi | N+1) = \frac{(-1)^a (a-1)!}{3\cdot 4^{a-1}}\left(\prod_{j=1}^a k_{P_j}\right) k_{N+1}\,\mathrm{KLT}_{a+1}\!\bigl[A_{a+1}^{\mathrm{BG}}, A_{a+1}^{\mathrm{BG}}\bigr],$$
   provided `2606.23776`'s unprojected $\mathcal{A}_m^{(1)}(P_j)$ is replaced by the strictly TT Einstein-gravity tensor $\varepsilon^{(1)}_{\mu\nu}(P_j)$ (and the factor $4^{-(a-1)}$ removes the factor $2^{a-1}$ per $A_{a+1}^{\mathrm{BG}}$ from our Berends–Giele vertex normalization $V = 2A_3$).

### 3.2 Four Obstructions Against a Direct `2610.32957`-Style Double Copy from `arXiv:2606.23776`
1. **Off-shell dilaton non-decoupling:** The merged vector of `arXiv:2606.23776` satisfies $k_{12}^m \mathcal{A}_m^{(1)}(12) = 0$ but has nonzero 4D trace $\eta^{mn}\mathcal{A}_m^{(1)}\mathcal{A}_n^{(1)} = S_{1,2}^{-2}(V_{12}\cdot\Pi_{12}\cdot V_{12}) \neq 0$. Thus squaring $\mathcal{A}^{(1)}(12)\otimes\mathcal{A}^{(1)}(12)$ without $\mathcal{P}^{\mathrm{TT}}$ adds a spurious dilaton exchange proportional to $-\frac{1}{2}(V_{12}\cdot\Pi_{12}\cdot V_{12})(V_{34}\cdot\Pi_{12}\cdot V_{34})$. While $V_{34}\cdot\Pi_{12}\cdot V_{34} \equiv 0$ identically on the on-shell partial-energy pole $E_R = 0$ (verified to $\le 2.0\times 10^{-99}$; pure graviton exchange matches `2212.07370` to $\le 8.4\times 10^{-66}$), at generic $E_T \neq 0$ both traces are $O(1)$ and the dilaton term is `1.53%` (`++++`), `6.71%` (`+++-`), `89.09%` (`++--`), and `86.65%` (`+-+-`) of the pure-EG TT polarization sum. This mirrors Mei `arXiv:2305.13894` (`\label{eq:4pt-gravitondc}`, `\label{eq:4ptgravitycorrection}`), which explicitly subtracts $\tilde{\mathcal{M}}_{\mathrm{AdS}}$ (containing the dilaton trace $\Pi_{2,2}^{\mathrm{Tr}}$ plus $-\Pi_{2,0} + \Pi_{1,0}^2 \mathcal{D}_{k_s}^d$).
2. **BCJ Jacobi and KLT $S_4$ breaking without energy conservation:** For the *canonical* flat-space YM numerators $n_s = V(1,2)\cdot V(3,4) + S_{1,2}\bigl((\varepsilon_1\cdot\varepsilon_3)(\varepsilon_2\cdot\varepsilon_4)-(\varepsilon_1\cdot\varepsilon_4)(\varepsilon_2\cdot\varepsilon_3)\bigr)$ and cyclic $n_t, n_u$, the flat-space Jacobi sum vanishes identically at $E_T=0$ (`1.45e-99`). Without energy conservation (`arXiv:2606.23776`'s setup, $E_T = 6.9411$), $S_{1,2}+S_{2,3}+S_{3,1} = S_{1,2,3} = -24.4167 \neq 0$, yielding $|n_s+n_t+n_u| = 9.414$ (`++++`), $1.249$ (`++--`), and $4.048$ (`+-+-`). Correspondingly, the three standard 4-point KLT pairings disagree by $O(100\%)$: $|\mathrm{KLT}_{12}-\mathrm{KLT}_{13}|/|\mathrm{KLT}_{12}| = 1.722$ and $|\mathrm{KLT}_{12}-\mathrm{KLT}_{14}|/|\mathrm{KLT}_{12}| = 1.809$. (This does not exclude non-canonical, AdS-operator-shifted numerators such as Mei `arXiv:2305.13894` `\label{eq:C/K}`, which satisfy $n_s+n_t+n_u=0$ in Mellin–Momentum space yet still require subtracting $\tilde{\mathcal{M}}_{\mathrm{AdS}}$.)
3. **Non-conformal propagator, ADM constraints, and helicity-dependent subleading poles:** Yang–Mills and scalar SDG have simple $S_\pi^{-1}$ propagators and no instantaneous constraints. In Einstein gravity, $L_k^{-1}$ creates Jordan-block $S_\pi^{-2}$ (and higher $S_\pi^{-r}$) poles, $\deg_z \le |\pi|+|R|$ produces $E_{\pi,N+1}^{-r}$ up to $r = |\pi|+|R|$ (with operator ordering determined strictly by the upper-triangular action of $L_k^{-1}$ on $\mathcal{B}(E_\pi; d)$), and the $E_{z\mu}, H$ constraints generate instantaneous $k_P^{-2}$ modes ($V_\mu, \tau, \sigma$). Furthermore, evaluating the exact `2212.07370` 4-graviton wavefunction at the *same* complex null momenta for the two nonzero MHV helicities gives distinct Laurent ratios around $E_T = 0$:
   - `(1,1,1,1)`: $c_{-2}/c_{-3} = -0.647833 + 0.624570i$, $c_{-1}/c_{-3} = -1.179855 - 1.040406i$;
   - `(1,-1,1,-1)`: $c_{-2}/c_{-3} = -1.244341 + 0.176037i$, $c_{-1}/c_{-3} = 0.754907 - 0.463758i$.
   This proves no polarization-independent operator $\hat{\mathcal{D}}(k_i, s, t, u, \partial_{E_T})$ acting *purely on $E_T$ at fixed $M_4^{\mathrm{flat}}$* reproduces the subleading poles (operators differentiating $k_i, s, t, u$ or partial energies $E_P$ could act on polarization contractions).
4. **Mandatory $E=0$ Dirichlet polynomials and boundary-metric contact terms:** Unlike YM/SDG, enforcing $h_P(0)=0$ requires even $E=0$ polynomials $h_P^{(0)}(z)$ (`h0_max_odd_z = 0.0` at orders 2, 3, 4), which couple to $E_\pi\neq 0$ modes to create proper-subset terms $\mathcal{F}(\pi|N+1)$ with $Q\subsetneq W$, $|W\setminus Q|\ge 2$ (`16` nonzero terms at 5pt, alongside `14` full-set terms and `1` nonzero empty-set block $\mathcal{F}(\emptyset|5) = -\frac{k_5^3}{3} u_0^\emptyset$). Probing true on-shell kinematics at 5pt reveals an exact cancellation of the apparent $E_{1,2,5}$ pole in `((1,),(2,))` via $c_4/c_3 = S/(6E) + O(S^2)$ (`|c4/c3 - S/(6E)| = 4.55e-18` at $\epsilon = 10^{-9}$), leaving finite proper-subset contributions (and similarly finite `((1,2),)` and `((1,),)` at $E_{12,5}\to 0$ and $E_{1,5}\to 0$ in standalone on-shell probes; `verify_pc014492.py` verifies `c_4/c_3 = S/(6E) + O(S^2)` directly). Finally, $\mathcal{C}_{N+1}^{\mathrm{bdy}}$ from $\sqrt{g_{(0)}} g_{(0)}^{-1} g_{(3)} g_{(0)}^{-1}$ is mandatory for $S_{N+1}$ permutation symmetry and the diffeomorphism Ward identity.

---

## 4. Verification Summary (all numbers from `verification_results.json`)

All runs execute single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`) using exact 100-digit `mpmath` arithmetic (80 digits for the independent 4D ADM Witten diagrams) and SymPy exact rationals.

### 4.1 Structural, Basis, Action, and Symmetry Checks
| Test | Metric / Quantity | Result |
|---|---|---|
| 4D EH vs ADM + total derivative (SymPy, rational non-diag $\gamma$) | $-\sqrt{g}(R^{(4)}+6) - (\mathcal{L}_{\mathrm{ADM}} + \partial_z[\sqrt{\gamma}(-2/z^3 + \mathrm{tr}A/z^2)])$ | `0` |
| Explicit radial Green's function $G_3(k;z,z')$ vs ODE & `solve_Lk` | ODE res / $\|u(0)\|$ / $\|u_{G_3}(0.7)-u_{L_k}(0.7)\|$ | `7.14e-102` / `3.57e-102` / `1.79e-102` |
| 10/10 Einstein equations at orders 2 and 3 (all 10 words) | $\max(|E_{zz}|,|E_{z\mu}|,|E_{\mu\nu}|)$ | `6.29e-100` |
| Graded basis $\mathcal{B}(E_\pi; |\pi|+|R|)$ at order 4 (5pt) | $\deg$ excess (`hTT`, `hLT`) / $\max|c_1 - E c_0|$ (`hTT`, `hLT`) | `0, 0` / `0.0, 1.14e-99` |
| $E_{zz}$ trace condition $z^{-1}\mathrm{tr}(A_w) \in \mathcal{B}(E_\pi; |\pi|+|R|-1)$ | $\max|\mathrm{tr}A(0)|$ / $\deg$ excess / $\max|f_1 - E f_0|$ | `4.75e-100` / `0` / `1.44e-98` |
| Even $z$-parity of $h^{(0)}$ (orders 2, 3, 4) | $\max$ odd-$z$ coeff | `0.0` |
| Boxed energy-pole formula (5pt: 14 full + 16 proper + 1 empty) | $\max|\mathcal{F}_{\mathrm{box}} - \mathcal{F}_{\mathrm{FG}}|$ / total err / $\mathcal{F}(\emptyset\|5)$ vs $-k_5^3 u_0^\emptyset/3$ / Dirichlet $c_0$ balance | `5.45e-98` / `3.33e-98` / `4.52e-101` / `5.60e-100` |
| Recursive factorization `(12,3,4\|5)`, `(14,2,3\|5)`, `(12,34\|5)`, `(123,4\|5)` | $|\mathcal{F}(\pi\|5) - \mathcal{F}^{\mathrm{unm}}_{a+1}|$ | `0.0`, `7.03e-99`, `7.46e-101`, `0.0` |
| Merged TT polarizations $\varepsilon^{(1)}(12)$, $\varepsilon^{(1)}(123)$ | $\|k\cdot\varepsilon\|$ / $\|\mathrm{tr}(\varepsilon)\|$ | `1.86e-101, 7.14e-102` / `7.67e-99, 4.62e-100` |
| Exact 3pt formula `(+++)`, `(++-)`, `(+--)` | $|\mathcal{M}_3^{\mathrm{FG}} - \mathcal{M}_3^{\mathrm{analytic}}|$ | `1.40e-99`, `1.19e-99`, `8.64e-101` |
| $3\to 2$ Maldacena soft theorem ($\lambda=10^{-15}$) | rel. err (linear / exponential metric) | `5.85e-15` / `1.95e-15` |
| 4pt match vs `2212.07370` (all 4 helicities, **2 kinematic pts**) | $\max|(3/4)\mathcal{M}_4^{\mathrm{exp}}/\psi_4^{\mathrm{BGJPS}} - 1|$ / $\max S_4$ err (`lin`) | `9.82e-99` (pt1), `4.27e-99` (pt2) / `8.34e-98` |
| Exact $I_{\mathrm{ER}} = I_{2,2}^{\mathrm{Mei}}$ & linear $h_{12}^{\mathrm{TT}}$ coeffs | $|I_{\mathrm{ER}}-I_{\mathrm{Mei}}|$ / $c_0$ err / $c_2$ err | `2.86e-101` / `1.54e-100` / `1.45e-100` |
| 5pt $S_5$ permutation symmetry ($1\leftrightarrow 5$) | `(+++++)`, `(++++-)`, `(+++--)` | `1.39e-96`, `9.91e-97`, `6.71e-98` |
| 5pt diffeomorphism Ward identity ($\nabla_{(0)}^\mu T_{\mu\nu}=0$, $O(\epsilon_1\cdots\epsilon_4)$) | $\|T^{\mu\nu}-T^{\nu\mu}\|$ / $|\mathrm{div}T-\Gamma T|$ ($\nu=0,1,2$; $|\mathrm{div}T|=15.0,16.5,5.9$) | `1.01e-98` / `9.05e-98, 8.65e-98, 3.21e-98` |

### 4.2 Independent 4D ADM Witten Diagrams ($N+1 = 3, 4, 5$)
Computed independently by plugging only $\gamma^{(1)}$ and $\gamma^{(2)}$ (with the explicit piecewise radial Green's function $G_3(k;z,z')$, no `solve_Lk`, no $\gamma^{(3)}$, no $\gamma^{(4)}$, no $g_{(3)}$ extraction) directly into $S_{\mathrm{ren}}[\gamma]$ (the exact $2n+1$ theorem yields all tree-level Witten diagrams at 3pt, 4pt, and 5pt):

| $N+1$ | Helicities | $S_{\mathrm{Witten}} / \mathcal{M}_{\mathrm{FG}}$ | $\|S_{\mathrm{Witten}} + \frac{3}{2}\mathcal{M}_{\mathrm{FG}}\|$ | $\|1/\epsilon\text{ div}\|$ | $\|\log\epsilon\text{ div}\|$ | Time |
|---:|---|---|---:|---:|---:|---:|
| 3 | `(+,+,+)` | `-1.5 - 2.15e-80j` | `2.43e-78` | `0.0` | `1.08e-78` | 1.4s |
| 3 | `(+,+,-)` | `-1.5 + 5.32e-81j` | `3.90e-80` | `0.0` | `1.43e-79` | 1.3s |
| 3 | `(+,-,-)` | `-1.5 + 5.04e-81j` | `1.06e-79` | `0.0` | `2.07e-79` | 1.3s |
| 4 | `(+,+,+,+)` | `-1.5 + 4.93e-79j` | `9.93e-78` | `3.82e-80` | `6.49e-78` | 9.0s |
| 4 | `(+,+,+,-)` | `-1.5 - 3.13e-79j` | `1.36e-78` | `3.33e-81` | `1.30e-78` | 9.0s |
| 4 | `(+,+,-,-)` | `-1.5 - 2.21e-80j` | `2.09e-78` | `0.0` | `1.55e-78` | 9.0s |
| 4 | `(+,-,+,-)` | `-1.5 + 1.14e-79j` | `2.50e-78` | `9.43e-81` | `1.86e-78` | 8.9s |
| 5 | `(+,+,+,+,+)` | `-1.5 + 1.43e-79j` | `3.67e-76` | `0.0` | `3.53e-76` | 65.8s |
| 5 | `(+,+,+,+,-)` | `-1.5 - 4.18e-78j` | `2.27e-76` | `0.0` | `8.32e-77` | 66.1s |
| 5 | `(+,+,+,-,-)` | `-1.5 + 8.33e-81j` | `6.40e-78` | `0.0` | `5.67e-78` | 65.8s |

### 4.3 Flat-Space Leading-Pole KLT Theorem ($a = 2, 3, 4$)
Note: `make_null_momenta(n)` produces complex 4D null momenta with negative energy components on some legs, so `(1,1,1,1)` at 4pt is MHV `++--`, `(1,-1,1,-1)` is MHV `+-+-`, and `(1,-1,1,-1,1)` at 5pt is non-vanishing 5-graviton MHV. `res_raw` denotes $3\,\mathrm{Res}_{E_{\pi,N+1}^{-a}} \mathcal{F}(\pi|N+1)$.

| Channel / Partition | $a$ | Ratio to $(\prod k)\cdot\mathrm{KLT}_{a+1}[A^{\mathrm{BG}}, A^{\mathrm{BG}}]$ | Expected |
|---|---:|---|---|
| 3pt `(+,+,+)` | 2 | `1.0 + 2.46e-101j` (unit $A_3$ norm) | `+1` |
| 4pt `(1,1,1,1)` `res_raw` | 3 | `-0.125 - 3.71e-102j` | `-2!/16 = -1/8` |
| 4pt `(1,-1,1,-1)` `res_raw` | 3 | `-0.125 - 4.32e-102j` | `-1/8` |
| 4pt direct on-shell $E_T^3\mathcal{M}_4^{\mathrm{exp}}$ ($d=10^{-14}$) | 3 | `-0.04166666666666691 - 4.79e-16j` | `-1/24` |
| 5pt `(1,-1,1,-1,1)` `res_raw` | 4 | `0.09375 + 1.27e-94j` | `+3!/64 = +3/32` |
| 5pt direct on-shell $E_T^4\mathcal{M}_5$ ($d=10^{-12}$) | 4 | `0.03125000000004589 + 1.29e-13j` | `+1/32` |
| 5pt merged `(12,3,4\|5)` `res_raw` | 3 | `-0.125 + 1.31e-102j` | `-1/8` |
| 5pt merged `(12,34\|5)` `res_raw` | 2 | `1.0 + 1.34e-100j` (unit $A_3$ norm) | `+1` |
| 5pt merged `(123,4\|5)` `res_raw` | 2 | `1.0 + 3.56e-101j` (unit $A_3$ norm) | `+1` |

---

## 5. Reproduction Command and Files

In `./submission/PC-014492/`:
- [fg_perturbiner.py](file://fg_perturbiner.py) — exact symbolic-energy FG perturbiner solver (`ZFunc`, `solve_Lk`, `FGSolver`, `correlator_from_fg`).
- [verify_pc014492.py](file://verify_pc014492.py) — self-contained verification script covering all 8 test suites (pass `--fast` to run 1 of 3 five-point Witten helicities).
- [graviton-quartic-WFC.txt](file://graviton-quartic-WFC.txt) — published 14 kB ancillary file from `arXiv:2212.07370` (Bonifacio et al. 2022) used solely as the independent 4-point benchmark.
- [verification_results.json](file://verification_results.json) — exact outputs produced by the full run (`401.23 s`, exit code `0`).

Exact command to reproduce (1 CPU thread, ~6m42s full run):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 ./submission/PC-014492/verify_pc014492.py
```

---

## 6. Opened Sources

Only papers opened and read during this work are cited below:
1. H. Gomez, R. Lipinski Jusinskas, A. Lipstein, and C. Lopez-Arcos, *On the amplitude expansion of gluon correlators in $\mathrm{AdS}_4$*, `arXiv:2606.23776` (Jun 2026) — full `main_v9.tex` read (labels `\label{eq:YM3pt}`, `\label{eq:YM4pt}`, `\label{eq:2particle-merged}`, `\label{eq:YM-BG}`, `\label{eq:YM-mergedpol}`, `\label{eq:ym-Npcorrelator}`).
2. H. Gomez, R. Lipinski Jusinskas, A. Lipstein, and C. Lopez-Arcos, *All-multiplicity $\mathrm{AdS}_4$ correlators in the self-dual sector*, `arXiv:2610.32957` (Oct 2026) — full `sd.tex` read (labels `\label{eq:SDG-vertex}`, `\label{eq:SDG-new-correlator}`, `\label{eq:SDYM-BCJ}`).
3. J. Mei, *Amplitude Bootstrap in (Anti) de Sitter Space And The Four-Point Graviton from Double Copy*, `arXiv:2305.13894` (2023/2024) — full `MM-Bootstrap.tex` read (labels `\label{eq:kinematic numerator}`, `\label{eq:C/K}`, `\label{eq:4pt-gravitondc}`, `\label{eq:4ptgravitycorrection}`).
4. J. Bonifacio, H. Goodhew, A. Joyce, E. Pajer, and D. Stefanyszyn, *The graviton four-point function in de Sitter space*, `arXiv:2212.07370` (Dec 2022) — `arxiv-v1.tex` (selected sections/lines), `anc/README.txt`, and `anc/graviton-quartic-WFC.txt` read.
5. C. Hasuwannakit and K. Krasnov, *Berends–Giele currents of self-dual Yang–Mills and gravity in $\mathrm{AdS}_4$*, `arXiv:2612.18639` (Dec 2026) — `ds_bg.tex` introduction/setup and discussion/bibliography inspected.
6. S. He, J. Mei, and Y. Mo, *All-plus Yang–Mills and gravity wavefunctions in de Sitter space*, `arXiv:2610.34261` (Oct 2026) — abstract and introduction inspected (`All_plus_gluon_graviton_v2.tex` lines 466–505; sewing-tree representation plus local gravitational Chern–Simons term through 7pt in the all-plus sector).
7. J. Mei and Y. Mo, *On-shell Bootstrap for n-gluons and gravitons scattering in (A)dS, Unitarity and Soft limit*, `arXiv:2402.09111` (Feb 2024) — arXiv abstract page inspected (recursive Mellin–Momentum bootstrap including 5-graviton amplitudes with contact terms fixed by flat-space and soft limits).
8. A. Ansari, S. Jain, and Dhruva K. S., *$\mathrm{AdS}_4$ Boundary Wightman functions in Twistor Space: Factorization, Conformal blocks and a Double Copy*, `arXiv:2512.04172` (Dec 2025) — arXiv abstract page inspected (four-point real-time Wightman functions and double copy in $\mathrm{AdS}_4$ twistor space).

*(Additional related preprints inspected by arXiv abstract page only during triage, not cited for technical claims: `arXiv:2610.32956`, `arXiv:2612.07858`, `arXiv:2612.07959`.)*
