# Spontaneous $\Theta_{II}$ Orbital Loop Currents in the Skewed-Kagome Cu–O Hubbard Model (PC-008263)

**Verdict scope:** **`partial`**. We obtain (i) a rigorous, non-perturbative $t'\to\infty$ asymptotic suppression theorem showing that the spontaneous $\Theta_{II}$ order parameter vanishes as $m_{\Theta_{II}}(t') = O(t_{pd}/\sqrt{t'}) \to 0$ (and $O(t_{pd}^2/t')$ under Lieb–Wu convexity) uniformly in system size for *both* O–O hopping signs $\pm t'$; (ii) a complete sign-convention audit separating the Kung et al. (`arXiv:1408.6231`) direct-hopping ($0$-flux triangle, $-t'$) model from the Weber–Giamarchi–Varma (`arXiv:1305.7275`) Cu-$4s$-reversed ($\pi$-flux triangle, $+t'$) model; (iii) unrestricted Hartree–Fock (HF), exact $4\times 4$ imaginary bond-order Stoner analysis, and $2\times 2$-supercell $(\pi,\pi)$ AFM competition scans (validated by a self-consistent spontaneous-$\Theta_{II}$ positive control); and (iv) restarted-Lanczos exact diagonalization (ED) on $\mathrm{Cu}_4\mathrm{O}_8$ ($n_h = 1.25$ sweep, $t'\in[0.65,12]$ eV) and the full $\mathrm{Cu}_8\mathrm{O}_{16}$ cluster ($\dim = 56{,}455{,}938$, exact $12.5\%$ hole doping $n_h = 1.125$), including momentum scans, real-space current–current correlators, staggered-flux susceptibility $\chi_{\Delta\phi}/N_c$, and the undistorted-square Kung benchmark ($\Delta\phi = 0, 0.5\pi$).

**Main conclusion:** For the problem's direct-hopping Kung parameter set ($s=+1$, $-t'$ on $(\bar{1}10)$ bonds, $t_{110}=0$), we find **no signature of spontaneous $\Theta_{II}$ order anywhere in $t'\ge 0.65$ eV**:
- In HF/Stoner ($N_c = 576$), the $\Theta_{II}$ Stoner product $\frac{1}{2}V_{pd}\chi_{B,\Theta_{II}}$ decreases monotonically from $0.0839$ ($t'=0.65$ eV, $V_{pd}^{c,\mathrm{Fock}}=14.31$ eV, $12\times$ above $V_{pd}=1.2$ eV) to $0.0028$ ($t'=12$ eV, $V_{pd}^{c,\mathrm{Fock}}=431.2$ eV).
- In ED at exact $12.5\%$ doping ($\mathrm{Cu}_8\mathrm{O}_{16}$), the staggered-flux susceptibility $\chi_{\Delta\phi}/N_c$ is **strictly diamagnetic** ($\chi_{\Delta\phi}/N_c = -0.1853, -0.3637, -0.4734, -0.3627\,\mathrm{eV}^{-1}$ at $t'=0.65, 1.50, 3.00, 6.00$ eV), the Cu–O/O–O cross-correlator $S_{dp,pp}$ is strictly negative (anti-aligned), $S_{\Theta_{II}}(\mathbf{q}=0)$ **shrinks by $2.8\%\text{–}47.1\%$** (and $S_{dp}$ shrinks by $19\%\text{–}39\%$) from $\mathrm{Cu}_4\mathrm{O}_8$ to $\mathrm{Cu}_8\mathrm{O}_{16}$, and the farthest real-space correlator at $d^2=4$ decays by $259\times\text{–}836\times$ on $j_4$ (and is $0.00000$ at $t'=0.65$ eV).
- By sharp contrast, **reversing the O–O hopping sign** ($s=-1$, Weber $\pi$-flux triangle) flips *every* linear and correlation indicator: $\chi_{\Delta\phi}/N_c$ turns strongly **paramagnetic** ($+0.2564$ at $t'=0.65$ eV, $+0.6696$ at $t'=2.00$ eV on $\mathrm{Cu}_8\mathrm{O}_{16}$; peaking at $+4.5446$ noninteracting at $t'=2.8$ eV and $+2.6446$ on $\mathrm{Cu}_4\mathrm{O}_8$ at $t'=3.0$ eV), $S_{dp,pp}$ flips positive (aligned), and the HF $\Theta_{II}$ Stoner product jumps to $0.8575$ ($V_{pd}^{c,\mathrm{Fock}} = 1.40$ eV) at $t'=2.00$ eV (though still beaten by $>1.1$ eV by HF ferromagnetism and $(\pi,\pi)$ AFM, and still decaying by $2903\times$ on $j_4$ at $d^2=4$ in $\mathrm{Cu}_8\mathrm{O}_{16}$ ED).

**Why `partial`:** Our $t'\to\infty$ theorem proves only $\lim_{t'\to\infty} m_{\Theta_{II}}(t') = 0$ (not $m_{\Theta_{II}}(t') = 0$ identically for every finite $t'\ge 0.65$ eV), while HF neglects strong correlations and ED reaches only $N_c = 8$. Ruling out (or discovering) a tiny correlated $\Theta_{II}$ phase at finite intermediate $t'\in[0.65, 6]$ eV in the $T=0$ thermodynamic limit remains open.

---

## 1. Model Definition & Exact Parameter Set

Following Kung et al. (`arXiv:1408.6231`, *PRB* **90**, 224507 (2014), Sec. II Eq. (1) and Sec. VI), the planar 3-orbital $\mathrm{CuO}_2$ Hubbard Hamiltonian in the **hole representation** (basis $d_{\mathbf{R}}$ at $\mathbf{R}$, $p^x_{\mathbf{R}}$ at $\mathbf{R}+\frac{1}{2}\hat x$, $p^y_{\mathbf{R}}$ at $\mathbf{R}+\frac{1}{2}\hat y$; $a=1$, $\hbar=1$) is:
$$
\begin{aligned}
H =\;& -t_{pd}\sum_{\mathbf{R},\sigma}\Big[d^\dagger_{\mathbf{R}\sigma}(p^x_{\mathbf{R}\sigma}+p^x_{\mathbf{R}-\hat x,\sigma}+p^y_{\mathbf{R}\sigma}+p^y_{\mathbf{R}-\hat y,\sigma})+\mathrm{h.c.}\Big]\\
&- s\,t'\sum_{\mathbf{R},\sigma}\Big[(p^{y\dagger}_{\mathbf{R}\sigma}p^x_{\mathbf{R}\sigma}+p^{y\dagger}_{\mathbf{R}-\hat y,\sigma}p^x_{\mathbf{R}-\hat x,\sigma})+\mathrm{h.c.}\Big]\\
&- s\,t_{110}\sum_{\mathbf{R},\sigma}\Big[(p^{y\dagger}_{\mathbf{R}-\hat y,\sigma}p^x_{\mathbf{R}\sigma}+p^{y\dagger}_{\mathbf{R}\sigma}p^x_{\mathbf{R}-\hat x,\sigma})+\mathrm{h.c.}\Big]\\
&+ \Delta\sum_{j\in p,\sigma} n^p_{j\sigma}
+ U_{dd}\sum_i n^d_{i\uparrow}n^d_{i\downarrow}
+ U_{pp}\sum_j n^p_{j\uparrow}n^p_{j\downarrow}
+ V_{pd}\sum_{\langle i,j\rangle,\sigma\sigma'} n^d_{i\sigma}n^p_{j\sigma'},
\end{aligned}
\tag{1}
$$
with parameters (in eV): $t_{pd} = 1.5$, $\Delta = \epsilon_p - \epsilon_d = 3.6$ ($\epsilon_d = 0$), $U_{dd} = 10.5$, $U_{pp} = 4.0$, $V_{pd} = 1.2$, and hole filling $n_h = 1.125$ ($12.5\%$ hole doping). The skewed-kagome limit sets $t_{110} = 0$ and keeps only the $(\bar{1}10)$ O–O hopping $t' \ge 0.65$ eV. Here $s = +1$ is the direct-hopping Kung convention (the problem statement) and $s = -1$ is the reversed-sign Weber–Giamarchi–Varma control.

To probe the $\Theta_{II}$ channel directly (preserving translations and $C_4 T$, breaking $T$ and $C_4$), we introduce the staggered flux $\Delta\phi = 3\phi$ (Kung Sec. VI Eq. (3) with $\phi_{pd}=\phi_{pp}=\phi$, NE triangle CCW $d_{\mathbf{R}}\to p^x_{\mathbf{R}}\to p^y_{\mathbf{R}}\to d_{\mathbf{R}}$ and SW triangle CW $d_{\mathbf{R}}\to p^x_{\mathbf{R}-\hat x}\to p^y_{\mathbf{R}-\hat y}\to d_{\mathbf{R}}$):
$$
\begin{aligned}
\text{bond }0:\;& p^{x\dagger}_{\mathbf{R}}d_{\mathbf{R}}\;(-t_{pd}e^{i\phi}), &
\text{bond }1:\;& p^{x\dagger}_{\mathbf{R}-\hat x}d_{\mathbf{R}}\;(-t_{pd}e^{i\phi}),\\
\text{bond }2:\;& d^\dagger_{\mathbf{R}}p^y_{\mathbf{R}}\;(-t_{pd}e^{i\phi}), &
\text{bond }3:\;& d^\dagger_{\mathbf{R}}p^y_{\mathbf{R}-\hat y}\;(-t_{pd}e^{i\phi}),\\
\text{bond }4:\;& p^{y\dagger}_{\mathbf{R}}p^x_{\mathbf{R}}\;(-st'e^{i\phi}), &
\text{bond }5:\;& p^{y\dagger}_{\mathbf{R}-\hat y}p^x_{\mathbf{R}-\hat x}\;(-st'e^{i\phi}).
\end{aligned}
\tag{2}
$$
For each directed bond $(a\leftarrow b)$ with hopping $h_{ab} a^\dagger b + h_{ab}^* b^\dagger a$, the gauge-invariant hole current operator is $j_{a\leftarrow b} = i\sum_\sigma(h_{ab} a^\dagger_\sigma b_\sigma - h_{ab}^* b^\dagger_\sigma a_\sigma)$, so $\partial H/\partial(\Delta\phi) = \frac{1}{3}\sum_{\mathbf{R}}\sum_{k=0}^5 j_k(\mathbf{R}) = 2\sum_{\mathbf{R}} J_{\Theta_{II}}(\mathbf{R})$, where $J_{\Theta_{II}} := \frac{1}{6}\sum_{k=0}^5 j_k$. We define the **staggered-flux susceptibility** per unit cell by
$$
\chi_{\Delta\phi} := -\frac{1}{N_c}\left.\frac{\partial^2 E_0(\Delta\phi)}{\partial(\Delta\phi)^2}\right|_{\Delta\phi=0},
\tag{3}
$$
so $\chi_{\Delta\phi} > 0$ is **paramagnetic** (flux lowers the energy, favoring $\Theta_{II}$) and $\chi_{\Delta\phi} < 0$ is **diamagnetic** (flux raises the energy, resisting $\Theta_{II}$). This is distinct from the positive-semidefinite static imaginary bond-order susceptibility $\chi_{B,\Theta_{II}}$ used in the HF Stoner criterion (§4).

The Bloch Hamiltonian ($3\times 3$ in basis $(d, p^x, p^y)$) is:
$$
H(\mathbf{k};\phi) = \begin{pmatrix}
0 & -t_{pd}e^{-i\phi}(1+e^{-ik_x}) & -t_{pd}e^{+i\phi}(1+e^{-ik_y}) \\
\text{h.c.} & \Delta & -st'e^{-i\phi}(1+e^{i(k_x-k_y)}) - st_{110}(e^{ik_x}+e^{-ik_y}) \\
\text{h.c.} & \text{h.c.} & \Delta
\end{pmatrix}.
\tag{4}
$$
The CCW phase product around the NE triangle $(d\to p^x\to p^y\to d)$ is $H_{10}^{(0)} H_{21}^{(0)} H_{02}^{(0)} = -s\,t_{pd}^2 t'\,e^{+i\Delta\phi}$, and the CW phase product around the SW triangle is likewise $-s\,t_{pd}^2 t'\,e^{+i\Delta\phi}$ (exact staggered $\pm\Delta\phi$ flux).

---

## 2. Exact Sign-Convention Audit

Reproduced by [01_sign_and_tinf.py](file://01_sign_and_tinf.py) → [data_01_sign_and_tinf.json](file://data_01_sign_and_tinf.json):

1. **Checkerboard gauge equivalence (standard orbital phases $\equiv$ uniform $-t_{pd}, -t_{pp}$):** Starting from the Slater–Koster $d_{x^2-y^2}, p_x, p_y$ hole signs ($d_{\mathbf{R}}\!\to\!p^x_{\mathbf{R}}: -t_{pd}$, $d_{\mathbf{R}}\!\to\!p^x_{\mathbf{R}-\hat x}: +t_{pd}$, $d_{\mathbf{R}}\!\to\!p^y_{\mathbf{R}}: +t_{pd}$, $d_{\mathbf{R}}\!\to\!p^y_{\mathbf{R}-\hat y}: -t_{pd}$; $p^x_{\mathbf{R}}\!\to\!p^y_{\mathbf{R}}: +t_{pp}$, $p^x_{\mathbf{R}}\!\to\!p^y_{\mathbf{R}-\hat y}: -t_{pp}$, $p^x_{\mathbf{R}-\hat x}\!\to\!p^y_{\mathbf{R}}: -t_{pp}$, $p^x_{\mathbf{R}-\hat x}\!\to\!p^y_{\mathbf{R}-\hat y}: +t_{pp}$), the unitary gauge transformation
   $$g_d(\mathbf{R}) = g_{p_x}(\mathbf{R}) = (-1)^{R_x+R_y}, \qquad g_{p_y}(\mathbf{R}) = -(-1)^{R_x+R_y}$$
   maps every Cu–O bond to $-t_{pd}$ and every O–O bond to $-t_{pp}$ (verified explicitly on all 8 bond types across a $2\times 2$ cell). Thus **Kung et al. (`1408.6231` Eq. (1)) is identically the standard Slater–Koster direct-hopping convention** ($s=+1$).
2. **Comparison with Weber–Giamarchi–Varma (`1305.7275`):** In `arXiv:1305.7275` (*PRL* **112**, 117001 (2014), Eq. (1) and Supplementary Sec. I), integrating out the unoccupied Cu $4s$ orbital introduces $t'_{pp}=1.0$ eV and reverses the effective nearest-neighbor O–O sign ($t_{pp}=-0.3,-0.5$ eV with $+t_{ij}$, $U_d=8, U_p=2, V_{dp}=1, |t_{dp}|=1.4$, $\Delta\le 1$ eV). In the uniform-sign gauge of Eq. (1), that sign reversal corresponds to **$s = -1$**, flipping the gauge-invariant triangle flux product $P_\triangle^{\mathrm{hole}} = (-t_{pd})(-st_{pp})(-t_{pd})$.
3. **Single Cu–O–O triangle spectrum ($t_{pd}=1.5, t_{pp}=0.65, \Delta=3.6$ eV):**
   - **Kung direct ($s=+1$, $0$-flux triangle):** $P_\triangle^{\mathrm{hole}} = -1.4625\,\mathrm{eV}^3 < 0$; eigenvalues **`[-1.108723, 4.058723, 4.250000]` eV**.
   - **Weber reversed ($s=-1$, $\pi$-flux triangle):** $P_\triangle^{\mathrm{hole}} = +1.4625\,\mathrm{eV}^3 > 0$; eigenvalues **`[-0.877603, 2.950000, 5.127603]` eV** (frustrated, raising the lowest triangle level by $0.231$ eV).
4. **Pure-gauge remark at $t'=t_{110}=0$:** When all O–O hoppings vanish, every elementary plaquette is a 4-bond Cu–O square carrying zero net staggered flux ($\phi - \phi + \phi - \phi = 0$), and the unitary transformation $p^x_{\mathbf{R}}\to e^{+i\phi}p^x_{\mathbf{R}}$, $p^y_{\mathbf{R}}\to e^{-i\phi}p^y_{\mathbf{R}}$ removes $\phi$ from all four Cu–O bonds in Eq. (2) simultaneously. Thus nonzero O–O hopping is essential for $\Theta_{II}$ flux to be physically observable.

---

## 3. 1D-Chain Topology & Exact $t'\to\infty$ Asymptotic Suppression Theorem

### 3.1 Exact Skewed-Kagome Lattice Topology
Setting $t_{110}=0$ leaves only two O–O bonds per cell: $p^x_{\mathbf{R}}\leftrightarrow p^y_{\mathbf{R}}$ (bond 4) and $p^x_{\mathbf{R}}\leftrightarrow p^y_{\mathbf{R}+\hat x-\hat y}$ (bond 5 shifted by $+\hat x$). Thus every O site has degree exactly $2$ in the O–O subgraph, which decomposes into **disjoint uniform 1D tight-binding chains** running along $(-\hat x+\hat y)$ (conserving $R_x+R_y$), bridged by Cu $d$ sites — *not* isolated dimers:
$$\cdots \leftrightarrow p^x_{\mathbf{R}} \leftrightarrow p^y_{\mathbf{R}} \leftrightarrow p^x_{\mathbf{R}-\hat x+\hat y} \leftrightarrow p^y_{\mathbf{R}-\hat x+\hat y} \leftrightarrow \cdots$$
Because the chain alternates $p^x$ and $p^y$, every periodic cycle has **even length** (e.g., $2L$ O sites on an $L\times L$ torus, or $4$ O sites on $\mathrm{Cu}_8\mathrm{O}_{16}$). Hence on the decoupled chains ($t_{pd}=0$), the sign $s=\pm 1$ is gauged away by $p^y \to -p^y$, giving dispersion $\varepsilon(q) = \Delta - 2t'\cos q$ ($q\in(-\pi,\pi]$). At $n_h = 1.125 = 9/8$ holes per cell ($2N_c$ O sites), placing all holes on oxygen gives site density $n_O = n_h/2 = 9/16 = 0.5625$ ($n_O/2 = 9/32$ per spin), Fermi wavevector
$$k_F = \frac{n_h\pi}{4} = \frac{9\pi}{32} = 0.28125\pi, \qquad \cos k_F = 0.634393284,$$
and Cu-emptying threshold $t'_c = \Delta/(2\cos k_F) = 2.8374$ eV (noninteracting) and $(\Delta + U_{pp})/(2\cos k_F) = 5.9900$ eV (shifted by $U_{pp}$).

### 3.2 Rigorous $t'\to\infty$ Suppression Theorem (Both Signs $s=\pm 1$)

> **Theorem 1 (Elementary asymptotic suppression, zero unproven assumptions).** Let $t_{110}=0$, $s\in\{+1,-1\}$, fixed $t_{pd}, \Delta, U_{dd}, U_{pp}, V_{pd}\ge 0$, and $n_h\in(0,2)$ ($N = n_h N_c$ holes). Define $\gamma(t') := 2t'\cos k_F - \Delta$. For every $t' > t'_c = \Delta/(2\cos k_F)$, in the thermodynamic limit $N_c\to\infty$ (and uniformly in $N_c$ up to $O(t'/L_{\mathrm{chain}})$ shell rounding on finite periodic chains):
> 1. **Copper depletion:**
>    $$\frac{\langle \hat N_d\rangle}{N_c} \le \min\!\left\{n_h,\; \frac{n_h^2 U_{pp}}{4\gamma(t')} + \frac{32\,t_{pd}^2 n_h}{\gamma(t')^2}\right\} = O\!\left(\frac{1}{t'}\right) \xrightarrow{t'\to\infty} 0.$$
> 2. **Cu–O current and two-point correlator bounds:** For every Cu–O bond $b=(d_i,p_j)$,
>    $$|\langle j_{dp}(b)\rangle| \le 2\sqrt{2}\,t_{pd}\sqrt{\langle n^d_i\rangle}.$$
>    For any pair of Cu–O bonds $b=(d_i,p_j)$, $b'=(d_{i'},p_{j'})$ with no shared site ($i\neq i'$, $j\neq j'$),
>    $$|\langle j_{dp}(b)\,j_{dp}(b')\rangle| \le 4\,t_{pd}^2\!\left(\sqrt{\langle n^d_i n^d_{i'}\rangle}+\sqrt{\langle n^d_i\rangle\langle n^d_{i'}\rangle}\right),$$
>    so in any translation-invariant state, $\limsup_{N_c\to\infty}\frac{1}{N_c}S_{dp}(\mathbf{q}=0) \le 4t_{pd}^2(\sqrt{2\langle n^d\rangle}+\langle n^d\rangle) = O(t_{pd}^2/\sqrt{t'})\to 0$.
> 3. **Exact Kirchhoff bound on the spontaneous $\Theta_{II}$ order parameter:** Define $H_h = H - h\sum_{\mathbf{R}} J_{\Theta_{II}}(\mathbf{R})$ and $m_{\Theta_{II}}(t') := \lim_{h\to 0^+}\lim_{N_c\to\infty}\langle J_{\Theta_{II}}\rangle_{N_c,h}$ (assuming the thermodynamic/pinning limit exists, or with $\limsup$). Then for every $t' > t'_c$,
>    $$|m_{\Theta_{II}}(t')| \le 2\sqrt{2}\,t_{pd}\sqrt{\frac{n_h^2 U_{pp}}{4\gamma(t')} + \frac{32\,t_{pd}^2 n_h}{\gamma(t')^2}} = O\!\left(\frac{t_{pd}}{\sqrt{t'}}\right) \xrightarrow{t'\to\infty} 0.$$
>    The same bound holds for the staggered O–O chain-current order parameter $\langle J_{pp}\rangle = \frac{1}{2}\langle j_4+j_5\rangle$.

**Proof.**
Write $H = H_{pp} + H_{pd} + H_{\mathrm{int}}$, where $H_{pp}$ contains the O–O hopping and $\Delta\hat N_p$, $\epsilon_d=0$, and $H_{\mathrm{int}}\ge 0$.
*(1)* **Trial upper bound:** Let $|\Phi_{\mathrm{tr}}\rangle$ be the noninteracting $N$-hole Fermi sea of the decoupled 1D O chains (with $\hat N_d=0$, uniform spin densities $\langle n^p_{j\sigma}\rangle = n_h/4$, and $N_\uparrow=N_\downarrow=N/2$, up to $O(1)$ for odd $N$). Then $\langle H_{pd}\rangle = 0$ and Wick factorization yields $\langle D_p\rangle = 2N_c (n_h/4)^2 = \frac{n_h^2}{8}N_c$, so
$$E_0 \le E_{pp}^{(0)}(N) + \frac{n_h^2 U_{pp}}{8}N_c.$$
**Lower bound:** Let $\mu_0 = \Delta - 2t'\cos k_F = -\gamma(t') < 0$ (the TDL Fermi level of $H_{pp}$ at filling $N$). Since every level of $H_{pp}$ below $\mu_0$ is filled and every level above $\mu_0$ is empty in $|\Phi_{\mathrm{tr}}\rangle$, $|\Phi_{\mathrm{tr}}\rangle$ minimizes $H_{pp} - \mu_0\hat N_p$ across *all* particle numbers and spin sectors: $\langle H_{pp} - \mu_0\hat N_p\rangle_\Psi \ge E_{pp}^{(0)}(N) - \mu_0 N + o(N_c)$. Using $\hat N_p = N - \hat N_d$ and dropping $H_{\mathrm{int}}\ge 0$ gives
$$E_0 \ge E_{pp}^{(0)}(N) + \gamma(t')\langle\hat N_d\rangle_\Psi + \langle H_{pd}\rangle_\Psi - o(N_c).$$
Write $H_{pd} = -t_{pd}\sum_{i,\sigma}(d^\dagger_{i\sigma}A_{i\sigma} + \mathrm{h.c.})$ with $A_{i\sigma} = \sum_{j\in\partial i} c_{j\sigma}$. For any $\alpha > 0$, Cauchy–Schwarz gives $|\langle d^\dagger_{i\sigma}A_{i\sigma} + \mathrm{h.c.}\rangle| \le \alpha\langle n^d_{i\sigma}\rangle + \alpha^{-1}\langle A^\dagger_{i\sigma}A_{i\sigma}\rangle$. Since $|\partial i|=4$, $A^\dagger_{i\sigma}A_{i\sigma} \le 4\sum_{j\in\partial i} n^p_{j\sigma}$, and each O site touches exactly $2$ Cu sites, so $\sum_{i,\sigma} A^\dagger_{i\sigma}A_{i\sigma} \le 8\hat N_p \le 8N$. Thus $|\langle H_{pd}\rangle_\Psi| \le t_{pd}(\alpha\langle\hat N_d\rangle_\Psi + 8N/\alpha)$. Setting $\alpha = \gamma/(2t_{pd})$ yields $\frac{\gamma}{2}\langle\hat N_d\rangle_\Psi \le \frac{n_h^2 U_{pp}}{8}N_c + \frac{16t_{pd}^2 n_h}{\gamma}N_c + o(N_c)$, proving (1).

*(2)* For $b=(d_i,p_j)$, $|\langle d^\dagger_{i\sigma}c_{j\sigma}\rangle| \le \|d_{i\sigma}\Psi\|\|c_{j\sigma}\Psi\| \le \sqrt{\langle n^d_{i\sigma}\rangle}$ (as $n^p_{j\sigma}\le 1$). Summing over $\sigma=\uparrow,\downarrow$ and h.c., and using $\sqrt{n_{d\uparrow}}+\sqrt{n_{d\downarrow}}\le\sqrt{2n_d}$, gives $|\langle j_{dp}(b)\rangle|\le 2\sqrt{2}\,t_{pd}\sqrt{\langle n^d_i\rangle}$. For $b=(d_i,p_j)$ and $b'=(d_{i'},p_{j'})$ with all 4 sites distinct, anticommuting $d^\dagger$ to the left and $d$ to the right yields four terms:
$$-d^\dagger_{i\sigma}d^\dagger_{i'\sigma'}c_{j\sigma}c_{j'\sigma'},\quad -d^\dagger_{i\sigma}c_{j\sigma}c^\dagger_{j'\sigma'}d_{i'\sigma'},\quad -d^\dagger_{i'\sigma'}c^\dagger_{j\sigma}c_{j'\sigma'}d_{i\sigma},\quad +c^\dagger_{j\sigma}c^\dagger_{j'\sigma'}d_{i'\sigma'}d_{i\sigma}.$$
Applying Cauchy–Schwarz to each term (bounding the $c$-operator norms by $1$) gives $2\sum_{\sigma\sigma'}\sqrt{\langle n^d_{i\sigma}n^d_{i'\sigma'}\rangle} + 2(\sum_\sigma\sqrt{\langle n^d_{i\sigma}\rangle})(\sum_{\sigma'}\sqrt{\langle n^d_{i'\sigma'}\rangle}) \le 4\sqrt{\langle n^d_i n^d_{i'}\rangle} + 4\sqrt{\langle n^d_i\rangle\langle n^d_{i'}\rangle}$. Since $n^d_{i'}\le 2$, $\langle n^d_i n^d_{i'}\rangle \le 2\langle n^d_i\rangle$; the $O(N_c)$ overlapping-site pairs in $S_{dp}(\mathbf{q}=0)/N_c$ contribute only $O(t_{pd}^2/N_c)\to 0$.

*(3)* Since $H_{\mathrm{int}}$ commutes with $n^p_x(\mathbf{R})$ and $n^p_y(\mathbf{R})$, the exact Heisenberg stationarity condition $\langle i[H_h, n^p_{x,y}(\mathbf{R})]\rangle_{N_c,h} = 0$ in a $\mathbf{q}=0$ state gives exact Kirchhoff conservation up to the bounded local commutator of the pinning term:
$$\langle j_4 + j_5\rangle_{N_c,h} = \langle j_0 + j_1\rangle_{N_c,h} + h\,c^{(x)}_{N_c,h} = \langle j_2 + j_3\rangle_{N_c,h} + h\,c^{(y)}_{N_c,h},$$
with $|c^{(x,y)}_{N_c,h}| \le C(t_{pd}+t')$ uniformly in $N_c$. Hence $\langle J_{\Theta_{II}}\rangle_{N_c,h} = \frac{1}{2}\langle j_0+j_1\rangle_{N_c,h} + O(h(t_{pd}+t'))$. Adding the pinning field also perturbs the variational inequality in (1) only by $O(|h|(t_{pd}+t')N_c)$. Taking $N_c\to\infty$ first and then $h\to 0^+$ at fixed $t'>t'_c$ removes both $O(h)$ terms, yielding (3). $\square$

*Remark (sharpened $O(t_{pd}^2/t'^2)$ scaling):* Retaining $U_{pp}$ inside the exact 1D Hubbard chain trial state eliminates the $\frac{n_h^2 U_{pp}}{4\gamma}$ term. By Lieb–Wu convexity of $e_{\mathrm{LW}}(n_O; U_{pp}/t')$, whenever the interacting 1D chemical potential satisfies $\mu_{\mathrm{LW}}(n_O) \le \Delta - 2t'\cos k_F + U_{pp}$ — which holds asymptotically as $U_{pp}/t'\to 0$ since $\mu_{\mathrm{LW}} = \Delta - 2t'\cos k_F + \frac{n_O}{2}U_{pp} + O(U_{pp}^2/t')$ with $\frac{n_O}{2}=\frac{9}{32}<1$ — one gets $n_d \le \frac{32\,t_{pd}^2 n_h}{(\gamma(t')-U_{pp})^2} = O(t_{pd}^2/t'^2)$ and $m_{\Theta_{II}} = O(t_{pd}^2/t')$. (At $t'=20$ eV, $\gamma - U_{pp}$ is still small enough that `nd_bound_LW = 0.25635` lies slightly above `nd_bound_elem = 0.22894`; it crosses below at larger $t'$.) At $t_{pd}=0$, the staggered bond-current operator $j_4+j_5$ corresponds to alternating ($q_{\mathrm{chain}}=\pi$) bond currents on the decoupled 1D chains; at $U_{pp}/t'\to 0$ and incommensurate $2k_F = 9\pi/16 \neq \pi$, free-fermion Wick correlations decay as $r^{-2}$ with no long-range order.

### 3.3 Noninteracting Skewed-Kagome Scan ($L=48$, $N_c=2304$)

From [data_01_sign_and_tinf.json](file://data_01_sign_and_tinf.json):

| $t'$ (eV) | $n_d$ ($s=+1$) | $\chi_{\Delta\phi}$ ($s=+1$, Kung) | $n_d$ ($s=-1$) | $\chi_{\Delta\phi}$ ($s=-1$, Weber) | `nd_bound_elem` | `nd_bound_LW` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.65 | 0.7763 | $-0.2022$ | 0.8546 | $+0.2523$ | — | — |
| 1.00 | 0.7434 | $-0.2999$ | 0.8672 | $+0.4184$ | — | — |
| 1.50 | 0.6878 | $-0.4189$ | 0.8777 | $+0.7355$ | — | — |
| 2.00 | 0.6200 | $-0.5147$ | 0.8776 | $+1.2558$ | — | — |
| 2.50 | 0.5387 | $-0.5806$ | 0.8561 | $+2.7116$ | — | — |
| 2.80 | 0.4846 | $-0.6020$ | 0.3305 | **$+4.5446$** | — | — |
| 3.00 | 0.4468 | $-0.6082$ | 0.2577 | $+3.2005$ | 1.125 | — |
| 4.00 | 0.2820 | $-0.5710$ | 0.0893 | $+1.4762$ | 1.125 | — |
| 6.00 | 0.1344 | $-0.4535$ | 0.0221 | $+0.6706$ | 1.125 | 1.125 |
| 10.00 | 0.0455 | $-0.2885$ | 0.0047 | $+0.3292$ | 1.1200 | 1.125 |
| 12.00 | 0.0293 | $-0.2304$ | 0.0029 | $+0.2603$ | 0.7082 | 1.125 |
| 20.00 | 0.0097 | $-0.1366$ | 0.0009 | $+0.1422$ | 0.2289 | 0.2563 |

The two signs show opposite $\chi_{\Delta\phi}$ across the *entire* range $t'\in[0.65, 20]$ eV. At large $t'$, second-order virtual excursions onto empty Cu around each triangle give $\delta E(\Delta\phi)\propto -s(t_{pd}^2/t')\cos\Delta\phi$, yielding $\chi_{\Delta\phi}\propto -s\,t_{pd}^2/t'$ (check: at $t'=12, 20$ eV, $t'\chi_{\Delta\phi} = -2.765, -2.733$ for $s=+1$ and $+3.124, +2.844$ for $s=-1$, converging to equal magnitude and opposite sign!). For $s=-1$, a band crossing near $t'=2.80$ eV abruptly drops $n_d$ from $0.856$ to $0.330$ and produces the huge paramagnetic peak $\chi_{\Delta\phi} = +4.5446$.

---

## 4. Unrestricted Hartree–Fock, Exact $4\times 4$ Stoner Analysis & $(\pi,\pi)$ AFM Competition

Scripts: [02_hf_and_stoner.py](file://02_hf_and_stoner.py) → [data_02_hf_and_stoner.json](file://data_02_hf_and_stoner.json) and [02b_hf_positive_control.py](file://02b_hf_positive_control.py) → [data_02b_hf_positive_control.json](file://data_02b_hf_positive_control.json).

### 4.1 Exact $4\times 4$ Imaginary Bond-Order Stoner Criterion & Positive-Control Validation
Under Fock decoupling of $V_{pd}$, the imaginary part of each Cu–O bond expectation value $\chi_{b\sigma} = \langle d^\dagger_\sigma p_{b,\sigma}\rangle$ generates $\delta H^{\mathrm{Fock}} = -\frac{V_{pd}}{2}\sum_{b\in\{0..3\}}\langle B_b\rangle B_b$ per spin, where $B_b = i(d^\dagger p_b - p_b^\dagger d)$. Linearizing around the spin-symmetric FL HF ground state ($L=24$, $N_c=576$, $T=0.01$ eV) gives the $4\times 4$ static susceptibility matrix $(\chi_B)_{ab} = \frac{1}{N_k}\sum_{\mathbf{k},n,m} \frac{f_{kn}-f_{km}}{\varepsilon_{km}-\varepsilon_{kn}} \langle n|B_a|m\rangle \langle m|B_b|n\rangle$ (with diagonal limit $f(1-f)/T$). Projecting onto the divergence-free $\Theta_{II}$ mode $u_{\Theta_{II}} = \frac{1}{2}(1,1,-1,-1)$ defines $\chi_{B,\Theta_{II}} := u_{\Theta_{II}}^\top \chi_B u_{\Theta_{II}}$; spontaneous $\Theta_{II}$ instability occurs iff
$$\mathcal{S}_{\Theta_{II}} := \tfrac{1}{2}V_{pd}\,\chi_{B,\Theta_{II}} > 1 \iff V_{pd} > V_{pd}^{c,\mathrm{Fock}} := \frac{2}{\chi_{B,\Theta_{II}}}.$$
*(Distinction from $\lambda_{\max}(\chi_B)$: the largest eigenvalue `stoner_max` of the full $4\times 4$ matrix frequently sits in unphysical modes — either $\frac{1}{2}(-1,1,1,-1)$, the uniform DC current along the $(-1,1)$ 1D chains driven by the fixed-$\mu$ intraband $f(1-f)/T$ term without the diamagnetic $A^2$ cancellation, or $\frac{1}{2}(-1,-1,-1,-1)$, the local charge-rate operator $\dot n_d$ constrained by the kinetic sum rule. Only $u_{\Theta_{II}}$ is the physical divergence-free loop-current channel.)*

**Validation (positive controls):**
1. **Six-digit matrix-vs-FD check:** `stoner_th` matches finite-difference band curvature and energy gain (checked at `kung_dir tp=0.65: 0.083859`, `weber_rev tp=2.00: 0.857512`, `kung_dir tp=3.00: 0.023711`).
2. **RPA linear-response amplification** (`weber_rev_sq`, $t_{pd}=1, t_{pp}=0.5, \Delta_{\mathrm{eff}}=1, U_{dd}=U_{pp}=0, n_h=1.1$, fixed $\Delta_{\mathrm{eff}}$ via `fock_only_vpd=True`, $\phi_{\mathrm{ext}}=0.01$): $J_{\Theta_{II}}(V_{pd}=3)/J_{\Theta_{II}}(0) = (-0.018726)/(-0.012751) = \mathbf{1.4685}$, matching $1/(1-\mathcal{S}_{\Theta_{II}}) = 1/(1-0.333809) = \mathbf{1.5011}$.
3. **Direct spontaneous $\Theta_{II}$ symmetry breaking** (`weber_rev` $t'=2.00$ eV, full Kung $U_{dd}=10.5, U_{pp}=4.0$, fixed $\Delta_{\mathrm{eff}}=3.0548$ eV matched to the $V_{pd}=1.2$ FL state, where $V_{pd}^{c,\mathrm{Fock}}=1.399$ eV):

| $V_{pd}$ (eV) | $E_{\Theta_{II}} - E_{\mathrm{FL}}$ (eV/cell) | $J_{\Theta_{II}}$ | $j_{dp}$ | $j_{pp}$ | $n_d$ |
|---:|---:|---:|---:|---:|---:|
| 1.2 ($< V_c$) | $0.000000$ | $0.000000$ | $0.000000$ | $0.000000$ | 0.4489 |
| 1.5 ($> V_c$) | $-0.000025$ | $-0.025619$ | $-0.025619$ | $-0.025619$ | 0.4613 |
| 1.8 ($> V_c$) | $-0.000101$ | $-0.055178$ | $-0.055178$ | $-0.055178$ | 0.4716 |
| 2.2 ($> V_c$) | $-0.000040$ | $-0.057799$ | $-0.057799$ | $-0.057799$ | 0.4817 |

*(Kirchhoff conservation $j_{dp} = j_{pp}$ holds to all 6 printed digits! Note that with full $V_{pd}$ Hartree feedback included at fixed $\Delta=1.0$, sweeping $V_{pd}$ triggers a charge-transfer collapse; the `weber_rev_sq` $V_{pd}=1.5\text{–}4.0$ rows in `data_02` stayed below $V_c^{\mathrm{Fock}} = 8.987$ eV at $V_{pd}=3.0$.)*

### 4.2 Full Skewed-Kagome HF, Stoner & $2\times 2$ AFM Scan ($N_c=144$ for $\mathbf{q}=0$, $N_c=64$ for $2\times 2$ AFM, $N_c=576$ for Stoner)

**Kung direct ($s=+1$, $0$-flux triangle):**

| $t'$ | $E_{\mathrm{FL}}$ | $E_{\Theta_{II}}$ | $E_{\mathrm{FM}}$ | $E_{\mathrm{AFM}}$ | $m_{\mathrm{AFM}}$ | $m_{\mathrm{FM}}$ | $n_d^{\mathrm{FL}}$ | $\mathcal{S}_{\Theta_{II}}$ | $\mathcal{S}_{\max}$ | $V_{pd}^{c,\mathrm{Fock}}$ (eV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.65 | $-0.82792$ | $-0.82792$ | $-1.27699$ | **$-1.32154$** | 0.672 | 0.875 | 0.590 | 0.0839 | 0.3268 | **14.31** |
| 1.00 | $-1.08928$ | $-1.08928$ | $-1.42801$ | **$-1.51070$** | 0.641 | 0.875 | 0.556 | 0.0708 | 0.1135 | 16.95 |
| 1.50 | $-1.51815$ | $-1.51815$ | $-1.67642$ | **$-1.81800$** | 0.585 | 0.861 | 0.498 | 0.0551 | 0.1458 | 21.79 |
| 2.00 | $-2.01443$ | $-2.01443$ | $-2.03194$ | **$-2.17342$** | 0.521 | 0.583 | 0.433 | 0.0424 | 0.1069 | 28.30 |
| 2.50 | $-2.59555$ | $-2.59555$ | $-2.59939$ | **$-2.60126$** | 0.219 | 0.083 | 0.373 | 0.0316 | 0.1924 | 37.96 |
| 3.00 | $-3.27101$ | $-3.27101$ | $-3.27109$ | $-3.25486$ | 0.000 | 0.014 | 0.294 | 0.0237 | 0.1454 | 50.61 |
| 4.00 | $-4.78308$ | $-4.78308$ | $-4.78324$ | $-4.77668$ | 0.000 | 0.014 | 0.202 | 0.0152 | 0.0790 | 79.05 |
| 6.00 | $-8.19311$ | $-8.19311$ | $-8.19320$ | $-8.19072$ | 0.000 | 0.014 | 0.102 | 0.0080 | 0.0921 | 150.14 |
| 12.00 | $-19.44774$ | $-19.44774$ | $-19.44783$ | $-19.33207$ | 0.000 | 0.014 | 0.028 | 0.0028 | 0.0326 | **431.19** |

**Weber reversed ($s=-1$, $\pi$-flux triangle):**

| $t'$ | $E_{\mathrm{FL}}$ | $E_{\Theta_{II}}$ | $E_{\mathrm{FM}}$ | $E_{\mathrm{AFM}}$ | $m_{\mathrm{AFM}}$ | $m_{\mathrm{FM}}$ | $n_d^{\mathrm{FL}}$ | $\mathcal{S}_{\Theta_{II}}$ | $\mathcal{S}_{\max}$ | $V_{pd}^{c,\mathrm{Fock}}$ (eV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.65 | $-0.13748$ | $-0.13748$ | $-0.84752$ | **$-0.89667$** | 0.753 | 0.875 | 0.677 | 0.1580 | 0.1580 | 7.60 |
| 1.00 | $-0.01214$ | $-0.01214$ | $-0.84477$ | **$-0.87175$** | 0.812 | 1.125 | 0.686 | 0.1953 | 0.2304 | 6.14 |
| 1.50 | $+0.11454$ | $+0.11454$ | $-0.92824$ | **$-0.93792$** | 0.824 | 1.125 | 0.686 | 0.2871 | 0.3900 | 4.18 |
| 1.90 | $+0.13302$ | $+0.13302$ | **$-1.01092$** | $-1.00556$ | 0.826 | 1.125 | 0.556 | 0.5698 | 2.2426 | 2.11 |
| 2.00 | $+0.07688$ | $+0.07688$ | **$-1.03445$** | $-1.02497$ | 0.825 | 1.125 | 0.447 | **0.8575** | 6.1289 | **1.40** |
| 2.10 | $+0.00007$ | $-0.01950^\dagger$ | **$-1.05946$** | $-1.04500$ | 0.824 | 1.125 | 0.259 | 0.6569 | 2.3081 | 1.83 |
| 2.50 | $-0.62231$ | $-0.62231$ | **$-1.18686$** | $-1.13904$ | 0.808 | 1.125 | 0.155 | 0.3615 | 0.4119 | 3.32 |
| 3.00 | $-1.49368$ | $-1.49368$ | $-1.48210$ | $-1.48540$ | 0.095 | 1.125 | 0.100 | 0.2414 | 0.4496 | 4.97 |
| 4.00 | $-3.35478$ | $-3.35478$ | $-3.35487$ | $-3.33722$ | 0.000 | 0.014 | 0.038 | 0.1426 | 0.1426 | 8.41 |
| 6.00 | $-7.21717$ | $-7.21717$ | $-7.21726$ | $-7.16106$ | 0.000 | 0.014 | 0.014 | 0.0776 | 0.1024 | 15.46 |
| 12.00 | $-18.96503$ | $-18.96503$ | $-18.96560$ | $-18.82375$ | 0.000 | 0.042 | 0.003 | 0.0329 | 0.0523 | 36.49 |

$^\dagger$At $s=-1, t'=2.10$, $E_{\Theta_{II}} - E_{\mathrm{FL}} = -0.01957$ eV has $J_{\Theta_{II}} = 0.000000$ (a charge-transfer/real-bond shift, not $\Theta_{II}$). At $s=-1, t'=0.65$ and $4.00$, $u_{\Theta_{II}}$ is literally the leading eigenvector of $\chi_B$ (`v_max = [-0.5,-0.5,0.5,0.5]`), yet still $6\text{–}7\times$ below threshold; at $t'=2.00$, `stoner_max = 6.1289` sits in the unphysical uniform chain-current mode `[-0.5,0.5,0.5,-0.5]` (§4.1).

**Size convergence (Kung direct $s=+1$, `data_02_hf_and_stoner.json`):** $\mathcal{S}_{\Theta_{II}}$ is fully converged by $L=6\text{–}24$: at $t'=0.65$, `0.0844, 0.0853, 0.0840, 0.0839` ($N_c=36,64,100,576$); at $t'=1.50$, `0.0539, 0.0528, 0.0553, 0.0551`; at $t'=3.00$, `0.0266, 0.0247, 0.0232, 0.0237`.

*(Note on competing magnetic orders: in Kung direct, $(\pi,\pi)$ AFM dominates by $0.494$ eV/cell at $t'=0.65$ and $0.300$ eV/cell at $t'=1.50$, collapsing above $t'\approx 2.6\text{–}3.0$ eV as Cu empties. In Weber reversed, fully polarized FM $m_{\mathrm{FM}} = 1.125$ competes tightly with $(\pi,\pi)$ AFM and wins by $>1.1$ eV/cell over FL near $t'=1.9\text{–}2.5$ eV.)*

---

## 5. Restarted-Lanczos Exact Diagonalization on $\mathrm{Cu}_4\mathrm{O}_8$ and $\mathrm{Cu}_8\mathrm{O}_{16}$

Code: [ed_kagome.cpp](file://ed_kagome.cpp) (matrix-free OpenMP Lanczos using translational symmetry, `double` for time-reversal-invariant (TRI) momenta at $\Delta\phi=0$, `complex<double>` otherwise, biased initial vector $e^{-0.12 E_{\mathrm{diag}}}$, and restarted Lanczos targeting residual `res < 5e-4` on both $\Delta\phi=0$ and $\Delta\phi=0.04$).

**Validation:**
- On $\mathrm{Cu}_4\mathrm{O}_8$ ($3\uparrow, 2\downarrow$, $t'=1.5, \Delta\phi=0.5$), `ed_kagome.cpp` matched an independent brute-force Python/SciPy sparse ED to 10 digits on $E_0 = -6.6638674919$, 6 digits on exact Kirchhoff current conservation ($+0.074430$ on all 6 bonds), $\langle J_{4,\mathrm{tot}}\rangle = +0.074430$, $\langle j_4^2\rangle$ ($1.081101$), and $\chi_{\Delta\phi}/N_c$ at $\Delta\phi=0.02$ vs $0.04$ (`-0.300539` vs `-0.300532`, 5 digits).
- Re-checked after adding restarted Lanczos: $\mathrm{Cu}_4\mathrm{O}_8$ ($t'=1.5, s=+1, k=2$) reproduces `E0=-6.813433852 (res=2.23e-7), S_ThetaII=0.1868524, chi_dphi/Nc=-0.3005324 (ep_res=8.55e-5)` identically.
- **Note on Lanczos convergence:** On $\mathrm{Cu}_8\mathrm{O}_{16}$ ($\dim = 56{,}455{,}938$), an initial single-pass 65-iteration run at $t'=0.65, s=+1, k=1$ stalled at `res=1.23e-1` and produced a *spurious* warm-start energy drop of $-2.5\times 10^{-3}$ eV at $\Delta\phi=0.04$. We killed that run, implemented restarted Lanczos, confirmed true global ground-state momenta via full `kscan`s, and required `res < 5e-4` (energy error $\sim \mathrm{res}^2/\Delta E \lesssim 10^{-6}$ eV) on **both** $\Delta\phi=0$ and $\Delta\phi=0.04$ for every reported $\mathrm{Cu}_8\mathrm{O}_{16}$ skewed-kagome datum below.

The $\Theta_{II}$ structure factor is $S_{\Theta_{II}}(\mathbf{q}=0) = \frac{1}{N_c}\sum_{\mathbf{r},\mathbf{r}'}\langle J_{\Theta_{II}}(\mathbf{r})J_{\Theta_{II}}(\mathbf{r}')\rangle = \frac{4}{9}S_{dp} + \frac{1}{9}S_{pp} + \frac{4}{9}S_{dp,pp}$ (which must scale $\propto N_c$ if long-range ordered).

### 5.1 $\mathrm{Cu}_4\mathrm{O}_8$ Sweep ($N_c=4$, $3\uparrow,2\downarrow$, $n_h=1.25$ benchmark)

From [data_03_cu4o8_ed.txt](file://data_03_cu4o8_ed.txt) (all global GS momenta scanned; `dd=pp=0.00000` at $s=-1, t'=2.5$ signals a competing high-spin $S=5/2$ multiplet, echoing the HF FM phase):

| Case | $t'$ | $k_{\mathrm{GS}}$ | $E_0$ | $n_d$ | $S_{\Theta_{II}}(0)$ | $S_{dp}$ | $S_{pp}$ | $S_{dp,pp}$ | $\chi_{\Delta\phi}/N_c$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Square ($t_{110}=0.65, \Delta\phi=0$) | 0.65 | $k=2$ | $-6.37568$ | 0.7426 | 0.2308 | 0.6580 | 0.1144 | $-0.1674$ | $-0.2127$ |
| Square ($t_{110}=0.65, \Delta\phi=0.5\pi$) | 0.65 | $k=1$ | $-5.37945$ | 0.7598 | 0.3423$^\dagger$ | 0.7577 | 0.1335 | $-0.0209$ | — |
| Skewed $s=+1$ (Kung) | 0.65 | $k=2$ | $-5.11052$ | 0.7723 | 0.2443 | 0.6909 | 0.0982 | $-0.1658$ | $-0.1786$ |
| Skewed $s=+1$ (Kung) | 1.00 | $k=2$ | $-5.76985$ | 0.7558 | 0.2130 | 0.6728 | 0.2535 | $-0.2570$ | $-0.2397$ |
| Skewed $s=+1$ (Kung) | 1.50 | $k=2$ | $-6.81343$ | 0.7318 | 0.1869 | 0.6463 | 0.6370 | $-0.3851$ | $-0.3005$ |
| Skewed $s=+1$ (Kung) | 2.00 | $k=3$ | $-8.37370$ | 0.5965 | 0.2317 | 0.5151 | 2.1516 | $-0.5317$ | $-0.3465$ |
| Skewed $s=+1$ (Kung) | 2.50 | $k=3$ | $-10.50923$ | 0.5646 | 0.3198 | 0.4880 | 3.5488 | $-0.6556$ | $-0.3782$ |
| Skewed $s=+1$ (Kung) | 3.00 | $k=2$ | $-13.52253$ | 0.3274 | 0.6789 | 0.3182 | 7.9362 | $-0.7748$ | $-0.3906$ |
| Skewed $s=+1$ (Kung) | 4.00 | $k=2$ | $-20.37118$ | 0.2848 | 1.3398 | 0.2733 | 14.7300 | $-0.9411$ | $-0.3875$ |
| Skewed $s=+1$ (Kung) | 6.00 | $k=1$ | $-34.88919$ | 0.2332 | 3.4556 | 0.2162 | 34.7395 | $-1.1261$ | $-0.3351$ |
| Skewed $s=+1$ (Kung) | 8.00 | $k=1$ | $-50.02583$ | 0.2073 | 6.5563 | 0.1868 | 63.0687 | $-1.2024$ | $-0.2779$ |
| Skewed $s=+1$ (Kung) | 12.00 | $k=2$ | $-81.11006$ | 0.1858 | 15.5210 | 0.1619 | 144.0228 | $-1.2453$ | $-0.1976$ |
| Skewed $s=-1$ (Weber) | 0.65 | $k=1$ | $-3.17950$ | 0.8281 | 0.4070 | 0.7482 | 0.0662 | $+0.1509$ | $+0.3752$ |
| Skewed $s=-1$ (Weber) | 1.00 | $k=2$ | $-2.79263$ | 0.8406 | 0.4523 | 0.7599 | 0.1391 | $+0.2229$ | $+0.8807$ |
| Skewed $s=-1$ (Weber) | 1.50 | $k=0$ | $-2.75116$ | 0.8027 | 0.3057 | 0.5681 | 0.5446 | $-0.0165$ | $+0.3926$ |
| Skewed $s=-1$ (Weber) | 2.00 | $k=0$ | $-3.43831$ | 0.8187 | 0.3559 | 0.5742 | 0.9851 | $-0.0197$ | $+0.9000$ |
| Skewed $s=-1$ (Weber) | 2.50 | $k=0$ | $-4.87207$ | 0.5666 | 0.3527 | 0.3444 | 2.8385 | $-0.2604$ | $-0.1790$ |
| Skewed $s=-1$ (Weber) | 3.00 | $k=1$ | $-7.83336$ | 0.1745 | 1.3843 | 0.7134 | 9.5084 | $+0.0242$ | **$+2.6446$** |
| Skewed $s=-1$ (Weber) | 4.00 | $k=2$ | $-15.69669$ | 0.1703 | 2.1798 | 0.7117 | 16.7700 | $+0.0004$ | $+1.1076$ |
| Skewed $s=-1$ (Weber) | 6.00 | $k=1$ | $-31.56939$ | 0.1693 | 4.4500 | 0.7118 | 37.2594 | $-0.0142$ | $+0.5392$ |
| Skewed $s=-1$ (Weber) | 8.00 | $k=1$ | $-47.50476$ | 0.1689 | 7.6123 | 0.7110 | 65.7503 | $-0.0210$ | $+0.3627$ |
| Skewed $s=-1$ (Weber) | 12.00 | $k=1$ | $-79.43815$ | 0.1687 | 16.6072 | 0.7095 | 146.7392 | $-0.0281$ | $+0.2216$ |

$^\dagger$At $\Delta\phi=0.5\pi$, $\langle j_{dp}\rangle = +0.165780$ (all 4 equal) and $\langle j_{pp}\rangle = +0.117701$ (lagging), giving connected $S_{\Theta_{II}}^{\mathrm{conn}} = 0.252600$.
*Two finite-size artifacts on $\mathrm{Cu}_4\mathrm{O}_8$:* (a) The $t'^2$ growth of $S_{pp}$ (approaching $1.00\,t'^2$ at $t'=12$ eV) is the trivial scaling of the O–O current operator $j_{pp}\propto t'$, *not* ordering. (b) $n_d$ saturates near $0.169\text{–}0.186$ rather than $0$ because at $n_h=5/4$ on two 4-site O rings, $4$ holes fill the $-2t'+\Delta$ bonding states and the 5th hole enters the nonbonding $E=\Delta$ ring manifold (shifted relative to Cu only by $\Delta - 4V_{pd}\bar n_p \approx 1.2$ eV), hybridizing with Cu at $O(1)$.

### 5.2 $\mathrm{Cu}_8\mathrm{O}_{16}$ Momentum Scans ($N_c=8$, $5\uparrow,4\downarrow$, exact $n_h=1.125$)

Clusters: $\mathbf{T}_1=(2,2), \mathbf{T}_2=(-2,2)$ ($\binom{24}{5}\binom{24}{4}/8 = 56{,}455{,}938$). Energies from [data_05_cu8o16_kscans.txt](file://data_05_cu8o16_kscans.txt), [data_06a_cu8o16_sq_kscan.txt](file://data_06a_cu8o16_sq_kscan.txt), and `./.tmp/work/PC-008263/cu8o16_kscan_tp15.log`:

| Sector | $k=0\,(0,0)$ | $k=1\,(-\frac{\pi}{2},\frac{\pi}{2})^\dagger$ | $k=2\,(\pi,\pi)$ | $k=4\,(\frac{\pi}{2},\frac{\pi}{2})^\ddagger$ | $k=5\,(0,\pi)$ | $k=7\,(\pi,0)$ | GS |
|---|---:|---:|---:|---:|---:|---:|---|
| Square $\Delta\phi=0$ | **$-13.99610$** | $-13.79173$ | $-13.71497$ | $-13.68849$ | $-13.68052$ | $-13.71306$ | $k=0$ |
| $t'=0.65, s=+1$ | **$-11.88294$** | $-11.70510$ | $-11.86814$ | $-11.83760$ | $-11.66409$ | $-11.65260$ | $k=0$ |
| $t'=1.50, s=+1$ | $-15.60662$ | **$-15.73564$** | $-15.58552$ | $-15.60864$ | $-15.72177$ | $-15.72015$ | $k=1,3$ |
| $t'=3.00, s=+1$ | $-27.51086$ | **$-28.54043$** | $-27.51892$ | $-27.52497$ | **$-28.54043$** | **$-28.54043$** | $k=1,3,5,7$ |
| $t'=2.00, s=-1$ | **$-8.32041$** | $-8.28103$ | $-8.29650^\ast$ | $-8.26666$ | $-8.23736$ | $-8.29472$ | $k=0,2^\ast$ |
| $t'=0.65, s=-1$ | $-8.29186^\ast$ | $-8.36506$ | **$-8.39513^\ast$** | $-8.25949$ | $-8.26796$ | $-8.28102$ | $k=0,2^\ast$ |

$^\ast$Single-pass `it=55` `kscan`s leave $\sim 0.05\text{–}0.10$ eV seed-dependent residuals on $s=-1$ (from [data_05](file://data_05_cu8o16_kscans.txt) and [data_05b](file://data_05b_cu8o16_tp60_and_kscan065sm1.txt)). Restarted Lanczos (`res < 5e-4`) reveals that $k=0\,(0,0)$ and $k=2\,(\pi,\pi)$ are **degenerate to 8–9 digits** at $\Delta\phi=0$ for both $t'=0.65, s=-1$ (`-8.397339152` vs `-8.397339206`) and $t'=2.00, s=-1$ (`-8.377619959` vs `-8.377619956`), with identical `nd, np, dd, pp`! (Compare $s=+1$, where $k=0$ and $k=2$ split by $15\text{–}21$ meV.) $^\dagger$Degenerate with $k=3\,(\frac{\pi}{2},-\frac{\pi}{2})$; $^\ddagger$degenerate with $k=6\,(-\frac{\pi}{2},-\frac{\pi}{2})$. At $t'=3.00, s=+1$, all four $k_x-k_y=\pm\pi$ momenta are degenerate to 8 digits (`-28.54042585..87`): on $\mathrm{Cu}_8\mathrm{O}_{16}$ there are four disjoint 4-site O chains ($m=(R_x+R_y)\bmod 4$), so 8 holes fill the closed-shell $-2t'+\Delta$ bonding orbitals and the 9th hole sits in the $k_x-k_y=\pm\pi$ sector hybridized with Cu; choosing the TRI sector $k=5\,(0,\pi)$ halves runtime and removes finite-size persistent Bloch currents.

### 5.3 Converged $\mathrm{Cu}_8\mathrm{O}_{16}$ Ground-State Observables, Real-Space Decay & Kung Benchmark

From [data_04a](file://data_04a_cu8o16_tp15_s1_k1.txt), [data_04b](file://data_04b_cu8o16_tp065_sq_k0.txt), [data_04c](file://data_04c_cu8o16_tp30_s1_k5.txt), [data_04d](file://data_04d_cu8o16_tp20_sm1_k0.txt), [data_04e](file://data_04e_cu8o16_tp065_sm1_k0.txt), [data_04f](file://data_04f_cu8o16_tp065_sm1_k2.txt), [data_04g](file://data_04g_cu8o16_tp20_sm1_k2.txt), [data_05b](file://data_05b_cu8o16_tp60_and_kscan065sm1.txt), and [data_06b](file://data_06b_cu8o16_sq_dphi05pi_k0.txt):

| Case ($k_{\mathrm{GS}}$) | $E_0$ (`res`) | $n_d$ | $S_{\Theta_{II}}(0)$ ($\Delta$ vs $\mathrm{Cu}_4\mathrm{O}_8$) | $S_{dp}$ | $S_{pp}$ | $S_{dp,pp}$ | $\langle j_4(0)^2\rangle$ | $r=(2,0)$ $j_4$ / $j_0$ | $\chi_{\Delta\phi}/N_c$ (`ep_res`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Square $\Delta\phi=0$ ($k=0$) | $-13.996161$ (`3.6e-4`) | 0.7143 | 0.1576 (`-31.7%`) | 0.4882 | 0.1060 | $-0.1601$ | 0.1648 | $-0.00104$ / $+0.00086$ | $-0.2361$ (`3.5e-4`) |
| Square $\Delta\phi=0.5\pi$ ($k=0$) | $-11.884706$ (`7.7e-4`) | 0.7521 | 0.3777 ($S_{\mathrm{conn}}=0.2000$) | 0.7369 | 0.1521 | $+0.0750$ | — | — | — |
| $t'=0.65, s=+1$ ($k=0$) | $-11.883352$ (`4.6e-4`) | 0.7588 | 0.1733 (`-29.0%`) | 0.5267 | 0.1044 | $-0.1628$ | 0.1495 | $0.00000$ / $0.00000$ | **$-0.1853$** (`4.2e-4`) |
| $t'=1.50, s=+1$ ($k=1$)$^\dagger$ | $-15.740431$ (`2.1e-4`) | 0.6572 | 0.0988 (`-47.1%`) | 0.4539 | 0.8274 | $-0.4383$ | 1.0386 | $-0.00401$ / $+0.00149$ | **$-0.3637$** (`2.8e-4`) |
| $t'=3.00, s=+1$ ($k=5$) | $-28.540426$ (`3.0e-4`) | 0.2951 | 0.5344 (`-21.3%`) | 0.2373 | 7.4000 | $-0.8849$ | 7.8578 | $-0.00940$ / $-0.01256$ | **$-0.4734$** (`3.9e-4`) |
| $t'=6.00, s=+1$ ($k=5$) | $-70.221009$ (`3.2e-4`) | 0.1565 | 3.3576 (`-2.8%`) | 0.1319 | 34.4481 | $-1.1894$ | — | — | **$-0.3627$** (`3.6e-4`) |
| $t'=0.65, s=-1$ ($k=0$) | $-8.397339$ (`4.4e-4`) | 0.8278 | 0.3154 (`-22.5%`) | 0.5863 | 0.0466 | $+0.1118$ | — | — | **$+0.2564$** (`2.6e-4`) |
| $t'=0.65, s=-1$ ($k=2$) | $-8.397339$ (`2.8e-4`) | 0.8278 | 0.3154 (`-22.5%`) | 0.5862 | 0.0466 | $+0.1117$ | — | — | **$+0.2563$** (`2.1e-4`) |
| $t'=2.00, s=-1$ ($k=0$) | $-8.377620$ (`3.6e-4`) | 0.8145 | 0.3392 (`-4.7%`) | 0.5596 | 0.5613 | $+0.0633$ | 1.1439 | $-0.00039$ / $-0.00091$ | **$+0.6696$** (`4.7e-4`) |
| $t'=2.00, s=-1$ ($k=2$) | $-8.377620$ (`3.6e-4`) | 0.8145 | 0.3736 (`+5.0%`) | 0.5284 | 0.6323 | $+0.1542$ | — | — | **$+0.5647$** (`3.9e-4`) |

$^\dagger$At $k=1\,(-\frac{\pi}{2},\frac{\pi}{2})$, the single momentum eigenstate carries a trivial uniform persistent Bloch current along $(-1,+1)$: $\langle j_{0..5}\rangle = (-0.030371,+0.030371,-0.030372,+0.030372,+0.020414,-0.020414)$, with exact zero $\Theta_{II}$ component ($\langle j_0+j_1\rangle=\langle j_2+j_3\rangle=\langle j_4+j_5\rangle=0.000000$ to 6 digits). All TRI sectors ($k=0,5$) have $\langle j_{0..5}\rangle = 0.000000$ identically.

**Key structural observations from $\mathrm{Cu}_8\mathrm{O}_{16}$ ED:**
1. **Undistorted-square Kung benchmark (`dphi=0.5*pi`):** All four Cu–O currents match to 5 digits ($\langle j_{0..3}\rangle = +0.17215$), while the two $(\bar{1}10)$ O–O currents lag at $\langle j_{4,5}\rangle = +0.102861$ (ratio $0.598$, cf. $\mathrm{Cu}_4\mathrm{O}_8$ ratio $0.710$), matching Kung et al. Sec. VI Fig. 7(c) qualitatively (*"the oxygen-oxygen currents cannot fully develop a $\Theta_{II}$ phase pattern"* because the zero-flux $(110)$ bonds shunt part of the current). Note that Kung's printed figure captions quote reference arrow lengths `9.364, 16.398, 4.875, 13.918, 15.580 (eV/\hbar)^2` (Figs. 4–7), whereas for Eq. (3) at $t_{pp}=0.65, t_{pd}=1.5$ eV the exact operator-norm bounds are $\|j_{pp}\|^2 \le 4t_{pp}^2 = 1.69$ and $\|j_{dp}\|^2 \le 4t_{pd}^2 = 9.00\,(\mathrm{eV}/\hbar)^2$; we therefore compare structural ratios and real-space decay rather than raw unnormalized caption lengths.
2. **Real-space $\Theta_{II}$ geometry and rapid decay:** Inside the reference triangle $\mathbf{r}=(0,0)$, $\langle j_0(0)j_4(0)\rangle = \langle j_2(0)j_4(0)\rangle$ is **strongly negative** for Kung direct ($-0.2515, -0.6150, -1.0055/-1.0446$ at $t'=0.65, 1.50, 3.00$ eV) and **strongly positive** for Weber reversed ($+0.4282$ at $t'=2.00$ eV). At the farthest cell $\mathbf{r}=(2,0)$ ($d^2=4$), $|j_4(2,0)|/\langle j_4(0)^2\rangle$ is $0.0000$ ($t'=0.65, s=+1$), $0.0039$ ($t'=1.50, s=+1$), $0.0012$ ($t'=3.00, s=+1$), $0.0063$ (square $\Delta\phi=0$), and $0.00034$ ($t'=2.00, s=-1$); note on the tilted cell, the largest remaining component at $d^2=4$ is $j_1=-0.00301$ ($t'=0.65, s=+1$, $50\times$ below local), $j_1=-0.01255$ ($t'=1.50, s=+1$, $83\times$), $j_5=+0.05701$ ($t'=3.00, s=+1$, $138\times$), and $j_1=-0.00388$ ($t'=2.00, s=-1$, $295\times$).
3. **Turning off $t_{110}$ at $t'=0.65$ eV ($s=+1$):** Dropping $t_{110}: 0.65\to 0$ shifts $\chi_{\Delta\phi}/N_c$ only modestly from $-0.2361$ to $-0.1853$ (still strongly diamagnetic) and $S_{\Theta_{II}}(0)$ from $0.1576$ to $0.1733$ (still $-29\%$ below $\mathrm{Cu}_4\mathrm{O}_8$'s $0.2443$).
4. **Sharp sign-convention contrast & $k=0/k=2$ degeneracy on $\mathrm{Cu}_8\mathrm{O}_{16}$:** Flipping $s=+1\to -1$ at $t'=0.65$ eV reverses $\chi_{\Delta\phi}/N_c$ from $-0.1853$ to $+0.2564$ (matching noninteracting $L=48$: $-0.2022$ vs $+0.2523$!) and $S_{dp,pp}$ from $-0.1628$ to $+0.1118$. At $t'=2.00$ eV ($s=-1$), $\Delta\phi=0.04$ splits the $k=0/k=2$ doublet by $0.671$ meV, favoring $k=0$ ($\chi_{\Delta\phi}/N_c = +0.6696$, $S_{\Theta_{II}}=0.3392$, $j_4(2,0)$ down $2903\times$) over $k=2$ ($\chi_{\Delta\phi}/N_c = +0.5647$, $S_{\Theta_{II}}=0.3736$). By contrast, at $t'=6.00$ eV ($s=+1$), Cu empties further ($n_d = 0.1565$ vs $\mathrm{Cu}_4\mathrm{O}_8$'s $0.2332$), $S_{dp}$ drops $39.0\%$ ($0.2162\to 0.1319$), $S_{dp,pp}=-1.1894$ remains strongly negative, and $\chi_{\Delta\phi}/N_c = -0.3627$ decays back down from its $-0.4734$ peak at $t'=3.00$ eV (tracking noninteracting $-0.6082\to -0.4535$). *(Note: on `Cu8O16` at $t'=6.00, s=+1$ we assumed the same closed-shell `k=5` $k_x-k_y=\pm\pi$ GS verified at $t'=3.00$.)*

---

## 6. Weakest Steps, Open Questions, Reproduction & Opened References

### Weakest Steps & Scope Limitations
- **Finite intermediate $t'$ in the TDL remains open:** Theorem 1 proves $\lim_{t'\to\infty} m_{\Theta_{II}}(t') = 0$, not $m_{\Theta_{II}}(t') = 0$ identically at every finite $t'\ge 0.65$ eV. A correlated (non-mean-field) tiny-moment $\Theta_{II}$ phase in the intermediate regime $t'\in[0.65, 6]$ eV cannot be logically excluded by Theorem 1, HF, or $N_c\le 8$ ED.
- **ED finite-size limitations:** $\mathrm{Cu}_4\mathrm{O}_8$ sits at $n_h=1.25$ (not $1.125$) and has strong 4-site-ring shell effects ($n_d$ saturates at $0.169\text{–}0.186$). $\mathrm{Cu}_8\mathrm{O}_{16}$ reaches exact $n_h=1.125$ with maximum separation $d^2=4$ ($2$ lattice spacings), which cannot resolve weak or very-long-correlation-length loop-current order.
- **Lanczos tolerances, $k$-scans & $S^z$ sector:** $\mathrm{Cu}_8\mathrm{O}_{16}$ runs used `res < 5e-4` (undistorted square $\Delta\phi=0.5\pi$: `res = 7.67e-4`) in the fixed $S^z = +1/2$ sector ($5\uparrow,4\downarrow$), without computing full $\langle\mathbf{S}^2\rangle$ spin quantum numbers on every point (only `dd, pp`). For $s=-1$, the single-pass `it=55` `kscan`s left $\sim 0.05\text{–}0.10$ eV scatter across sectors; we restart-converged both $k=0$ and $k=2$, but did not restart-converge $k=1,4,5,7$ at $s=-1$. Similarly, at $t'=6.00, s=+1$ we ran the closed-shell $k=5$ sector verified at $t'=3.00$ without a separate $t'=6.00$ `kscan`.
- **HF approximations:** Mean-field theory omits dynamic correlation and quantum fluctuations; the Stoner analysis isolates $\mathbf{q}=0$ imaginary Cu–O bond orders (not finite-$\mathbf{q}$ or intra-O–O correlated loop orders). Our HF positive control fixed $\Delta_{\mathrm{eff}}$ to avoid the well-known Hartree charge-transfer collapse when sweeping $V_{pd}$.
- **No DMRG/VMC/DQMC on skewed kagome:** Larger correlated clusters (e.g., VMC with Jastrow factors as in `1305.7275` or 3-orbital DMRG on skewed-kagome cylinders) were not run within this study's CPU/scope budget. Note that for $s=+1$, DQMC at $\beta=8/t_{pd}$ already sees a sign problem and high temperatures (`1408.6231`).
- **Opened-source check:** Only the three primary papers listed below were opened directly in `./.tmp/papers/PC-008263/`; Bourges et al. (2021) highlights the continuing VMC vs CDMFT discrepancy on the *undistorted* 3-orbital model and reports no skewed-kagome $\Theta_{II}$ calculation.

### Reproduction Commands
All scripts live in `submission/PC-008263/` (binary compiled into `./.tmp/work/PC-008263/ed_kagome`):
```bash
OMP_NUM_THREADS=1 python3 submission/PC-008263/01_sign_and_tinf.py
OMP_NUM_THREADS=1 python3 submission/PC-008263/02_hf_and_stoner.py
OMP_NUM_THREADS=1 python3 submission/PC-008263/02b_hf_positive_control.py
g++ -O3 -march=native -fopenmp submission/PC-008263/ed_kagome.cpp -o ./.tmp/work/PC-008263/ed_kagome
# Cu4O8 example (full sweep recorded in data_03_cu4o8_ed.txt):
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 4 1.5 1.5 0.0 1 0.0 3.6 10.5 4.0 1.2 full -1 0 110 1e-6
# Cu8O16 examples (outputs in data_04a..04e, data_05, data_06a..06b):
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 1.50 0.0 1 0.0 3.6 10.5 4.0 1.2 full 1 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 0.65 0.0 1 0.0 3.6 10.5 4.0 1.2 full 0 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 3.00 0.0 1 0.0 3.6 10.5 4.0 1.2 full 5 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 6.00 0.0 1 0.0 3.6 10.5 4.0 1.2 corr 5 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 0.65 0.0 -1 0.0 3.6 10.5 4.0 1.2 corr 0 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 0.65 0.0 -1 0.0 3.6 10.5 4.0 1.2 corr 2 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 2.00 0.0 -1 0.0 3.6 10.5 4.0 1.2 full 0 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 2.00 0.0 -1 0.0 3.6 10.5 4.0 1.2 corr 2 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 0.65 0.65 1 0.0 3.6 10.5 4.0 1.2 full 0 1 65 5e-4
OMP_NUM_THREADS=2 ./.tmp/work/PC-008263/ed_kagome 8 1.5 0.65 0.65 1 1.5707963268 3.6 10.5 4.0 1.2 corr 0 1 60 1e-3
```

### Opened References
1. Y. F. Kung, C.-C. Chen, B. Moritz, S. Johnston, R. Thomale, and T. P. Devereaux, *"Numerical exploration of spontaneous broken symmetries in multi-orbital Hubbard models"* (source draft `PG_draft_v11.tex`), *Phys. Rev. B* **90**, 224507 (2014), `arXiv:1408.6231` (Secs. II, IV, VI, VII, Eq. (1), Figs. 4–7).
2. C. Weber, T. Giamarchi, and C. M. Varma, *"Phase Diagram of a Three Orbital Model for the high-$T_c$ cuprates"*, *Phys. Rev. Lett.* **112**, 117001 (2014), `arXiv:1305.7275` (`paper.tex` Eq. (1) and `supplementary.tex` Sec. I).
3. P. Bourges, D. Bounoua, and Y. Sidis, *"Loop currents in quantum matter"*, *C. R. Physique* **22** (S5), 7–31 (2021), `https://doi.org/10.5802/crphys.84` (`crphys84.txt`, Sec. 4.4 and Sec. 5).
