# PC-003747: In-Medium Baryon Swelling and Sum-Rule Breakdown vs. Momentum-Shell Under-Occupation Above Quark Saturation

## Executive Summary

In a matched cold, confined three-color ($N_c = 3$) single-baryon-species description governed by the impulse convolution sum rule
$$
f_{Q,s}^{(c)}(\vec{q}) = \eta_{Q,s} \int \frac{d^3 k}{(2\pi)^3}\, f_B(\vec{k})\, \varphi_0\!\left(\vec{q} - \frac{\vec{k}}{N_c}\right) \le 1, \qquad 0 \le f_B(\vec{k}) \le 1, \qquad \int \frac{d^3 q}{(2\pi)^3}\, \varphi_0(\vec{q}) = 1,
$$
with baryon density $n_B = g_B \int \frac{d^3 k}{(2\pi)^3} f_B(\vec{k})$ and non-interacting kinetic energy density $\varepsilon[f_B] = g_B \int \frac{d^3 k}{(2\pi)^3} E_B(k) f_B(k)$, our principal quantitative and analytical findings are:

1. **Consistent spin–flavor–color matching.** For unpolarized matter of a single baryon species with spin–flavor degeneracy $g_B$, quark spin degeneracy $g_s = 2$, and average quark count $\langle N_Q \rangle$ of flavor $Q$, exact color-singlet matching gives $\eta_{Q,s} = g_B \langle N_Q \rangle / (N_c g_s)$, capping the uniform bulk baryon occupation at $f_B^{\rm bulk} = 1/(\eta_{Q,s} N_c^3)$. Isospin-symmetric nuclear matter (SNM: $g_B=4, \langle N_u \rangle = \langle N_d \rangle = 3/2$) and spin-flavor-polarized $\Delta^{++}$ ($g_B=1, g_s=1, N_u=3$) both yield $\eta = 1$ (bulk cap $1/27$), reproducing the literal stripped equation $f_Q = \int f_B \varphi_0$. Unpolarized pure neutron matter (PNM: $g_B=2, N_d=2, N_u=1$) yields $\eta_d = 2/3, \eta_u = 1/3$ (bulk cap $f_n^{\rm bulk} = 1/18$ from $d$-quark saturation). For Yukawa $\Lambda_Y = 0.4\,\mathrm{GeV}$, SNM reproduces $n_{\rm sat} = 2.575\,n_0$ ($n_0 = 0.16\,\mathrm{fm}^{-3}$, cf. $2.58\,n_0$ in Fujimoto–Kojo–McLerran [2]). For nonrelativistic Gaussian matched to $\sqrt{\langle r^2 \rangle} = 0.8\,\mathrm{fm}$, $n_{\rm sat}^{\rm SNM} = 2.191\,n_0$ and $n_{\rm sat}^{\rm PNM} = 1.690\,n_0$ ($22.9\%$ lower, matching the PNM/SNM *ratio* $1.260/1.634 = 0.771$ in Table 1 of Saito–Miyatsu–Cheoun [3] for their relativistic Gaussian $m=300\,\mathrm{MeV}, r_p=0.8\,\mathrm{fm}$ case, whose absolute SNM value is $1.634\times 0.15/0.16 \simeq 1.53\,n_0$).

2. **Feasibility above $n_{\rm sat}$ with a fixed vacuum kernel ($n_B^*$).**
   - **Unbounded momentum ($k \in [0,\infty)$):** Mathematically, rearranging $f_B$ satisfies $f_Q(q) \le 1$ for *all* $n_B < \infty$ ($n_B^* = \infty$) for every normalized nonnegative kernel $\varphi_0$ and every $\eta > 0$: the uniform depleted ball $f_B(k) = (\eta N_c^3)^{-1}\Theta(K - k)$ is always feasible whenever $\eta N_c^3 \ge 1$ (and for $\eta N_c^3 < 1$ saturation never occurs).
   - **Bounded momentum ($k \le k_{\max} = \gamma k_{\rm sat}$):** Strict finite ceilings $n_B^*(\gamma)/n_{\rm sat}$ exist and are certified by Farkas/LP duality (gap $\lesssim 10^{-11}$). Without promoting baryons above $k_{\rm sat}$, $n_B^*(1) = n_{\rm sat}$. Even allowing $k_{\max} = 1.25\,k_{\rm sat}$, $n_B^*/n_{\rm sat}$ reaches only $1.093$ (MIT bag), $1.097$ (Gaussian), $1.139$ (Dipole), $1.283$ (Exponential), $1.636$ (Yukawa), and $1.000$ (compact-support Box).

3. **Exact optimal post-saturation distribution: Yukawa is exceptional; smooth finite-$\varphi_0(0)$ kernels yield a *hollow shell*, not a $1/(\eta N_c^3)$ bulk.**
   - **Yukawa (IdylliQ) kernel** ($\varphi_Y(0) = \infty$, inverse of 2nd-order $-\nabla_q^2 + \Lambda_Y^{-2}$): We prove analytically via an exact KKT dual certificate that for all $\eta N_c^3 > 1$, all strictly increasing convex $E_B(k)$ (both nonrelativistic and relativistic for any $M_B > 0$), and all $n_B > n_{\rm sat}$, the three-segment IdylliQ distribution $f_B(k) = (\eta N_c^3)^{-1}\Theta(k_{\rm bu}-k) + \Theta(k_{\rm sh}-k)\Theta(k-k_{\rm bu})$ is the *unique* global energy minimizer, with continuous $\mu_B$ and $P$ at $n_{\rm sat}$.
   - **Exponential kernel** ($\varphi_E(q) \propto e^{-q/\Lambda_E}$, inverse of 4th-order $(-\nabla_q^2 + \Lambda_E^{-2})^2$): We prove analytically that *no* three-segment distribution with $f_Q(q) \equiv 1$ on $[0, q_{\rm bu}]$ can match $C^3$-smoothly onto $f_B = 1$ and $f_B = 0$ for any $\eta N_c^3 > 1$ and any $q_{\rm bu} > 0$.
   - **Gaussian, Exponential, Dipole, and MIT Bag (all finite-$\varphi_0(0)$ kernels studied):** Just above $n_{\rm sat}$ up to exact $f_Q''(0)=0$ thresholds $r_2 = 3.682\text{–}4.399$ ($r \equiv n_B/n_{\rm sat}$; 100-pt `1e-6`-overshoot bracket in `results.json` gives $3.688\text{–}4.404$), the *exact*, KKT-certified global energy minimizer (zero duality gap $\le 10^{-14}$) is a **completely hollow shell** $f_B^*(k) = \Theta(k_{\rm sh}-k)\Theta(k - k_{\rm hole})$ with $f_B^*(k) \equiv 0$ inside $k_{\rm hole}$ — **no** $1/(\eta N_c^3)$ depleted bulk appears. Because $\varphi_0(0) < \infty$, the chemical potential and pressure undergo an **exact discontinuous jump** at $n_{\rm sat}^+$:
     $$\lim_{n_B \to n_{\rm sat}^+} \frac{\mu_B(n_B) - E_B(0)}{E_B(k_{\rm sat}) - E_B(0)} = \frac{\varphi_0(0)}{\varphi_0(0) - \varphi_0(k_{\rm sat}/N_c)},$$
     evaluating (at $\eta=1$) to **$7.548\times$** (Gaussian), **$1.942\times$** (Exponential), **$5.320\times$** (Dipole), **$7.855\times$** (MIT Bag), vs. **$1.000\times$** (Yukawa, since $\varphi_Y(0)=\infty$) and a detached shell at $k \approx 3.16\,k_{\rm sat}$ ($\mu_B/E_{\rm sat} \approx 14.68$) for the compact-support Box kernel. This generalizes the analytic cancellation in Eqs. (29)–(31) of [3] (for the assumed 2-parameter Gaussian ansatz) to any kernel (explaining why Yukawa alone is continuous) and shows the exact global minimizer is a hollow shell carrying the same jump.
   - **High-density regime ($r > r_2$):** The active quark-saturation radius detaches from $q = 0$, and at $r \sim 8\text{–}20$ the exact LP minimizer transitions to **concentric bang-bang ($f_B \in \{0,1\}$) multi-shell ("onion") states** (for Gaussian, Exponential, and Dipole), with converged energy ($\lesssim 10^{-6}$ between $N=600$ and $N=1000$; note for Exponential at $r=20$ the shell count itself is mesh-dependent, discretizing a chattering band).
   - **Performance of the fixed IdylliQ 2-parameter ansatz** ($f_B = (\eta N_c^3)^{-1}\Theta(k_{\rm bu}-k) + \Theta(k_{\rm sh}-k)\Theta(k-k_{\rm bu})$ with $f_Q(0) = 1$): For Gaussian and Exponential, $f_Q''(0) < 0$ strictly for all $r > 1$ (proved below), and numerical scans find it remains feasible ($f_Q \le 1$) up to at least $r = 200$ (Gaussian, verified via `erfc` complement) and $r = 1000$ (Exponential), with tiny energy excess just above saturation ($+0.006\%$ to $+1.1\%$ for $r \le 1.5$), growing to $+14.3\%$ ($r=4$) and $+19.1\%$ ($r=6$) for Gaussian. However, for power-law-tailed kernels it **violates $f_Q \le 1$ at $q > 0$** above exact $f_Q''(0)=0$ thresholds $r_{\rm Id} = 5.598$ (MIT Bag; `results.json` overshoot bracket $5.601$) and $r_{\rm Id} = 8.779$ (Dipole; overshoot bracket $8.828$); for Box, it fails severely in energy ($6.25\times$ optimal at $r=1.02$).

4. **In-medium swelling vs. squeezing and deformation.** Because coordinate-space baryon swelling ($R/R_0 > 1 \implies \Lambda/\Lambda_0 < 1$) *narrows* $\varphi(q)$ and amplifies $\varphi(0) \propto R^3$, swelling **lowers** $n_{\rm sat} \propto (R_0/R)^3$ and **worsens** the Pauli violation of a baryon Fermi ball (e.g., for Gaussian at $n_B = 1.5\,n_{\rm sat}$, $10\%$ and $20\%$ swelling raise $f_Q^{\rm ball}(0)$ from $1.462$ to $1.901$ and $2.407$). Preserving an unrearranged Fermi ball strictly via scale change requires coordinate-space **squeezing**, universally $R/R_0 = (n_B/n_{\rm sat})^{-1/3}$ ($\Lambda/\Lambda_0 = (n_B/n_{\rm sat})^{1/3}$) for every scale-family kernel. If $\langle r^2 \rangle = \langle r^2 \rangle_0$ is held fixed with a two-Gaussian halo + hard-core mixture ($\Lambda_2 = \kappa \Lambda_1$), no solution exists at $r=1.5$ for $\kappa \le 5$; at $\kappa = 10$, $96.9\%$ of the quark weight must collapse into a core of radius $R_0/2.015$, raising $\langle q^2 \rangle/\langle q^2 \rangle_0 = 3.94$. Meanwhile, in the rearranged LP at fixed $n_B = 1.5\,n_{\rm sat}$, $20\%$ swelling pushes $E_{\rm LP}/E_{\rm idB}$ from $4.388$ up to $6.447$ (toward the free-quark-sea limit $N_c^2 = 9$).

5. **Microscopic corrections to the impulse convolution are $\mathcal{O}(1)$ at $n_{\rm sat}$.**
   - For an exact color-singlet $N_c = 3$ Gaussian three-quark cluster state ($\eta = 1$, polarized $\Delta^{++}$-like), we derive and verify to $< 3\times 10^{-5}$ (against exact discrete 1D Fock-space enumeration) all four connected two-baryon quark-exchange diagrams ($N_{1R}, 2 N_{1G}, 2 N_{2RG}, N_{2GB}$) plus the baryon-norm subtraction. In the 3D thermodynamic limit for a baryon Fermi ball, the connected two-baryon correction at $q = 0$ is **negative** (Pauli suppression pushing quarks to larger $q$): $-1.7\%$ at $0.10\,n_{\rm sat}$, $-6.7\%$ at $0.25\,n_{\rm sat}$, $-17.8\%$ at $0.50\,n_{\rm sat}$, $-30.3\%$ at $0.75\,n_{\rm sat}$, and **$-43.5\%$ at $n_{\rm sat}$** ($-0.4345 \pm 0.0003$), while raising $f_Q(q = 2\Lambda_G)$ by $+12.8\%$. Thus the two-baryon cluster expansion itself becomes non-perturbative before $n_{\rm sat}$ is reached; three-baryon and higher exchanges are essential.
   - An exact finite-mode 1D Fock-space test ($N_B = 1\text{–}5$ baryons, $7$ modes/color) demonstrates non-perturbative restoration directly: at $N_B = 5$, $f_Q^{\rm conv}(0) = 1.164 > 1$, whereas the exact state has norm$^2 = 0.543$ and $f_Q^{\rm exact}(0) = 0.930 \le 1$.
   - On-shell constituent-quark Lorentz boost estimates ($M_N = 0.939\,\mathrm{GeV}$) yield modest corrections at $n_{\rm sat}$ ($f_Q^{\rm Lor}(0)/f_Q^{\rm Gal}(0) = 1.038$ for $r_q = 0.8\,\mathrm{fm}$, $1.067$ for $r_q = 0.6\,\mathrm{fm}$, $1.127$ for $\Lambda_G = 0.4\,\mathrm{GeV}$), growing substantial inside the high-density shell ($\gamma(k_{\rm sh}) = 1.22\text{–}1.92$ at $r = 1.5\text{–}2.0$).

**Bottom line answer to PC-003747:** Purely within the fixed-kernel convolution model (unbounded $k$), rearranging $f_B$ *does* always yield Pauli-compatible occupations above $n_{\rm sat}$, though for realistic smooth finite-$\varphi_0(0)$ kernels the energy-optimal rearrangement just above $n_{\rm sat}$ is a **hollow shell** ($f_B = 0$ at $k=0$) with a discontinuous jump in $\mu_B$ and $P$ — **not** the IdylliQ $1/(\eta N_c^3)$-bulk + filled-shell state (which is strictly exact for the singular Yukawa kernel, near-optimal in energy near $n_{\rm sat}$ for Gaussian/Exponential, and eventually violates $f_Q \le 1$ at $q > 0$ for power-law Dipole/MIT Bag kernels). Physically, however, the fixed-kernel impulse convolution itself *cannot* be trusted quantitatively at $n_B \gtrsim 0.5\text{–}1.0\,n_{\rm sat}$ because neglected quark-exchange corrections are already $-18\%$ at $0.5\,n_{\rm sat}$ and $-43.5\%$ at $n_{\rm sat}$, and realistic in-medium baryon swelling pushes $n_{\rm sat}$ lower by $(R_0/R)^3$ rather than relieving Pauli blocking.

---

## 1. Spin–Flavor–Color Matching and Normalization

For a single baryon species in $N_c = 3$ color-singlet states with spin–flavor degeneracy $g_B$, quark spin degeneracy $g_s = 2$, and average number $\langle N_Q \rangle$ of valence quarks of flavor $Q$ per baryon ($\sum_Q \langle N_Q \rangle = N_c$), every color $c \in \{R,G,B\}$ has identical marginal probability because the color singlet $\epsilon_{abc}/\sqrt{6}$ is totally antisymmetric. The baryon number density and fixed-$(c,Q,s)$ quark occupation are
$$
n_B = g_B \int_{\vec{k}} f_B(\vec{k}), \qquad
f_{Q,s}^{(c)}(\vec{q}) = \eta_{Q,s} \int_{\vec{k}} f_B(\vec{k})\, \varphi_0\!\left(\vec{q} - \frac{\vec{k}}{N_c}\right), \qquad
\int_{\vec{q}} \equiv \int \frac{d^3 q}{(2\pi)^3},
$$
where $\eta_{Q,s} = \frac{1}{N_c} \sum_{b=1}^{g_B} N_{Q,s}^b$ satisfies $\sum_{Q,s} \eta_{Q,s} = g_B$. For spin-unpolarized matter, $\eta_{Q,s} = g_B \langle N_Q \rangle / (N_c g_s)$. For an ideal Fermi ball $f_B(k) = \Theta(k_F - k)$ with $p_F = k_F / N_c$, quark saturation occurs first at $q = 0$ (for radially decreasing kernels):
$$
f_Q^{\rm ball}(0) = \eta N_c^3 F_0(p_{\rm sat}) = 1, \qquad F_0(p) \equiv \int_0^p \frac{t^2\,dt}{2\pi^2}\, \varphi_0(t), \qquad n_{\rm sat} = \frac{g_B k_{\rm sat}^3}{6\pi^2}.
$$
In the uniform-$k$ limit $f_B(k) \equiv c$, $f_Q(q) = \eta N_c^3 c \le 1$, yielding the bulk occupation cap $f_B^{\rm bulk} = (\eta N_c^3)^{-1}$.

| System ($N_c=3$) | $g_B$ | $g_s$ | Max $\langle N_Q \rangle$ | $\eta = \max \eta_{Q,s}$ | SU(6) Check $\sum_b N_{Q,s}^b / N_c$ | Bulk Cap $(\eta N_c^3)^{-1}$ | $n_{\rm sat}/n_0$ (Yuk. $\Lambda_Y=0.4\,\mathrm{GeV}$) | $n_{\rm sat}/n_0$ (Gauss $r_q=0.8\,\mathrm{fm}$) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| IdylliQ stripped [1,2] | 1 | 1 | 3 | $1$ | — | $1/27 = 0.03704$ | 0.644 | 0.548 |
| SNM unpolarized ($p,n$) | 4 | 2 | $3/2$ | $1$ | $(1,1,1,1)$ | $1/27 = 0.03704$ | **2.575** | **2.191** |
| PNM unpolarized ($n$) | 2 | 2 | 2 ($d$) | $2/3$ | $(\frac{1}{3},\frac{1}{3},\frac{2}{3},\frac{2}{3})$ | $1/18 = 0.05556$ | 2.549 | **1.690** |
| PNM polarized ($n_\uparrow$) | 1 | 1 | $5/3$ ($d_\uparrow$) | $5/9$ | $(\frac{1}{9},\frac{2}{9},\frac{5}{9},\frac{1}{9})$ | $1/15 = 0.06667$ | 1.744 | 1.030 |
| $\Delta^{++}$ unpolarized | 4 | 2 | 3 ($u$) | $2$ | $(2,2,0,0)$ | $1/54 = 0.01852$ | 0.830 | 1.061 |
| $\Delta^{++}$ polarized ($S_z=+\frac{3}{2}$) | 1 | 1 | 3 ($u_\uparrow$) | $1$ | $(1,0,0,0)$ | $1/27 = 0.03704$ | 0.644 | 0.548 |
| $\Delta$ symmetric | 16 | 2 | $3/2$ | $4$ | — | $1/108 = 0.00926$ | 1.103 | 2.080 |
| *Mismatch:* PNM no $1/N_c$ | 2 | 2 | 2 | $2$ | — | $1/54$ | 0.415 | 0.530 |
| *Mismatch:* SNM no $1/N_c$ | 4 | 2 | $3/2$ | $3$ | — | $1/81$ | 0.434 | 0.698 |

*Remark (no spontaneous spin polarization in PNM).* For the linear energy functional $\varepsilon[f_{n_\uparrow}, f_{n_\downarrow}] = \int_{\vec{k}} E_B(k)(f_{n_\uparrow}+f_{n_\downarrow})$ subject to the SU(6) constraints $(\frac{5}{9}f_\uparrow + \frac{1}{9}f_\downarrow)*\varphi_0 \le 1$ and $(\frac{1}{9}f_\uparrow + \frac{5}{9}f_\downarrow)*\varphi_0 \le 1$, symmetrizing $(f_\uparrow, f_\downarrow) \mapsto (\bar{f}, \bar{f})$ with $\bar{f} = \frac{1}{2}(f_\uparrow+f_\downarrow)$ preserves $n_B$, $\varepsilon$, and $[0,1]$ bounds while yielding $\frac{2}{3}\bar{f}*\varphi_0 \le 1$. Thus spontaneous spin polarization can never lower the optimal energy below unpolarized PNM. (For a single-flavor color-singlet $S$-wave baryon, Pauli symmetry forbids $S=1/2$, leaving only $S=3/2$ $\Delta$ states.)

---

## 2. Physical Kernel Suite and Common Matching Prescriptions

We examine six normalized 3D kernels $\varphi_0(u)$ (scale parameter set to $1$ in dimensionless units; $\langle r^2 \rangle$ computed from the $S$-wave momentum wavefunction $\tilde\psi_0(q) = \sqrt{\varphi_0(q)}$ except for the MIT bag where the full Dirac upper+lower spinor density is used):

| Kernel | $\varphi_0(u)$ (scale $=1$) | $\varphi_0(0)$ | $\langle q^2 \rangle$ | $\langle r^2 \rangle$ | Heisenberg $\sqrt{\langle q^2\rangle\langle r^2\rangle}$ | $k_{\rm sat}$ ($\eta=1$) | SNM $n_{\rm sat}/n_0$ ($\sqrt{\langle q^2\rangle}=0.980\,\mathrm{GeV}$) | SNM $n_{\rm sat}/n_0$ ($\sqrt{\langle q^2\rangle}=0.60\,\mathrm{GeV}$) | SNM $n_{\rm sat}/n_0$ ($r_q=0.8\,\mathrm{fm}$) | SNM $n_{\rm sat}/n_0$ ($r_q=0.6\,\mathrm{fm}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Yukawa** (IdylliQ) | $2\pi^2 e^{-u}/u$ | $\infty$ | $6$ | $\infty$ (log IR) | $\infty$ | $0.90136$ | **2.575** | 0.591 | N/A | N/A |
| **Gaussian** (HO/QQMC) | $(2\pi)^{3/2} e^{-u^2/2}$ | $15.7496$ | $3$ | $3/4$ | $1.500$ | $1.59945$ | 40.698 | 9.346 | **2.191** | 5.194 |
| **Exponential** | $\pi^2 e^{-u}$ | $9.8696$ | $12$ | $1/4$ | $1.732$ | $2.16989$ | 12.702 | 2.917 | 1.053 | 2.496 |
| **Dipole** (1s$^2$) | $64\pi/(1+u^2)^4$ | $201.062$ | $1$ | $3$ | $1.732$ | $0.69350$ | 17.238 | 3.958 | 1.429 | 3.387 |
| **MIT Bag** ($S_{1/2}$) | $4\pi(I_0^2+I_1^2)/\mathcal{N}_r$ | $2.9496$ | $\infty$ (UV $u^{-4}$) | $0.53139\,R^2$ | $\infty$ | $2.79215$ | N/A | N/A | 6.953 | 16.481 |
| **Box** (compact ball) | $6\pi^2\Theta(1-u)$ | $59.2176$ | $3/5$ | $\infty$ (step) | $\infty$ | $1.00000$ | 111.201 | 25.536 | N/A | N/A |

Key structural observations:
- The Yukawa kernel has a $q^{-1}$ cusp, so $\tilde\psi_0(q) \sim q^{-1/2}$ yields a logarithmically divergent $\langle r^2 \rangle = \infty$ (and Kojo's dilute approximation $f_Q(q) \simeq n_B \varphi_0(q)$, Eq. (14) of [1], diverges at $q=0$; it holds only for $q \gg k_F/N_c$).
- The MIT bag lowest $S_{1/2}$ massless cavity mode has eigenvalue $x_0 = 2.0427869427$ ($j_0(x_0)=j_1(x_0)$), $\sqrt{\langle r^2\rangle}/R = 0.72896643$, and hard-wall asymptotic tail $y^4 \varphi_{\rm bag}(y) \to 2\pi x_0/(x_0 - 1) = 12.308563$, so $\langle q^2 \rangle$ diverges linearly in the UV while $\langle r^2 \rangle$ is finite.
- **Exact scale invariance:** For nonrelativistic dispersion $E_B(k) = M_B + k^2/(2M_B)$, all dimensionless post-saturation ratios ($k/k_{\rm sat}$, $n_B/n_{\rm sat}$, $E/E_{\rm idB}$, $\mu_B/E_{\rm sat}$, $P/P_{\rm idB}$) depend *only* on the kernel shape and $\eta$, completely independent of $\Lambda$ and $M_B$.

For radial kernels, the angular-averaged convolution kernel is
$$
K(q,k) = \frac{N_c k}{4\pi^2 q}\bigl[U(q + k/N_c) - U(|q - k/N_c|)\bigr], \qquad U(u) = \int_0^u s\,\varphi_0(s)\,ds,
$$
with $K(0,k) = \frac{k^2}{2\pi^2}\varphi_0(k/N_c)$. Note the exact closed-form Gaussian Fermi-ball integral $f_Q^{\rm ball}(q) = \eta N_c^3 \bigl[\frac{1}{2}(\mathrm{erf}\frac{p+q}{\sqrt{2}}+\mathrm{erf}\frac{p-q}{\sqrt{2}}) - \frac{1}{\sqrt{2\pi}\,q}(e^{-(q-p)^2/2}-e^{-(q+p)^2/2})\bigr]$ and exact Dipole origin integral $F_0(p) = \frac{32}{\pi}(\frac{\theta}{16}-\frac{\sin 4\theta}{64}+\frac{\sin^3 2\theta}{48})$ with $\theta = \arctan p$ (verified symbolically with SymPy, difference identically $0$).

---

## 3. Exact Feasibility, Global Optimality Proofs, and Dual Certificates

### 3.1 Infinite-Dimensional LP and Strong Duality

Minimizing kinetic energy at fixed $n_B$ gives the infinite-dimensional linear program
$$
\min_{0 \le f_B \le 1} \int_0^\infty \frac{k^2 dk}{2\pi^2}\, E_B(k) f_B(k) \quad \text{s.t.} \quad \int_0^\infty \frac{k^2 dk}{2\pi^2}\, f_B(k) = \frac{n_B}{g_B}, \quad \eta \int_0^\infty K(q,k) f_B(k)\,dk \le 1\ \forall q \ge 0.
$$
Its Lagrangian dual introduces scalar $\mu$ and nonnegative radial measure $d\lambda(q) \ge 0$:
$$
\max_{\mu\in\mathbb{R},\, d\lambda\ge 0} \left[\mu \frac{n_B}{g_B} - \int_0^\infty d\lambda(q) - \int_0^\infty \frac{k^2 dk}{2\pi^2}\, \bigl(\Phi_{\mu,\lambda}(k)\bigr)_-\right], \qquad
\Phi_{\mu,\lambda}(k) \equiv E_B(k) - \mu + \eta \int_0^\infty \bar\varphi_0(q, k/N_c)\, d\lambda(q),
$$
where $(x)_- = \max(0,-x)$ and $\bar\varphi_0(q, p) = \frac{1}{2}\int_{-1}^1 d\mu\,\varphi_0(\sqrt{q^2+p^2-2qp\mu})$. Complementary slackness enforces $f_B^* = 1$ where $\Phi < 0$, $f_B^* = 0$ where $\Phi > 0$, and $0 < f_B^* < 1$ only where $\Phi = 0$.

### 3.2 Theorem 1: Unbounded Feasibility ($n_B^* = \infty$) vs. Bounded-$k$ Ceiling

For any normalized $\varphi_0 \ge 0$ and $\eta N_c^3 \ge 1$, the uniform depleted ball $f_B(k) = (\eta N_c^3)^{-1}\Theta(K-k)$ with $g_B K^3/(6\pi^2) = n_B$ satisfies $0 \le f_B \le 1$ and $f_Q(q) = \int_{|k'|\le K/N_c} \varphi_0(\vec{q}-\vec{k}') \le \int_{\mathbb{R}^3}\varphi_0 = 1$ for all $q$. Hence **$n_B^* = \infty$** when $k$ is unbounded.

When baryon momentum is restricted to $k \le k_{\max} = \gamma k_{\rm sat}$, maximizing $n_B$ subject to $0\le f_B \le 1$ and $f_Q \le 1$ yields a finite LP ceiling $n_B^*(\gamma)/n_{\rm sat}$ (dual gaps $\le 10^{-12}$):

| Kernel ($\eta=1$) | $\gamma = 1.00$ | $1.05$ | $1.10$ | $1.25$ | $1.50$ | $2.00$ | $3.00$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Yukawa | 1.0000 | 1.1347 | 1.2618 | 1.6356 | 2.2766 | 3.7157 | 7.4423 |
| Exponential | 1.0000 | 1.0616 | 1.1178 | 1.2829 | 1.5768 | 2.3129 | 4.7960 |
| Dipole | 1.0000 | 1.0267 | 1.0534 | 1.1388 | 1.3103 | 1.8126 | 3.9677 |
| Gaussian | 1.0000 | 1.0187 | 1.0373 | 1.0967 | 1.2150 | 1.5617 | 3.1388 |
| MIT Bag | 1.0000 | 1.0180 | 1.0359 | 1.0932 | 1.2081 | 1.5506 | 3.2298 |
| Box | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |

For Box, $n_B^*/n_{\rm sat} = 1$ until $\gamma$ exceeds $N_c = 3$ (the detached shell sits at $k \approx 3.15\,k_{\rm sat}$).

### 3.3 Theorem 2: Exact Optimality and Uniqueness of the IdylliQ 3-Segment Solution for Yukawa

Let $\varphi_0 = \varphi_Y$ (inverse of $\hat L_Y = -\nabla_q^2 + \Lambda_Y^{-2}$), $\eta N_c^3 > 1$, $\alpha = (\eta N_c^3)^{-1}$, and let $E_B(k)$ be strictly increasing and strictly convex in $q = k/N_c$ (so $\nabla_q^2 E_B(N_c q) = E''(q) + \frac{2}{q}E'(q) > 0$, whence $\Lambda_Y^2 \hat L_Y[E_B(N_c q)] = E_B(N_c q) - \Lambda_Y^2 \nabla_q^2 E_B(N_c q) < E_B(N_c q)$ strictly! This holds identically for both $E_B = k^2/(2M_B)$, where $\Lambda_Y^2 \hat L_Y[E_B] = E_B - 3N_c^2\Lambda_Y^2/(2M_B)$, and relativistic $E_B = \sqrt{k^2+M_B^2}-M_B$, where $\Lambda_Y^2 \hat L_Y[\sqrt{k^2+M_B^2}] = \sqrt{k^2+M_B^2}(1 - \frac{2N_c^2\Lambda_Y^2}{k^2+M_B^2} - \frac{N_c^2 M_B^2\Lambda_Y^2}{(k^2+M_B^2)^2})$, matching Eq. (10) of [2]). Set $x = q/\Lambda_Y$ and let $(x_{\rm bu}, x_{\rm sh})$ solve $(1-\alpha)A_{\rm in}(x_{\rm bu}) = A_{\rm in}(x_{\rm sh})$ ($A_{\rm in}(x) = -(1+x)e^{-x}$) and $n_B$-conservation. Define the dual measure $\eta\, d\lambda(x)$ so that $g(x) \equiv \eta(\varphi_Y * \lambda)(x)$ equals $\mu - E(x)$ on $[0, x_{\rm bu}]$ and $C_{\rm out} e^{-x}/x$ on $[x_{\rm bu}, \infty)$, with $\mu = [E(x_{\rm sh}) - \gamma E(x_{\rm bu})]/(1-\gamma)$ and $\gamma = (x_{\rm bu}/x_{\rm sh})e^{-(x_{\rm sh}-x_{\rm bu})} \in (0,1)$, so $\Phi(x_{\rm bu}) = \Phi(x_{\rm sh}) = 0$. Then:

1. **Nonnegative bulk multiplier:** $\eta\lambda_{\rm reg}(x) = \hat L_Y[\mu - E](x) = \Lambda_Y^{-2}(\mu - \Lambda_Y^2\hat L_Y[E](x)) > \Lambda_Y^{-2}(\mu - E(x_{\rm bu})) > 0$ strictly on $[0, x_{\rm bu}]$.
2. **Strict convexity of $\Phi$ on $[x_{\rm bu}, \infty)$:** $g''(x) = C_{\rm out}(x^2+2x+2)x^{-3}e^{-x} > 0$ and $E''(x) > 0$, so $\Phi(x) < 0$ on $(x_{\rm bu}, x_{\rm sh})$, $\Phi(x) > 0$ on $(x_{\rm sh}, \infty)$, and the boundary delta weight $c_{\rm bu} = g'(x_{\rm bu}^-) - g'(x_{\rm bu}^+) = -\Phi'(x_{\rm bu}^+) > 0$ strictly.
3. **Primal feasibility $f_Q < 1$ on $(x_{\rm bu}, \infty)$:** On $(x_{\rm bu}, x_{\rm sh})$, $\frac{d}{dx}[x^2 f_Q'(x)] = x^2[f_Q(x) - \eta N_c^3]$ with $f_Q(x_{\rm bu}) = 1, f_Q'(x_{\rm bu}) = 0, f_Q''(x_{\rm bu}^+) = 1 - \eta N_c^3 < 0$. If $f_Q$ ever rose back to $1$ at a first point $x_1 > x_{\rm bu}$, we would have $x_1^2 f_Q'(x_1) \ge 0$, contradicting $\int_{x_{\rm bu}}^{x_1} x^2[f_Q(x)-\eta N_c^3]\,dx < 0$. On $(x_{\rm sh}, \infty)$, $f_Q(x) = d_- e^{-x}/x$ is strictly decreasing.
4. **Uniqueness:** The matching root $(x_{\rm bu}, x_{\rm sh})$ is unique because $h(x_b) \equiv (1-\alpha)A_{\rm in}(x_b) - A_{\rm in}(x_s(x_b))$ satisfies $h'(x_b) = (1-\alpha)x_b[e^{-x_b} - (x_b/x_s)e^{-x_s}] > 0$ strictly for $0 < x_b < x_s$. Strict positivity of $\lambda_{\rm reg}$ on $[0, x_{\rm bu}]$ together with $\Phi < 0$ on $(x_{\rm bu}, x_{\rm sh})$ and $\Phi > 0$ on $(x_{\rm sh}, \infty)$ forces $f_B = 1$ on $(k_{\rm bu}, k_{\rm sh})$, $f_B = 0$ on $(k_{\rm sh}, \infty)$, and $f_Q \equiv 1$ on $[0, x_{\rm bu}]$, whence applying $\hat L_Y$ forces $f_B = (\eta N_c^3)^{-1}$ a.e. on $(0, k_{\rm bu})$ — unique on all of $[0, \infty)$. $\square$

Numerical verification (Module 2 of `solve_pc003747.py`) confirms `cert_ok = True` across all $r \in [1.001, 50]$ for $\eta \in \{2/3, 1, 2, 4\}$ and both nonrelativistic and relativistic ($M_N/\Lambda_Y = 0.939/0.4$ and $0.939/0.2$) dispersions. Selected $\eta=1$ nonrelativistic values ($x_{\rm sat} = 0.300453$):

| $r = n_B/n_{\rm sat}$ | $k_{\rm bu}/k_{\rm sat}$ | $k_{\rm sh}/k_{\rm sat}$ | Shell Frac. | $E/E_{\rm idB}$ | $\mu_B/E_{\rm sat}$ | $\lambda_{\rm reg}(x_{\rm bu})$ | $c_{\rm bu}$ | Hollow $\max f_Q$ (exact) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.001 | 0.023 | 1.000 | 1.000 | 1.00002 | 1.0180 | 27.4 | 60.6 | 1.000008 |
| 1.050 | 0.169 | 1.018 | 1.000 | 1.00730 | 1.1852 | 27.5 | 9.25 | 1.000408 |
| 1.500 | 0.601 | 1.196 | 0.995 | 1.20433 | 2.2040 | 27.7 | 3.27 | 1.005234 |
| 2.000 | 0.903 | 1.394 | 0.986 | 1.47603 | 3.3723 | 28.0 | 2.43 | 1.011726 |
| 5.000 | 2.070 | 2.384 | 0.934 | 2.75904 | 10.948 | 29.7 | 1.46 | 1.058975 |
| 10.00 | 3.290 | 3.538 | 0.868 | 3.94965 | 23.202 | 32.0 | 1.21 | 1.141033 |
| 50.00 | 7.733 | 7.912 | 0.657 | 6.45085 | 97.748 | 42.4 | 1.14 | 1.655206 |

Notice that a pure hollow shell (with $f_Q(0) = 1$) *violates* $f_Q \le 1$ at $q > 0$ for Yukawa at every $r > 1$ (by $+0.52\%$ at $r=1.5$, $+5.90\%$ at $r=5$, $+14.1\%$ at $r=10$; refined 4000-pt peaks shown for $r=1.001, 5.0$, while `results.json` 120-pt $q$-grid gives $1.000004$ and $1.058877$).

### 3.4 Theorem 3: Non-Flatness (Gaussian) and 3-Segment Impossibility (Exponential)

- **Entire-analytic kernels (e.g., Gaussian):** For any bounded compactly supported $f_B$, $f_Q(q)$ extends to an entire analytic function of $q \in \mathbb{C}^3$. Hence $f_Q(q) \equiv 1$ cannot hold on any open ball $[0, q_{\rm bu}]$ (else $f_Q \equiv 1$ everywhere and $n_B = \infty$).
- **Exponential kernel** ($\hat L_E = (-\nabla_q^2 + \Lambda_E^{-2})^2$): Suppose a three-segment solution satisfies $f_Q \equiv 1$ on $[0, x_b]$, $\hat L_E[f_Q] = K \equiv \eta N_c^3 > 1$ on $[x_b, x_s]$, and $\hat L_E[f_Q] = 0$ on $[x_s, \infty)$ with $C^3$ continuity (required to avoid $\delta, \delta', \delta'', \delta'''$ in $f_B$). Setting $u = x - x_b$ and $w(x) = x f_Q(x)$, the unique $C^3$ solution from $x_b$ yields $g(u) \equiv (\partial_u + 1)^2 w = K(x_b + u + 2) + (K-1)[(x_b+1)u - (x_b+2)]e^u$. On the exterior branch, $(\partial_u+1)^2 w_{\rm out} \equiv 0$, requiring $g(u_s) = g'(u_s) = 0$. Yet $g(0) = x_b + 2 > 0$, $g'(0) = 1 > 0$, and $g''(u) = (K-1)[(x_b+1)u + x_b]e^u > 0$ strictly for all $K > 1, x_b > 0, u \ge 0$. Thus $g(u) > x_b + 2 > 2$ everywhere and **no three-segment IdylliQ-type plateau solution exists**. $\square$

### 3.5 Theorem 4: Hollow-Shell Optimality and Exact $\mu_B$ Jump for Finite-$\varphi_0(0)$ Kernels

If $\varphi_0(0) < \infty$ and $E_B(k) + \eta\lambda_0\varphi_0(k/N_c) - \mu$ has the sign pattern $(+,-,+)$ on $[0, k_{\rm hole})$, $(k_{\rm hole}, k_{\rm sh})$, $(k_{\rm sh}, \infty)$ — verified numerically via KKT duality for Gaussian, Exponential, Dipole, and MIT Bag whenever $1 < r \le r_2$ — then the optimal dual measure is a single point mass at $q = 0$, $d\lambda(q) = \lambda_0 (2\pi)^3 \delta^{(3)}(q)$, and the *exact* global minimizer is a **pure hollow shell** $f_B^*(k) = \Theta(k_{\rm sh}-k)\Theta(k-k_{\rm hole})$ with $f_B = 0$ on $[0, k_{\rm hole})$. Solving $\Phi(k_{\rm hole}) = \Phi(k_{\rm sh}) = 0$ gives
$$
\lambda_0 = \frac{E_B(k_{\rm sh}) - E_B(k_{\rm hole})}{\eta[\varphi_0(k_{\rm hole}/N_c) - \varphi_0(k_{\rm sh}/N_c)]}, \qquad
\lim_{n_B \to n_{\rm sat}^+} \frac{\mu_B(n_B) - E_B(0)}{E_B(k_{\rm sat}) - E_B(0)} = \frac{\varphi_0(0)}{\varphi_0(0) - \varphi_0(k_{\rm sat}/N_c)}.
$$
Physically, because $\varphi_0$ is convex in $k^2$ on $[0, k_{\rm sat}]$, removing a baryon from $k = 0$ frees strictly more $f_Q(0)$ phase space per unit kinetic energy than removing one from $k_{\rm sat}^-$, so a hole opens immediately at $k=0$ with $k_{\rm hole} \propto (n_B - n_{\rm sat})^{1/3}$ and $\mu_B$ (and $P = \mu_B n_B - \varepsilon$) jumps discontinuously at $n_{\rm sat}^+$, producing a $\delta$-function divergence in $c_s^2$. (For Yukawa, $\varphi_Y(0) = \infty$ makes the ratio $1.000$, explaining why Yukawa alone is continuous!)

### 3.6 Full Post-Saturation Phase Diagram (Exact LP vs. Hollow Shell vs. IdylliQ 2-Parameter Ansatz)

Summary of kernel thresholds ($\eta = 1$, nonrelativistic). By the divergence theorem, the curvature at the origin is $f_Q''(0) = \frac{\eta N_c^3}{6\pi^2}[p_s^2\varphi_0'(p_s) - (1-\alpha_{\rm bulk})p_b^2\varphi_0'(p_b)]$ (with $\alpha_{\rm bulk}=0$ for hollow shell and $(\eta N_c^3)^{-1}$ for Id2p). For the Id2p ansatz with $C_0(p_s)=(1-\alpha)C_0(p_b)$, $h(p) \equiv p^2\varphi_0'(p)/C_0(p)$ is strictly decreasing on $(0,\infty)$ for both Exponential ($h(p) = -p^2/(1+p+p^2/2)$) and Gaussian (since the $\chi_3$ hazard rate is strictly increasing and multiplied by $p$), proving $f_Q''(0) < 0$ strictly for all $r > 1$ (excluding any local minimum at $q=0$):

| Kernel | $\varphi_0(k_{\rm sat}/3)/\varphi_0(0)$ | Exact $\mu_B(n_{\rm sat}^+)/E_{\rm sat}$ | $r_2$: exact $f_Q''(0)=0$ (`results.json` `1e-6` overshoot) | $r_{\rm Id}$: exact $f_Q''(0)=0$ (`results.json` `1e-6` overshoot) |
|---|---:|---:|---:|---:|
| Yukawa | 0 | **1.0000** (continuous) | 1.000 | $\infty$ (Theorem 2) |
| Exponential | 0.4852 | **1.9423** | **4.3462** (`4.3556`) | $> 1000$ (log-space check) |
| Dipole | 0.8120 | **5.3196** | **3.6823** (`3.6884`) | **8.7792** (`8.8283`, $+0.56\%$) |
| Gaussian | 0.8675 | **7.5479** | **4.1207** (`4.1266`) | $> 200$ (`erfc` check) |
| MIT Bag | 0.8727 | **7.8551** | **4.3991** (`4.4036`) | **5.5983** (`5.6009`) |
| Box | 1.0000 | detached ($14.68$ at $r=1.02$) | 1.000 | fails ($6.25\times E_{\rm LP}$ at $r=1.02$) |

Representative exact LP results ($\eta=1$; all dual gaps $\le 10^{-13}$):

| Kernel | $r$ | $E_{\rm LP}/E_{\rm idB}$ | $\mu_B/E_{\rm sat}$ | $P/P_{\rm idB}$ | Active $q/k_{\rm sat}$ | Hollow exact? | Id2p $\Delta E/E_{\rm LP}$ | Id2p $\max f_Q$ | Optimal $f_B^*(k/k_{\rm sat})$ structure |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|
| **Gauss** | 1.02 | 1.2144 | 7.740 | 17.275 | $\{0\}$ | YES | +0.006% | 1.00000 | `[0, 0.53]:0, [0.53, 1.05]:1` |
| **Gauss** | 1.10 | 1.9836 | 8.296 | 16.489 | $\{0\}$ | YES | +0.081% | 1.00000 | hollow shell |
| **Gauss** | 1.50 | 4.3877 | 10.487 | 13.427 | $\{0\}$ | YES | +1.128% | 1.00000 | `[0, 1.78]:0, [1.79, 1.93]:1` |
| **Gauss** | 2.00 | 5.7474 | 12.513 | 11.085 | $\{0\}$ | YES | +3.330% | 1.00000 | hollow shell |
| **Gauss** | 4.00 | 6.8478 | 17.382 | 6.973 | $\{0\}$ | YES | +14.273% | 1.00000 | `[0, 3.15]:0, [3.16, 3.28]:1` |
| **Gauss** | 6.00 | 6.9924 | 24.573 | 8.117 | detached | NO (1.064) | +19.082% | 1.00000 | shifted hollow shell |
| **Gauss** | 8.00 | 7.2889 | 32.248 | 9.222 | $\{1.008\}$ | NO (1.182) | +17.243% | 1.00000 | `[0, 4.10]:0, [4.11, 4.26]:1` |
| **Gauss** | 12.00 | 7.6792 | 42.304 | 8.658 | $\{0, 1.222\}$ | NO (1.441) | +13.794% | 1.00000 | **core `[0,0.87]:1`, gap, `[4.98,5.12]:1`** |
| **Gauss** | 20.00 | 8.0930 | 61.828 | 8.839 | $\{0, 1.62\}$ | NO (1.948) | +9.591% | 1.00000 | **2 shells: `[2.82,2.93]:1`, `[6.27,6.42]:1`** |
| **Exp** | 1.02 | 1.0408 | 2.416 | 4.399 | $\{0\}$ | YES | +0.014% | 1.00000 | `[0, 0.30]:0, [0.30, 1.01]:1` |
| **Exp** | 1.50 | 2.1562 | 5.260 | 6.802 | $\{0\}$ | YES | +1.026% | 1.00000 | `[0, 1.14]:0, [1.14, 1.44]:1` |
| **Exp** | 4.00 | 4.6595 | 14.377 | 7.275 | $\{0\}$ | YES | +8.236% | 1.00000 | `[0, 2.55]:0, [2.56, 2.75]:1` |
| **Exp** | 8.00 | 5.8037 | 27.130 | 8.251 | $\{0.873\}$ | NO (1.070) | +11.147% | 1.00000 | **core `[0,0.38]:1`, gap, `[3.65,3.84]:1`** |
| **Exp** | 20.00 | 7.0549 | 56.819 | 8.696 | 46 pts | NO | +7.884% | 1.00000 | chattering band (energy converged; 79 segs at $N=600$, mesh-dependent) |
| **Dipole** | 1.02 | 1.1423 | 5.494 | 11.842 | $\{0\}$ | YES | +0.006% | 1.00000 | `[0, 0.46]:0, [0.46, 1.04]:1` |
| **Dipole** | 1.50 | 3.3758 | 7.995 | 10.189 | $\{0\}$ | YES | +0.951% | 1.00000 | `[0, 1.53]:0, [1.53, 1.72]:1` |
| **Dipole** | 8.00 | 6.5595 | 29.626 | 8.677 | $\{0.954\}$ | NO (1.163) | +8.993% | 1.00000 | **core `[0,0.41]:1`, gap, `[3.90,4.07]:1`** |
| **Dipole** | 12.00 | 7.0468 | 40.576 | 8.783 | $\{0, 1.23\}$ | NO (1.358) | +5.688% | **1.00269** | **2 shells: `[1.33,1.44]:1`, `[4.75,4.91]:1`** |
| **Dipole** | 20.00 | 7.5300 | 59.203 | 8.793 | $\{0.71, 1.63\}$ | NO (1.721) | +2.265% | **1.01564** | **2 shells: `[2.75,2.86]:1`, `[6.00,6.16]:1`** |
| **MIT Bag** | 4.00 | 6.6029 | 16.212 | 6.180 | $\{0\}$ | YES | +10.972% | 1.00000 | `[0, 3.09]:0, [3.10, 3.23]:1` |
| **MIT Bag** | 8.00 | 6.8804 | 30.984 | 9.044 | $\{1.00\}$ | NO (1.204) | +2.420% | **1.05212** | shifted hollow shell |
| **MIT Bag** | 12.00 | 7.2762 | 39.086 | 7.728 | 2 pts | NO (1.517) | -11.671% | **1.21926** | **core `[0,0.91]:1`, gap, `[4.87,5.02]:1`** |
| **MIT Bag** | 20.00 | 7.7124 | 59.850 | 8.739 | 3 pts | NO (2.130) | -29.248% | **1.61005** | 2 shells |
| **Box** | 1.02 | 1.4409 | 14.679 | — | $\{0.33\}$ | NO | +524.5% | 1.00000 | `[0, 0.99]:1`, gap, `[3.15, 3.16]:0.1` |
| **Box** | 1.50 | 6.7504 | 14.772 | — | $\{0.33\}$ | NO | +24.7% | 1.00000 | `[0, 0.90]:1`, gap, `[3.15, 3.17]:1` |

*(For MIT Bag at $r = 12, 20$, the negative Id2p $\Delta E/E_{\rm LP}$ reflects severe infeasibility of Id2p: $\max f_Q = 1.219, 1.610$. For Gaussian, the hollow shell produces extreme stiffening: $P/P_{\rm idB} = 17.28$ at $r=1.02$! Also note the normalization in the Yukawa dual table: `solve_pc003747.py` sets $E(x) = \frac{1}{2} N_c^2 x^2$, so $\Lambda_Y^2 \hat L_Y[E](x) = N_c^2(\frac{x^2}{2} - 3)$ and $\lambda_{\rm reg}(x_{\rm bu}) = \mu - E(x_{\rm bu}) + 27 > 27$.)*

**Dependence on $\eta$ and relativistic dispersion (Gaussian):** Changing $\eta$ modifies $x_{\rm sat}$ and hence the jump magnitude: $\mu_B(n_{\rm sat}^+)/E_{\rm sat} = 5.136$ ($\eta=5/9$, polarized PNM), $5.786$ ($\eta=2/3$, unpolarized PNM), $7.548$ ($\eta=1$, SNM), $11.919$ ($\eta=2$, unpolarized $\Delta^{++}$), $18.860$ ($\eta=4$, symmetric $\Delta$), with $E_{\rm LP}/E_{\rm idB}$ at $r=1.5$ rising from $3.140$ to $10.227$ (all pure hollow shells). With relativistic dispersion $E_B(k)=\sqrt{k^2+M_N^2}-M_N$, the saturation jump ratio $\mu_B(n_{\rm sat}^+)/E_{\rm sat} = 7.548$ is **unchanged**, and at $r=1.5$ we get $E_{\rm LP}/E_{\rm idB} = 4.095$ ($r_q=0.8\,\mathrm{fm}$, $M_N/\Lambda_G=4.40$) and $3.685$ ($\Lambda_G=0.4\,\mathrm{GeV}$, $M_N/\Lambda_G=2.35$), still pure hollow shells.

*Note on Saito–Miyatsu–Cheoun [3]:* Their Gaussian Quarkyonic model assumes $f_N = N_c^{-3}\Theta(k_b-k) + \Theta(k_s-k)\Theta(k-k_b)$ together with a shifted ansatz $f_Q^{>q_b}(q) = f_Q(q - q_b, k_{\rm sat})$ rather than evaluating the exact convolution, and in Eqs. (29)–(31) analytically derives the cancellation producing the discontinuity/divergent $c_s^2$ at $\rho_{\rm sat}$ for that 2-parameter Gaussian ansatz. Our exact results generalize that saturation-jump formula to arbitrary kernels (explaining why Yukawa alone is continuous) and establish that the true energy minimizer has a hollow core ($f_B = 0$), not a $1/N_c^3$ bulk, up to $r_2 = 4.121$.

---

## 4. Density-Dependent Internal Structure: Swelling vs. Squeezing and Deformation

1. **Direction of swelling vs. Fermi-ball feasibility:** For any scale-family kernel $\varphi(q;\Lambda) = \Lambda^{-3}\hat\varphi(q/\Lambda)$, exact scale invariance gives $n_{\rm sat} \propto \Lambda^3 \propto R^{-3}$. Coordinate-space **swelling** ($R/R_0 > 1$) shrinks $\Lambda$ and *worsens* Pauli violation of an unrearranged Fermi ball:

| Kernel ($\eta=1$) | $r=1.5$: $f_Q^{\rm ball}(0)$ (vac) | $+10\%$ swell | $+20\%$ swell | $r=2.0$: $f_Q^{\rm ball}(0)$ (vac) | $+10\%$ swell | $+20\%$ swell | Req. $R/R_0$ ($r=1.5$) | Req. $R/R_0$ ($r=2.0$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Yukawa | 1.274 | 1.508 | 1.755 | 1.509 | 1.782 | 2.070 | 0.874 | 0.794 |
| Gaussian | 1.462 | 1.901 | 2.407 | 1.904 | 2.466 | 3.106 | 0.874 | 0.794 |
| Exponential | 1.391 | 1.745 | 2.136 | 1.748 | 2.180 | 2.654 | 0.874 | 0.794 |
| Dipole | 1.445 | 1.863 | 2.335 | 1.865 | 2.389 | 2.976 | 0.874 | 0.794 |
| MIT Bag | 1.463 | 1.905 | 2.413 | 1.908 | 2.472 | 3.117 | 0.874 | 0.794 |
| Box | 1.500 | 1.997 | 2.592 | 2.000 | 2.662 | 3.456 | 0.874 | 0.794 |

   Preserving a baryon Fermi ball strictly via scale change requires coordinate-space **squeezing** $R/R_0 = r^{-1/3}$ ($\Lambda/\Lambda_0 = r^{1/3}$, i.e., $\langle q^2\rangle/\langle q^2\rangle_0 = r^{2/3}$: $1.310$ at $r=1.5$, $1.587$ at $r=2.0$, $2.924$ at $r=5.0$).

2. **Shape deformation at fixed RMS radius $\langle r^2 \rangle = \langle r^2 \rangle_0$ (Gaussian two-component mixture):** Consider $\varphi_{\rm def}(q) = (1-\epsilon)\varphi_G(q;\Lambda_1) + \epsilon\varphi_G(q;\kappa\Lambda_1)$ with $\Lambda_1/\Lambda_0 = \sqrt{1 - \epsilon + \epsilon/\kappa^2}$ so $\langle r^2 \rangle$ is fixed. Because shifting weight into a hard core forces the soft halo to swell (increasing $f_Q(0)$ for small $\epsilon$), at $r = 1.5$ **no** solution with $f_Q(0) \le 1$ exists for $\kappa = 2, 3, 5$ (even at $\kappa=5$, $\min f_Q(0) = 1.308$). Only extreme core–halo separation works: at $\kappa = 10$, $\epsilon_{\rm req} = 0.9691$ ($\Lambda_2/\Lambda_0 = 2.015$, $\langle q^2\rangle/\langle q^2\rangle_0 = 3.935$); at $\kappa = 20$, $\epsilon_{\rm req} = 0.9630$ ($\langle q^2\rangle/\langle q^2\rangle_0 = 15.179$). *(Exact scan results across $\kappa$ and $r$ are in `data/results.json`.)*

3. **Swelling–rearrangement tradeoff (Gaussian, fixed $n_B = 1.5\,n_{\rm sat,0}$ and $2.0\,n_{\rm sat,0}$):** As baryons swell ($R/R_0 > 1$), $n_{\rm sat} = n_{\rm sat,0}(R_0/R)^3$ drops and the optimal rearranged LP state approaches the free quark Fermi sea ($E_{\rm LP}/E_{\rm idB} \to N_c^2 = 9$):
   - At $n_B = 1.5\,n_{\rm sat,0}$: $R/R_0 = 0.80$ restores an ideal Fermi ball ($f_Q^{\rm ball}(0)=0.778$, $E/E_{\rm idB}=1.000$); $R/R_0 = 1.00$ gives $E/E_{\rm idB}=4.388$; $R/R_0 = 1.05, 1.10, 1.20, 1.50, 2.00$ raise $E/E_{\rm idB}$ to $5.168, 5.741, 6.447, 6.892, 7.679$ ($85.3\%$ of $N_c^2 E_{\rm idB}$).
   - At $n_B = 2.0\,n_{\rm sat,0}$: $R/R_0 = 0.70$ restores a Fermi ball ($f_Q=0.699$); $R/R_0 = 1.00, 1.20, 1.50, 2.00$ give $E/E_{\rm idB} = 5.747, 6.798, 7.095, 7.940$ ($88.2\%$ of $N_c^2 E_{\rm idB}$).

---

## 5. Microscopic Corrections to the Impulse Convolution

### 5.1 Exact Two-Baryon Quark-Exchange Diagrams ($N_c = 3$, Gaussian Cluster)

Consider polarized single-flavor three-color baryons ($\eta = 1$, $B_{\vec{k}}^\dagger = \sum_{\vec{r}+\vec{g}+\vec{b}=\vec{k}} \tilde\Psi_0(\vec{r},\vec{g},\vec{b})\, a^\dagger_{\vec{r},R} a^\dagger_{\vec{g},G} a^\dagger_{\vec{b},B}$) with symmetric Gaussian relative wavefunction $\tilde\Psi_0 \propto \exp[-\sum_c (\vec{q}_c - \vec{k}/3)^2 / (6\Lambda_G^2)]$, whose exact single-quark marginal is $\varphi_G(\vec{q}-\vec{k}/3; \Lambda_G)$. For two baryons at $\vec{k}_1, \vec{k}_2$, antisymmetrizing within each color gives $2^3 = 8$ contractions: direct ($m=0$), one-quark exchange ($m=1$: $1R, 2\times 1G$), two-quark exchange ($m=2$: $2\times 2RG, 2GB$), and full baryon swap ($m=3$, $\propto \delta_{\vec{k}_1,\vec{k}_2}$). Defining $G_d(\vec{p}; \sigma^2) = (2\pi/\sigma^2)^{d/2} e^{-p^2/(2\sigma^2)}$ ($\int_{\vec{p}} G_d = 1$), $\Delta\vec{k}=\vec{k}_1-\vec{k}_2$, $\bar{\vec{k}}=(\vec{k}_1+\vec{k}_2)/2$, and $E_1(\Delta k) = 3^d G_d(\Delta k; 18\Lambda_G^2)$, $E_2(\Delta k) = (3/2)^d G_d(\Delta k; \frac{9}{2}\Lambda_G^2)$, the norm is $\mathcal{N}_2 = 1 - 3 E_1 + 3 E_2 - \delta_{\vec{k}_1,\vec{k}_2}$ and the connected two-baryon correction to $f_Q(\vec{q})$ is (disconnected terms cancel for $N_B$ baryons against $\mathcal{N}_{N_B}$):
$$
\Delta f_Q^{(2),\rm conn}(\vec{q}) = \frac{1}{2}\int_{\vec{k}_1,\vec{k}_2} f_B(\vec{k}_1)f_B(\vec{k}_2)\Bigl[-N_{1R} - 2N_{1G} + 2N_{2RG} + N_{2GB} + 3(E_1-E_2)(\varphi_1+\varphi_2)\Bigr],
$$
with $N_{1R} = 2\varphi_1\varphi_2$ (integrating to $-[f_Q^{\rm conv}(\vec{q})]^2$), $N_{1G} = \varphi_1(\vec{q}) G_d(\frac{\vec{k}_1-\vec{q}}{2}-\frac{\vec{k}_2}{3};\frac{7}{4}\Lambda_G^2) + (1\leftrightarrow 2)$, $N_{2RG} = 2 E_2(\Delta k) G_d(\vec{q}-\frac{\bar{\vec{k}}}{3};\frac{7}{8}\Lambda_G^2)$, and $N_{2GB} = \varphi_1(\vec{q})\varphi_2(\vec{q}-\vec{k}_1+\vec{k}_2) + (1\leftrightarrow 2)$. Exact baryon number is conserved: $\int_{\vec{q}} \Delta f_Q^{(2),\rm conn}(\vec{q}) = 0$.

- **Exact 1D Fock-space check** ($M=12, \Delta q=0.35$): Across $(k_1,k_2) \in \{(0,1),(0,3),(-3,3),(-5,2)\}$, the analytic formula matches exact fermionic state enumeration to `max|num_ex - num_th|` $= 9.4\times 10^{-6}\text{–}2.6\times 10^{-5}$ (finite-box cutoff error).
- **Exact 1D multi-baryon Pauli restoration** ($M=3, \Delta q=0.55$, 7 modes/color):

| $N_B$ | Occupied $k/\Delta q$ | $\mathrm{norm}^2$ | $f_Q^{\rm conv}(0)$ | $f_Q^{\rm exact}(0)$ | Rel. Change |
|---:|---|---:|---:|---:|---:|
| 1 | $\{0\}$ | 1.0000 | 0.2445 | 0.2445 | $0.0\%$ |
| 2 | $\{-1,1\}$ | 0.9572 | 0.4739 | 0.4486 | $-5.3\%$ |
| 3 | $\{-1,0,1\}$ | 0.9341 | 0.7184 | 0.6786 | $-5.5\%$ |
| 4 | $\{-2,-1,1,2\}$ | 0.6196 | 0.9198 | 0.7326 | $-20.4\%$ |
| 5 | $\{-2,-1,0,1,2\}$ | 0.5428 | **1.1643** | **0.9305** | **$-20.1\%$** |

- **3D thermodynamic-limit connected two-baryon correction** (Gaussian baryon Fermi ball, $N_{\rm MC} = 4\times 10^5$, MC convergence at $r=1$: $-0.4351\pm 0.0008$ at $5\times 10^4$, $-0.4348\pm 0.0004$ at $2\times 10^5$, $-0.4346\pm 0.0002$ at $8\times 10^5$):

| $r = n_B/n_{\rm sat}$ | $f_Q^{\rm conv}(0)$ | $\Delta f_Q^{(2),\rm conn}(0)$ | Rel. | $t_{1R}$ | $t_{1G}$ | $t_{2RG}$ | $t_{2GB}$ | $t_{\rm norm}$ | $q=2\Lambda_G$: $\Delta f_Q/f_Q^{\rm conv}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.1068 | $-0.0018 \pm 0.0000$ | $-1.7\%$ | $-0.011$ | $-0.010$ | $+0.009$ | $+0.009$ | $+0.001$ | $+0.4\%$ |
| 0.25 | 0.2630 | $-0.0177 \pm 0.0000$ | $-6.7\%$ | $-0.069$ | $-0.058$ | $+0.055$ | $+0.048$ | $+0.007$ | $+1.8\%$ |
| 0.50 | 0.5158 | $-0.0917 \pm 0.0001$ | **$-17.8\%$** | $-0.266$ | $-0.220$ | $+0.202$ | $+0.153$ | $+0.040$ | $+5.0\%$ |
| 0.75 | 0.7611 | $-0.2307 \pm 0.0002$ | **$-30.3\%$** | $-0.579$ | $-0.473$ | $+0.423$ | $+0.290$ | $+0.109$ | $+8.8\%$ |
| 1.00 | 1.0000 | $-0.4345 \pm 0.0003$ | **$-43.5\%$** | $-1.000$ | $-0.808$ | $+0.707$ | $+0.446$ | $+0.220$ | $+12.8\%$ |
| 1.20 | 1.1871 | $-0.6424 \pm 0.0004$ | **$-54.1\%$** | $-1.409$ | $-1.129$ | $+0.974$ | $+0.581$ | $+0.341$ | $+16.1\%$ |
| 1.50 | 1.4616 | $-1.0247 \pm 0.0006$ | **$-70.1\%$** | $-2.136$ | $-1.694$ | $+1.430$ | $+0.795$ | $+0.580$ | $+20.9\%$ |

Note the exact cancellation at $\vec{k}_1 = \vec{k}_2 = 0$ ($N_{1R} = N_{2GB}$ and $N_{1G}(0) = N_{2RG}(0)$), giving the observed $O((f_Q^{\rm conv})^2 k_F^2/\Lambda_G^2)$ scaling — small at dilute density ($-1.7\%$ at $0.1\,n_{\rm sat}$), but already $-17.8\%$ at $0.5\,n_{\rm sat}$ and $-43.5\%$ at $n_{\rm sat}$ (pushing quarks outward to higher $q$).

### 5.2 Relativistic Lorentz-Boost Estimate

Using the invariant phase-space Jacobian $\varphi_{\rm boost}(\vec{q};\vec{k}) = (E_q^*/E_q)\varphi_0(\vec{q}^*(\vec{q},\vec{k}))$ for on-shell constituent quarks of mass $M_Q = M_N/3$ ($M_N = 0.939\,\mathrm{GeV}$), at $\vec{q} = 0$ we get $q^*_\parallel = -k/3$ and $\varphi_{\rm boost}(0;k) = \gamma(k)\varphi_0(k/3)$. Integrating over the Gaussian SNM Fermi ball gives:
- $r_q = 0.8\,\mathrm{fm}$ ($\Lambda_G = 0.2136\,\mathrm{GeV}$, $n_{\rm sat}=2.19\,n_0$): $\gamma(k_{\rm sat}) = 1.064$, $f_Q^{\rm Lor}(0)/f_Q^{\rm Gal}(0) = 1.038$ ($+3.8\%$), $\gamma(k_{\rm sh}) = 1.221$ ($r=1.5$), $1.327$ ($r=2.0$).
- $r_q = 0.6\,\mathrm{fm}$ ($\Lambda_G = 0.2848\,\mathrm{GeV}$, $n_{\rm sat}=5.19\,n_0$): $\gamma(k_{\rm sat}) = 1.111$, $f_Q^{\rm Lor}(0)/f_Q^{\rm Gal}(0) = 1.067$ ($+6.7\%$), $\gamma(k_{\rm sh}) = 1.369$ ($r=1.5$), $1.535$ ($r=2.0$).
- $\Lambda_G = 0.4\,\mathrm{GeV}$ ($n_{\rm sat}=14.4\,n_0$): $\gamma(k_{\rm sat}) = 1.210$, $f_Q^{\rm Lor}(0)/f_Q^{\rm Gal}(0) = 1.127$ ($+12.7\%$), $\gamma(k_{\rm sh}) = 1.651$ ($r=1.5$), $1.916$ ($r=2.0$).

---

## 6. Convergence, Dual Certificates, and Exact Analytic Limiting Cases

All relied-upon LP runs use $(N_k, N_q) = (500, 450)$ for $r \le 8$ and $(600, 550)$ for $r > 8$ with Gauss–Legendre order 4; we verify convergence across $(150, 300, 600, 1000)$ (one resolution beyond our production setting):

| Benchmark | Parameter | Value | Rel. Error in $E$ | Rel. Error in $\mu_B$ | Dual Gap |
|---|---|---:|---:|---:|---:|
| Gauss $r=1.5$ vs. exact hollow shell | $N=150$ | $E/E_{\rm idB}=4.387783$ | $1.95\times 10^{-5}$ | $1.75\times 10^{-3}$ | $3.6\times 10^{-16}$ |
| Gauss $r=1.5$ vs. exact hollow shell | $N=300$ | $4.387719$ | $5.04\times 10^{-6}$ | $4.32\times 10^{-5}$ | $6.1\times 10^{-16}$ |
| Gauss $r=1.5$ vs. exact hollow shell | $N=600$ | $4.387705$ | $1.77\times 10^{-6}$ | $8.72\times 10^{-6}$ | $2.2\times 10^{-15}$ |
| Gauss $r=1.5$ vs. exact hollow shell | $N=1000$ | $4.387699$ | $4.68\times 10^{-7}$ | $1.74\times 10^{-4}$ | $1.2\times 10^{-16}$ |
| Gauss $r=1.5$ GL order ($N=600$) | GL=2 / 4 / 8 | — | $1.77\times 10^{-6}$ (all) | $8.72\times 10^{-6}$ (all) | $\le 3.3\times 10^{-15}$ |
| Gauss $r=1.5$ cutoff ($N=600$) | $k_{\max}/k_{\rm sat}=2.2/2.6/3.0/4.0$ | — | $5.8\times 10^{-7}\text{–}2.1\times 10^{-6}$ | $\le 6.2\times 10^{-4}$ | $\le 5.0\times 10^{-15}$ |
| Yukawa $r=2.0$ vs. exact 3-segment | $N=150/300/600/1000$ | — | $5.3\text{e-}5 / 1.3\text{e-}5 / 4.6\text{e-}6 / 1.4\text{e-}6$ | — | $\le 6.3\times 10^{-7}$ |
| Exp $r=20$ (multi-shell) | $N=300/600/1000$ | $7.05501 / 7.05495 / 7.05495$ | — | — | $\le 2.7\times 10^{-11}$ |

**Exact analytic limiting cases:**
- **$\varphi_0 \to \delta$ ($\Lambda_G \to 0$ at fixed $n_B$, Gaussian):** $E_{\rm LP}/E_{\rm idB} \to N_c^2 = 9$ cleanly as $\mathcal{O}(\Lambda_G^2)$: $6.8401$ ($\Lambda=0.4$), $8.2906$ ($0.2$), $8.8183$ ($0.1$), $8.9540$ ($0.05$), $8.9884$ ($0.025$; $0.128\%$ from $9$).
- **Independent 2D quadrature vs. radial $U(u)$ kernel at $q=0.25$:** max difference $0.0$ (Yukawa vs. analytic), $1.6\times 10^{-15}$ (Gauss), $9.2\times 10^{-10}$ (Exp), $1.3\times 10^{-15}$ (Dipole), $5.6\times 10^{-17}$ (MIT Bag), $8.9\times 10^{-16}$ (Box).
- **Normalization $\int_{\vec{q}}\varphi_0 = 1$:** exact $1.000000$ for Yukawa, Gauss, Exp, Dipole, Box; MIT Bag yields $0.999876$ up to $y=5000$ and $0.999969$ up to $y=20000$, with analytic UV tail $x_0/(\pi(x_0-1)y_{\max}) = 3.12\times 10^{-5}$ above $y_{\max}=20000$ (sum $= 0.99999998$).
- *(Note on $\mu_B$ convergence: the non-monotonic $O(\Delta k)$ fluctuation in `rel_err_mu` arises because the discrete bin-averaged LP chemical potential is only pinned to within the bin width around the two step discontinuities $k_{\rm hole}, k_{\rm sh}$, whereas $E_{\rm LP}$ converges cleanly as $O(N^{-2})$.)*

---

## 7. Scope, Assumptions, and Limitations

1. **No dynamical interactions beyond confinement into the kernel.** Mean-field $\sigma/\omega/\rho$ potentials, short-range $NN$ correlations (cf. `arXiv:2610.37502` in [5]), chiral symmetry restoration, and color-superconducting gaps are omitted; these modify $E_B(k)$ and shift $n_{\rm sat}$ and the stiffness quantitatively.
2. **Two-baryon truncation in the quark-exchange calculation.** Section 5.1 evaluates only the connected $\mathcal{O}(n_B^2)$ two-baryon term for a polarized Gaussian single-species state ($\eta=1$). At $n_B \gtrsim 0.5\,n_{\rm sat}$, where $|\Delta f_Q^{(2)}|/f_Q^{\rm conv} \ge 18\%$, three-baryon and higher exchanges are non-negligible; we do *not* claim a resummed 3D many-body result. (In SNM/PNM, flavor-spin exchange weights modify the $1G, 2RG, 2GB$ coefficients, though the identical-$(c,f,s)$ direct term $-[f_Q^{\rm conv}]^2$ persists with coefficient $-1$.)
3. **Toy 1D lattice for $N_B=1\text{–}5$.** The multi-baryon Fock-space check uses 7 momentum modes per color in 1D; it illustrates exact Pauli restoration, not a 3D continuum EOS.
4. **Free-quark boost Jacobian.** Section 5.2 evaluates the Lorentz boost only at $\vec{q} = 0$ using on-shell constituent quarks ($M_Q = M_N/3$) and does not perform a covariant Bethe–Salpeter or bag-boundary Lorentz boost.
5. **Linear energy functional and radial symmetry.** Only spherically symmetric $f_B(k)$ and strictly increasing convex $E_B(k)$ are optimized; anisotropic Fermi surfaces or paired/clustered phases are outside scope.
6. **MIT bag UV tail.** The hard-wall cavity kernel has $\varphi_{\rm bag}(y) \sim 12.31\,y^{-4}$, so $\langle q^2 \rangle = \infty$; only fixed-$\langle r^2 \rangle$ matching is defined for it.

---

## 8. Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-003747/solve_pc003747.py
```

- Script: `submission/PC-003747/solve_pc003747.py` (~140 s single-threaded, `< 400 MB` RAM)
- Outputs: `submission/PC-003747/data/results.json` and `submission/PC-003747/data/summary.txt`

---

## References (opened sources)

1. T. Kojo, *"A quarkyonic matter model"*, [arXiv:2606.00943](https://arxiv.org/abs/2606.00943) (2026) — full HTML opened; Eqs. (12)–(34), (36)–(37), Sec. 3.3.
2. Y. Fujimoto, T. Kojo, and L. D. McLerran, *"Momentum Shell in Quarkyonic Matter from Explicit Duality: A Dual Model for Cold, Dense QCD"*, Phys. Rev. Lett. **132**, 112701 (2024), [arXiv:2306.04304](https://arxiv.org/abs/2306.04304) — full HTML opened; Eq. (10), $n_B/n_0 = 2.58(\Lambda/0.4\,\mathrm{GeV})^3$, swelling remark.
3. K. Saito, T. Miyatsu, and M.-K. Cheoun, *"Quarkyonic Quark-Meson Coupling Model for Nuclear and Neutron Matter"*, [arXiv:2512.04505](https://arxiv.org/abs/2512.04505) (2025/2026) — full HTML opened; Gaussian ansatz, discontinuity at $\rho_{\rm sat}$, open boundary-condition remark in Sec. IV, PNM/SNM ratio.
4. M. Bluhm, Y. Fujimoto, and M. Nahrgang, *"Statistical Mechanics of Quarkyonic Matter"*, [arXiv:2604.00247](https://arxiv.org/abs/2604.00247) (2026) — full HTML opened; Yukawa-kernel $T>0$ extension.
5. Related abstracts checked (not relied on for numerical values): [arXiv:2403.15375](https://arxiv.org/abs/2403.15375), [arXiv:2405.11074](https://arxiv.org/abs/2405.11074), [arXiv:2409.12088](https://arxiv.org/abs/2409.12088), [arXiv:2410.22758](https://arxiv.org/abs/2410.22758), [arXiv:2412.20442](https://arxiv.org/abs/2412.20442), [arXiv:2506.22670](https://arxiv.org/abs/2506.22670), [arXiv:2509.03138](https://arxiv.org/abs/2509.03138), [arXiv:2603.19839](https://arxiv.org/abs/2603.19839), [arXiv:2610.36316](https://arxiv.org/abs/2610.36316), [arXiv:2610.37502](https://arxiv.org/abs/2610.37502), [arXiv:2611.40584](https://arxiv.org/abs/2611.40584), and the three INSPIRE citations of 2606.00943 as of Dec 2026 (`2607.09280`, `2609.23292`, `2612.36933`).
