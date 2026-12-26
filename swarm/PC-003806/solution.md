# PC-003806 — Escape Mechanism of Gravitationally Trapped H II Regions from Dense Population III Protostellar Accretion Disks

**Verdict:** `partial` (2D axisymmetric resonant Lyα Fokker–Planck/MCRT transfer + 2D axisymmetric EUV+Lyα+prescribed-jet RHD; omits 3D self-consistent RMHD jet launching, spiral disk fragmentation, and non-LTE H₂/heating feedback).  
**Date:** 2026-12-25  
**Compute budget:** `OMP_NUM_THREADS=3` (≤3 CPU cores, no GPU); Stage 2A CSVs sum to 1810 s wall time (plus ~1188 s re-solving stiff `Np_t=10^26` cells); Stage 2B `rhd_2b_summary.csv` sums to 606 s (plus ~1050 s for lighter envelopes, `snap_jet3e4.csv`, and `fastjet` scans).  
**Directory size:** 2.1 MB (`work/PC-003806/`).

---

## Executive Summary

We address the open question in `PC-003806` — whether magnetically driven jets/outflows, resonant Lyα radiation pressure, or their combination can lower the polar gas column of a dense Population III protostellar disk enough for a sustained H II region to break out before accretion ends, and how breakout alters accretion — within a **2D axisymmetric disk + bipolar-cavity geometry** using three self-contained C++/OpenMP solvers verified against analytical and Monte Carlo benchmarks: (i) a 2D axisymmetric resonant Lyα Fokker–Planck solver (`fp2d_solver.cpp`) including Nebrin et al. (2025) H I/He I/H₂/H⁺/$e^-$ $2p\to 2s$ destruction, H₂ B–X line overlap, atomic recoil, and velocity divergence; (ii) a 2D axisymmetric Lyα Monte Carlo code (`mcrt2d.cpp`) with exact cavity-wall bounces, Keplerian rotation, and bipolar outflow; and (iii) a 2D axisymmetric spherical-polar PLM/HLLE RHD solver (`rhd2d.cpp`) with exact radial Case-B EUV ray-tracing, radial Nebrin+2025-calibrated Lyα radiation pressure, and a prescribed bipolar jet.

**Main quantitative conclusions (scoped strictly to the tested 2D axisymmetric model):**

1. **Spitzer–Greenstein ceiling and H₂ line destruction:** At typical Pop III cavity-wall conditions ($n_{\rm H}=10^{12}\text{ cm}^{-3}$, $T=10^3\text{ K}$, $f_{\rm H_2}=10^{-5}$), H I + He I $2p\to 2s$ collisions saturate $p_{d,\rm HI}=4.3645\times 10^{-9}$, matching the exact two-photon ceiling $A_{2\gamma}/(3A_{{\rm Ly}\alpha})=4.3738\times 10^{-9}$. In warm H₂-bearing gas ($n_{\rm H}=10^{11}\text{ cm}^{-3}$, $T=2000\text{ K}$, $f_{\rm H_2}=10^{-3}$), H₂ B–X overlap adds $p_{d,\rm H_2}=1.8995\times 10^{-8}$ ($p_{d,\rm tot}=2.3304\times 10^{-8}$, **5.33× above the Spitzer ceiling**).
2. **Sharp 2D Lyα breakout boundary (`grid1_Mstar_NHI.csv`, 60/60 converged, $\theta_c=20^\circ$, $r_{\rm src}=0.8\text{ au}$):** Accounting for $2p\to 2s$ + H₂ destruction, recoil, and lateral cavity leakage places the outer polar Eddington boundary ($\mathrm{Edd}_{\rm out}=1$ for $r>5\text{ au}$) at actual polar column $N_{\rm HI,pole}^{\rm crit} = 1.69\times 10^{23}\text{ cm}^{-2}$ ($20\,M_\odot$), $3.64\times 10^{23}$ ($40\,M_\odot$), $4.10\times 10^{23}$ ($60\,M_\odot$), $4.74\times 10^{23}$ ($85\,M_\odot$), $5.36\times 10^{23}$ ($120\,M_\odot$), and $5.51\times 10^{23}\text{ cm}^{-2}$ ($200\,M_\odot$) — **9.9–17.1× lower** than Chen et al. (2026, `arXiv:2604.00197v3`) Sec. IV.2's literal fixed-$M_F=50$ estimate (**6.9–12.0× lower** at matched $\mu_{\rm H}=1.33, f_\alpha=2/3$). The boundary plateaus above $85\,M_\odot$ as $Q_{\rm LyC}/M_*$ saturates and $f_{\rm dest}\to 99.8\%$.
3. **Lyα alone fails in dense trapped envelopes and succeeds only after polar clearing:** At $M_*=60\,M_\odot$ and $N_{\rm HI,pole}=5.23\times 10^{25}\text{ cm}^{-2}$ (near the `2604.00197` $10^{26\text{–}27}\text{ cm}^{-2}$ regime), converged 2D FP gives $\mathrm{Edd}_{\rm out}=0.0146$ (**68× sub-Eddington**, $f_{\rm dest}=0.9949$); omitting $2p\to 2s$/H₂ falsely raises $\mathrm{Edd}_{\rm out}$ by **225×** to $3.27$ (and by **490×**, $0.693\to 339.6$, at $N_{\rm HI,pole}=5.23\times 10^{23}\text{ cm}^{-2}$). Once a cavity is cleared to $N_{\rm HI,pole}=5.23\times 10^{21}\text{ cm}^{-2}$, $\mathrm{Edd}_{\rm out}=2768$ ($E_{50}=2367$), driving explosive polar clearing.
4. **Cavity leakage and fixed-$x_c$ velocity-gradient suppression:** Widening $\theta_c: 10^\circ\to 45^\circ$ reduces $\mathrm{Edd}_{\rm out}$ by **41.3%** at $N_{\rm HI,pole}=5.23\times 10^{23}\text{ cm}^{-2}$ ($0.786\to 0.461$) via lateral leakage into the disk wall, while polar beaming peaks at $37.6\times$ ($10^\circ$) to $3.4\times$ ($45^\circ$) at $5.23\times 10^{21}\text{ cm}^{-2}$. In 2D MCRT ($N_{\rm HI,pole}=10^{17}\text{ cm}^{-2}$, **fixed core-skipping $x_c=2.0$**), Keplerian rotation ($v_K(1\text{ au})=230\text{ km s}^{-1}$) cuts total $M_F$ by **3.73×** ($10.06\to 2.70$) and polar outflow ($100\text{ km s}^{-1}$) cuts polar $M_{F,\rm pole}$ by **55.9×** ($0.536\to 0.0096$). *Important caveat:* at this moderate optical depth ($\tau_0=1.86\times 10^4$, $a_v\tau_0=27.7$), $x_c=2.0$ is **not converged in $x_c$** — independent brute-force ($x_c=0$) verification yields static $M_F=34.15\pm 5.95$, $M_{F,\rm pole}=2.87$, and $2.84$ wall bounces (3.4×/5.4×/2.4× higher than $x_c=2.0$), though $f_{\rm esc,pole}=0.141$ vs $0.143$ is invariant; the MCRT velocity trends should therefore be read at fixed $x_c=2.0$.
5. **Stage 2B 2D RHD dynamics — false breakout, jet self-trapping paradox, hollow sheath, and tenuous-jet + Lyα synergy ($M_*=60\,M_\odot$, $r\in[2,500]\text{ au}$, $t=0.25\text{ kyr}$, $r_g=274.5\text{ au}$):**
   - **Dense trapped disk ($n_{\rm env,1\,au}=10^{12}\text{ cm}^{-3}$):** EUV-only, 2A-calibrated Lyα, fixed-$M_F=50$ Lyα, filled jets ($\dot{M}_j\le 10^{-3}\,M_\odot\text{ yr}^{-1}$, $v_j=400\text{ km s}^{-1}$), and fast tenuous jets ($\dot{M}_j=10^{-5}$, $v_j=1000\text{ km s}^{-1}$) all stay strictly trapped at the pole ($R_{\rm ion,pole}=2.00\text{–}2.07\text{ au}$, $f_{\rm brk}=0.00$). However, a strong filled jet ($\dot{M}_j=3\times 10^{-4}$, $v_j=400\text{ km s}^{-1}$) cuts $\dot{M}_{\rm in}$ by **12.3×** ($1.95\times 10^{-4}\to 1.58\times 10^{-5}\,M_\odot\text{ yr}^{-1}$) and evacuates an **off-axis ionized sheath** ($n_{\rm H}\sim 7\times 10^6\text{ cm}^{-3}$ at $2\text{ au}$, $R_{\rm ion}(20.2^\circ)=105.8\text{ au}$) even while its dense neutral core ($n_{\rm H}=4.5\times 10^{11}\text{ cm}^{-3}$) self-traps EUV photons at $2.0\text{ au}$.
   - **Intermediate envelope ($n_{\rm env,1\,au}=3\times 10^{11}\text{ cm}^{-3}$):** Fixed $M_F=50$ triggers a **false polar breakout** ($R_{\rm ion,pole}=500\text{ au}$, $t_{\rm brk}=0.044\text{ kyr}$, $M_{\rm acc}=0.00114\,M_\odot$), whereas 2A-calibrated Lyα stays **pole-trapped** ($R_{\rm ion,pole}=5.19\text{ au}$, $M_{\rm acc}=0.01039\,M_\odot$, **9.1× higher**) with off-axis breakout ($f_{\rm brk}=0.55$). A fast tenuous jet alone is trapped ($2.24\text{ au}, f_{\rm brk}=0.00$), but adding 2A-calibrated Lyα (`leak=0.5`) opens an off-axis breakout channel ($f_{\rm brk}=0.20$, $M_{\rm acc}: 0.01934\to 0.01615\,M_\odot$, $-16.5\%$).
   - **Marginal envelope ($n_{\rm env,1\,au}=10^{11}\text{ cm}^{-3}$):** EUV-only reaches $R_{\rm ion,pole}=247.4\text{ au}$ ($<r_g=274.5\text{ au}$, $f_{\rm brk}=0.55$, $M_{\rm acc}=0.00252\,M_\odot$); 2A-calibrated Lyα drives **true polar breakout** ($500\text{ au}$, $t_{\rm brk}=0.0375\text{ kyr}$, $M_{\rm acc}=0.000387\,M_\odot$, **6.5× lower**; disk survives at $R_{\rm eq}=4.50\text{ au}$); fixed $M_F=50$ **falsely photoevaporates the equator** ($R_{\rm eq}=500\text{ au}$, $f_{\rm brk}=1.00$). A filled jet above the self-trapping threshold ($3\times 10^{-5}, 400\text{ km s}^{-1}$; analytic recombination ratio $3.87\times Q_{\rm LyC}/4\pi$) **chokes** the pole back to $2.76\text{ au}$, whereas a **fast tenuous jet below self-trapping** ($10^{-5}, 1000\text{ km s}^{-1}$; analytic ratio $0.069\times$, $N_{\rm HI,jet}=2.21\times 10^{23}<N_{\rm HI,pole}^{\rm crit}$) breaks out in $0.0125\text{ kyr}$ ($R_{\rm eq}=4.49\text{ au}$), and combining it with 2A-calibrated Lyα (`leak=0.5`) cuts $M_{\rm acc}$ by **6.4×** ($0.000394$ vs $0.00252\,M_\odot$) and $\dot{M}_{\rm final}$ by **102×** ($5.02\times 10^{-8}$ vs $5.14\times 10^{-6}\,M_\odot\text{ yr}^{-1}$; **54×** below fast jet alone).

---

## 1. Context, Literature Check, and Exact Gap

We verified all source papers and searched post-source literature through December 2026 (`work/triage/pop3.md`). No paper found solves `PC-003806`:

- **Opened full HTML papers:**
  - `arXiv:2202.09803v1` (Jaura et al. 2022, MNRAS 512, 116; Sec. 5.3, 6): 3D RHD, no B/jets/Lyα; H II trapped $<1\text{ au}$ over 20 kyr.
  - `arXiv:2405.18265` (`doi:10.1093/mnras/staf803`, Sharda & Menon 2025, POPSICLE): 3D ideal RMHD, EUV only; H II trapped 5 kyr.
  - `arXiv:2409.19288v2` (Nebrin et al. 2025, MNRAS 537, 1646, upd. 2025-01-09; Sec. 2.4.5–2.4.6, 3.3, Eqs. 5–6, 67–76, 99–110, Table 1): analytical Lyα transfer + ab initio H I $2p\to 2s$ rate and H₂ B–X overlap; argues $2p\to 2s$ suppresses 1D $M_F$ at Pop III densities and motivates detailed multi-D modeling.
  - `arXiv:2602.02953v1` (Meziani et al. 2026, Feb 2026, FORGE'd; Sec. III.2, IV): 3D RMHD with prescribed jet ($f_w=0.3$, $v_{\rm jet}=0.3 v_K(R_*)$) at $<100\text{ au}$ resolution; 0 hits for `H II` or `cavity`/`cavities`; neglects Lyα.
  - `arXiv:2604.00197v3` (Chen et al. 2026, ApJ 1008, 253, upd. 2026-09-15, POPSICLE; Sec. IV.2): 3D ideal RMHD to 55 kyr, H II confined $\sim 100\text{ au}$; plugs fixed $M_F=50$ into
    $$N_{\rm HI,max} \simeq 7\times 10^{24}\left(\frac{M_F}{50}\right)\left[\frac{Q_{\rm EUV}/M_*}{10^{48}\text{ s}^{-1}M_\odot^{-1}}\right]\text{ cm}^{-2}$$
    and compares with polar $N_{\rm HI}\sim 10^{26\text{–}27}\text{ cm}^{-2}$ without solving $2p\to 2s$ destruction or cavity geometry.
  - `arXiv:2606.02711` (Nebrin et al. 2026, June 2026, *Lydion*; Sec. IV.2, VI): first 2D M1+FP Lyα RHD; reports $M_{\rm F,radial}\sim 35\text{–}60$ for an isolated Pop III star at $n_{\rm H}=10^6\text{ cm}^{-3}$ with no accretion disk, no jet, and no compact trapped H II region (0 hits for `accretion disk/disc`).
- **Abstract-only references (not used for internal equations):** `arXiv:2303.12500v2` (Klessen & Glover 2023, ARAA), `arXiv:2510.25950` (1D shell SFE), `arXiv:2604.10119` (*Anaxagoras*), `arXiv:2605.13982v2` (COLT cluster post-processing).

This work directly bridges `2409.19288v2` (microphysics & 1D fits), `2604.00197v3` (dense trapped disk columns), `2602.02953v1` (unbound protostellar jets), and `2606.02711` (Lyα RHD) in a dense Pop III disk + bipolar cavity.

---

## 2. Physical Model and Numerical Methods

### 2.1 Atomic Rates (`atomic_rates.hpp`)
All constants and rates match the LaTeX `<annotation>` equations extracted directly from `arXiv:2409.19288v2`:
- Line-center cross section $\sigma_0(T)=5.88\times 10^{-13}(T/100\text{ K})^{-1/2}\text{ cm}^2$, damping $a_v(T)=4.7\times 10^{-3}(T/100\text{ K})^{-1/2}$, recoil $\bar{x}(T)=2.54\times 10^{-3}(T/100\text{ K})^{-1/2}$.
- Normalized Voigt profile $\phi(x)=H(a_v,x)/\sqrt{\pi}$ via Humlicek (1982) W4 with asymptotic wing splicing for $|x|>15$. Cross section $\alpha(x) = n_{\rm HI}\sigma_0 H(a_v,x) = \alpha_{\rm eff}\phi(x)$ with $\alpha_{\rm eff}=\sqrt{\pi}\,n_{\rm HI}\sigma_0$.
- Destruction probability per scattering `nebrin_pd` (Eqs. 99–110): H⁺ (Eq. 104), $e^-$ (Eq. 105), He I (Eq. 106, $n_{\rm HeI}/n_{\rm H}=0.082$), H₂ (Eq. 107), ab initio H I $2p\leftrightarrow 2s$ (Eq. 108), radiative $2p_{3/2}\to 2s_{1/2}$ / $2s_{1/2}\to 2p_{1/2}$ + CMB ($z=20$), and H₂ B–X line overlap (Eq. 110).
- Pop III $Q_{\rm LyC}(M_*)$ interpolated in log–log from Nebrin+2025 Table 1 (Klessen & Glover 2023, spanning $9\text{–}120\,M_\odot$): $4.80\times 10^{48}$ ($20\,M_\odot$), $2.44\times 10^{49}$ ($40$), $5.22\times 10^{49}$ ($60$), $9.35\times 10^{49}$ ($85$), $1.56\times 10^{50}$ ($120$), and **extrapolated** beyond Table 1 at $200\,M_\odot$ ($Q_{\rm LyC}/M_*=1.35\times 10^{48}\to 2.70\times 10^{50}\text{ s}^{-1}$; $300\,M_\odot\to 1.4\times 10^{48}\text{ s}^{-1}M_\odot^{-1}$ in `atomic_rates.hpp`), with $L_{{\rm Ly}\alpha}=(2/3)E_{{\rm Ly}\alpha}Q_{\rm LyC}$.

| Regime | $n_{\rm H}$ [cm⁻³] | $T$ [K] | $f_{\rm H_2}$ | $x_e$ | $p_{d,\rm HI}$ | $p_{d,\rm H_2}$ | $p_{d,\rm tot}$ | Ratio to $A_{2\gamma}/3A_{{\rm Ly}\alpha}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Lydion` diffuse H II env. | $10^6$ | $10^4$ | 0 | $10^{-4}$ | $3.126\times 10^{-11}$ | 0 | $3.126\times 10^{-11}$ | 0.007 |
| Pop III cavity wall (cold) | $10^{12}$ | $300$ | $10^{-5}$ | $10^{-6}$ | $4.354\times 10^{-9}$ | $3.09\times 10^{-27}$ | $4.354\times 10^{-9}$ | 1.00 |
| Pop III cavity wall (fiducial) | $10^{12}$ | $10^3$ | $10^{-5}$ | $10^{-6}$ | $4.365\times 10^{-9}$ | $2.21\times 10^{-13}$ | $4.365\times 10^{-9}$ | 1.00 |
| Pop III wall (H₂-rich, 10³ K) | $10^{12}$ | $10^3$ | $10^{-2}$ | $10^{-6}$ | $4.364\times 10^{-9}$ | $2.23\times 10^{-10}$ | $4.587\times 10^{-9}$ | 1.05 |
| Pop III wall ($n=10^{11}$, 10³ K) | $10^{11}$ | $10^3$ | $10^{-5}$ | $10^{-6}$ | $4.282\times 10^{-9}$ | $2.21\times 10^{-13}$ | $4.282\times 10^{-9}$ | 0.98 |
| Warm H₂ wall ($n=10^{11}$, 2000 K) | $10^{11}$ | $2000$ | $10^{-3}$ | $10^{-6}$ | $4.309\times 10^{-9}$ | $1.900\times 10^{-8}$ | $2.330\times 10^{-8}$ | **5.33** |

*(Exact two-photon ceiling $A_{2\gamma}/(3A_{{\rm Ly}\alpha})=4.3738\times 10^{-9}$ with $A_{2\gamma}=8.2206\text{ s}^{-1}$, $A_{{\rm Ly}\alpha}=6.265\times 10^8\text{ s}^{-1}$.)*

### 2.2 Solvers
- **`fp2d_solver.cpp`:** Steady-state 2D axisymmetric $(r,\theta,x)$ Fokker–Planck resonant Lyα solver on a log-radial grid $r\in[0.2, 2000]\text{ au}$ (trapped ionized source $r<r_{\rm src}=0.8\text{ au}$), uniform $\theta\in[0,\pi/2]$ (bipolar symmetry), and hybrid linear–log frequency grid $x$, using Chang–Cooper frequency discretization (`bernoulli`), flux-limited spatial diffusion smoothed by `std::hypot(R_tot, opt.xi_thin)`, velocity divergence $\nabla\cdot\mathbf{v}$ ($2v_{\rm out}/r$ in cavity; $-1.5\epsilon_{\rm ff}v_{\rm ff}/r$ outside), and left-preconditioned restarted GMRES(60) with 4 red–black line-in-$x$ Gauss–Seidel sweeps. Note: $N_{\rm HI,pole}$ reported in all results is the **actual** integrated neutral column from $r_{\rm src}$ to $r_{\rm out}$, equal to $0.5227\times N_{p,\rm target}$ across `grid1` (default `n_mid_1au=1e12`, `H/R=0.15` flared, `f_H2_disk=1e-3`, `f_H2_pole=1e-5`, `T_disk=T_pole=1000 K`, $\rho_{\rm cell}=1.33\,m_{\rm H}n_{\rm H}$).
- **`mcrt2d.cpp`:** 2D axisymmetric Monte Carlo Lyα transfer with exact cone/sphere ray-tracing, cavity-wall bounces, Keplerian rotation $v_\phi(r,\theta)$, radial outflow $v_{\rm out}$, dynamic core-skipping $x_c$ (Zheng & Miralda-Escudé 2002, clamped $u_0\ge 0$), `voigt_H` cross section, and path-length momentum estimator (verified against collision estimator to 0.3–1.5%).
- **`rhd2d.cpp`:** 2D axisymmetric spherical-polar finite-volume Euler solver (PLM minmod + HLLE, exact geometric pressure source, conserved $\rho r\sin\theta v_\phi$, primordial mean molecular weight $\mu(x)=1.227/(1+0.923\,x)$ giving $\mu_i=0.638066$ for H II + He I, $r_{\rm in}=2.0\text{ au}$, $r_{\rm out}=500\text{ au}$, $48\times 20$ baseline, $M_*=60\,M_\odot$ fixed over $0.25\text{ kyr}$, velocity cap $v_{\max}=1.5\times 10^8\text{ cm s}^{-1}=1500\text{ km s}^{-1}$). **Two-phase isothermal EOS:** line 552 enforces $P = P_{\rm eq}(x) = (\rho/\mu(x)m_H)k_B T_{\rm eq}(x)$ at every step ($T_{\rm neut}=10^3\text{ K}$, $T_{\rm HII}=1.5\times 10^4\text{ K}$), instantaneously radiating away 100% of shock and compressional heating from the $400\text{–}1000\text{ km s}^{-1}$ jets. (For primordial bremsstrahlung, $t_{\rm cool}\sim 10^{-5}\text{–}2.5\times 10^{-4}\text{ yr}$ at $n_{\rm H}=10^{11}\text{–}10^{12}\text{ cm}^{-3}$, justifying the isothermal limit in dense cores, but $t_{\rm cool}\sim 1\text{–}25\text{ yr}$ in evacuated $10^6\text{–}10^7\text{ cm}^{-3}$ sheaths, comparable to the jet dynamical time.) Radiation is operator-split per step: (i) exact spherical-shell Case-B EUV ray-tracing ($\Delta\dot{N}_{\rm rec}=\alpha_B(T_{\rm HII})n_{\rm H}^2(r_{i+1}^3-r_i^3)/3$ per sr, $T_{\rm HII}=1.5\times 10^4\text{ K}$, $T_{\rm neut}=10^3\text{ K}$); (ii) Lyα force in three modes — `0` (off), `1` (fixed $M_F=50$), and `2` (local radial Nebrin+2025 Eq. 67–76 fit evaluated at ray-averaged $n_{\rm eff}$, $\tau_j$, `nebrin_pd`, and $R_i/r_{\rm out}$, multiplied by a uniform Stage 2A leakage factor `lya_leak` $\in\{0.5, 1.0\}$, deposited in an exponential shell of column scale $\max(0.05 N_{\rm HI}, 10^{21}\text{ cm}^{-2})$ outside $R_i$); and (iii) optional prescribed bipolar jet at $r=r_{\rm in}$, $\theta<\theta_j=15^\circ$. Note: Stage 2B uses this *local radial Nebrin+2025 fit × uniform leakage factor* rather than dynamically calling `fp2d_solver` each hydro step.

---

## 3. Verification and Benchmarks (`fig1_benchmarks.png`)

![Benchmarks](figs/fig1_benchmarks.png)

- **Uniform sphere $\tau_{\rm cl}$ scaling (`bench_1d.csv`, $T=10^3\text{ K}$, $R_s/R=1/64$, $p_d=0$, no recoil):** FP2D vs Nebrin+2025 Eq. (67) gives $M_F = 21.45/14.98$ ($\tau_{\rm cl}=10^5$, low-$a_v\tau$ core transient), $35.81/32.26$ ($10^6$), $71.51/69.51$ ($10^7$, $+2.9\%$), $151.5/149.8$ ($10^8$, $+1.1\%$), $325.0/322.6$ ($10^9$, $+0.7\%$), $699.1/695.1$ ($10^{10}$, $+0.6\%$), and $3238/3226$ ($10^{12}$, $+0.4\%$).
- **Destruction suppression ($\tau_{\rm cl}=10^{10}$, $T=10^3\text{ K}$):** FP2D vs Eq. (68) gives $669.9/669.2$ ($p_d=10^{-11}$), $506.3/518.7$ ($10^{-10}$), $208.6/214.0$ ($10^{-9}$), $44.86/44.16$ ($10^{-8}$), and $5.45/5.66$ ($10^{-7}$) — within **0.1–3.7%** across four decades in $p_d$.
- **Atomic recoil ($T=100\text{ K}$, $N_x=192$):** FP2D vs Eq. (71) gives $219.6/219.5$ ($10^8$), $455.0/466.8$ ($10^9$), $857.3/903.4$ ($10^{10}$), $1367.6/1252.4$ ($10^{11}$), and $1975.6/1330.8$ ($10^{12}$); matches within 5% up to $10^{10}$ and diverges above $10^{11}$ where Nebrin's asymptotic recoil fit underpredicts our numerical wing shift.
- **Extended source radius ($R_s/R\in[0.0156, 0.95]$, $\tau_{\rm cl}=10^{10}$, $N_r=128$):** $691.1/695.1$ ($-0.58\%$), $540.4/539.9$ ($+0.10\%$), $396.1/398.9$ ($-0.70\%$), $304.4/306.8$ ($-0.78\%$), $194.6/193.3$ ($+0.67\%$), and $142.6/145.5$ ($-2.00\%$).
- **Lydion-like uniform-sphere check ($n_{\rm H}=10^6\text{ cm}^{-3}$, $T=10^3\text{ K}$, $f_{\rm H_2}=x_e=10^{-4}$, recoil+$p_d$):** FP2D vs Nebrin fit gives $465.3/458.1$ ($R=0.5\text{ pc}$, $f_{\rm esc}=0.109$), $602.9/612.9$ ($0.1\text{ pc}$), $569.0/578.9$ ($0.03\text{ pc}$), and $783.8/801.2$ ($n_{\rm H}=10^5$, $0.5\text{ pc}$). *(Static neutral $10^3\text{ K}$ spheres exceed *Lydion*'s expanding H II cloud $M_{\rm F,radial}\sim 35\text{–}60$ as expected.)*
- **FP2D vs brute-force MCRT ($x_c=0$) emergent spectra ($\tau_0=10^4$, $T=10^3\text{ K}$):** `slab4`: rms $|x|=3.859$ vs $3.965$ ($-2.69\%$); `s4` sphere: $3.482$ vs $3.567$ ($-2.38\%$). **Diffusion-limit caveat on $M_F$:** at this low $a_v\tau_0=14.9\ll 10^3$, FP2D underpredicts $M_F$ relative to brute-force MCRT ($x_c=0$): `slab4` gives $M_F=9.265$ (FP) vs $25.59$ (`bench_1d.csv`; post-`z=0`-fix rerun $22.09\pm 1.49$, verifier rerun $23.97\pm 2.07$, **2.4–2.8×** higher), and `sphere` $\tau_0=10^4$ gives $16.33$ (FP) vs $46.81\pm 1.63$ ($x_c=0$, **2.9×**) and $10.21\pm 0.29$ ($x_c=2.0$, **4.6×** below $x_c=0$) because the diffusion approximation misses Doppler-core trapping; agreement is restored in the wing-diffusion regime $\tau_{\rm cl}\ge 10^6\text{–}10^7$ (above).
- **Spitzer (1978) D-type H II expansion ($Q=10^{49}\text{ s}^{-1}$, $n_0=10^4\text{ cm}^{-3}$, $T_{\rm HII}=1.5\times 10^4\text{ K}$, $\mu_i=0.638066$, $c_i=13.926\text{ km s}^{-1}$, $R_{S,0}=0.16092\text{ pc}$):** At $t=50\text{ kyr}$, $R_I$ converges monotonically toward analytic $0.55552\text{ pc}$: $0.50718$ ($N_r=40$, $-8.68\%$, $\max|\text{err}|=12.85\%$), $0.53039$ ($N_r=80$, $-4.51\%$, $\max=9.98\%$), and $0.54504\text{ pc}$ ($N_r=160$, $-1.89\%$, $\max=7.90\%$).

---

## 4. Stage 2A Results — 2D Resonant Lyα Breakout Boundary, Leakage, and Kinematics

### 4.1 Critical Polar Column Boundary (`fig2_breakout_map.png`)

![2D Breakout Map](figs/fig2_breakout_map.png)

All **60/60** runs in `grid1_Mstar_NHI.csv` converged (`|f_sum - 1| <= 0.012`, `res <= 1e-8` except `M*=85, Np_t=1e26`, re-solved to `f_sum=1.00030, res=9.50e-11, Edd_out=0.01780`). Log–log interpolation of actual $N_{\rm HI,pole}$ yields:

| $M_*$ [$M_\odot$] | $Q_{\rm LyC}$ [s⁻¹] | $N_{\rm HI,pole}^{\rm crit}$ ($\mathrm{Edd}_{\rm out}=1$) [cm⁻²] | $E_{50\,\rm au}=1$ [cm⁻²] | Chen+2026 ($M_F=50$) [cm⁻²] | Ratio (Chen26 / $\mathrm{Edd}_{\rm out}$) | Matched $M_F=50$ ($\mu=1.33, f_\alpha=\frac{2}{3}$) | Ratio (matched) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | $4.80\times 10^{48}$ | $1.691\times 10^{23}$ | $1.398\times 10^{23}$ | $1.680\times 10^{24}$ | **9.9×** | $1.175\times 10^{24}$ | **6.9×** |
| 40 | $2.44\times 10^{49}$ | $3.638\times 10^{23}$ | $2.647\times 10^{23}$ | $4.270\times 10^{24}$ | **11.7×** | $2.986\times 10^{24}$ | **8.2×** |
| 60 | $5.22\times 10^{49}$ | $4.097\times 10^{23}$ | $3.392\times 10^{23}$ | $6.090\times 10^{24}$ | **14.9×** | $4.258\times 10^{24}$ | **10.4×** |
| 85 | $9.35\times 10^{49}$ | $4.744\times 10^{23}$ | $4.011\times 10^{23}$ | $7.700\times 10^{24}$ | **16.2×** | $5.384\times 10^{24}$ | **11.3×** |
| 120 | $1.56\times 10^{50}$ | $5.362\times 10^{23}$ | $4.509\times 10^{23}$ | $9.100\times 10^{24}$ | **17.0×** | $6.363\times 10^{24}$ | **11.9×** |
| 200* | $2.70\times 10^{50}$ | $5.514\times 10^{23}$ | $4.631\times 10^{23}$ | $9.450\times 10^{24}$ | **17.1×** | $6.607\times 10^{24}$ | **12.0×** |

*(\*$200\,M_\odot$ extrapolates $Q_{\rm LyC}/M_*$ slightly beyond Nebrin+2025 Table 1's $120\,M_\odot$ maximum of $1.3\times 10^{48}$ to $1.35\times 10^{48}\text{ s}^{-1}M_\odot^{-1}$.)*

Note that `Edd_wall` (immediately outside $\theta_c$) stays super-Eddington ($108\text{–}410$ at $M_*=60$) and inner bubble pressure `P_src` scales as $\sim r_{\rm src}^{-2}$ ($144260, 46809, 9776$ at $r_{\rm src}=0.4, 0.8, 1.6\text{ au}$ for $N_{p,\rm t}=10^{24}$), while **outer polar breakout** ($\mathrm{Edd}_{\rm out}$, $E_{50}$) is controlled by $N_{\rm HI,pole}$: shifting $r_{\rm src}=0.4\to 0.8\to 1.6\text{ au}$ changes actual $N_{\rm HI,pole}=6.78\to 5.23\to 3.53\times 10^{23}\text{ cm}^{-2}$ and $\mathrm{Edd}_{\rm out}=0.500\to 0.693\to 1.209$ (scaling almost purely as $N_{\rm HI,pole}^{-1.3}$).

### 4.2 Microphysics Ablation, Cavity Leakage, and 2D MCRT Kinematics (`fig3_ablation_kinematics.png`)

![Ablation, Leakage, and MCRT](figs/fig3_ablation_kinematics.png)

- **Ablation (`grid3_ablation.csv`, 70/71 converged; $M_*=60\,M_\odot$, $\theta_c=20^\circ$):**
  - At $N_{\rm HI,pole}=5.23\times 10^{21}\text{ cm}^{-2}$ (cleared cavity): `full` $\mathrm{Edd}_{\rm out}=2768$ ($f_{\rm dest}=0.9039$); `no_HI_coll` $5308$ ($1.92\times$); `no_2p2s_no_H2` $14569$ ($5.26\times$); `recoil_off` $2758$ ($-0.4\%$).
  - At $N_{\rm HI,pole}=5.23\times 10^{22}\text{ cm}^{-2}$: `full` $25.52$ ($f_{\rm dest}=0.9931$); `no_HI_coll` $68.86$ ($2.70\times$); `no_2p2s_no_H2` $2669$ (**105×**).
  - At $N_{\rm HI,pole}=5.23\times 10^{23}\text{ cm}^{-2}$ (near boundary): `full` $\mathrm{Edd}_{\rm out}=0.6928, E_{50}=0.5490$ ($f_{\rm dest}=0.9979$); `no_HI_coll` $0.8159$ ($+17.8\%$); `no_2p2s_no_H2` $339.6, 319.1$ (**490×** / **581×**); `vout_50` $0.9905$; `vout_100` $1.255$; `vinfall_0.5` $2.303$; `recoil_off` $0.5485$; `xi_thin=1.0` $0.7077$ ($+2.2\%$); `xi_thin=2.0` $0.6811$ ($-1.7\%$); `smooth_wall` $0.7753$ ($+11.9\%$, $E_{50}=0.5243$).
  - At $N_{\rm HI,pole}=5.23\times 10^{25}\text{ cm}^{-2}$ (deeply trapped): `full` $0.01457$ ($E_{50}=0.01346, f_{\rm dest}=0.9949$); `no_2p2s_no_H2` $3.273$ (**225×**, false breakout!); `vinfall_0.5` $0.00383$ (converged after retry, `f_sum=1.0011, res=9.74e-11`); `recoil_off` $0.002793$ ($f_{\rm dest}=0.9992$, showing atomic recoil enables 5.2× more far-red-wing leakage at extreme depth, still 68× sub-Eddington). **Excluded unconverged cell:** `xi_thin_1.0` at $N_{p,\rm t}=10^{26}$ (`f_sum=1313.7, res=2.615e-4, Edd_out=121.44` in `data/grid3_ablation.csv`, the sole unconverged row out of 164 total Stage 2A solves).
- **Anisotropic beaming & cavity leakage (`grid2_thetac_leakage.csv`, 25/25 converged):** At $N_{\rm HI,pole}=5.23\times 10^{21}\text{ cm}^{-2}$, polar escape fraction $f_{\rm esc,pole}/f_{\rm esc}=0.571$ ($\theta_c=10^\circ$, beaming $37.6\times$), $0.821$ ($20^\circ$, $13.6\times$), $0.971$ ($30^\circ$, $7.25\times$), $0.996$ ($45^\circ$, $3.40\times$). Widening $\theta_c: 10^\circ\to 45^\circ$ lowers $\mathrm{Edd}_{\rm out}$ by **41.3%** at $5.23\times 10^{23}$ ($0.7856\to 0.4612$) and **46.8%** at $5.23\times 10^{22}$ ($31.05\to 16.53$).
- **2D MCRT velocity gradients (`mcrt_2d_kinematics.csv`, $N_{\rm HI,pole}=10^{17}\text{ cm}^{-2}$, $\theta_c=20^\circ$, fixed core-skipping $x_c=2.0$, $N=10^4$):** Static cavity gives $M_F=10.06\pm 0.32$, $M_{F,\rm pole}=0.536$, $f_{\rm esc,pole}=0.143$, mean wall bounces $1.18$. Keplerian rotation ($v_K(1\text{ au})=50, 120, 230\text{ km s}^{-1}$) cuts $M_F\to 4.23\pm 0.22, 3.43\pm 0.20, 2.70\pm 0.16$ (**3.73×** drop, $M_{F,\rm pole}=0.208$, bounces $0.50$). Polar outflow ($v_{\rm out}=20, 50, 100\text{ km s}^{-1}$) cuts $M_{F,\rm pole}\to 0.400, 0.109, 0.0096$ (**55.9×** drop!). Combined $(v_K=230, v_{\rm out}=50)$ gives $M_F=2.46\pm 0.16$ (**4.09×**), $M_{F,\rm pole}=0.061$ (**8.74×**). **Core-skipping bias caveat:** at this moderate optical depth ($\tau_0=1.86\times 10^4$, $a_v\tau_0=27.7$), $x_c=2.0$ skips most Doppler-core scatterings; independent brute-force ($x_c=0$) verification gives static $M_F=34.15\pm 5.95$, $M_{F,\rm pole}=2.87$, and $2.84$ bounces (**3.4×/5.4×/2.4×** higher), while $f_{\rm esc,pole}=0.141$ vs $0.143$ is invariant. Thus the MCRT $M_F$ amplitudes and reduction factors apply strictly at fixed $x_c=2.0$ (wing-only proxy), not brute-force total $M_F$. *Note sign nuance:* at moderate $\tau$ (`MCRT`, $p_d=0$), $v_{\rm out}$ shifts photons out of resonance and *cuts* $M_{F,\rm pole}$, whereas in extreme $p_d\tau\gg 1$ (`FP2D`, $5.2\times 10^{23}\text{ cm}^{-2}$), velocity gradients reduce $f_{\rm dest}$ ($0.9979\to 0.9876$) and *raise* $\mathrm{Edd}_{\rm out}$ modestly ($0.693\to 1.255$ at $v_{\rm out}=100\text{ km s}^{-1}$).

---

## 5. Stage 2B Results — Coupled 2D Axisymmetric RHD Dynamics (`fig4_rhd2b_synergy.png`)

![Stage 2B RHD2D](figs/fig4_rhd2b_synergy.png)

All runs use $M_*=60\,M_\odot$, $r\in[2,500]\text{ au}$, $t_{\rm end}=0.25\text{ kyr}$, $48\times 20$, $v_{\rm esc}(2\text{ au})=230.6\text{ km s}^{-1}$, gravitational radius $r_g = GM_*/c_i^2 = 274.5\text{ au}$ (breakout diagnostic $f_{\rm brk}$ = fraction of polar angle rays with $R_{\rm ion}\ge 250\text{ au}$), and the **two-phase isothermal EOS** ($P=P_{\rm eq}(x)$ enforced every step, radiating away jet shock heating; valid in dense $10^{11}\text{–}10^{12}\text{ cm}^{-3}$ cores with $t_{\rm cool}\sim 10^{-5}\text{–}2.5\times 10^{-4}\text{ yr}$, approximate in evacuated $10^6\text{–}10^7\text{ cm}^{-3}$ sheaths where $t_{\rm cool}\sim 1\text{–}25\text{ yr}$).

### 5.1 Unified Envelope × Feedback × Jet Phase Table (`data/rhd_nenv_scan.csv` + `rhd_2b_summary.csv`)

| $n_{\rm env,1\,au}$ [cm⁻³] | Case | Lyα mode | $\dot{M}_j$ [$M_\odot$/yr], $v_j$ [km/s] | $R_{\rm ion,pole}$ [au] | $R_{\rm eq}$ [au] | $f_{\rm brk}$ | $t_{\rm brk}$ [kyr] | $M_{\rm acc}$ [$M_\odot$] | $\dot{M}_{\rm final}$ [$M_\odot$/yr] | Outcome |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---|
| $10^{12}$ | `euv_only` | off | 0 | 2.07 | 2.00 | 0.00 | — | 0.05783 | $1.95\times 10^{-4}$ | Trapped |
| $10^{12}$ | `lya_cal_l1` | 2A cal (`leak=1.0`) | 0 | 2.06 | 2.00 | 0.00 | — | 0.05063 | $1.40\times 10^{-4}$ | Trapped ($-12.5\%$ $M_{\rm acc}$) |
| $10^{12}$ | `lya_cal_l05` | 2A cal (`leak=0.5`) | 0 | 2.06 | 2.00 | 0.00 | — | 0.05608 | $1.76\times 10^{-4}$ | Trapped ($-3.0\%$) |
| $10^{12}$ | `lya_f50` | fixed $M_F=50$ | 0 | 2.03 | 2.00 | 0.00 | — | 0.02555 | $6.03\times 10^{-5}$ | Trapped ($-55.8\%$) |
| $10^{12}$ | `jet_1e-4_v100_bnd` | off | $10^{-4}$, 100 (bound) | 2.00 | 2.00 | 0.00 | — | 0.05783 | $2.74\times 10^{-4}$ | Bound fallback pile-up |
| $10^{12}$ | `jet_3e-4_v400` | off | $3\times 10^{-4}$, 400 | 2.01 | 2.00 | 0.00 | — | 0.01194 | $1.58\times 10^{-5}$ | Core self-trapped; sheath **106 au** |
| $10^{12}$ | `fastjet` | off | $10^{-5}$, 1000 | 2.00 | 2.00 | 0.00 | — | 0.05783 | $2.00\times 10^{-4}$ | Ram-pressure crushed |
| $10^{12}$ | `fastjet_lya` | 2A cal (`leak=0.5`) | $10^{-5}$, 1000 | 2.00 | 2.00 | 0.00 | — | 0.05609 | $1.82\times 10^{-4}$ | Ram-pressure crushed |
| $3\times 10^{11}$ | `euv_only` | off | 0 | 2.72 | 2.00 | 0.00 | — | 0.01740 | $5.17\times 10^{-5}$ | Trapped |
| $3\times 10^{11}$ | `lya_cal_l1` | 2A cal (`leak=1.0`) | 0 | 5.19 | 2.00 | **0.55** | — | 0.01039 | $1.53\times 10^{-5}$ | Pole-trapped; off-axis brk. |
| $3\times 10^{11}$ | `lya_f50` | fixed $M_F=50$ | 0 | **500.0** | 2.81 | 0.85 | 0.0438 | 0.00114 | $2.03\times 10^{-6}$ | **False polar breakout** |
| $3\times 10^{11}$ | `fastjet` | off | $10^{-5}$, 1000 | 2.24 | 2.00 | 0.00 | — | 0.01934 | $6.51\times 10^{-5}$ | Trapped (shocked pile-up) |
| $3\times 10^{11}$ | `fastjet_lya` | 2A cal (`leak=0.5`) | $10^{-5}$, 1000 | 2.24 | 2.00 | **0.20** | — | 0.01615 | $4.77\times 10^{-5}$ | Off-axis brk. ($-16.5\%$) |
| $10^{11}$ | `euv_only` | off | 0 | 247.4 | 2.01 | 0.55 | — | 0.00252 | $5.14\times 10^{-6}$ | Marginally trapped ($<r_g$) |
| $10^{11}$ | `lya_cal_l1` | 2A cal (`leak=1.0`) | 0 | **500.0** | 4.50 | **0.85** | 0.0375 | 0.00039 | $2.08\times 10^{-6}$ | **True polar breakout** ($6.5\times$ $M_{\rm acc}$ cut) |
| $10^{11}$ | `lya_f50` | fixed $M_F=50$ | 0 | 500.0 | **500.0** | **1.00** | 0.0125 | 0.00030 | $1.31\times 10^{-5}$ | **False eq. blowout** |
| $10^{11}$ | `jet_3e-5_v400` | off | $3\times 10^{-5}$, 400 | 2.76 | 3.99 | **0.65** | — | 0.00109 | $3.07\times 10^{-6}$ | **Core self-trapped; sheath 500 au ($R_{15}=500$)** |
| $10^{11}$ | `fastjet` | off | $10^{-5}$, 1000 | **500.0** | 4.49 | 0.75 | 0.0125 | 0.00107 | $2.70\times 10^{-6}$ | Breakout (tenuous jet) |
| $10^{11}$ | `fastjet_lya` | 2A cal (`leak=0.5`) | $10^{-5}$, 1000 | **500.0** | 3.71 | **0.80** | 0.0125 | **0.00039** | **$5.02\times 10^{-8}$** | **Synergy: $102\times$ $\dot{M}_{\rm final}$ cut** |

*(Saved time series: `data/rhd_ne1e11_jet3e5.csv` backs `jet_3e-5_v400`; `fastjet` runs share identical momentum flux $\dot{M}_j v_j$ to $2.5\times 10^{-5}$ at $400\text{ km s}^{-1}$. Note `lya_cal_l1` at $10^{11}$ exhibits an equatorial rebound in $\dot{M}_{\rm in}$ from $3\times 10^{-8}$ at $0.1\text{–}0.15\text{ kyr}$ back to $2.1\times 10^{-6}$ at $0.25\text{ kyr}$, whereas `fastjet_lya` stays at $5\text{–}7\times 10^{-8}\,M_\odot\text{ yr}^{-1}$ across the final $0.05\text{ kyr}$.)*

### 5.2 Analytic "Jet Self-Trapping" Criterion and Hollow Sheath
For a filled conical jet launched at $r_{\rm in}=2\text{ au}$ with half-opening angle $\theta_j=15^\circ$ ($\Omega_j=2\pi(1-\cos\theta_j)$ per pole), steady mass flux implies $n_{\rm H}(r_{\rm in}) = (\dot{M}_j/2)/(\Omega_j r_{\rm in}^2 v_j m_H/X_H)$, column $N_{\rm HI,jet}=n_{\rm H}(r_{\rm in})r_{\rm in}$, and Case-B recombination rate per sr $\dot{\mathcal{R}}_{\rm jet}=\alpha_B n_{\rm H}^2(r_{\rm in})r_{\rm in}^3$ (for $r^{-2}$ dilution):

- $\dot{M}_j=10^{-3}, v_j=400$: $N_{\rm HI,jet}=5.53\times 10^{25}$ (RHD2D: $5.93\times 10^{25}$), $\dot{\mathcal{R}}_{\rm jet}/(Q_{\rm LyC}/4\pi)=4300\times$ (self-trapped).
- $\dot{M}_j=3\times 10^{-4}, v_j=400$: $1.66\times 10^{25}$ (RHD2D: $1.78\times 10^{25}$), $387\times$ (core self-trapped, **off-axis hollow sheath $R_{\rm ion}(20.2^\circ)=105.8\text{ au}$**, `fig4c`).
- $\dot{M}_j=10^{-4}, v_j=400$: $5.53\times 10^{24}$ (RHD2D at $3\times 10^{11}$: $5.80\times 10^{24}$), $43.0\times$ (self-trapped).
- $\dot{M}_j=3\times 10^{-5}, v_j=400$: $1.66\times 10^{24}$ (RHD2D at $10^{11}$: $1.34\times 10^{24}$), $3.87\times$ (chokes pole $247\to 2.76\text{ au}$, while off-axis sheath reaches $R_{15}=500\text{ au}, f_{\rm brk}=0.65$!).
- $\dot{M}_j=10^{-5}, v_j=1000$: **$2.21\times 10^{23}\text{ cm}^{-2}$** ($<N_{\rm HI,pole}^{\rm crit}$!), **$0.069\times$** (transparent! Breaks out at $n_{\rm env}=10^{11}$ in $0.0125\text{ kyr}$).

Thus **a steady filled protostellar jet cannot trigger on-axis H II breakout unless it is fast and tenuous ($\dot{\mathcal{R}}_{\rm jet}<Q_{\rm LyC}/4\pi$)** *or* operates episodically / evacuates an off-axis hollow sheath (`fig4c`, $\theta=20\text{–}30^\circ$, where $n_{\rm H}(2\text{ au})=7\times 10^5\text{–}2\times 10^8\text{ cm}^{-3}$, 3–6 orders of magnitude below ambient).

---

## 6. Convergence, Sensitivity, and Limitations

### 6.1 Stage 2A 2D Resolution (`grid4_convergence_2d.csv`, 8/8 converged)
- $N_{\rm HI,pole}=5.23\times 10^{21}$: $(24,16,48)\to(36,20,64)\to(54,28,80)\to(72,36,96)$ gives $\mathrm{Edd}_{\rm out}=4719\to 2765\to 2616\to 2496$ ($-4.6\%$ last step), $E_{50}=4035\to 2368\to 2143\to 1983$ ($-7.4\%$), $M_{F,\rm tot}=895\to 635\to 533\to 487$.
- $N_{\rm HI,pole}=5.23\times 10^{23}$: $\mathrm{Edd}_{\rm out}=1.206\to 0.788\to 0.611\to 0.559$ ($-8.5\%$), $E_{50}=0.786\to 0.568\to 0.460\to 0.413$ ($-10.2\%$), $M_{F,\rm tot}=6906\to 4738\to 3305\to 2623$.
- **Unresolved skin depth:** The absorption skin depth $1/(\alpha_0\sqrt{p_d})\sim 1\text{ km}$ at $n_{\rm H}=10^{12}\text{ cm}^{-3}$ cannot be resolved spatially, explaining the drift in integrated $M_{F,\rm tot}$ while outer polar breakout diagnostics ($\mathrm{Edd}_{\rm out}$, $E_{50}$) converge within $\sim 5\text{–}10\%$.
- **MCRT checks:** Photon count $N=2000\to 10000\to 40000$ ($v_K=230, x_c=2.0$): $M_F=3.20\pm 0.36\to 2.70\pm 0.16\to 2.72\pm 0.08$. Core-skipping $x_c=1.5\to 2.0\to 2.5$ changes $M_F$ ($17.69\to 10.09\to 6.65$; brute-force $x_c=0$: $34.15\pm 5.95$, $M_{F,\rm pole}=2.87$, bounces $2.84$) because of the moderate optical depth ($\tau_0=1.86\times 10^4$), while $f_{\rm esc,pole}$ stays invariant ($0.141, 0.143, 0.139$; $0.141$ at $x_c=0$).
- **`fp2d_solver` stopping-tolerance note:** Use `--tol 1e-9` (or tighter, verifying `|f_sum-1|<=1e-3`). On 2 threads at `M*=60, Np_t=1e24 (36×20×64)`, `--tol 1e-8` stopped early at `f_sum=1.0082, Edd_out=0.840`, whereas `tol=1e-9` and `1e-10` yielded `f_sum=1.0005/1.0000` and `Edd_out=0.69525/0.69032` (matching `grid1/2/3` to `<0.6%`).

### 6.2 Stage 2B Resolution and Inner Boundary (`rhd_2b_summary.csv`, $n_{\rm env}=10^{12}$)
All 10 convergence runs (`36x16`, `48x20`, `72x28` at $r_{\rm in}=2\text{ au}$, plus $r_{\rm in}=1, 4\text{ au}$ at $48\times 20$, for both `euv_only` and `jet_3e-5_v400_lya`) remain strictly trapped ($R_{\rm ion,pole}=1.00\text{–}4.06\text{ au}$ vs $r_g=274.5\text{ au}$):
- `euv_only`: $M_{\rm acc}=0.0542\,(36\times 16), 0.0578\,(48\times 20), 0.0623\,(72\times 28), 0.0446\,(r_{\rm in}=1), 0.0764\,(r_{\rm in}=4\text{ au})$; $N_{\rm HI,pole}=8.77\times 10^{24}\,(36\times 16)\to 1.32\times 10^{25}\,(48\times 20)\to 1.78\times 10^{25}\,(72\times 28)$ (`+34%` last step) and $1.56\times 10^{25}\,(r_{\rm in}=1)\to 9.91\times 10^{24}\,(r_{\rm in}=4\text{ au})$.
- `jet_3e-5_v400_lya`: $M_{\rm acc}=0.0543, 0.0561, 0.0591, 0.0445, 0.0722\,M_\odot$; $N_{\rm HI,pole}=1.63\to 1.67\to 1.93\times 10^{25}$ and $2.12\to 1.29\times 10^{25}\text{ cm}^{-2}$.

### 6.3 Weakest Steps and Explicit Scope Limits
1. **No 3D self-consistent RMHD jet launching or spiral fragmentation:** The jet is a prescribed axisymmetric conical boundary condition at $r_{\rm in}=2\text{ au}$ (no magnetic tower/MRI dynamo, no 3D precession/kink, no binary companions or Rayleigh–Taylor leaks).
2. **Two-phase isothermal EOS (`rhd2d.cpp:552`):** Enforcing $P=P_{\rm eq}(x)$ every step instantaneously radiates away jet shock/compressional heating. While realistic for dense $n_{\rm H}=10^{11}\text{–}10^{12}\text{ cm}^{-3}$ cores ($t_{\rm cool}\sim 10^{-5}\text{–}2.5\times 10^{-4}\text{ yr}$), it omits hot shocked-jet cocoons inside evacuated $10^6\text{–}10^7\text{ cm}^{-3}$ sheaths where primordial bremsstrahlung $t_{\rm cool}\sim 1\text{–}25\text{ yr}$.
3. **Short dynamical integration ($0.25\text{ kyr}$):** Captures breakout onset, self-trapping, and inner-disk accretion response at fixed $M_*=60\,M_\odot$, but cannot track the full $10\text{–}100\text{ kyr}$ mass-accretion lifetime requested by the full statement.
4. **Approximate 2A→2B coupling:** `rhd2d.cpp` (`lya_mode=2`) applies the radial Nebrin+2025 fit times a constant leakage factor (`0.5` or `1.0`) rather than re-solving 2D FP transfer dynamically each step; 2D cavity-wall bounce amplification and non-radial flux are therefore parameterized rather than evolved.
5. **Core-skipping bias in `MCRT2D` and low-$\tau$ diffusion limit:** At $N_{\rm HI,pole}=10^{17}\text{ cm}^{-2}$ (`mcrt_2d_kinematics.csv`), $x_c=2.0$ underestimates brute-force static $M_F$ by $3.4\times$ ($M_{F,\rm pole}$ by $5.4\times$, bounces by $2.4\times$); similarly, at $\tau_0=10^4$ (`slab4`/`sphere`), FP2D underestimates brute-force $M_F$ by $2.6\text{–}2.9\times$ even though emergent spectra match within $<2.7\%$.
6. **Omitted microphysics & extrapolation:** Non-LTE H₂ chemistry/photodissociation, $2p\to 2s$ two-photon/collisional heating feedback, dust-free He II/X-ray ionization, frequency-shift coupling between EUV fronts and Lyα shells, and slight `Q_LyC/M*` extrapolation at $200/300\,M_\odot$ past Nebrin+2025 Table 1 ($120\,M_\odot$).
7. **Single unconverged extreme-ablation cell:** `grid3_ablation.csv` `xi_thin_1.0` at $N_{p,\rm t}=10^{26}$ (`f_sum=1313.7, res=2.615e-4, Edd_out=121.44`) is excluded from all plots and conclusions.

---

## 7. Reproduction

All source code, binaries, compact CSVs, and figures reside in `work/PC-003806/` (2.1 MB). Full end-to-end reproduction on ≤3 CPU cores (~50 min wall time):

```bash
OMP_NUM_THREADS=3 bash work/PC-003806/reproduce.sh
```

Individual solvers:
- `atomic_rates.hpp`, `fp2d_solver.cpp` (+ `fp2d_solver`), `mcrt2d.cpp` (+ `mcrt2d`), `rhd2d.cpp` (+ `rhd2d`)
- Drivers: `run_2a_grid.py`, `fix_2a_warns.py`, `run_2b_rhd.py`, `make_figures.py`
- Key CSVs: `data/bench_1d.csv`, `data/mcrt_2d_kinematics.csv`, `data/grid1_Mstar_NHI.csv`, `data/grid2_thetac_leakage.csv`, `data/grid3_ablation.csv`, `data/grid4_convergence_2d.csv`, `data/rhd_2b_summary.csv`, `data/rhd_nenv_scan.csv`, `data/snap_jet3e4.csv`
- Figures: `figs/fig1_benchmarks.png`, `figs/fig2_breakout_map.png`, `figs/fig3_ablation_kinematics.png`, `figs/fig4_rhd2b_synergy.png`
