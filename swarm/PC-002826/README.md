# PC-002826: Photon couplings of $n \neq 1$ chameleons and $\mathbb{Z}_2$ symmetrons

**Partial result.** This folder contains the full calculation, verification suite, datasets, figures, and write-up (`solution.md`) for conditional astrophysical photon-coupling bounds and helioscope comparisons on specified $n \neq 1$ chameleon and $\mathbb{Z}_2$-symmetric symmetron models.

All reported photon scales $M_\gamma$ use the canonical $1/4$ convention $\mathcal{L}_{\rm int} \supset -\phi F_{\mu\nu}F^{\mu\nu}/(4M_\gamma)$ (chameleon) and $-\phi^2 F_{\mu\nu}F^{\mu\nu}/(4M_\gamma^2)$ (symmetron). Multiply reported $M_\gamma$ values by **4** (chameleon) or **2** (symmetron) to convert to the literal operator coefficients without $1/4$.

## Summary of results and scope

* **Chameleons ($\Lambda = 2.4\text{ meV}$, $\beta_m = 100$, $n = 1/2, 2/3, 2, 3, 4, 6, 10, 50, 200$ and quartic $n = -4$ with $\lambda_c = 4$):** In the transparent fixed-background approximation with static AGSS09 and transverse photons, the solar ($3\%\,L_\odot$) and calibrated horizontal-branch (HB) weak-coupling edges of the excluded $M_\gamma$ regions are $2.425 \times 10^9\text{ GeV}$ and $1.515 \times 10^{10}\text{ GeV}$, respectively. Published CAST Table 3 limits ([arXiv:1808.00066](https://arxiv.org/pdf/1808.00066#page=17)) give $M_\gamma > 4.28\text{–}4.30 \times 10^7\text{ GeV}$ for $n = 2, 4, 6$ in CAST's own nonresonant tachocline model. The original recast CAST exclusion is withdrawn; the luminosity-matched full-Sun CAST estimate ($1.531 \times 10^8\text{ GeV}$ at $n=2$) is reported as a sensitivity proxy only. At $\Lambda = 1\,\mu\mathrm{eV}$, small powers fail the core mass cut and $n=3$ hits a field-sensitive magnetic resonance (quoted as Primakoff-only baseline).
* **No XENONnT exclusion or $M_e$ lower bound:** The original full-deposition XENONnT fit and all inferred lower bounds on the disformal electron scale $M_e$ are withdrawn for both models. Under free-electron disformal kinematics ([Vagnozzi et al., Appendix C](https://arxiv.org/pdf/2103.15834#page=18)), a $3\text{ keV}$ scalar transfers at most $0.03482\text{ keV}$ (reaching the first $1.5\text{ keV}$ bin center requires $\omega \ge 20.34\text{ keV}$). Moreover, a photon-only bound combined with a product bound cannot yield a marginal lower bound on $M_e$. The photon–electron degeneracy is illustrated by relative rate scalings only.
* **Symmetron linear production ($V = -\frac{1}{2}\mu^2\phi^2 + \frac{1}{4}\lambda\phi^4$):** At $\mu = 1\text{ meV}$ and $\beta_m = 10^{15}$, adding full-Sun Primakoff and magnetic production lowers the fixed-background $0.03\,L_\odot$ level in $\log_{10}[2M_{\rm Pl}^2/(M_\gamma^2\sqrt{\lambda})]$ by $3.704\text{ dex}$ (from $43.092$ for a $30\text{ T}$ tachocline shell to $39.388$), subject to transparency and background stability.
* **Symmetron quadratic pair production ($\gamma\gamma \to \phi\phi$):** Open cooling windows are reported **only** where scalars are light and dilute ($\max(m_{\rm core}, \sqrt{2}\mu) \le 0.01\,T_{\rm core}$), additional opacities are negligible, and the two-channel escape condition $\tau_N(\beta_m) + \tau_\gamma(M_\gamma) < 1$ holds. Incoherent nucleon scattering sets $\tau_N = 1$ at $\beta_N = 1.20 \times 10^{33}$ (Sun), $2.68 \times 10^{32}$ (HB), and $8.48 \times 10^{28}$ (SN1987A); no cooling exclusion is assigned above these $\beta_m$ values or below the photon-plus-nucleon escape edge $G(1-\tau_N)^{-1/4}$. At $\mu = 1\text{ meV}$, $\beta_m = 9.143 \times 10^{23}$, the open windows are $(0.0143, 30.92)\text{ GeV}$ (Sun), $(0.114, 364.69)\text{ GeV}$ (HB), and $(413, 2586)\text{ GeV}$ (single-zone SN1987A). In the worked fixed-$\lambda$ slice ($\mu = 1\text{ meV}$, $\beta_m = 9.143 \times 10^{23}$, $\lambda = 10^{-16}$, tested for $M_\gamma \ge 100\text{ GeV}$), the separate linear Sun ($696\text{ GeV}$) and HB ($1738\text{ GeV}$) tests operate across the SN pair trapping edge at $413\text{ GeV}$.
* **Credit to prior $\gamma\gamma \to \phi\phi$ bounds and what this calculation adds:** Earlier one-sided cooling bounds on the same two-photon operator were derived by [Olive and Pospelov (arXiv:0709.3825, Eqs. 3.9–3.12)](https://arxiv.org/pdf/0709.3825) (SN1987A, $M_\gamma \gtrsim 4.24\text{ TeV}$ from their rounded $3\text{ TeV}$), [Cox, Dolan and Hiskens (arXiv:2412.17308, §IV.B)](https://arxiv.org/pdf/2412.17308) (HB $355\text{ GeV}$, SN1987A $2.53\text{ TeV}$, and photon-only PNS trapping), and [Gan et al. (arXiv:2504.11522, Appendix F, Eq. F4 / HTML Eq. 197)](https://arxiv.org/pdf/2504.11522), whose massless Maxwell–Boltzmann bounds convert to $M_\gamma \gtrsim 2.55\text{ TeV}$ (SN1987A), $354\text{ GeV}$ (HB), and $113\text{ GeV}$ (red giants, RG — stronger than our solar upper edge of $30.92\text{ GeV}$). Our calculation adds: (i) Bose–Einstein statistics ($+2.93\%$ in $M_\gamma$) and finite photon plasma mass $\omega_p$ (with CM vs. fluid-frame transverse checks); (ii) the symmetron's density-dependent mass $m_s(\rho)$ and light-scalar reporting cut; (iii) full AGSS09 radial solar integration; (iv) explicit two-channel photon-plus-nucleon escape boundaries $\tau_N + \tau_\gamma < 1$ showing where nucleon opacity closes SN1987A, HB, and the Sun (so the solar window extends below HB's $0.114\text{ GeV}$—and a $0.45\,M_\odot$ RG core's $\sim 0.08\text{–}0.09\text{ GeV}$—photon-trapping scales and remains transparent across $2.68 \times 10^{32} \le \beta_m < 1.20 \times 10^{33}$ for light scalars where SN1987A, HB, and denser RG cores are nucleon-opaque); and (v) joint comparison with broken-phase linear symmetron channels at fixed $\lambda$ (§6.4).

## Reproduction

Requires Python 3.10+ and the packages listed in `requirements.txt` (`numpy`, `scipy`, `matplotlib`). All input datasets are bundled in `data/` (verified by `data/SHA256SUMS`; provenance in `data/SOURCES.md`).

```sh
sh reproduce.sh
```

To verify all saved JSON results, independent quadratures, massive-scalar $K_2$ Bessel and closed-form analytic Primakoff cross-checks, optical-depth cgs conversions, prior-bound comparisons, input checksums, and all 11 marked tables in `solution.md` without rerunning the scans:

```sh
python3 verify.py
```

## Contents

* `solution.md` — full derivation, tables, comparisons, and scope limitations.
* `result.json` — machine-readable summary of claims, conventions, checks, and open questions.
* `report.md` — concise summary of the revision, reproduction environment, and sources.
* `chameleon_bounds.py`, `pair_production.py`, `symmetron_bounds.py`, `benchmark_checks.py` — numerical calculations.
* `tables.py`, `verify.py`, `make_plots.py`, `reproduce.sh` — table verification, independent checks, and figure generation.
* `data/` — AGSS09 solar profile, XENONnT bin centers/archival tables, fifth-force reference curves, `SHA256SUMS`, and `SOURCES.md`.
* `results/` — generated JSON outputs (`chameleon_results.json`, `symmetron_results.json`, `transparent_benchmarks.json`).
* `figures/` — generated PNG and vector PDF plots.
