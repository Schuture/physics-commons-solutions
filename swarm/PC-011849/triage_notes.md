# PC-011849 Triage Notes (2026-12-25)

## Exact Search Queries Made
1. Web search: `"2506.14548" active model B coarsening`
2. Web search: `"2604.07247" active model B coarsening`
3. Web search: `"active model B" coarsening "1/4" "1/3" "Ostwald" 2025 2026`
4. Web search: `"active model B" "Reports on Progress in Physics" 2025 coarsening`
5. Web search: `"Active phase separation: new phenomenology from non-equilibrium physics" arxiv`
6. Web search: `site:arxiv.org "Active Model B" coarsening 2026`
7. Web search: `"Lifshitz-Slyozov" OR "LSW" "Active Model B" coarsening`
8. Web search: `site:github.com OR site:zenodo.org "Active Model B" coarsening`
9. Web search: `"2506.14548" OR "Yadav" "Mishra" "Puri" "Active Model B+"`
10. Web search: `"2604.07247" OR "Bhowmick" "Mohanty" "Active Model B"`
11. Web search: `"Active Model B" "1/4" coarsening "sharp interface" OR "interfacial current" 2025 2026`
12. Web search: `"Active Model B" "coarsening" "Wittkowski" OR "Tjhung" OR "Nardini" OR "Cates" OR "Puri" OR "Tiribocchi" 2025 2026`
13. Web search: `"Fejős" "Szép" "Yamamoto" "Active Model B" OR "marginal"`
14. Web search: `"Pattanayak" "Mishra" "Puri" "104, 014606" OR "Active Model B" "1/4"`
15. Web search: `"Pattanayak" "Ordering kinetics in the active model B" arxiv`
16. Web search: `"Tjhung" "Nardini" "Cates" "031080" "coarsening" "1/3" OR "Ostwald"`
17. Web search: `"Active Model B" "coarsening" ("1/4" OR "logarithmic") (site:aps.org OR site:iop.org OR site:nature.com OR site:arxiv.org)`
18. Web search: `"Yadav" "Mishra" "Puri" "035412" OR "112, 035412"`
19. Web search: `"Bhowmick" "Mohanty" "024134" OR "114, 024134"`
20. arXiv API: `all:"Active Model B" AND all:coarsening` (sorted by submittedDate desc, max 30)
21. arXiv API: `all:AMB AND all:Ostwald` (sorted by submittedDate desc, max 20)

## Sources Opened Directly
- `arXiv:1801.07687` (Tjhung, Nardini & Cates, PRX 8, 031080, 2018): full LaTeX source and PDF downloaded and inspected; verified Sec. I (p. 4) and Sec. II Eqs. (12)–(13) on Helmholtz decomposition and exclusion of divergence-free rotational currents from $\partial_t\phi$, and Eqs. (20)–(22) giving the $\nu=0$ pseudo-tension $\sigma = \frac{K}{\zeta-2\lambda}[\zeta\mathcal{S}_0 - 2\lambda\mathcal{S}_1]$ and duality $(\phi,\lambda,\zeta)\to -(\phi,\lambda,\zeta)$.
- `arXiv:2412.02854` (Cates & Nardini, RoPP 88, 056601, 2025): full HTML downloaded; read Sec. II.5–II.8 and refs [168], [188], [189].
- `arXiv:2506.14548v2` (Yadav, Mishra & Puri, PRE 112, 035412, 2025): full HTML downloaded and read completely.
- `arXiv:2604.07247v1` (Bhowmick & Mohanty, PRE 114, 024134, 2026): full HTML downloaded and read completely.
- `arXiv:2402.18977v1` (Dikshit, Pattanayak, Mishra & Puri, 2024; HTML dated Aug 24, 2026): downloaded; read abstract, model setup ($\Delta x=1, \Delta t=0.01, L=512, t_{\max}=10^5$), and checked size mentions.
- `arXiv:2508.12065v2` (Fejős, Szép & Yamamoto, PRE 113, 014130, 2026): downloaded; read abstract, conclusions, and searched for coarsening/marginal/logarithm/Ostwald/1/3/1/4.
- `arXiv:2101.10626` (Pattanayak, Mishra & Puri, PRE 104, 014606, 2021): abstract fetched.
- `arXiv:2611.08296v1` (Bhowmick & Mohanty, Nov 2026): abstract fetched (RTP lattice-gas derivation of AMB+).

## Other Recent 2026 Papers Seen in arXiv API (titles only, not opened)
- `2610.30958v1` (Pisegna & Golestanian, Oct 2026): chemical networks active phase separation
- `2607.27305v2` (Blom & Thiele, Jul 2026): chiral AMB
- `2605.15903v1` (Toffenetti et al., May 2026): AMB- from mass-conserving reaction-diffusion

## Open Gaps Identified
1. Direct contradiction: YMP 2025 (`2506.14548`, $\nu=0, N=512, \Delta x=0.5\implies L=256, \Delta t=0.01$, central-diff Euler) claims $t^{1/3}\to t^{1/4}$ for forward-ripening AMB+ ($\lambda=0,\xi=-1,-2,-3$; $\lambda=2,\xi=-2,-3$) blaming circulating interfacial loops; BM 2026 (`2604.07247`, $\nu=0.5, \Delta x=1.0, \Delta t=0.01$, pseudo-spectral Euler, $L=256$ AMB / $L=1024$ AMB+) fits $t^{1/3}(1+c/\ln t)$ with no convergence table, no error bars, and no test of YMP's $\nu=0$ parameters.
2. YMP's circulating-loop mechanism violates Helmholtz decomposition ($\nabla\cdot\mathbf{J}_{\rm sol}=0$ cannot enter $\partial_t\phi=-\nabla\cdot\mathbf{J}$).
3. BM misattributes `2508.12065` (which contains zero occurrences of coarsening, marginal, 1/3, or 1/4, and no $\lambda(\ell)\sim 1/\ln\ell$ coarsening prediction; Ostwald appears only qualitatively in 2 intro sentences citing Tjhung 2018 + 1 reference); critical Gaussian marginality at $r=0$ is distinct from deep-quench $D=0, r=-1$ ripening.
4. Neither paper runs matched off-critical passive Model B at $\phi_A = -\psi_2/(\psi_1-\psi_2)$, nor tests sharp-interface $\dot{R}(R)$ directly, nor performs multi-run scaling collapse (explicitly flagged in RoPP 2025 Sec. II.6).
