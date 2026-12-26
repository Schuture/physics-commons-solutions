# PC-007917 Triage Notes

Date checked: 2026-12-25 (EST)

## Exact Search Queries Made
1. `"oscillatory shear" "viscous" "frictional" "elastic" stress separation dense suspension jamming`
2. `"recoverable" stress "frictional" "viscous" oscillatory shear LAOS suspension jamming 2024 2025 2026`
3. `"parallel superposition" OR "orthogonal superposition" OR "ring-down" OR "strain step" dense suspension oscillatory shear contact stress 2024 2025 2026`
4. `"10.1122/8.0000790" OR "intracycle contact stress" LAOS suspension`
5. `site:arxiv.org "oscillatory shear" "contact stress" "hydrodynamic" "suspension" jamming`
6. `site:arxiv.org "viscous" "frictional" "elastic" "oscillatory shear" suspension 2023 OR 2024 OR 2025 OR 2026` (error: no summary returned)
7. `"Contact stress decomposition in large amplitude oscillatory shear" Wang Yu 2024`
8. `site:repository.cam.ac.uk "d00fed8b-15da-442f-9367-2b3519292b72" OR "hydrodynamic and contact" oscillatory shear suspension`
9. `"Oscillatory rheology of dense, athermal suspensions of nearly hard spheres" arxiv`
10. `"recovery rheology" "recoverable strain" dense suspension "shear thickening" OR jamming 2023 2024 2025 2026`
11. `"sliding" "sticking" OR "rolling" "elastic" stress decomposition "oscillatory shear" suspension arxiv 2024 2025 2026`
12. `"contact stress" "hydrodynamic" "oscillatory" "jamming" site:arxiv.org 2024 OR 2025 OR 2026`
13. `"shear reversal" "elastic" "frictional" "viscous" stress dense suspension github OR zenodo OR arxiv`
14. `"stress decomposition" "dense suspension" "oscillatory shear" "2025" OR "2026"`
15. `"superposition" "oscillatory shear" "dense suspension" "shear jamming" OR "shear thickening" "storage modulus" OR "elastic"`
16. `"LF_DEM" "oscillatory" OR "LAOS" OR "superposition" github OR arxiv`
17. `"strain step" OR "step strain" "dense suspension" "contact" "elastic" "hydrodynamic" "reversal"`
18. `"10.1122/1.5144520" "dense" "suspension" "oscillatory" "2024" OR "2025" OR "2026"`
19. `"Sequence of Physical Processes" OR "SPP" "dense suspension" "shear thickening" OR "jamming" "contact stress" "frictional"`
20. `"dissipated" "stored" "recoverable" "frictional" "viscous" "LAOS" "suspension" OR "granular" 2022 2023 2024 2025 2026`
21. `"oscillatory shear" "sliding" "rolling" "elastic" "force" "suspension" "jamming" "contact"`
22. `"elastic" "frictional" "viscous" "LAOS" "shear thickening" OR "shear jamming" "arXiv"`
23. `"dissipative" "recoverable" "contact stress" "oscillatory shear" "non-Brownian" suspension`
24. `"Dong" "Trulsson" "oscillatory shear" "2011.13215" OR "contact" "viscous" "frictional" "elastic"`
25. `site:arxiv.org/abs/26 "oscillatory shear" suspension OR jamming`
26. `"Yanjie Wang" "Wei Yu" "Journal of Rheology" 2025 OR 2026 suspension OR LAOS`
27. `"elastic" "sliding" "hydrodynamic" "shear stress" "oscillatory" "suspension" "protocol" "superposed" OR "step"` (error: no summary returned)
28. `"Donley" "Rogers" "recoverable" "viscous" "frictional" OR "suspension" "jamming"`
29. `"asymmetric" "modulus" OR "unloading" "sliding contacts" "oscillatory shear" "suspension" OR "granular" "separat" stress` (error: no summary returned)
30. `"Cundall-Strack" "oscillatory shear" "viscous" "sliding" "elastic" stress decomposition "suspension"`

## Sources Opened
- `ropp_2014.pdf` (Brown & Jaeger, *Rep. Prog. Phys.* 77, 046602, 2014): full text downloaded and extracted. Lines 2362-2369 explicitly state separating viscous, friction, and elastic forces in oscillatory shear near frustrated-dilation jamming remains open.
- `mit_1_5144520.pdf` (Ong et al., *J. Rheol.* 64, 343, 2020): full text downloaded and extracted. Uses reversal + cessation at points along LAOS cycle to split $\sigma_T = \sigma_C + \sigma_B + \sigma_H$ in a CST silica/glycerol suspension ($\phi=0.48$, $\gamma_0=5$); does not split $\sigma_C$ into elastic vs sliding, assumes reversal sends $\sigma_C\to 0$, explicitly notes DST/denser samples may require modified protocols.
- `arxiv_1904_02929.pdf` (Pradipto & Hayakawa, 2019): full text downloaded and extracted. Quasi-2D LBM simulations, two-amplitude oscillatory protocol gives linear $(G', G'')$ and contact stresses in SJ/fragile states; no intracycle elastic vs sliding separation.
- `arxiv_2510_21032.pdf` (Orsi et al., 8 Jan 2026): full text downloaded and extracted. Chocolate pastes, LAOS + SPP/FT + Wang et al. contact-stress decomposition ($\eta_H = \min(\partial\sigma/\partial\dot\gamma)$ post-reversal). Sec. 2.7.4 explicitly notes surviving (adhesive) contacts break the post-reversal minimum rule, restricting decomposition to $\gamma_0 = 100\%$.
- `arxiv_2011_13215.html` (Dong & Trulsson, 2020): arXiv abstract opened.
- `arxiv_2306_13416.html` (Pan et al., 2023): arXiv abstract opened.
- `arxiv_2503_12681.html` (Acharya et al., 2025): arXiv abstract opened.

## Sources NOT Directly Opened
- Cambridge bitstream `d00fed8b-15da-442f-9367-2b3519292b72`: returned HTTP 500. Repository metadata search shows Ness, Xing & Eiser, *Soft Matter* 13, 3664 (2017).
- `doi:10.1122/8.0000790` (Wang et al., *J. Rheol.* 68, 623, 2024): paywalled; only search summary + discussion in `arXiv:2510.21032` Sec. 2.7.4 seen.
- Open-source code reference found: `github.com/ryseto/LF_DEM` (Lubrication-Flow DEM, C++/Python).
