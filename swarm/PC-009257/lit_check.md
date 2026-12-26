# PC-009257 Targeted Literature Check (Phase 1b — Priority/Novelty Audit)

Checked on 2026-12-25 (strictly separating full-text opened sources from search-only metadata).

## 1. Full-Text Opened Sources
1. **Ravichandran, Picardo, Ray & Govindarajan (2021)**, *Fluid dynamics in clouds: The sum of its parts*, `arXiv:2102.10401` (`.tmp/triage/2102.10401.txt`).
   - Sec. V.B.1 & Fig. 8 reproduce single-plume entrainment rise-then-shutdown under volumetric heating (citing Narasimha et al. 2011). Conclusion item (a), p. 14 explicitly lists entrainment in merging plumes/cumulus clouds as open. No derivation of `D_Q = 2^{-3/4}`, `Ri_vh/Ri_p = 5/4`, or residence-time feedback.
2. **Bony et al. (2025)**, *Atmos. Chem. Phys.* 25, 17331–17362, `doi:10.5194/acp-25-17331-2025` (`.tmp/triage/acp_25_17331.html.txt`).
   - Airborne observations of sub-cloud thermals and trade cumuli; defines effective attraction factor $\beta$ and merging efficiency $\approx 0.83$. Cites Kaye & Linden (2004), Rooney (2016), Mei & Yuan (2021). Sec. 8.2 explicitly flags entrainment during merging/contact as unquantified.
3. **van Reeuwijk, Salizzoni, Hunt & Craske (2016)**, `arXiv:1603.09078` (`.tmp/pc009257/1603.09078.txt`).
   - Single isolated axisymmetric jet, forced plume, and pure plume DNS (`1280^2 x 1920`). Gives exact flux definitions (Eqs. 1–6), profile coefficients (Table III), Priestley–Ball (Eq. 12), and energy-consistent entrainment decomposition $\alpha = \alpha_{\mathrm{prod}} + \alpha_{\mathrm{Ri}} + \alpha_{\mathrm{shape}}$ (Eq. 22). No volumetric heating, no merging.
4. **Ravichandran & Narasimha (2020)**, `arXiv:2004.09631` (`.tmp/pc009257/2004.09631.txt`).
   - Single transient diabatic plume with Clausius–Clapeyron phase change. Zero hits for `dF/dz`, `merging`, or `coalescing`.
5. **van Reeuwijk, Vassilicos & Craske (2020)**, `arXiv:1910.06698` (pp. 1–2 opened).
   - Unified global/local entrainment velocity definition for isolated steady/unsteady free-shear flows. No merging or volumetric heating.

## 2. Targeted Searches Performed (Dec 2026) — Novelty Check
1. `"Kaye" "Linden" 2004 "coalescing plumes" equation "merger height" OR "entrainment" filetype:pdf OR site:cambridge.org OR site:arxiv.org`
2. `"Bhat" "Narasimha" 1996 "Basu" "Narasimha" 1999 "volumetric heating" OR "off-source heating" plume equation entrainment`
3. `"Rooney" 2015 "merging" "plumes" "771" OR "Rooney" 2016 "796" JFM`
4. `"Kumar" "Chalamalla" "Dewan" 2024 2025 "volumetric heating" plume entrainment "alpha" equation`
5. `"van Reeuwijk" "Craske" 2015 "energy-consistent entrainment" JFM equation alpha_prod alpha_Ri`
6. `site:arxiv.org "van Reeuwijk" "Craske" "entrainment" OR "Bhat" "Narasimha" "plume"`
7. `"Narasimha" "Diwan" "Duvvuri" "Sreenivas" "Bhat" 2011 PNAS "16164" "entrainment" equation "heating"`
8. `"Cenedese" "Linden" 2014 "coalescing" "plumes" JFM "touching" "merged" equation`
9. `"volumetrically heated plume" "z^2" OR "constant velocity" OR "5/4" "Richardson" "Narasimha" OR "Bhat" OR "Hunt" OR "Woods"`
10. `"merging" "plumes" "0.595" OR "2^{-3/4}" OR "2^(-3/4)" OR "residence time" "volumetric" OR "latent heat" OR "diabatic"`
11. `"Bhat" "Narasimha" 1996 "325" "303" "off-source" OR "volumetric" "power law" OR "similarity" OR "plume" "w" "constant"`
12. `"Kumar" "Chalamalla" "Dewan" "2025" "016610" "buoyancy flux" "entrainment" "merging" OR "power law" OR "Richardson"`
13. `"Hunt" "Kaye" 2005 OR "Woods" 2010 "plume" "buoyancy flux" "increases linearly" OR "proportional to" "z^2" OR "constant velocity"`
14. `"self-similar" "plume" "buoyancy flux" "dF/dz" "passive scalar" OR "volumetric heating" "2^(-3/4)" OR "2^{-3/4}" OR "dilution"`
15. `"Cenedese" "Linden" 2014 "coalescing" "volumetric" OR "diabatic" OR "latent heat" OR "cumulus"`
16. `site:arxiv.org "reacting plume" OR "diabatic plume" OR "volumetrically heated plume" OR "merging plumes"`
17. `"Bhat" "Narasimha" 1996 "buoyancy flux" "proportional" "concentration" OR "scalar" "z^2" OR "constant" "J. Fluid Mech."`

## 3. Search-Only Summary (NOT quoted quantitatively; novelty conclusion only)
- **Kaye & Linden (2004)** (*JFM* 502, 41–63), **Cenedese & Linden (2014)** (*JFM* 752, R2), **Rooney (2015, 2016)** (*JFM* 771, R1; 796, 712–731): strictly **dry** (source-heated only, $dF/dz = 0$) merging plumes. (Note: `0.595` appears in a different context as a stagnation-point coordinate in an unrelated offset-plume study, not as $2^{-3/4}$.)
- **Bhat & Narasimha (1996)** (*JFM* 325, 303–330), **Basu & Narasimha (1999)** (*JFM* 385, 199–228), **Narasimha et al. (2011)** (*PNAS* 108, 16164–16169), **Kumar, Chalamalla & Dewan (2025)** (*Phys. Fluids* 37, 016610): strictly **isolated** volumetrically heated jets/plumes (no merging). Note that search summaries mention single-plume regimes with increasing buoyancy flux $F(z)$, constant velocity, and narrower spread in off-source/distributed-buoyancy-source plumes; we do **not** claim the isolated $Q\propto z^2, w_m=\mathrm{const}$ power law is without single-plume precedent.
- **Confirmed novel contributions of our Phase 1 theory:**
  1. Exact **residence-time negative feedback** $dF/dz = G_h \chi(z) C_{f,0} / (\theta_c w_m(z))$ coupled to **merging** plumes, yielding $D_Q = 2^{-3/4} \approx 0.59460$, $F/(2F_{\mathrm{iso}}) = 2^{-1/4} \approx 0.84090$, $w_{\mathrm{pair}}/w_{\mathrm{iso}} = 2^{1/4}$, $c_{\max,\mathrm{pair}}/c_{\max,\mathrm{iso}} = 2^{3/4}$, and the general $q = G_h c^\gamma$ law $D_Q = 2^{-3/(3+\gamma)}$ (critical $\gamma_c = 9/5$).
  2. Exact contrast against fixed-per-plume heating ($D_Q = 2^{-2/3}$ identically).
  3. Exact invariance of both $\mathcal{H} = (r_m/F) dF/dz = \alpha$ and $\mathcal{B}_h = G_h c_m r_m^2 / w_m^3 = G_h \alpha^2$ in the infinite HIZ, versus $\mathcal{H}_{\mathrm{pair}}(z_1^+)/\mathcal{H}_{\mathrm{iso}}(z_1^+) = 2^{-1/3}$ at finite-HIZ entry (driving competition between $\alpha$-suppression and residence-time feedback).
  4. Exact Gaussian-convolved Lagally mutual-deflection ODE across all three regimes (below-merger, during-contact, above-merger), showing why volumetric heating systematically delays merger even at constant $\alpha$ (`+21%` Lagally / `+17%` kinematic infinite HIZ).
