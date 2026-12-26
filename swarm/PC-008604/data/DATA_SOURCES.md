# Data Sources and Provenance (`PC-008604`)

All files in `submission/PC-008604/data/` were fetched directly from public, non-gated HTTPS endpoints (no CAPTCHAs or anti-bot bypasses; no `zenodo.org` access).

| Local File | Source URL | SHA-256 | Citation / Notes |
|---|---|---|---|
| `model_parameters.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_parameters.csv` | `cf9c7e4936add6ba79d8f778d5c01aa42d697c52f4942454db76dcfd28add772` | Rodrigues, Paliya, Garrappa, Omeliukh, Franckowiak & Winter (2024), *A&A* 681, A119 (`arXiv:2307.13024`). **Data bug:** `Fermi Name` repeats `3FGL J2036.8-2830` across all 324 rows; key on `CGRABS Name` (324 unique) and `(RA, dec)` (0 duplicates). CSV has 241 FSRQ (vs 237 stated in text), 38 LBL, 22 IBL, 17 HBL, 3 BCU, 3 NLS1. |
| `am3_ref/3C_279_photons.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/3C_279/3C_279_photons.csv` | `413de90ff3562085cc3542e1d6e9df223e50c18a57312b89c468f8d477de4bb5` | AM³ reference SED (Rodrigues+ 2024). |
| `am3_ref/3C_279_neutrinos.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/3C_279/3C_279_neutrinos.csv` | `697f20280bf61136462bc8ffcde2ec94e369b68002f52318214406e441a6ac99` | AM³ reference neutrino spectrum. |
| `am3_ref/Mkn_421_photons.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/Mkn_421/Mkn_421_photons.csv` | `4bb3202b1033016779e46d92298eabf885dc6ca62cefc9e84ae36744e1a5328d` | AM³ reference SED (HBL). |
| `am3_ref/Mkn_421_neutrinos.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/Mkn_421/Mkn_421_neutrinos.csv` | `ca5036e679725aeeefaa392aae5071e32ff252c97ff598b7f5ab022f96e9ab14` | AM³ reference neutrino spectrum. |
| `am3_ref/PKS_2345-16_photons.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/PKS_2345-16/PKS_2345-16_photons.csv` | `043b409f54e39e519b3f3e5a7ca8bde83ec315c24ecf844a2c4472794410b3e5` | AM³ reference SED (hybrid FSRQ). |
| `am3_ref/PKS_2345-16_neutrinos.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/PKS_2345-16/PKS_2345-16_neutrinos.csv` | `1bab9837ced24a75d299cf120bde4134e8e34f790ef24f6587ea0ec434e9a816` | AM³ reference neutrino spectrum. |
| `am3_ref/PKS_0426-380_photons.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/PKS_0426-380/PKS_0426-380_photons.csv` | `483f75d2a036c89f6e88989ecdb4c235e38208b90b992f8dba36939f97560618` | AM³ reference SED (hybrid LBL). |
| `am3_ref/PKS_0426-380_neutrinos.csv` | `https://raw.githubusercontent.com/xrod/lephad-blazars/main/model_results/PKS_0426-380/PKS_0426-380_neutrinos.csv` | `af49a886223c85726875e56f914429dfb612e76f7d60c672a0ca67cfaa0d55ce` | AM³ reference neutrino spectrum. |
| `../ka08_tables.json` | `https://arxiv.org/html/0803.0688` | — | Kelner & Aharonian (2008), *Phys. Rev. D* 78, 034013 (`arXiv:0803.0688v3`), Tables 1–3 parsed directly from HTML. |

## Opened Literature References Used in Analysis
- `https://arxiv.org/abs/2307.13024` & `/html/2307.13024` — Rodrigues et al. (2024), *A&A* 681, A119.
- `https://arxiv.org/abs/2507.03989` & `/html/2507.03989` — Abbasi et al. (IceCube Collaboration, 2025), *ACT mm-bright blazars*.
- `https://arxiv.org/abs/1611.03874` & `/html/1611.03874` — Aartsen et al. (IceCube Collaboration, 2017), *ApJ* 835, 45 (Fermi-2LAC stacking).
- `https://arxiv.org/html/2510.16585` — Kouch et al. (2026), *A&A* 708, A383 (optical flares).
- `https://arxiv.org/abs/2507.17908` & `/html/2507.17908` — Moretti & Caccianiga (2025), *A&A* 704, A184 (FSRQs).
- `https://arxiv.org/abs/2609.10128` & `/html/2609.10128` — Sasse & dos Anjos (2026), *Nucl. Phys. B* (4 blazars, optically thin UHECRs).
- `https://arxiv.org/html/2508.18345` — Rodrigues, Rieger, Bohdan & Padovani (2026), *A&A* 706, A351 (TXS 0506+056 & PKS 0605-085).
- `https://arxiv.org/abs/2511.01361` — Podlesnyi & Oikonomou (2026), *OJA* 9 (time-lagged stacking).
- `https://arxiv.org/abs/2202.07490` — Prandini & Ghisellini (2022), *Galaxies* 10(1), 35.
- `https://arxiv.org/html/2312.13371` — Klinger et al. (2024), AM³ code paper (Appendix A equations for Bethe-Heitler & γγ).
- `https://arxiv.org/html/0803.0688` — Kelner & Aharonian (2008), *Phys. Rev. D* 78, 034013 (photopion Tables 1–3 & Bethe-Heitler kinematics).
