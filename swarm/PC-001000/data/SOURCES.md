# Data Sources & Provenance Manifest (`PC-001000`)

**Download timestamp:** 2026-12-26T00:01Z  
**Database version:** CRDB v4.2 (Maurin 2026, *EPJC* 86, 1446; `arXiv:2609.07630`)

## 1. Cosmic-Ray Data (`lpsc.in2p3.fr/crdb/rest.php`)

Note: Official peer-reviewed AMS-02 $^{10}\text{Be}/^9\text{Be}$ (and $^{10}\text{Be}/\text{Be}$, $^7\text{Be}/\text{Be}$, $^9\text{Be}/\text{Be}$) measurements are **not yet present** in CRDB v4.2 (0 rows returned for both `energy_type=R` and `energy_type=EKN`). A **provisional** 14.5-year AMS-02 $^{10}\text{Be}/^9\text{Be}$ and $^{10}\text{Be}/^7\text{Be}$ conference measurement covering `0.34–18.2 GeV/n` was reported by J. Ocampo-Peleteiro (for the AMS Collaboration) at the 29th ECRS (`PoS(ECRS2026)015`, `doi:10.22323/1.528.0015`, online 2026-11-13). Because it is provisional and lacks released numerical tables and systematic covariance matrices, it is **excluded from primary fitting** and bundled separately (`provisional_AMS02_ECRS2026_Be_ratios.csv`, digitized from lossless embedded Fig. 8a/8b images) solely for an explicitly labelled unfitted provisional comparison.

**Primary non-redundant fit dataset (283 points):** To avoid double-counting algebraically redundant ratios among the 5 elements `{Be, B, C, N, O}` (where `B/C ≈ (B/O)/(C/O)` and `Be/B ≈ (Be/C)/(B/C)`), the primary fit uses the homogeneous 7-year AMS-02 spanning tree (`Be/C`, `B/O`, `C/O`, `N/O`, all `2011/05-2018/05`, $\phi=636.6\text{ MV}$, 266 pts) plus all 17 published pre-AMS $^{10}\text{Be}/^9\text{Be}$ points. `B/C` and `Be/B` are evaluated as derived checks (not fitted), and alternative non-redundant spanning trees (`{B/C, Be/B, C/O, N/O}` and `{Be/O, B/O, C/O, N/O}`) plus shared-species statistical covariance (from individual AMS-02 `C` and `O` fluxes) are tested in `src/extra_diagnostics.py`.

| Local file | Exact REST query URL | Sub-experiment(s) used | Role | Points | Energy range | $\phi$ [MV] |
|---|---|---|---|---|---|---|
| `crdb_AMS02_BeC_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=Be&den=C&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Primary fit | 67 | 2.03–2070 GV | 636.6 |
| `crdb_AMS02_BO_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=B&den=O&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Primary fit | 66 | 2.27–2070 GV | 636.6 |
| `crdb_AMS02_CO_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=C&den=O&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Primary fit | 67 | 2.27–2320 GV | 636.6 |
| `crdb_AMS02_NO_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=N&den=O&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Primary fit | 66 | 2.27–2070 GV | 636.6 |
| `crdb_ALL_10Be9Be_EKN.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=10Be&den=9Be&energy_type=EKN&combo_level=0` | ACE-CRIS/SIS, PAMELA-TOF/CALO, ISOMAX, ISEE3-HKH, Ulysses-HET, IMP7&8, 4 balloons | Primary fit | 17 | 0.0374–1.52 GeV/n | per-dataset (571–741) |
| `crdb_AMS02_BC_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=B&den=C&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Derived / alt. tree | 67 | 2.03–2070 GV | 636.6 |
| `crdb_AMS02_BeB_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=Be&den=B&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2016/05)` (`2018PhRvL.120b1101A`) | Derived / alt. tree | 66 | 2.27–2070 GV | 678.6 |
| `crdb_AMS02_BeO_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=Be&den=O&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Alt. O-star tree | 66 | 2.27–2070 GV | 636.6 |
| `crdb_AMS02_{C,O}_R.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num={C,O}&energy_type=R&exp_dates=AMS02&combo_level=0` | `AMS02 (2011/05-2018/05)` (`2021PhR...894....1A`) | Shared-species stat cov | 68 / 67 | 2.03–3300 GV | 636.6 |
| `crdb_DAMPE_BC_EKN.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=B&den=C&energy_type=EKN&exp_dates=DAMPE&combo_level=0` | `DAMPE (2016/01-2021/12)` (`2022SciBu..67.2162D`) | OOS check | 13 | 12.5–4160 GeV/n | 509.3 |
| `crdb_Voyager_BC_EKN.csv` | `https://lpsc.in2p3.fr/crdb/rest.php?num=B&den=C&energy_type=EKN&combo_level=0` | `Voyager1-HET-Aend` ($\phi=0$ LIS) & `CALET` | OOS check | 5 / 20 | 0.024–0.085 / 9.2–2200 GeV/n | 0 / 517.0 |
| `provisional_AMS02_ECRS2026_Be_ratios.csv` | Digitized from Fig. 8a/8b of `https://pos.sissa.it/528/015/pdf` (`doi:10.22323/1.528.0015`) | `AMS02 (2011/05-2025/11)` provisional (`PoS(ECRS2026)015`) | Provisional unfitted comparison only | 17 | 0.42–16.9 GeV/n (bin centers; 0.34–18.2 range) | ~600 (provisional) |

Additional CRDB archival snapshots in `data/` (not used in primary $\chi^2$): `crdb_AMS02_LiC_R.csv`, `crdb_AMS02_p_R.csv`, `crdb_AMS02_B_R.csv`, `crdb_AMS02_Be_R.csv`, `crdb_ALL_10BeBe_EKN.csv`, `crdb_ALL_7BeBe_EKN.csv`, `crdb_ALL_9BeBe_EKN.csv`, `crdb_ALL_BC_EKN.csv`, `crdb_ALL_BeB_EKN.csv`, `crdb_DAMPE_BO_EKN.csv`.

## 2. Nuclear Fragmentation Cross-Sections

| Local file | Exact source URL | Bytes | Reference |
|---|---|---|---|
| `dragon2_frag_evoli2019.dat` | `https://raw.githubusercontent.com/cosmicrays/DRAGON2-Beta_version/master/data/crxsecs_fragmentation_Evoli2019_cumulative_modified.dat` | 1,960,068 | Evoli et al. (2018b, 2019), cumulative `EvoliNov2019` table (187 parent–daughter pairs, 160 log-energy bins, 10–10$^6$ MeV/n) |

Total inelastic cross-sections: Letaw, Silberberg & Tsao (1983, *ApJS* 51, 271) baseline; Tripathi, Cucinotta & Wilson (1996, *NIMB* 117, 347) sensitivity check. ISM composition: $n_{\rm He}/n_{\rm H} = 0.10$, He nuclear enhancement factor $1 + 0.10 \times 2.1 = 1.21$.

## 3. Gas / CGM Templates (Analytical)

- **1D disk surface density baseline**: $\Sigma_H = 8.21\,M_\odot\text{ pc}^{-2}$ ($\mu_{\rm ISM} = 1.4\,\Sigma_H = 2.40\text{ mg cm}^{-2}$, consistent with Ferrière 2001 / Schroer 2026); sensitivity check at $\Sigma_H = 12.44\,M_\odot\text{ pc}^{-2}$ (McMillan 2017 local value).
- **2D McMillan (2017)**: *MNRAS* 465, 76 (`arXiv:1608.00971`) HI+H$_2$ analytical formula ($M_H = 1.23\times 10^{10} M_\odot$, $\Sigma_H(8.2\text{ kpc}) = 12.44\,M_\odot\text{ pc}^{-2}$).
- **2D Nakanishi-like**: reduced disk HI+H$_2$ template matching the ~30–40% lower B/C ratio reported in Li & Taylor (2026) Fig. 7.
- **CGM**: Maller & Bullock (2004)-like cored power-law ($r_c=10\text{ kpc}, 3\beta=1.2$, $M_H(<250\text{ kpc}) = 1.01\times 10^{11} M_\odot$) and eROSITA hot-only $\beta$-profile (Zhang et al. 2024, `arXiv:2401.17308`, $M_H(<250\text{ kpc}) = 3.04\times 10^{10} M_\odot$).

## 4. Literature Citations (all opened directly)

- Evoli, Blasi, Morlino & Aloisio (2018), *PRL* 121, 021102 (`https://arxiv.org/html/1806.04153`)
- Schroer (2026), `https://arxiv.org/html/2604.01815`
- Li & Taylor (2026), `https://arxiv.org/html/2606.23317`
- Maurin, Ferronato Bueno & Derome (2022), *A&A* 667, A25 (`https://arxiv.org/abs/2203.07265`)
- Maurin (2026), *EPJC* 86, 1446 (`https://arxiv.org/html/2609.07630`)
- Chernyshov, Ivlev & Dogiel (2024), *A&A* 686, A165 (`https://arxiv.org/abs/2309.04772`)
- Di Mauro, Korsmeier & Cuoco (2024), *PRD* 109, 123003 (`https://arxiv.org/abs/2311.17150`)
- Zhao, Bi, Fang & Yin (2024), *PRD* 109, 083036 (`https://arxiv.org/abs/2402.04659`)
- Ocampo-Peleteiro, J. (for the AMS Collaboration) (2026), *29th European Cosmic Ray Symposium (ECRS2026)*, `PoS(ECRS2026)015`, `doi:10.22323/1.528.0015` (`https://pos.sissa.it/528/015/pdf`) — provisional AMS-02 $^{10}\text{Be}/^9\text{Be}$ and $^{10}\text{Be}/^7\text{Be}$ over `0.34–18.2 GeV/n`
