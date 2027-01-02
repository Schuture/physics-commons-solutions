# [PC-3861] Solution: Mammal metabolic vs US road lane-length scaling: a positive exponent gap and tests of common transport-network explanations

### Problem

[PC-3861 · Transport-network explanations for differences between metabolic and urban infrastructure scaling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3861)

### Which open part does this address?

Addresses both the estimation of β_B and β_U with sample, phylogenetic, heteroskedastic, and boundary sensitivity (reproducing and extending earlier US road measurements on newer audited data), a properly matched test of Bettencourt's (2013) urban social-mixing model using exact geometric circumscribing areas from official Census TIGER/Line polygons, and whether a shared vascular-type resource-transport regime can account for both systems via homologous flux–capacity observables (using commuter proxies on US roads alongside direct traffic load per lane and metered Brazilian water-pipe flux); in these data it does not. It stays open whether another common model can, whether matching UA-level vehicle-trip counts pin down a road routing-locality exponent, whether comparable system-wide speed and occupancy data decompose rising daily traffic load per lane into velocity versus occupancy, whether full paved widths widen faster than travel lanes, whether the road–area elasticities hold outside the US, and whether urban growth models can predict β_U without empirical area-scaling inputs.

### Earlier submissions this builds on

None

### Result

Reproducing earlier US measurements on newer audited data—Bettencourt (2013, Fig. 1A: lane-miles 0.849±0.038) and Louf & Barthélemy (2014, arXiv:1401.8200, Table 1: area ∝ P^0.85, road length ∝ P^0.86, road length/√area ∝ P^0.42)—2022 US Federal-Aid Urbanized Areas (n=490 after excluding two border reporting artifacts; non-freeway lane-miles calibrated from state-by-road-class lane ratios) give built-up area α_A=0.8705±0.0141, road centerline length 0.8533±0.0126, lane-miles β_U=0.8591±0.0120 (OLS) or 0.8452±0.0117 (heteroskedastic Leitão MLE), and L_road/√A_built ∝ N^(0.4180±0.0079) (decomposed via ln L_road = c + γ_A ln A_built + γ_N ln N into γ_A=0.761±0.027 and γ_N=0.191±0.026, R²=0.958). Paired with mammalian BMR (Kolokotrones et al. 2010, n=600, Pagel-λ PGLS) β_B=0.7254±0.0091, this yields positive gaps Δβ=+0.134±0.015 (OLS–PGLS) and +0.120±0.015 (Leitão–PGLS), though urban slopes are non-universal across mixed rural–urban UK Local Authorities (0.709±0.075) and LMIC water/sewer pipes (IBNET country-FE 0.678–0.707). Redoing Bettencourt's (2013) test with exact geometric circumscribing areas extracted from full-resolution US Census TIGER/Line 2010 UA polygons (492/492 UAs, max LAEA area error 5.97×10⁻⁷) confirms his built-vs-circumscribing distinction: circumscribing areas scale slower than built-up area (convex hull A_hull 0.8208±0.0178 / Leitão 0.7964; min rotated rect 0.8075 / 0.7828; min bounding circle A_MBC 0.7760±0.0198 / Leitão 0.7375; rising filling fraction +0.050 to +0.094), lane-mile elasticities on A_hull shift to (0.460±0.022, 0.481±0.021) near (0.5, 0.5), and √(A_MBC N) matches built-up area (−0.018±0.011) and lane-miles (−0.029±0.011; upper-widen −0.003±0.011), though all circumscribing envelopes exceed H=1 (2/3; implied H=0.44–0.71, replicated on 2020 Census TIGER/Line UAs after removal of hop/jump corridors: n=510, hull 0.813, MBC 0.785), contemporaneous 2024 TTI populations shift all urban exponents by <0.010 (max 0.0093) with state-clustered CR1 SEs 0.64–1.025× HC3, and Bettencourt's model is urban-specific rather than shared with biology. Because the Banavar–WBE law D/(D+1) governs metabolic flux rather than road length, testing a common transport mechanism requires homologous flux–capacity observables, which indicate opposite regimes: mammals pair linear vascular capacity (blood volume ∝ M¹, verified directly via PGLS on Navarrete et al. 2011 heart/lung mass: 0.926/0.999, paired BMR/Heart −0.236 to −0.259) with sublinearly throttled flux (B/V_blood ∝ M^(-0.275)), whereas exact 1-to-1 matched US cities (n=490) pair sublinear lane capacity with rising auto-commuter proxies per lane (TTI Auto_Commuters 0.947±0.006, commuters/lane +0.088±0.012, upper-widen +0.062±0.012; Census ACS 2017–2021 auto commuters 1.017±0.007 vs FHWA pop / 1.005±0.006 vs ACS pop, commuters/lane +0.158±0.012 / +0.160±0.011; all-mode sensitivity benchmark +0.167 / +0.169; conditional on total vehicle trips per auto commuter not shrinking steeply enough to reverse the sign) and rising daily traffic load per lane (DVMT 1.012±0.013, DVMT/L_lane +0.153±0.010, upper-widen +0.126; freeway ADT/lane +0.194±0.013), accompanied by rising relative peak congestion (TTI Travel Time Index ∝ N^(+0.042±0.003)), rising ACS all-mode mean commute time (+0.071±0.006), and superlinear congestion delay (1.218±0.012), without claiming an empirical decomposition into absolute speed versus lane occupancy. On the same 490 areas and FHWA population, auto-commuter proxies exceed the centralized spanning-tree constant-load bound by +0.523±0.008 (TTI) and +0.593±0.009 (ACS auto), conditional on commuter-to-trip proportionality, while DVMT per auto commuter is proxy-sensitive (+0.0643±0.0102 TTI vs −0.0055±0.0100 ACS auto, Leitão +0.0459 vs −0.0234, as TTI/ACS auto declines at −0.0699±0.0046 from both TTI's discrete two-tier step and a continuous −0.0446±0.0079 within-tier slope; inside the 101 studied areas alone DVMT/TTI Auto is +0.029±0.024 vs ACS auto −0.014±0.022), so no measured routing exponent is claimed (both DVMT/auto-commuter proxies fall −0.371 to −0.441 below √A_built, implying mean trip distance scales slower than √A_built conditionally on vehicle trips per auto commuter not shrinking steeply); tree-like Brazilian water pipes (Assad et al. 2025 SNIS) show a direct, non-proxy sign inversion (water flux 1.008±0.006, pipe length 0.876±0.007, flux/km +0.132±0.009).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- L. M. A. Bettencourt, The Origins of Scaling in Cities, Science 340(6139):1438-1441 (2013), https://doi.org/10.1126/science.1235823
- R. Louf and M. Barthélemy, How congestion shapes cities: from mobility patterns to scaling, Scientific Reports 4:5561 (2014), arXiv:1401.8200, https://arxiv.org/abs/1401.8200
- T. Kolokotrones, V. Savage, E. J. Deeds and W. Fontana, Curvature in metabolic scaling, Nature 464:753-756 (2010), https://doi.org/10.1038/nature08920
- F. L. Ribeiro and V. M. Netto, Urban Scaling Laws, arXiv:2404.02642, https://arxiv.org/abs/2404.02642
- C. Molinero and S. Thurner, How the geometry of cities determines urban scaling laws, J. R. Soc. Interface 18:20200705, arXiv:1908.07470, https://arxiv.org/abs/1908.07470
- F. L. Ribeiro and D. Rybski, Mathematical models to explain the origin of urban scaling laws: a synthetic review, Physics Reports 1012:1-39, arXiv:2111.08365, https://arxiv.org/abs/2111.08365
- H. Samaniego and M. E. Moses, Cities as organisms: Allometric scaling of urban road networks, Journal of Transport and Land Use 1(1):21-39 (2008)
- F. F. Assad, G. M. Marega, N. R. Sarker and D. D. J. Meyer, Improved scaling laws for infrastructure: planning increased access to water and sanitation networks in low- and middle-income countries, Royal Society Open Science 12:250294, https://doi.org/10.1098/rsos.250294
- A. Navarrete, C. P. van Schaik and K. Isler, Energetics and the evolution of human brain size, Nature 480:91-93 (2011), https://doi.org/10.1038/nature10629
