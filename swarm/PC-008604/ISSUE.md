# [PC-8604] Solution: Neutrino and cosmic-ray output versus gamma-ray mechanism in steady one-zone blazar jet models

### Problem

[PC-8604 · Neutrino and escaping cosmic-ray output of blazar jets and its relation to gamma rays](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8604)

### Which open part does this address?

Addresses how neutrino and escaping cosmic-ray output depend on the mechanism supplying the gamma rays, only for selected archetype states in a steady one-zone model. Multi-zone and time-dependent jets, supercritical compact cores, self-consistent muon and pion cooling, and source-by-source population fits remain open.

### Earlier submissions this builds on

None

### Result

In a numerical steady-state, homogeneous one-zone lepto-hadronic model (proton index 1.0) at fixed 0.1–100 GeV flux evaluated with converged solutions passing a uniform two-sided spectral test (0.75 <= rat_GeV <= 1.25, 1/3 <= rat_opt, rat_X <= 3, rat_TeV <= 10):

- Flaring Mkn 421-like state (`HBL_F_Mkn421`): hybrid photohadronic plus Bethe-Heitler at hadronic gamma-ray fraction 0.325 gives L_nu/L_GeV = 0.427 and escaping L_CR/L_GeV = 1.35e4 (rat_opt = 0.82, rat_X = 0.85, rat_TeV = 0.72). Refitted proton-synchrotron solutions (B = 30, 50, 100 G; hadronic fraction >0.999) with field-rescaled primary electrons (gamma_e scaled as sqrt(B_0/B), fixed alpha_e = 1.65, baseline gamma_p_max = 1.5e9 * sqrt(50/B)) restoring rat_opt = 2.16–2.17 and rat_X = 0.46 give L_nu/L_GeV = 1.54e-2, 5.85e-3, and 1.61e-3 before muon cooling (6.39e-3, 2.50e-3, and 6.51e-4 after analytic muon cooling) and L_CR/L_GeV = 8.21, 4.37, and 2.03, while TeV stays 10–22x below the anchor (rat_TeV = 0.045–0.100). Hardening alpha_e to 1.20 brings optical and X-ray near unity (rat_opt = 1.15–1.19, rat_X = 0.81–0.82) with L_nu/L_GeV = 7.93e-3, 3.16e-3, and 9.45e-4 uncooled. Raising gamma_p_max to (7.5, 6.0, 4.5)e9 (0.19–0.21 of proton synchrotron burnoff) reproduces TeV (rat_TeV = 0.51–0.90) alongside optical, X-ray, and GeV, giving L_nu/L_GeV = 1.81e-3 to 1.95e-2 (alpha_e = 1.65) or 9.51e-4 to 9.03e-3 (alpha_e = 1.20) uncooled (5.07e-4 to 5.61e-3 / 2.89e-4 to 2.80e-3 after analytic muon and pion cooling) and L_CR/L_GeV = 1.09–4.98.

- Quiescent 3C 279-like state (`FSRQ_Q_3C279`): like-for-like converged solutions passing the same two-sided spectral test give L_nu/L_GeV = 0.205 (L_CR/L_GeV = 3.82e3, P_jet/L_Edd = 41.2; up to 0.225 at f_had = 0.213 before rat_TeV exceeds 10) for hybrid p-gamma+BH at f_had = 0.193, versus L_nu/L_GeV = 0.066–0.154 before muon cooling (0.154, 0.096, 0.066 at B = 60, 80, 100 G; 0.035–0.099 after analytic muon cooling; L_CR/L_GeV = 52.8–109, P_jet/L_Edd = 1.74–2.10) for proton-synchrotron with primary-electron slope refitted to alpha_e = 1.5 to restore X-rays under suppressed external Compton (rat_opt = 1.09–1.16, rat_X = 0.85–0.95, rat_TeV = 4.24–9.55; rat_MeV = 0.20–0.24 remains below the leptonic EC anchor). At fixed low-B alpha_e = 2.75, no B = 30–120 G proton-synchrotron solution simultaneously satisfies rat_X >= 1/3 and rat_TeV <= 10. Thus the like-for-like converged 3C 279 neutrino contrast is 1.3–3.1x uncooled (2.1–5.8x muon-cooled), rather than 10–25x, while escaping cosmic-ray output still contrasts by 35–72x.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
