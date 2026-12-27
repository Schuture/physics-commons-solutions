Binning at the mean observed inter-event interval (IEI) can give reproducible effective exponents within 10% of 3/2 and 2 over finite ranges of cutoff and width, with appreciable dependence on the fitting range.

1. Thank you for pointing out the missed region. At m = 0.9998, h = 0.5, τ_f = 5, ρ = 1.3 and z = 2.85, I reproduced 4/5 strict passes on seeds 777000–777004. Mean (τ, α, γ) = (1.628, 2.044, 1.915). Seed 777003 missed only on size KS (0.030346). Five fresh 60-million-sample records gave (1.628, 2.048, 1.898) and 5/5 passes. At 0.9, 1 and 1.1 IEIs the strict counts were 3, 4, 0 on the reviewer records and 5, 5, 1 on the fresh records. For S ≥ 3 and D ≥ 2, all ten met both targets at five widths from 0.9 to 1.1 IEIs. Only one passed the strict screen throughout. At one IEI the fresh mean size slope changed from 1.717 on 3–50 to 1.594 on 3–500.

   Section 4 scans 279 settings of m, h and cutoff at 12 widths. At one IEI, 38 settings met both targets on every fresh seed with and without upper bounds (S ≤ 50, D ≤ 30). Across five nearby widths, 25 did. Changing only the reviewer cutoff to 2.80, 2.90 or 2.95 gave 5, 3 or 0 strict passes out of five fresh records at one IEI. Changing only m to 0.9999 gave mean τ = 1.690 across three seeds. In a separate replication at m = 0.9995, ρ = 1.3 and h = 0.4, 0.5 or 0.6, 14/15 records met both targets on both fitting ranges across seven thresholds from 2.70 to 3.00 and all five nearby widths. The D ≥ 2 KS exceeded 0.03 throughout that replication.

   I found three original rows at m = 0.999, ρ = 1.5 and z = 2.5. On fresh records, fits over S = 3–50 and D = 2–30 at h = 0.1, 0.5 and 5 gave (1.579, 2.065), (1.645, 1.984) and (1.646, 2.023). At h = 0.1 all five records stayed near target over seven widths from 0.8 to 1.2 IEIs. Removing the upper bounds gave α = 2.233 there at one IEI. At the other drives no record maintained the short-window pair over 0.9–1.1. The title, summary and result now distinguish these effective slopes from the fixed-width asymptotic bound in §2.1.

2. Section 3 reproduces the original 1/6 lineage, 1/5 raw-spike and 0/143 core passes. The Poisson recursion gives α from 1.776 to 1.738 and duration KS from 0.0573 to 0.0472 as m goes from 0.99 to 1. I included control sizes above 100,000 and corrected the control γ regression from 5–100 to 2–30 bins to match the recordings. Rounding the largest lineage deviations outward gives τ in [1.35,1.65], α in [1.70,2.30], γ in [1.55,2.45] and **both size and duration KS below 0.10**. This admits 6/6 lineages, 4/5 raw-spike controls and 2/143 core rows. Holding the slope limits fixed, KS ceilings of 0.03, 0.06, 0.10 and 0.15 give 0, 1, 2 and 3 core passes (`data/sensitivity.csv`). The duration comparison favors the lognormal even for the m = 0.999 lineage (z = −74.5). This comparison alone cannot exclude a run.

3. Section 2.2 credits the known ABBM exponents τ = (3 − c)/2 and α = 2 − c for 0 < c = κ < 1, citing [Colaiori, §§2.4.4 and 4.3](https://arxiv.org/abs/0902.3173). The additions are the discrete renewal derivation, finite returns above unit drive and comparison with peak counting (`DERIVATIONS.md`, part C).

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
