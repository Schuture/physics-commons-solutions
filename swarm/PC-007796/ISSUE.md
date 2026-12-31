# [PC-7796] Solution: Subsample finite-size scaling can miss how degree cutoffs grow: analysis, synthetic tests and 17 real network families

### Problem

[PC-7796 · Finite-size cutoffs and scale-free tails in empirical networks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7796)

### Which open part does this address?

Addresses whether subsample collapse predicts the degree tails of physically larger networks, and gives an empirical classification across the five domains, several of them split between growing, non-growing, non-collapsing and densification- or coverage-driven families. It remains open to separate physical growth from measurement coverage (notably protein-interaction and Internet AS data), to build model-aware tests for single snapshots, and to extend the analysis to other network types and much larger graphs.

### Earlier submissions this builds on

None

### Result

For pruned random induced subgraphs (the Serafino et al. protocol), assuming P(K) ≈ CK^-γ on [k_min, 4k_min] with any cutoff well above that window, a leading-order analysis gives d_sub = -1/(γ+1) and d_E,sub = -min(1/(γ+1), 1/2), whether or not the cutoff grows with physical N. Across a consistent 10-seed ensemble of all 10 synthetic models (N = 5,000 to 320,000) applying each seed's fitted d_sub(20k), strict-Serafino passing 20k starting snapshots still yield systematic 20k→320k tail-moment errors under matching n2*/n1*: fixed-cutoff truncated power law (γ=1.5, K_c=1500, k_min=15) passes in 10/10 seeds at both 20k (3 SSF, 7 WSF) and 320k (4 SSF, 6 WSF; median S=0.78, d_sub=-0.394±0.011) yet overpredicts by +97.0% geometric mean (median +90.0%, IQR [+53.2%, +150.1%]); fixed-cutoff K_c=150 passes in 9/10 at 20k (passing-only +137.8%, IQR [+88.4%, +211.8%]); and growing Barabási–Albert and configuration models pass in 10/10 at 20k yet underpredict by -34.3% to -73.0%. Across 17 real longitudinal or multi-size families, d_sub tracks -1/(γ+1) and disagrees with physical scaling—including at 8.4–19.3σ even when physical scaling is regressed against matching pruned n* on 4/5 clean-scaling families whose largest snapshot passes strict Serafino (sx_askubuntu, kegg_metabolic, debian_deps, arxiv_hepth), while caida_as agrees in matching n* (-0.383±0.050 vs -0.417±0.008) because densification stretches n* faster than N. For empirical out-of-sample tail extrapolation, applying fitted d_sub unconditionally from early to largest snapshots regardless of classification gives -93.2% to +303.9% under matching n2*/n1* (11/17 with 95% vertex-bootstrap CIs excluding 0%) and -95.4% to +333.8% under raw N2/N1 (9/17 excluding 0%), but 16/17 early starting snapshots are classified NSF by strict Serafino (11/17 fail S ≤ 3 or feasibility; 5/17 pass S ≤ 3 only and fail Z_ddE ≤ 3), so those unconditional ranges do not test strict-passing collapse. Separating passing starting snapshots: (i) under strict Serafino (SSF/WSF), the sole early passing snapshot (debian_deps hamm, WSF) gives -59.4% [-97.2%, +42.9%] under n* (-70.8% [-98.0%, +3.2%] under N), whose CI includes 0%, while the 5/14 strict-passing mid-to-late starting snapshots span -56.4% to +73.5% under n* with 2/5 excluding 0% (gnutella_p2p Gnutella04 +73.5% [+38.6%, +115.4%]; bitcoin_otc t7 -56.4% [-80.7%, -0.2%]) and 3/5 including 0% (caida_as 2008 -16.2% [-51.3%, +39.1%]; debian_deps lenny -18.8% [-85.7%, +183.7%]; kegg_metabolic cpe -35.8% [-75.7%, +58.7%]), and -56.4% to +98.5% under N with 3/5 excluding 0% (adding caida_as 2008 -50.0% [-71.1%, -17.4%]); (ii) grouping by collapse quality alone (S ≤ 3, dropping Z_ddE because Proposition 2B shows Z_ddE inflates when γ ≤ 1) gives 6/17 early pairs spanning -59.4% to +30.9% under n* (3/6 excluding 0%: sx_askubuntu, caida_as 1998, air_transport) and -70.8% to +88.4% under N (2/6 excluding 0%), and 6/14 mid pairs spanning -56.4% to +73.5% under n* (3/6 excluding 0%) and -56.4% to +98.5% under N (3/6 excluding 0%).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Serafino et al., True scale-free networks hidden by finite size effects, PNAS 118, e2013825118 (2021), arXiv:1905.09512, https://arxiv.org/pdf/1905.09512.pdf
