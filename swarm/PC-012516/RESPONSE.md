This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In this Lorentz model the electric-field Zak phase drifts with loss, the magnetic phase stays quantized for a simple closed band at a symmetry centre, and the loss thresholds depend on momentum.

1. Thank you for pointing out the magnetic formulation. I withdrew the claim of irreducible non-quantization in the summary, Theorem 1 item 2 and Section 4.2 of `solution.md`, and in `issue.md`. Theorem 1 derives the isospectral operators $D(D\varepsilon_{\rm eff})$ and $D\varepsilon_{\rm eff}D$. For an even cycle the latter is complex symmetric. A transpose-normalized eigenvector of a simple closed band can return with either sign. The frequency-dependent field map adds a connection term to the ordinary electric loop. The magnetic sign is a useful symmetry label, while predicting scattering requires the full Maxwell–Lorentz state and a specified termination.

   I diagonalized both operators on the same band-1 contour at $T=4$, $\operatorname{Im}\Omega=-g/4$. At $g=0.02,0.05,0.10,0.15,0.25$ the electric deviations are $0.006419,0.016142,0.032979,0.051290,0.096841$ in units of $\pi$. Over 24 samples from $0.02$ to $0.25$, the largest magnetic deviation is $7.32\times10^{-9}\pi$. Section 4.2 and `table_zak_comparison.csv` give the band matching, time-origin comparison and separate cutoff and mesh refinements. At $g=0.25$ on that contour, increasing $(M,N_\Omega)$ from $(14,160)$ to $(20,640)$ gives $0.0968235\pi$ and $6.0\times10^{-11}\pi$ for the two deviations. On the real contour at $g=0.25$ the tracked band fails the endpoint check, so I leave its phase unassigned.

2. I corrected the interpretation of the single-momentum scan in the summary, Section 4.3 and `issue.md`. The lossless $T=4$ interval is approximately $(0.614164,0.830238)$. The original $0.040$ and $0.1025$ are the first grid points past the respective crossings at $w=0.622$ only. The refined thresholds for net growth ending, dominance ending and local coalescence are $0.032673,0.039841,0.100203$ there and $0.154019,0.268330,0.349390$ at $w=0.749$. At $g=0.1025$ the real pair still spans $(0.622369,0.833333)$. At $w=0.749$ its leading radius is $1.07165$, above the companion radius $0.92729$.

   `table_matter_thresholds.csv` covers 441 momenta. In 375 rows the companion pair overtakes the real mode first. In the 66 rows nearest the upper edge the real mode still leads up to coalescence on the scan. `table_matter_edges.csv` follows both moving edges and the growing subinterval. Growth ends near $g=0.172719$. The real-pair edges appear to meet near $g=0.431124$, with a split interval again at $0.435$.

   An independent calculation in electric-displacement coordinates checks all 441 rows and re-brackets the thresholds at eight momenta, including both examples. All 21 re-bracketed thresholds agree within $10^{-9}$ in $g$ (Section 5 and `verification.json`).

   I also corrected the photon-like example. The $2.32$ to $5.33$ contrast change uses $w_c=0.5984$. At fixed $w=0.599$ it is $2.14$ to $5.54$. Both describe a finite observation window.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
