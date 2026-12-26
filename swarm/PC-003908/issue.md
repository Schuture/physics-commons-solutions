# [PC-3908] Plane-wave projections and localized residual counts in 2D boson-peak modes

### Problem

[PC-3908 · Mode-resolved identification of quasilocalized vibrations at the glass boson peak](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3908)

### Which open part does this address?

We test whether the number of spatial patches or local-Hessian atoms extracted from a single eigenmode can measure the number of participating quasilocalized vibrations. The procedure gives per-mode locations and weights. Its identification of physical oscillators remains unvalidated.

### Result

In the posted low-temperature polydisperse inverse-power-law data ($N=512$–4096), the residual-normalized counts have log–log slopes 0.837 (connected components), 0.889 (separated peaks) and 0.738 (orthogonal matching pursuit, OMP) near the boson peak. The OMP slope is 0.800 in a mostly acoustic control at half that frequency. The [mean-field scaling argument near Fig. 4c](https://arxiv.org/pdf/2304.03661#page=5) gives $1/2$ for the effective oscillator number at fixed disorder parameters. These counts also respond to weak acoustic dressing and do not establish that prediction.

On the original off-dictionary Eshelby tests, in order of PIPL at $T_p=0.06$, PIPL at $T_p=0.50$ and Kob–Andersen at $T_p=0.45$, the OMP count has Spearman correlations **0.478, 0.247 and 0.102** with the planted count. One planted defect gives **6.40, 5.87 and 6.07** atoms on average. The mean fraction of projected residual fitted per trial is **42.10%, 33.24% and 33.65%**. The former 53.2–58.4% figure referred to the original real-glass peak modes. The archived frequency means alone do not reproduce that per-mode statistic.

The replacement materials include a compatible header, new mode tables and a separate audit of the posted aggregates and synthetic trials. The real-mode rows come from a rerun. The original rows were absent from the posted files.

### Claim

Partial result. The phonon and defect far fields overlap, an unexplained residual remains, and the oscillator participation law in finite dimensions remains open.
