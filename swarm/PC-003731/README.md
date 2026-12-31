# PC-003731: Existence of Proton Drip in the Inner Crust of Neutron Stars

Code, data, and analysis for cold ($T=0$), charge-neutral, catalyzed $\beta$-equilibrated neutron-star inner-crust matter across seven verified Skyrme energy density functionals (`RATP`, `BSk26`, `SkMs`, `SLy4`, `BSk24`, `NRAPR`, `SV-sym34`, plus `BSk21` cross-check), combining 6-geometry 2nd-order ETF (`cosws`, `strd`, `softd`) with microscopic Floquet–Bloch proton spectroscopy (1D self-consistent Skyrme HF+Bloch with spin-orbit in slabs, 2D hexagonal self-consistent HF+Bloch without spin-orbit and with variationally consistent ETF spin-orbit mean-field rearrangement in tubes and rods, 2D hexagonal/square frozen-ETF Bloch in rods/tubes, and radial Wigner–Seitz + 3D BCC Bloch in spheres/bubbles).

## Summary of Main Results (`verdict = "partial"`)

- **Confirmed narrow above-barrier proton-drip intervals (3 non-slab / stiffer-$L$ forces):** `SkMs` (`rod` $\sim 0.067\text{–}0.074\ \mathrm{fm}^{-3}$ in `cosws`, $0.070\text{–}0.074$ in `SoftD`, $n_p^{\rm above} = 1\times 10^{-5}\text{–}6.6\times 10^{-4}\ \mathrm{fm}^{-3}$, confirmed in 2D `SC-HF` `ETF-SO` rods at $1.4\text{–}4.9\times 10^{-4}$ and `sphere` fallback $2.2\text{–}8.1\times 10^{-4}$), `NRAPR` (`sphere`/`rod` $\sim 0.064\text{–}0.070$ `cosws`, $0.066\text{–}0.070$ `SoftD`, $3\times 10^{-5}\text{–}7.9\times 10^{-4}\ \mathrm{fm}^{-3}$, confirmed in 2D `SC-HF` `ETF-SO` rods at $8.8\times 10^{-5}\text{–}4.3\times 10^{-4}$), and `SV-sym34` (`sphere` $\sim 0.062\text{–}0.064$ `cosws`, $0.063\text{–}0.065$ `SoftD`, $0.062\text{–}0.065$ `StrD`, 3D-BCC $1.3\text{–}7.3\times 10^{-4}\ \mathrm{fm}^{-3}$), all surviving profile variations with no competing sub-barrier pasta phase.
- **Undetermined near $\bar{n}_{\rm cc}$ at present accuracy (all 4 low-$L$ pasta-forming forces: `RATP`, `BSk26`, `SLy4`, `BSk24`):** Although inverted `tube`/`bubble` phases suppress above-barrier cavity protons in the `cosws` baseline for `BSk24`, `BSk26`, and (above $0.078$) `SLy4`, and `RATP` exhibits an apparent $0.083\text{–}0.086\ \mathrm{fm}^{-3}$ `cosws` window, competing dripping and sub-barrier phases lie within $0.01\text{–}1.03\ \mathrm{keV/nucleon}$ across `cosws` ETF, `SoftD` ETF, and 1D/2D `SC-HF` (`SO=False` and `ETF-SO` vs `SO=True` slab)—smaller than $1\text{–}3\ \mathrm{keV/nucleon}$ uncertainties from profile shape, 4th-order ETF, explicit 2D/3D spin-orbit, non-SC 3D bubbles, and omitted proton shell/Strutinsky corrections—while `SoftD` and `SC-HF` reverse phase orderings and shift cavity potentials across zero. Whether a narrow above-barrier proton-drip window survives near $\bar{n}_{\rm cc}$ is therefore **undetermined** for all four pasta-forming functionals (`RATP`, `BSk26`, `SLy4`, `BSk24`).
- **Sub-barrier tunneling bands and spin-orbit rearrangement:** Broad sub-barrier tunneling bands ($W \approx 0.5\text{–}1.6\ \mathrm{MeV}$ with $n_p^{\rm above}=0$) occur in 1D slabs (and inverted tubes) of the four low-$L$ pasta forces, whereas 2D rods and 3D BCC spheres of `SkMs`, `NRAPR`, and `SV-sym34` show narrower threshold bands ($0.09\text{–}0.53\ \mathrm{MeV}$). Self-consistent slab spin-orbit lowers $\mu_p - U_R$ by $-0.27$ to $-0.88\ \mathrm{MeV}$ (99.8% mean-field rearrangement).
- **Literature reconciliation (`arXiv:2309.01591`, `arXiv:2404.04020`):** The apparent discrepancy for inverted `bucatini`/`Swiss cheese` phases stems primarily from their cell-border test $\epsilon_{F,p} > U_p(\xi=R)$ (inside the dense connected liquid, $\mu_p - U_p(R) = +5.62$ to $+8.00\ \mathrm{MeV}$) versus our dilute cavity-center test $U_p(0)$; remaining 4th-order/SI/SO differences are unresolved.

## Contents

- `solution.md` — Full report, tables, convergence checks, literature comparison, and open questions.
- `result.json` — Structured claim, verification summary, and open problems.
- `skyrme.py`, `etf_pasta.py`, `bloch_proton.py` — Skyrme EDF, 2nd-order ETF (`cosws`/`strd`/`softd`), and 1D/2D/3D Floquet–Bloch + SC-HF solvers.
- `run_stage1_etf.py`, `run_stage2_bloch.py`, `run_inverted_phases.py`, `run_supplements.py`, `run_convergence.py`, `run_fine_transitions.py`, `run_revision_checks.py`, `run_ratp_checks.py` — Reproducible analysis scripts writing JSON outputs to `data/`.
- `reproduce.sh` — Runs the complete numerical pipeline sequentially on 1 CPU core.

## Reproduction

```bash
bash reproduce.sh
```
