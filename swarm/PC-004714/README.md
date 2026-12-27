# PC-004714: Bandwidth upper bounds for lossless, non-diffracting 2D periodic pure spaceplates at NA < 1 ($F=\infty$)

**Claim type:** Partial result (pure spaceplate $F=\infty$, scalar 2D $E_x$ non-diffracting periodic and 1D slabs at $\mathrm{NA}<1$ only).

## Claimed result

Only a scalar 2D periodic pure-spaceplate ($F=\infty$) bandwidth bound at strictly sub-grazing numerical aperture $0<\mathrm{NA}<1$ is claimed. No finite-$F$ lens-plus-propagation bandwidth bound, no mean-delay inequality, no proper-subset bandwidth bound, and no 3D vector Maxwell bound are claimed.

- **Vacuousness of grazing-angle matching (Proposition 1):** For every passive causal lossless non-air 2D periodic slab ($\varepsilon_r\not\equiv1$), grazing transmission vanishes except at isolated frequencies, while empty air fails $\|T-\alpha P_{RL}\|_{\rm op}\le\varepsilon<\sqrt\eta/2$ whenever $(R-1)k_c L\ge\pi$. The earlier all-angle Theorem 1 and full-angle 1D oblique comparison have been withdrawn.
- **Revised Theorem 1 ($\mathrm{NA}<1$, non-diffracting 2D periodic & 1D):** For a lossless, reciprocal, nonmagnetic scalar ($E_x$) slab of thickness $L$ with real bounded $\varepsilon_r(y,z,\omega)\in[\varepsilon_{\min},\varepsilon_{\max}]$ satisfying $\partial_\omega[\omega^2(\varepsilon_r-1)]\ge0$ and $\partial_\omega[\omega(\varepsilon_r-1)]\ge0$, periodic in $y$ with $W\le\lambda_2/(1+\mathrm{NA})$ (or 1D), matching $P_{RL}$ on $|\sin\theta|\le\mathrm{NA}<1$ with $0<\eta\le1$ and $\varepsilon<\sqrt\eta/2$, the 2D space-time delay-shift identity (Lemma 4) eliminates the free common amplitude $\alpha(\omega)$ identically and yields Eq. (16) of `solution.md`. In the thick-slab limit ($L/\lambda_c\to\infty$, any $\eta\in(0,1]$ and $\varepsilon<\sqrt\eta/2$), for 1D and deeply subwavelength 2D slabs ($W\le\lambda_2/(n_{\max}+\mathrm{NA})$) with $n_{\max}=2$, $n_{\min}=1$, $R=100$:
  - $\mathrm{NA}=0.5$: $b\le 0.019298$ ($b\le 0.050601$ at $W=0.60\lambda_c$),
  - $\mathrm{NA}=0.8$: $b\le 0.009482$.
- **Non-vacuousness (Section 6.2.1):** Six explicit lossless dielectric spaceplates ($\varepsilon_r\in[1,4]$)—three 1D coupled-cavity stacks (`1D-0` at $\mathrm{NA}=0.16,b=0.005$, `1D-A` at $R=103$, `1D-B`) and three genuinely 2D asymmetric subwavelength stacks (`2D-0` at $\mathrm{NA}=0.190,b=0.0075,W=0.605\lambda_c$, `2D-A` at $W=0.599\lambda_c$, `2D-B` at $W=0.400\lambda_c$)—satisfy all hypotheses of Theorem 1 on nonempty continuous bands, with finite nontrivial Theorem 1 cutoffs at the achieved parameters for `1D-B` ($b_{\max}=0.201962$) and `2D-B` ($b_{\max}=0.205622$) and full-stack $O(h^4)$ P2-FEM Bloch Helmholtz cross-checks on `2D-0` and `2D-A`. Moreover, `device_certificate.py` certifies `1D-0`, `1D-A`, and `1D-B` on the entire continuous band using exact 128-bit integer Taylor-model arithmetic (Python standard library only) and certifies both the Section 6.2 $R=100$ brackets and that Theorem 1 excludes $b\ge0.23$ (1D) and $b\ge0.235$ (2D box) on `1D-B`'s certified continuum parameters.

## Still open

- Combined finite-$F$ metalens-plus-spaceplate continuum bandwidth bounds.
- Diffracting multi-order periodic slabs ($W>\lambda_2/(1+\mathrm{NA})$) and proper mode subsets across Wood anomalies at $\eta<1$, $\varepsilon>0$.
- Finite isolated apertures, material loss in the operating band, and 3D vector Maxwell / single-polarization bounds.

## Files and reproduction

- `solution.md`: main text and tables.
- `phase_count.md`: proofs of Lemmas 2–4, Proposition 1, and Theorem 1.
- `exhibited_devices.py` / `exhibited_devices.json`: explicit 1D and 2D passive dielectric devices and Theorem 1 solver.
- `device_certificate.py` / `device_certificate.json`: standard-library 128-bit integer Taylor-model continuum certificate for `1D-0`, `1D-A`, `1D-B` and exact integer certification of Theorem 1 on `1D-B`.
- `theorem1_2_verify.py` / `theorem1_2_results.json` / `bounds_comparison.png`: scattering, space-time identity, grazing-vanishing, and comparison checks.
- `lens_test.md`, `lens_certificate.py`, `review_examples.py`, `review_examples.json`: finite-$F$ monochromatic test ($s_{\min}/s_{\max}<0.0056$) and Wood-anomaly spacing.
- `sdp_bound_1d.py`, `sdp_bound_2d.py`, `run_sdp_benchmarks.py`, `sdp_certify_check.py`, `sdp_benchmarks.json`, `sdp_certify_results.json`: finite-grid discrete SDP relaxation examples.
- `verify_revision.py`: standard-library verification of all stored results and tables.

Run from this directory:

```bash
python3 verify_revision.py
python3 device_certificate.py
python3 lens_certificate.py
```

To regenerate the analytical data, exhibited devices, and plot:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 exhibited_devices.py
python3 device_certificate.py
python3 theorem1_2_verify.py
python3 review_examples.py
python3 verify_revision.py
```
