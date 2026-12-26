Verdict: sound

**Summary.** The law under review, \(W_3(\delta)\ge c\,\delta^2/\log\log(2/\delta)\) for all \(0<\delta\le1/2\), is proved by the material. Write \(d=\log(2/\delta)\). A short chain inside the material is enough: `NOTES.md` §§1–6 gives \(W_3\ge1.5\cdot10^{-6}\delta^2/d\) for every \(\delta\le1/2\); `ACTION.md` §§1–3 closes the orbits at period \(P=640n\); `PERIOD.md` §4 supplies the enclosing-interval bounds for the moved edges; `CLIP.md` §§2–9, in the "alternative without the comparison law" of its §9, gives \(W_3\ge9.2\cdot10^{-7}\delta^2/\log d\) for \(d\ge29500\). On \(\log4\le d\le29500\) the single-log bound already implies the double-log law, because \((\log d)/d\ge3.48\cdot10^{-4}\) there. Together these give a uniform constant \(c\ge5\cdot10^{-10}\). I re-derived every step of this chain and found no wrong or unjustified step. The much larger headline constant .000625 rests on a longer chain (`ARCS.md`, `UNIFORM.md`, `PARTNER.md`, `GROUPS.md`, `MOMENTUM.md`, `RICE.md`). I read parts of that chain and recomputed its threshold arithmetic, but did not verify it line by line. The law does not depend on it.

**First wrong or unjustified step.** None found in the chain above.

**Most delicate step.** `CLIP.md` §§4–5, (C9)–(C16): a bound for short Fourier integrals of \(q\) is closed on itself in \(L^p\), \(p=1000\log n\), and then turned into the bound \(L^{82}/\sqrt n\) on the phase derivative of \(q\) over a whole period. It cannot be tested numerically in its own regime (\(\log n\ge59000\)), so it stands on the written proof, which I re-derived.

## 1. The chain, step by step

From item 6 on, \(L=\log n\).

1. **Triple sums** (`NOTES.md` §1). With bands \([k/n,(k+1/4)/n]\), three energies sum to at least 1 or at most \(1-1/(4n)\). Correct.
2. **Finite-gap orbits** (§2). I re-derived (3), (6), \(y''=Wy\) for \(y=\sqrt{\prod\mu_j}\), \(A^2=-R(H)\), \(A^*=-A\), and \(\sigma(H)\subset\{R\ge0\}=S\). Correct.
3. **Abel map and concentration** (§§3–4). \(D\Psi=2e_n\), (7), the density (8), the cross ratio \(d^2/(d^2-r^2)\), the total variation bound, the influence sum \(.6315<2/3\), the coupling recursion with fixed point \(\kappa/(1-\kappa)\), and the tail (9). Correct.
4. **Single-log theorem** (§§5–6). Union bound, rounding of frequencies, localization, the offset (excluded with the positive solution), the tensor sum at one energy, and location of both gap ends. Correct for all \(\delta\le1/2\).
5. **Exact period** (`ACTION.md`). \(H_i=\omega_i/2\); the maximum principle (J5): if the areas \(I_i\) are fixed, no edge moves faster than \(\max|\dot H_i|\); the ODE closing the period; \(.00491/n<.005/n\) for \(P=640n\). Correct. The sign of \(w/v\) at the ends and the strict inward derivative at a positive maximum are the points that matter, and both hold.
6. **Event (C4) and (C5)**, with the enclosing-interval bounds of `PERIOD.md` §4 (influence sum .656, speed \(8.4n\), conditional range \(4.56/n\)). Conditional comparison on a block of roots, the reference mean zero by the contour argument, summation by parts for the products, conditionally independent fair signs for \(B\), and \(0\le\mathbb Eq=\mathbb EB^2\le L^{17}/n\). Correct. No independence of the roots is assumed.
7. **Gradient identity (C6)** and the bound \(\|\mathrm{diag}(k_i)H\|\le L^2\). Correct.
8. **System (C7)–(C8)**. Verified by substitution from \(f'''+4(k^2-q)f'-2q'f=0\); the scaling argument gives \(D_*\le3\sup|f|\). Correct.
9. **Closure (C9)–(C15)**. The bisection estimate (C11); (C12) from \(q=B'+B^2\); (C13), including the shortened first range that permits absorption when \(A\) is large; the resonant and nonresonant sums in (C14); the Gaussian interpolation (C15); the net; and \(\|A\|_p\le L^{45}\), where \(A\le n^2\) makes absorption legitimate. Correct.
10. **Global derivative (C16)**. Gram bound (C17), dyadic telescoping, covering of a period. Correct.
11. **Clipping (C18)–(C21)**. In the alternative, \(134^2/11>1601\) gives (C18a) from (C5) alone. One phase satisfies all tests since \(n^{100}10^{-p/2}\ll1\). The kernel, the vanishing low modes, \(|\widehat\Delta_j|\le L^{-700}/n\) and \(\|Q\|_\infty\le.33\delta\) are correct. This is where \(\log n\) becomes \(\log\log n\).
12. **Spectral comparison (C22)–(C26)**. Low energies: two narrow frequency windows and vanishing low modes of \(\Delta\). High energies: envelopes, translation shells and the partition of unity. The pairing is \(<.1/n\) against the required \(.8/n\). Correct.
13. **Gap** (`CLIP.md` §9). Distance \(.095/n\) from \(\Lambda\), \(|\rho-1|\le.99\delta/\Lambda\le\delta\), so \(|V|\le1\), and the medium is \(P\mathbb Z^3\)-periodic. Correct.

## 2. Issues found

| # | Where | Severity | Issue |
|---|---|---|---|
| 1 | `NOTES.md` main table, `ARCS.md` | cosmetic for the law | The constant .000625 leaves almost no slack at \(d=228\): \(4.805<4.9\), \(.2365<.2478\), \(.33178<.333\), \(37.7\log L\) against \(L/2\) with margin .18, final coefficient .0006255. My scan for \(d\ge228\) found no violation. A small slip in that chain would cost the constant, not the law. |
| 2 | `NOTES.md`, presentation | cosmetic | The reader is sent to the tightest and longest proof (`ARCS.md`). The short sufficient chain is only mentioned in §8 and at the end of `CLIP.md` §9. |
| 3 | `scripts/clip_stability.py` | cosmetic | No numerical test reaches the double-log regime. The 8-gap test shows an eigenvalue shift \(.0117/n\), above the proof's tolerance \(.005/n\). The material says so itself. It does not contradict the proof, which assumes \(d\ge29500\). |
| 4 | Literature | cosmetic (attribution) | The energy-grid idea also appears in a preprint dated on the freeze date, not cited in the material. See §5. |

No fatal or fixable issue was found.

Two consistency checks, neither a proof:

- Small potentials on a **fixed** lattice in dimension 3 are known to open no gap (Kuchment's survey, Theorem 6.1). There is no conflict: here the cell side grows like \(\delta^{-2}\log\log(2/\delta)\) as \(\delta\to0\).
- The width stays below the \(O(\delta^2)\) upper bound the material claims for additive media, and below the bound of order \(c^2\) up to a logarithm in Park's preprint (§5). I did not verify either upper bound.

## 3. What I rechecked, and how

My scripts and outputs are in `submission/review_scripts/`. They do not import the material's code.

- `finite_gap_check.py` (3, 5, 7 gaps). Closing the period at fixed areas gives integer phase advances (e.g. 22, 34, 44, 52, 58). For 3 and 5 gaps the Hill discriminant is 2 in modulus at every prescribed edge (to 4e-7), huge at mid-gap, and below 2 at random allowed energies up to 2. The inverse row norm in (J5) is .982, .986, .989 (claimed at most 1). Errors: (C6) below 1e-14, \(q=B'+B^2\) below 6e-7, (C7)–(C8) below 1.4e-4 with numerical derivatives.
- `invariant_law_mc.py` (8, 16, 24 gaps, 1500 samples each). \(\mathbb Eq\) and \(\mathbb EB^2\) agree within about one standard error (.0234±.0040 and .0244 for 16 gaps). The reference mean is zero within 1.6 standard errors. \(n\mathrm{Var}(q)\) is .36–.39; the exact large-\(n\) value from Park's formula (§5) is .389. The bound (9) exceeds 1 at the thresholds sampled, so this run does not test it; the next script does.
- `tail_test.py`. The two ingredients of (9), by quadrature. The change of a one-site conditional law when one other root moves is at most .66 of the bound \(\tanh(\tfrac14\log K_d)\) in 12000 random trials with 3, 6 and 10 gaps, extreme positions included. For 2–4 gaps the log exponential moment is at most .07 of the martingale bound, and at most .87 of the sharper bound (E6), at six tilts between -40 and 40.
- `phase_derivative_scaling.py` (6, 12, 24 gaps). The norm in (C16) times \(n/\sqrt X\), on length \(X=20n\), is .64–.85, growing slowly. This fits (C16) but proves nothing about large \(n\).
- `closure_inequalities.py`. Single inequalities of `CLIP.md` on random or small inputs: the bisection bound (C11) (ratio at most .06 of the bound), the Gram bound (C17) with the real frequencies (12.5 against 87 allowed), the kernel (norm 1.44, multiplier 1, 1, .5, 0 at .5, 1, 1.5, 2.5), the partition of unity, and (C15) (constant .7 against 20). The test of \(D_*\le3\sup|f|\) is satisfied trivially at this size (12 gaps).
- `closure_640.py`. Closing the period at the proof's own value \(P=640n\) with fixed areas, 2 to 7 gaps: the edges move by at most \(.0042/n\) in energy, against the allowed \(.005/n\).
- `adversarial_j5.py`. Search for a counterexample to (J5) on irregular gap systems (1 to 4 gaps, neighbouring gaps and bands differing in length by factors up to 80). None in 3242 systems; the largest inverse row norm was .99999 against the claimed 1. Another 204 systems were skipped because the numerical derivative was not reliable.
- `adversarial_block.py`. The comparison in `CLIP.md` §2.1 for blocks of 2 or 3 roots, 4 to 59 gaps, outside roots at extreme positions. In 4303 cases the log density ratio stays below .054 of the bound \(6(1+\log n)\), and the reference mean is zero to 3e-15.
- `interpolation_norm.py`. The matrix norm in (C6) for 7 to 400 gaps, on the regular grid and with perturbed edges: 1.44 to 1.54, nearly constant. The proof uses \(700(1+\log n)\).
- `closure_quantity.py`. The supremum in (C9), without the cutoff \(L^{-90}\), along two orbits each with 6, 12, 24 and 48 gaps: between 2.8 and 5.2, or 2.1 to 2.9 times \(\sqrt{\log n}\). The proof needs at most a power of \(\log n\). The sizes are far below its regime, so this supports the closure step but does not prove it.
- `spectral_shift_demo.py`. An illustration outside the proof's regime (12 gaps, period \(30n\), ends tapered, simple clipping with low modes kept). Clipping at .90, .75 and .60 of the peak moves levels below 1.1 by at most .004, .045 and .14 in units \(1/n\), about 3 to 4 times \(\max_j|\widehat\Delta_j|\). This is the mechanism of `CLIP.md` §§6–8, not a test of its constants.
- `constants_check.py`. The numerical conditions of the `CLIP.md` alternative at 818 values of \(d\) from 29500 to 1e300: no failure, \(\|Q\|_\infty/\delta\le.3166\).
- `single_log_constants.py`. The conditions of `NOTES.md` §§4–6 for \(d\) from \(\log4\) to \(10^6\), and (J6)–(J7) at \(P=640n\): no failure.
- `headline_arithmetic.py`. Threshold numbers of `ARCS.md` and the endpoint constants of the first table (see issue 1).
- `certificate_check.py`. Floating-point check of three certificates. For `layers80` it reproduces the certified gap (0.996758, 0.998333), contrast 0.490053 and width 0.00108552. For `layers112` and `layers400` it only confirms \(|\mathrm{trace}|>2\) at the listed edges.
- The material's scripts: 21 scripts behind the lower-bound notes, run as `python3 scripts/NAME.py` in a scratch copy: `torus_checks elementary_checks clip clip_stability frame slit_action period_tuning tuning_checks partner partner_bounds partner_stability arcs uniform tilt_momentum tilt pole energy_tilt energy_grid envelope rice rice_bounds`, plus `powers`. All exit 0 with output identical to the recorded files. Five of them ran under `python3 -I`; the others import sibling files, which `-I` blocks, so I ran those without it.
- The material's integer certificates, which the law does not use: `verify.py` in its compiled mode passed for `layers80`, `96`, `112`, `128`, `140`, `230` and `400`, with output identical to the recorded files. `layers400b` passed too, with identical output. `layers1152` was stopped unfinished after about 11 minutes. `layers704` and `layers1920` were not run.
- Cited theorems, opened at the source: Pankrashkin's 2022 notes, Proposition 2.7, Theorem 3.8, Proposition 3.16, Corollary 3.17 and Theorem 4.14 say what is claimed. Kuchment, arXiv:1510.00971v4, Theorem 5.5(6) is the Floquet description of the spectrum, and Binder–Damanik–Goldstein–Lukic, arXiv:1509.07373, Proposition 4.2 gives the flow and trace formulas; both are cited as context only.

## 4. What I did not check

- Line by line: `ARCS.md`, `UNIFORM.md`, `PARTNER.md`, `GROUPS.md`, `MOMENTUM.md`, `RICE.md`, `ENERGY.md`, `PERIOD.md` §§1–3 (read in part, no error noticed; in `ARCS.md` I re-derived only the second formula of (R3), (R5) and the constants in (R10)). So I do not certify the constants .000625, .0005, .0003 or .0027.
- Not read: `POLE`, `TILT`, `TRANSFORM`, `RAMP`, `SHORT`, `ASYMPTOTIC`, `ENVELOPE`, `DENSE`, `PACKED`, and all upper bounds and obstructions (`SEPARABLE`, `CAPACITY`, `CHANNELS`, `CROSSINGS`, `AVERAGING`, `TWOSCALE`, `NORMAL`, `DETUNING`, `RECURSION`, `PROFILE`, `DIRECTIONAL`, `LATTICE`, `CHIRP`, `TYPICAL`, `TRIPLE`, `WEIGHTED`).
- The .00929 single-log constant above contrast .106, which uses the integer certificates.

## 5. Does the claim already exist?

I found no earlier statement of this law on arXiv, Zenodo or GitHub (a handful of queries, not an exhaustive search). Closest items:

- H. Park, *Complete photonic band gap in silica glass*, [arXiv:2612.41370v1](https://arxiv.org/abs/2612.41370), dated 24 Dec 2026, the freeze date. Appendix B and Supplement XVII use the same idea: \(v(x)+v(y)+v(z)\) with \(v\) finite-gap and equidistant equal bands, giving a gap of about \(.157c^2\) in frequency. There \(c\) is the **rms** contrast, the potential is in general quasiperiodic ("not a crystal in the strict sense"), and the paper states that the largest value of \(v\) does not vanish as \(c\to0\). So it does not give a bound on \(W_3\), which needs a periodic medium and sup-norm contrast. Those two points are what the material adds. The idea of the grid itself should be credited or noted as concurrent.
- J. Wyrwas, Zenodo 25252695 (15 Dec 2026), and the GitHub repository `user8485720/maxwell-bethe-sommerfeld`: gaps at arbitrarily small contrast for Maxwell. From the abstract and the first part of the README, neither states a scalar width law.
