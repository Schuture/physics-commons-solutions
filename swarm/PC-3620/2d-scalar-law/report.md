# Report on two-dimensional scalar gaps

## Main result (proved, computer assisted)

The explicit lower construction in the submission gives
\[
     W_2(\delta)\ \ge\ 1.35\cdot10^{-4}\delta^{4/3},
               \qquad 0<\delta\le 10^{-17}.
\]
The lower constant improves to \(.0176\) at \(0<\delta\le e^{-18000}\) and to \(.033\) at \(0<\delta\le e^{-10^8}\). A separate proof gives the unrestricted upper bound
\(W_2(\delta)=O(\delta^{4/3})\).
Together these establish the predicted order in two dimensions. The upper proof is analytic and its implied constant is not specified numerically. The interval verifier for the lower proof uses integer arithmetic. The smallness range is chosen to leave room in several independent estimates. Combining the construction with the separable bound also gives \(W_2(\delta)\ge6.1\cdot10^{-12}\delta^{4/3}\) on the full interval \(0<\delta\le1/2\), as explained after Theorem 1 in the notes.

Read [NOTES.md](NOTES.md) first. There is a [brief guide](guide.md) to both arguments and a [typeset reading copy](Gaps.pdf) of the notes and all proof files. In the lower construction set \(\ell=\log(1/\delta)\). Take \(K=8.5\sqrt\ell,8\sqrt\ell,7.8\sqrt\ell,155,28,6.1,3.75\), respectively, on the seven intervals starting at \(17\log 10,56,76,900,1500,18000,10^8\) and ending just before the next start or continuing to infinity. Use the smallest integer \(N\equiv1\bmod4\) with \(N\ge(K/\delta)^{2/3}\). The square period in wavelengths has side \(10^6(N/\pi)^2\sqrt{\lambda_{\rm mid}}\) with \((1+\delta)^{-1/2}\le\sqrt{\lambda_{\rm mid}}\le(1-\delta)^{-1/2}\). The construction gives a gap containing energy 1 in the normalization of the notes. The optimal order of the period remains open.

* [polygon.md](polygon.md) proves a weighted spectral gap for all choices of fourth-root vertex phases on the rounded polygon. A direct choice by random phases already gives \(.0127\delta^{4/3}/\log^{2/3}(1/\delta)\) for \(0<\delta\le e^{-76}\), using \(K=7.8\sqrt\ell\) throughout. Its §6 gives the larger range \(0<\delta\le e^{-56}\) with coefficient .0098 and \(K=8\sqrt\ell\). In [annulus.md](annulus.md) a count at fixed chord midpoint and another by the nearer endpoint give the extension to \(10^{-20}\) with coefficient .009 and \(K=8.5\sqrt\ell\) on the additional range. In [range17.md](range17.md) a nearly isometric lift, changed energy weights, and a constant shift to the medium give the extension through \(10^{-17}\) with coefficient .0044 and the same formula for \(K\).
* [angle.md](angle.md) and [chord_certificate.md](chord_certificate.md) justify the two integer calculations. The hardest part is the interaction between chords that have no shared endpoint with the input label. Near the halfway direction the positive-energy estimate uses one vector in the central pair and two lists of outer coordinates. The certificate controls both gap edges with a common energy-dependent error allowance. The physical reduction must preserve the offset on primary terms and control the error on every other term.
* [bounded_product.md](bounded_product.md) and [triples.md](triples.md) remove the logarithm. Use the polygon directly for \(\ell<900\) and the product for \(\ell\ge900\). A product over disjoint blocks of consecutive vertices keeps the prescribed couplings at linear order and has a deterministic amplitude bound on the selected event. The odd-lag rule gives an independent sign on each block. At the smallest contrasts an average over product parameters lowers the peak amplitude. The proof estimates all extra degrees using a trace moment calculation, a rank bound, and a three-shift count on the circle.
* [universal.md](universal.md) gives the analytic preliminaries and a shorter proof up to two logarithms by comparison with first-order evolutions. [sharp.md](sharp.md), [gauge.md](gauge.md) and [interaction.md](interaction.md) remove the logarithms. The delicate steps are the change of angular mesh and the spectral overlap count near antipodes, (G13) and (I18)–(I19). The upper proof uses no numerical input.
* [disks.md](disks.md) gives the same order with equal areas of two materials and disjoint identical disks of fixed positive minimum radius and separation in wavelengths. Their centers solve a finite collection of Fourier moment equations.
* [multiple.md](multiple.md) opens distinct gaps about an arbitrary fixed finite list of positive energies in one medium. Each has width at least a list-dependent positive constant times \(\delta^{4/3}\). The proof separates effects at different radii, including the frequency ratio 2. The result holds for sufficiently small contrasts depending on the list, also for the two-material disk construction. I do not give an explicit threshold for this extension.
* [density.md](density.md) gives the asymptotic state count in shrinking windows larger than the gap scale and extends the width upper bound to all bounded measurable scalar media with the same contrast.
* [complexity.md](complexity.md) gives two necessary angular covering conditions. A gap at a fixed multiple of \(\delta^{4/3}\) needs \(\gtrsim\delta^{-2/3}\) Fourier coefficients, cell area \(\gtrsim\delta^{-2}\) in square wavelengths and period lengths \(\gtrsim\delta^{-2/3}\) in wavelengths. [sparse.md](sparse.md) uses independent sampling to get within powers of a logarithm of the joint width and mode count.
* A [shorter-period variant](warp.md) uses [stability on variable angular grids](warp_angular.md). It achieves the full width order with period side \(O(\delta^{-4/3+\epsilon})\) in wavelengths for some \(\epsilon>0\). It has no explicit threshold and can be skipped for the main result.
* [NOTES.md](NOTES.md) and [shell.md](shell.md) give additional results on separable media, Fourier complexity and gratings concentrated near the backscattering circle. For separable media, \(7\cdot10^{-4}\delta^2/\log(2/\delta)\le W_{\rm sep}(\delta)\le12000\delta^2\). The [separable period estimates](comb.md) give an example of this lower order with period \(O(\delta^{-2}\log(2/\delta))\) in wavelengths and show that each coordinate period must be at least of order \(\delta^{-2}\) for any gap.

## Reproduction

Run from the original project root.

~~~sh
python3 check.py submission
bash submission/reproduce.sh
python3 check.py submission
~~~

The format checker does not grade the proof. The two finite proofs can be run on their own.

~~~sh
mkdir -p .tmp
python3 submission/scripts/primary.py
g++ -std=c++17 -O3 submission/scripts/chords.cpp -o .tmp/chords
.tmp/chords
~~~

These two checks need Python 3 standard libraries and a compiler with 128-bit integers. On the development machine the C++ check took about three minutes in a single run. The same output was obtained using undefined-behavior instrumentation with `-O2 -fsanitize=undefined -fno-sanitize-recover=all`. The two proofs have all data in the source files. The separate Python cross-check `python3 submission/scripts/recheck.py` takes about nine minutes. It reads only proposed vectors and box data from `submission/output/witness.txt.gz` and recomputes the inequalities, with a different interval maximum algorithm and different rounding. The output is `submission/output/recheck.txt`. See §5 of [the certificate](chord_certificate.md) for regenerating the witness. The other scripts are numerical tests. Their stdout is under `submission/output/`. The optional development probes and their separate replay command are documented in `submission/scripts/exploratory/development/README.md`. They are not required for the theorem.

For the optional PDF run `python3 submission/scripts/typeset.py` from the root. It uses Tectonic 0.15.0 with its default TeX bundle (tlextras-2022.0r0), which can require a download for an empty cache. The cache, temporary TeX source and compilation logs stay under `.tmp/`. I used PDF text extraction and PyMuPDF to inspect the reading copy. The program's output is saved in `submission/output/typeset.txt`.

The environment used GNU g++ 11.4, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0 and SymPy 1.14.0. Python package versions may affect the last digits in the sampling scripts. No parallel cluster jobs or external computational services are needed.

## Sources and provenance

* The supplied task, heuristic note, seed summary, independent review, citation check and relevant parts of the seed attempts A through D informed the search. Seed B §5 Lemma F suggested the finite-gap construction in the separate separable result. Its needed statement is verified in the notes. Seeds A and D gave precedents for elementary separation, cutoff and angular averaging. The unrestricted upper proof draws on seed B §5b for directional evolution and seed C §1 Lemma 1 for the idea of a rank bound. No proof relies on a seed numerical result or an unverified quantitative seed theorem. The polygon lower bound needs no seed theorem.
* For the Fourier and spectral framework, K. Pankrashkin, [Spectral theory of differential operators, Oldenburg 2022](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), Theorem 1.37, Proposition 1.39, Proposition 2.7, Theorem 3.8, Corollary 3.17 and Theorem 4.13(i). The specific uses are given in §1.1 of the notes.
* For the separable finite-gap input, I. Binder, D. Damanik, M. Goldstein and M. Lukic, [Almost periodicity in time of solutions of the KdV equation, v1](https://arxiv.org/pdf/1509.07373v1), §2 and Proposition 4.2 with (1.13) and (4.2). An independent argument for the needed inclusion is included.
* I also read A. P. Veselov and S. P. Novikov, [Finite-zone, two-dimensional Schrödinger operators. Potential operators](https://homepage.mi-ras.ru/~snovikov/91.pdf), for background on a route not used in the proof. The heuristic references in the problem are motivation only. No result newer than 2026-12-24 is used.
* I used web search, opened PDFs and local PDF text extraction to check the numbered sources. I also searched for background on equal-gap spectra and nonlinear discrepancy. No theorem from those searches is required. Other tools were the shell, the compiler and the mathematical software listed above.

## Open points

The restricted separable bounds differ by a logarithm. Much better constants, shorter periods and a simpler hand proof of the additional-chord estimate would be useful. I have not investigated three-dimensional or Maxwell analogues of the full construction as claims of this submission.
