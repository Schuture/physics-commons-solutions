# PC-009124 revision report

## Result and scope

The revised submission gives a partial answer for critical triangular site percolation on inner hexagonal approximations with controlled boundary error. The inverse uniformizing map must be Hölder on the closed disk for the stopped result, and the closed stopping ball of positive radius must lie in the domain. The estimate applies to the specified one-step target-component restart and to the auxiliary mid-edge walk. With $h=1/n=2\eta/\sqrt3$, the proposed coupling has failure probability $O(\eta^u)$ at uniform error $\eta^u$ modulo increasing reparametrizations, with $u=\lambda/10$ and $\lambda=\tfrac12\min\{\alpha^2/100,\alpha r_0/102400\}$. The positive driving exponent $r_0$ in Theorem 5.4 depends on the observable and crossing estimates.

The review identified a stopping-time error. Section 5.2 gives a one-step counterexample to the old splice and an explicit replacement. One standard Brownian motion is used through all blocks and bridges. The proof reconstructs the full conditional exploration law, including block durations. For $q=n^{-v}$, the simultaneous endpoint clock error is at most $3\sqrt{Tq}$ outside probability $396q$. Sections 5.3–5.4 compare to $6t$ by a deterministic-window Brownian modulus, first through a reset cutoff, then on the full fixed capacity interval.

The paper also gives a direct contour argument for the local observable, corrects the logarithmic Itô differential, and estimates the discrete excursion between two close target circles. The appendix supplies the boundary-arm and tip estimates. Part (3) uses the tip bound to compare one-step restarts with the mid-edge path. In particular the two discrete paths need not coincide.

## Reproduction

From the directory containing the original format checker and the replacement folder, run

    python3 check.py submission
    python3 -B submission/verify_radial_sle.py
    python3 -B submission/verify_exploration.py

These are sequential single-process checks. Python 3.10.19, NumPy 2.2.6 and SymPy 1.14.0 were used. The graph enumeration uses only the standard library. The algebra script fixes the Euler–Maruyama seed at 42. Run without Python optimization so assertions execute.

The checker returns “format ok” at L0 and does not grade mathematical validity. The algebra checks give zero radial BPZ and backward martingale drift residuals, clock coefficients $252+144=396$, mean exit times $9/5,0,2$, and the derivative grid exponent $1/54$. The graph check compares all 128 and 1,024 colorings of two domains, giving 88 and 520 distinct radial paths, 67 and 148 four-terminal prefix checks, 6 and 10 elementary contour identities, and 4 and 32 first-reset checks. The examples and the numerical diagnostics do not establish asymptotic estimates. Section 9 separates these checks from the argument.

## Sources and tools

The problem, posted issue, review and original submission were compared against the following sources. The links identify the texts used for the analytical inputs.

- [Binder and Richards, Power rate of convergence of discrete curves](https://arxiv.org/abs/2407.10243v3) gives Definitions 1.4–1.6, Lemmas 5.2, 5.12 and 7.1, Remark 5.13, Theorems 6.17 and 7.2, and the radial comparison in Appendix 7.
- [Werner, Lectures on two-dimensional critical percolation](https://arxiv.org/abs/0710.0856v3), §4.3, gives the boundary disconnection and restart description. [Jiang, Exploration processes and SLE6](https://arxiv.org/abs/1409.6834v2), Definition 1 and §3, gives the precise mid-edge and color rules.
- [Khristoforov and Smirnov, Percolation and O(1) loop model](https://arxiv.org/abs/2111.15612v1) supplies the loop representation, boundary pairing rule, exact contour identity, one-arm estimate and switching method.
- [Kemppainen and Smirnov, Random curves, scaling limits and Loewner evolutions](https://arxiv.org/abs/1212.6215v3), proof of Proposition 2.6, supplies the extremal-length argument.
- [Du, Gao, Li and Zhuang, Sharp asymptotics for arm probabilities in critical planar percolation](https://arxiv.org/abs/2205.15901v1), Remark 1.6(1), Lemma 2.3 and equations (1.4) and (1.6), and [Nolin, Near-critical percolation in two dimensions](https://arxiv.org/abs/0711.4948v1), Propositions 15–16, are used for the radial question, BK–Reimer and planar arm estimates.
- [Johansson Viklund, Convergence rates for loop-erased random walk and other Loewner curves](https://arxiv.org/abs/1205.5734v2), §3 and Lemma 3.4, gives the tip modulus and deterministic comparison.
- For comparison I consulted [Binder, Chayes and Lei on crossing rates](https://arxiv.org/abs/1210.1917v2) and [Duminil-Copin, Manolescu and Tassion on planar random clusters](https://arxiv.org/abs/2007.14707v2). The revised argument does not import a uniform moving-mark rate or a boundary arm exponent from these papers.

Tools used include web and arXiv PDF lookup, text extraction with pdftotext, Python with NumPy and SymPy, and [KaTeX](https://github.com/KaTeX/KaTeX/releases/tag/v0.16.22) for formula syntax checks.

## Remaining limitations

The argument does not settle the stated problem for arbitrary approximations, all cusp geometries, or stopping circles meeting the original boundary. There is no evaluated numerical exponent, loop-ensemble result or sharp planar one-arm asymptotic. The varying-domain geometry, observable estimates and boundary arm summation remain mathematical arguments for review. The programs provide consistency checks only.
