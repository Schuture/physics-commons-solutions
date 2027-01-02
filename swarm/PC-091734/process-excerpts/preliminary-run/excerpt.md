# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-31 23:27:44Z, end 2026-12-31 23:47:09Z (UTC; 0.32 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-31T23:29:32Z** (+0:01:48) **WEB** open https://arxiv.org/pdf/2611.15057

**2026-12-31T23:29:41Z** (+0:01:57) **CMD** (exit 0)

```
which pdftotext; echo "$TMPDIR"; cd .tmp; for item in 2611.15057 2609.35016 2501.07625 2203.05520 2611.21560 tn89-g1xz; do ( if [[ $item = tn* ]]; then url="https://harvest.aps.org/v2/journals/articles/10.1103/$item/fulltext"; else url="htt …
```
→
```
<path>
.tmp
200 2611.15057 524687
Syntax Warning: Mismatch between font type and embedded font file
200 2501.07625 3470948
200 2609.35016 4891383
Syntax Error (639): Unterminated string
[… 7 lines omitted …]
Syntax Error (639): Unterminated string
Syntax Error (641): End of file inside dictionary
Syntax Warning: Mismatch between font type and embedded font file
200 2203.05520 658056
200 2611.21560 3336447
Syntax Warning: Mismatch between font type and embedded font file
200 tn89-g1xz 853071
```

**2026-12-31T23:29:45Z** (+0:02:01) **WEB** search: "Grover-Heisenberg" sensing "continuous" qubit December 2026 memory broadband lower bound | "Grover-Heisenberg limit" ancilla "sensing" after:2026-11-10 | "quantum computing enhanced sensing" oscillating fields memory dimension lower bound ancillas December 2026 time tradeoff | "broadband" "sensing" single qubit continuous frequencies Grover Heisenberg arxiv 2612

**2026-12-31T23:29:53Z** (+0:02:09) **CMD** (exit 0)

```
cd .tmp; head -35 tn89-g1xz.txt; grep -nEi 'sensing|Grover' tn89-g1xz.txt|head -25; sed -n '92,237p' 2611.15057.txt
```
→
```
                                       PHYSICAL REVIEW X 16, 030501 (2026)
      Perspective
                                          Vast World of Quantum Advantage
                    Hsin-Yuan Huang ,1,2 Soonwon Choi ,3 Jarrod R. McClean ,2 and John Preskill                   1,4
                               1
                                California Institute of Technology, Pasadena, California 91125, USA
                                       2
[… 169 lines omitted …]
Research Scholar program. J.L. is supported in part by the NSF AI Institute for Foundations of
Machine Learning (IFML). H.Z. was supported by the Quantum@UW REU program, funded by
NSF Award No. CCF-2446908.
2    Technical overview
Our task is to distinguish the zero Hamiltonian from a signal Hsig (t) = B cos(ωt + ϕ)Z, given a set
of N candidate frequencies containing ω and a lower bound Bmin ≤ B. We are also given access
to evolution under the signal Hamiltonian, as well as the ability to apply “control” unitaries on
```

**2026-12-31T23:30:00Z** (+0:02:16) **WEB** open https://arxiv.org/pdf/2601.19816

**2026-12-31T23:30:06Z** (+0:02:22) **CMD** (exit 0)

```
cd .tmp; for item in 2601.19816 2612.25434 2609.07613; do (curl -fsSL --retry 1 --max-time 60 -o "$item.pdf" "https://arxiv.org/pdf/$item" && pdftotext -layout "$item.pdf" "$item.txt" 2>/dev/null ) & done; wait; grep -nEi 'Grover|oscillatin …
```
→
```
382:circuit-SAT, that admit Grover-like quadratic speedups          head [using only D log1þoð1Þ ðC=ϵÞ depth] [52,53].
591:tum technology. It might turn out that the most impactful       include Grover’s search [72] and quantum walks [73–75]
696:to sensing classical oscillating fields such as electromag-     from a quantum system necessarily disturbs it, leaving
699:quantum algorithms like Grover search [72] were not             mentally surpass classical limitations, as demonstrated by
1827:     Heisenberg limit in quantum metrology using quantum           [72] L. K. Grover, A fast quantum mechanical algorithm for
31:                                                          on quantum Fisher information, finite-lifetime quantum memory, or classical signal processing are
74:                                                                                                              Fisher information, using finite-lifetime quantum mem-
[… 231 lines omitted …]
                                                                                                                                 m=1                                  effective transmon/cQED model (open m markers)
                                                                                                                                 m=2                                  X 1 reference
                                                                                                                                 m=3                                  X 3/2 reference
                                                                                                                                 m=4                                  Analog fit (fixed exponent)                      26
                                                                                                                                 m=5                                  cQED fit (fixed exponent)
                                                                                                                                 truncated Floquet/Sambe check
                                                                                                                                                                                                                       25
```

**2026-12-31T23:30:15Z** (+0:02:31) **WEB** search: "broadband" "Grover-Heisenberg" memory "qubit" frequency ancilla lower bound -site:youtube.com | "quantum sensing" "Grover-Heisenberg" 2026 continuous band single qubit after:2026-11-15 | "ancilla-free" "broadband" sensing oscillating field Heisenberg memory requirement qubit

**2026-12-31T23:30:22Z** (+0:02:38) **MSG**

> Polloreno and Smith treat a continuously running tone with an auxiliary frequency bank. I’ll check how its dimension scales and whether their proof addresses the proposed lower bound.

**2026-12-31T23:30:39Z** (+0:02:55) **WEB** GitHub search issues: "Grover-Heisenberg" sensing

**2026-12-31T23:30:47Z** (+0:03:03) **WEB** GitHub search issues: "2611.15057" sensing

**2026-12-31T23:30:48Z** (+0:03:04) **WEB** GitHub search issues: "2501.07625" broadband

**2026-12-31T23:30:49Z** (+0:03:05) **WEB** GitHub search issues: "broadband" "sensing" "Grover" qubit

**2026-12-31T23:30:49Z** (+0:03:05) **WEB** GitHub search issues: "Grover-Heisenberg"

**2026-12-31T23:30:57Z** (+0:03:13) **WEB** search: "Grover-Heisenberg" "single qubit" continuous band lower bound memory qubit frequency sensing site:arxiv.org | "Broadband" "Grover-Heisenberg" "ancilla" autonomous "sensing" after:2026-11-14 | sensing "Grover-Heisenberg" continuous frequency optimal single qubit 2612 lower bound dimension time

**2026-12-31T23:31:57Z** (+0:04:13) **MSG**

> Allen et al.’s supplemental Theorem S4 already gives the reset step in S3 once the block bound is assumed. I’ve also found a possible argument for the harder case where measurements leave quantum memory intact. I’ll check it against rare measurement branches and the single running clock.

**2026-12-31T23:32:20Z** (+0:04:36) **WEB** open https://journals.aps.org/prapplied/abstract/10.1103/PhysRevApplied.19.014029

**2026-12-31T23:33:38Z** (+0:05:54) **WEB** GitHub search repositories: "Grover-Heisenberg"

**2026-12-31T23:33:38Z** (+0:05:54) **WEB** GitHub search repositories: "broadband AC sensing"

**2026-12-31T23:33:39Z** (+0:05:55) **WEB** GitHub search repositories: "2611.15057"

**2026-12-31T23:33:40Z** (+0:05:56) **WEB** GitHub search repositories: "quantum computing enhanced sensing"

**2026-12-31T23:33:40Z** (+0:05:56) **WEB** GitHub search: "Grover-Heisenberg"

**2026-12-31T23:33:40Z** (+0:05:56) **WEB** GitHub search: "broadband AC sensing"

**2026-12-31T23:33:42Z** (+0:05:58) **WEB** GitHub search: "2611.15057"

**2026-12-31T23:33:42Z** (+0:05:58) **WEB** GitHub search: "quantum computing enhanced sensing"

**2026-12-31T23:33:43Z** (+0:05:59) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 9 lines]
```
→
```
z0 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z1 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z2 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z3 200 465 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
z4 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z5 200 442 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
z6 429 43 b'{"message":"30 per 1 minute","status":429}\n'
he0 200 507293 b'<!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="view'
he1 200 17477 b'<!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="view'
he2 200 37876 b'<!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="view'
he3 200 353545 b'<!DOCTYPE html><html lang="en"><head><meta charSet="utf-8"/><meta name="view'
```

**2026-12-31T23:33:44Z** (+0:06:00) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 9 lines]
```
→
```
he3.src atching works9 worksOrderBest matchNewest firstShow1
[]
he2.src atching works2 worksOrderBest matchNewest firstShow1
[]
he1.src atching works0 worksOrderBest matchNewest firstShow1
[]
hex.src atching works0 worksOrderBest matchNewest firstShow1
[… 5 lines omitted …]
z0.src 30 per 1 minute []
z1.src 30 per 1 minute []
z2.src 30 per 1 minute []
z3.src 0 []
z4.src 30 per 1 minute []
z5.src 0 []
z6.src 30 per 1 minute []
```

**2026-12-31T23:33:49Z** (+0:06:05) **MSG**

> The argument now gives the proposed scaling for adaptive protocols on paper. It tracks each measurement history separately, so unlimited classical records don’t inflate the quantum dimension.

**2026-12-31T23:33:55Z** (+0:06:11) **WEB** open https://arxiv.org/abs/2612.44295

**2026-12-31T23:34:24Z** (+0:06:40) **WEB** search: "Grover-Heisenberg" "ancilla" sensing analog broadband Hilbert "quantum memory" "single" discrete lower bound control phase memory dimension | "simple broadband signal detection" frequency time memory qubit dimension Polloreno 2026 Grover Chen sensing lower bound after:2026-11-30 | "broadband AC sensing" "lower bound" continuous single-qubit "optimal" after:2026-11-14 -site:youtube.com

**2026-12-31T23:34:54Z** (+0:07:10) **CMD** (exit 0)

```
date; ls -l submission; grep -n -E 'Theorem [0-9]|spacing|∆ :=|∆ ≡' .tmp/2611.21560.txt |cut -c1-180 |head -32
```
→
```
Thu Dec 31 18:34:54 EST 2026
total 0
230:a signal with only one (or a constant number of) nonzero        scaling in Theorem 1 for all five problems, even in the
235:each task, we demand a high success probability, e.g.,          Theorem 2. For each of Detection (P1-P3), Search (P4)
244:tern (P2) captures nanoscale NMR experiments [20, 21],             Together with Theorem 1, this establishes the optimal
261:mal hardness of all problems. We use the standard asymp-        Theorem 3. Any quantum sensing algorithm without
266:Theorem 1. Any quantum sensing algorithm which solves                                T =Ω        .                  (4)
[… 20 lines omitted …]
1737:Theorem 7 (Periodic signal learning). There is a quantum-computing-enhanced sensing algorithm which solves
1963:Proof of Theorem 7. We prove inductively that, except on the failure events bounded below,
2069:Theorem 8 (Worst-case lower bound for P1–P3). Take equally spaced frequencies ωn = n∆, and choose an = 1/ N
2102:Proof of Theorem 8. Let
2176:Theorem 9 (Lower bounds for P3–P5). Let N ≥ 3, let the candidate frequencies satisfy Eq. (E10), and assume
2369:Theorem 10 (Lower bound for arbitrary separated frequencies). Let the candidate frequencies satisfy Eq. (E10), let
2458:Proof of Theorem 9. For P3 and P4, apply Theorem 10 with α = ϵ: solving these tasks requires, respectively, Detection
```

**2026-12-31T23:35:11Z** (+0:07:27) **CMD** (exit 0)

```
cd .tmp; date; python3 - [inline script, 5 lines]
[wrote file zretry.py, 7 lines]
python3 zretry.py
```
→
```
Thu Dec 31 18:34:43 EST 2026
he0 ['Adaptive sensing and the purchase threshold under minimax regret', 'When adaptive sensing changes minimax demand', 'Inverse spectra, slalom knots and optimal sensing on pendulum trees', 'Fluctuations of Poisson gra …
he2 ['Time-Varying Wave Absorption and Broadband Matching Obey Exact Universal Causal Limits', 'Causality and Passivity Cap Total Far-Field Thermal Radiation Below 4.39 Times the Bounding-Sphere B']
he3 ['Certified Multi-Cell Laguerre Local Optimality, Kernel-Checked Universal-Cover Rigidity, and Point-D', 'Inverse hyperfine spectroscopy of promethium', 'Finite reference designs for inverse Bloch spectroscopy', 'Bli …
h5 ['Pure-Kernel Lean 4 Certification of Bitcoin Quantum Circuits: Constructive In-Place SHA-256 Linear C', 'Fewer Gates, Worse Circuit: Coherent Phase Accumulation, Signed-Dwell Susceptibility, and Protected ', 'Formall …
z0 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z1 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z2 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z4 429 43 b'{"message":"30 per 1 minute","status":429}\n'
z6 200 442 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
```

**2026-12-31T23:35:52Z** (+0:08:08) **CMD** (exit 0)

```
[wrote file submission/certificate.md, 72 lines]
wc -c submission/certificate.md; date
```
→
```
6228 submission/certificate.md
Thu Dec 31 18:35:52 EST 2026
```

**2026-12-31T23:35:55Z** (+0:08:11) **MSG**

> The closest result I found gives the upper bound after batching. I’m writing out the converse, including where the factor of \(\sqrt D\) enters.

**2026-12-31T23:36:32Z** (+0:08:48) **CMD** (exit 0)

```
[appended to file submission/certificate.md, 68 lines]
wc -c submission/certificate.md; date
```
→
```
11962 submission/certificate.md
Thu Dec 31 18:36:32 EST 2026
```

**2026-12-31T23:37:13Z** (+0:09:29) **CMD** (exit 0)

```
[appended to file submission/certificate.md, 70 lines]
date; wc -wc submission/certificate.md
```
→
```
Thu Dec 31 18:37:13 EST 2026
 2658 18470 submission/certificate.md
```

**2026-12-31T23:37:25Z** (+0:09:41) **WEB** search: "How Much Quantum Memory Does a Broadband Magnetometer Need" | "time-memory tradeoff" "broadband" "quantum sensing" frequency dimension Grover | "quantum memory" "Grover-Heisenberg" qubit continuous-frequency lower bound dimension | "Grover-Heisenberg" "Dyadic" quantum estimation sensors | "broadband" "ancilla-free" "quantum sensing" AC "lower bound" single qubit detection frequencies

**2026-12-31T23:37:37Z** (+0:09:53) **MSG**

> I’ll check the pulse calculation and the adaptive identities numerically as a safeguard against algebra mistakes.

**2026-12-31T23:38:18Z** (+0:10:34) **CMD** (exit 0)

```
[wrote file submission/diagnostics.py, 144 lines]
OPENBLAS_NUM_THREADS=1 python3 submission/diagnostics.py; date
```
→
```
Worst residuals for (6), violation of (7), pairing in (10), final energy
[1.01361624e-15 0.00000000e+00 6.44483187e-17 3.88578059e-16]
Max signal probability on a null-impossible branch 0.028020629978427303
amplitude, detuning, scaled diagonal phase from (13), leakage
1 6 1.00929030 2.057e-05
1 -12 1.00226321 4.737e-12
1 20 1.00081045 2.2e-16
2 6 0.99435990 4.815e-06
2 -12 0.99856845 1.513e-10
2 20 0.99948309 1.314e-15
N = 1 max reflection error 8.71143435166033e-14
N = 6 max reflection error 1.1646239528317892e-13
Thu Dec 31 18:38:18 EST 2026
```

**2026-12-31T23:38:33Z** (+0:10:49) **MSG**

> The numerical checks passed, including a branch with zero probability under the null that the signal can populate.

**2026-12-31T23:38:45Z** (+0:11:01) **CMD** (exit 0)

```
date; cd .tmp; sed -n '940,956p' 2501.07625.txt|cut -c1-128; which xelatex; which lualatex; kpsewhich amsmath.sty; kpsewhich microtype.sty; kpsewhich titlesec.sty; kpsewhich libertine.sty; kpsewhich newtxtext.sty; kpsewhich tgheros.sty; kps …
ls -la |head -12
```
→
```
Thu Dec 31 18:38:45 EST 2026
                                                    1. Details of the Numerical Simulation
                                                 D. Numerical Simulation Results
                                                    1. Improvement Factor for Different nQ
                                                    2. Parameter Optimization
                                            VII. Grover-Heisenberg Limit
                                            VIII. Quantum Fisher Information Based Sensing Protocols
[… 15 lines omitted …]
-rw-r--r-- 1 3470948 Dec 31 18:29 2501.07625.pdf
-rw-r--r-- 1 1679697 Dec 31 18:29 2501.07625.txt
-rw-r--r-- 1 482848 Dec 31 18:30 2601.19816.pdf
-rw-r--r-- 1 92420 Dec 31 18:30 2601.19816.txt
-rw-r--r-- 1 4379968 Dec 31 18:30 2609.07613.pdf
-rw-r--r-- 1 57468 Dec 31 18:30 2609.07613.txt
-rw-r--r-- 1 4891383 Dec 31 18:29 2609.35016.pdf
```

**2026-12-31T23:38:48Z** (+0:11:04) **CMD** (exit 0)

```
pdflatex --version | head; tectonic --version; ls -l $(which pdflatex); ls -ld "$HOME"/.cache/Tectonic*; which kpsewhich; kpsewhich --version; ls -d "$CONDA_PREFIX"/share/{tex*,tect*}*; which typst; date
```
→
```
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
covered by the terms of both the pdfTeX copyright and
the Lesser GNU General Public License.
For more information about these matters, see the file
[… 8 lines omitted …]
Copyright 2023 Karl Berry & Olaf Weber.
License LGPLv2.1+: GNU Lesser GPL version 2.1 or later <https://gnu.org/licenses/lgpl.html>
This is free software: you are free to change and redistribute it.
There is NO WARRANTY, to the extent permitted by law.
ls: cannot access '<path>'<path>
: No such file or directory
Thu Dec 31 18:38:48 EST 2026
```

**2026-12-31T23:38:53Z** (+0:11:09) **CMD** (exit 0)

```
tectonic --help | head -70; ls -lh "$HOME"/.cache/Tectonic; find "$HOME/.cache/Tectonic" -iname "amsmath.sty" -o -iname "hyperref.sty" -o -iname "article.cls"|head; ls -lh "$CONDA_PREFIX"/share/texmf-dist/tex/latex/amsmath/amsmath.sty 2>/de …
```
→
```
Tectonic 0.15.0
Process a (La)TeX document
USAGE:
    tectonic [FLAGS] [OPTIONS] <input>
FLAGS:
    -h, --help                  Prints help information
    -k, --keep-intermediates    Keep the intermediate files generated during processing
[… 30 lines omitted …]
drwxr-xr-x 252 252 Dec 28 14:24 files
drwxr-xr-x   2 3 Mar 22  2026 formats
drwxr-xr-x   2 3 Mar 22  2026 indexes
drwxr-xr-x   2 3 Mar 22  2026 manifests
drwxr-xr-x   2 3 Mar 22  2026 redirects
drwxr-xr-x   2 3 Mar 22  2026 urls
Thu Dec 31 18:38:53 EST 2026
```

**2026-12-31T23:39:20Z** (+0:11:36) **PATCH** apply_patch: submission/certificate.md (update, +21/-3 lines)

**2026-12-31T23:39:31Z** (+0:11:47) **WEB** search: "Grover-Heisenberg" "sensing" | "broadband AC sensing" qubit ancilla memory dimension | "2611.15057" broadband lower bound | Grover Heisenberg continuous oscillatory field integrated sensitivity AC signal qubit memory lower bound analog

**2026-12-31T23:39:38Z** (+0:11:54) **WEB** open https://arxiv.org/pdf/2611.25572

**2026-12-31T23:39:54Z** (+0:12:10) **MSG**

> I checked another November preprint that advertises an advantage with one memory qubit. Its task fixes the frequency modes in advance. That distinction matters here because the proposed converse integrates over an entire frequency interval.

**2026-12-31T23:39:59Z** (+0:12:15) **WEB** search: "continuous frequency" "Kannan" OR "Venkatesh" "generalized Heisenberg limit" sensing algorithms December 2026 Cotler | "quantum sensing" "continuous band" "single qubit" field quantum algorithms detection "Grover" lower bound controlled sensor dimension 2026 | "2611.15057" "sensing frequencies" 2612. Grover-Heisenberg limit continuous field ancilla 2026 | "quantum computing enhanced sensing" time ancilla "frequency" December 2026 "lower bound" single qubit -site:arxiv.org

**2026-12-31T23:40:24Z** (+0:12:40) **CMD** (exit 0)

```
cd .tmp; python3 zretry.py;
```
→
```
z0 200 452 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
z1 200 455 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
z2 200 8636 b'{"hits": {"hits": [{"created": "2026-09-28T10:27:05.688679+00:00", "modified'
z4 200 467 b'{"hits": {"hits": [], "total": 0}, "aggregations": {"publication_date": {"bu'
```

**2026-12-31T23:40:27Z** (+0:12:43) **CMD** (exit 0)

```
cd .tmp; mkdir -p cache; cp -r "$HOME/.cache/Tectonic" cache/
[wrote file render.py, 41 lines]
[wrote file build.sh, 11 lines]
bash build.sh; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "certificate.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `certificate.pdf` (93.23 KiB)
note: Writing `certificate.log` (11.43 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
1 57 The memory cost of detecting a broadband tone / Let Vs,t and Us,t denote the signal and null isometries from s to t on these / at any instantaneous operations. Both obey composition and preserve ancestry / have orth …
2 57 cannot spread to another history’s descendants. This property is essential.  / The sum includes K = I for an internal I. Indeed ∆K = VR ∆L + ∆R UL and AK = / Subtract the two identities and iterate, using zero diffe …
3 64 3. Backward propagation controls feedback / ∥∆I0 v∥2 = −2 Re⟨uτ , ∆I0 v⟩.
4 58 Insert (6). In∑the contribution from AI0 , the null suﬀix cancels and the sa / Partition [M, 2M ] into at most ⌈M ⌉ intervals [M + k, M + k + 1], clipping  / endpoints to either neighbor. Separate even and odd k and …
5 70 indices. For each k use reference frequency νk = M + k − 1/2. If the signal  / g ds / θj = R        + O(|λ|−2 ).                                                   / λ
6 63 Indeed, take β = 0 and initial column (u, v) = (1, 0) at −∞. The equations a / outcome probabilities. A measurement on the two pure outputs has classical a / absolute overlap, by Cauchy–Schwarz on each effect. Thus  …
7 29 replaces ϕ by ϕ + ξsr and preserves the joint prior at a fixed node. With di
Thu Dec 31 18:40:27 EST 2026
```

**2026-12-31T23:40:33Z** (+0:12:49) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 2 lines]
head -65 out.txt; sed -n '162,221p' out.txt; date
```
→
```
<div>Analysis and simulation code for the paper's figures: extracting the finite-bandwidth</div>
<div>measurement cost of Grover-amplified cavity sensing from hardware data, calibrating the</div>
<div>qubit/cavity system (decoherence, dispersive shift, photon number), and the accompanying</div>
<div>theory simulations.</div>
</div>
QUANTUM SENSING     |   I42                                                                      TECHNICAL APPENDIX
[… 90 lines omitted …]
Subproblems.
  √                 For coherent controls, p ≤ ∥∆I0 v∥2 . Restoring dω = B dξ in (12) gives
C D B T log (2 + BT ) even at fixed phase. This proves S1 and also S2 for BT ≤ M , including
        2      2
                                  ∫ 2W
fractional cells. For BT > M use W p dω ≤ W . Section 4 already includes the reset trees in S3.
Thu Dec 31 18:40:33 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:40:58Z** (+0:13:14) **MSG**

> I also checked a December 30 Hexagon posting on memory limits. Its single-qubit guarantee allows unrestricted workspace during each call, which changes the resource being counted.

**2026-12-31T23:41:09Z** (+0:13:25) **PATCH** apply_patch: submission/certificate.md (update, +4/-2 lines)

**2026-12-31T23:41:11Z** (+0:13:27) **CMD** (exit 0)

```
cd .tmp; python3 - [inline script, 6 lines]
bash build.sh; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "certificate.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `certificate.pdf` (95.79 KiB)
note: Writing `certificate.log` (11.45 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 4 lines omitted …]
5 58 3. Backward propagation controls feedback
6 53 4. Return to one fixed initial state
7 65 II. An explicit upper bound on the same clock / n contribute to this entry. At each order the exponential has alternating fr / +1 or −1. In the product of n Gaussians the common mean of the n times is in / centered  …
8 18 Integrating that mean gives e−λ /(2n) . Taking absolute values on the remain
9 61 •   Write the first diagonal entry as |u(∞)|e−iθj . On the branch near zero,
10 37 III. An independent check of the conditional implication S3
Thu Dec 31 18:41:11 EST 2026
```

**2026-12-31T23:41:15Z** (+0:13:31) **CMD** (exit 0)

```
cd .tmp; sed -i 's/11pt/10pt/;s/0.92in/0.90in/g;s/top=0.90in,bottom=.92in/top=0.88in,bottom=.86in/' render.py; bash build.sh; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "certificate.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `certificate.log` (11.43 KiB)
note: Writing `certificate.pdf` (94.24 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
1 53 The memory cost of detecting a broadband tone
2 62 Let Vs,t and Us,t denote the signal and null isometries from s to t on these / and a null prefix.
3 57 3. Backward propagation controls feedback
4 53 4. Return to one fixed initial state
5 74 II. An explicit upper bound on the same clock
6 57 • Write the first diagonal entry as |u(∞)|e−iθj . On the branch near zero,
7 39 III. An independent check of the conditional implication S3
Thu Dec 31 18:41:15 EST 2026
```

**2026-12-31T23:41:21Z** (+0:13:37) **CMD** (exit 0)

```
cd .tmp; pdftoppm -r 96 -f 3 -l 3 -png -singlefile certificate.pdf p3; pdftoppm -r 96 -f 5 -l 5 -png -singlefile certificate.pdf p5; pdftoppm -r 96 -f 1 -l 1 -png -singlefile certificate.pdf p1; grep -E 'warning|[Oo]verfull|[Uu]nderfull' ce …
```
→
```
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
Thu Dec 31 18:41:21 EST 2026
```

**2026-12-31T23:41:21Z** (+0:13:37) **IMG** .tmp/p1.png

**2026-12-31T23:41:21Z** (+0:13:37) **IMG** .tmp/p3.png

**2026-12-31T23:41:21Z** (+0:13:37) **IMG** .tmp/p5.png

**2026-12-31T23:41:29Z** (+0:13:45) **CMD** (exit 0)

```
cd .tmp; cp certificate.pdf ../submission/; grep -n -i -E 'local|π pulses|π-pulse|non-commut|protocols|linearly|noncommut' 2203.05520.txt|cut -c1-160|head -25; sed -n '316,356p;677,700p' 2501.07625.txt |cut -c1-140; grep -nEi 'time.*frequen …
```
→
```
15:                                                        For many protocols, including those with small phase accumulation and those consisting of π-pulses,
21:                                                        we find the integrated quantum Fisher information scales linearly with T . We also find protocols
23:                                                        T , and prove that this scaling is asymptotically optimal. These protocols may allow the very
47:                                                                                                   (1)      of interest, namely weak fields and protocols con
68:                                           analysis in Eq. (7), we have omitted it for convenience          only π-pulses has an IQFI of 2πζ 2 T , where �
88:many dynamical decoupling protocols, the average (over               cause the QFI vanishes at high frequencies, it is possible,
89:the initial state) IQFI is at least linearly proportional            in principle, to establish a cutoff at which the IQFI is ap-
[… 101 lines omitted …]
211:unknown signal rather than being pre-programmed for a pre-                                                      Bosonic Grover dynamics and Fock-state amp
347:mum MI also requires calibrating the frequency range 𝑁. A              The present experiment isolates the frequency component
349:ward strategy is to sequentially scan all candidate frequencies,    is calibrated to realize the desired phase oracle. It should be
352:reaches the classical upper bound, as shown by the orange           ing an unknown signal amplitude [2, 9–11, 30, 32, 46–49].
365:calibrated device parameters. The remaining deviations may          oscillator architecture is hardware efficient and naturally re-
367:tonians and from applying vacuum-calibrated Bayesian cor-           response of the ancilla qubits. Beyond sensing, the demon-
Thu Dec 31 18:41:29 EST 2026
```

**2026-12-31T23:42:43Z** (+0:14:59) **WEB** search: "quantum computing enhanced sensing" continuous memory dimension qubit "time" broadband frequency detection weak tones limited register feedback | "quantum memory" "broadband sensing" "lower bound" qubit unknown frequency integrated Fisher dimension ancilla-free | "continuous-frequency" "Grover" quantum computing enhanced sensing known candidate list "quantum memory" tradeoff small memory dimension | "simple broadband signal detection" "memory" qubit AC sensing Grover-Heisenberg limit control frequency dimension

**2026-12-31T23:43:33Z** (+0:15:49) **CMD** (exit 0)

```
cd .tmp; date; python3 - [inline script, 13 lines]
grep -E 'v[1-9] \[quant-ph' 2501.07625.txt 2203.05520.txt 2611.25572.txt |cut -c1-120; grep 'AI\|generated\|GPT' 2612.25434.txt |head -8|cut -c1-120
```
→
```
Thu Dec 31 18:43:33 EST 2026
5003
11 2227 e10d580d2bf580df5033c8cc3e166e2dbc91d3b29baa76499b88c3bb5430bc89
12 2776 acc23749f91fa9eec553d0ffe06017fb2831e52845f2546ed1fb19ed6ab85bf9
239
2203.05520 d37b38415be11d3c08c2743cc08499e1ff59535c15425e9c11d28ff3195c16bf
2501.07625 6d4b495abb9fdf902fce67e75310dddb1cd0d26fbc9b9fcaa90c56c9cf9d7d98
[… 11 lines omitted …]
2501.07625.txt:arXiv:2501.07625v1 [quant-ph] 13 Jan 2025
2203.05520.txt:arXiv:2203.05520v2 [quant-ph] 3 Mar 2023
2611.25572.txt:arXiv:2611.25572v1 [quant-ph] 19 Nov 2026
                                                                The unitary Û [Ĥ][︁ is generated]︁ by Ĥ of Eq.
the lab frame is                                                               In the SDF frame, evolution is generated
Under NO, the phase oracle is the identity and the diffu-                           AI STATEMENT
onal to |s⟩ therefore confirms that a signal is present.            We used OpenAI’s 6 Astra and 6.1 Sol to help per
```

**2026-12-31T23:43:42Z** (+0:15:58) **CMD** (exit 0)

```
cd .tmp; for i in 2601.19816 2609.07613 2609.35016 2612.25434; do printf '%s\n' $i; grep -nEi 'OpenAI|copilot|language model|AI statement|chatGPT|claude|gemini|GPT-|Astra|[Aa]ssisted|[Aa]rtificial intelligence' $i.txt|head -12 |cut -c1-185; …
```
→
```
2601.19816
2609.07613
2609.35016
2612.25434
711:Under NO, the phase oracle is the identity and the diffu-                           AI STATEMENT
713:onal to |s⟩ therefore confirms that a signal is present.            We used OpenAI’s 6 Astra and 6.1 Sol to help per-
753:     and entanglement-assisted magnetometry, Phys. Rev.                  ducting qubit (2026), arXiv:2608.17400.
[… 8 lines omitted …]
719-                                                                                ACKNOWLEDGMENTS
720-                      (︁ √︁ )︁
721-where θG = arcsin 1/ Nf . For Nf ≥ 2, choosing r
24:arXiv:2611.14629v1 [hep-ph] 10 Nov 2026
25:arXiv:2611.14641v1 [hep-ph] 10 Nov 2026
1623:                                                                    Several versions of GPT-5.x/6.x, Opus-5.x, and Fable-
Thu Dec 31 18:43:42 EST 2026
```

**2026-12-31T23:44:07Z** (+0:16:23) **CMD** (exit 0)

```
date
[3 line(s) removed]
```
→
```
2026-11 2227 e10d580d2bf580df5033c8cc3e166e2dbc91d3b29baa76499b88c3bb5430bc89 match
2026-12 2776 acc23749f91fa9eec553d0ffe06017fb2831e52845f2546ed1fb19ed6ab85bf9 match
5003 records, 239 keyword hits
2611.15057 Sensing frequencies at the discrete Grover-Heisenberg limit using a single qubit
2611.21560 Optimal Quantum Sensing Algorithms for Discrete-Frequency Spectroscopy
2611.25572 Algorithmic Quantum Sensing
2611.14641 A Grover-Accelerated Search for Dark Matter
[… 7 lines omitted …]
2611.21560 Optimal Quantum Sensing Algorithms for Discrete-Frequency Spectroscopy
2611.25572 Algorithmic Quantum Sensing
2611.14641 A Grover-Accelerated Search for Dark Matter
2612.21355 Quantum Memory Fano: Many-Observable Lower Bounds for Quantum Property Estimation with Persistent Memory
2612.25434 Quantum-computing-enhanced displacement sensing
2612.44295 AC frequencies Sensing with Floquet Zero and $π$ Modes
Thu Dec 31 18:44:07 EST 2026
```

**2026-12-31T23:45:14Z** (+0:17:30) **MSG**

> A second download reproduced the arXiv title counts and fingerprints. I’ll now check the final document links and make sure both versions of the proof agree.

**2026-12-31T23:45:25Z** (+0:17:41) **IMG** .tmp/p2.png

**2026-12-31T23:45:25Z** (+0:17:41) **IMG** .tmp/p4.png

**2026-12-31T23:45:25Z** (+0:17:41) **IMG** .tmp/p6.png

**2026-12-31T23:45:25Z** (+0:17:41) **IMG** .tmp/p7.png

**2026-12-31T23:45:46Z** (+0:18:02) **PATCH** apply_patch: submission/review.md (update, +9/-2 lines)

**2026-12-31T23:45:46Z** (+0:18:02) **CMD** (exit 0)

```
python3 - [inline script, 4 lines]
date; cat submission/review.md |head -38
```
→
```
Thu Dec 31 18:45:46 EST 2026
# I42 | How Much Quantum Memory Does a Broadband Magnetometer Need?
The [proof in PDF](certificate.pdf) and [the same proof in Markdown](certificate.md) give, for $L=\log(2+M)$ and absolute constants independent of $D$,
$$
c\max\left\{\sqrt M,\frac{M}{\sqrt D\,L^2}\right\}
[… 11 lines omitted …]
For bounded $D$ a conventional single-spin sweep suffices. Part II of the certificate gives a separate elementary construction covering $D=1$ as well, with a looser logarithm.
[Allen et al., *Quantum Computing Enhanced Sensing*](https://arxiv.org/pdf/2501.07625), Theorems 1, 2, 4 and supplemental §§II, VII, IX, already obtained a continuous-band search and unrestricted lower bound matching up  …
**The prior gap was the converse for small persistent dimension**, even the general $D=1$ case. I did not locate that theorem in the external record. Other close results delimit the gap.
- [Chen, Coladangelo, Li and Zhang, v2, pp. 3–4 and Theorem 8.1](https://arxiv.org/pdf/2611.15057) handle a known finite list. Their separated-list lower bound applied to a $B$-spaced subset already gives $\Omega(\sqrt M …
- [Liu et al., v3 of 23 December, p. 8 and supplemental Theorems 4–5](https://arxiv.org/pdf/2611.21560) use known support. Minimum spacing enters their guarantees and search has a sparsity promise. Their processor separa …
- [Polloreno et al., Phys. Rev. Applied 19, 014029 (2023)](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=934530) integrate *local* amplitude Fisher information. Linear growth for sign pulses and possible quadrat …
[3 line(s) removed]
```

**2026-12-31T23:46:42Z** (+0:18:58) **MSG**

> I’ve checked all seven proof pages and the local links. The final report also gives a tighter upper bound from batching the November construction.

**2026-12-31T23:46:52Z** (+0:19:08) **CMD** (exit 0)

```
python3 - [inline script, 9 lines]
date
[2 line(s) removed]
```
→
```
Thu Dec 31 18:46:52 EST 2026
[1 line(s) removed]
```
