# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2026-12-31 23:27:39Z, end 2026-12-31 23:52:26Z (UTC; 0.41 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2026-12-31T23:28:31Z** (+0:00:52) **WEB** open https://arxiv.org/abs/2612.48408

**2026-12-31T23:28:36Z** (+0:00:57) **WEB** open https://arxiv.org/pdf/2612.48408

**2026-12-31T23:28:41Z** (+0:01:02) **CMD** (exit 0)

```
command -v pdftotext; command -v rg; for id in 2612.48408 2610.02166 2404.07231 2204.02923; do (curl --fail --silent --show-error --location --max-time 35 -o .tmp/$id.pdf "https://arxiv.org/pdf/$id" && pdftotext -layout .tmp/$id.pdf .tmp/$i …
```
→
```
<path>
<path>
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
total 4.0K
-rw-r--r-- 1 1.9M Dec 31 18:28 2204.02923.pdf
-rw-r--r-- 1 69K Dec 31 18:28 2204.02923.txt
-rw-r--r-- 1 680K Dec 31 18:28 2404.07231.pdf
-rw-r--r-- 1 256K Dec 31 18:28 2404.07231.txt
-rw-r--r-- 1 884K Dec 31 18:28 2610.02166.pdf
-rw-r--r-- 1 371K Dec 31 18:28 2610.02166.txt
-rw-r--r-- 1 518K Dec 31 18:28 2612.48408.pdf
-rw-r--r-- 1 73K Dec 31 18:28 2612.48408.txt
Thu Dec 31 18:28:41 EST 2026
```

**2026-12-31T23:28:48Z** (+0:01:09) **WEB** search: "quantum two-spin glass" "entanglement" volume law Mourrat energy | "quantum p-spin" "volume law" ground energy entanglement entropy qubits 2026 | "quantum spin glasses" "volume law" "low-energy" entanglement across cuts 2026 December | "volume law" "spin glass" every cut near ground state Gaussian Pauli December 2026 arxiv

**2026-12-31T23:29:05Z** (+0:01:26) **WEB** search: "quantum p-spin" "entanglement" near ground states Pauli 2026 | "entanglement entropy" "quantum spin glass" "volume law" SK qubits

**2026-12-31T23:29:05Z** (+0:01:26) **WEB** search: site:arxiv.org after:2026-10-31 "quantum spin glass" "entanglement" ground states volume | site:arxiv.org "quantum p-spin" "entanglement" lower bound after:2026-10-30 Pauli | site:arxiv.org/abs/2612 "spin glass" "volume law" ground states

**2026-12-31T23:29:13Z** (+0:01:34) **WEB** search: site:github.com "quantum p-spin" entanglement quantum states product energy lower bound | site:github.com "spin glass" "volume law" ground states Pauli | site:github.com "quantum two-spin glass" Mourrat OR "entanglement depth"

**2026-12-31T23:29:13Z** (+0:01:34) **WEB** search: "no low-energy" "volume law" entanglement balanced cuts NLTS low-entanglement states | "entanglement" "across every" "cut" low-energy states Hamiltonian expander entanglement lower bounds | "volume law" low-energy states Hamiltonian NLTS entropy lower bound balanced bipartitions random Pauli

**2026-12-31T23:29:18Z** (+0:01:39) **CMD** (exit 0)

```
date; rg -n 'AI\b|LLM|GPT|Claude|Codex|language model|assistan|Acknowle|Corollary 1.6|Theorem 1.2 |ordering|ordering of|Schmidt' .tmp/261*.txt | head -48; rg -in 'Rényi|Renyi|volume law|entropy|bipartition|longitudinal' .tmp/2204*.txt | hea …
```
→
```
Thu Dec 31 18:29:18 EST 2026
.tmp/2612.48408.txt:108:a reordering of the tensor factors, we can identify (C2 )⊗N with the tensor
.tmp/2612.48408.txt:130:Theorem 1.2 (products of entangled blocks). For all integers N ⩾ 2 and
.tmp/2612.48408.txt:137:appearing in Theorem 1.2 is at least 1 − 2N −2 , and it is exponentially close
.tmp/2612.48408.txt:205:   Statements analogous to Theorem 1.2 and Corollary 1.3 are obtained in [2,
.tmp/2612.48408.txt:211:Theorem 1.2 and Corollary 1.3 show that these two properties hold for much
.tmp/2612.48408.txt:325:5 respectively. Theorem 1.2 and Corollary 1.3 are proved in Section 6, which
[… 158 lines omitted …]
tN . Two points need to be addressed in order to turn this observation into a
proof.
   The first point is to show that the remainder R(t) is at most of order
t2 N . This is not immediate, since each site is affected by N − 1 rotations.
For instance, the second derivative in t of the energy of ψt is bounded by a
multiple of the operator norm of the Hamiltonian times the square of the
operator norm of the sum over i < j of Aij σi1 σj1 ; but these two operator
```

**2026-12-31T23:29:20Z** (+0:01:41) **MSG**

> I verified that Mourrat’s December preprint treats the same nine-Pauli model after rescaling. Its entanglement-depth theorem still allows two large, internally entangled halves. I’ll check whether other results close that gap and whether the proposed subproblems would suffice.

**2026-12-31T23:29:44Z** (+0:02:05) **WEB** search: "no low-energy" "volume law" entanglement balanced cuts NLTS low-entanglement states | "entanglement" "across every" "cut" low-energy states Hamiltonian expander entanglement lower bounds | "volume law" low-energy states Hamiltonian NLTS entropy lower bound balanced bipartitions random Pauli

**2026-12-31T23:29:50Z** (+0:02:11) **WEB** search: site:github.com "quantum p-spin" entanglement quantum states product energy lower bound | site:github.com "spin glass" "volume law" ground states Pauli | site:github.com "quantum two-spin glass" Mourrat OR "entanglement depth"

**2026-12-31T23:29:55Z** (+0:02:16) **WEB** search: "quantum p-spin" "ground" Pauli qubits spin glasses December 2026 product state bounds entanglement | "quantum spin glasses" "state preparation" lower bounds entanglement 2026 Kiani Pauli | "quantum spin glass" "volume-law entanglement" variational quantum sk ground state 2026

**2026-12-31T23:30:02Z** (+0:02:23) **WEB** open https://arxiv.org/abs/2609.20431

**2026-12-31T23:30:06Z** (+0:02:27) **WEB** search: "low-energy states" "volume law" entanglement Hamiltonian random lower bounds SYK balanced cut Schmidt rank | "low energy" "entanglement entropy" lower bounds Pauli Hamiltonians quantum spin glass volume law across all cuts | "Schmidt rank" "quantum spin glasses" ground energy entanglement entropy lower bound matrix product states 2026

**2026-12-31T23:30:17Z** (+0:02:38) **WEB** search: "volume law" "quantum spin glass" after:2026-10-31 entanglement "ground" quantum spin hamiltonian | "quantum two-spin glass" entanglement arxiv 2612.48408 new papers December theory | "volume law across every" "spin glass" OR "quantum" near-optimal bipartition entropy

**2026-12-31T23:30:31Z** (+0:02:52) **MSG**

> I found a way to bound the energy cost of removing entanglement across one cut using the entropy and the coupling matrix norm. I’ll verify the conditioning step carefully. If it holds, it resolves S3 and changes how the tree tensor network consequence should be pitched.

**2026-12-31T23:30:37Z** (+0:02:58) **CMD** (exit 1)

```
python3 - [inline script, 5 lines]
```
→
```
Traceback (most recent call last):
  File "<stdin>", line 3, in <module>
  File "<path>", line 366, in __init__
    raise FeatureNotFound(
bs4.exceptions.FeatureNotFound: Couldn't find a tree builder with the features you requested: lxml. Do you need to install a parser library?
```

**2026-12-31T23:30:47Z** (+0:03:08) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
```
→
```
earlier 2000 Quantum Physics Nov 2026 Skip to main content Search Submit Donate Log in Search arXiv Press Enter to search · Advanced search Quantum Physics Authors and titles for November 2026 Total of 2227 entries : 1-2 …
['https://arxiv.org/search', 'https://info.arxiv.org/about/donate.html', 'https://arxiv.org/search/advanced', '/list/quant-ph/2026-11?skip=2000&show=2000', '/list/quant-ph/2026-11?skip=0&show=1000', 'https://arxiv.org/se …
[1] arXiv:2611.00144 [ pdf , html , other ]
Title: Rényi-2 entanglement of purification of the symmetric Werner state Shokoufe Faraji Subjects: Quantum Physics (quant-ph)
later 2000 Quantum Physics Dec 2026 Skip to main content Search Submit Donate Log in Search arXiv Press Enter to search · Advanced search Quantum Physics Authors and titles for December 2026 Total of 2776 entries : 1-200 …
['https://arxiv.org/search', 'https://info.arxiv.org/about/donate.html', 'https://arxiv.org/search/advanced', '/list/quant-ph/2026-12?skip=2000&show=2000', '/list/quant-ph/2026-12?skip=0&show=1000', 'https://arxiv.org/se …
[1] arXiv:2612.00039 [ pdf , html , other ]
Title: Entropic uncertainty for three, four and five bases of the Brierley-Weigert-Bengtsson family in dimension four Stefano Scacchetti Comments: 31 pages, 3 figures, 4 tables Subjects: Quantum Physics (quant-ph) ; Math …
hex 0 Hexagon Skip to main content HEXAGON beta Submit Guidelines About Who we are Sign in Hexagon is a repository for the preservation, dissemination, study, and evaluation of research-level works in the mathematical sc …
['/about', '/search', '/search?advanced=1', '/search?advanced=1', '/search', '/api/v1']
```

**2026-12-31T23:31:13Z** (+0:03:34) **WEB** search: "volume law" "quantum spin glass" after:2026-10-31 entanglement "ground" quantum spin hamiltonian | "quantum two-spin glass" entanglement arxiv 2612.48408 new papers December theory | "volume law across every" "spin glass" OR "quantum" near-optimal bipartition entropy

**2026-12-31T23:31:23Z** (+0:03:44) **WEB** search: "product-state approximations" Hamiltonians low entanglement entropy cuts correlation rounding Brandao Harrow | "entanglement entropy" "product-state" approximation multipartite local Hamiltonian general correlation rounding quantum de finetti spin glasses spectral norm | mean field product state approximations bipartite low entropy Hamiltonians quantum correlation rounding spectral norm interaction matrix

**2026-12-31T23:31:26Z** (+0:03:47) **CMD** (exit 0)

```
[wrote file .tmp/more.py, 9 lines]
python3 .tmp/more.py
```
→
```
Thu Dec 31 18:31:18 EST 2026
https://arxiv.org/list/quant-ph/2026-11?show=2000 2000 of 2227 SHA256 of sorted IDs 778de5b94ab8a8e192b7fc2c238afe7cab065c9ca59eea1f15b74cfceb7ecdbc
https://arxiv.org/list/quant-ph/2026-11?skip=2000&show=2000 227 of 2227 SHA256 of sorted IDs 8e76ce658305cd9edad4b8eedf34cc2397ac7b5d39dddf76b08ce957c88d195d
https://arxiv.org/list/quant-ph/2026-12?show=2000 2000 of 2776 SHA256 of sorted IDs 9914b3851a3f80966cf1118158c0a488302609905568608fb55411433206c4f8
https://arxiv.org/list/quant-ph/2026-12?skip=2000&show=2000 776 of 2776 SHA256 of sorted IDs 2d4d74716428d5b093fe3d79e5990b08b598ab07a3c2631f305173be52d841eb
[6 line(s) removed]
```

**2026-12-31T23:31:37Z** (+0:03:58) **CMD** (exit 0)

```
sed -e 's/"//g;s/h{j}/u{j}/g;s/@/ /g' .tmp/more.py > .tmp/more2.py; python3 .tmp/more2.py;date
```
→
```
Thu Dec 31 18:31:37 EST 2026
[6 line(s) removed]
```

**2026-12-31T23:31:49Z** (+0:04:10) **CMD** (exit 0)

```
mkdir -p .tmp/list; mv .tmp/earlier.out .tmp/list/quant-ph-11-0.html; mv .tmp/later.out .tmp/list/quant-ph-12-0.html
[wrote file submission/scan.py, 41 lines]
python3 submission/scan.py > .tmp/list.txt; head -12 .tmp/list.txt
```
→
```
https://arxiv.org/list/quant-ph/2026-11?show=2000 2000 of 2227 SHA256 of sorted IDs 778de5b94ab8a8e192b7fc2c238afe7cab065c9ca59eea1f15b74cfceb7ecdbc
https://arxiv.org/list/quant-ph/2026-11?skip=2000&show=2000 227 of 2227 SHA256 of sorted IDs 8e76ce658305cd9edad4b8eedf34cc2397ac7b5d39dddf76b08ce957c88d195d
https://arxiv.org/list/quant-ph/2026-12?show=2000 2000 of 2776 SHA256 of sorted IDs 9914b3851a3f80966cf1118158c0a488302609905568608fb55411433206c4f8
https://arxiv.org/list/quant-ph/2026-12?skip=2000&show=2000 776 of 2776 SHA256 of sorted IDs 2d4d74716428d5b093fe3d79e5990b08b598ab07a3c2631f305173be52d841eb
https://arxiv.org/list/cond-mat.dis-nn/2026-11?show=2000 196 of 196 SHA256 of sorted IDs 1fa3016c2be4b6e026d0aae30c154a03f2c95723ba18dd81ddb0da06c0f5f9e5
https://arxiv.org/list/cond-mat.dis-nn/2026-12?show=2000 235 of 235 SHA256 of sorted IDs 92bfdd5d417abccb12b9b7626ab6dc9f850133bec689df0483e3293fcb12bf94
https://arxiv.org/list/math.PR/2026-11?show=2000 983 of 983 SHA256 of sorted IDs 7565f83c18122fd15caa4bc0ea38fd892a7a5c80995be4de10a4bf7884dd0d6a
https://arxiv.org/list/math.PR/2026-12?show=2000 1132 of 1132 SHA256 of sorted IDs 2326eee464f242ee780936a3c816611690a65113958fa98b6a5f17a3e2432ce5
https://arxiv.org/list/math-ph/2026-11?show=2000 1091 of 1091 SHA256 of sorted IDs 5a2885332d362fa49d2bbd327dd0bd469320df6013a1dbc543826e0b69540e2d
https://arxiv.org/list/math-ph/2026-12?show=2000 1279 of 1279 SHA256 of sorted IDs 1f3f12b610347bd833b4f75475024b92335e54f33a6c7ebbd524553457c7d3ab
https://arxiv.org/list/cond-mat.stat-mech/2026-11?show=2000 623 of 623 SHA256 of sorted IDs a15aca3e1a82fbd0e6c37b2acb2dc01271ec3d9b4a6b029f7abdf69c8e1bced1
https://arxiv.org/list/cond-mat.stat-mech/2026-12?show=2000 771 of 771 SHA256 of sorted IDs 6736ecd4f75e6f5804ddfe8463d03ee3c558e8a31255e53570c5c833a03cd9f1
```

**2026-12-31T23:31:50Z** (+0:04:11) **CMD** (exit 0)

```
date; tail -5 .tmp/list.txt; python3 - [inline script, 2 lines]
```
→
```
Thu Dec 31 18:31:50 EST 2026
2612.12874 Entangled by Geometry: From Random Quantum Circuits to Random Tensor Networks
2612.16862 Bath-induced locality in random projected entangled pair states: classical simulability, sampling, and the sign problem
2612.30208 Self-testing all two-qubit Pauli observables from fully nonlocal correlations, with applications to randomness and entanglement certification
2612.40655 Neural Network Prediction of Quantum Entanglement from Randomized Measurement Statistics
2612.43648 Scalable Generation of Spectrally Non-Trivial Graph Laplacian Hamiltonians with Polylogarithmic Pauli Decompositions
 100 hexagon: 2612.09605 v 2 math.MP — Mathematical Physics The Simple-Cubic Spin-1/2 Heisenberg Ferromagnet: From Bloch's Law to Dyson's Two-Magnon Scattering Factor in the Static Spin Stiffness Contributed by Kou Misak …
```

**2026-12-31T23:31:55Z** (+0:04:16) **CMD** (exit 0)

```
cp .tmp/list.txt submission/title_scan.txt; sed -n '15,93p' .tmp/list.txt; rg -n 'Gamm|Gamarn|spin glass|spin-glass|entropy|two-spin|volume law' .tmp/list.txt | tail -10
```
→
```
Unique IDs 10380
Additional matches 27 spin.{0,3}glass|sherrington|quantum.{0,10}spin model|[p2]-.?spin hamiltonian
2611.00710 Free energy of spherical vector spin glasses
2611.00747 Free energy of 2-spin spherical vector spin glasses
2611.03587 Synchronization of Enriched Spin Glasses
2611.04078 Glauber dynamics of the Sherrington--Kirkpatrick spin-glass model: a dynamical cavity method
2611.05446 A Fully Polynomial Approximation Algorithm for the Sherrington-Kirkpatrick Model
[… 49 lines omitted …]
33:2612.20820 Phase transitions from holography to spin glass via a spontaneous symmetry breaking in $d$-commuting SYK model
35:2612.23434 Marginal all the way down to equilibrium: full replica symmetry breaking among excited metastable states in the landscape of the Sherrington-Kirkpatrick spin glass
36:2612.24240 Interpolation is all you need: mean-field spin-glasses beyond convexity
37:2612.29433 Imaging spin-glass formation one flip at a time
40:2612.43423 Phase transitions in 1D spin glass models with power law interactions with and without a random field
42:2612.47081 Replica symmetry breaking in long-range spin glasses: the Dyson hierarchical model and the one-dimensional ring, with and without a random field
43:2612.48408 Extensive entanglement depth in the quantum two-spin glass
```

**2026-12-31T23:32:00Z** (+0:04:21) **WEB** open https://arxiv.org/abs/2611.26430

**2026-12-31T23:32:06Z** (+0:04:27) **CMD** (exit 0)

```
for id in 2611.26430 2609.20431 2607.14384 1310.0017; do (curl --fail --silent --show-error --location --max-time 30 -o .tmp/$id.pdf "https://arxiv.org/pdf/$id" && pdftotext -layout .tmp/$id.pdf .tmp/$id.txt) & done; wait; head -30 .tmp/261 …
```
→
```
Syntax Warning: Mismatch between font type and embedded font file
Syntax Warning: Mismatch between font type and embedded font file
                                                 Tunable Ground-State Entanglement in Fully Connected Quantum Systems:
                                                                From Logarithmic to Volume-Law Scaling
                                                                                                Donghoon Kim∗
                                                                       Analytical Quantum Complexity RIKEN Hakubi Research Team,
                                                                 RIKEN Center for Quantum Computing (RQC), Wako, Saitama 351-0198, Japan
[… 26 lines omitted …]
926:site terms and pairwise interactions of strength O(n−κ )        and JP26H02015. The authors used OpenAI’s GPT-
959: [9] L. Masanes, Area law for the entropy of low-energy         [21] I. Arad, Z. Landau, U. Vazirani, and T. Vidick, Rigor-
960:     states, Phys. Rev. A 80, 052104 (2009).                         ous RG algorithms and area laws for low energy eigen-
977:     teracting systems, and symmetry-enforced long-range         [48] E. H. Lieb and M. B. Ruskai, Proof of the strong subad-
1201:Consequently,                                                                    Entropy Upper Bound
1624:                                                                  the entropy lower bound in Theorem 1.
Thu Dec 31 18:32:06 EST 2026
```

**2026-12-31T23:32:10Z** (+0:04:31) **MSG**

> The November and December arXiv scan covered 10,380 distinct listings across six categories. That paper proves a volume law at the same coupling scale for a designed bipartite Hamiltonian. I’ll check how far its proof reaches toward the random model.

**2026-12-31T23:32:14Z** (+0:04:35) **WEB** search: "product-state approximations" Hamiltonians low entanglement entropy cuts correlation rounding Brandao Harrow | "entanglement entropy" "product-state" approximation multipartite local Hamiltonian general correlation rounding quantum de finetti spin glasses spectral norm | mean field product state approximations bipartite low entropy Hamiltonians quantum correlation rounding spectral norm interaction matrix

**2026-12-31T23:32:24Z** (+0:04:45) **WEB** open https://link.springer.com/article/10.1007/s00220-025-05412-4

**2026-12-31T23:32:56Z** (+0:05:17) **WEB** search: "volume-law" "spin" "glass" "entanglement entropy" "ground" site:journals.aps.org all-to-all spin glass Sachdev Ye volume law across subsystems | site:link.springer.com "quantum spin glass" "volume law" product states entropy ground | site:nature.com "spin glass" entanglement volume law near-ground ansatz Gaussian couplings

**2026-12-31T23:33:29Z** (+0:05:50) **WEB** search: "entanglement" "Parisi" quantum spin glass entanglement low energy Pauli "volume law" entropy product states qubits | "entanglement" "quantum p-spin" volume law ground energy state product entropic complexity tensor networks random Gaussian Hamiltonians

**2026-12-31T23:33:32Z** (+0:05:53) **MSG**

> I now have a candidate argument for the harder step too. It uses a finite list of states chosen from the internal couplings before exposing the crossing bonds.

**2026-12-31T23:33:34Z** (+0:05:55) **CMD** (exit 0)

```
date; ls -la submission; git status --short
```
→
```
Thu Dec 31 18:33:34 EST 2026
total 36
drwxr-xr-x 2 4 Dec 31 18:31 .
drwxr-xr-x 7 9 Dec 31 18:27 ..
-rw-r--r-- 1 2260 Dec 31 18:31 scan.py
-rw-r--r-- 1 7091 Dec 31 18:31 title_scan.txt
?? submission/
[1 line(s) removed]
```

**2026-12-31T23:33:42Z** (+0:06:03) **WEB** search: "quantum spin glass" "bond dimension" lower bounds tree tensor network exponential entropy cuts 2026 | "quantum spin glass" close to the ground-state energy entanglement entropy "entanglement depth" 2026 "Pauli" | "quantum p-spin" "matrix product" lower bounds energy entanglement depth 2026 Mourrat December

**2026-12-31T23:33:47Z** (+0:06:08) **WEB** open https://par.nsf.gov/servlets/purl/10429888

**2026-12-31T23:34:55Z** (+0:07:16) **WEB** search: quantum mutual information data processing inequality measuring local measurements pure state Holevo bound lecture notes classical mutual information local measurements von Neumann entropy data processing Watrous theorem | Holevo bound inequality classical mutual information local measurement entropy lecture notes Preskill chapter 10  quantum information

**2026-12-31T23:35:01Z** (+0:07:22) **WEB** find in page https://arxiv.org/pdf/1604.07450: Holevo bound

**2026-12-31T23:35:07Z** (+0:07:28) **CMD** (exit 0)

```
[appended to file progress.md, 2 lines]
date
```
→
```
Thu Dec 31 18:35:07 EST 2026
```

**2026-12-31T23:35:10Z** (+0:07:31) **MSG**

> The key estimate now gives a failure probability of order \(\exp(-cN^2)\) for each candidate, enough to cover exponentially many states and cuts. I’ll write out the argument as a separate proof file and check the two places most prone to error, the dependence on the couplings and the energy change beyond first order.

**2026-12-31T23:36:08Z** (+0:08:29) **CMD** (exit 0)

```
[wrote file submission/proof.md, 84 lines]
# Keep the entropy symbol unambiguous
sed -i 's/S_2\^{\\rm bits}(\\psi_A)/S(\\psi_A)/g' submission/proof.md
wc -l submission/proof.md; head -27 submission/proof.md; date
```
→
```
84 submission/proof.md
# A cut entropy bound for the Gaussian two-spin Hamiltonian
**Status.** This is a proposed proof derived during the review. It is supplied for independent checking. It is separate from the prior-art findings. The argument uses the rotation idea in [Mourrat, §§2–5](https://arxiv.o …
## Statement and strategy
Write \(n=N\). Let \(J\) be the real symmetric \(3n\times3n\) matrix with zero on-site blocks and independent \(N(0,1/n)\) entries in the blocks strictly above the block diagonal. Its indices are site-axis pairs. Set
\[
 H(M)=\tfrac12\sum_{p,q} M_{pq}\sigma_p\sigma_q
[… 5 lines omitted …]
 e(t)-E(t)\ge gn,\qquad
 \langle H(M(t))\rangle_\psi\le E(t)+\delta n
 \quad\Longrightarrow\quad S(\psi_A)\ge sn
\]
for every unit vector \(\psi\). In this file we write \(S(\psi_A)=-\mathrm{Tr}\,\rho_A\log_2\rho_A\) for the entropy in the display, always von Neumann entropy. At \(t=1\) the Hamiltonian is exactly the one in I38.
The main ingredient is a way to lower the energy of an internally entangled product. There are two ways a side can supply the required response. A local spin with nonzero polarization responds to a transverse rotation. I …
Thu Dec 31 18:36:08 EST 2026
```

**2026-12-31T23:36:11Z** (+0:08:32) **MSG**

> The proof now covers the case where a side has nearly zero local magnetization. That case defeats a simple rotation of individual spins. The alternative uses correlations within the side to control the rotation, so it can still change the energy to first order.

**2026-12-31T23:37:06Z** (+0:09:27) **CMD** (exit 0)

```
[appended to file submission/proof.md, 86 lines]
date; wc -c submission/proof.md
```
→
```
Thu Dec 31 18:37:06 EST 2026
15892 submission/proof.md
```

**2026-12-31T23:37:09Z** (+0:09:30) **MSG**

> I’ve checked the probability argument for a fixed candidate. The proof reserves independent crossing coefficients, and a fourth-moment bound controls the energy change under the rotation. I’ll now connect that estimate to the entropy statement and check that both the state and the cut can be chosen after seeing the disorder.

**2026-12-31T23:37:47Z** (+0:10:08) **CMD** (exit 0)

```
[appended to file submission/proof.md, 54 lines]
date; wc -c submission/proof.md
```
→
```
Thu Dec 31 18:37:47 EST 2026
21498 submission/proof.md
```

**2026-12-31T23:38:14Z** (+0:10:35) **WEB** search: "entanglement entropy" "product states" "Pauli" all-to-all Hamiltonians extensive entanglement proofs Hamiltonians bipartition low energy two local Hamiltonians volume law ground states lower bounds qubits spin glass random "volume-law" | "volume law" low-energy states all cuts ground states spin glasses tensor networks bipartitions entanglement bound random Hamiltonian all-to-all Pauli quantum chaotic extensive Haar | "quantum spin glass" bipartition entanglement entropy qubits "spin-SYK" ground state random anisotropic model

**2026-12-31T23:38:56Z** (+0:11:17) **MSG**

> The written proof reaches the full statement, including all values of the interpolation parameter in S2. I’m running independent small-system checks of the commutator identity and ground-state entropies.

**2026-12-31T23:39:07Z** (+0:11:28) **CMD** (exit 0)

```
[wrote file submission/sanity.py, 128 lines]
python3 submission/sanity.py > .tmp/sanity.txt; cat .tmp/sanity.txt; date
```
→
```
Rotations, 24 examples. Maximum errors in (8) and the full derivative, then maximum fraction of the quadratic bound used
1.776e-15 5.666e-09 0.05577
N samples cuts median_min_S_over_N min max max_residual
6 6 25 0.201701 0.176359 0.238595 3.44e-11
8 6 91 0.198306 0.180511 0.216564 6.95e-11
10 6 336 0.178128 0.155450 0.188997 7.11e-11
12 6 1749 0.163217 0.145584 0.200580 1.97e-10
Thu Dec 31 18:39:07 EST 2026
```

**2026-12-31T23:39:53Z** (+0:12:14) **CMD** (exit 0)

```
date; cat .tmp/sanity.txt; python3 - [inline script, 5 lines]
```
→
```
Thu Dec 31 18:39:53 EST 2026
Rotations, 24 examples. Maximum errors in (8) and the full derivative, then maximum fraction of the quadratic bound used
1.776e-15 5.666e-09 0.05577
N samples cuts median_min_S_over_N min max max_residual
6 6 25 0.201701 0.176359 0.238595 3.44e-11
8 6 91 0.198306 0.180511 0.216564 6.95e-11
10 6 336 0.178128 0.155450 0.188997 7.11e-11
12 6 1749 0.163217 0.145584 0.200580 1.97e-10
0.0005670115145331431 1.5024414703443153e-27 10000.0 6000.0 5.008138234481051e-34 6.260172793101314e-35 1.632906808311913e-73 4.082267020779782e-74 2.041133510389891e-74 1.3393085758776455e-306
```

**2026-12-31T23:39:57Z** (+0:12:18) **MSG**

> The commutator formula agreed with direct matrix calculations to about \(2\times10^{-15}\) in 24 tests. Across six fresh samples at each size, the median minimum ground-state entropy per spin fell from 0.202 bits at \(N=6\) to 0.163 at \(N=12\). The finite-size trend alone can’t establish a positive limit.

**2026-12-31T23:40:02Z** (+0:12:23) **WEB** open https://arxiv.org/abs/2606.18339

**2026-12-31T23:40:37Z** (+0:12:58) **CMD** (exit 0)

```
date; cat .tmp/query2.log | head -10; python3 - [inline script, 5 lines]
python3 submission/scan.py > submission/title_scan.txt; grep '^Additional' submission/title_scan.txt; diff .tmp/list.txt submission/title_scan.txt | head -50
```
→
```
Thu Dec 31 18:40:36 EST 2026
{"status": 400, "message": "A validation error occurred.", "errors": [{"field": "size", "messages": ["Page size cannot be greater than 25. Please use authenticated requests to increase the limit to 100."]}]}
Additional matches 35 spin.{0,3}glass|sherrington|quantum.{0,10}spin model|[p2]-.?spin (hamiltonian|model)|spin.syk|quantum.{0,8}glass|quantum.{0,9}spin (system|ensemble)s?
Additional matches 9 volume.{0,3}law|low.energy.{0,28}entangl|entangl.{0,28}low.energy|entanglement depth|balanced (cut|bipartition)|schmidt rank|bond dimension|NLTS|state preparation complexity|ground.state entanglement …
Additional matches 14 (random|disorder|all.to.all|pauli|mean.field|dense).{0,38}(hamiltonian|entangl)|(entangl|hamiltonian).{0,38}(random|disorder|all.to.all|pauli|mean.field|dense)
16c16
[… 17 lines omitted …]
40a48
> 2612.44656 On the Regularity of Transported Interactions in Quantum Lattice Spin Systems
44c52,53
< Additional matches 8 volume.{0,3}law|low.energy.{0,28}entangl|entangl.{0,28}low.energy|entanglement depth|balanced (cut|bipartition)|schmidt rank|bond dimension|NLTS
---
> Additional matches 9 volume.{0,3}law|low.energy.{0,28}entangl|entangl.{0,28}low.energy|entanglement depth|balanced (cut|bipartition)|schmidt rank|bond dimension|NLTS|state preparation complexity|ground.state entangleme …
> 2611.22621 Entanglement Lower Bounds for Symmetric Quantum Circuits
[1 line(s) removed]
```

**2026-12-31T23:41:05Z** (+0:13:26) **WEB** GitHub search: "quantum two-spin glass"

**2026-12-31T23:41:26Z** (+0:13:47) **WEB** GitHub search: "2612.48408"

**2026-12-31T23:41:27Z** (+0:13:48) **WEB** GitHub search: "quantum two-spin glass" "entropy"

**2026-12-31T23:41:28Z** (+0:13:49) **WEB** GitHub search: "quantum p-spin" "volume law"

**2026-12-31T23:41:31Z** (+0:13:52) **MSG**

> A GitHub code search found a same-day AI-assisted manuscript citing Mourrat. I opened its source. It claims a sharper gate count for beating site products, which leaves the near-ground entropy question untouched. I’m recording the search queries and exclusions so the priority assessment can be checked.

**2026-12-31T23:41:34Z** (+0:13:55) **WEB** open https://arxiv.org/abs/2611.03207

**2026-12-31T23:41:39Z** (+0:14:00) **WEB** search: "SYK" "entanglement entropy" "lower bound" low-energy states bipartitions entanglement proof all-to-all Hamiltonians rigorous SYK 2026 spin Pauli | "strongly interacting" "volume law" "SYK" entropy bound proof rigorous quantum spin glass ground energy eigenstates bipartite tensor network 2026 | "entanglement" "spin SYK" random Pauli operators 2-local volume law lower bound proof ground states

**2026-12-31T23:41:45Z** (+0:14:06) **WEB** search: "Pauli" "spin glass" "entanglement entropy" noncommuting random all-to-all quantum Heisenberg XYZ SK state ground states spin glass Sherrington entanglement distribution | "entanglement" "quantum Heisenberg spin glass" infinite-range ground state entropy entanglement bonds 2026 | bipartite entanglement entropy volume law quantum SK quantum Sherrington Kirkpatrick all-to-all ground state volume law proof

**2026-12-31T23:41:59Z** (+0:14:20) **CMD** (exit 0)

```
date; mkdir -p .tmp/tex; export TEXMFVAR="$PWD/.tmp/tex" TEXMFCACHE="$PWD/.tmp/tex" TEXMFCONFIG="$PWD/.tmp/tex"; for name in pdflatex.fmt article.cls amsmath.sty geometry.sty hyperref.sty newtxmath.sty lmodern.sty microtype.sty; do kpsewhic …
```
→
```
Thu Dec 31 18:41:59 EST 2026
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
total 0
```

**2026-12-31T23:42:03Z** (+0:14:24) **CMD** (exit 0)

```
ls -al "$HOME/.cache/tectonic" "$HOME/.local/share/Tectonic" "$HOME/.local/share/tectonic" 2>/dev/null | head -40; ls /usr/share/texlive /usr/share/texmf* 2>/dev/null; tectonic --help | head -60; kpsewhich --var-value=TEXMFROOT; du -sh "$HO …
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
[… 24 lines omitted …]
    -w, --web-bundle <url>              Use this URL to find resource files instead of the default
        --color <when>                  Enable/disable colorful log output [default: auto]  [possible values: always,
                                        auto, never]
ARGS:
    <input>    The file to process, or "-" to process the standard input stream
<path>
Thu Dec 31 18:42:03 EST 2026
```

**2026-12-31T23:42:26Z** (+0:14:47) **CMD** (exit 0)

```
command -v chromium; command -v wkhtmltopdf; command -v node; command -v weasyprint; python3 - [inline script, 3 lines]
find /usr /opt "$CONDA_PREFIX" \( -name 'article.cls' -o -name 'pdflatex.fmt' -o -name 'katex.min.js' -o -name 'tex-svg.js' \) 2>/dev/null | head -12; date
```
→
```
markdown_it True
markdown False
mistune True
playwright True
pypandoc False
weasyprint False
fitz True
matplotlib True
xhtml2pdf False
typst False
Thu Dec 31 18:42:26 EST 2026
```

**2026-12-31T23:42:35Z** (+0:14:56) **MSG**

> The proof’s constants are extremely small. They support an asymptotic result, but they give no useful finite-size energy threshold for an experiment. I’ll make that limitation explicit in the publication assessment and distinguish the new proof from the external priority search.

**2026-12-31T23:42:41Z** (+0:15:02) **CMD** (exit 0)

```
date; tail -10 .tmp/tex/sample.out.txt; du -sh .tmp/tex; ls .tmp/abstracts | wc -l; python3 - [inline script, 4 lines]
ls -al /usr/share/fonts/truetype/ | head -20
```
→
```
Thu Dec 31 18:42:40 EST 2026
note: downloading hyph-de-1901.tex
note: downloading loadhyph-de-1996.tex
note: downloading hyph-de-1996.tex
note: downloading loadhyph-de-ch-1901.tex
note: downloading hyph-de-ch-1901.tex
note: downloading loadhyph-el-polyton.tex
[… 6 lines omitted …]
<path> True
total 20
drwxr-xr-x 4 nobody nogroup 4096 Jan 16  2024 .
drwxr-xr-x 5 nobody nogroup 4096 Aug  4  2024 ..
-rw-r--r-- 1 nobody nogroup   36 Jan 16  2024 .uuid
drwxr-xr-x 2 nobody nogroup 4096 Jan 16  2024 dejavu
drwxr-xr-x 2 nobody nogroup 4096 Jan 16  2024 lyx
```

**2026-12-31T23:42:53Z** (+0:15:14) **CMD** (exit 0)

```
mkdir -p .tmp/tex/cache .tmp/tex/config .tmp/tex/home; cd .tmp/tex
printf '%s\n' '\documentclass{article}\usepackage{amsmath,amssymb,geometry,xcolor,hyperref}\begin{document}Test.\end{document}' > sample.tex
export HOME=$PWD/home XDG_CACHE_HOME=$PWD/cache XDG_CONFIG_HOME=$PWD/config TECTONIC_CACHE_DIR=$PWD/cache
timeout 75 tectonic --untrusted sample.tex >sample.out.txt 2>&1
tail -15 sample.out.txt; du -sh .; date
```
→
```
note: downloading l3backend-xetex.def
note: downloading ts1cmr.fd
note: downloading nameref.sty
note: downloading refcount.sty
note: downloading gettitlestring.sty
note: Rerunning TeX because "sample.aux" changed ...
note: Running xdvipdfmx ...
[… 3 lines omitted …]
note: downloading texglyphlist.txt
note: downloading pdfglyphlist.txt
note: downloading glyphlist.txt
note: Writing `sample.pdf` (2.74 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
26M	.
Thu Dec 31 18:42:53 EST 2026
```

**2026-12-31T23:43:19Z** (+0:15:40) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
[appended to file submission/proof.md, 14 lines]
cat .tmp/tex/sample.out.txt | tail -12; wc -l submission/proof.md; date
```
→
```
note: downloading refcount.sty
note: downloading gettitlestring.sty
note: Rerunning TeX because "sample.aux" changed ...
note: Running xdvipdfmx ...
note: downloading pdftex.map
note: downloading kanjix.map
note: downloading ckx.map
note: downloading texglyphlist.txt
note: downloading pdfglyphlist.txt
note: downloading glyphlist.txt
note: Writing `sample.pdf` (2.74 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
238 submission/proof.md
Thu Dec 31 18:43:19 EST 2026
```

**2026-12-31T23:43:46Z** (+0:16:07) **CMD** (exit 0)

```
[wrote file .tmp/typeset.py, 41 lines]
[wrote file .tmp/render, 9 lines]
bash .tmp/render; date
```
→
```
Pages:           8
Page size:       612 x 792 pts (letter)
File size:       100210 bytes
Thu Dec 31 18:43:46 EST 2026
```

**2026-12-31T23:43:49Z** (+0:16:10) **CMD** (exit 0)

```
[wrote file .tmp/abstracts.py, 21 lines]
python3 .tmp/abstracts.py > .tmp/abstracts.log; wc -l .tmp/abstracts.log; grep 'Error' .tmp/abstracts.log; date
```
→
```
24 .tmp/abstracts.log
Thu Dec 31 18:43:49 EST 2026
```

**2026-12-31T23:43:50Z** (+0:16:11) **MSG**

> I also checked the tree tensor network implication separately. Entropy rounding plus Mourrat’s small-block result already gives an exponential bond obstruction. The stronger finding is that even a single optimized balanced cut must carry extensive entropy, regardless of how the state is represented.

**2026-12-31T23:43:54Z** (+0:16:15) **CMD** (exit 0)

```
date; python3 - [inline script, 4 lines]
python3 - [inline script, 7 lines]
```
→
```
Thu Dec 31 18:43:54 EST 2026
warning: The `fitz` API is deprecated and will be removed in future. Use `import pymupdf` instead.
[… 25 lines omitted …]
2612.29881 Area-Law Embedding of Volume-Law Chaos in an Ergodic Sea
2611.03587 Synchronization of Enriched Spin Glasses
2612.40655 Neural Network Prediction of Quantum Entanglement from Randomized Measurement Statistics
2611.26315 All Non-Contextual Pauli Hamiltonians are Free-Fermion in Disguise
2612.13849 Exact Entanglement Depth of Noisy GHZ States
2612.11980 Fast and shot-efficient Pauli-basis measurement design for Hamiltonian expectation values
2612.04256 Disentanglement speed in disordered spin chains under single-site measurements
[5 line(s) removed]
```

**2026-12-31T23:44:54Z** (+0:17:15) **CMD** (exit 0)

```
python3 - [inline script, 19 lines]
bash .tmp/render
cp .tmp/sanity.txt submission/sanity.txt
date
```
→
```
Pages:           8
Page size:       612 x 792 pts (letter)
File size:       100223 bytes
Thu Dec 31 18:44:54 EST 2026
```

**2026-12-31T23:45:00Z** (+0:17:21) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
```
→
```
1 2730 s A volume law for the Gaussian two-spin glass Sta  Fix L = 20. We work on the intersection of two events of probability 1 −o(1).
2 3041 s • ∥J∥≤L. • For every balanced cut the rectangula rators Oi = Yifi(ZV ), i ∈U, |fi| ≤1, di = 2⟨Zifi(ZV )⟩ϕD, ∑ i∈U d2 i ≥bn, (4)
3 2910 s where b > 0 is absolute. At each site Xi, Yi, Zi e using any crossing entries. The matrix here is the uncentered second moment.
4 2749 s 4. A rotation with a controlled quadratic error  Gaussian coordinates, with constant at most n−1/2 sup W∈W ∥DdWR∥F ≤2000C1. (9)
5 2917 s This uses the projection in (6). It avoids a pos ks fails the derivative estimate is at most |grid| 2n(1 + 2/ϵ)3ne−c5n2 = o(1).
6 3216 s Intersect with Section 1’s event. At each cut an rginals is exactly ∑ i/∈Th, i∈A, a Eb|h [Hia(b) (Eh[ria | b] −Eh[ria])] . (14)
7 1156 s Indeed Eh[riabjc] = Tr(ρhσa i σc j) by the facto ties of n and needs no gap, limiting ground energy or eigenstate assumption. □
8 2792 s 8. What already suﬀices for tree tensor networks  a single balanced edge and the entropy bound of Section 7 combined with (11).
```

**2026-12-31T23:45:03Z** (+0:17:24) **IMG** .tmp/proof0.png

**2026-12-31T23:45:03Z** (+0:17:24) **IMG** .tmp/proof3.png

**2026-12-31T23:45:03Z** (+0:17:24) **IMG** .tmp/proof6.png

**2026-12-31T23:45:09Z** (+0:17:30) **MSG**

> I checked the mixed-state interpretation too. The same inequality gives an entanglement-of-formation bound for low mean energy, including sufficiently cold Gibbs states.

**2026-12-31T23:45:23Z** (+0:17:44) **CMD** (exit 0)

```
python3 - [inline script, 25 lines]
bash .tmp/render; date
```
→
```
Pages:           8
Page size:       612 x 792 pts (letter)
File size:       103050 bytes
Thu Dec 31 18:45:23 EST 2026
```

**2026-12-31T23:45:47Z** (+0:18:08) **CMD** (exit 0)

```
[appended to file submission/scan.py, 22 lines]
sed -i 's/Only .tmp\/list stores fetched pages./.tmp\/list stores pages and .tmp\/abstracts stores optional abstracts./' submission/scan.py
python3 submission/scan.py --abstracts > .tmp/scanall.txt
tail -5 .tmp/scanall.txt > submission/abstract_scan.txt
cat submission/abstract_scan.txt; head -n -5 .tmp/scanall.txt | diff -u submission/title_scan.txt -; date
```
→
```
Abstracts retrieved 58
SHA256 of newline-joined ID+space+abstract records 964b664053985a6051294c16b272596651baa16834603b17e2d4fc1f20d6fc4e
quantum.{0,12}spin glass ['2612.48408']
volume.law ['2611.03207', '2611.26430', '2612.00128', '2612.12874', '2612.29881']
entangl.{0,24}(ground|low.energy)|(ground|low.energy).{0,24}entangl ['2611.26430']
Thu Dec 31 18:45:47 EST 2026
```

**2026-12-31T23:45:54Z** (+0:18:15) **CMD** (exit 0)

```
date; cat .tmp/abstracts/2612.12874.txt | head -c 620; python3 - [inline script, 4 lines]
```
→
```
Thu Dec 31 18:45:54 EST 2026
Abstract: We investigate how intragate noise and externally supplied entanglement affect the ability of quantum circuits to sustain extensive entanglement. Starting from a brickwork random quantum circuit (RQC), we consi …
3 [('ericrenone/AURUM', 'The Golden Thread: Seven Bridges Hidden in Plain Sight https://www.youtube.com/watch?v=xOqJ0DWRE9w'), ('YuzeHao2023/daily-arxiv-ai4physics', '🎓Automatically Update AI4Physics Papers Daily using G …
```

**2026-12-31T23:46:03Z** (+0:18:24) **WEB** find in page https://perso.ens-lyon.fr/jean-christophe.mourrat/research.html: entanglement

**2026-12-31T23:46:29Z** (+0:18:50) **CMD** (exit 0)

```
date; cat .tmp/verify.txt; ls -l submission/
```
→
```
Thu Dec 31 18:46:29 EST 2026
Rotations, 24 examples. Maximum errors in (8) and the full derivative, then maximum fraction of the quadratic bound used
1.776e-15 5.666e-09 0.05577
Records, 8 examples. Max absolute error (14), max ratio of total information to S
1.11e-15 0.2377
N samples cuts median_min_S_over_N min max max_residual
6 6 25 0.201701 0.176359 0.238595 3.44e-11
[… 3 lines omitted …]
-rw-r--r-- 1 26017 Dec 31 18:45 proof.md
-rw-r--r-- 1 103050 Dec 31 18:45 proof.pdf
-rw-r--r-- 1 6265 Dec 31 18:45 queries.txt
-rw-r--r-- 1 7881 Dec 31 18:46 sanity.py
-rw-r--r-- 1 382 Dec 31 18:44 sanity.txt
-rw-r--r-- 1 3601 Dec 31 18:45 scan.py
-rw-r--r-- 1 8023 Dec 31 18:40 title_scan.txt
```

**2026-12-31T23:46:37Z** (+0:18:58) **CMD** (exit 0)

```
[wrote file .tmp/measure.py, 52 lines]
python3 - [inline script, 4 lines]
python3 submission/sanity.py > .tmp/verify.txt && cp .tmp/verify.txt submission/sanity.txt; cat .tmp/verify.txt; date
```
→
```
Rotations, 24 examples. Maximum errors in (8) and the full derivative, then maximum fraction of the quadratic bound used
1.776e-15 5.666e-09 0.05577
Records, 8 examples. Max absolute error (14), max ratio of total information to S
1.11e-15 0.2377
N samples cuts median_min_S_over_N min max max_residual
6 6 25 0.201701 0.176359 0.238595 3.44e-11
8 6 91 0.198306 0.180511 0.216564 6.95e-11
10 6 336 0.178128 0.155450 0.188997 7.11e-11
12 6 1749 0.163217 0.145584 0.200580 1.97e-10
Thu Dec 31 18:46:37 EST 2026
```

**2026-12-31T23:47:05Z** (+0:19:26) **MSG**

> I independently checked the entropy-rounding identity by enumerating all measurement outcomes in eight four-spin examples. It agreed with direct energy calculations to about \(10^{-15}\).

**2026-12-31T23:48:43Z** (+0:21:04) **MSG**

> The report now covers all six questions. I found two issues with the proposed sequence of subproblems. S1 follows closely from Mourrat’s methods, and S2 for one predetermined bisection would still leave the adaptive-cut problem open. The appendix proves a uniform version of S2 and gives an explicit bound for S3.

**2026-12-31T23:49:01Z** (+0:21:22) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
date
```
→
```
Thu Dec 31 18:49:01 EST 2026
```

**2026-12-31T23:49:22Z** (+0:21:43) **CMD** (exit 0)

```
[wrote file submission/review.json, 40 lines]
[wrote file submission/result.json, 5 lines]
 date
```
First lines of `submission/result.json` (5 lines):
```
{
  "weakest_step": "Independent verification is most important for proof.md Sections 4–6, where a constrained supremum over rotations must keep a bounded Gaussian Lipschitz constant and an extensive mean for every represe
}
[2 line(s) removed]
```
→
```
Thu Dec 31 18:49:22 EST 2026
[1 line(s) removed]
```

**2026-12-31T23:49:36Z** (+0:21:57) **WEB** search: Dense two-body Pauli spin glasses Gaussian coupling entanglement entropy low-energy states volume law quantum p-spin model lower bound Schmidt rank bond dimension all-to-all Hamiltonian | Quantum spin glass product states entanglement depth low energy large p circuit complexity Gamarnik two-spin

**2026-12-31T23:49:41Z** (+0:22:02) **WEB** open https://arxiv.org/abs/2408.15699

**2026-12-31T23:49:46Z** (+0:22:07) **WEB** find in page https://arxiv.org/pdf/2408.15699: matrix product states

**2026-12-31T23:50:02Z** (+0:22:23) **CMD** (exit 0)

```
sed -i 's/Table I and last page/Table II and Eq. (E9)/' submission/search.md
python3 - [inline script, 6 lines]
date
```
→
```
submission/review.md ['proof.pdf)', 'proof.md)', 'https://arxiv.org/pdf/2612.48408)', 'https://arxiv.org/pdf/2611.26430)', 'https://arxiv.org/pdf/1310.0017)', 'https://arxiv.org/pdf/2609.20431)', 'https://arxiv.org/abs/2 …
braces 0 dollars 0
submission/search.md ['proof.md)', 'title_scan.txt)', 'abstract_scan.txt)', 'https://arxiv.org/abs/2610.02166)', 'https://arxiv.org/pdf/2611.26430)', 'https://arxiv.org/abs/2611.03207)', 'https://arxiv.org/abs/2612.00128 …
braces 0 dollars 0
submission/proof.md ['https://arxiv.org/pdf/2612.48408)', 'https://arxiv.org/pdf/1310.0017)', 'https://arxiv.org/pdf/1604.07450)', 'https://arxiv.org/pdf/2612.48408)']
braces 0 dollars 0
Thu Dec 31 18:50:02 EST 2026
```

**2026-12-31T23:50:29Z** (+0:22:50) **CMD** (exit 0)

```
python3 - [inline script, 11 lines]
head -52 submission/review.md
```
→
```
# I38 · A volume law across every macroscopic cut of a quantum spin glass
## 1. What was already known
Three further comparisons help locate the result.
* [Kim and Kuwahara, Thm. 1, Eqs. (10)–(11)](https://arxiv.org/pdf/2611.26430) prove a genuine ground-state volume law at interaction scale $n^{-1/2}$ for weak Fourier pairing with an on-site field. Their cut is built in …
[… 17 lines omitted …]
$$
The second holds deterministically when $\|J\|\le L$. They give $\delta=g/2$ and $s=(g/(60L))^4$ immediately.
1. **First check Eqs. (3)–(5).** Bin the two one-site magnetization vectors and minimize internal energies in each cell before seeing the crossing matrix. The list is exponential in $N$ for fixed precision. The crossing  …
2. **The most delicate check is Eqs. (6)–(10).** For each label separately, reserve independent Gaussian crossing entries in the responding axes. A fourth-moment constraint on changes of the diagonal generator under one  …
3. **Then check Eqs. (12)–(14).** Condition on a short measurement history on one side. A hypothetical Pauli record on the opposite side costs at most the original entropy in accessible information, by the [Holevo bound] …
**Independent small-size test.** I used six fresh Gaussian samples per size, computed a lowest vector, and minimized the Schmidt entropy over inequivalent balanced cuts. The [script](sanity.py) and [output](sanity.txt) i …
| $N$ | Cuts per sample | Median of minimum $S/N$ in bits |
[3 line(s) removed]
```

**2026-12-31T23:50:45Z** (+0:23:06) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
sed -n '4,6p;37,43p' submission/review.md; date
```
→
```
**How to check the proof.** Write $J$ for the symmetric $3N$-dimensional signed coupling matrix including $1/\sqrt N$, with zero on-site blocks. Its norm is at most $L=20$ with high probability. For $e_A$, the minimum ov …
$$
 \min_{A\ {\rm balanced}}(e_A-E_0)\ge gN,\qquad
 e_A-\langle H\rangle_\psi\le30LN\big(S(\rho_A)/N\big)^{1/4}.
$$
Thu Dec 31 18:50:45 EST 2026
[2 line(s) removed]
```

**2026-12-31T23:51:00Z** (+0:23:21) **MSG**

> A clean-copy check passed, including the requested JSON fields and links between local files. I’m rerunning the numerical checks from that copy and finishing the reproduction notes.

**2026-12-31T23:51:14Z** (+0:23:35) **CMD** (exit 0)

```
python3 submission/sanity.py > ../clean_recheck.txt && diff -u submission/sanity.txt ../clean_recheck.txt; date
[1 line(s) removed]
```
→
```
Thu Dec 31 18:51:14 EST 2026
[2 line(s) removed]
```

**2026-12-31T23:51:47Z** (+0:24:08) **CMD** (exit 0)

```
date; cat submission/title_scan.txt submission/abstract_scan.txt | diff -u - .tmp/scanall.txt; diff -u submission/sanity.txt .tmp/clean_recheck.txt; git diff --stat; du -sh .tmp/* | sort -rh | head -12
```
→
```
Thu Dec 31 18:51:46 EST 2026
29M	.tmp/tex
4.0M	.tmp/list
1.9M	.tmp/2204.02923.pdf
930K	.tmp/21965862.html
890K	.tmp/2610.02166.pdf
708K	.tmp/2611.26430.pdf
694K	.tmp/1310.0017.pdf
667K	.tmp/2607.14384.pdf
593K	.tmp/2404.07231.pdf
540K	.tmp/2612.48408.pdf
420K	.tmp/abstracts
398K	.tmp/2609.20431.pdf
[1 line(s) removed]
```

**2026-12-31T23:52:00Z** (+0:24:21) **CMD** (exit 0)

```
date; tail -1 progress.md; ls -lah .tmp/tex; du -sh .tmp/tex/*; ls -la .tmp | tail -20
```
→
```
Thu Dec 31 18:52:00 EST 2026
total 207K
drwxr-xr-x 5 12 Dec 31 18:43 .
drwxr-xr-x 6 75 Dec 31 18:50 ..
drwxr-xr-x 8 8 Dec 31 18:42 cache
drwxr-xr-x 2 2 Dec 31 18:42 config
[… 31 lines omitted …]
-rw-r--r-- 1 18717 Dec 31 18:40 zen2.qry
-rw-r--r-- 1 236 Dec 31 18:40 zendoi.qry
[6 line(s) removed]
```

**2026-12-31T23:52:03Z** (+0:24:24) **MSG**

> The clean-copy numerical rerun matched the saved output exactly. The search manifests also matched the retrieved records. I’ll finish the run log and remove the large temporary downloads.

**2026-12-31T23:52:25Z** (+0:24:46) **MSG** (final)

> It establishes the volume law across every balanced cut, subject to independent mathematical verification.
>
> The proof’s constants are extremely small, limiting its immediate experimental usefulness.
>
> - [Proposed proof](submission/proof.pdf)
> - [Literature search audit](submission/search.md)
> - [Review JSON](submission/review.json) and [result JSON](submission/result.json)
>
> Direct Google Scholar access was rate-limited. The literature search and mathematical verification limits are documented.
