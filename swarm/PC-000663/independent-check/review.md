Verdict: sound

**Summary.** The claim is that, for the original iid random-field Heisenberg chain at large W, the shifted-dimer memory estimate holds up to T = exp(W^(c log log W)), uniformly in the volume. I read the whole chain of argument that gives this time scale: Part I (§§1–8) and Part II (§§9–17) of `files/material/NOTES.md`. I also read the parts of arXiv:2612.37679v1 (De Roeck–Hannani–Huveneers, "DHH", 22 Dec 2026) that Part II uses. I found no wrong or unjustified step. Part I is self-contained and gives T = W^(0.001⌊W^0.001⌋). Part II gives exp(W^(c log log W)) and depends on *deterministic* statements of DHH, an unrefereed preprint. Every quoted statement is there and says what the notes claim, and I found no error in the proofs of the ones used. No probabilistic result of DHH and no level-statistics (LLA, "limited level attraction") hypothesis is used. The probability estimates are replaced by new ones that vary only the fields, at fixed exchange, so the result is for the original iid chain. The induction constants (K, β, a, δ, s) fix only c. The law log log W comes from the number k of independent resonances that can be treated per window.

## 1. Statement after review

There are absolute c, C > 0 such that, for H = Σ S_j·S_{j+1} + Σ h_j S_j^z with h_j iid uniform on [−W,W], all sufficiently large W, uniformly in even L ≥ 2 and in the site j,

  E sup_{0<T≤exp(W^{c log log W})} | 1 − C̄_j(T) − Σ_{e∋j} F_e(T) | ≤ W^{-2} exp(C √log W),

with the balanced-sector trace and F_e the shifted two-site response of §1. The length can be sent to infinity first. (Theorem 2, (18)–(19). Theorem 6 sharpens the right side to O(W^{-2} log W); this does not affect the time scale.) In the bulk E C̄_j = 1 − π/(2W) + W^{-2+o(1)} + O(1/(WT)).

## 2. First wrong or unjustified step

None found.

## 3. Mechanism, and why it holds for the iid chain

1. **Rank (§10).** In every window of n_* = (log W)^{1/4} sites, the ternary field combinations below η = W^{-p} span dimension at most k_* = ⌈log log W/1000⌉. This uses an integer minor ≥ 1 and iid fields only, and fails with probability W^{-p k_*(1+o(1))} per window.
2. **Geometry (§12).** The resonant sites are covered by disjoint cores of length ≤ 50^{2k_*}·O(1024^{k_*}) ≪ (log W)^{1/20}. Each is diagonalized exactly, once, at a prescribed scale. At early scales all denominators exceed η deterministically.
3. **Level and slope separation, (22).** On the treated intervals the physical levels, *and their slopes along the field direction v = (1,1/2,1/4,…)*, are separated by 2ε^{aL_i}, except with probability W^{-c·128^{k_*}} (beyond the rank failure). This replaces both the LLA assumption and DHH's dilation of random couplings, and is the decisive new step. It works because a group of near-degenerate levels has at most R_* = 2^{k_*} members, so the test polynomials have degree ≤ 2R_*³ = 2·8^{k_*}, while L_i ≥ 1024^{k_*}.
4. **Integration, (30), (35)–(37).** Slope separation gives the one-variable small-denominator estimate on DHH's disjoint integration blocks. It uses secants on O(κ^{-2}) pieces and never counts connected components of the good set. Late tests fail with probability ε^{cL_k}.
5. **Box size.** The failure probability per site is ζ = W^{-0.1 p k_*}, so a box of N_* = W^{p k_*/16} sites is good up to W^{-0.0375 p k_*}, i.e. beyond every power of W. The conserved replacement Q then has boundary error exp(−cλN_*), (43), hence T = exp(W^{c_* log log W}) with c_* = p/32000.
6. **Dimer (§§16–17).** Pinching on radius ~√log W recovers the exact dimer response, also inside a treated interval, at cost W^{-2+o(1)}.

The exponent law is limited only by the requirement that 2^{O(k)}, 50^{2k}, 1024^k stay below small powers of log W, i.e. k = c log log W. Changing the constants changes c only. The result does not prove LLA or infinite-time MBL: at fixed W the good event is lost for boxes much longer than W^{c log log W}.

## 4. Status of each step

| Step | How checked | Result |
|---|---|---|
| §§2–3, (3)–(7) | by hand; (6) recomputed | ok |
| §4 inverse bound (11), identity (12) | (12) symbolically; norm bookkeeping by hand (loss 10 in weight pays e^{9M}) | ok |
| §5 iteration (13)–(15) | exponents recomputed: 0.258, 0.198, 0.06, 1.128, 1.165 | ok |
| §§6–8 boundary, filter, limits | by hand | ok |
| §9 mapping to DHH: γ = W^{-1/2}, amplitudes ξ = 1, θ ∈ [1/4,3/4] | by hand. ξ = 1 is a null set, but only pointwise DHH statements are used there | ok |
| §10 rank and (22)–(25) | by hand; (23), (24) numerically on 380 planted resonant groups (error 2e-7) | ok |
| §11 quoted DHH facts | each opened, see §6 below | match |
| §12 cores, early scales | by hand; merging rule simulated on 20,000 flag sets (ratios 17 ≤ 25 and 1.000 ≤ 1) | ok |
| §13 (30)–(34) | by hand | ok |
| §14 (35)–(37a) | by hand; α/2 − 6Ka = 0.0135 > 0, 36α = 0.973 < 1 | ok |
| §15 (38)–(39), spectrum of restrictions | by hand with DHH Lemma 8, Prop. 14, Lemma 34, (20.11) | ok |
| §§16–17 (40)–(44) | by hand; numerics below | ok |

## 5. Issues found

**Fatal:** none. **Fixable:** none that affects the claim.

**Caveat (dependence, not an error)**
- Part II rests on a four-day-old unrefereed preprint. If a deterministic part of DHH had to be corrected, Part II would be affected. Part I would still stand, and it already improves exp(10^{-5} log² W) to exp(0.001⌊W^{0.001}⌋ log W).

**Cosmetic / scope**
1. *Baseline.* Memory up to exp(W^{c}) for some fixed c > 0, without the dimer asymptotics, already follows from De Roeck–Giacomin–Huveneers–Prośniak, arXiv:2408.04338v2, Theorem 1 (failure probability at most γ^{c_1}L in a box of length L). I opened it and the deduction is right. The notes say this themselves. So #1916's window was already below the literature. The gain over the literature is the factor log log W in the exponent plus the sample-wise dimer formula.
2. *Size of constants.* c_* = p/32000 with p = s/100. For s = 10^{-10}, the upper limit imposed in §23, this is 3·10^{-17}. With such sample constants, all "large W" conditions first hold together near log log W ≈ 1.2·10^4, and the window (19) exceeds that of Part I only for log log W > 3·10^{13}. The statement is purely asymptotic. The law is unaffected.
3. *Bundled claims.* `result.json` of the material joins this claim to theorems on modified models (constant c′, interaction (436)). Those are separate and were not reviewed.
4. *DHH, small omission.* "In particular, g ∈ S_pro(g)" (DHH §12.1) needs g not to be an internal incorporation. This holds because such a g is crowded when β(1+β) ≥ 1/2, which is DHH (9.1). Harmless.
5. The class-counting constants of DHH blow up as β → 1 (log B_0 is of order 10^5 at K = 100, β = 0.99). Harmless, since K and β are fixed before W.

## 6. What was rechecked, and how

**Material's own scripts.** Run from a copy in `.tmp/mat`:
`bash run.sh > ../reproduced.txt; cmp ../reproduced.txt tests.txt` → "All checks passed.", output byte-identical to the recorded log. `read_notes.py` reproduces `INDEX.md`. These scripts test local algebra and small cases. The proof does not rest on them.

**DHH.** I read §§1–17, 19.1 and 20.1–20.3, and checked the quotations of (5.8), (6.1)–(6.10), (7.18), (7.21), (8.7), (8.11)–(8.16), (10.3)–(10.8), (10.13)–(10.21), (10.25), (10.28)–(10.29), (10.46), (11.4), (11.6), (11.8), (11.11), (11.16), (11.20), (11.25), (14.10), (16.2), (20.4)–(20.5), (20.8), (20.11), Props. 1, 2, 4, 7, 8, 10, 11, 14 and Lemmas 6, 7, 8, 9, 10, 12, 25, 31, 34.

The three combinatorial proofs (Props. 1, 4, 10) were also refereed by two AI sub-agents. They got the DHH text, the simplified setting used in the notes and a list of things to attack, but not my opinion. Both reported "correct", after hand checks plus random and small exhaustive tests (`checks/dhh_prop1_prop10/`, `checks/dhh_prop4/`). Their tests have limits:
- the full counts (9.2) and (16.1) were not enumerated;
- the exhaustive 4-site search for Prop. 4 covered about 20%;
- the J_3(m) blocks of Prop. 4, which matter most here, were rarely exercised (13 trees).

I therefore added a targeted test of those blocks, `checks/dhh_prop4/j3.py`, with early-treated intervals and active spins concentrated in them. In 35,163 random trees it placed 4,564 J_3(m) blocks in the first class of lists (339 of them after an earlier list member), and 271 times in the second class a J_3(m) block was the only one that works. There was no failure. Removing rule 3 or either tested part of rule 4 of DHH §12.1 gives failures within seconds, so the test can detect errors. Treated intervals together with gap diagrams stay thinly covered (40 lists) and rest on the hand proof.

**Own scripts** (`submission/checks/`, output next to each):

| Script | Tests | Outcome |
|---|---|---|
| `alg.py` | (6), (12), DHH (8.11) with rectangular stop, all exponent margins | all hold |
| `discr.py` | (23), (24) on planted resonant groups, n = 5 | relative error ≤ 1.6e-7; (23) at 9% of its bound |
| `slopes.py` | gap and slope separation at fixed exchange, n = 2–4 | small-value probabilities decay with κ |
| `merge.py` | core merging of §12 | length, scale and collar bounds hold |
| `thresholds.py` | joint consistency of all "W large" conditions | consistent from k_* = 12 on (tested to 5000) |
| `ed.py`, `ed2.py` | exact diagonalization of the dimer error at T = ∞ | see below |
| `signed.py` | coefficient of the W^{-2} log W remainder, (68), L = 6, 240,000 samples per W | see below |
| `local.py` | quasi-locality of the conserved replacement with planted overlapping resonances, L = 10 | see below |

- *Dimer estimate*, W²·E|error|/log W:
  - L = 6 and 8, W = 10–160: between 1.1 and 1.8, except 2.6 ± 0.7 at L = 8, W = 160 (2,500 samples, rare events).
  - W = 15: 1.28 ± 0.05 for L = 10 and 1.26 ± 0.10 for L = 12.
  - W = 30: 1.43 ± 0.10 for L = 10 and 1.08 ± 0.17 for L = 12.
  - So there is no sign of growth with L.
- *Log coefficient.* Fitted 0.924 ± 0.062 for W = 20–160, predicted 0.942. Including W = 10 gives 1.011 ± 0.028, which is 2.5σ high. I attribute this to higher-order corrections at small W, but did not test that.
- *Quasi-locality.* With one or two resonances planted next to j, the median weight stays O(1) inside the resonant cluster and drops by a power of W per site beyond it. Example: two overlapping resonances, medians at radius 3 and 4 are 1.3e-2, 1.4e-3 at W = 30 and 4.7e-4, 1.2e-6 at W = 480. There are only 12 samples per case, and the maxima are much larger at small W.

These small systems support the formulas and the mechanism. They cannot test the asymptotic time scale.

**Attempts to break the argument.** I looked for a failure at each of these points. Each is covered:
- *Equal slopes at an avoided crossing.* They do occur, but the same-group slope test in (24) confines them to a set of small measure.
- *Holes in the good set.* The physical matrix is defined along the whole segment, and (32) bounds Q across holes by its sup norm over the radius.
- *Levels differing only in a collar.* The physical tests (22) include all label pairs of the interval.
- *Diagrams extracted after a treatment inside its block.* They were modified at or after the treatment, so DHH (10.25) gives the order needed in (34).
- *Gap diagrams overlapping active spots at early scales.* Only the center must avoid the flags; the corrections are o(η) in any case.
- *Site j inside a treated interval.* This is handled in §16 by the test operator Q′ and the gap b/4, not by locality off the treated set.
- *Artificial boundary on one side only.* The cut end is still at distance N_* from j.
- *L shorter than all the scales.* §16 treats N ≤ 10l+1 directly. For larger N, d_* ≪ l suffices.
- *Conflict with LLA being open.* None: the separation holds off an event of probability W^{-c log log W} per window that does not shrink with the gap, so no LLA bound follows.

## 7. Does the claim already exist?

I searched arXiv, the web and Zenodo, and listed the issues mentioning PC-663 on the Physics Commons repository. The only submission on this problem is #1916 (accepted), with its review #1929 (still log² W, better constant). I found no earlier exp(W^{c log log W}) result. Closest:
- arXiv:2408.04338: unconditional, gives exp(W^c), see §5.
- arXiv:2308.08462: quasi-conservation on the scale exp(c log^{2−ε}) (as cited in the notes; I did not open it).
- arXiv:2510.11831: slow spreading in every state and dimension, on the scale exp(c log² W) in d = 1.
- DHH itself: all times, but conditional on LLA and with random couplings.

The search was not exhaustive. On Zenodo I ran two queries and looked at titles only.

## 8. What was not checked

- Everything outside §§1–17, 23 and 26–30: modified models, infinite-time statements, transport, clean chain, and so on.
- §§23 and 26–30 (the sharper O(W^{-2} log W)) were read once with no error found, and tested numerically. I did not recompute every constant. The time scale does not need them.
- The versions with one field held fixed (§13.3 and the anchored parts of §§10, 14) were read but are not needed for this claim.
- DHH §18, the rest of §19, and §20.4 onward (random landscapes, probability of active spots) are not used by the notes and were not checked.
- DHH was read from the text layer of the PDF, not formula by formula in the typeset version.
- `files/prior/issue1916.md`, which the notes cite, is not among the supplied files. I read issue #1916 on GitHub instead.
- No numerical value of c or of the onset W was verified, as instructed.
