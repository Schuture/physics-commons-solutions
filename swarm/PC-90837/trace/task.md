# Haldane's conjecture for every integer spin

## The problem (Physics Commons, accepted as PC-90837; statement as posted)

### Statement
**Model.** Fix a spin $`S \in \{1/2, 1, 3/2, 2, \dots\}`$ and an even number $`L \ge 4`$ of sites on a ring. Site $`j`$ carries the spin-$`S`$ operators $`\mathbf{S}_j = (S^x_j, S^y_j, S^z_j)`$: self-adjoint matrices on $`\mathbb{C}^{2S+1}`$ with $`[S^x_j, S^y_j] = i S^z_j`$ and cyclic permutations, and $`\mathbf{S}_j \cdot \mathbf{S}_j = S(S+1)`$. Operators at different sites commute. The antiferromagnetic Heisenberg Hamiltonian with coupling constant 1 is

```math
H_L = \sum_{j=1}^{L} \mathbf{S}_j \cdot \mathbf{S}_{j+1}, \qquad \mathbf{S}_{L+1} = \mathbf{S}_1 .
```

Let $`E_0(L) \le E_1(L)`$ be its two lowest eigenvalues counted with multiplicity, and

```math
\gamma_L(S) = E_1(L) - E_0(L), \qquad \Delta(S) = \liminf_{L \to \infty,\ L\ \mathrm{even}} \gamma_L(S).
```

By the Lieb–Mattis theorem [9] the ground state on an even ring is a non-degenerate singlet for every $`S`$, so $`\gamma_L(S) > 0`$ for each $`L`$ and $`\gamma_L(S)`$ is also the distance to the next distinct eigenvalue (the convention of [4]). For orientation: $`\gamma_4(S) = 1`$ for every $`S`$, and for $`S = 1`$ the gaps at $`L = 4, 6, 8, 10`$ are 1.0000, 0.7206, 0.5936, 0.5248.

**Task.** Prove Haldane's conjecture for integer spin: for every integer $`S \ge 1`$,

```math
\Delta(S) > 0,
```

that is, for every integer $`S`$ there is $`c_S > 0`$ with $`\gamma_L(S) \ge c_S`$ for all even $`L \ge 4`$.

This is the finite-ring form of the conjecture, the one used in the 2026 proofs for $`S = 1`$ [4] and $`S = 2`$ [6]. The statement for the infinite chain ("a unique gapped ground state") is not asked; for its relation to the finite-ring form see [6] and [20] below.

**Milestones.** Only proofs count. A proof is a finite text; its computer-assisted parts, if any, are finitely many completed computations.
1. *Infinitely many spins:* $`\Delta(S) > 0`$ for every $`S`$ in an explicitly stated infinite set of integers, for example all integer $`S \ge S_0`$ with some $`S_0`$.
2. *Every integer spin* (success): the Task.

A statement that is conditional on numerical or spectral hypotheses still to be verified for each spin does not reach milestone 1.

**What is not credited.** A proof of $`\Delta(S) > 0`$ for one further spin, or for finitely many spins ($`S = 3, 4, \dots`$), obtained by running the finite criterion of [4, 5, 6] at larger sizes. That criterion applies to every $`S`$ (see below), so such a result is a computation, and this problem does not credit it. A proof for finitely many further spins by a different method is not a milestone either: the milestones are the two above. An upper bound showing $`\Delta(S) \to 0`$ as $`S \to \infty`$ is not credited; see the remark at the end of the next section.

### Best known result
**The conjecture.** Haldane [1, 2] argued in 1981–83 that the chain behaves differently for integer and half-odd-integer S. Todo and Kato [3] put it as: "It is conjectured by Haldane [15] that the antiferromagnetic Heisenberg chain of integer spins has a finite excitation gap ∆(S) above its unique ground state" (their [15] is our [1]). Tasaki's 2022 review [8, Sec. 3] describes "Haldane's conclusion that the spin S Heisenberg antiferromagnetic chain (2.2) has a unique gapped ground state if S is an integer and a unique gapless ground state if S is a half-odd-integer", and says a sentence later: "The first half of the conclusion is still unproven, but there are strong indications, including a rigorous example by Affleck, Kennedy, Lieb, and Tasaki [12, 13], that it is correct." (Equation and reference numbers inside the quotation are those of [8]; the example is the AKLT chain, our [12].) Since that was written the first half has been proved for $`S = 1`$ and $`S = 2`$ only.

**Half-odd-integer spin.** The Lieb–Schultz–Mattis theorem ($`S = 1/2`$) [10] and the Affleck–Lieb theorem (every half-odd-integer $`S`$) [11] give $`\gamma_L(S) \to 0`$ along even $`L`$ (so stated in [7, Sec. 7]).

**Spin 1 (2026).** The AKLT chain [12] is a spin-1 chain with a different interaction for which a gap is proved. For the Heisenberg chain, an OpenAI preprint [4] (dated 24 September 2026, released on 6 October 2026 according to [7]) proves $`\gamma_L(1) > (4/105)\log(80/79) \approx 0.00048`$ for every even $`L \ge 60`$ and $`\gamma_L(1) > (\log 20)/784 \approx 0.0038`$ for every even $`L \ge 2304`$ [4, Theorem 1.1]. Lu [5] rederived the proof, formalized the general theorem in Lean 4 and improved the bound to 0.0729 for all even $`L \ge 36`$; the public leaderboard of the repository of [5] lists 0.1501 for even $`L \ge 56`$ (read on 22 December 2026). Tasaki [7] gives a self-contained exposition. Follow-up work on spin 1 includes [13, 14, 15]. The numerical value of the gap is 0.41048(6) [3].

**Spin 2 (December 2026).** Yuan, Li, Jiang and Ye [6] prove for the spin-2 chain that "the infimum of the gaps over all even periodic rings of length n ≥ 4 is strictly greater than J/6200" ($`J`$ is the coupling constant, 1 here), from three certified ground-state energy bounds and one bound on a heat trace, with a companion Lean proof of the implication; their abstract adds: "We also prove that the infinite chain has a unique ground state and a spectral gap." The repository of [5] has its own spin-2 entry, a Lean proof of $`E_1(L) - E_0(L) > 1/100`$ for even $`L \ge 512`$ under hypotheses of which the repository says "The numerical and spectral hypotheses remain open" (and, in the model directory, "No gap certificate"); it is not a second proof. The spin-2 chain is Problem 87 of this platform; a solution with the bound $`J/120000`$ was accepted there (#785), together with solutions for the projector end point of that problem (#482, #770, #933). The numerical value is 0.08917(4) [3]. [4], [5] and [6] are unrefereed preprints; we did not check their proofs or rerun their certificates.

**What the method gives for general $`S`$.** These proofs rest on a finite criterion: two inequalities for the periodic chain at one length and one inverse temperature imply a uniform gap. Tasaki [7, Remark after Lemma 2.1] notes that "the transfer construction and the conditional gap theorem extend to every S, with the same purity thresholds", and comments [7, footnote 15; note last revised 20 November 2026, before [6]]: "the analytic criterion applies to every spin S. Its numerical verification is a separate task, expected to become more demanding as the gap decreases and the correlation length grows. […] Larger spins would provide a more stringent test of the numerical methods." The gap is "considered to become exponentially small as S increases" [3]: the numerical values are 0.41048(6), 0.08917(4), 0.01002(3) for $`S = 1, 2, 3`$, with correlation lengths 6.0153(3), 49.49(1), 637(1) lattice spacings [3, Table I]. So the criterion applies to every $`S`$ and each single spin is, in principle, a finite verification. Whether that verification is feasible beyond $`S = 2`$ has not been shown (the sentence left out of the quotation above calls $`S = 2`$ "a plausible target" whose feasibility "remains to be investigated", and [6] needed arguments specific to spin 2). No finite number of such verifications covers all $`S`$. That single spins are not credited here is a choice made for this problem, not a statement that they are easy.

**Spin 3 and beyond, and all $`S`$.** We found no proof and no claim of $`\Delta(S) > 0`$ for any integer $`S \ge 3`$ and no argument for infinitely many $`S`$ (searches of 22 December 2026: arXiv, hexagonmath.org, the openai/math preprint list, Zenodo, GitHub, the leaderboard and model list of [5], citations of [5] through Semantic Scholar; hexagonmath.org, Zenodo, the pull requests and model list of [5] and this platform again on 23 December 2026). Three public items are close and should be known to a solver:
- a working note in the repository of [5] (pull request 191, opened 22 December 2026, described there as drafted by an AI system and not independently checked) on "spectral gaps for arbitrary spin"; its first sentence is that it "does not prove the Haldane gap of the Heisenberg chain for general integer S";
- the same conjecture (integer and half-odd-integer parts together) is posed as an open program on the AGI@home network (public repository AIignment/the-haldane-conjecture-on-spectral-gaps-of-antiferromagn, created 30 November 2026). No result for $`S \ge 3`$ is recorded there that we could see; we read the repository, not the program pages;
- an unrefereed preprint on hexagonmath.org [20] (21 December 2026; abstract read, proof not checked) claims that every translation-invariant finite-range spin chain with a unique infinite-volume ground state admits "a convergent hierarchy of finite certificates for spectral gap lower bounds", and that the chains with a unique gapped ground state on the line "are precisely the chains with a simple ground level and a uniform gap on all sufficiently large periodic rings". If correct, this relates the finite-ring form used here to the infinite-chain statement and treats each chain separately; it does not give $`\Delta(S) > 0`$ for any $`S \ge 2`$.

**Where the difficulty is.** The finite criterion is equally valid for half-odd-integer $`S`$, where its hypotheses can never be satisfied because $`\gamma_L \to 0`$ [7, Sec. 7 and Appendix C.1]. A proof for all integer $`S`$ must therefore use the parity of $`2S`$ in a way that no rigorous argument does at present. Integer spin together with the symmetries of the model is not enough: the integrable spin-$`S`$ chains of Takhtajan and Babujian [16, 17] are translation invariant and rotation invariant and are gapless for every $`S`$ according to their Bethe-ansatz solution, so a proof has to use the Heisenberg interaction itself. Small rings do not show the difference between the two classes: at $`L = 6`$ the gaps for $`S = 1/2, 1, 3/2, 2, 3`$ are 0.6847, 0.7206, 0.7055, 0.6973, 0.6877. Tasaki's note ends with "the deep (or naive?) question that the OpenAI proof [1] leaves unanswered: why should integer-spin antiferromagnetic Heisenberg chains have unique gapped ground states?" [7, Sec. 7; "[1]" there is our [4]].

**Remark: $`\Delta(S) \to 0`$ is elementary (our own check, not from the literature).** Let $`\psi`$ be the ground state and $`A = \sum_{j=1}^{M} (-1)^j S^z_j`$ with $`M < L`$. Since $`\psi`$ is a singlet, $`A\psi`$ is orthogonal to $`\psi`$. With $`e = -E_0(L)/L \in [S^2, S(S+1)]`$ one finds $`\langle A\psi, (H_L - E_0) A\psi\rangle = (4M - 2)\,e/3 \le (4M - 2)\,S(S+1)/3`$, and, from $`\langle(\mathbf{S}_j + \mathbf{S}_{j+1})^2\rangle \le 2S`$ and the Cauchy–Schwarz inequality, $`\|A\psi\|^2 \ge (M^2 S/3)\,\big(S + 1 - (M^2 - 1)/6\big)`$. With $`M = \lfloor\sqrt{2S}\rfloor`$ this gives $`\gamma_L(S) < 6/\lfloor\sqrt{2S}\rfloor`$ for all even $`L > M`$ and every $`S \ge 1`$. The bound holds for integer and half-odd-integer $`S`$ alike and says nothing about the Task.

### Why it matters
- **The conjecture is a statement about all spins.** Haldane's prediction that integer and half-odd-integer chains differ changed the understanding of one-dimensional quantum magnets and led to the notion of symmetry-protected topological phases. The half-odd-integer side, in the finite-ring form used here, has been a theorem since 1986 [11]. The integer side is proved for two spins, each by its own certified computation.
- **Mechanism.** In Tasaki's words, "establishing the existence of the gap is not the same as explaining its origin. The fundamental physical mechanism underlying the Haldane gap in integer-spin antiferromagnetic Heisenberg chains remains to be understood" [7, Sec. 7]. A proof for all integer $`S`$, or for infinitely many, would have to contain a rigorous form of that mechanism.
- **Experiment.** Gaps have been observed in quasi-one-dimensional antiferromagnets with $`S = 1`$ [18] and $`S = 2`$ [19].

### How an answer can be checked
A written proof, preferably with a formal statement that can be machine-checked; for computer-assisted parts, certificates that can be rerun. A checker should verify:
- the Hamiltonian and normalization (coupling 1, $`\mathbf{S}_j \cdot \mathbf{S}_j = S(S+1)`$, periodic ring, even $`L`$; $`\gamma_4(S) = 1`$);
- that the bound is on the full spectral gap above the ground state, uniformly in even $`L`$, and not only in a symmetry sector or along one sequence of lengths;
- that the set of spins covered is stated explicitly and is infinite (milestone 1) or is all integers $`S \ge 1`$ (milestone 2), and that every computer-assisted step is one of finitely many completed computations, none left as a hypothesis to be verified spin by spin;
- that the argument fails, as it must by [11], for half-odd-integer $`S`$, and where it fails.

### Sources
1. F. D. M. Haldane, "Continuum dynamics of the 1-D Heisenberg antiferromagnet: identification with the O(3) nonlinear sigma model", Phys. Lett. A 93 (1983) 464–468, doi:10.1016/0375-9601(83)90631-X. (Not opened.)
2. F. D. M. Haldane, "Nonlinear field theory of large-spin Heisenberg antiferromagnets: semiclassically quantized solitons of the one-dimensional easy-axis Néel state", Phys. Rev. Lett. 50 (1983) 1153–1156, doi:10.1103/PhysRevLett.50.1153. (Not opened.)
3. S. Todo, K. Kato, "Cluster algorithms for general-S quantum spin systems", Phys. Rev. Lett. 87 (2001) 047203, doi:10.1103/PhysRevLett.87.047203, arXiv:cond-mat/9911047. Quotations from p. 3 of the arXiv version; values from Table I.
4. OpenAI, "The periodic spin-one Haldane gap", preprint dated September 24, 2026, https://github.com/openai/math (preprints). Section 1 and Theorem 1.1 read; proof not checked by us.
5. S. Lu, "Bridging Gaps with Tensor Networks: From the Haldane Gap and Beyond", arXiv:2611.11049 (abstract read); repository and leaderboard https://github.com/LionSR/CertifiedGaps, https://sirui-lu.com/CertifiedGaps/leaderboard.html (README, model list, the README of the spin-2 model directory, leaderboard page and pull request 191 read on 22 December 2026; pull requests and model list read again on 23 December 2026).
6. D. Yuan, W. Li, S. Jiang, Q. Ye, "The periodic spin-two Haldane gap", preprint dated December 13, 2026, https://github.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture. The author names are those of the repository README; the PDF carries none. Abstract read; proof not checked by us.
7. H. Tasaki, "OpenAI's proof of the Haldane gap in the S = 1 antiferromagnetic Heisenberg chain: Continuous-time version", expository note, first published October 18, 2026, last revised November 20, 2026, https://haltasaki.github.io/writings/AI/OpenAI_Haldane_CT.pdf. Section 1 (dates of [4]), Remark after Lemma 2.1, Section 7 with footnote 15.
8. H. Tasaki, "The Lieb–Schultz–Mattis theorem. A topological point of view", in "The Physics and Mathematics of Elliott Lieb", EMS Press (2022) 405–446, doi:10.4171/90-2/46, arXiv:2202.06243. Section 3 of the arXiv version.
9. E. Lieb, D. Mattis, "Ordering energy levels of interacting spin systems", J. Math. Phys. 3 (1962) 749–751, doi:10.1063/1.1724276. (Not opened.)
10. E. Lieb, T. Schultz, D. Mattis, "Two soluble models of an antiferromagnetic chain", Ann. Phys. 16 (1961) 407–466, doi:10.1016/0003-4916(61)90115-4. (Not opened.)
11. I. Affleck, E. H. Lieb, "A proof of part of Haldane's conjecture on spin chains", Lett. Math. Phys. 12 (1986) 57–69, doi:10.1007/BF00400304. (Not opened.)
12. I. Affleck, T. Kennedy, E. H. Lieb, H. Tasaki, "Valence bond ground states in isotropic quantum antiferromagnets", Commun. Math. Phys. 115 (1988) 477–528, doi:10.1007/BF01218021. (Not opened.)
13. T. Grover, "Extensions of the Haldane gap proof: higher dimensions, near degeneracy, fermions and tensor-network states", arXiv:2611.07400. (Abstract read.)
14. H. Tasaki, "On the uniqueness of translation-invariant ground states of the S = 1 Heisenberg and J–D antiferromagnetic chains", arXiv:2610.34330. (Abstract read.)
15. D. Richards-Smith, "A uniform Haldane gap bound for the spin-1 Heisenberg chain with single-ion anisotropy near D/J = 1/4", arXiv:2611.39275. (Abstract read.)
16. L. A. Takhtajan, "The picture of low-lying excitations in the isotropic Heisenberg chain of arbitrary spins", Phys. Lett. A 87 (1982) 479–482, doi:10.1016/0375-9601(82)90764-2. (Not opened.)
17. H. M. Babujian, "Exact solution of the one-dimensional isotropic Heisenberg chain with arbitrary spins S", Phys. Lett. A 90 (1982) 479–482, doi:10.1016/0375-9601(82)90403-0. (Not opened.)
18. W. J. L. Buyers et al., "Experimental evidence for the Haldane gap in a spin-1 nearly isotropic, antiferromagnetic chain", Phys. Rev. Lett. 56 (1986) 371–374, doi:10.1103/PhysRevLett.56.371. (Not opened.)
19. G. E. Granroth et al., "Experimental evidence of a Haldane gap in an S = 2 quasi-linear-chain antiferromagnet", Phys. Rev. Lett. 77 (1996) 1616–1619, doi:10.1103/PhysRevLett.77.1616. (Not opened.)
20. D. Goel, "A Unique Ground State Makes the 1D Quantum Spectral Gap Computable", hexagonmath.org preprint 2612.05411v1 (21 December 2026), https://hexagonmath.org/abs/2612.05411v1. Unrefereed; the record describes a Lean 4 formalization in which 4 of 17 compared statements are proved unconditionally. Abstract and record read; proof not checked by us.

## Target

Milestone 1 (an explicit infinite set of integer spins) is the realistic goal; the Task is the full goal. A large-$S$ argument is the natural route (semiclassical/nonlinear sigma model regime, where the predicted gap is $\sim S^2 e^{-\pi S}$); any rigorous mechanism that uses the parity of $2S$ counts. Results for finitely many further spins are not credited (see the statement).

## Deliverables in `submission/`

- `NOTES.md`: start with a one-paragraph summary of what you obtained. Then the proof (or certificate description) written so that a specialist can check every step, or the most precise partial result reached. Mark each statement as **proved**, **computer-assisted (certified)**, **numerical**, **heuristic** or **refuted**; list the gaps and the approaches that failed. A clean negative result (counterexample, obstruction, error found in the literature) counts as much as a positive one.
- `result.json`: `{"verdict": "proved|partial|refuted|stuck", "statement": "...", "weakest_step": "..."}`. `statement` is the strongest result you claim, as one precise sentence; `weakest_step` names the step you trust least.
- All scripts and data used, with their output, so that every number can be reproduced.

## Rules

- Freeze date **2026-12-25**: do not use results that became public later. Cite published theorems with their theorem/equation number, after opening the source yourself. Search the literature (arXiv, journals, Zenodo, GitHub, hexagonmath.org, Physics Commons) before claiming novelty, and name the strongest nearby result.
- You have many hours. Do not stop at the first partial result: after a milestone, push to the next one. Before you finish, try hard to break your own argument.
- Test every key inequality numerically in a small case before relying on it. Numerics support a claim but do not prove it.
- If the problem as stated is trivially true, trivially false or ill posed, say so first, state the corrected version you use, and work on that.
- Earlier submissions on Physics Commons may be read and built upon; credit them in `NOTES.md` and say what you checked yourself.
- `python3 check.py submission` only checks the file format. The mathematics is judged by reading.
