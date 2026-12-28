# The Calabrese–Cardy law for the spin-1/2 Heisenberg chain

## The problem (Physics Commons, accepted as PC-90705; statement as posted)

### Statement

**Model.** For an even integer $`L \ge 4`$ let $`\mathcal{H}_L = (\mathbb{C}^2)^{\otimes L}`$, let $`\sigma^x, \sigma^y, \sigma^z`$ be the Pauli matrices, $`S_j^a = \sigma_j^a/2`$ the spin-1/2 operators at site $`j \in \{1, \dots, L\}`$, and

```math
H_L = \sum_{j=1}^{L} \mathbf{S}_j \cdot \mathbf{S}_{j+1}, \qquad \mathbf{S}_{L+1} = \mathbf{S}_1 ,
```

the periodic isotropic antiferromagnetic Heisenberg chain. The even ring is bipartite with sublattices of equal size, so by the Lieb–Mattis theorem [9] the lowest eigenvalue of $`H_L`$ is non-degenerate and its eigenvector $`|\Omega_L\rangle`$ (normalized, unique up to a phase) has total spin 0.

For $`1 \le \ell \le L/2`$ let $`A_\ell = \{1, \dots, \ell\}`$, let $`\rho_{L,\ell} = \operatorname{Tr}_{\{\ell+1,\dots,L\}} |\Omega_L\rangle\langle\Omega_L|`$ be the reduced density matrix of the block, and

```math
S_L(\ell) = -\operatorname{Tr}\bigl(\rho_{L,\ell} \ln \rho_{L,\ell}\bigr)
```

its von Neumann entropy with the **natural** logarithm. Since $`|\Omega_L\rangle`$ is the unique ground state of a translation-invariant Hamiltonian, it is an eigenvector of the translation, and $`S_L(\ell)`$ does not depend on which block of $`\ell`$ consecutive sites is used.

**Task.** Prove that

```math
\lim_{\ell\to\infty}\ \liminf_{\substack{L\to\infty\\ L\ \text{even}}} \frac{S_L(\ell)}{\ln \ell} \;=\; \lim_{\ell\to\infty}\ \limsup_{\substack{L\to\infty\\ L\ \text{even}}} \frac{S_L(\ell)}{\ln \ell} \;=\; \frac13 .
```

The block is held fixed while the ring grows, and then the block grows. The finite rings, the $`\liminf`$ and $`\limsup`$ in $`L`$ and this order of limits are our formalisation of the infinite chain; they avoid assuming that the ground states $`|\Omega_L\rangle`$ converge or that the infinite chain has a unique ground state, neither of which is needed for the statement.

**Source of the problem.** Korepin [3, Eqs. (16)–(21)], for the spin-$`s`$ integrable chains whose case $`s = 1/2`$ is "isotropic XXX anti-ferromagnet" with Hamiltonian $`\sum_n \vec S_n \cdot \vec S_{n+1}`$ and entropy defined with $`\ln`$ [3, Eq. (5)]: "The models can be described by a conformal field theory with the central charge: c = 3s/(s+1), see [35]. So the entropy of a block of x spins is: S(x) = s/(s+1) ln x, as x → ∞ (21)" (formulas rendered inline; the reference is theirs). At $`s = 1/2`$ the coefficient is $`1/3`$. This is the general law of Holzhey, Larsen and Wilczek [2] and Calabrese and Cardy [1, abstract]: "For the case of a 1+1-dimensional critical system, whose continuum limit is a conformal field theory with central charge c, we re-derive the result SA ∼ (c/3) log ℓ of Holzhey et al. when A is a finite interval of length ℓ in an infinite system", with $`c = 1`$ for the spin-1/2 Heisenberg chain [3].

**Milestones.** Only proofs count.

1. *The Task.*
2. *Beyond.* (a) The finite-ring form of Calabrese and Cardy [1, Eq. (1)], "SA = (c/3) log ((L/πa) sin(πℓ/L)) + c′1", in the form (ours): $`S_L(\ell) - \frac13 \ln\bigl(\frac{L}{\pi}\sin\frac{\pi\ell}{L}\bigr)`$ is bounded uniformly in even $`L`$ and $`1 \le \ell \le L/2`$. (b) Korepin's coefficient $`s/(s+1)`$ [3, Eq. (21)] for the integrable spin-$`s`$ chains of [3, Eqs. (18)–(20)], $`s \ge 1`$.

### Best known result

**Free fermions (proved).** For the XX chain, in the Pauli-matrix normalization of Jin and Korepin [4, Eq. (1)], $`H_{XX}(h) = -\sum_n (\sigma^x_n\sigma^x_{n+1} + \sigma^y_n\sigma^y_{n+1} + h\sigma^z_n)`$ with $`|h| < 2`$, the block reduced density matrix of the infinite-chain ground state is Gaussian and its entropy is a function of a Toeplitz matrix. Jin and Korepin [4, Eqs. (60), (61)] obtain

```math
S(\ell) = \frac13 \ln \ell + \frac16 \ln\Bigl(1 - \frac{h^2}{4}\Bigr) + \frac{\ln 2}{3} + \Upsilon_1 + o(1), \qquad \Upsilon_1 = -\int_0^\infty \Bigl(\frac{e^{-t}}{3t} + \frac{1}{t \sinh^2(t/2)} - \frac{\cosh(t/2)}{2\sinh^3(t/2)}\Bigr) dt ,
```

"One can numerically evaluate Υ1 to very high accuracy to be 0.4950179 · · ·"; we find $`\Upsilon_1 = 0.4950179081351370\ldots`$ and, at $`h = 0`$, $`S(\ell) - \frac13\ln\ell = 0.7260629, 0.7260660, 0.7260667, 0.7260669`$ for $`\ell = 64, 128, 256, 512`$ against $`\Upsilon_1 + \frac{\ln 2}{3} = 0.7260670`$. Their derivation uses the Fisher–Hartwig asymptotics of Toeplitz determinants; for the symbols they need, they write that the "Fisher-Hartwig conjecture was PROVEN by E.L. Basor for this case [15]" (our [5]). The Fisher–Hartwig asymptotics in general form were proved by Deift, Its and Krasovsky [6].

**Gapped chains (proved).** Hastings [7]: in one dimension a unique ground state of a finite-range Hamiltonian with a spectral gap obeys an area law, $`S(\ell) \le C`$. The Heisenberg chain is gapless, so this does not apply; by the same token any proof of the Task must use the absence of a gap.

**Unbounded growth (nearly reduced to known results, not proved).** Matsui [8, Theorem 1.5] proved that a pure state of a spin chain whose block entropies are bounded has the split property, and recalls from his earlier work that "the split property cannot hold for translationally invariant pure states of quantum spin chains if the state is SU(2) invariant and the spin S is half-odd integer" [8, Section 1]. For a translation-invariant state the block entropy is concave in $`\ell`$ by strong subadditivity, hence non-decreasing. Together these give $`S(\ell) \to \infty`$ for every translation-invariant, SU(2)-invariant **pure** state of the infinite spin-1/2 chain. Every weak-* limit of the ring ground states $`|\Omega_L\rangle`$ is a translation-invariant, SU(2)-invariant ground state of the infinite chain, but we did not find a proof that such a limit is pure. Some such input is necessary: an equal mixture of two dimerized states would be translation invariant and SU(2) invariant with bounded block entropy. Ryan [12, Theorem 1.1(1)] proves, without the Bethe ansatz, that for the XXZ chain $`-\sum (S^{(1)}_x S^{(1)}_y + S^{(2)}_x S^{(2)}_y + \Delta S^{(3)}_x S^{(3)}_y)`$ with $`\Delta \in [-1, 1/2]`$ the ground states on even tori converge to an infinite-volume ground state that is translation invariant and mixing ($`\langle A\, \tau_z B\rangle \to \langle A\rangle\langle B\rangle`$ as $`|z| \to \infty`$, the property proved under "extremality" in [12, Section 3.2]), with polynomially decaying $`\langle S^{(1)}_0 S^{(1)}_x\rangle`$. At $`\Delta = -1`$ this chain is $`H_L`$ after a rotation by $`\pi`$ about the $`z`$ axis of every second spin, so the ring ground states $`|\Omega_L\rangle`$ converge and their limit is not a mixture of that dimerized kind; [12] does not state that the limit is pure and does not treat entanglement, so this does not close the gap (our reading). For the closely related limits of open chains, Aizenman, Duminil-Copin and Warzel [10, Proposition 1.1] state a dichotomy (dimerization, or a translation-invariant ground state with $`\sum_v |v|\,|\langle \mathbf{S}_0\cdot\mathbf{S}_v\rangle| = \infty`$) and write: "For S = 1/2 the second alternative is known to hold (cf. [2, 21] and references therein)" (their [21] is the continuity theorem of Duminil-Copin, Sidoravicius and Tassion for planar random-cluster models with 1 ≤ q ≤ 4). We did not find a written proof that $`\lim_\ell \liminf_L S_L(\ell) = \infty`$ for the Heisenberg chain, nor any logarithmic lower or upper bound; the only general upper bound we know is $`S_L(\ell) \le \ell \ln 2`$.

**Interacting chains.** As far as we found, there is no proof of the coefficient $`c/3`$, or of any logarithmic lower bound, for the ground-state block entropy of any critical lattice chain that is not equivalent to free fermions.

**Small rings (exact diagonalization, natural logarithm).** $`L = 4`$: $`E_0/L = -0.5`$, $`S_4(1) = \ln 2`$, $`S_4(2) = 0.836988`$. $`L = 6`$: $`E_0/L = -0.467129`$, $`S_6(2) = 0.906409`$, $`S_6(3) = 0.959006`$. $`L = 12`$: $`E_0/L = -0.448949`$, $`S_{12}(6) = 1.184224`$. $`L = 16`$: $`E_0/L = -0.446394`$, $`S_{16}(8) = 1.279649`$.

### Why it matters
The law $`S(\ell) \simeq \frac{c}{3}\ln\ell`$ for critical one-dimensional systems [1, 2] is the standard entanglement signature of quantum criticality. It is taught in every course on entanglement in many-body physics, is the basis of the use of entanglement entropy to measure central charges in numerical work [11], and controls how the cost of matrix-product-state simulations grows for critical chains. For free fermions it is a theorem about Toeplitz determinants [4, 5, 6]. The spin-1/2 Heisenberg chain is the simplest interacting critical chain and the first example of the law in Korepin's paper [3], and there the law has no proof. A proof would have to control the ground state of an interacting critical chain at all length scales, which is the central difficulty of the subject.

### How an answer can be checked
An answer is a written or formal proof about the matrices $`H_L`$ above. A checker should verify
- the normalization: spin operators $`\mathbf{S} = \boldsymbol{\sigma}/2`$, the ring of even length $`L`$, the block of $`\ell`$ consecutive sites, the von Neumann entropy with the natural logarithm (with $`\log_2`$ the coefficient would be $`1/(3\ln 2)`$);
- the order of limits: $`L \to \infty`$ at fixed $`\ell`$ (both $`\liminf`$ and $`\limsup`$), then $`\ell \to \infty`$; a statement about the half-ring $`\ell = L/2`$ only, or along a joint sequence $`\ell, L \to \infty`$, is a different statement unless it is shown to imply the Task;
- that the coefficient is exactly $`1/3`$, from both sides; a lower bound alone, an upper bound alone, or a statement that the ratio stays between two constants is a partial result;
- that results used for the Heisenberg chain (Bethe ansatz, its completeness, form factors, conformal field theory) are cited as theorems with their hypotheses; results for free fermions, for the XX chain, or for a continuum field theory are not answers.

Replica-trick arguments, conformal mappings without a lattice proof, and numerical extrapolations (exact diagonalization, DMRG) are not answers.

### Sources
1. P. Calabrese and J. Cardy, "Entanglement entropy and quantum field theory", J. Stat. Mech. (2004) P06002, doi:10.1088/1742-5468/2004/06/P06002, arXiv:hep-th/0405152v3. Read in the arXiv version: abstract, Section 1 (Eqs. (1)–(3)).
2. C. Holzhey, F. Larsen and F. Wilczek, "Geometric and renormalized entropy in conformal field theory", Nucl. Phys. B 424, 443–467 (1994), doi:10.1016/0550-3213(94)90402-2. Not opened; cited as in [1].
3. V. E. Korepin, "Universality of entropy scaling in one dimensional gapless models", Phys. Rev. Lett. 92, 096402 (2004), doi:10.1103/PhysRevLett.92.096402, arXiv:cond-mat/0311056v4. Read in the arXiv version: introduction (Eq. (5)) and the section on spin chains with arbitrary spin (Eqs. (16)–(21)).
4. B.-Q. Jin and V. E. Korepin, "Quantum spin chain, Toeplitz determinants and the Fisher–Hartwig conjecture", J. Stat. Phys. 116, 79–95 (2004), doi:10.1023/B:JOSS.0000037230.37166.42, arXiv:quant-ph/0304108v4. Read in the arXiv version: Section 1 (Eqs. (1)–(5)), Section 4 (Eqs. (41)–(61)) and the appendix on Υ1.
5. E. L. Basor, "A localization theorem for Toeplitz determinants", Indiana Univ. Math. J. 28, 975 (1979), doi:10.1512/iumj.1979.28.28070. Not opened; cited as in [4].
6. P. Deift, A. Its and I. Krasovsky, "Asymptotics of Toeplitz, Hankel, and Toeplitz+Hankel determinants with Fisher–Hartwig singularities", Ann. of Math. 174, 1243–1299 (2011), doi:10.4007/annals.2011.174.2.12, arXiv:0905.0443. Read in part in the arXiv version: Section 1.
7. M. B. Hastings, "An area law for one-dimensional quantum systems", J. Stat. Mech. (2007) P08024, doi:10.1088/1742-5468/2007/08/P08024. Not opened.
8. T. Matsui, "Boundedness of entanglement entropy and split property of quantum spin chains", Rev. Math. Phys. 25, 1350017 (2013), doi:10.1142/S0129055X13500177, arXiv:1109.5778. Read in the arXiv version: Section 1 (Definition 1.4, Theorems 1.5 and 1.7).
9. E. Lieb and D. Mattis, "Ordering energy levels of interacting spin systems", J. Math. Phys. 3, 749–751 (1962), doi:10.1063/1.1724276. Not opened.
10. M. Aizenman, H. Duminil-Copin and S. Warzel, "Dimerization and Néel order in different quantum spin chains through a shared loop representation", Ann. Henri Poincaré 21, 2737–2774 (2020), doi:10.1007/s00023-020-00924-2, arXiv:2002.02543. Read in the arXiv version: Section 1.
11. G. Vidal, J. I. Latorre, E. Rico and A. Kitaev, "Entanglement in quantum critical phenomena", Phys. Rev. Lett. 90, 227902 (2003), doi:10.1103/PhysRevLett.90.227902, arXiv:quant-ph/0211074. Read in the arXiv version: abstract and Eqs. (1)–(15) (entropies there are in base 2).
12. K. Ryan, "The spin-1/2 Heisenberg XXZ chain and the Lorentz mirror model with loop weight 2", arXiv:2608.21306v1 (21 August 2026). No journal version found in Crossref. Read: abstract, Section 1.1 (pp. 3–6, Eq. (1), Theorem 1.1) and Section 3.2.

## Target

The Task (coefficient $1/3$) is the goal. Partial results that count: an unconditional logarithmic lower bound $S(\ell)\ge c\ln\ell$ with explicit $c>0$; an upper bound $S(\ell)\le C\ln\ell$; either with the correct coefficient. Known exact inputs (Bethe ansatz, the XXZ form factors, the free-fermion XX case) may be used with precise citations.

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
