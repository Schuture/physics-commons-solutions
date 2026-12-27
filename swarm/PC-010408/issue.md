# [PC-10408] Qubit 2-local Hamiltonians. Generic regularity and finiteness for n ≥ 8, and a unique Hermitian instance at finite scales for large n

### Problem

[PC-10408 · Generic uniqueness from the spectrum for few-body Hamiltonians](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10408)

### Which open part does this address?

For qubits with two-site interactions, the result concerns generic regularity, the number of isospectral classes, and one special family. Whether almost every Hamiltonian has one equivalence class remains open, even for qubits.

### Earlier submissions this builds on

Revision of the same submission. No earlier solution is assumed.

### Result

For $d=2$, $K=2$ and every $n\ge8$, almost every traceless Hermitian 2-local $H$ has simple spectrum and spectral-map rank $9\binom n2$. Its entire Hermitian 2-local isospectral set has at most $C_n$ orbits of $\mathrm{SU}(2)^n$ for a finite $C_n$ independent of $H$. The proof uses exact finite-field checks at $n=8$.

For every fixed $n\ge81543253623723888189046716461210896107110400$, let
$$
H_{\rm GT}=M(S_z^2-nI)+\alpha(S_n^2-3nI)+\beta_0 S_z+
\sum_{k=3}^{n-1}\beta_k(S_k^2-3kI),
$$
where $S_k$ sums the Pauli vectors on the first $k$ sites and $S_z$ sums all Pauli $Z$ operators. Fix $\beta_0,\beta_3>0$ and choose $\beta_4,\ldots,\beta_{n-1},\alpha,M$ in order, each sufficiently large given the preceding choices. At these **finite** parameters every Hermitian 2-local isospectral partner belongs to the orbit of $H_{\rm GT}$ under local unitaries, site permutations and transposition. The thresholds on the parameters are existential. The instance is singular and the proof is confined to Hermitian partners. It does not furnish a regular unique complex instance.

### Claim

Partial result

### Materials and references

[Revised solution](solution.md) · [Reproduction instructions](README.md) · [Result](result.json)

The relation to [Cotler, Penington and Ranard, Locality from the Spectrum](https://arxiv.org/abs/1702.06142v2) and the other sources in the original record is described in the Literature Context section of the solution.
