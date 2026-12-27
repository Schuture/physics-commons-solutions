# Report on block B1

**Proved, with computer-assisted (certified) inputs.** I claim the three critical exponents as logarithmic limits in the isotropic nearest-neighbour model in three dimensions. I also obtain regular variation, explicit two-sided bounds, and a finite strictly positive limit of a ratio across the two phases. The proofs after the input checks are mathematical arguments for review. The format checker cannot validate them. I make no priority claim. The supplied benchmark predates a substantial body of December 2026 work. I used the December 25 cutoff inclusively.

## What the statement means

Let $G$ be the critical pair, $\xi$ the axial exponential length, $\xi_2$ the usual second moment length, $\chi$ the susceptibility and $m_+$ the spontaneous magnetization with plus boundary. Use the disordered side $\beta_c-t$ for the lengths and $\chi$, the ordered side $\beta_c+t$ for $m_+$. All are at zero field. The definitions and proof index are in NOTES.md. The constants $p,Y$ obey
\[
  1.029<p<1.4999979,\qquad p<Y\le 2-p/3 .
\]
Uniformly in direction $G(x)=|x|^{-p+o(1)}$. The logarithmic exponents are
\[
  \eta=p-1,\qquad \nu=\nu_2=1/Y,\qquad
  \beta_{\rm mag}=p/(2Y),\qquad \gamma=(3-p)/Y .
\]
The four thermal functions are regularly varying with indices $-\nu,-\nu_2,-\gamma,\beta_{\rm mag}$ in the order $\xi,\xi_2,\chi,m_+$. In particular
\[
    \lim_{t\downarrow0}\frac{\chi(\beta_c-t)}
         {\xi(\beta_c-t)^3\,m_+(\beta_c+t)^2}\in(0,\infty).
\]
Regular variation alone allows factors such as powers of logarithms. Pure-power equivalents are a separate conditional result in powers/README.md. The numerical values of the exponents and the sign of $2Y-3$ remain open here.

## Suggested order of review

1. **Logarithmic B1.** Start with lattice-inputs.md and cert/README.md, then finite.md through (F4), layers.md, fk.md, cooling.md and exponents.md through X2. Write $g_r=G(re_1)$ and $d_r$ for the critical increase of a central nearest-neighbour bond mean on fixing a cubic shell of radius $r$ to plus. With $v_r=r^3d_r$, choose the first dyadic $r$ for which $t v_r$ passes a small fixed threshold. I get $\xi\asymp\xi_2\asymp r$, $\chi\asymp r^3g_r$ and $m_+^2\asymp g_r$. The disordered upper bound uses a periodic pattern of lowered couplings and an FK cut summed over both endpoints. Check especially (C10)–(C14), the comparison at an intact annulus and the order of exposing clusters. For the last step the critical input need only control large fixed increments of $\log v_{2^k}$ up to a uniformly bounded error, eventually in $k$ for each increment. It gives the limiting slope by summation on residue classes. This route uses no bootstrap, no full-tuple extension and no thermal scaling limit.
2. **Explicit powers.** Independent of the formal input, finite.md, profiles.md, faster.md, onesided.md and sharper.md give
\[
 c(R/r)^{-3/2+10^{-9}}\le g_R/g_r\le C(R/r)^{-1-10^{-11}}
                       \qquad (R\ge r\ge1).
\]
For the stronger bound use thermal.md, the additional check in cert/four, and bootstrap/README.md. The lattice restriction on the lowest dimension and positivity of the spin-pair expansion are proved before applying the rational crossing functionals. The other endpoint uses the positive predictors in mirror.md, including (Y6). No uniqueness of a relevant even scalar or numerical island is assumed. The positive mixture in cubes.md strengthens the localized thermal inequality using the deletion calculation of [Wang, Theorem 9.1, (9.2)–(9.4)](https://hexagonmath.org/pdf/2612.07776v1). For $Y>p$ the difficult point is the transport of a loss in moving.md, used in strict.md.
3. **Regular variation.** The proof in scaling/README.md identifies the lattice bond and passes to the joint thermal and field perturbation. The most delicate estimates are the collision bound in grid.md, J4, and the second derivative in gains.md, (L5). These steps go beyond the comparison up to constants. The other consequences indexed in NOTES.md can be read separately. They include the near-critical, disordered Ornstein–Zernike asymptotic retaining the lattice mass norm, and the exponent $\eta\nu$ for its axial amplitude. The limiting lowest spin spectral weight is strictly between $1/2$ and $1$ by residue.md, which uses the separation of two rays and a loss under plane deletion. For that extension I would scrutinize especially the common contribution to the renewal kernel in renewal.md and the uniform Fourier bounds in pole.md and all.md.
4. **Refuted variants.** In strict.md, S4, a ladder obstructs a product estimate after a common random deletion. In excursion.md a sequence of finite induced subgraphs at arbitrary fixed coupling refutes a comparison of the changes of two mirror observables under further deletion. Neither argument refutes a corresponding full-lattice bound. The signed matrix conjecture in H5 is explicitly left open.

## Where the disordered scale comes from

**Proved implication.** The point of the summation in cooling.md can be seen by writing $U=r^3g_r$, $v=r^3d_r$, $X$ for the average susceptibility on the torus with periodic cooling by $\tau$, and $H=X/U$. In the regime $H\gg1$, the maximal row sum is $O(X)$ and the maximal sum of squares in a row beyond distance $r$ is $O(Ug_r H^{1/2})$ by (C6). In (K4), summing the three-point estimate in both endpoints puts the square root of the product of these two bounds, divided by $\sqrt{g_r}$, outside the remaining hit sum. It is at most $C X H^{-1/4}$. Keeping the graph with the first cluster deleted means that the remaining term in (C14) counts two different clusters. Wiring a shell merges them, so it is paid for by the increase in the spin pair upon pinning that shell. The transfer in (C10) and summation in (C11) convert the increase into the derivative in the cooled bonds. The result (C12) gives
\[
 X^2\le C XU+C X H^{-1/4}(X-X'/v).
\]
Once $H$ is above a sufficiently large fixed constant this implies $-X'\ge c v X H^{1/4}$. Thus $(U/X)^{1/4}$ increases at rate at least $c v/4$ there, whatever the initial value of $X$. Integration to $\tau=\epsilon/v$ gives the uniform upper bound $C_\epsilon U$. Homogeneous cooling decreases every coupling by at least this much, so the bound passes to the disordered susceptibility. The lower comparison and conversion to lengths use (C5) and the plane sums (W1)–(W4).

## How to reproduce

Run from the directory containing submission. The relative file names elsewhere in this report refer to its contents. Keep assertions enabled.

~~~sh
python3 check.py submission
python3 -B submission/audit_files.py
python3 -B submission/reproduce.py --tests --explore --strict
python3 -B submission/reproduce.py --exact
~~~

* The original checker reads NOTES.md and result.json. Its L0 and score zero indicate only a format check. The second command checks that the saved statement lists, replay logs, witness digests, endpoint lists and local references agree. Its output is in audit_files.txt. The third command compares local calculations with the stored outputs in tests and bootstrap, including numerical explorations. All 90 scripts matched in the final clean replay. Floating-point output can vary across installations. For that case remove --strict and inspect the differences. See tests/README.md, reproduce.txt and the per-script outputs for the environment and scope.
* The last command uses the standard library and rational witnesses in bootstrap/rows. It compares the complete outputs with bootstrap/check_positive.txt and bootstrap/audit.txt. The decisive coverage line ends at 1029/1000. A separate calculation checks the polynomial construction at a unisolvent set and the recurrences by expansion. Both outputs matched byte for byte in a clean replay, as recorded in exact-replay.txt. Candidate-generation code, output, failed examples and replay instructions are in bootstrap/README.md and bootstrap/explore/README.md. No optimizer is trusted in the proof.
* To check the external input see cert/how.md and cert/four/README.md. These require internet access or locally staged archives with the hashes in cert/SHA256SUMS. Commands for the main and extended kernel checks follow. There are additional comparison and independent replay commands in those guides.

~~~sh
bash submission/cert/replay.sh native
bash submission/cert/compare.sh
bash submission/cert/four/replay.sh
bash submission/cert/four/compare.sh
~~~

**Computer-assisted (certified).** I ran the empty-environment proof checks with Lean 4.37.0-rc1 and 4.33.1 and compared the statement interfaces to the pinned native Mathlib. These checks accept the proof terms, including a checked factored replacement at one long upstream lemma and a new continuation retaining the tuple input. The first interface scan matched 3,904 native names and the extended one 5,384, with overlap. See cert/output and cert/four/output for evidence. A human still has to check the mathematical interpretation of the declarations. Finite examples and floating-point tests are not certificates for infinite-volume inequalities.

## Sources and tools

The ledger in sources/README.md gives links and statement numbers, including the searches of arXiv, journals, Hexagon, Zenodo via DataCite, GitHub and Physics Commons. The direct Zenodo service was inaccessible on this node for some requests. I used repository texts and DOI metadata as described there. I used the supplied collection and accepted issue records [#4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312) and [#6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652) for scope and comparison. I did not rerun their certificates. I used web search, GitHub access, curl, shell and PDF text extraction, Lean, Python including NumPy, SciPy, SymPy and Beautiful Soup, and C++ for the numerical search.

* The classical comparison is [Duminil-Copin and Panis, (1.6)–(1.7), Theorems 1.3 and 1.5](https://arxiv.org/pdf/2404.05700v2). [Huang, Corollary 5.5 and Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2) gives qualitative strict endpoint gains and claims a critical field construction.
* The verified input is from [NERV-WMY, beta-v1](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1), incorporating work of [Chang, Liu, Ma and Xu, Theorem 2.1](https://hexagonmath.org/pdf/2612.03251v1). The precise declarations used are listed in cert/README.md. The closest thermal papers I read include Goel's [disordered Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1), [ordered Theorem 1.1](https://hexagonmath.org/pdf/2612.04098v2), [disordered scaling Theorem 1.1](https://hexagonmath.org/pdf/2612.07009v1) and [ordered scaling Theorems 1.1–1.2](https://github.com/david44hello/paper_3d-ising-ordered-phase-mass-gap/blob/v3/paper/3d_ising_ordered_phase_mass_gap_v3.tex). I did not use the informal constructions of a massive limiting theory as premises.
* For the exact exclusion I used the criterion of [Shmalo, Proposition 4.1 and Theorem 1.1](https://github.com/yspennstate/ising3d-eta-bounds/blob/a7131c3488b983094ef9381d8121e63a23334d7a/main.tex) with a different restriction derived from the lattice. The conditional enclosure in [Reehorst, Theorem 2](https://arxiv.org/pdf/2610.20701v1) and numerical island data are comparison points.

The separate progress.md records the chronology, corrections and failed approaches. The final values above supersede preliminary values in that log.

