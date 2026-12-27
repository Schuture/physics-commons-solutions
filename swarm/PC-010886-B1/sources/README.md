# Source and verification ledger

The cutoff is December 25, 2026 inclusive. I checked the text of the cited statements myself. The precise citations used at each step are in the corresponding proof files. Reading a theorem statement is distinct from checking its proof. In particular the December 2026 preprints include strong claims about the limiting theory. I claim no priority over those works. I use their ideas, but the only large external December proofs taken as certified premises here are those specified in the [kernel replay](../cert/how.md) and [its extension](../cert/four/README.md).

## Collection, scope and search

* I read the supplied collection and prior accepted issue records and looked at the [Physics Commons collection](https://openrsi.foundation/openrsi-physics/ising-3d/) and [issue tracker](https://github.com/OpenRSI-Foundation/physics-commons). [#4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312) and [#6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652) concern prior Track 2 work. I did not rerun those certificates. [#4785](https://github.com/OpenRSI-Foundation/physics-commons/issues/4785) and [#5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389) concern neighbouring blocks. This submission studies isotropic nearest-neighbour B1.
* I used arXiv, journal pages, GitHub including repository files and issues, the Hexagon index and the Zenodo records via DataCite. Searches included critical two-point estimates, exponent existence, thermal and field scaling limits, susceptibility and length comparison, switching, non-Gaussianity, bootstrap certificates and mass asymptotics. The two search aids here contain title-level leads, including papers I did not use. Neither list is a bibliography of proven inputs, nor is either exhaustive. The direct Zenodo service returned access errors on this node. The DataCite DOI metadata and linked repository texts were useful independently.
* [catalog.py](catalog.py) queries [Hexagon](https://hexagonmath.org/search?q=ising) and filters the date and title. [zenodo.py](zenodo.py) reads a saved JSON response or queries [DataCite](https://api.datacite.org/dois?query=titles.title%3A%28Ising%29+AND+created%3A%5B2026-12-01+TO+2026-12-25%5D&page%5Bsize%5D=1000) for December Ising titles and selects Zenodo records. [catalog.txt](catalog.txt) and [zenodo.tsv](zenodo.tsv) give the results used for discovery. Dates in the latter are record creation and issue dates where available. Live indexing and version aggregation can change both lists. Dates are not inferred from the order in search results.

~~~sh
python3 -B submission/sources/catalog.py
python3 -B submission/sources/zenodo.py
~~~

The first uses curl and Beautiful Soup, the second curl and the Python standard library. The exact proof scripts and the local numerical tests use neither live catalogue.

## Published background and arXiv texts

I opened the papers themselves. Here are locations for the results used or compared. The links fix versions where this matters for the numbering.

| Topic | Text and location |
|---|---|
| Benchmark and prior exponent bound | [Duminil-Copin and Panis, (1.6)–(1.7), Theorems 1.3 and 1.5](https://arxiv.org/pdf/2404.05700v2) |
| Critical state | [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.5, Proposition B.1](https://arxiv.org/pdf/1311.1937v3) |
| Subcritical decay and sharpness | [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050v3) and [Aizenman, Barsky and Fernández, §3 (3.5)–(3.17)](https://doi.org/10.1007/BF01007515) |
| Axial bounds, reflection and switching | [Aizenman and Duminil-Copin, Proposition 5.1, Theorem 5.6, Proposition A.3](https://arxiv.org/pdf/1912.07973v4) |
| Rotation | [Qiu, Theorem A, Theorem 4.3, Corollary 4.4](https://arxiv.org/pdf/2611.35889v1) |
| Boundary fields of arbitrary sign | [Ding, Song and Sun, Theorem 1.1 and Corollary 1.3](https://arxiv.org/pdf/2107.09243v3) |
| FK connections | [Li, Mei and Xia, Corollary 1.2, Proposition 1.3, Theorem 1.4 (1.3)](https://arxiv.org/pdf/2612.27027v2) |
| Field derivatives | [Camia, Jiang and Newman, Erratum, Theorem 1 (4), Lemma 1 (8)](https://arxiv.org/pdf/2611.09151) correcting the use of [(43) in the original](https://arxiv.org/pdf/2207.12247) |
| Analyticity | [Ott, Theorem 1.3 and Corollary 1.4](https://arxiv.org/pdf/1905.12928) and [D'Alimonte and Gassmann, Theorem 1.2 and Corollary 1.4](https://arxiv.org/pdf/2610.23843v1) |
| Fixed-temperature mass and path cutting | [Campanino, Ioffe and Velenik, Theorems A and B and (2.1)–(2.4)](https://arxiv.org/pdf/math/0111274) |

## December work closest to B1

* [Huang, Corollary 5.5 and Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2) gives qualitative strict spin gains and claims construction of the conformal critical field. I also used the earlier [one-bubble paper, Propositions 3.1–3.2, Theorem 4.2](https://hexagonmath.org/pdf/2612.01421v1) and checked [v1, Lemma 2.3](https://hexagonmath.org/pdf/2612.02399v1). Other nearby strict estimates include [Wang, Theorem A and Lemma 4.2](https://hexagonmath.org/pdf/2612.02303v2) and [Hübner, Theorem 1.1](https://hexagonmath.org/pdf/2612.02410v2). See also [Zahid, Lemmas 4.1–4.2 and (4.11)–(4.14)](https://hexagonmath.org/pdf/2612.02821v1) for related estimates.
* [Chang, Liu, Ma and Xu, Theorem 2.1](https://hexagonmath.org/pdf/2612.03251v1) and [NERV-WMY, beta-v1](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1) are crucial. I used the latter proof export, including part of the former group's work. [The dictionary](../cert/README.md) lists the exact inputs by declaration number. The proof export is large. [SHA256SUMS](../cert/SHA256SUMS), download scripts, kernel submissions, full expressions, constructor lists and logs make the two replays possible without relying on a moving branch.
* For logarithmic laws see Goel's [disordered Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1), [ordered Theorem 1.1](https://hexagonmath.org/pdf/2612.04098v2) and [ordered length Theorem 1.1 and Remark 1.4](https://hexagonmath.org/pdf/2612.04100v2). The present proof of the disordered comparison works directly from A1–A4. For magnetic and hyperscaling bounds see [Goel, Theorems 1.2–1.3](https://hexagonmath.org/pdf/2612.03270v3) and [Wang, Theorems 1.2, 1.3 and 9.1](https://hexagonmath.org/pdf/2612.07776v1).
* For regular variation, the closest constructions I read are Goel's [disordered Theorem 1.1](https://hexagonmath.org/pdf/2612.07009v1), [Theorem 1.1(c) of the scattering paper](https://hexagonmath.org/pdf/2612.07015v1), [ordered positive-field Theorem 1.1](https://github.com/david44hello/paper_3d-ising-below-critical-field-particles/blob/v1/paper/3d_ising_below_critical_field_particles_v1.tex) and [ordered zero-field Theorems 1.1–1.2, v3](https://github.com/david44hello/paper_3d-ising-ordered-phase-mass-gap/blob/v3/paper/3d_ising_ordered_phase_mass_gap_v3.tex). The latter has [Zenodo DOI 25626609](https://doi.org/10.5281/zenodo.25626609) dated December 25. I used the LaTeX version at that tag, which differs from the earlier title in some indices. See [scaling](../scaling/README.md) for the independent steps required here.

## Comparison with the bootstrap literature

* For radial blocks I consulted [Hogervorst and Rychkov, (2.19), (3.1)–(3.3), (3.7), (3.12)–(3.13)](https://arxiv.org/pdf/1303.1111). The [graded decomposition](../bootstrap/graded.md) and [radial recursion](../bootstrap/blocks.md) are included in the proof, allowing continuous dimension.
* I read [Shmalo, Theorem 1.1 and Proposition 4.1](https://github.com/yspennstate/ising3d-eta-bounds/blob/a7131c3488b983094ef9381d8121e63a23334d7a/main.tex) and the verifier. This was the closest finite exclusion method I found. I use the criterion and implement a different set of witnesses for the lattice restriction from [thermal.md](../thermal.md). I did not use Shmalo's numerical witnesses.
* [Reehorst, Theorem 2, §2 (a)–(d), (8.3), §10 and Appendix G](https://arxiv.org/pdf/2610.20701v1), [El-Showk et al., §5.2 Fig. 5](https://arxiv.org/pdf/1203.6064), [Kos, Poland, Simmons-Duffin and Vichi, Fig. 1](https://arxiv.org/pdf/1603.04436v1) and [Chang et al., Table 6](https://arxiv.org/pdf/2411.15300v2) are comparison sources. I did not rerun Reehorst's [deposit](https://doi.org/10.5281/zenodo.21708207), or take the numerical islands as inputs. The hypotheses needed to identify the particular limiting field with an island remain open here.

## Additional leads

* For an exploratory sign test I looked at [Shmalo, Theorem 1 on six spins](https://github.com/yspennstate/the-inverse-covariance-matrix-of-six-spins-in-a-ferromagnetic-ising-model/blob/main/main.tex), [December 25 record](https://doi.org/10.5281/zenodo.25627200). I did not use that result. The small graph searches in [tests/explore](../tests/explore) prove no general conclusion for inverse covariance.
* The late metadata search also turned up [finite-distance mass](https://doi.org/10.5281/zenodo.25585990), [ordered low-energy spectrum](https://doi.org/10.5281/zenodo.25618769) and [ordered Ornstein–Zernike asymptotics](https://doi.org/10.5281/zenodo.25618790). I saw these as DataCite records. I do not rely on any theorem in those papers. The uniform asymptotics proved here concern the disordered side at zero field.
