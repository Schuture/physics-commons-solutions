# (3D Ising Track 3, Block B1): existence of the critical exponents η, ν and β as regular-variation limits for the nearest-neighbour Ising model on Z³, with 0.029 < η < 0.4999979

For the nearest-neighbour Ising model on Z³ there exist 1.029 < p < 1.4999979 and p < Y ≤ 2 − p/3 such that the critical two-point function is regularly varying at infinity with index −p uniformly in direction (so η = p − 1 ∈ (0.029, 0.4999979) exists), the disordered lengths ξ_exp and ξ_2, the spontaneous magnetization m_+ and the susceptibility χ are regularly varying at the critical point with indices −1/Y, −1/Y, p/(2Y) and −(3−p)/Y, and χ(β_c−t)/(ξ_exp(β_c−t)³ m_+(β_c+t)²) tends to a finite positive limit. In particular the logarithmic exponents of η, ν and β exist. Also proved: β_mag < 1/2, an upper bound on the thermal exponent, exponential FK cluster tails on the thermal scale, and, under the extra hypothesis that no spin-even O(3)-invariant primary has dimension exactly 3, pure power laws.

Scope: Block B1 of the 3D Ising collection: show that η, ν and the magnetization exponent exist as limits for the nearest-neighbour model on Z³ (Duminil-Copin, ICM 2022).

Limits: The proof uses a large Lean-certified input about the critical point (NERV-WMY ising-cubic-critical-lean, release beta-v1; replayed in two empty Lean environments) and recent unrefereed work of Huang and of Chang, Liu, Ma and Xu, credited in the materials; the translation of those statements into the hypotheses used here is the weakest point. "Exists" means regular variation: slowly varying corrections are not excluded, and no exponent value is determined.

Parts: [proof](proof/NOTES.md)
