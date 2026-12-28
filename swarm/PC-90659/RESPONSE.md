**Lean formalization update (power rate).** The materials now include a Lean 4 file, checked by the Lean kernel and the official `lake comparator`, that proves a power rate for the Gell-Mann–Brueckner expansion of physical jellium: .

- `physical_jellium_gmb_rate : Jellium.GMBRate`: the thermodynamic energy satisfies |e(r_s) − e_HF(r_s) − A log r_s − C| ≤ K r_s^{1/650} for all small r_s > 0. The constants K and the starting radius are existential. The proof uses only `propext`, `Quot.sound` and `Classical.choice`.
- The same file proves the momentum-integral part of the next-order term unconditionally, with coefficient α(7π²/6 − 12 log 2 − 1)/(4π³). It also proves that the next-order statement is *equivalent* to the bound e(r_s) − e_HF(r_s) − (momentum integral) = O(r_s).
- That bound is reduced in Lean to two explicit finite-dimensional estimates: a determinant upper bound for a finite trial state, and a pressure/determinant lower bound. These two estimates are not yet formalized. So the r_s log r_s order and the absence of an r_s log² r_s term are **formalized only conditionally**. The written proof in this solution is unchanged.

`NOTES.md` in `lean/` lists every declaration, the exact missing estimates and the checker output. The Lean statement files (`Jellium.lean`, `JelliumGMB.lean`, `JelliumNext.lean`, `Challenge.lean`) define the physical energy and the three targets.

/recheck
