#!/usr/bin/env python3
"""
Master reproduction driver for PC-003180:
  Origin of Apparent Flattening in the Nanohertz Binary Gravitational-Wave Spectrum.

Run cleanly on a single core via:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py
"""

import time
import spectral_leakage_kernel
import physical_smbhab_spectra
import unified_attribution_identifiability


def main():
    t0 = time.time()
    print("=" * 78)
    print("STEP 1/3: Spectral-Leakage Kernel, IR-Cutoff Bifurcation & Turnover Amplification")
    print("=" * 78)
    spectral_leakage_kernel.run()

    print("\n" + "=" * 78)
    print("STEP 2/3: Exact Peters-Mathews Eccentric & Environmental Hardening Spectra")
    print("=" * 78)
    physical_smbhab_spectra.run()

    print("\n" + "=" * 78)
    print("STEP 3/3: Discreteness, Real NG15 Bayesian Attribution & Future Identifiability")
    print("=" * 78)
    unified_attribution_identifiability.run()

    print(f"\nALL PC-003180 ANALYSES COMPLETED SUCCESSFULLY in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
