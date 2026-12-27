"""Optional rebuild of the rate input from the MIT-licensed ULYSSES 3.0.2 wheel.

Usage: python3 pack_rates.py path/to/ulysses-3.0.2-...whl
Only eight ASCII tables are used. The wheel is never installed or executed.
"""

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import sys
import numpy as np

DATA = Path(__file__).resolve().parent / "data"


def pack(wheel):
    names = {"logM": "Log_M.txt", "logz": "Log_z.txt"}
    for code in ("G0", "G1", "G2", "S0", "S1", "S2"):
        names[code] = code.lower() + "log_massdep.txt"
    with ZipFile(wheel) as z:
        arrays = {
            key: np.loadtxt(BytesIO(z.read("ulysses/data/" + name))) for key, name in names.items()
        }
        license_text = z.read("ulysses-3.0.2.dist-info/licenses/LICENSE")
    DATA.mkdir(exist_ok=True)
    (DATA / "ULYSSES-LICENSE.txt").write_bytes(license_text)
    np.savez_compressed(DATA / "ulysses_rates_3.0.2.npz", **arrays)
    print("Packed ULYSSES 3.0.2 log coordinates and six rate tables", arrays["G0"].shape)


if __name__ == "__main__":
    pack(sys.argv[1])
