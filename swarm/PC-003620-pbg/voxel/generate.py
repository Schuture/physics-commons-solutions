"""Optional floating-point search step. Certificates must pass verify.sh separately."""

from fractions import Fraction as F
from pathlib import Path
import json, sys, subprocess, zlib
import moments


def generate(case, tmp):
    cfg = json.loads((case / "case.json").read_text())
    moments.make(cfg, tmp)
    h, d = cfg["H"], cfg["D"]
    mu = float((F(cfg["index"]) ** 2 + 1) / 2)
    for binary, key, coeff in [("mag", "kA", "mag"), ("field", "kB", "trial")]:
        lam, steps = cfg["numerical"][key]
        args = [2 * h, h, d, *cfg[key], lam, mu, steps, cfg["numerical"]["fft"]]
        name = tmp / (coeff + ".bin")
        subprocess.run(
            [tmp / binary, tmp / "eps.bin", name],
            input=(" ".join(map(str, args)) + "\n").encode(),
            check=True,
        )
        (case / (coeff + ".z")).write_bytes(zlib.compress(name.read_bytes(), 5))
        name.unlink()
    import verify

    verify.run(case, tmp, True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions required")
    generate(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
