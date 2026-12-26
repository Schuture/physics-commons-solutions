"""Reproduce the original dimensionless SOS checks, one job at a time."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def run(script, *options, cwd=HERE):
    subprocess.run([sys.executable, str(HERE / script), *options], cwd=cwd, check=True)


if __name__ == "__main__":
    # The supplied check_kmc_ratio.py is unchanged. Stage its historical
    # output directory under a private working directory, then collect it.
    with tempfile.TemporaryDirectory(dir=HERE) as work:
        out = Path(work) / "submission" / "PC-002639"
        out.mkdir(parents=True)
        run("check_kmc_ratio.py", cwd=work)
        name = "results_sos_kmc_ds1p6.json"
        shutil.copyfile(out / name, HERE / name)
    run("sos_kmc_smooth.py")
    run("two_hop_dw.py", "--rough-sos")
