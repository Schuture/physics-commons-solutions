"""Locations for local replay. Generated files stay separate from the archive."""
import os
from pathlib import Path

CODE = Path(__file__).resolve().parent
ARCHIVE = CODE.parent / "data"
TMP = Path(os.environ.get("PC_WORK", ".tmp/PC-003788")).resolve()
DAT = TMP / "data"


def prepare():
    DAT.mkdir(parents=True, exist_ok=True)
