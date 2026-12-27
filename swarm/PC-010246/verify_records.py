"""Check the PC-010246 public source inventory and the included log files offline.

Pass --original DIRECTORY to compare the excerpts to the original submission.
DIRECTORY can be the three-file submission or the four-file published folder.
The source link is in SESSION.md. No external packages are needed.
"""

import argparse
from hashlib import sha1, sha256
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
RECORDS = BASE / "records"
COMMIT = "bd9a6655b6cf9950e1d1d3ad79672a7fe2e561ba"
TREE = "960caee75ff27e129cb3d1575b89b426735dc500"


def require(test, description):
    if not test:
        raise SystemExit("FAILED: " + description)


def git_id(kind, data):
    return sha1(f"{kind} {len(data)}\0".encode() + data).hexdigest()


def check_records(original=None):
    tree = json.loads((RECORDS / "published-tree.json").read_text(encoding="utf-8"))
    require(tree["commit"] == COMMIT and tree["directory"] == "swarm/PC-010246",
            "source commit and path")
    entries = tree["entries"]
    payload = b"".join(
        (e["mode"] + " " + e["path"]).encode() + b"\0" + bytes.fromhex(e["sha"])
        for e in entries
    )
    require(git_id("tree", payload) == tree["tree"] == TREE, "Git directory identifier")
    print(f"[PASS] Published directory {TREE} ({len(entries)} files).")

    manifest = (RECORDS / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    names = set()
    for line in manifest:
        digest, name = line.split("  ")
        require(Path(name).name == name and name not in names, "manifest filename")
        names.add(name)
        require(sha256((RECORDS / name).read_bytes()).hexdigest() == digest, name)
        if name.startswith("revision-"):
            require(name == "revision-" + digest[:16] + ".txt", "log version")
    require(names == {p.name for p in RECORDS.iterdir() if p.name != "SHA256SUMS"},
            "all records listed")
    print(f"[PASS] SHA-256 for {len(names)} records.")

    logs = sorted(RECORDS.glob("revision-*.txt"))
    require(len(logs) == 2, "both revision logs present")
    last = max(logs, key=lambda p: p.read_bytes().splitlines()[0])
    final = last.read_text(encoding="utf-8").splitlines()
    require(final[-1] == "[exit 0]", "last check succeeded")
    for index, filename in [(-3, "solution.md"), (-2, "verify_constants.py")]:
        digest = sha256((BASE / filename).read_bytes()).hexdigest()
        require(final[index] == f"{digest}  {filename}", "final logged digest for " + filename)
    print("[PASS] Manuscript and numerical script match the final logged run.")

    if original is None:
        return
    for e in entries:
        p = original / e["path"]
        if e["path"] == "README.md" and not p.exists():
            continue
        data = p.read_bytes()
        require(len(data) == e["size"] and git_id("blob", data) == e["sha"], e["path"])
    snippet = (RECORDS / f"published-{COMMIT[:12]}.txt").read_bytes()
    for filename, start, end in (("result.json", 7, 21), ("solution.md", 742, 752)):
        lines = (original / filename).read_bytes().splitlines(keepends=True)
        span = b"".join(lines[start - 1:end])
        require(span and span in snippet, f"{filename} lines {start}-{end}")
    print("[PASS] Source files and both verbatim excerpts match.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, help="path to the original source folder")
    check_records(parser.parse_args().original)
