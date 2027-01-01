"""Make a shallow checkout of each package revision in the pinned Lake manifest.

The argument is the root of the unmodified QS export. Reusing a directory is
allowed only if its revision is already correct and its tracked files are clean.
"""

from pathlib import Path
import json
import subprocess
import sys

from lean_inputs import GIT_TREE, tree_digest


def git(where, *args):
    return subprocess.run(
        ["git", "-c", "gc.auto=0", *args], cwd=where, check=True, text=True,
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE
    ).stdout.strip()


def main(folder):
    folder = folder.resolve()
    if tree_digest(folder, folder).hex() != GIT_TREE:
        raise SystemExit("Expected the pinned, unmodified upstream export")
    manifest = json.loads((folder / "lake-manifest.json").read_text(encoding="utf-8"))
    root = folder / ".lake" / "packages"
    root.mkdir(parents=True, exist_ok=True)
    for entry in manifest["packages"]:
        name, rev, url = entry["name"], entry["rev"], entry["url"]
        package = root / name
        if not package.exists():
            package.mkdir()
            git(package, "init", "--quiet")
            git(package, "remote", "add", "origin", url)
            git(package, "fetch", "--quiet", "--depth", "1", "origin", rev)
            git(package, "checkout", "--quiet", "--detach", rev)
        if (not (package / ".git").is_dir() or git(package, "rev-parse", "HEAD") != rev
                or git(package, "status", "--porcelain", "--untracked-files=no")):
            raise SystemExit(f"Expected clean revision {rev} at {package}")
        print(name, rev, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
