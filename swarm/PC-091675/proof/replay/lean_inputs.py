"""Verify the exported upstream Lean sources and list direct Mathlib imports.

Run on an unmodified checkout of the revision in README.md. Lightweight
integrity and build preparation only. The Lean compiler checks the proofs.
"""
from argparse import ArgumentParser
from hashlib import sha1, sha256
from graphlib import TopologicalSorter
from pathlib import Path
import re

GIT_TREE = "c249a4ee31818a3a18850ef9f2bf52d330b28fba"
IMPORT = re.compile(r"^(?:public )?(?:meta )?import (\S+)", re.MULTILINE)
REPLAY = Path(__file__).with_name("Reduction.lean")
CHECKS = {p.stem: p for p in REPLAY.parent.glob("*.lean")}


def object_digest(kind, data):
    return sha1(kind + b" " + str(len(data)).encode() + b"\x00" + data).digest()


def tree_digest(folder, root):
    # The published repository has only two modes, regular 100644 and tree.
    entries = []
    for p in folder.iterdir():
        if folder == root and p.name in (".git", ".lake"):
            continue
        if p.is_symlink():
            raise ValueError(f"unexpected symlink {p}")
        key = p.name.encode()
        if p.is_dir():
            digest = tree_digest(p, root)
            entries.append((key + b"/", b"40000 " + key + b"\0" + digest))
        elif p.is_file():
            digest = object_digest(b"blob", p.read_bytes())
            entries.append((key, b"100644 " + key + b"\0" + digest))
        else:
            raise ValueError(f"unexpected file type {p}")
    return object_digest(b"tree", b"".join(e[1] for e in sorted(entries)))


def imports(root):
    _, direct, todo = replay_inputs(full=True)
    local, external = set(), set()
    while todo:
        name = todo.pop()
        if name in local:
            continue
        if name.startswith("Mathlib."):
            external.add(name)
            continue
        if not name.startswith("QS."):
            raise ValueError(f"unexpected import {name}")
        local.add(name)
        path = root / (name.replace(".", "/") + ".lean")
        todo.extend(IMPORT.findall(path.read_text(encoding="utf-8")))
    return sorted(local), sorted(external | direct)


def replay_inputs(full=False):
    modules, packages = {}, set()
    qs, needs_qs = set(), set()
    for name in sorted(CHECKS):
        modules[name] = []
        for dep in IMPORT.findall(CHECKS[name].read_text(encoding="utf-8")):
            if dep.startswith("Mathlib.") or dep.startswith("QS."):
                if dep.startswith("QS."):
                    needs_qs.add(name)
                    qs.add(dep)
            elif dep in CHECKS:
                modules[name].append(dep)
            else:
                raise ValueError(f"unexpected import {dep}")
    order = []
    for name in TopologicalSorter(modules).static_order():
        if needs_qs.intersection(modules[name]):
            needs_qs.add(name)
        if full or name not in needs_qs:
            order.append(name)
            for dep in IMPORT.findall(CHECKS[name].read_text(encoding="utf-8")):
                if dep.startswith("Mathlib."):
                    packages.add(dep)
    return order, packages, sorted(qs)


def main():
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("checkout", type=Path)
    arg.add_argument("--mathlib", action="store_true", help="print paths for cache get")
    arg.add_argument("--targets", action="store_true", help="print Lake targets")
    arg.add_argument("--order", action="store_true", help="print order for orbit checks")
    arg.add_argument("--all-order", action="store_true", help="order for complete replay")
    arg.add_argument("--orbit-cache", action="store_true", help="only direct orbit imports")
    arg.add_argument("--check-built", action="store_true", help="also check for local .olean files")
    args = arg.parse_args()
    if args.targets:
        print(" ".join(replay_inputs(full=True)[2]))
        return
    if args.order or args.all_order:
        print(" ".join(replay_inputs(full=args.all_order)[0]))
        return
    if args.orbit_cache:
        print(" ".join(sorted(replay_inputs()[1])))
        return
    digest = tree_digest(args.checkout, args.checkout).hex()
    if digest != GIT_TREE:
        raise SystemExit(f"unexpected contents at {args.checkout} (tree {digest})")
    local, external = imports(args.checkout)
    if args.mathlib:
        print(" ".join(external))
        return
    print("Git tree", digest)
    for name in sorted(CHECKS):
        print(name + ".lean SHA256", sha256(CHECKS[name].read_bytes()).hexdigest())
    print("Imported QS modules", len(local))
    print("Direct Mathlib imports", len(external))
    if args.check_built:
        olean = args.checkout / ".lake/build/lib/lean"
        missing = [name for name in local
                   if not (olean / (name.replace(".", "/") + ".olean")).is_file()]
        if missing:
            raise SystemExit(f"missing {len(missing)} compiled modules, including {missing[:5]}")
        print("Compiled file present for every selected local module")


if __name__ == "__main__":
    main()
