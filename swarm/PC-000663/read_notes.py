"""Print an index, a named reading path, or specified sections of NOTES.md."""
from pathlib import Path
import re
import sys

lines = Path(__file__).with_name("NOTES.md").read_text(encoding="utf-8").splitlines()
points = {}
titles = {}
heads = {}
refs = None
for i, line in enumerate(lines):
    if line.startswith("# Part "):
        heads[len(points) + 1] = (i, line[2:])
    if line.startswith("# Comparison with previous work"):
        refs = i
    match = re.match(r"^## (\d+)\. (.*)", line)
    if match:
        j = int(match[1])
        assert j == len(points) + 1
        points[j] = i
        titles[j] = match[2]
assert refs and len(points) == 186 and len(heads) == 44
def start(j):
    if j == len(points) + 1:
        return refs
    return heads.get(j, (points[j],))[0]

def show(a, b):
    assert 1 <= a <= b <= len(points)
    print("\n".join(lines[start(a):start(b+1)]))

routes = {
    "direct": ("1-8", "Self-contained extension of #1916"),
    "long": ("1-17", "Longer window with the deterministic DHH inputs"),
    "bulk": ("1-19 23 26-31", "The long window and the two logarithms in the mean"),
    "fixed": ("1-21 23 35-38 43-46 47 91-96 109-113 163-164 181-186",
              "Core of the fixed diagonal interaction proof including local finiteness"),
    "transport": ("1 8 18-19 32 63-64 173-176", "Two-measurement tightness and escape"),
    "clean": ("1 8 18-19 32 63-64 116-124 173-180",
              "Erasure, weak regions and pointwise escape in the clean chain"),
    "sources": ("sources", "Comparisons, checks of the prior submission and limitations"),
}

def index():
    print("""# PC-663 reading index

The manuscript is `NOTES.md`. Line numbers below refer to that file, counting from one.
The first eight sections form a self-contained proof of the first extension.
The named selections locate the main arguments. Cross-references in them refer to
the full notes, including auxiliary lemmas and the numerical comparisons.

Run `python3 submission/read_notes.py` from the parent directory to regenerate this index.
Append the name below to print that selection, or give section numbers or ranges
separated by spaces, for example `python3 submission/read_notes.py 9-15 43 95`.

| Selection | Purpose | Sections |
|---|---|---|""")
    for name,(r,title) in routes.items():
        print(f"| `{name}` | {title} | {r} |")
    for j in points:
        if j in heads:
            print("\n##",heads[j][1],"\n")
            print("| Section | Lines | Contents |")
            print("|---|---|---|")
        title = titles[j].split(" — **")[0].replace("|",r"\|")
        print(f"| {j} | {points[j]+1}–{start(j+1)} | {title} |")
    print(f"\nComparisons and limitations occupy lines {refs+1}–{len(lines)}.")

def print_items(items):
    for spec in items:
        if spec == "sources":
            print("\n".join(lines[refs:]))
        elif spec in routes:
            print_items(routes[spec][0].split())
        elif re.fullmatch(r"[0-9]+(-[0-9]+)?",spec):
            a, _, b = spec.partition("-")
            if not (1 <= int(a) <= int(b or a) <= len(points)):
                raise SystemExit("Section outside the manuscript")
            show(int(a),int(b or a))
        else:
            raise SystemExit("Use a section range or a name from the index")
if __name__ == "__main__":
    if len(sys.argv) == 1:
        index()
    else:
        print_items(sys.argv[1:])

