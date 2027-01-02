"""Check the drop-in label interface against the supplied paper and .aux files."""
from pathlib import Path
import json
import re
import sys


def labels(path):
    return re.findall(r"\\label\{([^}]+)\}", path.read_text())


base = Path(__file__).resolve().parents[2]
source = base/"submission/writeup.tex"
original = labels(base/"files/paper/app_transfer.tex")
new = labels(source)
delta = set(new)-set(original)
assert len(set(new)) == len(new)
assert not set(original)-set(new), set(original)-set(new)
assert len(delta) == 8
equations = [s for s in original if s.startswith("eq:")]
assert equations == [s for s in new if s.startswith("eq:")] and len(equations)==12
external = set(re.findall(r"\\Kdep\{([^}]+)\}",source.read_text()))
print(len(original), "original labels retained.")
print("Added", " ".join(sorted(delta)))
print("External links",len(external))
print(" ".join(f"K{i}={label}" for i,label in enumerate(equations,1)))
for k,item in enumerate(sys.argv[1:]):
    path=Path(item)
    text=path.read_text()
    found=re.findall(r"^\\newlabel\{([^}]+)\}\{\{([^}]*)\}", text, flags=re.M)
    d=dict(found)
    for name in set(new) | (external if k else set()):
        assert name in d,name
        assert sum(n==name for n,v in found)==1,name
    assert all(d[name]=="K"+str(i) for i,name in enumerate(equations,1))
    print(path.name, "compiled label check passed.")


# Audit the cross-reference table as well as the TeX interface. This does
# not test the truth of any statement.
submission = base / "submission"
report = json.loads((submission/"result.json").read_text())
rows = re.findall(r"^\| `([^`]+)`[^\n|]*\| (verified|fixed|gap remaining|false) \|",
                  (submission/"verdicts.md").read_text(), flags=re.M)
assert len(rows) == len(dict(rows)), "duplicate verdict row"
assert dict(rows) == report["lemmas"], "JSON does not agree with verdict rows"
covered = {key for key in new if key.startswith(("lem:", "eq:", "tab:"))}
assert covered <= dict(rows).keys()
tex = (base/"files/paper").glob("*.tex")
all_labels = set(new).union(*(labels(p) for p in tex))
assert set(dict(rows)) <= all_labels, sorted(set(dict(rows))-all_labels)
print(len(covered), "internal lemma, equation and table labels have verdicts.")
print(len(rows), "verdict rows agree with result.json and refer to existing labels.")
