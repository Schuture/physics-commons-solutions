"""Optional offline test against the supplied manuscript revision.

Run after ./build.sh. This is the only program here that reads the paper.
Changes only a disposable local copy, which is removed after the check.
"""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

SUBMISSION = Path(__file__).resolve().parents[1]
ROOT = SUBMISSION.parent
PAPER = ROOT/"files"/"paper"
SCRATCH = ROOT/".tmp" if (ROOT/".tmp").is_dir() else SUBMISSION/"code"/".work"


def edit(copy):
    plan = (SUBMISSION/"paper_changes.md").read_text()
    abstract = re.search(r"^   > (.*)$", plan, re.M)[1]
    blocks = [x.strip().replace("\n   ", "\n")
              for x in re.findall(r"~~~tex\n(.*?)~~~", plan, re.S)]
    status, scope, availability, guide, app, coverage = blocks
    path = copy/"main.tex"
    lines = path.read_text().splitlines()
    assert lines[22] == r"\end{abstract}" and "Status" in lines[65]
    assert "Data availability" in lines[307]
    lines[298], changes = re.subn(r"The construction gives neither [^.]*\.",
                                  lambda _: scope, lines[298])
    assert changes == 1
    for i, new in [(309, availability), (67, status), (22, abstract)]:
        lines.insert(i, new)
    path.write_text("\n".join(lines)+"\n")
    for name, index, new in [("guide", 31, guide), ("app_status", 9, coverage),
                             ("appendix", None, app)]:
        path = copy/(name+".tex")
        lines = path.read_text().splitlines()
        lines.insert(len(lines) if index is None else index, new)
        path.write_text("\n".join(lines)+"\n")
    shutil.copy2(SUBMISSION/"writeup.tex", copy)
    for name in ("tables", "figures"):
        shutil.copytree(SUBMISSION/name, copy/name, dirs_exist_ok=True)


def check():
    assert PAPER.is_dir(), "This optional test needs the original files/paper tree."
    assert (SCRATCH/"texcache"/"Tectonic").is_dir(), "Run ./build.sh with cached Tectonic first."
    with tempfile.TemporaryDirectory(dir=SCRATCH) as folder:
        base = Path(folder)
        copy = base/"paper"
        shutil.copytree(PAPER, copy)
        edit(copy)
        env = dict(os.environ, TMPDIR=folder, HOME=folder,
                   XDG_CONFIG_HOME=str(base/"config"), XDG_CACHE_HOME=str(SCRATCH/"texcache"))
        result = subprocess.run(["tectonic", "--only-cached", "--keep-logs",
                                 "--keep-intermediates", "main.tex"], cwd=copy,
                                env=env, capture_output=True, text=True)
        log = result.stdout+result.stderr
        if result.returncode:
            raise RuntimeError(log[-2000:])
        warnings = re.findall("(?im)^.*(?:overfull|undefined|error:|warning: writeup|warning: guide).*$", log)
        assert not warnings, warnings
        aux = (copy/"main.aux").read_text()
        for name, letter in [("app:status", "R"), ("app:w7", "S")]:
            assert r"\newlabel{"+name+"}{{"+letter+"}" in aux
        labels = re.findall(r"\\label\{([^{}]+)\}", (copy/"writeup.tex").read_text())
        assert all(aux.count(r"\newlabel{"+label+"}")==1 for label in labels)
        print("Seven edits compiled. Appendix R preserved, S added.",
              len(labels), "new labels resolved.")


if __name__ == "__main__":
    check()
