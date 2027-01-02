#!/usr/bin/env python3
"""Verify label coverage and packaging. Run from the W2 run root."""
from pathlib import Path
import json
import re

sub=Path("submission")
src=Path("files/paper")

def labels(tex):
    return set(re.findall(r"\\label\{([^{}]+)\}",tex))

def tex(name):
    return (src/(name+".tex")).read_text()

def rows():
    vs=(sub/"verdicts.md").read_text()
    pairs=re.findall(r"^\| `([^`]+)` \| (verified|fixed|gap remaining|false) \|",vs,re.M)
    res=dict(pairs)
    assert len(pairs)==len(res)
    return res

def required():
    main=tex("main")
    # Also cover the optical state and beta definitions.
    head=main[main.index(r"\subsection{The optical experiment}"):main.index(r"\section{Closed branch")]
    a=labels(head)-{"fig:phase","sec:phase"}
    a|=labels(tex("app_cost")+tex("app_rect")+tex("app_access"))
    d=tex("app_sampling")
    # Omit only the S1, S3 and C10 block, untouched in the transplant.
    a|=labels(d[:d.index(r"\subsection{An optical variance bound}")]+d[d.index(r"\subsection{Precomputation"):])
    return a

if __name__=="__main__":
    v=rows()
    req=required()
    extra=labels((sub/"writeup.tex").read_text())-req
    assert req<=v.keys(),req-v.keys()
    assert extra<=set(re.findall(r"`([^`]+)`",(sub/"paper_changes.md").read_text()))
    newmath={a for a in extra if a.startswith(("eq:","lem:","thm:","prop:","cor:"))}
    assert req|newmath==v.keys(),((req|newmath)-v.keys(),v.keys()-(req|newmath))
    changes=[int(x) for x in re.findall(r"^([0-9]+)\. \*\*",(sub/"paper_changes.md").read_text(),re.M)]
    assert changes==list(range(1,len(changes)+1))
    print("Source and new math verdicts",len(req),len(newmath))
    print("Edit groups",len(changes))
    meta=json.loads((sub/"result.json").read_text())
    assert meta["lemmas"]==v
    assert meta["paper_changes_count"]==len(changes)
    assert meta["verdict"]=="airtight" and not meta["gaps"] and not meta["false_claims"]
    assert all(a in ("fixed","verified") for a in v.values())
    print("Result metadata agrees with the ledger.")

