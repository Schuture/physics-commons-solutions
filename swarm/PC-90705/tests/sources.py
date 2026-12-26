"""Optional network check for five December preprints at the freeze."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen, Request
import json,sys

snapshot="91b59cb98ce9331b3e130fe4eb4ae861d0a716c9"
repo="peabrane/peabrane.github.io"
prefix=f"https://raw.githubusercontent.com/{repo}/{snapshot}/files/papers/"
values={
"P":("25610928","f637b327143b9d9d672ea52bb76c522392a5f750b373090aeed1ceddbe57bb22","pei"),
"T":("25620613","91147decc4996f0f8176be5d8a2cefbf32f722a2e4f8d202f6f66d7b922d66ee","time"),
"B":("25565886","6d16b31b408179404f417c4b3fd7b905bf8c764fc69e5661991314ba6898598f","torus"),
"U, Potts":("25576210","b02b54c60d71c503b66921b20453fb80af65847d3e8af6697b8d8bf3cec1ed5a","25576210"),
"U, fields":("25617083","d66d567840ca987341e6dd95666a84b38f44e6e1dbd92f7654e76410a64ac141","25617083")}
def get(url):
    with urlopen(Request(url,headers={"User-Agent":"Heisenberg-preprint-verification/1.0"}),timeout=60) as r:
        return r.read()

if __name__=="__main__":
    cache=Path(sys.argv[1]) if len(sys.argv)>1 else None
    if cache:
        commit=next(c for c in json.loads((cache/"gitpub.json").read_text()) if c["sha"]==snapshot)
    else:
        commit=json.loads(get(f"https://api.github.com/repos/{repo}/commits/{snapshot}"))
    assert commit["sha"]==snapshot
    when=commit["commit"]["committer"]["date"]
    print(snapshot,when)
    assert when[:10]<="2026-12-25"
    for label,(number,expected,stem) in values.items():
        url=prefix+number+".pdf"
        if cache:
            original=(cache/"papers"/(stem+".pdf")).read_bytes()
            raw=(cache/"papers"/(stem+".check.pdf")).read_bytes() if stem!=number else original
            assert original==raw
        else:
            raw=get(url)
        digest=sha256(raw).hexdigest()
        print(label,number,len(raw),digest)
        assert raw.startswith(b"%PDF-") and digest==expected
    print("PASS")

