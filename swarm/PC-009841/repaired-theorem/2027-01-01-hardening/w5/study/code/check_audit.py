"""Internal cross-deliverable check, separate from the organizer's checker."""
from pathlib import Path
from export import split,labels
import re,json,sys

sub=Path(__file__).resolve().parents[1]
repo=sub.parent
doc=(sub/'verdicts.md').read_text()
rows=re.findall(r'^\| `([^`]+)` \| [^|]+ \| (verified|fixed|gap remaining|false) \| (.+)$',doc,re.M)
items={k:v.replace('gap remaining','gap') for k,v,r in rows}
assert len(items)==len(rows)
sections=split()
src=set()
for k,v in sections.items():
    old=(repo/'files/paper'/k.replace('_first','')).read_text().split(r'\subsection{The windowed amplitude}')[0]
    expected=labels(old)
    assert expected<=set(items),(k,expected-set(items))
    assert expected<=labels(v)
    assert not expected&src
    src|=expected
new=labels((sub/'writeup.tex').read_text())-src
assert new<=set(items) and all(items[k]=='verified' for k in new)
changes=(sub/'paper_changes.md').read_text()
ids=[int(t) for t in re.findall(r'^(\d+)\. \*\*',changes,re.M)]
assert ids==list(range(1,len(ids)+1))
assert all(k in changes for k in new)
assert all(len(reason)>70 for _,_,reason in rows)
print('all original appendix labels',len(src),'extra labels',len(new),'verdict rows',len(rows),'edits',len(ids))
data=dict(workstream='W5',verdict='airtight-with-changes',
 summary=('The information rate of a full mask is positive exactly below the stated curve, with the same limit at a prescribed positive-density even total. '
 'At fixed accuracy the spectral pilot and local solve have conditional mask failure at most C exp(-c sqrt(m)) outside Haar probability C exp(-c m). '
 'The prescribed-record completion estimate fixes the accuracy before the sparsity and tail bounds, and a volume comparison handles the eventual selected data. '
 'The normalized three-mode frame requires typical or explicitly nondegenerate roots, since even nonzero regular roots can have missing lists. '
 'The acceptance and precision statements refer to internal readings, and the overall size switch remains existential.'),
 lemmas=dict(sorted(items.items())),gaps=[],
 false_claims=['app_weight.tex:83–94, read without a typicality or nondegeneracy hypothesis. A root need not supply three nonzero input lists. See J.1 for a zero root and a nonzero regular root at the central tilt, in dimension one for a trial tilt, with k=2, m=3 when demanding room for three directions and with k=2, m=4 when the finite ratio must also be informative.'],
 paper_changes_count=len(ids),effect_on_main_theorem='No weakening from W5. Use the typical-root domain, internal precision and fixed-error order. The main sampling claim still depends on the out-of-scope weight, transfer, sampling, input and closed-branch results.')
if '--write' in sys.argv:
    (sub/'result.json').write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n')
else:
    assert data==json.loads((sub/'result.json').read_text())
    for k,v in sections.items():assert (sub/'replacements'/k).read_text()==v
    local=re.sub(r'\]\((?!(?:https?://|#))','](submission/',(sub/'report.md').read_text())
    if '--sync' in sys.argv: (repo/'report.md').write_text(local)
    if (repo/'report.md').exists(): assert (repo/'report.md').read_text()==local
    assert (sub/'writeup.pdf').stat().st_size>200000
    print('metadata, report and TeX snippets agree')
