"""Check the linked subdirectory inventory and preserved aggregate offline.

The tree id can be checked at the printed GitHub API URL, or by
git rev-parse <commit>:swarm/PC-011568 in a clone of the linked repository.
"""
from pathlib import Path
import hashlib
import json
root = Path(__file__).resolve().parent
src = json.loads((root/"deposit.json").read_text())


def object_id(kind, data):
    return hashlib.sha1(f"{kind} {len(data)}\0".encode() + data).hexdigest()


tree = b""
for entry in src["entries"]:
    tree += entry["mode"].encode() + b" " + entry["name"].encode() + b"\0" + bytes.fromhex(entry["blob"])
    print(entry["name"], entry["size"])
    if entry["name"] == "summary_PC011568.tsv":
        assert object_id("blob", (root/"posted_summary.tsv").read_bytes()) == entry["blob"]
assert object_id("tree", tree) == src["tree"]
print("Tree and archived summary match the recorded object IDs.")
print(src["repository"] + "/tree/" + src["commit"] + "/" + src["directory"])
print("https://api.github.com/repos/" + src["repository"].split("github.com/")[1]
      + "/git/trees/" + src["tree"])
