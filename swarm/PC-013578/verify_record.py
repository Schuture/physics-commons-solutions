"""Check the partial tool record without network access.

By default, check the quotations and stored output using the bundled files.
For source comparison, provide an original directory or use --git in a clone
that contains the posted commit.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def require(test, label):
    if not test:
        raise SystemExit(f"Mismatch in {label}")


def blob_id(raw):
    header = f"blob {len(raw)}\0".encode("ascii")
    return hashlib.sha1(header + raw).hexdigest()


def main():
    root = Path(__file__).resolve().parent
    record = root / "record"
    log = json.loads((record / "original_tools.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group()
    sources.add_argument("original", type=Path, nargs="?", help="original PC-013578 directory")
    sources.add_argument("--git", action="store_true", help="read the posted commit locally")
    args = parser.parse_args()

    original_output = (record / log["stdout"]).read_bytes()
    require(blob_id(original_output) == log["git_blob_ids"]["verify_output.txt"], "stdout ID")
    text = (root / "AI_SESSIONS.md").read_text(encoding="utf-8").split("## Revision checks")[0]
    inputs = ["\n".join(entry["lines"]) for entry in log["input_extracts"]]
    quotes = re.findall(r"```(python|text)\n(.*?)\n```", text, re.S)
    require(len(quotes) == 8, "number of original extracts quoted")
    for kind, body in quotes:
        if kind == "python":
            require(any(body in entry for entry in inputs), body)
        else:
            require(body in log["searches_from_result_json"] or
                    body in original_output.decode("utf-8"), body)
    print(f"Matched {len(quotes)} quotations to the bundled record and checked the stdout blob ID.")
    if not args.git and args.original is None:
        return

    def load(name):
        if args.original is not None:
            return (args.original / name).read_bytes()
        spec = f"{log['commit']}:{log['folder']}/{name}"
        return subprocess.check_output(["git", "show", spec], cwd=root)

    files = {}
    for name, blob in log["git_blob_ids"].items():
        raw = files[name] = load(name)
        require(blob_id(raw) == blob, name)
    meta = json.loads(files["result.json"])
    require(meta["searches"] == log["searches_from_result_json"], "search list")
    require(log["verification_extract_from_result_json"] in meta["verification"], "source note")
    require(original_output == files["verify_output.txt"], "stdout")
    for entry in log["input_extracts"]:
        text = files[entry["file"]].decode("utf-8").splitlines()
        a, b = entry["first_line"], entry["last_line"]
        require(entry["lines"] == text[a-1:b], f"input lines {a}-{b}")
    print(f"Matched {len(files)} Git blobs, {len(meta['searches'])} searches, "
          f"{len(log['input_extracts'])} code excerpts, source note and original stdout.")


if __name__ == "__main__":
    main()
