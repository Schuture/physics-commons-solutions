"""Reproduce the selected public tool events, with additional redaction.

Usage: python3 extract.py PATH_TO_PUBLIC_TRACE_AGENTS
Read 10.jsonl and 18.jsonl from that directory. Only JSON is read.
This never executes a command from a log or overwrites the included copies.
"""
from hashlib import sha1, sha256
from pathlib import Path
import argparse
import json
import re

HERE = Path(__file__).resolve().parent
# Published Git blob identifiers at 21a565fafb98ec6cd025f5b675d1e0a6c89adb4f.
BLOBS = {
    "10": "d417d8c57c52e07ae42b6933d739233dd846c854",
    "18": "bb843acaf8e9aaf396e87c619ad9ca184e556a23",
}
# Original zero-based planner step indices. Keep the actual tool calls
# and corresponding GENERIC tool results in source order, even on failure.
STEPS = {
    "10": [15, 17, 19, 21, 34, 65, 69, 79, 82, 85, 95, 98, 101, 105, 109,
           117, 123, 127, 173, 179, 182, 187, 191, 196, 211, 220, 256, 264,
           280, 283, 286, 290, 294, 297, 301, 304, 314, 317, 366, 368, 370, 379, 392, 403, 408, 415, 439, 444,
           450, 463, 473, 485, 513, 582, 590, 610, 612, 634, 640, 653, 660,
           684, 697, 708, 749, 845, 847, 855],
    "18": [162, 165, 167, 169, 171, 173, 175, 184, 195, 200, 205, 213, 216, 218, 220],
}
# Exclude the full text of source papers and search results, and unrelated
# board traffic. The searches themselves and the numerical outputs remain.
OMIT_RESULTS = {"10": {22, 23, 24, 35, 221, 265, 288, 514}, "18": {163, 185}}
KEYS = ("step_index", "source", "type", "status", "created_at", "model", "exit_code")


def redact(value):
    if isinstance(value, dict):
        return {key: redact(item) for key, item in value.items()}
    if isinstance(value, list):
        return [redact(item) for item in value]
    if not isinstance(value, str):
        return value
    value = re.sub(r'(?i)\b[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}\b', '[id]', value)
    value = re.sub(r'/(?:home|Users)/[^/\s]+', '/[home]', value)
    value = re.sub(r'[\w.+-]+@[\w.-]+\.[a-zA-Z]{2,}', '[email]', value)
    value = value.replace("/agent-session/.system_generated/tasks/", "[tasks]/")
    value = value.replace("/workspace/", "[workspace]/")
    return value


def select(agent, source):
    data = source.read_bytes()
    blob = sha1(b'blob %d\0' % len(data) + data).hexdigest()
    if blob != BLOBS[agent]:
        raise ValueError(f"Expected public agent {agent} blob {BLOBS[agent]}, received {blob}")
    rows = [json.loads(line) for line in data.split(b'\n') if line]
    selected = []
    for first in STEPS[agent]:
        call = rows[first]
        if call['step_index'] != first or not call.get("tool_calls"):
            raise ValueError(f"Expected tool calls at step {first}")
        keep = {k: call[k] for k in KEYS if k in call}
        keep['tool_calls'] = call['tool_calls']
        selected.append(redact(keep))
        for r in rows[first+1:]:
            if r["type"] == "PLANNER_RESPONSE":
                break
            if r["type"] != "GENERIC" or r["step_index"] in OMIT_RESULTS[agent]:
                continue
            keep = {k: r[k] for k in KEYS if k in r}
            keep["content"] = r["content"]
            selected.append(redact(keep))
    return b''.join((json.dumps(obj, ensure_ascii=False, separators=(',', ':'))+'\n').encode()
                    for obj in selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("agents", type=Path)
    args = parser.parse_args()
    for agent in BLOBS:
        name = agent+'.jsonl'
        result = select(agent, args.agents/name)
        if result != (HERE/name).read_bytes():
            raise ValueError(f"{name} differs from the selected events")
        print(f"[OK] {name} {len(result.splitlines())} events, SHA-256 {sha256(result).hexdigest()}")


if __name__ == "__main__":
    main()
