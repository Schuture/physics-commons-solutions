#!/usr/bin/env python3
"""Check the inventory of the linked problem folder or compare the supplied files."""
from pathlib import Path
import argparse
import hashlib
import json


def object_id(kind, data):
    # Standard git object identifier for the pinned repository.
    return hashlib.sha1(kind+b" "+str(len(data)).encode()+b"\0"+data).hexdigest()


def verify(record, original=None):
    blobs=record["posted_folder_blobs"]
    # All members of this particular tree are ordinary files.
    tree=b"".join(b"100644 "+p.encode()+b"\0"+bytes.fromhex(blobs[p]) for p in sorted(blobs))
    if object_id(b"tree",tree)!=record["posted_folder_url"].split("/")[-1]:
        raise ValueError("posted inventory does not match the pinned Git tree")
    if sorted(blobs)!=sorted(record["record_folder_members"]):
        raise ValueError("unexpected folder members")
    files=record["received_files_sha256"]
    if set(blobs)!=set(files)|{"README.md"}:
        raise ValueError("inventory discrepancy")
    print("Verified the Git tree with",len(blobs),"members, including README.md.")
    if original is not None:
        paths={p.relative_to(original).as_posix():p for p in original.rglob("*") if p.is_file()}
        if set(files)!=set(paths):
            raise ValueError("input inventory differs")
        for name,path in paths.items():
            data=path.read_bytes()
            if hashlib.sha256(data).hexdigest()!=files[name] or object_id(b"blob",data)!=blobs[name]:
                raise ValueError("input contents differ at "+name)
        print("Verified",len(paths),"supplied files against the original inventory and linked tree.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original",type=Path,nargs="?")
    args=parser.parse_args()
    verify(json.loads(Path(__file__).with_name("posted_record.json").read_text()),args.original)
