#!/usr/bin/env python3
"""Download the large files from Zenodo and check their MD5 sums.

    python3 fetch.py --list                  records and files
    python3 fetch.py 25132574                all files of one record
    python3 fetch.py 25132574 witness_8_8.json

Files go to data/<record>/. A file that is already there and has the right sum is
not downloaded again. The sums are those Zenodo publishes, stored in records.json.
"""
import argparse
import hashlib
import json
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RECORDS = json.loads((ROOT / "records.json").read_text())


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def get(record, name):
    """Return the local path of a file, downloading it if needed."""
    want = RECORDS[record]["files"][name]["md5"]
    path = DATA / record / name
    if path.exists() and md5(path) == want:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    url = "https://zenodo.org/records/%s/files/%s?download=1" % (record, name)
    print("downloading", url, file=sys.stderr)
    request = urllib.request.Request(url, headers={"User-Agent": "kissing-number-5d-fetch"})
    with urllib.request.urlopen(request, timeout=120) as r, open(part, "wb") as f:
        while block := r.read(1 << 20):
            f.write(block)
    if md5(part) != want:
        part.unlink()
        raise SystemExit("wrong MD5 sum for %s, download deleted" % name)
    part.replace(path)
    return path


def zonal():
    """Unpack the zonal polynomial files of record 25132574, check all 1115 hashes, return their folder."""
    out = DATA / "zonal"
    archive = get("25132574", "zonalstore_5.tar.gz")
    sums = get("25132574", "zonalstore_5.sha256").read_text().splitlines()
    if not (out / "5").is_dir():
        with tarfile.open(archive) as t:
            t.extractall(out, filter="data")
    for line in sums:
        digest, name = line.split(maxsplit=1)
        if hashlib.sha256((out / "5" / name.lstrip("*")).read_bytes()).hexdigest() != digest:
            raise SystemExit("wrong hash for zonal file %s; delete data/zonal and try again" % name)
    return out / "5"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("record", nargs="?", choices=sorted(RECORDS), metavar="record")
    ap.add_argument("files", nargs="*")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list or not args.record:
        for rec, info in RECORDS.items():
            print("%s  %s" % (rec, info["title"]))
            for name, f in info["files"].items():
                print("    %9.1f KB  %s" % (f["size"] / 1000, name))
        return
    known = RECORDS[args.record]["files"]
    for name in args.files or known:
        if name not in known:
            ap.error("record %s has no file %r; see --list" % (args.record, name))
        print(get(args.record, name))


if __name__ == "__main__":
    main()
