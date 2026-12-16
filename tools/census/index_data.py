"""Rebuild the Studio census and compact index after check.py.

Run from the audit working directory. Supply the number of res/mod partitions.
The inputs must be from the same full MP240 census and the MP80 C1 pass.
"""
from collections import defaultdict
import csv
import os
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np
from check import by_operations


def collect(parts):
    pack = Path("pack.exe" if os.name == "nt" else "pack").resolve()
    files = [Path("trivial-42-0-1.bin")]
    files.extend(Path(f"nontrivial-122-{part}-{parts}.bin") for part in range(parts))
    codes = defaultdict(list)
    groups = {}
    for graph_file in files:
        dest = graph_file.with_suffix(".dat")
        subprocess.run([pack, graph_file, dest], check=True)
        for v, signature, code in struct.iter_unpack("B5s12s", dest.read_bytes()):
            if signature not in groups:
                groups[signature] = by_operations(*signature)
            codes[2*v-4, groups[signature]].append(code)
    return codes


def write_index(pool):
    members = {}
    with open("groups-to-240.csv", newline="") as src, open("census.csv", "w", newline="") as dst:
        reader = csv.DictReader(src)
        groups = reader.fieldnames[5:]
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(["N", "graphs", "groups", *groups])
        for row in reader:
            n = int(row["N"])
            writer.writerow([n, row["graphs"], row["groups"], *(row[g] for g in groups)])
            for group in groups:
                total = int(row[group])
                if not total or (group == "C1" and n > 80):
                    continue
                codes = pool.pop((n, group))
                assert len(codes) == len(set(codes)) == total, (n, group)
                codes.sort()
                a = np.frombuffer(b"".join(codes), dtype=np.uint8).reshape(total, 12)
                assert np.all(a[:, 1:] > a[:, :-1]) and a.min() >= 1 and a.max() <= n//2+2
                delta = np.diff(a, axis=0, prepend=np.zeros((1, 12), dtype=np.uint8))
                members[f"{n}_{group}"] = delta.T.copy()
    assert not pool
    np.savez_compressed("isomers.npz", **members)


if __name__ == "__main__":
    write_index(collect(int(sys.argv[1])))
