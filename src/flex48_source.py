"""Read two pinned public frames. Only fixed length data records are accepted."""

import argparse
import csv
import hashlib
import math
import struct
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import external51_source as previous

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "raw/flex48"
CHUNK = 56360


def verify():
    previous.verify()
    for line in (ROOT / "validation/flex48.sha256").read_text().splitlines():
        expected, name = line.split()
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Frozen dependency changed " + name)


def manifest():
    with (ROOT / "validation/FLEX48_FILES.csv").open() as f:
        return list(csv.DictReader(f))


def path(r):
    return RAW / f"{r['source']}_{r['unit']}_{r['rank']}.dat"


def checked(row, raw):
    h = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw)
    if len(raw) != int(row["bytes"]) or h.hexdigest() != row["digest"]:
        raise ValueError("Unexpected data " + path(row).name)
    return raw


def fetch(row):
    import requests

    dest = path(row)
    if dest.exists():
        checked(row, dest.read_bytes())
        return
    for attempt in range(4):
        try:
            r = requests.get(row["url"], timeout=75)
            r.raise_for_status()
            data = checked(row, r.content)
            break
        except (ValueError, requests.RequestException):
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    with dest.open("xb") as f:
        f.write(data)


def download():
    verify()
    RAW.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(fetch, manifest()))
    print("Verified 130 published files.")


def scum(data):
    # Fixed byte framing only. No deserialization or code execution.
    if len(data) < 20 * CHUNK or len(data) % CHUNK:
        raise ValueError("Incomplete SCuM records")
    out = []
    last = -math.inf
    for i in range(20):
        r = data[i * CHUNK : (i + 1) * CHUNK]
        if (
            r[:15] != b"\x80\x04\x95" + struct.pack("<Q", 56349) + b"]\x94(G"
            or r[23] != 71
            or r[32:37] != b"B" + struct.pack("<I", 56320)
            or r[-3:] != b"\x94e."
        ):
            raise ValueError("Unknown frame")
        start = struct.unpack_from(">d", r, 15)[0]
        end = struct.unpack_from(">d", r, 24)[0]
        if not last < start <= end < math.inf:
            raise ValueError("Out of order SCuM records")
        last = start
        out.append(r[37:-3])
    return out


def esp(data):
    lines = [line.strip() for line in data.splitlines() if line.strip()]
    if len(lines) != 4 or lines[2] != b"REGION,1,0x3FFF2000,256" or len(lines[3]) != 512:
        raise ValueError("Unexpected memory region")
    return bytes.fromhex(lines[3].decode("ascii"))


def records():
    verify()
    groups = defaultdict(list)
    for r in manifest():
        groups[r["source"], r["unit"]].append(r)
    if len(groups) != 16:
        raise ValueError("Missing unit")
    seen = set()
    for i, ((src, unit), rows) in enumerate(groups.items()):
        if src == "scum":
            (row,) = rows
            data = scum(checked(row, path(row).read_bytes()))
        else:
            if [int(r["rank"]) for r in rows] != list(range(1, 21)):
                raise ValueError("Bad record index")
            data = [esp(checked(row, path(row).read_bytes())) for row in rows]
        ids = {hashlib.sha256(x).digest() for x in data}
        if ids & seen:
            raise ValueError("Duplicate record across units")
        seen.update(ids)
        yield (
            {
                "source": src,
                "entry": i + 1,
                "files": len(rows),
                "selected": len(data),
                "distinct": len(ids),
                "bytes_per_record": len(data[0]),
            },
            data,
        )


def build():
    import numpy as np

    import external51_study as prior

    rows, values = zip(*((r, prior.matrix(d)) for r, d in records()))
    panel = np.stack(values, axis=1)
    if panel.shape != (24, 16, 36):
        raise ValueError("Incomplete matrix")
    return rows, panel


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        download()
    for row, _ in records():
        print(row["source"], row["entry"], row["distinct"])
