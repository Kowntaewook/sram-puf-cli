"""Pinned inputs for source-level replay. Raw files and caches stay local."""

import argparse
import csv
import hashlib
import io
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "raw/external51"
MAT = ROOT / "raw/authentimem/data.mat"
MAT_SHA = "6614454213231077b5e1a987b7510750b011c5867a5433e7500bce682024e47b"
SOURCES = ("nordic", "esp", "fmc", "aged")
SIZES = (12, 7, 10, 22)
LENGTH = {"nordic": 65536, "esp": 1024, "fmc": 8192, "aged": 524288}


def verify():
    for line in (ROOT / "validation/external51.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Lock mismatch " + name)
    import m3_48_study

    m3_48_study.verify_model()


def manifest():
    with (ROOT / "validation/EXTERNAL51_FILES.csv").open() as file:
        return list(csv.DictReader(file))


def local(row):
    if row["source"] == "fmc":
        return RAW / (row["url"].split("/")[-1] + ".tar.gz")
    return RAW / f"{row['source']}_{row['unit']}_{row['rank']}.dat"


def check(row, data):
    h = hashlib.md5(data) if row["check"] == "md5" else hashlib.sha1(f"blob {len(data)}\0".encode() + data)
    if len(data) != int(row["bytes"]) or h.hexdigest() != row["digest"]:
        raise ValueError("Invalid input " + local(row).name)
    return data


def fetch(row):
    import requests

    path = local(row)
    if path.exists():
        check(row, path.read_bytes())
        return
    for trial in range(4):
        try:
            response = requests.get(row["url"], timeout=45)
            response.raise_for_status()
            data = check(row, response.content)
            break
        except (requests.RequestException, ValueError):
            if trial == 3:
                raise
            time.sleep(2**trial)
    with path.open("xb") as out:
        out.write(data)


def download():
    verify()
    RAW.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(7) as pool:
        list(pool.map(fetch, manifest()))
    print("Checked all 257 source files.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        download()
    if args.audit:
        from collections import Counter

        print(Counter((row["source"], row["available"], row["distinct"]) for row, data in records()))


def archive(blob):
    names, uuid = {}, {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r|gz") as f:
        for m in f:
            if not m.isfile() or m.name.endswith(".tmp"):
                continue
            name = Path(m.name).stem
            if name in names or len(name) != 15 or not name.replace("_", "").isdigit():
                raise ValueError("Unexpected timestamp")
            lines = f.extractfile(m).read().splitlines()
            ids = [x.partition(b":")[2].strip() for x in lines if x.startswith(b"# uuid:")]
            if len(ids) != 1 or not ids[0]:
                raise ValueError("Missing identifier")
            uuid[name] = ids[0]
            names[name] = b" ".join(x for x in lines if not x.startswith(b"#"))
    selected = {uuid[k] for k in sorted(names)[:20]}
    if len(selected) != 1:
        raise ValueError("Inconsistent identity")
    return selected.pop(), len(names), [bytes.fromhex(names[k].decode()) for k in sorted(names)[:20]]


def batches():
    import h5py

    groups = {}
    for row in manifest():
        groups.setdefault((row["source"], row["unit"]), []).append(row)
    devices = set()
    for source, unit in sorted(groups, key=lambda k: (SOURCES.index(k[0]), k[1])):
        rows = sorted(groups[source, unit], key=lambda r: int(r["rank"]))
        data = [check(r, local(r).read_bytes()) for r in rows]
        lo = hi = ""
        if source == "esp":
            obj = sorted(
                csv.DictReader(io.StringIO(data[0].decode("utf-8-sig"))), key=lambda r: r["Timestamp"]
            )
            count = len(obj)
            if len({r["Timestamp"] for r in obj}) != count or any(
                int(r["Address"], 16) != 0x40074000 for r in obj
            ):
                raise ValueError("ESP address or timestamp")
            temp = [float(r["Temp_C"]) for r in obj[:20]]
            lo, hi = min(temp), max(temp)
            data = [bytes.fromhex(r["Raw_Data"]) for r in obj[:20]]
        elif source == "fmc":
            key, count, data = archive(data[0])
            # Publisher archive IDs distinguish entries. Headers collide across archives.
            devices.add(key)
        else:
            if [int(r["rank"]) for r in rows] != list(range(1, 21)):
                raise ValueError("Nordic order")
            count = len(data)
        yield source, data, count, lo, hi
    if len(devices) != 1:
        raise ValueError("Unexpected change in FMC header identity count")
    with MAT.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != MAT_SHA:
            raise ValueError("Unknown archive")
    seen = set()
    with h5py.File(MAT, "r") as f:
        for maker, count in (("CY", 5), ("IDT", 6)):
            for i in range(1, count + 1):
                for j in (16, 17):
                    chip = f["sram"][maker][f"{maker}{i}"][f"Chip{j}"]
                    v = chip["aged1hr"]
                    if (
                        "RTNV" in chip
                        or v.id in seen
                        or v.shape != (20, 262144)
                        or v.dtype.kind != "u"
                        or v.dtype.itemsize != 2
                    ):
                        raise ValueError("Unrecognized entry")
                    seen.add(v.id)
                    yield "aged", [row.tobytes() for row in v[:]], len(v), "", ""


def records():
    verify()
    expected = [s for s, n in zip(SOURCES, SIZES, strict=True) for _ in range(n)]
    seen = set()
    for idx, (s, (source, data, count, lo, hi)) in enumerate(zip(expected, batches(), strict=True), 1):
        if s != source or len(data) != 20 or any(len(r) != LENGTH[s] for r in data):
            raise ValueError(f"Invalid records {idx}")
        ids = {hashlib.sha256(r).digest() for r in data}
        if ids & seen:
            raise ValueError(f"Shared records {idx}")
        seen.update(ids)
        yield (
            {
                "source": s,
                "entry": idx,
                "available": count,
                "selected": 20,
                "distinct": len(ids),
                "bytes_per_record": LENGTH[s],
                "sensor_min_c": lo,
                "sensor_max_c": hi,
            },
            data,
        )


if __name__ == "__main__":
    main()
