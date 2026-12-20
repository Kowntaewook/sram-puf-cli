"""Read the pinned Figshare M3 panel without extracting or distributing SRAM files."""

import csv
import hashlib
import re
import subprocess
import tarfile
from bisect import insort
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "validation/m3_154.csv"
MANIFEST_HASH = "9d696865b51264d182689bbd631fb83338d89b42371df7ab8bcc004e8c714edd"
NAME = re.compile(r"(?:\./)?(\d+)\.log\.gz_(\d+)\.txt")
CPU = re.compile(rb"# cpuid:0x([a-fA-F0-9]{24})")
SIZE = 65536
N = 154
WINDOWS = ((2, 10), (11, 19))


def manifest():
    if hashlib.sha256(MANIFEST.read_bytes()).hexdigest() != MANIFEST_HASH:
        raise ValueError("Unexpected M3 cohort.")
    with MANIFEST.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != N or any(len({r[key] for r in rows}) != N for key in ("file_id", "md5", "archive")):
        raise ValueError("Expected 154 distinct archive entries.")
    return rows


def verify(path, row):
    if path.stat().st_size != int(row["bytes"]):
        raise ValueError(f"Incomplete archive {row['file_id']}.")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "md5").hexdigest() != row["md5"]:
            raise ValueError(f"Source checksum mismatch for {row['file_id']}.")


def local(folder, row):
    named = folder / row["archive"]
    return named if named.exists() else folder / (row["file_id"] + ".tar.gz")


def fetch(folder, workers):
    """Optional download. Retain resumable parts and never overwrite a supplied archive."""
    folder.mkdir(parents=True, exist_ok=True)

    def one(row):
        path = local(folder, row)
        if path.exists():
            verify(path, row)
            return
        part = path.with_suffix(".part")
        if not part.exists() or part.stat().st_size < int(row["bytes"]):
            subprocess.run(
                [
                    "curl",
                    "--fail",
                    "--show-error",
                    "--silent",
                    "--location",
                    "--proto",
                    "=https",
                    "--retry",
                    "3",
                    "--continue-at",
                    "-",
                    "--output",
                    str(part),
                    "https://ndownloader.figshare.com/files/" + row["file_id"],
                ],
                check=True,
            )
        verify(part, row)
        part.rename(path)

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, manifest()))


def decode(payload):
    lines = payload.split(b"\n")
    head = []
    for line in lines:
        if not line.startswith(b"#"):
            break
        head.append(line)
    ids = [m[1].lower() for line in head if (m := CPU.fullmatch(line))]
    if len(ids) != 1 or not int(ids[0], 16):
        raise ValueError("Missing unique device identifier.")
    body = lines[len(head) :]
    if body and not body[-1]:
        body.pop()
    # Sixteen two-digit hexadecimal bytes on each line.
    if len(body) != SIZE // 16 or any(len(line) != 47 for line in body):
        raise ValueError("Bad SRAM geometry.")
    raw = bytes.fromhex(b"\n".join(body).decode("ascii"))
    if len(raw) != SIZE:
        raise ValueError("Expected exactly 64 KiB.")
    return ids[0], raw


def earliest(members):
    """Merge log segments in numeric order. A suffix can restart in the next log."""
    first = []
    device = None
    keys = set()
    for name, payload in members:
        match = NAME.fullmatch(name)
        if not match:
            raise ValueError("Malformed startup filename.")
        key = tuple(map(int, match.groups()))
        if key in keys:
            raise ValueError("Duplicate timestamp and record number.")
        keys.add(key)
        uid, record = decode(payload)
        if device is not None and uid != device:
            raise ValueError("Archive mixes devices.")
        device = uid
        if len(first) < 19 or key < first[-1][0]:
            insort(first, (key, record))
            del first[19:]
    if len(first) != 19:
        raise ValueError("Insufficient startup records.")
    selected = [r for _, r in first]
    contiguous = all(k[0] == first[0][0][0] and k[1] == j for j, (k, _) in enumerate(first))
    return device, len(keys), contiguous, selected


def read_archive(job):
    folder, row = job
    path = local(folder, row)
    verify(path, row)
    with tarfile.open(path, "r|gz", bufsize=128 * 1024) as archive:

        def records():
            for member in archive:
                if member.isdir():
                    continue
                if not member.isfile() or not 0 < member.size < 210000:
                    raise ValueError("Unexpected member in pinned M3 data.")
                yield member.name, archive.extractfile(member).read()

        return earliest(records())


def pair_rates(records):
    import numpy as np

    from boot import PAIRS

    if len(records) != 9 or any(len(r) != SIZE for r in records):
        raise ValueError("Expected nine full records.")
    encoded = [int.from_bytes(r, "little") for r in records]
    pairs = [(encoded[i] ^ encoded[j]).bit_count() for i, j in PAIRS]
    ones = (
        np.unpackbits(np.frombuffer(b"".join(records), dtype=np.uint8)).reshape(9, -1).sum(0, dtype=np.uint8)
    )
    if int((ones * (9 - ones)).sum()) != sum(pairs):
        raise ArithmeticError("Mismatch count cross-check failed.")
    return np.array(pairs) * (100 / (8 * SIZE))


def unique(devices):
    if len(devices) != N or len({d[0] for d in devices}) != N:
        raise ValueError("Expected 154 independent hardware identifiers.")


def load(folder, workers):
    from concurrent.futures import ProcessPoolExecutor

    import numpy as np

    rows = manifest()
    with ProcessPoolExecutor(workers) as pool:
        devices = list(pool.map(read_archive, [(folder, r) for r in rows]))
    unique(devices)
    counts = [d[1] for d in devices]
    audit = {
        "boards": N,
        "bits": 8 * SIZE,
        "verified_archives": N,
        "unique_ids": N,
        "min_records": min(counts),
        "max_records": max(counts),
        "total_records": sum(counts),
        "first_19_contiguous": sum(d[2] for d in devices),
        "source_bytes": sum(int(r["bytes"]) for r in rows),
    }
    matrices = [np.stack([pair_rates(d[3][start - 1 : end]) for d in devices]) for start, end in WINDOWS]
    return audit, matrices
