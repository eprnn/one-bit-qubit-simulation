"""Check the PC-283 proof companion, saved replay evidence and exact joins."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def require(test, message):
    if not test:
        raise ValueError(message)

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for buf in iter(lambda: fp.read(1024 * 1024), b""):
            h.update(buf)
    return h.hexdigest()

def verify_files(complete):
    manifest = json.loads((ROOT / "MANIFEST.json").read_bytes())
    require(manifest.get("schema") == 1 and manifest.get("hash") == "sha256", "manifest format")
    require(manifest.get("baseline_commit") == "560b59755ac4141589e98e7ae7c3bffb888ce98a", "baseline pin")
    rows = manifest["files"]
    require(len(rows) == len({row["path"] for row in rows}), "duplicate manifest path")
    archive_paths = set()
    reader_paths = set()
    for row in rows:
        rel = PurePosixPath(row["path"])
        require(not rel.is_absolute() and ".." not in rel.parts and rel.as_posix() == row["path"],
                f"unsafe manifest path: {row['path']}")
        require(type(row["bytes"]) is int and row["bytes"] >= 0
                and re.fullmatch(r"[a-f0-9]{64}", row["sha256"]), f"malformed file pin: {rel}")
        if row["class"] == "witness-archive":
            archive_paths.add(rel.as_posix())
            if not complete:
                continue
        else:
            require(row["class"] == "reader", f"unknown manifest class: {rel}")
            reader_paths.add(rel.as_posix())
        path = ROOT / rel
        require(not any((ROOT / parent).is_symlink() for parent in (rel, *rel.parents))
                and path.is_file() and path.stat().st_size == row["bytes"]
                and sha(path) == row["sha256"], f"hash, size or file type mismatch: {rel}")
    low = {name for name in archive_paths if re.fullmatch(r"low/checkpoints/[a-f0-9]{64}\.tar", name)}
    high = {f"high/shards_v2/shard_{i:03d}_of_016_witnesses.tar" for i in range(16)}
    require(len(low) == 78 and archive_paths == low | high, "unexpected witness archive inventory")
    return reader_paths


def run(directory, *args):
    subprocess.run([sys.executable, "-B", *args], cwd=ROOT / directory, check=True)

def upper_join():
    add = ROOT / "upper/addendum"
    schedule = json.loads((add / "inputs.json").read_bytes())
    gf = json.loads((ROOT / "upper/GF-independent-replay.json").read_bytes())
    require(gf["schema"] == 1 and gf["verifier_sha256"] == schedule["verifier_sha256"], "GF verifier")
    parts = {p["name"]: p for band in schedule["bands"] if band["name"] in ("G", "F")
             for p in band["parts"]}
    require(len(parts) == 8 and parts.keys() == gf["parts"].keys(), "GF identities")
    for name, part in parts.items():
        h = sha(add / "receipts" / (name + ".txt"))
        require(gf["parts"][name] == dict(exit_status=0, matched_reference=True,
                reference_sha256=h, stdout_sha256=h) and part["stdout_sha256"] == h, "GF bytes")
    raw = (ROOT / "baseline/README.md").read_text()
    pairs = re.findall(r"^- \$p\\in\[([\d.]+),([\d.]+)\]", raw, re.M)
    edges = [tuple(map(Q, pair)) for pair in pairs]
    require(len(edges) == 5 and all(a[1] == b[0] for a, b in zip(edges, edges[1:])), "baseline joins")
    analytic = re.search(r"analytic argument .*?covers \$p\\in\[([\d.]+),([\d.]+)\]", raw)
    require(analytic is not None, "analytic baseline")
    a, b = map(Q, analytic.groups())
    require(Q(schedule["base_p_lower"]) == edges[0][0] == Q(33,50) and
            edges[0][0] <= a <= edges[-1][1] <= b == 1, "upper endpoint")
    print("G/F independent receipts match all eight serial outputs. Upper chain joins at p=33/50.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-hashes", action="store_true", help="also hash all 94 large TARs")
    parser.add_argument("--baseline-only", action="store_true",
                        help="diagnostic for pre-release inventory and geometry without accepted high receipts")
    args = parser.parse_args()
    require(__debug__, "enable Python assertions")
    reader_files = verify_files(args.full_hashes)
    if not args.baseline_only:
        for name in ("high/independent/check.py", "high/independent/receipt.json"):
            require(name in reader_files, f"required independent high evidence is absent: {name}")
    run("baseline", "replay.py", "verify")
    run("upper/addendum", "check.py")
    run("upper/band-i", "check.py")
    run("formal", "check.py", "--low-readback", "../low/audit")
    upper_join()
    if args.baseline_only:
        print("BASELINE DIAGNOSTIC ONLY. High independent arithmetic receipts were not checked.")
        return
    run(".", "high/independent/check.py")
    print("Saved evidence and endpoint checks passed. Fresh arithmetic replay is a separate step.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        sys.exit(f"Review rejected: {error}")
