"""Bind the Lean mesh to the frozen fixed-Q630 receipts using exact arithmetic."""
import argparse
import base64
import gzip
import hashlib
import itertools
import json
import re
import tarfile
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CAMPAIGN = ROOT / "low"
REVIEW = ROOT / "high"
LOW = "8b6cc8adf9786acfa5fe458700a5a2e43edffe37f8d94aa98efcd3afbe06c96a"
HIGH = "d091bff657b2dc5e7f9f68aaa42f1ae084ef8c35e324546d07a1d7b06803f338"
ARRIVAL = "b5975bbd0102b60f3eb64fa2dd9ed58e4bd01632d837879d083b88fe0379ee46"
LEDGER = "72f7f57e702009187da80f6dc2936e73b141cfd06f98cc24afb66496ce20166e"
FABLE = "966ee56b92975657cc5620b341ba6845f8ef2b92dbfb7872fe6f2ff2df5be444"
BAND = "b472899f8ba9d9448a0d84127120bfe6ea23c68137f355dd61318143a51563bd"
LAW = "e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774"
CD, TD = 2000, 10**13
CL, CH, CAP = 520, 560, 15707963267949
COORDS = ("c_a", "c_b", "th_a", "th_b")
HIGH_FIELDS = (*COORDS, "witness_json_sha256", "witness_gz_sha256", "sha_f0", "sha_f1")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verified(path, digest):
    data = path.read_bytes()
    require(sha(data) == digest, f"SHA256 {path.name}")
    return data


def lines(data):
    return [json.loads(line) for line in data.splitlines()]


def tick(s, scale):
    n = F(s) * scale
    require(n.denominator == 1, f"nonintegral tick {s} at scale {scale}")
    return n.numerator


def ticks(bounds):
    return tuple(tick(s, k) for s, k in zip(bounds, (CD, CD, TD, TD), strict=True))


def read_rosters():
    low = json.loads(verified(CAMPAIGN / "roster.json", LOW))
    low_audit = json.loads(verified(CAMPAIGN / "audit/receipt.json", FABLE))
    require(low["law"] == low_audit["law"] == LAW and low_audit["producer_roster_sha256"] == LOW,
            "low law or independent receipt")
    require(low["source_leaves"] == len(low["contributing"]) == low_audit["matched_leaves"]
            == low_audit["accepted_results"] == 564, "low cardinality")
    arrival = json.loads(verified(REVIEW / "evidence/ARRIVAL.json", ARRIVAL))
    ledger = json.loads(verified(REVIEW / "evidence/ACTUAL-ARTIFACTS.json", LEDGER))
    require(arrival["actual_whole_tar_ledger_sha256"] == LEDGER and
            arrival["source_hashes"]["src/candidate.json"] == LAW and
            arrival["terminal_receipt_checked"] == HIGH, "high provenance")
    high = lines(verified(REVIEW / "replay_receipt.jsonl", HIGH))
    require(len(high) == arrival["receipt_rows_validated"] == 5832, "high cardinality")
    index = {}
    boxes = []
    for name, row in low["contributing"].items():
        bounds = ticks(row["c"] + row["theta"])
        require(bounds[3] <= TD // 2, f"low sector {name}")
        boxes.append(bounds)
    for row in high:
        key = (row["shard"], row["witness_gz"])
        require(key not in index and row["law_sha256"] == LAW and row["replay_ok"] is True
                and row["n_tent_bands"] == 0 and row["sha_f0"] != row["sha_f1"], f"high row {key}")
        index[key] = tuple(row[k] for k in HIGH_FIELDS)
        bounds = ticks(row[k] for k in COORDS)
        require(TD // 2 <= bounds[2], f"high sector {key}")
        boxes.append(bounds)
    require(len(set(boxes)) == len(boxes), "duplicate geometric rectangle")
    low_edges = sorted((cl, ch) for cl, ch, a, b in boxes if b == TD // 2)
    high_edges = sorted((cl, ch) for cl, ch, a, b in boxes if a == TD // 2)
    require(low_edges == high_edges == [(i, i+5) for i in range(CL, CH, 5)],
            "eight paired state faces at the low/high angle seam")
    return boxes, low["contributing"], low_audit, index, ledger


def cross_read(low, audit, high, ledger, low_dir, high_dir):
    if low_dir:
        pins = audit["fable_evidence_sha256"]
        leaves = json.loads(verified(low_dir / "leaves.json", pins["leaves.json"]))
        results = lines(verified(low_dir / "results.jsonl", pins["results.jsonl"]))
        for rows in (leaves, results):
            require(len(rows) == len(low) and {r["name"] for r in rows} == low.keys(),
                    "independent low identity set")
        for r in leaves:
            require(all(r[k] == low[r["name"]][k] for k in ("bytes", "sha256", "theta", "c")),
                    f"low decoded record {r['name']}")
        for r in results:
            source = low[r["name"]]
            require(r["ok"] is True and [r["detail"][k] for k in COORDS] ==
                    source["c"] + source["theta"], f"independent replay {r['name']}")
        print("Independent low readback: 564 leaf identities, bounds, hashes and accepted replay lines.")
    if high_dir:
        checked = {}
        for shard, pin in sorted(ledger["tar_snapshot"].items()):
            for cell in lines(verified(high_dir / (shard + ".jsonl"), pin["roster_sha256"])):
                for r in cell["leaves"]:
                    key = (shard, r["witness_gz"])
                    require(key not in checked, f"duplicate producer identity {key}")
                    checked[key] = tuple(r[k] for k in HIGH_FIELDS)
            # Independently bind an actual member of each uncompressed TAR to
            # both row layers. The first regular member is a deterministic sample.
            with tarfile.open(high_dir / (shard + "_witnesses.tar"), mode="r:") as archive:
                member = next(m for m in archive if m.isfile())
                compressed = archive.extractfile(member).read()
            raw = gzip.decompress(compressed)
            witness = json.loads(raw)
            require(witness["law_sha256"] == LAW, f"sample law {shard}")
            keys = tuple(witness[k] for k in COORDS)
            hashes = (sha(raw), sha(compressed), sha(witness["face0_raw"].encode()),
                      sha(witness["face1_raw"].encode()))
            require(keys + hashes == high[(shard, member.name)], f"sample witness bytes {shard}")
        require(checked == high, "high original/receipt identity, bounds or face mismatch")
        print("Original high readback: 16 pinned rosters, 5832 identities, bounds and four hashes each.")
        print("High byte samples: first regular member in each of 16 TARs, both decoded face hashes.")


def build_mesh(boxes):
    cuts = sorted({v for b in boxes for v in b[:2]})
    require(cuts[0] == CL and cuts[-1] == CH, "state endpoints")
    for cl, ch, a, b in boxes:
        require(CL <= cl < ch <= CH and 0 <= a < b <= CAP, "out-of-domain box")
    used = set()
    slabs = []
    for lo, hi in itertools.pairwise(cuts):
        fiber = sorted((b for b in boxes if b[0] <= lo and hi <= b[1]), key=lambda b: b[2])
        prev = 0
        runs = []
        for (cl, ch, step), part in itertools.groupby(fiber, key=lambda b: (b[0], b[1], b[3]-b[2])):
            group = list(part)
            start = group[0][2]
            for box in group:
                require(box[2] == prev, f"broken angular join on state ticks {lo}..{hi} at {prev}")
                used.add(box)
                prev = box[3]
            runs.append((cl, ch, start, step, len(group)))
        require(prev == CAP, f"angular cap on state ticks {lo}..{hi}")
        slabs.append((lo, hi, runs))
    expanded = {(cl, ch, a+i*d, a+(i+1)*d) for _, _, runs in slabs
                for cl, ch, a, d, n in runs for i in range(n)}
    require(used == expanded == set(boxes), "round-trip to source rectangles")
    return slabs


def band_i_start():
    record = json.loads(verified(ROOT / "upper/band-i/verified-export.json", BAND))
    row = record["items"]["S000"]
    buf = base64.b64decode(row["stdout_b64"], validate=True)
    require(row["exit_status"] == 0 and sha(buf) == row["stdout_sha256"] == row["reference_sha256"],
            "S000 verified output")
    match = re.search(rb"^Covered c intervals: \[([^,]+),([^\]]+)\]$", buf, flags=re.M)
    require(match is not None, "S000 covered interval")
    a, b = map(lambda value: F(value.decode()), match.groups())
    require(a == F(CH, CD) and b > a, "band-I lower seam")
    return a


def render(slabs, seam):
    out = ["import Mesh", "", "-- Generated losslessly from the pinned rational bounds by check.py.",
           "namespace FixedQ630", "", "def roster : List Slab := ["]
    for lo, hi, runs in slabs:
        entries = [f"    ⟨{cl}, {ch}, {a}, {d}, {n}⟩" for cl, ch, a, d, n in runs]
        out.extend([f"  ⟨{lo}, {hi}, [", ",\n".join(entries) + "]⟩,"])
    out[-1] = out[-1].removesuffix(",")
    out.extend(["]", "", f"noncomputable def bandIStart : ℝ := {seam.numerator} / {seam.denominator}",
                "", "end FixedQ630", ""])
    return "\n".join(out)


def negative_controls(boxes):
    seam = next(b for b in boxes if b[2] == TD // 2 and b[0] == CL)
    omitted = [b for b in boxes if b != seam]
    for label, broken in (("omitted high seam leaf", omitted),
                          ("one-tick inward high seam", omitted + [(*seam[:2], seam[2]+1, seam[3])])):
        try:
            build_mesh(broken)
        except ValueError as exc:
            require("broken angular join" in str(exc), f"unexpected rejection {exc}")
            print(f"Rejected {label}: {exc}")
        else:
            raise ValueError(f"accepted negative control {label}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--low-readback", type=Path, help="Fable low colab directory")
    parser.add_argument("--high-originals", type=Path, help="producer shards_v2 directory")
    parser.add_argument("--emit", action="store_true", help="write the generated Lean roster")
    args = parser.parse_args()
    boxes, low, audit, high, ledger = read_rosters()
    cross_read(low, audit, high, ledger, args.low_readback, args.high_originals)
    slabs = build_mesh(boxes)
    expected = render(slabs, band_i_start()).encode()
    file = HERE / "Roster.lean"
    if args.emit:
        file.write_bytes(expected)
    require(file.read_bytes() == expected, "generated Lean roster differs from exact inputs")
    negative_controls(boxes)
    print(f"{len(boxes)} source rectangles, {len(slabs)} common state slabs, "
          f"{sum(len(s[2]) for s in slabs)} runs; Roster.lean {sha(expected)}")


if __name__ == "__main__":
    main()
