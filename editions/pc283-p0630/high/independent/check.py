"""Reconcile the public numerical, structural and alteration records of the independent high-sector replay."""
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RECEIPT_SHA = "0ae7194386b4be7e20f595a984fb09249a17c869386d9a4122d16c38346f6df9"
DETAILS = ("th_a", "th_b", "c_a", "c_b", "pivot_band", "pivot_split",
           "nodes", "arcs_f0", "arcs_f1", "n_tent_bands")
KINDS = {"original", "widen_angle", "shift_state", "flow_unit", "swap_faces", "scale", "law", "tangent"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read(path, expected):
    raw = path.read_bytes()
    require(digest(raw) == expected, f"SHA-256 mismatch: {path.name}")
    return raw


def unique(rows, key):
    keyed = {}
    for row in rows:
        k = key(row)
        require(k not in keyed, f"duplicate row: {k}")
        keyed[k] = row
    return keyed


def label(row):
    return row["shard"], row["name"]


def field_set(row, fields):
    require(type(row) is dict and row.keys() == set(fields), "unexpected scientific fields")


def finite_positive(value):
    return type(value) in (float, int) and math.isfinite(value) and value > 0


def check_result(row, producer, edges):
    field_set(row, ("name", "shard", "seconds", "detail", "ok"))
    d = row["detail"]
    field_set(d, (*DETAILS, "elapsed_s", "base_edges"))
    require(row["ok"] is True and producer["replay_ok"] is True, "unsuccessful numerical row")
    require(all(type(d[k]) is type(producer[k]) and d[k] == producer[k] for k in DETAILS),
            "different target, pivot, node count or face arc count")
    require(d["n_tent_bands"] == 0 and type(d["base_edges"]) is int and d["base_edges"] == edges,
            "inconsistent debt or graph size")
    require(finite_positive(d["elapsed_s"]) and finite_positive(row["seconds"])
            and d["elapsed_s"] <= row["seconds"] + .006, "invalid numerical timing")


def check_leaf(row, producer):
    field_set(row, ("shard", "name", "bad", "gz_sha256", "bytes", "theta", "c", "sha_f0", "sha_f1",
                    "pivot_band", "pivot_split", "checks"))
    require(row["bad"] == [] and row["checks"] == 11 and type(row["bytes"]) is int and row["bytes"] > 0,
            "failed structural assessment")
    require(row["gz_sha256"] == producer["witness_gz_sha256"] and row["sha_f0"] != row["sha_f1"] and
            all(row[f] == producer[f] for f in ("sha_f0", "sha_f1", "pivot_band", "pivot_split")),
            "different compressed witness, ordered faces or pivot")
    require(row["theta"] == [producer["th_a"], producer["th_b"]] and
            row["c"] == [producer["c_a"], producer["c_b"]], "different structural box")


def check_controls(rows, names):
    expected = set()
    for shard in {s for s,n in names}:
        ordered = sorted(n for s,n in names if s == shard)
        expected.update((shard,n,kind) for n in (ordered[0],ordered[-1]) for kind in KINDS)
    actual = unique(rows, lambda r: (*label(r), r["kind"]))
    require(actual.keys() == expected and len(expected) == 256, "incomplete first-and-last alteration matrix")
    for (_,_,kind),r in actual.items():
        field_set(r, ("name", "shard", "kind", "ok", "reason"))
        require(r["ok"] is (kind == "original"), "unexpected control outcome")
        if kind == "original":
            require(r["reason"] is None, "original control reported a failure reason")
        else:
            require(type(r["reason"]) is str and 0 < len(r["reason"]) <= 200, "missing alteration diagnosis")
            if kind == "scale":
                require(r["reason"] == "exception: AssertionError: ", "scale equality assertion did not reject alteration")


def check():
    receipt = json.loads(read(HERE / "receipt.json", RECEIPT_SHA))
    require(receipt["schema"] == "fixed-q630-high-scientific-receipt/1", "wrong receipt format")
    pins = receipt["public_file_sha256"]
    raw = {n: read(HERE/n,pins[n]) for n in ("results.jsonl","controls.jsonl","leaves.jsonl","base-edges.json")}
    edges = json.loads(raw["base-edges.json"])
    records = {n:[json.loads(line) for line in raw[n].splitlines()] for n in ("results.jsonl","controls.jsonl","leaves.jsonl")}
    producer_raw = read(HERE.parent/"replay_receipt.jsonl", receipt["producer_receipt_sha256"])
    producer = unique(map(json.loads, producer_raw.splitlines()), lambda r:(r["shard"], r["witness_gz"]))
    require(len(producer) == 5832 and all(r["law_sha256"] == receipt["law_sha256"] for r in producer.values()),
            "producer scope or law differs")
    num = unique(records["results.jsonl"],label)
    leaves = unique(records["leaves.jsonl"],label)
    require(producer.keys() == num.keys() == leaves.keys(), "missing or extra numerical or structural identities")
    for k,p in producer.items():
        check_result(num[k], p, edges["/".join(k)])
        check_leaf(leaves[k], p)
    check_controls(records["controls.jsonl"], producer)
    # Recover the exact three worker-emitted scientific files, including their original ordering.
    # Structural files used indented JSON arrays; result and control JSONL used sorted keys.
    covered = set()
    for run in receipt["runs"]:
        shards = {f"shard_{i:03d}_of_016" for i in run["shards"]}
        require(not covered.intersection(shards), "overlapping worker shard sets")
        covered.update(shards)
        for public, original in (("leaves.jsonl","leaves.json"),("controls.jsonl","controls.jsonl"),
                                 ("results.jsonl","results.jsonl")):
            group = [r for r in records[public] if r["shard"] in shards]
            if original == "leaves.json":
                reconstructed = json.dumps(group, indent=0).encode()
            else:
                reconstructed = b"".join((json.dumps(r,sort_keys=True)+"\n").encode() for r in group)
            require(digest(reconstructed) == run["raw_scientific_file_sha256"][original],
                    f"raw independent file differs: shards {run['shards']} {original}")
    require(len(receipt["runs"]) == 7 and covered == {s for s,n in producer}, "independent run coverage")
    print("Independent high replay receipt verified: 7 complete runs, 5832 accepted numerical rows, "
          "11664 ordered structural face digests, 32 original controls and 224 rejected alterations.")
    print("All 21 original worker scientific file hashes reconstructed. This command checks archived evidence.")


if __name__ == "__main__":
    try:
        check()
    except (OSError,ValueError,TypeError,KeyError,IndexError) as error:
        sys.exit(f"Independent high receipt rejected: {error}")
