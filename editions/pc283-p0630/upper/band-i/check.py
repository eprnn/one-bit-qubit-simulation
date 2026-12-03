"""Check the two saved executions without running the scientific verifier."""
import base64
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def read(name):
    return (ROOT / name).read_bytes()


def digest(data):
    return sha256(data).hexdigest()


def decoded(record, field):
    return base64.b64decode(record[field], validate=True)


def check():
    if not __debug__:
        raise RuntimeError("Run without Python optimization so all checks execute.")
    run = read("author-run.txt")
    assert digest(run) == "f191f162084f9d0bc6cd06ae1e93101a263565077b41c4cfb519561dad76fc76"
    raw_records = [json.loads(line[6:]) for line in run.splitlines() if line.startswith(b"SLICE ")]
    author = {r["i"]: r for r in raw_records}
    assert len(raw_records) == len(author) == 40
    ledger = read("author-stdout.sha256")
    hashes = dict(line.split()[::-1] for line in ledger.decode().splitlines())
    export_bytes = read("verified-export.json")
    assert digest(export_bytes) == "b472899f8ba9d9448a0d84127120bfe6ea23c68137f355dd61318143a51563bd"
    export = json.loads(export_bytes)
    manifest_bytes = read("replay-manifest.json")
    manifest = json.loads(manifest_bytes)
    assert export["manifest_sha256"] == digest(manifest_bytes)
    assert manifest["evidence_sha256"]["author_SHA256SUMS"] == digest(ledger)
    assert manifest["verifier_sha256"] == digest(read("ramp_range.py"))
    assert manifest["requirements_sha256"] == digest(read("requirements.txt"))
    ids = [f"S{i:03}" for i in range(40)]
    assert export["all_match"] and export["expected_items"] == export["verified_items"] == ids
    assert sorted(export["parts"]) == sorted(export["items"]) == sorted(manifest["examples"]) == ids
    assert sorted(hashes) == [name + ".txt" for name in ids]
    margins = []
    for i, name in enumerate(ids):
        a = author[i]
        r = export["items"][name]
        part = export["parts"][name]
        case = manifest["examples"][name]
        raw = decoded(a, "b64")
        assert raw == decoded(r, "stdout_b64") == decoded(part, "stdout_b64")
        h = digest(raw)
        assert h == a["sha256"] == hashes[name+".txt"] == manifest["evidence_sha256"][name+".txt"]
        assert h == case["sha256"] == part["stdout_sha256"] == r["reference_sha256"] == r["stdout_sha256"]
        assert part["items"] == [name] and r["name"] == name and part["matched_reference"] and r["matched_reference"]
        assert r["exit_status"] == a["exit"] == case["expected_exit"] == 0
        assert r["manifest_sha256"] == export["manifest_sha256"] and r["verifier_sha256"] == manifest["verifier_sha256"]
        argv = r["argv"]
        assert argv == case["argv"] and argv[:4] == ["-I","-B","ramp_range.py","--lower"] and argv[5] == "--upper"
        assert argv[7:] == ["--width",".00025","--gain","6.75","--polar","576","--latitudes","576","--azimuths","1152","--cut-bins","192","--require-all"]
        header, row, coverage, minimum = raw.decode("ascii").splitlines()
        assert header == "scale=1000000000 angular_boxes=576x576x1152 cut_bins=192 panels=2048 gain=27/4"
        match = re.fullmatch(r"c=\[([^,]+),([^\]]+)\] a=\[([^,]+),([^\]]+)\] mass_at_bracket=\[([^,]+),([^\]]+)\] tent_lower=(\S+) margin=(\S+) worst_v=\[([^,]+),([^\]]+)\] worst_polar_band=(\d+) POS", row)
        assert match is not None, name
        lo, hi, al, ah, ml, mh, tent, margin, vl, vh, polar = map(Fraction, match.groups())
        assert lo == Fraction(1120+i,4000) == Fraction(argv[4]) == Fraction(a["lower"])
        assert hi == Fraction(1121+i,4000) == Fraction(argv[6]) == Fraction(a["upper"])
        assert tuple(map(Fraction, case["c"])) == (lo, hi)
        assert 0 < al < ah <= 2 and mh < 1 < ml and tent-ah == margin > 0
        assert 0 <= vl < vh <= 1 and vh-vl == Fraction(1,192) and (192*vl).denominator == 1 and 0 <= polar < 576
        assert coverage == f"Covered c intervals: [{lo},{hi}]"
        assert minimum == f"Smallest margin lower endpoint {margin} on [{lo},{hi}]"
        margins.append(margin)
    assert min(margins) == Fraction(1451842430879744821,384000000000000000000) == margins[0]
    print(f"PASS: 40 matched outputs, c=[7/25,29/100], p=[16/25,129/200], least margin {min(margins)} (S000).")


if __name__ == "__main__":
    check()
