#!/usr/bin/env python3
"""
Hardened Standalone 100% Solver-Free OFF-VM Verifier for Neon's Fixed-Q630 High-Angle Sector
[1/2, 15707963267949/10^13] x [13/50, 7/25] (p in [0.630, 0.640], frozen mu_0.26, NO TENT).

Terminal acceptance requires ALL of the following with ZERO sampling gaps:
  1. Exact SHA-256 binding of ALL pinned high-sector source files + candidate.json BEFORE import
     (including sealed replay_p610_box2d_witness.py 5e822533... and certify_p610_box2d_twoface.py d99fd26d...).
  2. 180-bit Arb check that END_FRAC = 15707963267949/10^13 strictly exceeds pi/2.
  3. 100% decompression and full header/coordinate/law/no-tent/both-face digest audit of EVERY
     archived witness in EVERY shard tar (exact 1-to-1 bijection, zero missing, zero extra members).
  4. Exact closed Q 2D area + sweep-line tiling built directly from decompressed archived witnesses,
     with explicitly asserted Boolean return (ok_u is True) + 5/5 mandatory negative controls rejected
     + explicit coordinate verification of all 4 corners and full 1D covers of both theta=1/2 and
     terminal theta=END_FRAC (> pi/2) boundaries.
  5. Authenticated 100% solver-free zero-scipy/zero-numpy replay evidence covering EVERY archived leaf:
     - Default (--replay-all): independently replays 100% of archived leaves directly from shard tars
       (optionally emitting a canonical SHA-bound replay receipt via --write-replay-receipt).
     - Or (--replay-receipt PATH): authenticates an independent 100% replay receipt bound to the exact
       source_bundle_sha256, EXPECTED_LAW_SHA, and every archived leaf's coordinates + both-face digests,
       PLUS live fresh solver-free replay of all 4 corners, ALL terminal pi/2 (th_b == END_FRAC) leaves,
       ALL seam (th_a == 1/2) leaves, deepest leaves, stratified sample, and 3/3 live witness tamper controls.
     - Partial/pilot runs require explicit --non-terminal-audit and NEVER grant terminal acceptance.
"""
import argparse
import copy
import gzip
import hashlib
import json
import os
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC_DIR = HERE / "src"

EXPECTED_LAW_SHA = "e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774"
EXPECTED_SOURCE_SHAS = {
    "arb_fstar_exact.py": "7e8c1b6ffb85edd04899566a663e32f3fe044c586dcd9fd16e50754d0c1517c3",
    "arb_fstar_shifted.py": "81259236f43cb46344a4d3533667e7aa9a4eadd8a925167d9646cca81c437998",
    "candidate.json": EXPECTED_LAW_SHA,
    "certify_p610_box2d_twoface.py": "d99fd26df8f571472afdf28058e42b54b507409b5cc484eb367d7d6a9036dd03",
    "flow.cpp": "20c19161850218d51fe6f12ac5f475d3d58f399172f28ee8ceaa83e9f53a26c0",
    "replay_p610_box2d_witness.py": "5e82253317025271a1019f26414d48897d0f713eaf7dafbf48056a24ff7d7df8",
    "verify_box2d_union.py": "38d84e172824c087fb7332a059ca4ee50a5f85b11217535bf3521779bfa34e65",
}

TH_LO = Fraction(1, 2)
END_FRAC = Fraction(15707963267949, 10**13)
C_LO = Fraction(13, 50)
C_HI = Fraction(7, 25)
EXPECTED_SCHEMA = "pc283_twoface_box2d_tent_v2"
EXPECTED_NEG_KEYS = {"dropped_leaf", "theta_gap", "c_gap", "overlap", "equal_area_gap_overlap"}


def verify_pinned_sources(src_dir: Path, law_json: Path) -> str:
    """Verify exact SHA-256 of EVERY pinned source file and law JSON BEFORE importing src/."""
    manifest_lines = []
    for fname in sorted(EXPECTED_SOURCE_SHAS):
        p = src_dir / fname
        if not p.is_file():
            raise RuntimeError(f"Missing pinned source file: {p}")
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        exp = EXPECTED_SOURCE_SHAS[fname]
        if got != exp:
            raise RuntimeError(f"Pinned source SHA mismatch for {fname}: got {got} != expected {exp}")
        manifest_lines.append(f"{got}  {fname}\n")
    law_sha = hashlib.sha256(law_json.read_bytes()).hexdigest()
    if law_sha != EXPECTED_LAW_SHA:
        raise RuntimeError(f"Law JSON SHA mismatch for {law_json}: got {law_sha} != expected {EXPECTED_LAW_SHA}")
    return hashlib.sha256("".join(manifest_lines).encode("ascii")).hexdigest()


def _check_face_raw_format(raw: object, expected_sha: str, expected_nodes: int, label: str, tag: str, name: str) -> None:
    if not isinstance(raw, str) or not raw:
        raise RuntimeError(f"Empty/non-string {label} in {tag}/{name}")
    lines = raw.splitlines()
    if len(lines) < 3 or not lines[0].startswith("FLOW ") or not lines[1].startswith("REACH ") or not lines[2].startswith("USED "):
        raise RuntimeError(f"Malformed {label} header in {tag}/{name}")
    reach_toks = lines[1].split()[1:]
    if not reach_toks:
        raise RuntimeError(f"Empty REACH in {label} of {tag}/{name}")
    reach_ids = {int(t) for t in reach_toks}
    if expected_nodes not in reach_ids or (expected_nodes + 1) in reach_ids or max(reach_ids) != expected_nodes or min(reach_ids) < 0:
        raise RuntimeError(
            f"{label} REACH node-id mismatch in {tag}/{name}: expected src={expected_nodes}, got min={min(reach_ids)} max={max(reach_ids)}"
        )
    got_sha = hashlib.sha256(raw.encode("ascii")).hexdigest()
    if got_sha != expected_sha:
        raise RuntimeError(f"{label} SHA mismatch in {tag}/{name}: got {got_sha} != expected {expected_sha}")


def _audit_single_shard(task):
    """Decompress and audit EVERY archived witness record inside one shard tar."""
    tag, jf_str, tf_str, require_no_tent = task
    jf = Path(jf_str)
    tf_p = Path(tf_str)
    if not jf.is_file() or not tf_p.is_file():
        raise RuntimeError(f"Missing shard files for {tag}: {jf} / {tf_p}")

    sys.path.insert(0, str(SRC_DIR))
    from verify_box2d_union import verify_2d_exact_tiling

    expected_in_shard = {}
    cell_ids = []
    for lineno, line in enumerate(jf.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        rec = json.loads(line)
        if rec.get("ok") is not True:
            raise RuntimeError(f"Failed cell in {tag} line {lineno}: {rec}")
        cid = int(rec["cell_id"])
        cell_ids.append(cid)
        leaves = rec.get("leaves")
        if not isinstance(leaves, list) or not leaves:
            raise RuntimeError(f"Empty leaves for cell {cid} in {tag}")
        if int(rec.get("n_leaves", -1)) != len(leaves) or int(rec.get("saved_witnesses", -1)) != len(leaves):
            raise RuntimeError(
                f"Roster leaf/witness count mismatch in {tag} cell={cid}: "
                f"n_leaves={rec.get('n_leaves')} saved_witnesses={rec.get('saved_witnesses')} actual={len(leaves)}"
            )
        c_ta, c_tb, c_ca, c_cb = [Fraction(x) for x in rec["box"]]
        cell_leaf_boxes = []
        for lf in leaves:
            if lf.get("replay_ok") is not True:
                raise RuntimeError(f"Leaf replay_ok != True in {tag} cell={cid}: {lf}")
            if int(lf.get("nodes", -1)) <= 0:
                raise RuntimeError(f"Invalid roster nodes in {tag} cell={cid}: {lf}")
            if require_no_tent and int(lf.get("n_tent_bands", -1)) != 0:
                raise RuntimeError(f"Non-zero n_tent_bands in {tag} cell={cid}: {lf}")
            wname = lf.get("witness_gz")
            if not isinstance(wname, str) or not wname:
                raise RuntimeError(f"Missing witness_gz in {tag} cell={cid}")
            if wname in expected_in_shard:
                raise RuntimeError(f"Duplicate witness_gz {wname} in {tag}")
            if not lf.get("witness_gz_sha256") or not lf.get("witness_json_sha256") or not lf.get("sha_f0") or not lf.get("sha_f1"):
                raise RuntimeError(f"Missing required hashes in {tag}/{wname}")
            cell_leaf_boxes.append((Fraction(lf["th_a"]), Fraction(lf["th_b"]), Fraction(lf["c_a"]), Fraction(lf["c_b"])))
            expected_in_shard[wname] = lf
        ok_cell, _ = verify_2d_exact_tiling(cell_leaf_boxes, c_ta, c_tb, c_ca, c_cb)
        if ok_cell is not True:
            raise RuntimeError(f"Cell {cid} leaves do not tile parent box in {tag}")

    seen_in_tar = set()
    archived_records = []
    with tarfile.open(tf_p, "r") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                raise RuntimeError(f"Unexpected non-file tar member {m.name} in {tag}")
            if m.name in seen_in_tar:
                raise RuntimeError(f"Duplicate tar member {m.name} in {tag}")
            if m.name not in expected_in_shard:
                raise RuntimeError(f"Extra/unreferenced tar member {m.name} in {tag}")
            seen_in_tar.add(m.name)
            lf = expected_in_shard[m.name]
            raw_gz = tf.extractfile(m).read()
            gz_sha = hashlib.sha256(raw_gz).hexdigest()
            if gz_sha != lf["witness_gz_sha256"]:
                raise RuntimeError(f"Tar gz SHA mismatch in {tag}/{m.name}")
            raw_json = gzip.decompress(raw_gz)
            json_sha = hashlib.sha256(raw_json).hexdigest()
            if json_sha != lf["witness_json_sha256"]:
                raise RuntimeError(f"Decompressed JSON SHA mismatch in {tag}/{m.name}")
            w = json.loads(raw_json.decode("ascii"))
            if w.get("schema") != EXPECTED_SCHEMA:
                raise RuntimeError(f"Bad witness schema in {tag}/{m.name}: {w.get('schema')}")
            if w.get("law_sha256") != EXPECTED_LAW_SHA:
                raise RuntimeError(f"Witness law_sha256 mismatch in {tag}/{m.name}: {w.get('law_sha256')}")
            for k in ("th_a", "th_b", "c_a", "c_b"):
                if str(w.get(k)) != str(lf[k]) or Fraction(w[k]) != Fraction(lf[k]):
                    raise RuntimeError(f"Coordinate mismatch on {k} in {tag}/{m.name}: {w.get(k)} != {lf[k]}")
            for k in ("pivot_band", "pivot_split", "m_interior"):
                if int(w[k]) != int(lf[k]):
                    raise RuntimeError(f"Metadata mismatch on {k} in {tag}/{m.name}: {w[k]} != {lf[k]}")
            for k in ("band_xs_hex", "band_sl_hex", "band_mode_u", "band_xm_hex", "band_xp_hex"):
                if not isinstance(w.get(k), list) or len(w[k]) != 32:
                    raise RuntimeError(f"Invalid 32-band array {k} in {tag}/{m.name}")
            decoded_nodes = 0
            for r_band, (xs_r, sl_r) in enumerate(zip(w["band_xs_hex"], w["band_sl_hex"])):
                if not isinstance(xs_r, list) or len(xs_r) < 2:
                    raise RuntimeError(f"Invalid band_xs_hex[{r_band}] in {tag}/{m.name}")
                if not isinstance(sl_r, list) or len(sl_r) != len(xs_r) - 2:
                    raise RuntimeError(f"Invalid band_sl_hex[{r_band}] len in {tag}/{m.name}: {len(sl_r)} != {len(xs_r) - 2}")
                xs_vals = [float.fromhex(hx) for hx in xs_r]
                if xs_vals[0] != 0.0 or xs_vals[-1] != 1.0 or not all(a < b for a, b in zip(xs_vals, xs_vals[1:])):
                    raise RuntimeError(f"Non-monotone or bad endpoint band_xs_hex[{r_band}] in {tag}/{m.name}")
                decoded_nodes += len(xs_r) - 1
            roster_nodes = int(lf["nodes"])
            if decoded_nodes != roster_nodes:
                raise RuntimeError(f"Roster nodes mismatch in {tag}/{m.name}: roster={roster_nodes} != decoded={decoded_nodes}")
            pband = int(w["pivot_band"])
            psplit = int(w["pivot_split"])
            if not (0 <= pband < 32 and 0 < psplit < len(w["band_xs_hex"][pband]) - 1):
                raise RuntimeError(f"Invalid pivot ({pband},{psplit}) for band size in {tag}/{m.name}")
            decoded_tent_bands = sum(1 for xm, xp in zip(w["band_xm_hex"], w["band_xp_hex"]) if xm is not None or xp is not None)
            if decoded_tent_bands != int(lf["n_tent_bands"]):
                raise RuntimeError(f"Roster n_tent_bands mismatch in {tag}/{m.name}: roster={lf['n_tent_bands']} != decoded={decoded_tent_bands}")
            if require_no_tent:
                if decoded_tent_bands != 0 or not (all(v is None for v in w["band_xm_hex"]) and all(v is None for v in w["band_xp_hex"])):
                    raise RuntimeError(f"Tent breakpoint present in no-tent archive {tag}/{m.name}")
            _check_face_raw_format(w.get("face0_raw"), lf["sha_f0"], decoded_nodes, "face0_raw", tag, m.name)
            _check_face_raw_format(w.get("face1_raw"), lf["sha_f1"], decoded_nodes, "face1_raw", tag, m.name)
            archived_records.append({
                "shard": tag,
                "tar_path": tf_str,
                "witness_gz": m.name,
                "cell_id": int(lf["cell_id"]),
                "depth": int(lf["depth"]),
                "th_a": w["th_a"],
                "th_b": w["th_b"],
                "c_a": w["c_a"],
                "c_b": w["c_b"],
                "nodes": decoded_nodes,
                "n_tent_bands": decoded_tent_bands,
                "m_interior": int(w["m_interior"]),
                "pivot_band": pband,
                "pivot_split": psplit,
                "witness_gz_sha256": gz_sha,
                "witness_json_sha256": json_sha,
                "sha_f0": lf["sha_f0"],
                "sha_f1": lf["sha_f1"],
                "law_sha256": w["law_sha256"],
            })

    if len(seen_in_tar) != len(expected_in_shard):
        missing = sorted(set(expected_in_shard) - seen_in_tar)[:5]
        raise RuntimeError(f"Missing archived witnesses in {tag}: {len(seen_in_tar)}/{len(expected_in_shard)} (e.g. {missing})")
    return tag, cell_ids, archived_records


_REPLAY_CERT = None
_REPLAY_SOURCE_BUNDLE_SHA = None


def _init_replay_worker(law_json_str: str, source_bundle_sha: str):
    global _REPLAY_CERT, _REPLAY_SOURCE_BUNDLE_SHA
    sys.path.insert(0, str(SRC_DIR))
    from certify_p610_box2d_twoface import TwoFaceBox2DCertifier
    _REPLAY_CERT = TwoFaceBox2DCertifier(law_json_str, solver_path="/nonexistent/solver_disabled")
    assert _REPLAY_CERT.law_sha256 == EXPECTED_LAW_SHA
    _REPLAY_SOURCE_BUNDLE_SHA = source_bundle_sha


def _replay_tar_batch(task):
    """Independently replay a list of archived witnesses from one shard tar (ZERO solver, ZERO scipy/numpy)."""
    tar_path_str, wanted_recs = task
    want = {r["witness_gz"]: r for r in wanted_recs}
    out = []
    with tarfile.open(tar_path_str, "r") as tf:
        for m in tf.getmembers():
            if m.name not in want:
                continue
            r = want[m.name]
            raw_gz = tf.extractfile(m).read()
            assert hashlib.sha256(raw_gz).hexdigest() == r["witness_gz_sha256"]
            raw_json = gzip.decompress(raw_gz)
            assert hashlib.sha256(raw_json).hexdigest() == r["witness_json_sha256"]
            w = json.loads(raw_json.decode("ascii"))
            assert w["law_sha256"] == EXPECTED_LAW_SHA
            assert w["th_a"] == r["th_a"] and w["th_b"] == r["th_b"] and w["c_a"] == r["c_a"] and w["c_b"] == r["c_b"]
            assert hashlib.sha256(w["face0_raw"].encode("ascii")).hexdigest() == r["sha_f0"]
            assert hashlib.sha256(w["face1_raw"].encode("ascii")).hexdigest() == r["sha_f1"]
            ok_r, info_r = _REPLAY_CERT.replay_witness(w)
            if ok_r is not True:
                raise RuntimeError(f"Fresh solver-free replay FAILED for {r['shard']}/{m.name}: {info_r}")
            if int(info_r["nodes"]) != int(r["nodes"]):
                raise RuntimeError(f"Replay nodes mismatch for {r['shard']}/{m.name}: replay={info_r['nodes']} != decoded/roster={r['nodes']}")
            if int(info_r["n_tent_bands"]) != int(r["n_tent_bands"]):
                raise RuntimeError(f"Replay n_tent_bands mismatch for {r['shard']}/{m.name}: replay={info_r['n_tent_bands']} != decoded/roster={r['n_tent_bands']}")
            assert "scipy" not in sys.modules and "numpy" not in sys.modules
            out.append({
                "shard": r["shard"],
                "witness_gz": r["witness_gz"],
                "th_a": r["th_a"],
                "th_b": r["th_b"],
                "c_a": r["c_a"],
                "c_b": r["c_b"],
                "witness_gz_sha256": r["witness_gz_sha256"],
                "witness_json_sha256": r["witness_json_sha256"],
                "sha_f0": r["sha_f0"],
                "sha_f1": r["sha_f1"],
                "law_sha256": EXPECTED_LAW_SHA,
                "source_bundle_sha256": _REPLAY_SOURCE_BUNDLE_SHA,
                "m_interior": int(r["m_interior"]),
                "pivot_band": int(info_r["pivot_band"]),
                "pivot_split": int(info_r["pivot_split"]),
                "n_tent_bands": int(info_r["n_tent_bands"]),
                "nodes": int(info_r["nodes"]),
                "arcs_f0": int(info_r["arcs_f0"]),
                "arcs_f1": int(info_r["arcs_f1"]),
                "replay_ok": True,
                "elapsed_s": info_r["elapsed_s"],
            })
    assert len(out) == len(wanted_recs), f"Replay batch count mismatch in {tar_path_str}: {len(out)} != {len(wanted_recs)}"
    return out


def verify_1d_exact_cover(intervals, lo: Fraction, hi: Fraction, label: str) -> None:
    """Verify exact gap-free, overlap-free 1D cover of [lo, hi] by exact Fractions."""
    spans = sorted(intervals)
    if not spans or spans[0][0] != lo or spans[-1][1] != hi:
        raise RuntimeError(f"1D boundary {label} cover endpoint mismatch: {spans[:2]} .. {spans[-2:]}")
    for (a1, b1), (a2, b2) in zip(spans, spans[1:]):
        if not (a1 < b1 and b1 == a2):
            raise RuntimeError(f"1D boundary {label} cover gap/overlap: ({a1},{b1}) vs ({a2},{b2})")


def run_live_witness_tamper_controls(cert, tar_path: str, witness_gz: str) -> dict:
    """Verify live that tampering face0, face1, or claimed c_b is rejected by solver-free replay."""
    with tarfile.open(tar_path, "r") as tf:
        raw_gz = tf.extractfile(witness_gz).read()
    w0 = json.loads(gzip.decompress(raw_gz).decode("ascii"))
    results = {}

    # 1. Corrupt face0 FLOW line (+1)
    w1 = copy.deepcopy(w0)
    l0 = w1["face0_raw"].splitlines()
    fl = l0[0].split()
    l0[0] = f"FLOW {int(fl[1]) + 1}"
    w1["face0_raw"] = "\n".join(l0) + "\n"
    ok1, info1 = cert.replay_witness(w1)
    assert ok1 is False, f"face0 tamper unexpectedly passed: {info1}"
    results["tamper_face0_flow"] = info1.get("reason")

    # 2. Corrupt face1 FLOW line (+1)
    w2 = copy.deepcopy(w0)
    l1 = w2["face1_raw"].splitlines()
    fl1 = l1[0].split()
    l1[0] = f"FLOW {int(fl1[1]) + 1}"
    w2["face1_raw"] = "\n".join(l1) + "\n"
    ok2, info2 = cert.replay_witness(w2)
    assert ok2 is False, f"face1 tamper unexpectedly passed: {info2}"
    results["tamper_face1_flow"] = info2.get("reason")

    # 3. Inflate c_b by +1/100 without re-certifying
    w3 = copy.deepcopy(w0)
    w3["c_b"] = str(Fraction(w3["c_b"]) + Fraction(1, 100))
    ok3, info3 = cert.replay_witness(w3)
    assert ok3 is False, f"c_b inflation tamper unexpectedly passed: {info3}"
    results["tamper_coord_c_b_inflation"] = info3.get("reason")
    return results


def authenticate_replay_receipt(receipt_path: Path, all_records: list, source_bundle_sha: str) -> dict:
    """Verify an independent 100% solver-free replay receipt covers EVERY archived leaf with exact hashes."""
    if not receipt_path.is_file():
        raise RuntimeError(f"Missing replay receipt: {receipt_path}")
    expected_by_key = {(r["shard"], r["witness_gz"]): r for r in all_records}
    seen = set()
    for lineno, line in enumerate(receipt_path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        row = json.loads(line)
        key = (row.get("shard"), row.get("witness_gz"))
        if key not in expected_by_key:
            raise RuntimeError(f"Unexpected leaf in replay receipt line {lineno}: {key}")
        if key in seen:
            raise RuntimeError(f"Duplicate leaf in replay receipt line {lineno}: {key}")
        seen.add(key)
        ref = expected_by_key[key]
        if row.get("replay_ok") is not True:
            raise RuntimeError(f"Replay receipt row not ok at line {lineno}: {key}")
        if int(row.get("n_tent_bands", -1)) != 0:
            raise RuntimeError(f"Replay receipt non-zero n_tent_bands at line {lineno}: {key}")
        if row.get("source_bundle_sha256") != source_bundle_sha:
            raise RuntimeError(f"Replay receipt source_bundle_sha256 mismatch at line {lineno}")
        if row.get("law_sha256") != EXPECTED_LAW_SHA:
            raise RuntimeError(f"Replay receipt law_sha256 mismatch at line {lineno}")
        for k in ("th_a", "th_b", "c_a", "c_b", "witness_gz_sha256", "witness_json_sha256", "sha_f0", "sha_f1"):
            if row.get(k) != ref[k]:
                raise RuntimeError(f"Replay receipt field {k} mismatch for {key}: {row.get(k)} != {ref[k]}")
        for k in ("nodes", "n_tent_bands", "m_interior", "pivot_band", "pivot_split"):
            if int(row.get(k, -1)) != int(ref[k]):
                raise RuntimeError(f"Replay receipt integer field {k} mismatch for {key}: {row.get(k)} != {ref[k]}")
    if len(seen) != len(expected_by_key):
        raise RuntimeError(f"Replay receipt incomplete: {len(seen)}/{len(expected_by_key)} leaves")
    receipt_sha = hashlib.sha256(receipt_path.read_bytes()).hexdigest()
    return {"receipt_path": str(receipt_path), "receipt_sha256": receipt_sha, "authenticated_leaves": len(seen)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("law_json", type=Path)
    ap.add_argument("--shards-dir", type=Path, default=HERE / "shards_v2")
    ap.add_argument("--num-shards", type=int, default=16)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--replay-all", action="store_true", help="Replay 100%% of archived leaves live (default for terminal acceptance if no --replay-receipt).")
    ap.add_argument("--replay-receipt", type=Path, default=None, help="Authenticate an independent 100%% solver-free replay receipt JSONL + live boundary/sample replays.")
    ap.add_argument("--write-replay-receipt", type=Path, default=None, help="Write deterministic per-leaf replay receipt JSONL when running --replay-all.")
    ap.add_argument("--replay-sample", type=int, default=32, help="Extra stratified live replays alongside corners/boundaries when using --replay-receipt or --non-terminal-audit.")
    ap.add_argument("--single-shard", type=int, default=None, help="Inspect only one shard index (requires --non-terminal-audit).")
    ap.add_argument("--non-terminal-audit", action="store_true", help="Explicit non-terminal pilot/sample audit mode (NEVER grants terminal acceptance).")
    args = ap.parse_args()

    t0 = time.time()
    if args.single_shard is not None and not args.non_terminal_audit:
        raise RuntimeError("--single-shard cannot grant terminal acceptance; pass --non-terminal-audit explicitly.")
    if args.write_replay_receipt is not None and not args.replay_all:
        raise RuntimeError("--write-replay-receipt requires --replay-all.")

    # 1. Bind ALL pinned high-sector source & law SHA-256 digests BEFORE importing src/!
    source_bundle_sha = verify_pinned_sources(SRC_DIR, args.law_json)
    print(f"PINNED SOURCE & LAW DIGEST AUDIT PASS: source_bundle_sha256={source_bundle_sha}", flush=True)
    for fname in sorted(EXPECTED_SOURCE_SHAS):
        print(f"  pinned {fname:32s} {EXPECTED_SOURCE_SHAS[fname]}", flush=True)

    sys.path.insert(0, str(SRC_DIR))
    from flint import arb, ctx
    ctx.prec = 180
    assert arb(END_FRAC.numerator) / arb(END_FRAC.denominator) > arb.pi() / arb(2), "END_FRAC must strictly exceed pi/2!"
    from certify_p610_box2d_twoface import TwoFaceBox2DCertifier
    from verify_box2d_union import verify_2d_exact_tiling, run_negative_controls

    # 2. 100% decompression + header/coordinate/law/no-tent/both-face audit on EVERY archived witness!
    shard_indices = [args.single_shard] if args.single_shard is not None else list(range(args.num_shards))
    shard_tasks = []
    for s in shard_indices:
        tag = f"shard_{s:03d}_of_{args.num_shards:03d}"
        shard_tasks.append((tag, str(args.shards_dir / f"{tag}.jsonl"), str(args.shards_dir / f"{tag}_witnesses.tar"), True))

    all_records = []
    seen_cell_ids = set()
    if args.workers > 1 and len(shard_tasks) > 1:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(shard_tasks))) as ex:
            futs = [ex.submit(_audit_single_shard, t) for t in shard_tasks]
            shard_results = [f.result() for f in futs]
        shard_results.sort(key=lambda x: x[0])
    else:
        shard_results = [_audit_single_shard(t) for t in shard_tasks]

    for tag, cids, recs in shard_results:
        for cid in cids:
            if cid in seen_cell_ids:
                raise RuntimeError(f"Duplicate cell_id {cid} across shards (seen again in {tag})")
            seen_cell_ids.add(cid)
        all_records.extend(recs)
        print(f"FULL ARCHIVE RECORD AUDIT PASS: {tag} ({len(recs)}/{len(recs)} leaves decompressed; coords/law/no-tent/both-faces verified)", flush=True)

    assert all_records, "No archived records found!"

    # 3. Exact closed Q 2D tiling built DIRECTLY from decompressed archived witnesses!
    archived_boxes = [(Fraction(r["th_a"]), Fraction(r["th_b"]), Fraction(r["c_a"]), Fraction(r["c_b"])) for r in all_records]

    # Explicit coordinate selection of boundaries & terminal pi/2 cells
    term_pi2_idx = [i for i, r in enumerate(all_records) if Fraction(r["th_b"]) == END_FRAC]
    seam_half_idx = [i for i, r in enumerate(all_records) if Fraction(r["th_a"]) == TH_LO]
    corner_specs = {
        "corner_seam_c_lo": (TH_LO, None, C_LO, None),
        "corner_seam_c_hi": (TH_LO, None, None, C_HI),
        "corner_term_pi2_c_lo": (None, END_FRAC, C_LO, None),
        "corner_term_pi2_c_hi": (None, END_FRAC, None, C_HI),
    }
    corner_idx = {}
    for cname, (eta, etb, eca, ecb) in corner_specs.items():
        hits = [
            i for i, r in enumerate(all_records)
            if (eta is None or Fraction(r["th_a"]) == eta)
            and (etb is None or Fraction(r["th_b"]) == etb)
            and (eca is None or Fraction(r["c_a"]) == eca)
            and (ecb is None or Fraction(r["c_b"]) == ecb)
        ]
        corner_idx[cname] = hits

    if args.single_shard is None:
        ok_u, stats = verify_2d_exact_tiling(archived_boxes, TH_LO, END_FRAC, C_LO, C_HI)
        assert ok_u is True, f"2D exact tiling returned {ok_u}: {stats}"
        assert stats.get("exact_area_match") is True and stats.get("n_boxes") == len(archived_boxes)
        assert stats["th_lo"] == str(TH_LO) and stats["th_hi"] == str(END_FRAC)
        assert stats["c_lo"] == str(C_LO) and stats["c_hi"] == str(C_HI)

        neg = run_negative_controls(archived_boxes, TH_LO, END_FRAC, C_LO, C_HI)
        assert set(neg.keys()) == EXPECTED_NEG_KEYS, f"Negative control mismatch: {neg.keys()}"

        # Assert all 4 corners exist uniquely and both theta=1/2 & terminal pi/2 edges cover [C_LO, C_HI]
        for cname, hits in corner_idx.items():
            assert len(hits) == 1, f"Expected unique {cname}, found {len(hits)}"
        assert term_pi2_idx, "No terminal pi/2 (th_b == END_FRAC) leaves found!"
        assert seam_half_idx, "No seam (th_a == 1/2) leaves found!"
        verify_1d_exact_cover([(Fraction(all_records[i]["c_a"]), Fraction(all_records[i]["c_b"])) for i in term_pi2_idx], C_LO, C_HI, "terminal_pi2")
        verify_1d_exact_cover([(Fraction(all_records[i]["c_a"]), Fraction(all_records[i]["c_b"])) for i in seam_half_idx], C_LO, C_HI, "seam_th_1_2")

        print("EXACT CLOSED Q 2D TILING PASS (ok_u=True):", json.dumps(stats, indent=2), flush=True)
        print("5/5 TILING NEGATIVE CONTROLS REJECTED:", sorted(neg.keys()), flush=True)
        print(f"EXPLICIT COORDINATE BOUNDARIES PASS: 4/4 corners, {len(seam_half_idx)} seam (th_a=1/2) leaves, {len(term_pi2_idx)} terminal pi/2 (th_b={END_FRAC}) leaves.", flush=True)
    else:
        print(f"NON-TERMINAL SINGLE-SHARD MODE: skipping closed-domain union; found {len(term_pi2_idx)} terminal pi/2 leaves and {len(seam_half_idx)} seam leaves in shard {args.single_shard}.", flush=True)

    # 4. Authenticated Solver-Free Replay Evidence
    do_replay_all = args.replay_all or (args.replay_receipt is None and not args.non_terminal_audit)
    receipt_info = None
    if args.replay_receipt is not None:
        receipt_info = authenticate_replay_receipt(args.replay_receipt, all_records, source_bundle_sha)
        print("AUTHENTICATED 100% REPLAY RECEIPT PASS:", json.dumps(receipt_info), flush=True)

    if do_replay_all:
        to_replay = all_records
    else:
        chosen = set()
        for hits in corner_idx.values():
            chosen.update(hits)
        chosen.update(term_pi2_idx)
        chosen.update(seam_half_idx)
        deep = [i for i, r in enumerate(all_records) if r["depth"] >= 2]
        chosen.update(deep[:16])
        stride = max(1, len(all_records) // max(1, args.replay_sample))
        for i in range(0, len(all_records), stride):
            chosen.add(i)
        to_replay = [all_records[i] for i in sorted(chosen)]

    # Split replay work into bounded batches by tar for clean parallel execution
    by_tar = {}
    for r in to_replay:
        by_tar.setdefault(r["tar_path"], []).append(r)

    replay_tasks = []
    batch_sz = max(1, (len(to_replay) + max(1, args.workers * 4) - 1) // max(1, args.workers * 4))
    for tp, recs in sorted(by_tar.items()):
        for off in range(0, len(recs), batch_sz):
            replay_tasks.append((tp, recs[off:off + batch_sz]))

    replay_rows = []
    if args.workers > 1 and len(replay_tasks) > 1:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(replay_tasks)), initializer=_init_replay_worker, initargs=(str(args.law_json), source_bundle_sha)) as ex:
            futs = [ex.submit(_replay_tar_batch, t) for t in replay_tasks]
            for fut in as_completed(futs):
                replay_rows.extend(fut.result())
                if do_replay_all and len(replay_rows) % 100 < batch_sz:
                    print(f"  [live replay-all] {len(replay_rows)}/{len(to_replay)} elapsed={time.time()-t0:.1f}s", flush=True)
    else:
        _init_replay_worker(str(args.law_json), source_bundle_sha)
        for t in replay_tasks:
            replay_rows.extend(_replay_tar_batch(t))

    assert len(replay_rows) == len(to_replay), f"Live replay count mismatch: {len(replay_rows)} != {len(to_replay)}"
    replay_rows.sort(key=lambda x: (x["shard"], x["witness_gz"]))
    if args.write_replay_receipt is not None:
        args.write_replay_receipt.parent.mkdir(parents=True, exist_ok=True)
        with args.write_replay_receipt.open("w", encoding="ascii") as fp:
            for row in replay_rows:
                fp.write(json.dumps(row, separators=(",", ":"), sort_keys=True) + "\n")
        r_sha = hashlib.sha256(args.write_replay_receipt.read_bytes()).hexdigest()
        print(f"WROTE AUTHENTICATED REPLAY RECEIPT: {args.write_replay_receipt} ({len(replay_rows)} leaves, sha256={r_sha})", flush=True)

    # 5. Live witness-level tamper controls on an explicitly selected terminal pi/2 leaf (if present)
    cert_local = TwoFaceBox2DCertifier(str(args.law_json), solver_path="/nonexistent/solver_disabled")
    tamper_target = all_records[term_pi2_idx[0]] if term_pi2_idx else all_records[0]
    tamper_res = run_live_witness_tamper_controls(cert_local, tamper_target["tar_path"], tamper_target["witness_gz"])
    print(f"3/3 LIVE WITNESS TAMPER CONTROLS REJECTED (target={tamper_target['shard']}/{tamper_target['witness_gz']} th=[{tamper_target['th_a']},{tamper_target['th_b']}]):", json.dumps(tamper_res), flush=True)

    assert "scipy" not in sys.modules and "numpy" not in sys.modules
    print(f"LIVE SOLVER-FREE REPLAY PASS: {len(replay_rows)}/{len(to_replay)} witnesses replayed (numpy/scipy absent; elapsed={time.time()-t0:.1f}s).", flush=True)

    if args.non_terminal_audit or args.single_shard is not None:
        print("NON-TERMINAL PARTIAL AUDIT ONLY (NOT TERMINAL ACCEPTANCE).", flush=True)
        return

    # Terminal acceptance strictly requires 100% authenticated replay evidence + closed 2D exact tiling!
    assert do_replay_all or (receipt_info is not None and receipt_info["authenticated_leaves"] == len(all_records))
    print(
        f"TERMINAL ACCEPTANCE PASS: {len(all_records)}/{len(all_records)} archived leaves verified "
        f"(closed exact Q 2D tiling, 100% source/law/coords/no-tent/both-faces, 100% authenticated solver-free replay, "
        f"terminal pi/2 explicit coordinate coverage, source_bundle_sha256={source_bundle_sha}).",
        flush=True,
    )


if __name__ == "__main__":
    main()
