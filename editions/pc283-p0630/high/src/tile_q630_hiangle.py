#!/usr/bin/env python3
"""
Adaptive 2D (theta, c) Exact-Rectangle Certifier & 100% Solver-Free Replayer
for Fixed Q630 (e6a5873a), Frozen mu_0.26, NO TENT, High-Angle Sector [1/2, END] x [13/50, 7/25].
"""

import argparse
import gzip
import hashlib
import json
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path
from flint import arb

from certify_p610_box2d_twoface import TwoFaceBox2DCertifier, DEFAULT_SOLVER
from replay_p610_box2d_witness import frac_to_arb, arb_eps_box2d_upper

EXPECTED_LAW_SHA = "e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774"
END_FRAC = Fraction(15707963267949, 10**13)

_CERT = None
_ARGS = None


def _init_worker(law_path: str, solver_path: str, args_dict: dict):
    global _CERT, _ARGS
    _CERT = TwoFaceBox2DCertifier(law_path, solver_path=solver_path)
    assert _CERT.law_sha256 == EXPECTED_LAW_SHA, f"Law SHA mismatch: {_CERT.law_sha256}"
    _ARGS = args_dict


def _choose_split_axis(cert: TwoFaceBox2DCertifier, th_a: Fraction, th_b: Fraction, c_a: Fraction, c_b: Fraction) -> str:
    th_0 = frac_to_arb((th_a + th_b) / 2)
    h_th = frac_to_arb((th_b - th_a) / 2)
    ta = frac_to_arb(th_a); tb = frac_to_arb(th_b)
    cs = frac_to_arb((c_a + c_b) / 2)
    h_c = frac_to_arb((c_b - c_a) / 2)
    ca = frac_to_arb(c_a); cb = frac_to_arb(c_b)
    ss = (arb(1) - cs * cs).sqrt()

    max_eth = 0.0; max_ec = 0.0
    for r in (0, 3, 12, 15, 16, 19, 28, 31):
        tl, th_e, Er = cert.t_arbs[r], cert.t_arbs[r + 1], cert.E_arbs[r]
        eth = float(arb_eps_box2d_upper(cert.c_a, cert.s_a, cs, ss, tl, th_e, Er, ta, tb, h_th, cs, cs, arb(0), n_sub=8).upper()) / float(Er)
        ec = float(arb_eps_box2d_upper(cert.c_a, cert.s_a, cs, ss, tl, th_e, Er, th_0, th_0, arb(0), ca, cb, h_c, n_sub=8).upper()) / float(Er)
        if eth > max_eth: max_eth = eth
        if ec > max_ec: max_ec = ec
    return "th" if max_eth >= max_ec else "c"


def _solve_cell(task):
    cell_id, ta_s, tb_s, ca_s, cb_s, wit_dir = task
    t0 = time.time()
    th_a = Fraction(ta_s); th_b = Fraction(tb_s)
    c_a = Fraction(ca_s); c_b = Fraction(cb_s)
    m_base = _ARGS["m_interior"]
    arb_tol = _ARGS["arb_tol"]
    min_w_th = Fraction(_ARGS["min_w_th"])
    min_w_c = Fraction(_ARGS["min_w_c"])
    save_all = _ARGS["save_all_witnesses"]
    save_sample_mod = _ARGS["save_sample_mod"]

    stack = [(th_a, th_b, c_a, c_b, 0)]
    leaves = []
    n_attempts = 0
    saved_names = []

    while stack:
        ta, tb, ca, cb, depth = stack.pop()
        n_attempts += 1
        m_use = m_base if depth < 6 else max(m_base, 24)
        ok, info = _CERT.certify_box2d(
            ta, tb, ca, cb,
            m_interior=m_use, arb_tol=arb_tol,
            use_tent_debt=False, export_witness=True,
        )
        if ok:
            w = info.pop("witness")
            assert all(v is None for v in w["band_xm_hex"]) and all(v is None for v in w["band_xp_hex"]), "no-tent violated!"
            w_bytes = json.dumps(w, separators=(",", ":"), sort_keys=True).encode("ascii")
            w_sha = hashlib.sha256(w_bytes).hexdigest()
            # 100% solver-free independent replay on serialized/deserialized JSON!
            ok_r, info_r = _CERT.replay_witness(json.loads(w_bytes.decode("ascii")))
            if not ok_r:
                raise RuntimeError(f"CRITICAL: accepted leaf failed zero-solver replay! cell={cell_id}: {info_r}")
            assert "scipy" not in sys.modules and "numpy" not in sys.modules

            leaf_idx = len(leaves)
            should_save = save_all or (leaf_idx == 0 and (cell_id % save_sample_mod == 0)) or (depth >= 2) or (tb == END_FRAC) or (ta == Fraction(1, 2))
            gz_name = None; gz_sha = None
            if should_save and wit_dir is not None:
                gz_bytes = gzip.compress(w_bytes, compresslevel=6, mtime=0)
                gz_sha = hashlib.sha256(gz_bytes).hexdigest()
                gz_name = f"c{cell_id:05d}_l{leaf_idx:03d}.witness.json.gz"
                out_p = Path(wit_dir) / gz_name
                tmp_p = Path(wit_dir) / (gz_name + ".tmp")
                tmp_p.write_bytes(gz_bytes)
                tmp_p.replace(out_p)
                saved_names.append(gz_name)

            leaves.append({
                "cell_id": cell_id,
                "th_a": str(ta), "th_b": str(tb),
                "c_a": str(ca), "c_b": str(cb),
                "depth": depth, "m_interior": m_use,
                "n_tent_bands": 0,
                "nodes": info["nodes"],
                "pivot_band": info["pivot_band"],
                "pivot_split": info["pivot_split"],
                "sha_f0": info["sha_f0"], "sha_f1": info["sha_f1"],
                "witness_json_sha256": w_sha,
                "witness_gz": gz_name, "witness_gz_sha256": gz_sha,
                "replay_ok": True,
                "gen_s": info["elapsed_s"], "replay_s": info_r["elapsed_s"],
            })
            continue

        w_th = tb - ta; w_c = cb - ca
        can_th = (w_th / 2) >= min_w_th
        can_c = (w_c / 2) >= min_w_c
        if not can_th and not can_c:
            ok2, info2 = _CERT.certify_box2d(ta, tb, ca, cb, m_interior=28, arb_tol=arb_tol * 0.5, use_tent_debt=False, export_witness=True)
            if ok2:
                w = info2.pop("witness")
                w_bytes = json.dumps(w, separators=(",", ":"), sort_keys=True).encode("ascii")
                w_sha = hashlib.sha256(w_bytes).hexdigest()
                ok_r, info_r = _CERT.replay_witness(json.loads(w_bytes.decode("ascii")))
                assert ok_r and "scipy" not in sys.modules and "numpy" not in sys.modules
                gz_bytes = gzip.compress(w_bytes, compresslevel=6, mtime=0)
                gz_sha = hashlib.sha256(gz_bytes).hexdigest()
                gz_name = f"c{cell_id:05d}_l{len(leaves):03d}.witness.json.gz"
                (Path(wit_dir) / gz_name).write_bytes(gz_bytes)
                saved_names.append(gz_name)
                leaves.append({
                    "cell_id": cell_id, "th_a": str(ta), "th_b": str(tb), "c_a": str(ca), "c_b": str(cb),
                    "depth": depth, "m_interior": 28, "n_tent_bands": 0, "nodes": info2["nodes"],
                    "pivot_band": info2["pivot_band"], "pivot_split": info2["pivot_split"],
                    "sha_f0": info2["sha_f0"], "sha_f1": info2["sha_f1"],
                    "witness_json_sha256": w_sha, "witness_gz": gz_name, "witness_gz_sha256": gz_sha,
                    "replay_ok": True, "gen_s": info2["elapsed_s"], "replay_s": info_r["elapsed_s"],
                })
                continue
            return {
                "cell_id": cell_id, "ok": False,
                "failed_box": [str(ta), str(tb), str(ca), str(cb)],
                "reason": info2.get("reason"), "last_opt": info2.get("last_opt"),
                "n_attempts": n_attempts, "elapsed_s": round(time.time() - t0, 2),
            }

        axis = _choose_split_axis(_CERT, ta, tb, ca, cb) if (can_th and can_c) else ("th" if can_th else "c")
        if axis == "th":
            mid = (ta + tb) / 2
            stack.append((mid, tb, ca, cb, depth + 1))
            stack.append((ta, mid, ca, cb, depth + 1))
        else:
            mid = (ca + cb) / 2
            stack.append((ta, tb, mid, cb, depth + 1))
            stack.append((ta, tb, ca, mid, depth + 1))

    return {
        "cell_id": cell_id, "ok": True,
        "box": [ta_s, tb_s, ca_s, cb_s],
        "n_leaves": len(leaves), "n_attempts": n_attempts,
        "saved_witnesses": len(saved_names),
        "elapsed_s": round(time.time() - t0, 2),
        "leaves": leaves,
    }


def build_grid(slabs_spec: list):
    cells = []
    cid = 0
    for z_ta_s, z_tb_s, ca_s, cb_s, w_th_s, w_c_s in slabs_spec:
        z_ta, z_tb = Fraction(z_ta_s), Fraction(z_tb_s)
        ca_tot, cb_tot = Fraction(ca_s), Fraction(cb_s)
        w_th, w_c = Fraction(w_th_s), Fraction(w_c_s)
        c_edges = [ca_tot]
        while c_edges[-1] < cb_tot:
            c_edges.append(min(cb_tot, c_edges[-1] + w_c))
        th_edges = [z_ta]
        while th_edges[-1] < z_tb:
            th_edges.append(min(z_tb, th_edges[-1] + w_th))
        for j in range(len(c_edges) - 1):
            for i in range(len(th_edges) - 1):
                cells.append((cid, str(th_edges[i]), str(th_edges[i + 1]), str(c_edges[j]), str(c_edges[j + 1])))
                cid += 1
    return cells


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--law", required=True)
    ap.add_argument("--solver", default=DEFAULT_SOLVER)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--slabs-json", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--shard-idx", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--m-interior", type=int, default=20)
    ap.add_argument("--arb-tol", type=float, default=1e-8)
    ap.add_argument("--min-w-th", default="1/100000")
    ap.add_argument("--min-w-c", default="1/100000")
    ap.add_argument("--save-all-witnesses", action="store_true")
    ap.add_argument("--save-sample-mod", type=int, default=25)
    ap.add_argument("--pack-shard-tar", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    shard_tag = f"shard_{args.shard_idx:03d}_of_{args.num_shards:03d}"
    wit_dir = out_dir / f"witnesses_{shard_tag}"
    wit_dir.mkdir(exist_ok=True)
    receipt_path = out_dir / f"{shard_tag}.jsonl"

    slabs_spec = json.loads(Path(args.slabs_json).read_text())
    all_cells = build_grid(slabs_spec)
    my_cells = [c for c in all_cells if (c[0] % args.num_shards) == args.shard_idx]

    done_ids = set()
    if receipt_path.exists():
        for line in receipt_path.read_text().splitlines():
            if line.strip():
                rec = json.loads(line)
                if rec.get("ok"):
                    done_ids.add(rec["cell_id"])

    todo = [(cid, ta, tb, ca, cb, str(wit_dir)) for (cid, ta, tb, ca, cb) in my_cells if cid not in done_ids]
    print(f"[{shard_tag}] total_cells={len(my_cells)} already_done={len(done_ids)} todo={len(todo)} workers={args.workers}", flush=True)

    args_dict = {
        "m_interior": args.m_interior, "arb_tol": args.arb_tol,
        "min_w_th": args.min_w_th, "min_w_c": args.min_w_c,
        "save_all_witnesses": args.save_all_witnesses,
        "save_sample_mod": args.save_sample_mod,
    }

    t_start = time.time()
    n_done = 0; n_fail = 0; tot_leaves = 0; tot_saved = 0
    with receipt_path.open("a", encoding="utf-8") as fp:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker, initargs=(args.law, args.solver, args_dict)) as ex:
            futs = [ex.submit(_solve_cell, t) for t in todo]
            for fut in as_completed(futs):
                res = fut.result()
                fp.write(json.dumps(res, separators=(",", ":"), sort_keys=True) + "\n")
                fp.flush()
                if res["ok"]:
                    n_done += 1
                    tot_leaves += res["n_leaves"]
                    tot_saved += res["saved_witnesses"]
                else:
                    n_fail += 1
                    print(f"FAIL cell={res['cell_id']} box={res['failed_box']} reason={res['reason']} last_opt={res['last_opt']}", flush=True)
                if (n_done + n_fail) % 20 == 0 or (n_done + n_fail) == len(todo):
                    dt = time.time() - t_start
                    rate = (n_done + n_fail) / max(dt, 1e-6)
                    eta = (len(todo) - n_done - n_fail) / max(rate, 1e-9)
                    print(f"[{shard_tag} {n_done+n_fail}/{len(todo)}] ok={n_done} fail={n_fail} leaves={tot_leaves} saved={tot_saved} elapsed={dt:.1f}s eta={eta:.1f}s", flush=True)

    if args.pack_shard_tar and n_fail == 0:
        tar_p = out_dir / f"{shard_tag}_witnesses.tar"
        with tarfile.open(tar_p, "w") as tf:
            for wf in sorted(wit_dir.glob("*.witness.json.gz")):
                tf.add(wf, arcname=wf.name)
        print(f"[{shard_tag}] Packed {tar_p.name} ({tar_p.stat().st_size // (1024*1024)} MB)", flush=True)

    if n_fail > 0:
        sys.exit(2)


if __name__ == "__main__":
    main()
