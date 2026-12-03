#!/usr/bin/env python3
"""Fixed-Q630 adaptive rational state-angle cover with immutable witness pairs of faces."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from fractions import Fraction as Q
import fcntl
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import time
import zipfile

HERE = Path(__file__).resolve().parent
LAW = HERE / "candidate.json"
PINS = {
    "candidate.json": "e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774",
    "arb_fstar_exact.py": "7e8c1b6ffb85edd04899566a663e32f3fe044c586dcd9fd16e50754d0c1517c3",
    "arb_fstar_shifted.py": "81259236f43cb46344a4d3533667e7aa9a4eadd8a925167d9646cca81c437998",
    "certify_p610_box2d_twoface.py": "d99fd26df8f571472afdf28058e42b54b507409b5cc484eb367d7d6a9036dd03",
    "replay_p610_box2d_witness.py": "5e82253317025271a1019f26414d48897d0f713eaf7dafbf48056a24ff7d7df8",
    "flow.cpp": "20c19161850218d51fe6f12ac5f475d3d58f399172f28ee8ceaa83e9f53a26c0",
}
COUNT = 50
C_LO, C_HI = Q(13, 50), Q(7, 25)
M, TOL = 20, 1e-8
CELL = re.compile(r"cell-(\d{4})-r((?:[ac][01]){0,32})\.zip")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def save(path, data, exclusive=False):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
        try:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
            if exclusive:
                try:
                    os.link(temp, path)
                except FileExistsError:
                    require(digest_file(path) == sha(data), "immutable cell already exists with different bytes")
            else:
                temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)


def read(path, default=None):
    if path.exists():
        return json.loads(path.read_bytes())
    return default


def name(base, path):
    return f"cell-{base:04d}-r{path}.zip"


def identify(filename):
    match = CELL.fullmatch(filename)
    require(match and 0 <= int(match[1]) < COUNT, f"invalid cell label {filename}")
    return int(match[1]), match[2]


def span(base, path):
    a, b = Q(base, 100), Q(base+1, 100)
    low, high = C_LO, C_HI
    for axis, side in zip(path[::2], path[1::2]):
        if axis == "a":
            mid = (a+b)/2
            a, b = (a, mid) if side == "0" else (mid, b)
        else:
            mid = (low+high)/2
            low, high = (low, mid) if side == "0" else (mid, high)
    return a, b, low, high


def record_for(base, path, raw):
    a, b, low, high = span(base, path)
    return {"base": base, "path": path, "theta": [str(a), str(b)], "c": [str(low), str(high)],
            "law_sha256": PINS["candidate.json"], "source": PINS, "witness_gzip_sha256": sha(raw)}


def pack(base, path, witness):
    raw = gzip.compress(encode(witness), mtime=0)
    output = io.BytesIO()
    with zipfile.ZipFile(output, "w") as archive:
        archive.writestr(zipfile.ZipInfo("record.json"), encode(record_for(base, path, raw)))
        archive.writestr(zipfile.ZipInfo("witness.json.gz"), raw)
    return output.getvalue()


def inspect(filename, content):
    base, path = identify(filename)
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        require(archive.namelist() == ["record.json", "witness.json.gz"], "invalid fixed-box ZIP roster")
        require(all(0 < member.file_size < 24_000_000 for member in archive.infolist()), "oversize ZIP member")
        record = json.loads(archive.read("record.json"))
        raw = archive.read("witness.json.gz")
    require(record == record_for(base, path, raw), "box receipt or gzip digest differs")
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        unpacked = stream.read(24_000_001)
    require(len(unpacked) <= 24_000_000, "oversize witness")
    witness = json.loads(unpacked)
    expected = tuple(map(str, span(base, path)))
    require(tuple(witness[k] for k in ("th_a", "th_b", "c_a", "c_b")) == expected,
            "physically certified endpoints differ")
    require(witness["law_sha256"] == PINS["candidate.json"] and witness["m_interior"] == M
            and witness["arb_tol"] == TOL and witness["schema"] == "pc283_twoface_box2d_tent_v2",
            "wrong fixed law or solver policy")
    require(all(len(witness[key]) == 32 and all(x is None for x in witness[key])
                for key in ("band_xm_hex", "band_xp_hex")), "tent debts are outside this campaign")
    require(all(isinstance(witness[k], str) and witness[k] for k in ("face0_raw", "face1_raw")),
            "both exact flow-face witnesses are required")
    return witness


def replay(witness):
    from certify_p610_box2d_twoface import TwoFaceBox2DCertifier

    cert = TwoFaceBox2DCertifier(str(LAW), "/nonexistent/solver-disabled")
    ok, detail = cert.replay_witness(witness)
    require(ok and detail["n_tent_bands"] == 0, f"solver-free replay rejected: {detail}")
    require(not {"scipy", "numpy"}.intersection(sys.modules), "solver-free replay imported a solver stack")
    return detail


def partition(text):
    i, n = map(int, text.split("/"))
    require(0 <= i < n <= COUNT, "invalid zero-based part")
    return i, n


def assignments(i, n):
    return range(i, COUNT, n)


def catalogue(out, i, n, numerical=False):
    found = {}
    for path in sorted(out.glob("cell-*.zip")):
        base, _ = identify(path.name)
        if base % n != i:
            continue
        data = path.read_bytes()
        witness = inspect(path.name, data)
        if numerical:
            replay(witness)
        found[path.name] = {"bytes": len(data), "sha256": sha(data)}
    return found


def cover(cells, bases, decisions=None):
    """Infer split axes from immutable witnesses and reconcile saved route decisions."""
    selected = set(bases)
    done = set()
    axes = {}

    def add_axis(base, parent, axis):
        key = (base, parent)
        require(key not in axes or axes[key] == axis, "inconsistent inherited split axis")
        axes[key] = axis

    for filename in cells:
        base, path = identify(filename)
        require(base in selected and (base, path) not in done, "duplicate or wrong-part leaf")
        done.add((base, path))
        for end in range(0, len(path), 2):
            add_axis(base, path[:end], path[end])
    for filename, axis in (decisions or {}).items():
        base, path = identify(filename)
        require(base in selected and axis in {"a", "c"}, "invalid persisted split")
        for end in range(0, len(path), 2):
            add_axis(base, path[:end], path[end])
        add_axis(base, path, axis)
    require(not (done & axes.keys()), "accepted ancestors overlap refined children")

    def leaves(base, path):
        if (base, path) in done:
            return []
        axis = axes.get((base, path))
        if axis is None:
            return [(base, path)]
        return leaves(base, path+axis+"0") + leaves(base, path+axis+"1")

    missing = {base: leaves(base, "") for base in sorted(selected)}
    return {base: pending for base, pending in missing.items() if pending}


def next_split(base, path, max_a, max_c):
    a, b, low, high = span(base, path)
    # A conservative 2:1 state/angle magnitude order. These are scheduling
    # priorities only; the certifier recomputes pointwise Arb debts.
    scores = {"a": b-a, "c": 2*(high-low)}
    limit = {"a": max_a, "c": max_c}
    order = sorted(scores, key=lambda axis: (scores[axis], axis == "a"), reverse=True)
    return next((axis for axis in order if path[::2].count(axis) < limit[axis]), None)


def keep_blocked(blocked, missing):
    remaining = {}
    for key, why in blocked.items():
        base, failed = identify(why["leaf"])
        require(key == str(base), "persistent blocked label belongs to another base")
        # A recovered witness (or a full descendant cover) can resolve exactly
        # this failure while leaving its disjoint siblings to process.
        if any(path.startswith(failed) or failed.startswith(path) for _, path in missing.get(base, ())):
            remaining[key] = why
    return remaining


def build(out):
    target = out/"flow_gmp"
    manifest = out/"flow-build.json"
    with (out/"flow-build.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        existing = read(manifest)
        if target.is_file() and existing == {"source_sha256": PINS["flow.cpp"], "binary_sha256": digest_file(target)}:
            return target
        tmp = out/"flow_gmp.build"
        try:
            subprocess.run(["g++", "-std=c++17", "-O3", str(HERE/"flow.cpp"), "-lgmpxx", "-lgmp", "-o", str(tmp)],
                           check=True, timeout=180)
            tmp.replace(target)
            save(manifest, encode({"source_sha256": PINS["flow.cpp"], "binary_sha256": digest_file(target)}))
        finally:
            tmp.unlink(missing_ok=True)
    return target


def prove(args):
    from certify_p610_box2d_twoface import TwoFaceBox2DCertifier

    base, path = identify(args.name)
    cert = TwoFaceBox2DCertifier(str(LAW), str(args.solver.resolve()))
    ok, detail = cert.certify_box2d(*span(base, path), m_interior=M, arb_tol=TOL,
                                   use_tent_debt=False, export_witness=True)
    if not ok:
        return {"ok": False, "reason": detail}
    data = pack(base, path, detail.pop("witness"))
    inspect(args.name, data)
    with tempfile.NamedTemporaryFile(dir=args.out, suffix=".pending") as stage:
        stage.write(data)
        stage.flush()
        child = subprocess.run([sys.executable, "-B", __file__, "replay-one", "--file", stage.name,
                                "--name", args.name], check=True, capture_output=True, text=True)
    target = args.out/args.name
    save(target, data, exclusive=True)
    return {"ok": True, "receipt": {"bytes": len(data), "sha256": sha(data)}, "proof": detail,
            "solver_free_replay": json.loads(child.stdout)}


def run_leaf(out, solver, label, timeout, workers):
    free = shutil.disk_usage(out).free
    reserve = 2**30 + workers*64*2**20
    if free < reserve:
        return {"ok": False, "halt": True, "reason": {"reason": "disk_reserve",
                "free_bytes": free, "required_bytes": reserve}}
    command = [sys.executable, "-B", __file__, "prove", "--out", str(out), "--solver", str(solver), "--name", label]
    worker = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True)
    try:
        stdout, stderr = worker.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(worker.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        worker.communicate()
        # The child can be killed just after its atomically published certificate.
        existing = out/label
        if existing.is_file():
            data = existing.read_bytes()
            inspect(label, data)
            return {"ok": True, "receipt": {"bytes": len(data), "sha256": sha(data)}}
        return {"ok": False, "halt": True, "reason": {"reason": "attempt_timeout", "seconds": timeout}}
    if worker.returncode:
        raise RuntimeError(f"leaf subprocess {label} failed (exit {worker.returncode}): {stderr[-800:]}")
    return json.loads(stdout)


def campaign(args):
    out = args.out
    i, n = partition(args.part)
    bases = assignments(i, n)
    suffix = f"{i}-of-{n}.json"
    decision_path = out/("decisions-"+suffix)
    status_path = out/("status-"+suffix)
    accepted = catalogue(out, i, n)
    config = {"max_a": args.theta_depth, "max_c": args.state_depth,
              "max_attempts": args.max_attempts, "timeout": args.attempt_timeout}
    log = read(decision_path, {"config": config, "splits": {}, "attempts": {}, "blocked": {}})
    require(log["config"] == config, "persistent adaptive policy differs")
    solver = args.solver.resolve() if args.solver else build(out)
    require(solver.is_file() and os.access(solver, os.X_OK), "solver is unavailable")
    if args.solver:
        require(digest_file(solver) == args.solver_sha256, "explicit solver digest differs")
    save(out/("index-"+suffix), encode({"files": accepted}))
    started = time.time()
    active = {}

    def commit(state, queued):
        save(status_path, encode({"state": state, "part": args.part, "accepted": len(accepted),
                "pending": queued, "active": sorted(active.values()), "blocked": log["blocked"],
                "epoch": time.time(), "started": started}))

    try:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            while True:
                missing = cover(accepted, bases, log["splits"])
                log["blocked"] = keep_blocked(log["blocked"], missing)
                running_bases = {identify(label)[0] for label in active.values()}
                available = [base for base in missing if str(base) not in log["blocked"] and base not in running_bases]
                # Spread initial work over macros, then prioritize earlier tile closures.
                for base in available:
                    if len(active) >= args.workers:
                        break
                    _, path = missing[base][0]
                    label = name(base, path)
                    if sum(identify(k)[0] == base for k in log["attempts"]) >= args.max_attempts:
                        log["blocked"][str(base)] = {"leaf": label, "reason": "macro_attempt_budget"}
                        continue
                    future = pool.submit(run_leaf, out, solver, label, args.attempt_timeout, args.workers)
                    active[future] = label
                pending_bases = len([base for base in missing if str(base) not in log["blocked"]])
                save(decision_path, encode(log))
                if not active:
                    commit("blocked" if missing else "complete", 0)
                    return int(bool(missing))
                commit("running", pending_bases)
                ready, _ = wait(active, timeout=10, return_when=FIRST_COMPLETED)
                for future in ready:
                    label = active.pop(future)
                    base, path = identify(label)
                    result = future.result()
                    log["attempts"][label] = result.get("reason", "accepted")
                    if result["ok"]:
                        accepted[label] = result["receipt"]
                        save(out/("index-"+suffix), encode({"files": accepted}))
                        print(f"{label} accepted ({len(accepted)} in part)", flush=True)
                    else:
                        axis = next_split(base, path, args.theta_depth, args.state_depth)
                        if axis is None or result.get("halt"):
                            log["blocked"][str(base)] = {"leaf": label, "reason": result["reason"]}
                        else:
                            log["splits"][label] = axis
    except BaseException:
        commit("error", 0)
        raise


def bundle(args):
    known = read(args.known, {"files": {}})["files"] if args.known else {}
    records = {}
    with tempfile.NamedTemporaryFile(dir=args.dest.parent, delete=False) as temp:
        path = Path(temp.name)
        try:
            with tarfile.open(fileobj=temp, mode="w") as archive:
                def add(key, raw):
                    info = tarfile.TarInfo(key)
                    info.size = len(raw)
                    archive.addfile(info, io.BytesIO(raw))

                for leaf in sorted(args.out.glob("cell-*.zip")):
                    if leaf.name in known:
                        continue
                    if len(records) >= args.limit:
                        break
                    identify(leaf.name)
                    raw = leaf.read_bytes()
                    records[leaf.name] = {"sha256": sha(raw), "bytes": len(raw)}
                    add(leaf.name, raw)
                add("bundle-index.json", encode({"files": records}))
            temp.flush()
            path.replace(args.dest)
        finally:
            path.unlink(missing_ok=True)
    print(json.dumps({"files": len(records), "bytes": args.dest.stat().st_size}))


def restore(args):
    checked = {}
    with tarfile.open(args.archive) as archive:
        index = json.load(archive.extractfile("bundle-index.json"))["files"]
        names = archive.getnames()
        require(len(names) == len(index)+1 and set(names) == set(index)|{"bundle-index.json"}, "archive roster differs")
        require(len(index) <= 16, "archive exceeds 16 cells")
        for label, digest in index.items():
            identify(label)
            member = archive.getmember(label)
            require(member.isfile() and 0 < member.size <= 12_000_000, "invalid archive entry")
            data = archive.extractfile(member).read()
            require(digest == {"bytes": len(data), "sha256": sha(data)}, "archive member digest differs")
            inspect(label, data)
            require(not (args.out/label).exists() or digest_file(args.out/label) == digest["sha256"],
                    "immutable restore conflicts with local cell")
            checked[label] = data
    # Check that all incoming boxes can join the existing geometry before publishing.
    all_names = {p.name for p in args.out.glob("cell-*.zip")} | checked.keys()
    cover(all_names, range(COUNT))
    for journal in args.out.glob("decisions-*-of-*.json"):
        match = re.fullmatch(r"decisions-(\d+)-of-(\d+)\.json", journal.name)
        require(match, "unexpected persisted decision filename")
        i, n = partition("/".join(match.groups()))
        scope = [label for label in all_names if identify(label)[0] % n == i]
        cover(scope, assignments(i, n), read(journal)["splits"])
    for label, data in checked.items():
        if not (args.out/label).exists():
            save(args.out/label, data, exclusive=True)
    print(json.dumps({"restored_or_matched": len(checked)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "run", "audit", "bundle", "restore", "replay-one", "prove"))
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--part", default="0/1")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--theta-depth", type=int, default=7)
    parser.add_argument("--state-depth", type=int, default=7)
    parser.add_argument("--max-attempts", type=int, default=127)
    parser.add_argument("--attempt-timeout", type=int, default=90)
    parser.add_argument("--limit", type=int, default=4)
    parser.add_argument("--complete", action="store_true")
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--name")
    parser.add_argument("--solver-sha256")
    for flag in ("dest", "known", "archive", "file", "solver"):
        parser.add_argument("--"+flag, type=Path)
    args = parser.parse_args()
    require(__debug__ and 1 <= args.workers <= 96 and 1 <= args.limit <= 16
            and 0 <= args.theta_depth <= 16 and 0 <= args.state_depth <= 16
            and 1 <= args.max_attempts <= 1023 and 1 <= args.attempt_timeout <= 300,
            "unsupported execution policy")
    for path, digest in PINS.items():
        require(digest_file(HERE/path) == digest, f"pinned file differs: {path}")
    if args.action == "replay-one":
        print(json.dumps(replay(inspect(args.name, args.file.read_bytes())), sort_keys=True))
        return 0
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.action == "prove":
        print(json.dumps(prove(args), sort_keys=True))
        return 0
    if args.action == "build":
        print(build(args.out))
        return 0
    if args.action == "bundle":
        bundle(args)
        return 0
    if args.action == "restore":
        restore(args)
        return 0
    if args.action == "run":
        i, n = partition(args.part)
        with (args.out/f"lock-{i}-of-{n}").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return campaign(args)
    i, n = partition(args.part)
    known = catalogue(args.out, i, n, args.replay)
    decision = read(args.out/f"decisions-{i}-of-{n}.json", {"splits": {}})
    missing = cover(known, assignments(i, n), decision["splits"])
    pending = [{"name": name(base, path), "bounds": list(map(str, span(base, path)))}
               for leaf in missing.values() for base, path in leaf]
    audit = {"files": known, "count": len(known), "pending_subtrees": len(pending), "complete": not pending}
    save(args.out/f"audit-{i}-of-{n}.json", encode(audit))
    save(args.out/f"gaps-{i}-of-{n}.json", encode(pending))
    print(json.dumps({k: v for k, v in audit.items() if k != "files"}))
    return int(args.complete and bool(pending))


if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    sys.exit(main())
