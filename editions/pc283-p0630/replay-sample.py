"""Recompute the first low leaf and first high leaf from the packaged certificates."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parent

def sha(buf):
    return hashlib.sha256(buf).hexdigest()

if not __debug__:
    raise RuntimeError("Enable Python assertions.")
low = json.loads((ROOT / "low/checkpoint-index.json").read_bytes())
batch = sorted(low)[0]
name = sorted(low[batch]["members"])[0]
archive = ROOT / "low/checkpoints" / (batch + ".tar")
assert sha(archive.read_bytes()) == batch
with tarfile.open(archive, "r:") as tf:
    packed = tf.extractfile(name).read()
assert sha(packed) == low[batch]["members"][name]["sha256"]
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / name
    path.write_bytes(packed)
    subprocess.run([sys.executable, "-B", str(ROOT / "low/src/driver.py"), "replay-one",
                    "--file", str(path), "--name", name], check=True)

sys.path.insert(0, str(ROOT / "high/src"))
from certify_p610_box2d_twoface import TwoFaceBox2DCertifier

with (ROOT / "high/replay_receipt.jsonl").open() as fp:
    row = json.loads(next(fp))
archive = ROOT / "high/shards_v2" / (row["shard"] + "_witnesses.tar")
with tarfile.open(archive, "r:") as tf:
    packed = tf.extractfile(row["witness_gz"]).read()
raw = gzip.decompress(packed)
assert sha(packed) == row["witness_gz_sha256"] and sha(raw) == row["witness_json_sha256"]
witness = json.loads(raw)
for i in (0, 1):
    assert sha(witness[f"face{i}_raw"].encode()) == row[f"sha_f{i}"]
assert all(witness[k] == row[k] for k in ("th_a", "th_b", "c_a", "c_b", "law_sha256"))
law = ROOT / "high/src/candidate.json"
assert sha(law.read_bytes()) == row["law_sha256"]
cert = TwoFaceBox2DCertifier(str(law), "/nonexistent/solver-disabled")
ok, detail = cert.replay_witness(witness)
assert ok and detail["n_tent_bands"] == 0
assert not {"scipy", "numpy"}.intersection(sys.modules)
print(f"Accepted both faces on low {name} and high {row['shard']}/{row['witness_gz']}.")
