"""Verify the bundle or replay its recorded interval checks in a pinned environment."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
ROW = re.compile(r"^c=\[([^,]+),([^]]+)\].* POS$")
GAIN_ROW = re.compile(
    r"c=\[([^,]+),([^]]+)\] a=\[([^,]+),([^]]+)\] "
    r"mass_at_bracket=\[([^,]+),([^]]+)\] tent_lower=([^ ]+) margin=([^ ]+) .* POS"
)

# Each tuple records the saved stdout, exact c endpoints, box width and gain.
GAIN_BANDS = (
    ("ramp_gain_25-4_p6600-p6625.txt", ".32", ".325", ".00025", "6.25"),
    ("ramp_gain_25-4_p6625-p6650.txt", ".325", ".33", ".00025", "6.25"),
    ("ramp_gain_25-4_p6650-p6700.txt", ".33", ".34", ".0005", "6.25"),
    ("ramp_gain_23-4_p6700-p6800.txt", ".34", ".36", ".001", "5.75"),
    ("ramp_gain_11-2_p6800-p6900.txt", ".36", ".38", ".002", "5.5"),
    ("ramp_gain_5_p6900-p7000.txt", ".38", ".40", ".002", "5"),
)


@dataclass(frozen=True)
class Case:
    path: str
    receipt: str
    args: str = "--require-all"
    returncode: int = 0


SUITES = {
    "gain": [
        Case("extensions/ramp_range.py", name,
             f"--lower {lo} --upper {hi} --width {width} --gain {g} --scale 1000000000 "
             "--polar 192 --latitudes 192 --azimuths 384 --cut-bins 48 --panels 2048 --require-all")
        for name, lo, hi, width, g in GAIN_BANDS
    ],
    "weighted": [Case("original/weighted_range.py", "weighted_range-full.txt")],
    "clipped": [Case("extensions/clipped_range.py", "clipped_main.txt")],
    "positivepart": [Case("extensions/positivepart_range.py", "positivepart_full.txt")],
    "ramp": [
        Case("extensions/ramp_gap.py", "ramp_gap_main.txt", ""),
        Case("extensions/ramp_range.py", "ramp_join.txt", "--lower .42 --upper .43 --width .001 --require-all"),
        Case("extensions/ramp_range.py", "ramp_bridge.txt", "--lower .43 --upper .445 --width .002 --require-all"),
        Case("extensions/ramp_range.py", "ramp_upper.txt", "--lower .445 --upper .46 --width .005 --require-all"),
    ],
    "controls": [
        Case("extensions/clipped_mass_check.py", "clipped_mass_check.txt", ""),
        Case("extensions/clipped_range.py", "clipped_cap_control.txt", "--lower .52 --upper .52 --alpha 1 --require-all", 1),
        Case("extensions/clipped_range.py", "clipped_hall_control.txt",
             "--lower .52 --upper .52 --polar 1 --latitudes 1 --azimuths 1 --cut-bins 1 --require-all", 1),
        Case("extensions/clipped_range.py", "clipped_stress.txt",
             "--lower .52 --upper .55 --width .003 --polar 97 --latitudes 95 --azimuths 191 "
             "--cut-bins 37 --mass-cells 383 --scale 100000000 --require-all"),
        Case("extensions/positivepart_mass_check.py", "positivepart_mass_check.txt", ""),
        Case("extensions/positivepart_range.py", "positivepart_p72.txt", "--lower .44 --upper .44 --require-all", 1),
        Case("extensions/positivepart_range.py", "positivepart_stress.txt",
             "--lower .46 --upper .468 --width .001 --polar 193 --latitudes 191 --azimuths 383 "
             "--cut-bins 49 --scale 100000000 --require-all"),
        Case("extensions/ramp_range.py", "ramp_p70_refined.txt",
             "--lower .4 --upper .4 --polar 224 --latitudes 224 --azimuths 448 "
             "--cut-bins 64 --scale 100000000 --require-all"),
        Case("extensions/ramp_range.py", "ramp_cosine_control.txt", "--lower .46 --upper .46 --gain 4 --require-all"),
        Case("extensions/ramp_gap_checks.py", "ramp_gap_checks.txt", ""),
        Case("extensions/ramp_range.py", "ramp_gap_stress.txt",
             "--lower .4 --upper .401 --width .001 --polar 225 --latitudes 223 --azimuths 449 "
             "--cut-bins 65 --panels 2053 --scale 1000000000 --require-all"),
        Case("extensions/ramp_log_check.py", "ramp_log_check.txt", ""),
        Case("extensions/ramp_gap_audit.py", "ramp_gap_audit.txt", ""),
    ],
}
SUITES["core"] = [
    case for group in ("gain", "ramp", "positivepart", "clipped", "weighted") for case in SUITES[group]
]
SUITES["all"] = SUITES["core"] + SUITES["controls"]

# Exact c endpoints and row counts for the thirteen indispensable transcripts.
TRANSCRIPTS = tuple(
    (f"extensions/{name}", lo, hi, (Fraction(hi) - Fraction(lo)) / Fraction(width))
    for name, lo, hi, width, _ in GAIN_BANDS
) + (
    ("extensions/ramp_gap_main.txt", "2/5", "21/50", 13),
    ("extensions/ramp_join.txt", "21/50", "43/100", 10),
    ("extensions/ramp_bridge.txt", "43/100", "89/200", 8),
    ("extensions/ramp_upper.txt", "89/200", "23/50", 3),
    ("extensions/positivepart_full.txt", "23/50", "13/25", 30),
    ("extensions/clipped_main.txt", "13/25", "14/25", 20),
    ("original/weighted_range-full.txt", "14/25", "163/250", 23),
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_gain_rows(name, lines, width, gain):
    header = f"scale=1000000000 angular_boxes=192x192x384 cut_bins=48 panels=2048 gain={Fraction(gain)}"
    if not lines or lines[0] != header:
        raise ValueError(f"Unexpected arithmetic settings in {name}")
    for line in lines:
        if not line.startswith("c="):
            continue
        match = GAIN_ROW.fullmatch(line)
        if match is None:
            raise ValueError(f"Malformed gain certificate in {name}")
        lo, hi, a_lo, a_hi, mass_lo, mass_hi, tent, margin = map(Fraction, match.groups())
        if hi - lo != Fraction(width) or not (0 < a_lo < a_hi and mass_hi < 1 < mass_lo):
            raise ValueError(f"Incorrect box width or normalization signs in {name}")
        if margin != tent - a_hi or margin <= 0:
            raise ValueError(f"Invalid Hall margin in {name}")


def verify():
    hashes = {}
    managed = {"README.md", "replay.py", "log.md", "check_output.txt"}
    for folder in ("original", "extensions", "lean"):
        managed.update(path.relative_to(ROOT).as_posix() for path in (ROOT / folder).rglob("*") if path.is_file() and ".lake" not in path.relative_to(ROOT).parts)
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if name not in managed or name in hashes or not re.fullmatch(r"[a-f\d]{64}", expected):
            raise ValueError(f"Invalid digest entry for {name}")
        hashes[name] = digest(ROOT / name)
        if hashes[name] != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")
    if managed != hashes.keys():
        raise ValueError(f"Missing digest entries for {sorted(managed - hashes.keys())}")
    for case in SUITES["all"]:
        receipt = Path(case.path).with_name(case.receipt).as_posix()
        if case.path not in hashes or receipt not in hashes:
            raise ValueError(f"Unmanifested replay input for {case.path} and {receipt}")

    core_receipts = tuple(Path(case.path).with_name(case.receipt).as_posix() for case in SUITES["core"])
    if len(core_receipts) != 13 or core_receipts != tuple(name for name, *_ in TRANSCRIPTS):
        raise ValueError("Core replay and coverage checks must use the same thirteen receipts")

    for name, _, _, width, gain in GAIN_BANDS:
        verify_gain_rows(name, (ROOT / "extensions" / name).read_text().splitlines(), width, gain)

    lower = current = Fraction(8, 25)
    total = 0
    for name, lo, hi, count in TRANSCRIPTS:
        if current != Fraction(lo):
            raise ValueError(f"Unexpected start of transcript {name}")
        rows = [line for line in (ROOT / name).read_text().splitlines() if line.startswith("c=")]
        if len(rows) != count:
            raise ValueError(f"Unexpected number of rows in {name}")
        for row in rows:
            match = ROW.fullmatch(row)
            if match is None:
                raise ValueError(f"Uncertified or malformed row in {name}")
            start, end = map(Fraction, match.groups())
            if start != current or end <= start:
                raise ValueError(f"Incorrect interval in {name}")
            current = end
        if current != Fraction(hi):
            raise ValueError(f"Incorrect final endpoint in {name}")
        total += count
    analytic_start = Fraction(63, 100)
    if total != 207 or current != Fraction(163, 250) or not lower <= analytic_start <= current <= 1:
        raise ValueError("Incomplete coverage or missing overlap with the analytic proof")
    print(f"Verified {len(hashes)} file hashes and {total} recorded positive rows across "
          f"{len(TRANSCRIPTS)} receipts covering c=[{lower},{current}].", flush=True)
    print(f"The analytic range c=[{analytic_start},1] overlaps on [{analytic_start},{current}].", flush=True)


def replay(cases, execute):
    if execute:
        verify()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for case in cases:
        script = ROOT / case.path
        expected = script.with_name(case.receipt)
        command = [sys.executable, "-B", script.name, *shlex.split(case.args)]
        print(f"{Path(case.path).parent} | {shlex.join(command)} | expected exit {case.returncode} "
              f"and stdout {case.receipt}", flush=True)
        if execute:
            result = subprocess.run(command, cwd=script.parent, env=env, capture_output=True)
            if result.returncode != case.returncode or result.stdout != expected.read_bytes():
                stderr = result.stderr.decode(errors="replace").strip()
                raise ValueError(f"Replay mismatch for {case.receipt}. Exit {result.returncode}. "
                                 f"Stdout SHA-256 {hashlib.sha256(result.stdout).hexdigest()}. {stderr}")
            print(f"MATCH {case.receipt}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("verify", "plan", "run"), nargs="?", default="verify")
    parser.add_argument("suite", choices=tuple(SUITES), nargs="?", default="core")
    args = parser.parse_args()
    try:
        if args.action == "verify":
            verify()
        else:
            replay(SUITES[args.suite], args.action == "run")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
