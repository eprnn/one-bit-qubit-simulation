"""Audit the archived PC-283 serial receipts without running the verifier."""
from argparse import ArgumentParser
from datetime import datetime, timedelta
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re
import shlex


ROOT = Path(__file__).resolve().parent
BASE = "560b59755ac4141589e98e7ae7c3bffb888ce98a"
CANDIDATE_REVISION = 2
VERIFIER = "53c24c7968e835a52b717974a34efef0dd7bed7c8bc80d5d213d5e6d35d66996"
REQUIREMENTS = "23848681fe80072b30b606f14a841ab789194d229d0fb31912684a5b54aaf685"
SCHEDULE = {
    "H": ("29/100", "3/10", [432, 432, 864, 144], 8, 5, True, False),
    "G": ("3/10", "31/100", [288, 288, 576, 96], 4, 10, True, True),
    "F": ("31/100", "8/25", [288, 288, 576, 96], 4, 10, True, True),
}
ROW = re.compile(
    r"c=\[([^,]+),([^]]+)\] a=\[([^,]+),([^]]+)\] "
    r"mass_at_bracket=\[([^,]+),([^]]+)\] tent_lower=(\S+) margin=(\S+) "
    r"worst_v=\[([^,]+),([^]]+)\] worst_polar_band=(\d+) POS"
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_digest(path, expected):
    require(re.fullmatch(r"[a-f0-9]{64}", expected), f"Invalid digest for {path.name}")
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == expected, f"SHA-256 mismatch for {path.name}")
    return raw


def stdout_footer(lower, upper, worst_lo, worst_hi, minimum):
    return [
        f"Covered c intervals: [{lower},{upper}]",
        f"Smallest margin lower endpoint {minimum} on [{worst_lo},{worst_hi}]",
    ]


def verify_part(part, parameters, grid, rows):
    name = part["name"]
    lower, upper = Q(part["lower"]), Q(part["upper"])
    require(type(part["exit_status"]) is int and part["exit_status"] == 0, f"{name} has a nonzero archived exit")
    raw = verify_digest(ROOT / "receipts" / f"{name}.txt", part["stdout_sha256"])
    lines = raw.decode("ascii").split("\n")
    polar, latitudes, azimuths, bins = grid
    scale, panels = parameters["scale"], parameters["panels"]
    gain, width = Q(parameters["gain"]), Q(parameters["width"])
    header = (f"scale={scale} angular_boxes={polar}x{latitudes}x{azimuths} "
              f"cut_bins={bins} panels={panels} gain={gain}")
    require(len(lines) == rows + 4 and lines[0] == header and not lines[-1], f"{name} has an invalid header or length")
    entries, box_hashes = [], {}
    cursor = lower
    for line in lines[1:1 + rows]:
        match = ROW.fullmatch(line)
        require(match is not None, f"{name} has a malformed row or nonpositive status")
        lo, hi, a_lo, a_hi, mass_lo, mass_hi, tent, margin, v_lo, v_hi, polar_index = map(Q, match.groups())
        require(lo == cursor and hi == lo + width, f"{name} has a gap or wrong box width")
        require(0 < a_lo < a_hi <= 2 and 0 <= mass_hi < 1 < mass_lo, f"{name} has invalid mass-bracket signs")
        require(margin == tent - a_hi and margin > 0, f"{name} has an invalid Hall margin")
        require(0 <= v_lo < v_hi <= 1 and (bins * v_lo).denominator == 1
                and bins * (v_hi - v_lo) == 1 and 0 <= polar_index < polar,
                f"{name} has invalid cut or polar indices")
        numbers = ((a_lo, scale), (a_hi, scale), (mass_lo, 2 * panels * scale),
                   (mass_hi, 2 * panels * scale), (tent, 2 * azimuths * scale**2))
        require(all((value * denom).denominator == 1 for value, denom in numbers),
                f"{name} has invalid fixed-point denominators")
        cursor = hi
        entries.append((lo, hi, margin))
        if name.startswith("H"):
            one_box = "\n".join([header, line, *stdout_footer(lo, hi, lo, hi, margin), ""])
            box_hashes[f"{name}-B{len(entries):02d}"] = sha256(one_box.encode("ascii")).hexdigest()
    require(cursor == upper, f"{name} has the wrong final endpoint")
    worst_lo, worst_hi, minimum = min(entries, key=lambda row: row[2])
    require(lines[-3:-1] == stdout_footer(lower, upper, worst_lo, worst_hi, minimum),
            f"{name} has an inconsistent coverage or minimum summary")
    return lower, upper, minimum, box_hashes


def verify_h_independent_replay(evidence_digest, boxes, parts):
    replay = json.loads(verify_digest(ROOT / "H-independent-replay.json", evidence_digest))
    require(replay["schema"] == 1 and replay["band"] == "H" and replay["verifier_sha256"] == VERIFIER
            and replay["python"] == "3.13.18" and replay["packages"] == {"numpy": "2.5.5", "python-flint": "0.9.0"}
            and replay["concurrent_workers"] == 8,
            "Independent H replay metadata does not match the recorded verifier environment")
    completed = datetime.fromisoformat(replay["last_box_completed_utc"])
    released = datetime.fromisoformat(replay["runtime_released_utc"])
    require(completed.utcoffset() == released.utcoffset() == timedelta(0) and completed < released,
            "Independent H runtime release must follow the last completed box")
    require(len(boxes) == 40 and replay["boxes"].keys() == boxes.keys(), "Independent H box coverage mismatch")
    for name, digest in boxes.items():
        record = replay["boxes"][name]
        require(type(record["exit_status"]) is int and record == {"exit_status": 0, "stdout_sha256": digest},
                f"Independent H result differs at {name}")
    require(len(parts) == 8 and replay["serial_part_stdout_sha256"] == parts,
            "Independent H serial-part digests differ")


def verify_package():
    inputs = json.loads((ROOT / "inputs.json").read_text())
    require(inputs["schema"] == 1 and inputs["candidate_revision"] == CANDIDATE_REVISION
            and inputs["base_release_commit"] == BASE
            and Q(inputs["base_p_lower"]) == Q(33, 50)
            and inputs["verifier_sha256"] == VERIFIER and inputs["requirements_sha256"] == REQUIREMENTS,
            "The input metadata does not identify the frozen base")
    verify_digest(ROOT / "ramp_range.py", VERIFIER)
    verify_digest(ROOT / "requirements.txt", REQUIREMENTS)
    parameters = inputs["parameters"]
    require(parameters == {"width": ".00025", "gain": "6.5", "scale": 10**9, "panels": 2048},
            "Unexpected common arithmetic settings")
    bands = inputs["bands"]
    require([b["name"] for b in bands] == list(SCHEDULE), "Unexpected band order or names")
    cursor, names, report = Q(29, 100), set(), []
    h_boxes, h_parts = {}, {}
    for band in bands:
        name = band["name"]
        lo, hi, grid, count, rows, independently_replayed, isolated = SCHEDULE[name]
        lo, hi = Q(lo), Q(hi)
        expected_names = ({f"H{i:02d}" for i in range(1, count + 1)} if name == "H"
                          else {f"{name}{i}" for i in range(1, count + 1)})
        parts = band["parts"]
        require(tuple(map(Q, band["c"])) == (lo, hi) and lo == cursor and band["grid"] == grid
                and band["independent_replay"] is independently_replayed and band["isolated_python"] is isolated
                and len(parts) == count and {p["name"] for p in parts} == expected_names, f"Wrong {name} schedule")
        minima = []
        for part in parts:
            start, end, minimum, hashes = verify_part(part, parameters, grid, rows)
            require(start == cursor, f"Discontinuous join before {part['name']}")
            names.add(part["name"] + ".txt")
            cursor = end
            minima.append(minimum)
            if name == "H":
                h_boxes.update(hashes)
                h_parts[part["name"]] = part["stdout_sha256"]
        require(cursor == hi, f"Incorrect {name} band endpoint")
        report.append((name, lo, hi, count * rows, min(minima), independently_replayed))
    require(cursor == 2 * Q(inputs["base_p_lower"]) - 1
            and {file.name for file in (ROOT / "receipts").iterdir()} == names,
            "Missing exact join to the base or unexpected receipt files")
    verify_h_independent_replay(inputs["h_independent_replay_sha256"], h_boxes, h_parts)
    return inputs, report


def print_commands(inputs, selected):
    print("set -eu\nmkdir -p rerun")
    params = inputs["parameters"]
    for band in inputs["bands"]:
        if band["name"] not in selected:
            continue
        polar, latitudes, azimuths, bins = band["grid"]
        prefix = ["python", "-I", "-B"] if band["isolated_python"] else ["python", "-B"]
        for part in band["parts"]:
            argv = [*prefix, "ramp_range.py", "--lower", part["lower"], "--upper", part["upper"],
                    "--width", params["width"], "--gain", params["gain"], "--polar", str(polar),
                    "--latitudes", str(latitudes), "--azimuths", str(azimuths), "--cut-bins", str(bins),
                    "--require-all"]
            print(f"{shlex.join(argv)} > rerun/{part['name']}.txt")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("verify", "commands"), nargs="?", default="verify")
    parser.add_argument("--band", action="append", choices=tuple(SCHEDULE), help="select one or more bands")
    parser.add_argument("--rerun-dir", type=Path, help="verify the selected bands' fresh stdout hashes too")
    args = parser.parse_args()
    if args.action == "commands" and args.rerun_dir:
        parser.error("--rerun-dir applies to verify")
    selected = args.band or list(SCHEDULE)
    try:
        inputs, report = verify_package()
        if args.action == "commands":
            print_commands(inputs, selected)
            return
        if args.rerun_dir:
            for band in inputs["bands"]:
                if band["name"] in selected:
                    for part in band["parts"]:
                        verify_digest(args.rerun_dir / (part["name"] + ".txt"), part["stdout_sha256"])
        for name, lo, hi, rows, margin, independently_replayed in report:
            evidence = "independent replay matched" if independently_replayed else "original transcript only"
            print(f"{name} c=[{lo},{hi}] p=[{(1+lo)/2},{(1+hi)/2}] rows={rows} minimum_margin={margin} ({evidence})")
        print("PASS 120 archived positive rows. Exact join to the frozen release at p=33/50.")
        print("PASS Independent H evidence matches 40 canonical box outputs and 8 serial transcripts.")
        if args.rerun_dir:
            print("Selected rerun stdout hashes match the archived serial transcripts.")
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.exit(1, f"Verification failed. {error}\n")


if __name__ == "__main__":
    main()
