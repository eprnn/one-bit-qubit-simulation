"""Independently verify the exact gap transcript and join it to the old band."""
from fractions import Fraction
from pathlib import Path
import re

from ramp_log_check import ROW, audit


def main():
    report = Path(__file__).with_name("ramp_gap_main.txt").read_text().splitlines()
    position = Fraction(2,5)
    observed = []
    evaluations = 0
    for line in report:
        if not line.startswith("c="):
            continue
        evaluations += 1
        mass_row = re.sub(r" depth=[0-9]+", "", line, count=1)
        pose = ROW.fullmatch(mass_row)
        if pose is None:
            if not line.endswith(" HALL_UNRESOLVED"):
                raise ValueError(f"Invalid gap log row: {line}")
            continue
        low,high,a_low,a_high,ml,mh,tent,margin = map(Fraction,pose.groups())
        assert position==low<high and 0<a_low<a_high<2 and mh<1<ml
        assert margin==tent-a_high and margin>Fraction(".000874")
        position = high
        observed.append(margin)
    assert evaluations<=25 and position==Fraction(21,50) and observed
    assert not any(line.startswith("Unresolved c intervals:") for line in report)
    print(f"c=[2/5,21/50] rows={len(observed)} evaluations={evaluations} "
          f"minimum_margin={min(observed)} PASS")
    audit(["ramp_gap_stress.txt"],".4",".401",".000939",1)
    audit(["ramp_join.txt","ramp_bridge.txt","ramp_upper.txt"],".42",".46",".00161",21)
    print("Entire c=[2/5,23/50], p=[7/10,73/100] has margin > .000874 PASS")


if __name__ == "__main__":
    main()
