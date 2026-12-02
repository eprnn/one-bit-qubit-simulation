"""Check exact rational margins, mass signs and coverage in the recorded runs."""
from fractions import Fraction
from pathlib import Path
import re

ROW = re.compile(
    r"c=\[([^,]+),([^]]+)\] a=\[([^,]+),([^]]+)\] "
    r"mass_at_bracket=\[([^,]+),([^]]+)\] tent_lower=([^ ]+) "
    r"margin=([^ ]+) .* POS"
)


def audit(names, lower, upper, threshold, rows):
    current = Fraction(lower)
    margins = []
    for name in names:
        lines = Path(__file__).with_name(name).read_text().splitlines()
        for line in lines:
            if not line.startswith("c="):
                continue
            matched = ROW.fullmatch(line)
            if matched is None:
                raise ValueError(f"Uncertified or malformed row in {name}: {line}")
            c_lo,c_hi,a_lo,a_hi,ml,mh,tent,margin = map(Fraction,matched.groups())
            assert c_lo==current<=c_hi and 0<a_lo<a_hi<2
            assert mh<1<ml and margin==tent-a_hi and margin>Fraction(threshold)
            current = c_hi
            margins.append(margin)
    assert current==Fraction(upper) and len(margins)==rows
    print(f"c=[{Fraction(lower)},{current}] rows={rows} minimum_margin={min(margins)} PASS")


def main():
    audit(["ramp_p70_refined.txt"],".4",".4",".00315",1)
    audit(["ramp_join.txt","ramp_bridge.txt","ramp_upper.txt"],".42",".46",".00161",21)
    audit(["ramp_cosine_control.txt"],".46",".46",".012",1)


if __name__ == "__main__":
    main()
