"""3c. Put the NIST and ExaCA numbers side by side."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    return json.load(open(os.path.join(HERE, "results", name + ".json")))


nist, coarse, fine = load("nist"), load("exaca_1.25um"), load("exaca_0.625um")

print("ExaCA: mean of 25 sections [range that holds the middle 90 % of the sections]")
print(f"{'':32} {'NIST':>7} {'ExaCA 1.25 um':>24} {'ExaCA 0.625 um':>24}")
for name in nist:
    line = f"{name:32} {nist[name]:7.3f}"
    for exaca in (coarse, fine):
        r = exaca[name]
        mark = " " if r["low"] <= nist[name] <= r["high"] else "*"
        line += f"  {r['mean']:7.2f} [{r['low']:5.2f}-{r['high']:6.2f}]{mark}"
    print(line)
print("* the NIST value is outside the range")
