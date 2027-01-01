"""H13 bead without and with the 50 mT field (mean and standard deviation of 3 seeds)."""
import csv
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "results", "runs.csv"))))
cases = [("5", "B0"), ("5", "Bz50"), ("10", "B0"), ("10", "Bz50")]

print(f"{'':32}" + "".join(f"{k + ' K, ' + field:>16}" for k, field in cases))
for column in list(rows[0])[3:]:
    line = f"{column:32}"
    for undercooling, field in cases:
        values = [float(r[column]) for r in rows
                  if r["undercooling_K"] == undercooling and r["field"] == field]
        line += f"{statistics.mean(values):9.2f} +-{statistics.stdev(values):5.2f}"
    print(line)
print("\nThe bead shape comes from one CFD run per case, so it is the same for every seed.")
