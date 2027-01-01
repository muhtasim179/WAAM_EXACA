"""1.2 Does the answer change when the time step is halved?"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
from exaca_files import read_analysis_log

full = read_analysis_log(os.path.join(HERE, "results", "analysis_dt2us.txt"))
half = read_analysis_log(os.path.join(HERE, "results", "analysis_dt1us.txt"))

print(f"{'quantity':32} {'dt = 2 us':>12} {'dt = 1 us':>12} {'change':>8}")
for name in full:
    change = 100 * (half[name] - full[name]) / full[name]
    print(f"{name:32} {full[name]:12.5g} {half[name]:12.5g} {change:+7.1f}%")
