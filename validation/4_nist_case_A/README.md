# 4. NIST Case A

Simulates a second laser track on IN625 and compares the angles between neighbouring grains (misorientation) with the experiment.

| File | What it does |
| --- | --- |
| `track.json` | Laser power and speed, pool size measured by NIST, and the absorptivity and beam radius fitted to that pool size |
| `inputs/seed_0.json` to `seed_4.json` | ExaCA settings for five runs; only the random seed is different |
| `run.sh` | Makes the temperatures, runs ExaCA five times, measures and compares |
| `measure.py` | Calculates the angles between neighbouring grains in every run |
| `compare.py` | Compares the average of the five runs with experiment and random grains |
| `published/` | Curve read from a figure of Yuan et al. (2024) |
| `results/` | The five curves from my runs and a graph |

Random grains fit the experiment about as well as ExaCA, so this is a supporting check. Case B is the stronger test.

**To change a parameter:** laser settings are in `track.json`, grain settings are in `inputs/`. Then run `bash run.sh`.
