# 1.1 Reference case

Runs the example of the ExaCA developers (IN625) and compares my grains with their published result.

| File | What it does |
| --- | --- |
| `input.json` | ExaCA settings: cell size, time step, nucleation, temperature gradient `G` and cooling rate `R` |
| `analysis.json` | Tells ExaCA where to cut the result: one horizontal section (XY) and one vertical section (XZ) |
| `run.sh` | Runs everything in order |
| `compare.py` | Counts the grains in both sections and compares them with the reference |
| `results/` | The two sections from my run |

The reference data is downloaded from [LLNL/ExaCA-Data](https://github.com/LLNL/ExaCA-Data) by `run.sh`.

**To change a parameter:** edit `input.json`, then run `bash run.sh`.
