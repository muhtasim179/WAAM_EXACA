# 1.3 Growth law

Checks that grains grow at the undercooling given by the IN625 growth law. New grains are switched off (`Density` is 0).

| File | What it does |
| --- | --- |
| `inputs/V0.06.json`, `V0.2.json`, `V0.6.json` | ExaCA settings for a front speed of 0.06, 0.2 and 0.6 m/s |
| `run.sh` | Runs the three cases |
| `compare.py` | Compares the undercooling in ExaCA with the growth law |
| `results/` | Undercooling at every height, one file for each speed |

The front speed is V = R / G, where `G` is the temperature gradient and `R` is the cooling rate in the input file.

**To change a parameter:** edit the files in `inputs/`, then run `bash run.sh`.
