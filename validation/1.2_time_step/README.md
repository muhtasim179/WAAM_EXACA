# 1.2 Time step

Runs the same case with a time step of 2 µs and 1 µs, to check that the result does not depend on the time step.

| File | What it does |
| --- | --- |
| `inputs/dt2us.json` | ExaCA settings with a time step of 2 µs |
| `inputs/dt1us.json` | The same settings with 1 µs |
| `Al5Mg.json` | Growth law of the material |
| `make_slab.py` | Puts the coarse CFD temperatures on the ExaCA grid |
| `analysis.json` | Tells ExaCA which part of the block to measure |
| `run.sh` | Runs both cases |
| `compare.py` | Prints both results and the change in percent |
| `results/` | Measured values of both runs |

This is the only check that does not use IN625. It uses an Al-5Mg temperature record from an early CFD run and the growth law of Al6061. The CFD file is not included.

**To change a parameter:** edit the files in `inputs/`, then run `bash run.sh`.
