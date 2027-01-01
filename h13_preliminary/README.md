# H13 bead

Simulates the grains in an H13 weld bead without and with a 50 mT magnetic field. The temperatures come from a CFD model. ExaCA has no magnetic field input, so the field acts only through these temperatures.

| File | What it does |
| --- | --- |
| `inputs/` | 12 ExaCA input files: 2 fields × 2 undercoolings × 3 seeds |
| `H13.json` | Growth law of H13 |
| `growth_law_kgt.py` | Calculates the growth law in `H13.json` |
| `make_plate.py` | Makes the plate grains (mean size 80 µm, assumed) |
| `cfd_to_grid.py` | Puts the CFD temperatures on the ExaCA grid |
| `run.sh` | Runs everything in order (needs a GPU) |
| `measure.py` | Measures the bead shape and the grains in every run |
| `compare.py` | Prints the average of the three seeds for each case |
| `results/` | Measured values, section pictures and 3D files for ParaView (`.vti`) |

File names: `Bz50_10K_seed2.json` means a field of 50 mT, a nucleation undercooling of 10 K and seed 2. `B0` means no field.

The CFD temperature files are not included.

The 12 runs were performed on Kaggle (GPU T4 x2 session).

In ParaView, colour the `.vti` files by `IPF_Z`.

**To change a parameter:** edit the files in `inputs/`, then run `bash run.sh`.

The temperature mapping was updated after these runs, so the grain numbers are not final.
