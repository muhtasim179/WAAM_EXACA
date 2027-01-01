# 2. Hunt–Gäumann

Checks at which temperature gradient the grains change from long (columnar) to round (equiaxed), and compares it with the Hunt–Gäumann theory.

| File | What it does |
| --- | --- |
| `inputs/` | 18 ExaCA input files: 6 gradients × 3 seeds |
| `run.sh` | Runs all 18 cases |
| `measure.py` | Measures the fraction of round grains in every run |
| `compare.py` | Compares the average of the three seeds with the theory |
| `results/round_grains.csv` | Measured fraction for every run |
| `results/round_grains.png` | ExaCA and theory in one graph |

File names: `G2e6_s1.json` means a gradient of 2 × 10⁶ K/m and seed 1.

**To change a parameter:** edit the files in `inputs/`, then run `bash run.sh`. The theory in `compare.py` uses the same nucleation values, so change `N0` and `DT_N` there too.
