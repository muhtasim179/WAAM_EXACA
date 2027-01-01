# 3. NIST Case B

Simulates a laser track on IN625 and compares the grains with the ones NIST measured (AM-Bench 2018-02, Case B).

| File | What it does |
| --- | --- |
| `track.json` | Laser power and speed, pool size measured by NIST, and the absorptivity and beam radius fitted to that pool size |
| `inputs/cell_1.25um.json` | ExaCA settings with 1.25 µm cells |
| `inputs/cell_0.625um.json` | ExaCA settings with 0.625 µm cells, to check the effect of cell size |
| `run.sh` | Makes the temperatures, runs ExaCA, measures and compares |
| `measure_exaca.py` | Measures the grains on 25 sections of the ExaCA result |
| `measure_nist.py` | Measures the grains on the NIST map |
| `nist_map.py` | Reads the NIST map and finds the melt pool |
| `nist_pool_boundary.csv` | Melt pool outline drawn by NIST |
| `section_statistics.py` | Grain number, area, shape and tilt; the same for NIST and ExaCA |
| `compare.py` | Prints NIST and ExaCA side by side |
| `results/` | Measured values, section pictures and a 3D file for ParaView (`.vti`) |

**Result:** the number of grains and the area grown from the plate agree with NIST. The simulated grains are shorter (length / width 2.4 to 2.5, NIST 2.9) and more tilted (50° to 53°, NIST 36°).

The temperatures come from `common/laser_track.py`. The NIST map (`High resolution Map Data 3.ctf`) is not included.

**To change a parameter:** laser settings are in `track.json`, grain settings are in `inputs/`. Then run `bash run.sh`.
