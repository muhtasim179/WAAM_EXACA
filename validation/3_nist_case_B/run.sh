#!/usr/bin/env bash
# Simulate the NIST Case B laser track with 1.25 um and 0.625 um cells and measure the grains.
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh
mkdir -p runs && cd runs

for cell in 1.25 0.625; do
    python3 ../../../common/laser_track.py write ../track.json cell_${cell}um.catemp --cell $cell
    $EXACA ../inputs/cell_${cell}um.json | tee log_cell_${cell}um.txt
    python3 ../measure_exaca.py cell_${cell}um.vtk ../results/exaca_${cell}um.json
done

# small file for ParaView
python3 ../../../common/to_paraview.py cell_0.625um.vtk ../results/exaca_0.625um.vti

cd .. && python3 compare.py

# The NIST side needs the EBSD map from NIST AM-Bench 2018-02. Its result is already in results/nist.json.
#   python3 measure_nist.py "High resolution Map Data 3.ctf"
