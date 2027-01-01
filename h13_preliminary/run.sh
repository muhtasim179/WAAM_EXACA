#!/usr/bin/env bash
# H13 steel bead without and with a vertical magnetic field of 50 mT.
#
# Needs a GPU with about 10 GB: 12 runs of up to 76 million cells. I used a Tesla T4 on Kaggle.
# Needs the two temperature files from the CFD model: cfd/B0.csv and cfd/Bz50.csv
set -eo pipefail
cd "$(dirname "$0")"
source ../common/settings.sh
mkdir -p runs && cd runs
cp ../H13.json $EXACA_PREFIX/share/ExaCA/     # ExaCA only looks for materials there

WINDOW="2.25 4.25 -3.7 4.2 -1.7 3.1"          # piece of the bead (mm): x, y, z
CELL=10                                       # um

for seed in 0 1 2; do
    python3 ../make_plate.py plate_seed$seed.vtk --window $WINDOW --cell $CELL --grain 80 --seed $seed
done

for field in B0 Bz50; do
    python3 ../cfd_to_grid.py ../cfd/$field.csv $field.catemp --window $WINDOW --cell $CELL
    for undercooling in 5K 10K; do
        for seed in 0 1 2; do
            name=${field}_${undercooling}_seed$seed
            $EXACA ../inputs/$name.json | tee log_$name.txt
        done
    done
done

# small files for ParaView (every 2nd cell)
for name in B0_5K Bz50_5K B0_10K Bz50_10K; do
    python3 ../../common/to_paraview.py ${name}_seed0.vtk ../results/$name.vti --every 2
done

cd ..
python3 measure.py
python3 compare.py
