#!/usr/bin/env bash
# Run the same slab with a time step of 2 us and of 1 us.
# Needs the file runs/slab_25um.catemp, which make_slab.py writes from a CFD record.
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh
mkdir -p runs && cd runs
cp ../Al5Mg.json $EXACA_PREFIX/share/ExaCA/     # ExaCA only looks for materials there

for name in dt2us dt1us; do
    $EXACA ../inputs/$name.json | tee log_$name.txt
    $GRAIN_ANALYSIS ../analysis.json $name | tee ../results/analysis_$name.txt
done

cd .. && python3 compare.py
