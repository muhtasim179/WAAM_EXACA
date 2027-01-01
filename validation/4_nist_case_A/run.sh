#!/usr/bin/env bash
# Simulate the NIST Case A laser track five times; only the random seed changes.
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh
mkdir -p runs && cd runs

python3 ../../../common/laser_track.py write ../track.json track.catemp --cell 1.25
for seed in 0 1 2 3 4; do
    $EXACA ../inputs/seed_$seed.json | tee log_seed_$seed.txt
done

cd ..
python3 measure.py
python3 compare.py
