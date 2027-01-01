#!/usr/bin/env bash
# Grow columns at three front speeds with nucleation switched off.
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh
mkdir -p runs && cd runs

for speed in V0.06 V0.2 V0.6; do
    $EXACA ../inputs/$speed.json | tee log_$speed.txt
    cp ${speed}_FrontUndercooling.csv ../results/$speed.csv
done

cd .. && python3 compare.py
