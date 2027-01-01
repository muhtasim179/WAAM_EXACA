#!/usr/bin/env bash
# 18 runs: six temperature gradients, three random seeds each (about 20 minutes on a laptop).
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh
mkdir -p runs && cd runs

for input in ../inputs/G*.json; do
    $EXACA $input | tee log_$(basename $input .json).txt
done

cd ..
python3 measure.py
python3 compare.py
