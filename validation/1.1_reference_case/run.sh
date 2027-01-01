#!/usr/bin/env bash
# Run the developers' directional solidification example and cut two sections through it.
set -eo pipefail
cd "$(dirname "$0")"
source ../../common/settings.sh

# reference sections published by the ExaCA developers
[ -d ExaCA-Data ] || git clone https://github.com/LLNL/ExaCA-Data.git

mkdir -p runs && cd runs
$EXACA ../input.json | tee log_run.txt
$GRAIN_ANALYSIS ../analysis.json TestProblemDirS

gzip -c TestProblemDirS_XYCross_IPFCrossSectionData.txt > ../results/section_XY.txt.gz
gzip -c TestProblemDirS_XZCross_IPFCrossSectionData.txt > ../results/section_XZ.txt.gz

cd .. && python3 compare.py
