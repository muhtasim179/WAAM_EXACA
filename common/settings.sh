# Where ExaCA is installed. Change this line if yours is somewhere else.
export EXACA_PREFIX=${EXACA_PREFIX:-$HOME/exaca-install}

EXACA=$EXACA_PREFIX/bin/ExaCA
GRAIN_ANALYSIS=$EXACA_PREFIX/bin/ExaCA-GrainAnalysis

export OMP_PROC_BIND=spread
export OMP_PLACES=threads
