#!/usr/bin/env bash
# Source inside the current OpenFOAM shell. Use a clean, writable source tree.
if [[ -z "${WM_PROJECT_DIR:-}" ]]; then
    echo 'First load an OpenFOAM development environment.' >&2
    return 1
fi
export V14="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export BOLTZMANN_HOME="$V14/local"
export FOAM_USER_APPBIN="$BOLTZMANN_HOME/bin" FOAM_USER_LIBBIN="$BOLTZMANN_HOME/lib"
export BOLTZMANN_PRECISION=DP
export PATH="$V14/app:$FOAM_USER_APPBIN:$PATH"
export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"
