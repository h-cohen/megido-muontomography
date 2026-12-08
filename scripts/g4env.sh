# shellcheck shell=bash
# Source this file to put Geant4 11.4.3 and its C++ toolchain on PATH:
#
#     source scripts/g4env.sh
#
# The Geant4 installation is the conda-forge environment in `.g4env` (a
# symlink into /data, gitignored). Everything below is resolved relative to
# the repository root, so the script works from any directory and in a
# non-interactive bash (no `conda activate` needed).
#
# Sets: PATH, CONDA_PREFIX, the G4*DATA variables (Geant4 data libraries),
# CC/CXX, CMAKE_PREFIX_PATH and Geant4_DIR.

# Resolve the repository root from this script's own location.
if [ -n "${BASH_SOURCE[0]:-}" ]; then
  _g4env_script="${BASH_SOURCE[0]}"
else
  _g4env_script="$0"
fi
_G4ENV_ROOT="$(cd "$(dirname "${_g4env_script}")/.." && pwd)"
_G4ENV_PREFIX="${_G4ENV_ROOT}/.g4env"

if [ ! -x "${_G4ENV_PREFIX}/bin/geant4-config" ]; then
  echo "g4env: no Geant4 installation at ${_G4ENV_PREFIX}" >&2
  echo "g4env: expected the .g4env symlink into /data (see DATA.md)" >&2
  return 1 2>/dev/null || exit 1
fi

# conda-style prefix: the activate.d hooks below use $CONDA_PREFIX.
export CONDA_PREFIX="${_G4ENV_PREFIX}"
export CONDA_DEFAULT_ENV="g4env"
export CONDA_PREFIX_1=""

# Toolchain, Geant4 binaries and CMake.
export PATH="${_G4ENV_PREFIX}/bin:${PATH}"

# Geant4 data libraries: the env ships one activate.d hook per dataset.
if [ -d "${_G4ENV_PREFIX}/etc/conda/activate.d" ]; then
  for _g4env_hook in "${_G4ENV_PREFIX}"/etc/conda/activate.d/*.sh; do
    [ -r "${_g4env_hook}" ] || continue
    # shellcheck disable=SC1090
    . "${_g4env_hook}"
  done
  unset _g4env_hook
fi

# Compilers (conda-forge gcc 15.3 wrapper scripts in .g4env/bin).
export CC="${_G4ENV_PREFIX}/bin/x86_64-conda-linux-gnu-gcc"
export CXX="${_G4ENV_PREFIX}/bin/x86_64-conda-linux-gnu-g++"
export FC="${_G4ENV_PREFIX}/bin/x86_64-conda-linux-gnu-gfortran"

# Let CMake find Geant4/CLHEP/Qt from this prefix.
export CMAKE_PREFIX_PATH="${_G4ENV_PREFIX}${CMAKE_PREFIX_PATH:+:${CMAKE_PREFIX_PATH}}"
export Geant4_DIR="${_G4ENV_PREFIX}/lib/cmake/Geant4"

# Offscreen rendering in batch mode (g4check pictures); harmless otherwise.
export QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-offscreen}"

unset _g4env_script
