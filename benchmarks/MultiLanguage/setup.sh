#!/bin/bash
set -euo pipefail

bench_dir="$(dirname "${BASH_SOURCE[0]}")"
if [[ -n "${BENCHMARK_ENV_FILE:-}" ]]; then
    setup_dir="${BENCHMARK_ENV_FILE}.d"
    mkdir -p "${setup_dir}"
else
    setup_dir="$(mktemp -d)"
    trap 'rm -rf -- "${setup_dir}"' EXIT
fi
setup_dir="$(cd "${setup_dir}" && pwd)"
mkdir -p "${setup_dir}/tmp"

inherited_depots="$(julia --startup-file=no -e 'print(join(DEPOT_PATH, Sys.iswindows() ? ";" : ":"))')"
private_depot="${setup_dir}/depot"
depot_separator=:
export CONDA_JL_HOME="${CONDA_JL_HOME:-${setup_dir}/conda}"
installer_tmp="${setup_dir}/tmp"
case "$(uname -s)" in
    MSYS*|MINGW*|CYGWIN*)
        private_depot="$(cygpath -aw "${private_depot}")"
        depot_separator=';'
        # Miniforge's silent installer expects a native Windows path for /D.
        CONDA_JL_HOME="$(cygpath -aw "${CONDA_JL_HOME}")"
        installer_tmp="$(cygpath -aw "${installer_tmp}")"
        ;;
    *)
        # Miniforge's conda launcher uses env to find Python.
        export PATH="${CONDA_JL_HOME}/bin:${PATH}"
        ;;
esac
export JULIA_DEPOT_PATH="${private_depot}${inherited_depots:+${depot_separator}${inherited_depots}}"
export PYTHON=""
export JULIA_PKG_PRECOMPILE_AUTO=0

TMPDIR="${installer_tmp}" TMP="${installer_tmp}" TEMP="${installer_tmp}" \
    R_HOME="_" julia --project="${bench_dir}" -e '
    using Pkg
    Pkg.instantiate(; allow_build = false)
    # Keep package build writes out of inherited depot caches.
    for package in values(Pkg.dependencies())
        package.tree_hash === nothing && continue
        source = package.source
        isfile(joinpath(source, "deps", "build.jl")) || continue
        destination = joinpath(first(DEPOT_PATH), "packages", package.name, basename(source))
        source == destination && continue
        mkpath(dirname(destination))
        cp(realpath(source), destination)
    end
    Pkg.build("Conda")
    using Conda
    Conda.add(["scipy", "r-desolve"]; channel = "conda-forge", satisfied_skip_solve = true)
'

export R_HOME="${CONDA_JL_HOME}/lib/R"
case "$(uname -s)" in
    MSYS*|MINGW*|CYGWIN*)
        export R_HOME="${CONDA_JL_HOME}\\lib\\R"
        conda_dll_dir="$(cygpath -u "${CONDA_JL_HOME}\\Library\\bin")"
        export PATH="${PATH}:${conda_dll_dir}"
        ;;
esac

if [[ -f "${CONDA_JL_HOME}/lib/libstdc++.so.6" ]]; then
    # Use a basename for LD_PRELOAD and expose only the C++ runtime to the loader.
    mkdir -p "${setup_dir}/preload"
    ln -sf -- "${CONDA_JL_HOME}/lib/libstdc++.so.6" "${setup_dir}/preload/libstdc++.so.6"
    export LD_LIBRARY_PATH="${setup_dir}/preload${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
    export LD_PRELOAD="libstdc++.so.6${LD_PRELOAD:+:${LD_PRELOAD}}"
fi
julia --project="${bench_dir}" -e 'using Pkg; Pkg.build()'

if [[ -n "${BENCHMARK_ENV_FILE:-}" ]]; then
    printf 'export %s=%q\n' \
        JULIA_DEPOT_PATH "${JULIA_DEPOT_PATH}" CONDA_JL_HOME "${CONDA_JL_HOME}" \
        PYTHON "${PYTHON}" R_HOME "${R_HOME}" PATH "${PATH}" \
        LD_LIBRARY_PATH "${LD_LIBRARY_PATH:-}" LD_PRELOAD "${LD_PRELOAD:-}" >> "${BENCHMARK_ENV_FILE}"
fi
