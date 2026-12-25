#!/bin/bash
set -euo pipefail

BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

JULIA_PKG_PRECOMPILE_AUTO=0 julia --startup-file=no --project="${BENCH_DIR}" - <<'JULIA'
    using Pkg
    Pkg.instantiate()
    using Conda
    env = :hybridjumps_tick
    Conda.add(["python=3.8", "numpy", "pip"], env)
    Conda.pip_interop(true, env)
    Conda.pip("install", "tick==0.7.0.1", env)
    py = joinpath(Conda.bin_dir(env), Sys.iswindows() ? "python.exe" : "python")
    ENV["PYTHON"] = py
    Pkg.build("PyCall")
    env_file = get(ENV, "BENCHMARK_ENV_FILE", "")
    if !isempty(env_file)
        escaped = replace(py, "'" => "'\\''")
        open(env_file, "a") do io
            println(io, "export PYTHON='", escaped, "'")
        end
    end
JULIA
