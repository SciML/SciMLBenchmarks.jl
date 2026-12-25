#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_SCRIPT="${BUILD_SCRIPT:-${SCRIPT_DIR}/build_benchmark.sh}"
FIXTURE="$(mktemp -d)"
trap 'rm -rf "${FIXTURE}"' EXIT

mkdir -p "${FIXTURE}/benchmarks/Example" "${FIXTURE}/bin"
printf 'julia_version = "1.11.9"\n[[deps.StyledStrings]]\n' > "${FIXTURE}/Manifest.toml"
printf '%s\n' \
    '#!/bin/bash' \
    'set -euo pipefail' \
    "printf \"%s\\n\" \"\$*\" >> \"\${FAKE_JULIA_LOG}\"" \
    "if [[ \"\$*\" == *\"Pkg.instantiate\"* && -f Manifest.toml ]]; then" \
    '    echo "ERROR: Could not locate the source code for the StyledStrings package." >&2' \
    '    exit 1' \
    'fi' \
    "if [[ \"\$*\" == *\"Pkg.instantiate\"* ]]; then" \
    "    printf 'julia_version = \"1.10.11\"\\n' > Manifest.toml" \
    'fi' > "${FIXTURE}/bin/julia"
chmod +x "${FIXTURE}/bin/julia"

(
    cd "${FIXTURE}"
    PATH="${FIXTURE}/bin:${PATH}" FAKE_JULIA_LOG="${FIXTURE}/julia.log" \
        "${BUILD_SCRIPT}" benchmarks/Example
)

grep -Fq 'julia_version = "1.10.11"' "${FIXTURE}/Manifest.toml"
if grep -Fq 'StyledStrings' "${FIXTURE}/Manifest.toml"; then
    exit 1
fi
test "$(wc -l < "${FIXTURE}/julia.log")" -eq 2
grep -Fq -- '--project=. -e using Pkg; Pkg.instantiate(); Pkg.build()' \
    "${FIXTURE}/julia.log"
grep -Fq -- '--threads=32 --project=. benchmark.jl benchmarks/Example' \
    "${FIXTURE}/julia.log"

echo "build_benchmark.sh tests passed"

printf '[deps]\n' > "${FIXTURE}/benchmarks/Example/Project.toml"
printf 'julia_version = "1.11.9"\n' > "${FIXTURE}/benchmarks/Example/Manifest.toml"
cp "${FIXTURE}/benchmarks/Example/Project.toml" "${FIXTURE}/expected-project"
cp "${FIXTURE}/benchmarks/Example/Manifest.toml" "${FIXTURE}/expected-manifest"
cat > "${FIXTURE}/benchmarks/Example/setup.sh" <<'SETUP'
#!/bin/bash
set -euo pipefail
printf 'export SHARED_SETUP=ready\n' >> "${BENCHMARK_ENV_FILE}"
printf 'setup\n' >> "${FAKE_SETUP_LOG}"
SETUP
chmod +x "${FIXTURE}/benchmarks/Example/setup.sh"
cat > "${FIXTURE}/bin/julia" <<'JULIA'
#!/bin/bash
set -euo pipefail
[[ "${SHARED_SETUP}" == ready ]]
printf '%s\n' "$*" >> "${FAKE_JULIA_LOG}"
JULIA
chmod +x "${FIXTURE}/bin/julia"

printf 'pkgimages = false  # Use JIT compilation for this benchmark.\n' > "${FIXTURE}/benchmarks/Example/benchmark_config.toml"
for target in benchmarks/Example benchmarks/Example/page.jmd; do
    : > "${FIXTURE}/julia.log"
    : > "${FIXTURE}/setup.log"
    (
        cd "${FIXTURE}"
        PATH="${FIXTURE}/bin:${PATH}" FAKE_JULIA_LOG="${FIXTURE}/julia.log" \
            FAKE_SETUP_LOG="${FIXTURE}/setup.log" "${BUILD_SCRIPT}" "${target}"
    )
    test "$(wc -l < "${FIXTURE}/setup.log")" -eq 1
    test "$(wc -l < "${FIXTURE}/julia.log")" -eq 2
    grep -Fxq -- '--project=. -e using Pkg; Pkg.instantiate(); Pkg.build()' "${FIXTURE}/julia.log"
    grep -Fxq -- "--threads=32 --project=. --pkgimages=no benchmark.jl ${target}" "${FIXTURE}/julia.log"
    cmp "${FIXTURE}/expected-project" "${FIXTURE}/benchmarks/Example/Project.toml"
    cmp "${FIXTURE}/expected-manifest" "${FIXTURE}/benchmarks/Example/Manifest.toml"
done

echo 'Folder and file builds honor the package image setting and preserve shared setup behavior.'


# Verify thread-count resolution precedence:
#   per-folder benchmark_config.toml -> .github/benchmark_defaults.toml [threads_overrides]
#   -> .github/benchmark_defaults.toml threads -> 32
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${SCRIPT_DIR}/read-benchmark-config.sh"

# Backwards-compatible get_runner_config returns only runner|timeout
runner_cfg=$(cd "${REPO_ROOT}" && get_runner_config benchmarks/Example)
test "$(echo "${runner_cfg}" | awk -F'|' '{print NF}')" -eq 2

# Check real repo defaults and centralized overrides
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/DynamicalODE | cut -d'|' -f4)" -eq 32
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/StiffSDE | cut -d'|' -f4)" -eq 128
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/StiffSDE/Oval2Timings.jmd | cut -d'|' -f4)" -eq 128
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/BayesianInference | cut -d'|' -f4)" -eq 128
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/Jumps | cut -d'|' -f4)" -eq 128
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/DiffEqGPU | cut -d'|' -f4)" -eq 58
test "$(cd "${REPO_ROOT}" && get_benchmark_config benchmarks/LinearSolveGPU | cut -d'|' -f4)" -eq 58

# Verify every benchmark folder resolves to a positive integer thread count
for d in "${REPO_ROOT}"/benchmarks/*/; do
    rel="benchmarks/$(basename "${d}")"
    t=$(cd "${REPO_ROOT}" && get_benchmark_config "${rel}" | cut -d'|' -f4)
    [[ "${t}" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid threads '${t}' for ${rel}" >&2; exit 1; }
done

# Verify fixture precedence and JULIA_NUM_THREADS export in build_benchmark.sh
mkdir -p "${FIXTURE}/.github" "${FIXTURE}/benchmarks/Defaulted" \
    "${FIXTURE}/benchmarks/CentralOverride" "${FIXTURE}/benchmarks/FolderOverride" \
    "${FIXTURE}/benchmarks/BadThreads"
cp "${REPO_ROOT}/.github/benchmark_defaults.toml" "${FIXTURE}/.github/benchmark_defaults.toml"
cat >> "${FIXTURE}/.github/benchmark_defaults.toml" <<'TOML'
CentralOverride = 96
FolderOverride = 96

[other_table]
Defaulted = 99
TOML
printf '  threads = 64  # indented per-folder override\n' > "${FIXTURE}/benchmarks/FolderOverride/benchmark_config.toml"
printf 'threads = 0\n' > "${FIXTURE}/benchmarks/BadThreads/benchmark_config.toml"

cat > "${FIXTURE}/bin/julia" <<'JULIA'
#!/bin/bash
set -euo pipefail
printf '%s|%s\n' "${JULIA_NUM_THREADS:-unset}" "$*" >> "${FAKE_JULIA_LOG}"
JULIA
chmod +x "${FIXTURE}/bin/julia"

for case_spec in \
    "benchmarks/Defaulted:32" \
    "benchmarks/CentralOverride:96" \
    "benchmarks/FolderOverride:64"; do
    target="${case_spec%%:*}"
    expected="${case_spec##*:}"
    : > "${FIXTURE}/julia.log"
    (
        cd "${FIXTURE}"
        JULIA_NUM_THREADS=auto PATH="${FIXTURE}/bin:${PATH}" FAKE_JULIA_LOG="${FIXTURE}/julia.log" \
            "${BUILD_SCRIPT}" "${target}"
    )
    grep -Fxq -- "${expected}|--project=. -e using Pkg; Pkg.instantiate(); Pkg.build()" "${FIXTURE}/julia.log"
    grep -Fxq -- "${expected}|--threads=${expected} --project=. benchmark.jl ${target}" "${FIXTURE}/julia.log"
done

# Verify invalid threads fails early
if (
    cd "${FIXTURE}"
    PATH="${FIXTURE}/bin:${PATH}" FAKE_JULIA_LOG="${FIXTURE}/julia.log" \
        "${BUILD_SCRIPT}" benchmarks/BadThreads
) 2>/dev/null; then
    echo "Expected invalid threads = 0 to fail" >&2
    exit 1
fi

echo "Thread configuration precedence and export tests passed."

bash "${SCRIPT_DIR}/test-globaloptimization-setup.sh"
