#!/bin/bash
set -euo pipefail
export LC_ALL=C

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TEST_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/detect-changed-benchmarks.XXXXXX")
trap 'rm -rf "${TEST_ROOT}"' EXIT

FIXTURE="${TEST_ROOT}/fixture"
mkdir -p "${FIXTURE}/.github/scripts" "${FIXTURE}/benchmarks/Alpha" \
    "${FIXTURE}/benchmarks/Beta" "${TEST_ROOT}/bin"
cp "${REPO_ROOT}/.github/scripts/detect-changed-benchmarks.sh" \
    "${REPO_ROOT}/.github/scripts/read-benchmark-config.sh" "${FIXTURE}/.github/scripts/"
cp "${REPO_ROOT}/.github/benchmark_defaults.toml" "${FIXTURE}/.github/"

printf '[deps]\n' > "${FIXTURE}/benchmarks/Alpha/Project.toml"
printf 'julia_version = "1.11.9"\n' > "${FIXTURE}/benchmarks/Alpha/Manifest.toml"
printf '[deps]\n' > "${FIXTURE}/benchmarks/Beta/Project.toml"
printf 'julia_version = "1.11.9"\n' > "${FIXTURE}/benchmarks/Beta/Manifest.toml"

git -C "${FIXTURE}" init -q -b master
git -C "${FIXTURE}" config user.name "Detector Test"
git -C "${FIXTURE}" config user.email "detector-test@example.com"
git -C "${FIXTURE}" add .
git -C "${FIXTURE}" commit -qm "Initial fixture"
INITIAL_SHA=$(git -C "${FIXTURE}" rev-parse HEAD)

printf 'version = "0.1.0"\n' >> "${FIXTURE}/benchmarks/Alpha/Project.toml"
git -C "${FIXTURE}" add benchmarks/Alpha/Project.toml
git -C "${FIXTURE}" commit -qm "Update Alpha"
PUSH_BASE_SHA=$(git -C "${FIXTURE}" rev-parse HEAD)

printf 'version = "0.1.0"\n' >> "${FIXTURE}/benchmarks/Beta/Project.toml"
git -C "${FIXTURE}" add benchmarks/Beta/Project.toml
git -C "${FIXTURE}" commit -qm "Update Beta"

printf '#!/bin/sh\nprintf '\''[{"commit":{"message":"Published by build of: SciML/SciMLBenchmarks.jl@%%s"}}]\\n'\'' "%s"\n' \
    "${INITIAL_SHA}" > "${TEST_ROOT}/bin/curl"
chmod +x "${TEST_ROOT}/bin/curl"

OUTPUT_FILE="${TEST_ROOT}/github-output"
(
    cd "${FIXTURE}"
    GITHUB_EVENT_NAME=push \
        PUSH_BASE_SHA="${PUSH_BASE_SHA}" \
        GITHUB_OUTPUT="${OUTPUT_FILE}" \
        PATH="${TEST_ROOT}/bin:${PATH}" \
        .github/scripts/detect-changed-benchmarks.sh
)

TARGETS=$(sed -n 's/^matrix=//p' "${OUTPUT_FILE}" \
    | grep -o '"target":"[^"]*"' \
    | cut -d'"' -f4 \
    | sort)

if [[ "${TARGETS}" != "benchmarks/Beta" ]]; then
    printf 'Expected only benchmarks/Beta for the second push, got:\n%s\n' "${TARGETS}" >&2
    exit 1
fi

SUPPORT_BASE_SHA=$(git -C "${FIXTURE}" rev-parse HEAD)
printf '#!/bin/sh\n' > "${FIXTURE}/benchmarks/Alpha/setup.sh"
git -C "${FIXTURE}" add benchmarks/Alpha/setup.sh
git -C "${FIXTURE}" commit -qm "Update Alpha setup"

SUPPORT_OUTPUT_FILE="${TEST_ROOT}/support-github-output"
(
    cd "${FIXTURE}"
    GITHUB_EVENT_NAME=push \
        PUSH_BASE_SHA="${SUPPORT_BASE_SHA}" \
        GITHUB_OUTPUT="${SUPPORT_OUTPUT_FILE}" \
        PATH="${TEST_ROOT}/bin:${PATH}" \
        .github/scripts/detect-changed-benchmarks.sh
)

SUPPORT_TARGETS=$(sed -n 's/^matrix=//p' "${SUPPORT_OUTPUT_FILE}" \
    | grep -o '"target":"[^"]*"' \
    | cut -d'"' -f4 \
    | sort || true)

if [[ "${SUPPORT_TARGETS}" != "benchmarks/Alpha" ]]; then
    printf 'Expected benchmarks/Alpha for a support-file change, got:\n%s\n' \
        "${SUPPORT_TARGETS}" >&2
    exit 1
fi

printf '# Deleted benchmark\n' > "${FIXTURE}/benchmarks/Alpha/deleted.jmd"
git -C "${FIXTURE}" add benchmarks/Alpha/deleted.jmd
git -C "${FIXTURE}" commit -qm "Add benchmark to delete"
DELETION_BASE_SHA=$(git -C "${FIXTURE}" rev-parse HEAD)
git -C "${FIXTURE}" rm -q benchmarks/Alpha/deleted.jmd
git -C "${FIXTURE}" commit -qm "Delete benchmark"

DELETION_OUTPUT_FILE="${TEST_ROOT}/deletion-github-output"
(
    cd "${FIXTURE}"
    GITHUB_EVENT_NAME=push \
        PUSH_BASE_SHA="${DELETION_BASE_SHA}" \
        GITHUB_OUTPUT="${DELETION_OUTPUT_FILE}" \
        PATH="${TEST_ROOT}/bin:${PATH}" \
        .github/scripts/detect-changed-benchmarks.sh
)

if ! grep -Fxq 'has_changes=false' "${DELETION_OUTPUT_FILE}"; then
    printf 'Expected a deleted .jmd file to schedule no benchmark, got:\n' >&2
    sed -n 's/^matrix=//p' "${DELETION_OUTPUT_FILE}" >&2
    exit 1
fi

echo "Push detection selected only changes since the event's before SHA."

DETECTOR=(.github/scripts/detect-changed-benchmarks.sh)
assert_detection() {
    local expected="$1"
    shift
    local base_sha output_file targets
    base_sha=$(git -C "${FIXTURE}" rev-parse HEAD)
    git -C "${FIXTURE}" add .
    git -C "${FIXTURE}" commit -qm "Update detection fixture" --allow-empty
    output_file="${TEST_ROOT}/case-github-output"
    : > "${output_file}"
    (
        cd "${FIXTURE}"
        GITHUB_EVENT_NAME=push PUSH_BASE_SHA="${base_sha}" \
            GITHUB_OUTPUT="${output_file}" \
            "${DETECTOR[@]}" "$@"
    )
    sed -n 's/^matrix=/matrix=/p' "${output_file}"
    targets=$(sed -n 's/^matrix=//p' "${output_file}" | jq -r '.[].target' | sort)
    if [[ "${targets}" != "${expected}" ]]; then
        printf 'Expected targets:\n%s\nGot:\n%s\n' "${expected}" "${targets}" >&2
        exit 1
    fi
}

printf '# First page\n' > "${FIXTURE}/benchmarks/Alpha/first.jmd"
printf '# Page with a quote\n' > "${FIXTURE}/benchmarks/Alpha/quote\"page.jmd"
printf '# Second page\n' > "${FIXTURE}/benchmarks/Alpha/second.jmd"
printf '# Normal page\n' > "${FIXTURE}/benchmarks/Beta/page.jmd"
printf '\n' >> "${FIXTURE}/benchmarks/Beta/Project.toml"
cat > "${FIXTURE}/benchmarks/Alpha/benchmark_config.toml" <<'TOML'
matrix = [
  ["self-hosted", "benchmark"],
]
threads = 16
split = true
runner = ["split-test"]
timeout = 90
TOML
SPLIT_TARGETS=$'benchmarks/Alpha/first.jmd\nbenchmarks/Alpha/quote"page.jmd\nbenchmarks/Alpha/second.jmd'
assert_detection "${SPLIT_TARGETS}"$'\nbenchmarks/Beta'
if [[ $(grep -o '"runner":\["split-test"\],"timeout":90,"julia_version":"1.11"' \
    "${TEST_ROOT}/case-github-output" | wc -l) -ne 3 ]]; then
    echo 'Split targets must inherit their folder runner, timeout, and Julia version.' >&2
    exit 1
fi

# A shared environment change coalesces file changes into one job per page.
printf '\n' >> "${FIXTURE}/benchmarks/Alpha/Manifest.toml"
printf '\n' >> "${FIXTURE}/benchmarks/Alpha/first.jmd"
printf '\n' >> "${FIXTURE}/benchmarks/Beta/Project.toml"
printf '\n' >> "${FIXTURE}/benchmarks/Beta/page.jmd"
assert_detection "${SPLIT_TARGETS}"$'\nbenchmarks/Beta'

printf '\n' >> "${FIXTURE}/benchmarks/Alpha/first.jmd"
assert_detection 'benchmarks/Alpha/first.jmd'
printf '\n' >> "${FIXTURE}/benchmarks/Alpha/quote\"page.jmd"
assert_detection 'benchmarks/Alpha/quote"page.jmd'

assert_detection "${SPLIT_TARGETS}" benchmarks/Alpha
assert_detection 'benchmarks/Alpha/first.jmd' benchmarks/Alpha/first.jmd
printf 'threads = 1_6\n' > "${FIXTURE}/benchmarks/Beta/benchmark_config.toml"
assert_detection 'benchmarks/Beta' benchmarks/Beta

printf 'split = false\n' > "${FIXTURE}/benchmarks/Alpha/benchmark_config.toml"
assert_detection 'benchmarks/Alpha'
assert_detection 'benchmarks/Alpha' benchmarks/Alpha

printf 'split = true   # One job per page\n' > "${FIXTURE}/benchmarks/Alpha/benchmark_config.toml"
printf '# Hidden page\n' > "${FIXTURE}/benchmarks/Alpha/.hidden.jmd"
assert_detection $'benchmarks/Alpha/.hidden.jmd\n'"${SPLIT_TARGETS}"

rm "${FIXTURE}/benchmarks/Alpha/"*.jmd "${FIXTURE}/benchmarks/Alpha/.hidden.jmd"
assert_detection '' benchmarks/Alpha
if ! grep -Fxq 'has_changes=false' "${TEST_ROOT}/case-github-output"; then
    echo 'An empty split folder must not schedule a job.' >&2
    exit 1
fi

if (cd "${FIXTURE}" && .github/scripts/detect-changed-benchmarks.sh benchmarks/Missing); then
    echo 'An invalid manual target must fail.' >&2
    exit 1
fi

# The matrix JSON must round-trip runner labels byte-for-byte through jq —
# including $, quotes and backslashes — or fromJson cannot schedule the job.
cat > "${FIXTURE}/benchmarks/Beta/benchmark_config.toml" <<'TOML'
runner = ["self-hosted", "cost$center", "quo\"te", "back\\slash"]
threads = 16
TOML
DETECTOR=(bash -O xpg_echo .github/scripts/detect-changed-benchmarks.sh)
assert_detection 'benchmarks/Beta' benchmarks/Beta
MATRIX=$(sed -n 's/^matrix=//p' "${TEST_ROOT}/case-github-output")
EXPECTED_LABELS=('self-hosted' 'cost$center' 'quo"te' 'back\slash')
for index in "${!EXPECTED_LABELS[@]}"; do
    if ! decoded=$(jq -er ".[0].runner[${index}]" <<<"${MATRIX}"); then
        echo 'The matrix JSON must decode cleanly for jq and fromJson.' >&2
        exit 1
    fi
    if [[ "${decoded}" != "${EXPECTED_LABELS[${index}]}" ]]; then
        printf 'Runner label %s decoded to %s, expected %s.\n' \
            "${index}" "${decoded}" "${EXPECTED_LABELS[${index}]}" >&2
        exit 1
    fi
done

cat > "${FIXTURE}/benchmarks/Beta/benchmark_config.toml" <<'TOML'
runner = ["self-hosted", "cpu|fast"]
timeout = 90
TOML
assert_detection 'benchmarks/Beta' benchmarks/Beta
MATRIX=$(sed -n 's/^matrix=//p' "${TEST_ROOT}/case-github-output")
RUNNER_CONFIG=$(
    cd "${FIXTURE}"
    bash -O xpg_echo -ec 'source .github/scripts/read-benchmark-config.sh; get_runner_config benchmarks/Beta'
)
IFS='|' read -r RUNNER TIMEOUT <<< "${RUNNER_CONFIG}"
if [[ "${TIMEOUT}" != 90 ]] || ! jq -e '. == ["self-hosted", "cpu|fast"]' <<< "${RUNNER}"; then
    echo 'get_runner_config must preserve runner labels and timeout under xpg_echo.' >&2
    exit 1
fi
if ! jq -e '.[0] | .runner == ["self-hosted", "cpu|fast"]
    and .timeout == 90 and .julia_version == "1.11"' <<<"${MATRIX}"; then
    echo 'A pipe label must round-trip with its timeout and Julia version.' >&2
    exit 1
fi
DETECTOR=(.github/scripts/detect-changed-benchmarks.sh)

cat > "${FIXTURE}/benchmarks/Beta/benchmark_config.toml" <<'TOML'
runner = ["self-hosted", "a\ufffdz"]
TOML
assert_detection 'benchmarks/Beta' benchmarks/Beta
MATRIX=$(sed -n 's/^matrix=//p' "${TEST_ROOT}/case-github-output")
if ! jq -e '.[0].runner == ["self-hosted", "a\ufffdz"]' <<<"${MATRIX}"; then
    echo 'A runner label containing U+FFFD must round-trip.' >&2
    exit 1
fi

assert_rejected() {
    local config="$1" diagnostic="$2" target output_file error_log
    printf '%s\n' "${config}" > "${FIXTURE}/benchmarks/Beta/benchmark_config.toml"
    output_file="${TEST_ROOT}/rejected-github-output"
    error_log="${TEST_ROOT}/rejected-error.log"
    for target in benchmarks/Beta benchmarks/Beta/page.jmd; do
        : > "${output_file}"
        if (cd "${FIXTURE}" && GITHUB_OUTPUT="${output_file}" \
            .github/scripts/detect-changed-benchmarks.sh "${target}" 2> "${error_log}"); then
            printf 'Accepted for %s: %s\n' "${target}" "${config}" >&2
            exit 1
        fi
        if ! grep -F "${diagnostic}" "${error_log}"; then
            cat "${error_log}" >&2
            exit 1
        fi
        if grep -q '^matrix=' "${output_file}"; then
            printf 'Emitted a matrix for %s: %s\n' "${target}" "${config}" >&2
            exit 1
        fi
    done
}

assert_rejected 'timeout = true' 'Expected a positive integer timeout for benchmarks/Beta'
assert_rejected 'timeout = false' 'Expected a positive integer timeout for benchmarks/Beta'
assert_rejected 'runner = ["self-hosted", ""]' 'must not be empty or contain empty labels'
assert_rejected 'runner = []' 'must not be empty or contain empty labels'
assert_rejected 'runner = ["self-hosted", "\u0000"]' 'must not contain NUL bytes'
assert_rejected 'runner = ["self-hosted", "gp\u0000u"]' 'must not contain NUL bytes'
printf -v invalid_runner 'runner = ["self-hosted", "a\377z"]'
assert_rejected "${invalid_runner}" 'must be valid UTF-8'

echo 'Split and normal folders, file coalescing, config inheritance, and manual targets passed.'
