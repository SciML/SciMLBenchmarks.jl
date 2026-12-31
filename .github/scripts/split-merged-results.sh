#!/bin/bash
set -euo pipefail

# Split the matrix of a push to master into the targets to run and the targets
# whose results the merged pull request already produced.
#
# A result is reused when the final commit of the pull request has a successful
# benchmark artifact for the target, and the benchmark folder and everything
# else the build reads are identical in that commit and in the pushed one.
#
# Reads MATRIX (JSON array), GITHUB_REPOSITORY, GITHUB_SHA and GH_TOKEN.
# Writes `matrix`, `has_changes` and `reuse` ([{target, artifact_id}]).

# `Jumps/Fceri_gamma2_Benchmark.jmd` reads its model from `Bio/Models`.
SHARED_INPUTS=(src ext Project.toml benchmark.jl .github/scripts/build_benchmark.sh
    .github/scripts/read-benchmark-config.sh benchmarks/Bio/Models)
API="repos/${GITHUB_REPOSITORY}"

same_in_both() {
    [[ "$(git rev-parse --verify --quiet "${pr_head}:$1")" == \
        "$(git rev-parse --verify --quiet "${GITHUB_SHA}:$1")" ]]
}

find_artifacts() {
    pr_head=$(gh api "${API}/commits/${GITHUB_SHA}/pulls" \
        --jq ".[] | select(.merge_commit_sha == \"${GITHUB_SHA}\") | .head.sha") || return 1
    [[ -n "${pr_head}" ]] || return 0
    git fetch -q origin "${pr_head}" || return 1
    local run runs
    runs=$(gh api "${API}/actions/workflows/benchmarks.yml/runs?event=pull_request&head_sha=${pr_head}" \
        --jq '.workflow_runs[].id') || return 1
    for run in ${runs}; do
        gh api --paginate "${API}/actions/runs/${run}/artifacts?per_page=100" \
            --jq '.artifacts[] | select(.expired | not) | "\(.name) \(.id)"' || return 1
    done > "${artifacts}"
}

artifacts=$(mktemp)
trap 'rm -f "${artifacts}"' EXIT
pr_head=
if ! find_artifacts; then
    echo "::warning::Could not look up the merged pull request's results; running every target."
    : > "${artifacts}"
fi
for input in "${SHARED_INPUTS[@]}"; do
    if [[ -s "${artifacts}" ]] && ! same_in_both "${input}"; then
        echo "${input} differs from the pull request; running every target."
        : > "${artifacts}"
    fi
done

reuse='[]'
while IFS= read -r target; do
    folder="${target}"
    [[ "${target}" == *.jmd ]] && folder=$(dirname "${target}")
    id=$(awk -v name="benchmark-${target//[\/.]/-}" '$1 == name && $2 > id { id = $2 } END { print id }' "${artifacts}")
    if [[ -n "${id}" ]] && same_in_both "${folder}"; then
        echo "Reusing the pull request's results for ${target}"
        reuse=$(jq -c --arg target "${target}" --argjson id "${id}" \
            '. + [{target: $target, artifact_id: $id}]' <<< "${reuse}")
    fi
done < <(jq -r '.[].target' <<< "${MATRIX}")

matrix=$(jq -c --argjson reuse "${reuse}" \
    '[.[] | select(.target as $t | $reuse | any(.target == $t) | not)]' <<< "${MATRIX}")
{
    echo "matrix=${matrix}"
    echo "has_changes=$(jq 'length > 0' <<< "${matrix}")"
    echo "reuse=${reuse}"
} >> "${GITHUB_OUTPUT}"
