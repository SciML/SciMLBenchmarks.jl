#!/bin/bash
set -euo pipefail

# Publish the results that split-merged-results.sh selected in REUSE.

script_dir=$(cd "$(dirname "$0")" && pwd)
output_dir=$(mktemp -d)
trap 'rm -rf "${output_dir}"' EXIT
while IFS= read -r id; do
    gh api "repos/${GITHUB_REPOSITORY}/actions/artifacts/${id}/zip" > "${output_dir}/artifact.zip"
    unzip -qo "${output_dir}/artifact.zip" -d "${output_dir}/results"
done < <(jq -r '.[].artifact_id' <<< "${REUSE}")
cd "${output_dir}/results"
"${script_dir}/publish_benchmark_output.sh"
