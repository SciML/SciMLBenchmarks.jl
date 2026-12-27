#!/bin/bash
set -euo pipefail

# Report whether this runner keeps its Julia depot between jobs, which makes a
# GitHub Actions cache of that depot redundant. Run before any step uses Julia.
depot="${JULIA_DEPOT_PATH:-${HOME}/.julia}"
depot="${depot%%:*}"

if [[ -d "${depot}/compiled" ]]; then
    persistent=true
else
    persistent=false
fi
echo "persistent=${persistent}" >> "${GITHUB_OUTPUT}"
