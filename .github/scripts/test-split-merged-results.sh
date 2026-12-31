#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TEST_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/split-merged-results.XXXXXX")
trap 'rm -rf "${TEST_ROOT}"' EXIT
repo="${TEST_ROOT}/repo"
mkdir -p "${repo}/benchmarks/Alpha" "${repo}/benchmarks/Beta" "${repo}/src" "${TEST_ROOT}/bin"
cd "${repo}"
git init -q -b master
git config user.name "Split Test"
git config user.email "split-test@example.com"
commit() { git add -A; git commit -qm "$1"; git rev-parse HEAD; }

echo base > benchmarks/Alpha/first.jmd
echo base > benchmarks/Beta/page.jmd
echo base > src/build.jl
commit base > /dev/null
git switch -qc pr
echo new > benchmarks/Alpha/first.jmd
echo new > benchmarks/Alpha/second.jmd
echo new > benchmarks/Beta/page.jmd
PR_HEAD=$(commit "pull request")
git switch -q master
git merge -q --squash pr
MERGED=$(commit "squash merge")
echo later > benchmarks/Beta/page.jmd
BETA_CHANGED=$(commit "merge that also picked up a Beta change")
echo later > src/build.jl
SRC_CHANGED=$(commit "merge with another harness")
git remote add origin "${repo}"

# Alpha/first has two attempts, Alpha/second failed, so it has no artifact.
cat > "${TEST_ROOT}/bin/gh" <<'GH'
#!/bin/bash
[[ -z "${GH_FAILS:-}" ]] || exit 1
case "$*" in
    *"/commits/${GITHUB_SHA}/pulls"*) echo "${PR_HEAD}" ;;
    *"head_sha=${PR_HEAD}"*) echo 7 ;;
    *"/runs/7/artifacts"*)
        echo "benchmark-benchmarks-Alpha-first-jmd 11"
        echo "benchmark-benchmarks-Alpha-first-jmd 12"
        echo "benchmark-benchmarks-Beta-page-jmd 13" ;;
    *) exit 1 ;;
esac
GH
chmod +x "${TEST_ROOT}/bin/gh"
export PR_HEAD PATH="${TEST_ROOT}/bin:${PATH}" GITHUB_REPOSITORY=SciML/Test
export MATRIX='[{"target":"benchmarks/Alpha/first.jmd","timeout":5},{"target":"benchmarks/Alpha/second.jmd","timeout":5},{"target":"benchmarks/Beta/page.jmd","timeout":5}]'

check() {
    local name="$1" sha="$2" run="$3" reuse="$4" got
    : > "${TEST_ROOT}/output"
    GITHUB_SHA="${sha}" GITHUB_OUTPUT="${TEST_ROOT}/output" "${SCRIPT_DIR}/split-merged-results.sh"
    got="$(sed -n 's/^matrix=//p' "${TEST_ROOT}/output" | jq -c 'map(.target | sub("benchmarks/"; ""))')"
    got+=" $(sed -n 's/^reuse=//p' "${TEST_ROOT}/output" | jq -c 'map(.artifact_id)')"
    if [[ "${got}" != "${run} ${reuse}" ]]; then
        printf '%s: expected %s %s, got %s\n' "${name}" "${run}" "${reuse}" "${got}" >&2
        exit 1
    fi
}

ALL='["Alpha/first.jmd","Alpha/second.jmd","Beta/page.jmd"]'
check "identical folders" "${MERGED}" '["Alpha/second.jmd"]' '[12,13]'
check "changed folder runs again" "${BETA_CHANGED}" '["Alpha/second.jmd","Beta/page.jmd"]' '[12]'
check "changed harness runs everything" "${SRC_CHANGED}" "${ALL}" '[]'
PR_HEAD='' check "push without a pull request" "${MERGED}" "${ALL}" '[]'
GH_FAILS=1 check "failed lookup runs everything" "${MERGED}" "${ALL}" '[]'

export MATRIX='[{"target":"benchmarks/Alpha/first.jmd"}]'
check "nothing left to run" "${MERGED}" '[]' '[12]'
grep -Fxq 'has_changes=false' "${TEST_ROOT}/output"

echo "Merged results are reused only for identical benchmark inputs."
