#!/bin/bash
# Shared helper: read runner configuration for a benchmark target.
# Usage: source this file, then call get_benchmark_config <target>
# Returns: "runner_json|timeout|julia_version|threads"
#   e.g. '["self-hosted", "benchmark"]|12000|1.10|32'

# Read a top-level key from a TOML file (stops at the first [table] header).
read_toml_key() {
    local file="$1" key="$2"
    if [[ ! -f "${file}" ]]; then
        return
    fi
    awk -v key="${key}" '
        /^[[:space:]]*\[/ { exit }
        {
            eq = index($0, "=")
            if (eq == 0) next
            k = substr($0, 1, eq - 1)
            gsub(/^[[:space:]]+|[[:space:]]+$/, "", k)
            if (k == key) {
                v = substr($0, eq + 1)
                sub(/^[[:space:]]+/, "", v)
                print v
                exit
            }
        }
    ' "${file}" 2>/dev/null || true
}

# Read a key from a named [table] section of a TOML file.
read_toml_table_key() {
    local file="$1" table="$2" key="$3"
    if [[ ! -f "${file}" ]]; then
        return
    fi
    awk -v table="${table}" -v key="${key}" '
        /^[[:space:]]*\[/ {
            header = $0
            sub(/^[[:space:]]*\[[[:space:]]*/, "", header)
            sub(/[[:space:]]*\][[:space:]]*(#.*)?$/, "", header)
            in_table = (header == table)
            next
        }
        !in_table { next }
        {
            eq = index($0, "=")
            if (eq == 0) next
            k = substr($0, 1, eq - 1)
            gsub(/^[[:space:]]+|[[:space:]]+$/, "", k)
            if (k == key) {
                v = substr($0, eq + 1)
                sub(/^[[:space:]]+/, "", v)
                print v
                exit
            }
        }
    ' "${file}" 2>/dev/null || true
}

# Minimum Julia version — clamp to LTS so old Manifests don't pull ancient versions
JULIA_LTS="1.10"

# Compare two major.minor version strings. Returns 0 if $1 < $2.
version_lt() {
    local major1 minor1 major2 minor2
    major1=$(echo "$1" | cut -d. -f1)
    minor1=$(echo "$1" | cut -d. -f2)
    major2=$(echo "$2" | cut -d. -f1)
    minor2=$(echo "$2" | cut -d. -f2)
    if [[ "${major1}" -lt "${major2}" ]]; then
        return 0
    elif [[ "${major1}" -eq "${major2}" && "${minor1}" -lt "${minor2}" ]]; then
        return 0
    fi
    return 1
}

# Extract Julia minor version (e.g. "1.10") from a Manifest.toml's julia_version field.
# Clamps to LTS as a minimum — old Manifests (1.8, 1.9) will use LTS instead.
get_julia_version() {
    local bench_dir="$1"
    local manifest="${bench_dir}/Manifest.toml"
    local raw
    raw=$(read_toml_key "${manifest}" "julia_version")
    if [[ -n "${raw}" ]]; then
        local version
        version=$(echo "${raw}" | tr -d '"' | cut -d. -f1,2)
        # Clamp to LTS minimum
        if version_lt "${version}" "${JULIA_LTS}"; then
            echo "${JULIA_LTS}"
        else
            echo "${version}"
        fi
    fi
}

# Succeed if a benchmark directory runs one job per .jmd file
is_split_benchmark() {
    local split
    split=$(read_toml_key "$1/benchmark_config.toml" "split")
    if [[ -z "${split}" ]]; then
        split=$(read_toml_key ".github/benchmark_defaults.toml" "split")
    fi
    split=${split%%#*}
    [[ "${split//[[:space:]]/}" == true ]]
}

# Get full config for a benchmark target (file or directory)
get_benchmark_config() {
    local target="$1"
    local bench_dir bench_name

    if [[ -d "${target}" ]]; then
        bench_dir="${target%/}"
    else
        bench_dir="$(dirname "${target}")"
    fi
    bench_name="$(basename "${bench_dir}")"

    local runner timeout julia_version threads
    local config_file="${bench_dir}/benchmark_config.toml"
    local defaults_file=".github/benchmark_defaults.toml"

    runner=$(read_toml_key "${config_file}" "runner")
    if [[ -z "${runner}" ]]; then
        runner=$(read_toml_key "${defaults_file}" "runner")
    fi
    if [[ -z "${runner}" ]]; then
        runner='["self-hosted", "benchmark"]'
    fi

    timeout=$(read_toml_key "${config_file}" "timeout")
    if [[ -z "${timeout}" ]]; then
        timeout=$(read_toml_key "${defaults_file}" "timeout")
    fi
    if [[ -z "${timeout}" ]]; then
        timeout="12000"
    fi

    threads=$(read_toml_key "${config_file}" "threads")
    if [[ -z "${threads}" ]]; then
        threads=$(read_toml_table_key "${defaults_file}" "threads_overrides" "${bench_name}")
    fi
    if [[ -z "${threads}" ]]; then
        threads=$(read_toml_key "${defaults_file}" "threads")
    fi
    threads=${threads%%#*}
    threads=${threads//[[:space:]]/}
    if [[ -z "${threads}" ]]; then
        threads="32"
    fi
    if [[ ! "${threads}" =~ ^[1-9][0-9]*$ ]]; then
        echo "Invalid threads setting '${threads}' for ${bench_dir}; expected a positive integer." >&2
        return 1
    fi

    julia_version=$(get_julia_version "${bench_dir}")
    if [[ -z "${julia_version}" ]]; then
        julia_version="1.10"
    fi

    echo "${runner}|${timeout}|${julia_version}|${threads}"
}

# Backwards-compatible alias
get_runner_config() {
    local config
    config=$(get_benchmark_config "$1")
    # Return just runner|timeout for existing callers
    echo "${config}" | cut -d'|' -f1-2
}
