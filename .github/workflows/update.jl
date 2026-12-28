using Dates, Pkg

include("update_helpers.jl")
using .WeeklyUpdateHelpers

repo = normpath(joinpath(@__DIR__, "..", ".."))
benchpath = joinpath(repo, "benchmarks")
today_utc = Date(now(UTC))
all_dirs = sort!(filter(d -> isdir(joinpath(benchpath, d)), readdir(benchpath)))
dir = WeeklyUpdateHelpers.select_update_directory(
    all_dirs, get(ENV, "BENCHMARK_DIRECTORY", ""), today_utc
)
@info "Refreshing one benchmark directory this run" dir of = length(all_dirs)

# Only reuse branches in this repository. A fork can have the same branch name.
branches = readlines(`gh pr list --state open --limit 100 --json headRefName,isCrossRepository
    --jq '.[] | select(.isCrossRepository == false) | .headRefName'`)
existing = WeeklyUpdateHelpers.find_update_branch(branches, dir)
branch = if isnothing(existing)
    WeeklyUpdateHelpers.update_branch_name(dir, string(today_utc), ENV["GITHUB_RUN_ID"])
else
    existing
end

mktempdir() do scratch
    worktree = joinpath(scratch, "repo")
    try
        WeeklyUpdateHelpers.add_update_worktree(
            repo, worktree, branch; remote_branch = !isnothing(existing)
        )
        path = joinpath("benchmarks", dir)
        Pkg.activate(joinpath(worktree, path)) do
            Pkg.update()
            Pkg.precompile(; strict = true)
        end
        if WeeklyUpdateHelpers.has_changes(worktree, path)
            run(WeeklyUpdateHelpers.git_cmd(worktree, "add", "-A", "--", path))
            run(WeeklyUpdateHelpers.git_cmd(worktree, "commit", "-m", "Update $dir on $today_utc"))
        end

        # Removing the worktree leaves the local branch for the authenticated push.
        open(ENV["GITHUB_OUTPUT"], "a") do io
            WeeklyUpdateHelpers.write_update_outputs(
                io, repo, branch, dir; existing = !isnothing(existing)
            )
        end
    finally
        isdir(worktree) && run(
            WeeklyUpdateHelpers.git_cmd(repo, "worktree", "remove", "--force", worktree)
        )
    end
end
