using Printf: @sprintf

# Register family tags used by NonStiffODE suites when DiffEqDevTools is loaded in the
# calling module (required for DiffEqDevTools 3.6.3 before upstream tag_kind additions).
if isdefined(@__MODULE__, :DiffEqDevTools)
    DiffEqDevTools.tag_kind(::Val{:implicit_rk}) = :family
    DiffEqDevTools.tag_kind(::Val{:sdc}) = :family
end

function _table_error_estimate(wp, error_estimate)
    error_estimate !== nothing && return error_estimate
    if hasproperty(wp, :error_estimate)
        est = getproperty(wp, :error_estimate)
        est in propertynames(wp.errors) && return est
    end
    return :final
end

function usable_points(wp; error_estimate::Union{Nothing, Symbol} = nothing)
    est = _table_error_estimate(wp, error_estimate)
    errs = getproperty(wp.errors, est)
    return findall(eachindex(wp.times)) do i
        error = errs[i]
        return isfinite(error) && error >= 0 && isfinite(wp.times[i]) && wp.times[i] > 0
    end
end

function refinement_rate(steps, errors, error_floor)
    for i in (length(steps) - 2):-1:1
        h = steps[i:(i + 2)]
        e = errors[i:(i + 2)]
        all(x -> isfinite(x) && x > error_floor, e) || continue
        h[1] > 0 && 0 < h[2] <= 0.8 * h[1] && 0 < h[3] <= 0.8 * h[2] || continue
        log_steps, log_errors = log.(h), log.(e)
        slopes = diff(log_errors) ./ diff(log_steps)
        all(>(0), slopes) && abs(slopes[1] - slopes[2]) <= max(0.25, 0.15 * minimum(slopes)) || continue
        return @sprintf "%.2f" (last(log_errors) - first(log_errors)) / (last(log_steps) - first(log_steps))
    end
    return "—"
end

function _setup_value(setup, key)
    setup === nothing && return nothing
    if setup isa AbstractDict
        return haskey(setup, key) ? setup[key] : nothing
    end
    return hasproperty(setup, key) ? getproperty(setup, key) : nothing
end

function _effective_problem(wp, setup = nothing)
    prob = wp.prob
    prob isa AbstractArray || return prob
    choice = something(_setup_value(setup, :prob_choice), 1)
    return prob[choice]
end

function measured_order(
        wp, points, error_floor, prob = _effective_problem(wp);
        adaptive = :adaptive in wp.tags,
        error_estimate::Union{Nothing, Symbol} = nothing,
    )
    (adaptive || isnothing(wp.dts)) && return "—"
    est = _table_error_estimate(wp, error_estimate)
    errs = getproperty(wp.errors, est)
    interval = last(prob.tspan) - first(prob.tspan)
    errors = fill(NaN, length(wp.dts))
    for i in points
        ratio = interval / wp.dts[i]
        nearest = round(ratio)
        expected = isapprox(ratio, nearest; atol = 4eps(ratio), rtol = 0) ?
            Int(nearest) : ceil(Int, ratio)
        stats = wp.stats[i]
        if !isnothing(stats) && stats.naccept == expected && stats.nreject == 0
            errors[i] = errs[i]
        end
    end
    return refinement_rate(wp.dts, errors, error_floor)
end

function adaptive_step_rate(
        wp, points, error_floor, prob = _effective_problem(wp);
        adaptive = :adaptive in wp.tags,
        error_estimate::Union{Nothing, Symbol} = nothing,
    )
    adaptive || return "—"
    :accepted_steps_unavailable in wp.tags && return "—"
    est = _table_error_estimate(wp, error_estimate)
    errs = getproperty(wp.errors, est)
    interval = last(prob.tspan) - first(prob.tspan)
    steps = fill(NaN, wp.N)
    for i in points
        stats = wp.stats[i]
        isnothing(stats) && continue
        stats.naccept > 0 || continue
        steps[i] = interval / stats.naccept
    end
    return refinement_rate(steps, errs, error_floor)
end

function _work_setup(wps, setups, index)
    source = setups
    if source === nothing && hasproperty(wps, :setups)
        source = wps.setups
    end
    source isa AbstractVector && length(source) >= index || return nothing
    return source[index]
end

"""
    work_table_markdown(wps, error_floor; orders = Dict(), setups = nothing, error_estimate = nothing)

Render work-precision measurements as a Markdown table. `orders` overrides measured
fixed-step orders by series name. `error_estimate` selects the error field (defaulting
to `wp.error_estimate` when available, otherwise `:final`). Array-valued problems use the
corresponding setup's `:prob_choice`, defaulting to the first problem as `WorkPrecisionSet`
does. Tag a setup with `:accepted_steps_unavailable` when its solver wrapper does not report
accepted-step counts, and `:rhs_calls_unavailable` when RHS counts are unavailable/SIMD.
"""
function work_table_markdown(
        wps, error_floor;
        orders = Dict{String, String}(),
        setups = nothing,
        error_estimate::Union{Nothing, Symbol} = nothing,
    )
    io = IOBuffer()
    println(io, "| Algorithm | Tags | Usable points | Observed order | Adaptive-step rate | Best error | Time (s) | RHS calls | Accepted steps |")
    println(io, "|:--|:--|--:|--:|--:|--:|--:|--:|--:|")
    entries = wps isa AbstractVector ? wps : wps[:]
    for (index, wp) in enumerate(entries)
        setup = _work_setup(wps, setups, index)
        prob = _effective_problem(wp, setup)
        adaptive = something(_setup_value(setup, :adaptive), :adaptive in wp.tags)
        est = _table_error_estimate(wp, error_estimate)
        errs = getproperty(wp.errors, est)
        points = usable_points(wp; error_estimate = est)
        tags = join(wp.tags, ", ")
        order = get(() -> measured_order(wp, points, error_floor, prob; adaptive, error_estimate = est), orders, wp.name)
        rate = adaptive_step_rate(wp, points, error_floor, prob; adaptive, error_estimate = est)
        if isempty(points)
            println(io, "| $(wp.name) | $tags | 0/$(wp.N) | $order | $rate | — | — | — | — |")
            continue
        end
        i = points[argmin(errs[points])]
        stats = wp.stats[i]
        rhs_calls = isnothing(stats) || wp.name == "PDIRK44" || :rhs_calls_unavailable in wp.tags ? "—" :
            iszero(stats.nf + stats.nf2) ? "—" : string(stats.nf + stats.nf2)
        accepted = isnothing(stats) || :accepted_steps_unavailable in wp.tags ? "—" : string(stats.naccept)
        best_err = iszero(errs[i]) ? "0" : @sprintf("%.3g", errs[i])
        println(
            io,
            "| $(wp.name) | $tags | $(length(points))/$(wp.N) | $order | $rate | ",
            best_err, " | ", @sprintf("%.3g | ", wp.times[i]),
            rhs_calls, " | ", accepted, " |",
        )
    end
    return String(take!(io))
end

struct MarkdownSource
    source::String
end

Base.show(io::IO, ::MIME"text/markdown", markdown::MarkdownSource) = print(io, markdown.source)

# `Markdown.parse` would turn underscores in solver tags into emphasis.
display_markdown(source) = display("text/markdown", MarkdownSource(source))

function print_work_table(wps, error_floor; kwargs...)
    return display_markdown(work_table_markdown(wps, error_floor; kwargs...))
end

function assert_unique_work_table_identities(wps)
    entries = wps isa AbstractVector ? wps : wps[:]
    for i in eachindex(entries), j in 1:(i - 1)
        duplicate = isequal(entries[i].name, entries[j].name) &&
            isequal(entries[i].tags, entries[j].tags)
        @assert !duplicate "duplicate (Algorithm, Tags) pair in work-table rows $j and $i ($(entries[i].name))"
    end
    return nothing
end

function _resolve_symbol(mod::Module, sym::Symbol)
    return isdefined(mod, sym) ? getfield(mod, sym) : nothing
end

function _push_solver_setup!(
        setups, mod::Module, sym::Symbol, exclude_set::Set{Symbol},
        tags::Vector{Symbol}; args = (), kwargs = NamedTuple(),
        name = nothing, prob_choice = nothing, auto_tags = nothing,
    )
    sym in exclude_set && return setups
    ctor = _resolve_symbol(mod, sym)
    ctor === nothing && return setups
    alg = ctor(args...; kwargs...)
    entry = Dict{Symbol, Any}(:alg => alg, :tags => copy(tags))
    name !== nothing && (entry[:name] = name)
    prob_choice !== nothing && (entry[:prob_choice] = prob_choice)
    auto_tags !== nothing && (entry[:auto_tags] = auto_tags)
    push!(setups, entry)
    return setups
end

function _push_extrapolation_setups!(setups, mod, exclude_set, tags; prob_choice, tuning, tolerances)
    deuflhard = :ExtrapolationMidpointDeuflhard
    hairer_wanner = :ExtrapolationMidpointHairerWanner
    variants = (
        (:AitkenNeville, "Aitken-Neville threaded", true, nothing, 1, 4, 9),
        (deuflhard, "Deuflhard threaded", true, :harmonic, 1, 4, 9),
        (hairer_wanner, "Hairer-Wanner threaded harmonic", true, :harmonic, 2, 4, 11),
    )
    if tuning
        tags = [tags..., :extrapolation_tuning]
        variants = (
            variants...,
            (deuflhard, "Deuflhard serial (initial order 9)", false, :harmonic, 1, 9, 9),
            (hairer_wanner, "Hairer-Wanner serial harmonic", false, :harmonic, 2, 4, 11),
            (hairer_wanner, "Hairer-Wanner threaded Romberg", true, :romberg, 2, 4, 11),
            (hairer_wanner, "Hairer-Wanner threaded Bulirsch", true, :bulirsch, 2, 4, 11),
            (hairer_wanner, "Hairer-Wanner threaded (orders 2/10/11)", true, :harmonic, 2, 10, 11),
            (hairer_wanner, "Hairer-Wanner threaded (orders 5/10/11)", true, :harmonic, 5, 10, 11),
            (hairer_wanner, "Hairer-Wanner threaded (orders 2/10/15)", true, :harmonic, 2, 10, 15),
            (hairer_wanner, "Hairer-Wanner threaded (orders 5/6/7)", true, :harmonic, 5, 6, 7),
        )
    end
    first_setup = length(setups) + 1
    for (solver, label, threading, sequence, min_order, init_order, max_order) in variants
        kwargs = (; threading, min_order, init_order, max_order)
        sequence === nothing || (kwargs = (; kwargs..., sequence))
        _push_solver_setup!(setups, mod, solver, exclude_set, tags; kwargs, prob_choice, name = tuning ? label : nothing)
    end
    if tuning && tolerances !== nothing
        for i in first_setup:length(setups)
            setups[i][:abstols] = tolerances.abstols
            setups[i][:reltols] = tolerances.reltols
        end
    end
    return setups
end

"""
    nonstiff_ode_setups(mod::Module = Main; ...) -> Vector{Dict{Symbol, Any}}

Build the canonical Non-Stiff ODE solver suite from the solver constructors currently
loaded in `mod`, attaching family, provider, role, and variant tags for `autoplot` and
work-precision tables. Set `include_extrapolation_tuning = true` to compare midpoint
extrapolation threading, subdivision sequences, and orders. Pass a named tuple
`extrapolation_tolerances = (; abstols, reltols)` to set a tolerance grid for that comparison.
"""
function nonstiff_ode_setups(
        mod::Module = Main;
        prob_choice = nothing,
        static_prob_choice = nothing,
        dense::Bool = false,
        low_order::Bool = true,
        high_order::Bool = true,
        include_adams::Bool = !dense,
        include_extrapolation::Bool = !dense,
        include_extrapolation_tuning::Bool = false,
        extrapolation_tolerances = nothing,
        include_irkgl::Bool = true,
        include_simd::Bool = false,
        include_external::Bool = !dense,
        include_sdc::Bool = false,
        exclude = Symbol[],
        extra = Dict{Symbol, Any}[],
    )
    exclude_set = Set{Symbol}(exclude)
    setups = Dict{Symbol, Any}[]

    rk_tags = [:ordinarydiffeq, :explicit_rk, :nonstiff]
    rk_ref_tags = [rk_tags..., :reference]
    adams_tags = [:ordinarydiffeq, :adams, :multistep, :nonstiff]
    extrap_tags = [:ordinarydiffeq, :extrapolation, :nonstiff]
    irkgl_tags = [:irkgl, :implicit_rk, :nonstiff]
    irkgl_simd_tags = [irkgl_tags..., :simd, :rhs_calls_unavailable]
    simd_rk_tags = [:ordinarydiffeq, :simd_rk, :explicit_rk, :nonstiff, :rhs_calls_unavailable]

    if low_order
        _push_solver_setup!(setups, mod, :DP5, exclude_set, rk_ref_tags; prob_choice)
        _push_solver_setup!(setups, mod, :Tsit5, exclude_set, rk_ref_tags; prob_choice)
        _push_solver_setup!(setups, mod, :BS5, exclude_set, rk_tags; prob_choice)
        _push_solver_setup!(setups, mod, :Vern6, exclude_set, rk_ref_tags; prob_choice)
        if include_external
            _push_solver_setup!(
                setups, mod, :dopri5, exclude_set,
                [:odeinterface, :explicit_rk, :nonstiff]; prob_choice,
            )
            sundials_mod = _resolve_symbol(mod, :Sundials)
            if sundials_mod !== nothing && :ARKODE ∉ exclude_set
                _push_solver_setup!(
                    setups, mod, :ARKODE, exclude_set,
                    [:sundials, :explicit_rk, :nonstiff];
                    args = (sundials_mod.Explicit(),),
                    kwargs = (etable = sundials_mod.DORMAND_PRINCE_7_4_5,),
                    name = "ARKODE DP5",
                    prob_choice,
                )
            end
        end
    end

    if high_order
        _push_solver_setup!(setups, mod, :DP8, exclude_set, rk_tags; prob_choice)
        _push_solver_setup!(setups, mod, :Vern7, exclude_set, rk_ref_tags; prob_choice)
        _push_solver_setup!(setups, mod, :Vern8, exclude_set, rk_tags; prob_choice)
        _push_solver_setup!(setups, mod, :Vern9, exclude_set, rk_ref_tags; prob_choice)
        if include_external
            _push_solver_setup!(
                setups, mod, :dop853, exclude_set,
                [:odeinterface, :explicit_rk, :nonstiff]; prob_choice,
            )
            sundials_mod = _resolve_symbol(mod, :Sundials)
            if sundials_mod !== nothing && :ARKODE ∉ exclude_set
                _push_solver_setup!(
                    setups, mod, :ARKODE, exclude_set,
                    [:sundials, :explicit_rk, :nonstiff];
                    args = (sundials_mod.Explicit(),),
                    kwargs = (order = 6,),
                    name = "ARKODE order 6",
                    prob_choice,
                )
            end
        end
    end

    if include_adams
        _push_solver_setup!(setups, mod, :VCABM, exclude_set, adams_tags; prob_choice)
        if include_external
            _push_solver_setup!(
                setups, mod, :CVODE_Adams, exclude_set,
                [:sundials, :adams, :multistep, :nonstiff]; prob_choice,
            )
            _push_solver_setup!(
                setups, mod, :lsoda, exclude_set,
                [:lsoda, :multistep, :nonstiff]; prob_choice,
            )
            _push_solver_setup!(
                setups, mod, :ddeabm, exclude_set,
                [:odeinterface, :adams, :multistep, :nonstiff, :accepted_steps_unavailable];
                prob_choice,
            )
        end
    end

    if include_extrapolation
        _push_extrapolation_setups!(
            setups, mod, exclude_set, extrap_tags;
            prob_choice, tuning = include_extrapolation_tuning, tolerances = extrapolation_tolerances,
        )
        if include_external
            _push_solver_setup!(
                setups, mod, :odex, exclude_set,
                [:odeinterface, :extrapolation, :nonstiff]; prob_choice,
            )
        end
    end

    if include_irkgl
        _push_solver_setup!(
            setups, mod, :IRKGL16, exclude_set, irkgl_tags;
            kwargs = (simd = false,), name = "IRKGL16", prob_choice,
        )
        _push_solver_setup!(
            setups, mod, :IRKGL16, exclude_set, irkgl_simd_tags;
            kwargs = (simd = true,), name = "IRKGL16 SIMD", prob_choice,
        )
    end

    if include_sdc && :SDC ∉ exclude_set
        sweeper_mod = _resolve_symbol(mod, :SDCSweeper)
        if sweeper_mod !== nothing
            _push_solver_setup!(
                setups, mod, :SDC, exclude_set,
                [:order_5, :adaptive, :explicit, :ordinarydiffeq, :sdc, :split, :nonstiff];
                kwargs = (sweeper = sweeper_mod.FE, num_nodes = 4, num_sweeps = 4),
                name = "SDC-FE (4 nodes, 4 sweeps)",
                prob_choice,
                auto_tags = false,
            )
            _push_solver_setup!(
                setups, mod, :SDC, exclude_set,
                [:order_7, :adaptive, :explicit, :ordinarydiffeq, :sdc, :split, :nonstiff];
                kwargs = (sweeper = sweeper_mod.FE, num_nodes = 4, num_sweeps = 7),
                name = "SDC-FE (4 nodes, 7 sweeps)",
                prob_choice,
                auto_tags = false,
            )
        end
    end

    if static_prob_choice !== nothing
        if low_order
            _push_solver_setup!(
                setups, mod, :Tsit5, exclude_set, [rk_tags..., :static];
                name = "Tsit5 Static", prob_choice = static_prob_choice,
            )
            _push_solver_setup!(
                setups, mod, :Vern6, exclude_set, [rk_tags..., :static];
                name = "Vern6 Static", prob_choice = static_prob_choice,
            )
        end
        if high_order
            _push_solver_setup!(
                setups, mod, :Vern7, exclude_set, [rk_tags..., :static];
                name = "Vern7 Static", prob_choice = static_prob_choice,
            )
            _push_solver_setup!(
                setups, mod, :Vern8, exclude_set, [rk_tags..., :static];
                name = "Vern8 Static", prob_choice = static_prob_choice,
            )
            _push_solver_setup!(
                setups, mod, :Vern9, exclude_set, [rk_tags..., :static];
                name = "Vern9 Static", prob_choice = static_prob_choice,
            )
        end
        if include_adams
            _push_solver_setup!(
                setups, mod, :VCABM, exclude_set, [adams_tags..., :static];
                name = "VCABM Static", prob_choice = static_prob_choice,
            )
        end
        if include_simd && !dense
            for sym in (:MER5v2, :MER6v2, :RK6v4)
                _push_solver_setup!(
                    setups, mod, sym, exclude_set, [simd_rk_tags..., :static];
                    name = "$(sym) Static", prob_choice = static_prob_choice,
                )
            end
        end
    end

    for entry in extra
        push!(setups, entry)
    end
    return setups
end

function _format_family_heading(tag::Symbol)
    labels = Dict{Symbol, String}(
        :explicit_rk => "Explicit Runge-Kutta",
        :implicit_rk => "Implicit Runge-Kutta",
        :adams => "Adams-Bashforth-Moulton",
        :multistep => "Multistep",
        :extrapolation => "Extrapolation",
        :sdc => "Spectral Deferred Correction",
        :rosenbrock => "Rosenbrock",
        :sdirk => "SDIRK",
        :esdirk => "ESDIRK",
        :firk => "FIRK",
        :bdf => "BDF",
        :exponential => "Exponential",
        :imex => "IMEX",
        :low_storage_rk => "Low-Storage Runge-Kutta",
        :ssprk => "SSPRK",
        :symplectic => "Symplectic",
        :stabilized_rk => "Stabilized Runge-Kutta",
    )
    return get(labels, tag, replace(titlecase(string(tag)), "_" => " "))
end

"""
    render_workprecision_suite(wp_set, error_floor; families = nothing,
        reference_tags = [:reference], best_n = 2, plot_fn = nothing,
        plot_kwargs = NamedTuple(), show_all_table = true, show_family_tables = true)

Render the `autoplot` cross-family comparison (`best_of_families`), each auto-detected
within-family view, and the full summary table from a single `WorkPrecisionSet`.
"""
function render_workprecision_suite(
        wp_set, error_floor;
        families = nothing,
        reference_tags = [:reference],
        best_n::Int = 2,
        plot_fn = nothing,
        plot_kwargs = NamedTuple(),
        show_all_table::Bool = true,
        show_family_tables::Bool = true,
    )
    assert_unique_work_table_identities(wp_set)
    devtools = parentmodule(typeof(wp_set))
    views = devtools.autoplot(wp_set; families, reference_tags, best_n)

    if haskey(views, "best_of_families")
        best_wp = views["best_of_families"]
        display_markdown("### Best of Families")
        print_work_table(best_wp, error_floor)
        plot_fn !== nothing && plot_fn(best_wp; plot_kwargs...)
    end

    family_keys = sort!(filter(k -> startswith(k, "family_"), collect(keys(views))))
    for key in family_keys
        family_wp = views[key]
        tag = Symbol(key[8:end])
        display_markdown("### Family: $(_format_family_heading(tag))")
        show_family_tables && print_work_table(family_wp, error_floor)
        plot_fn !== nothing && plot_fn(family_wp; plot_kwargs...)
    end

    if any(wp -> :extrapolation_tuning in wp.tags, wp_set[:])
        tuning_wp = devtools.filter_by_tags(wp_set, :extrapolation_tuning)
        views["extrapolation_tuning"] = tuning_wp
        display_markdown("### Extrapolation Tuning")
        show_family_tables && print_work_table(tuning_wp, error_floor)
        plot_fn !== nothing && plot_fn(tuning_wp; plot_kwargs...)
    end

    if show_all_table && haskey(views, "all")
        display_markdown("### All Methods")
        print_work_table(views["all"], error_floor)
    end

    return views
end

function assert_work_table_markdown_fixture()
    prob = (tspan = (0.0, 1.0),)
    fixtures = (
        (name = "PDIRK44", calls = 1384, steps = 32, rhs = "—", accepted = "32", tags = ()),
        (name = "KuttaPRK2p5", calls = 0, steps = 128, rhs = "—", accepted = "128", tags = ()),
        (name = "Tsit5", calls = 441, steps = 73, rhs = "441", accepted = "73", tags = ()),
        (name = "lsoda", calls = nothing, steps = nothing, rhs = "—", accepted = "—", tags = [:adaptive]),
        (
            name = "UnavailableSteps", calls = 210, steps = 0, rhs = "210", accepted = "—",
            tags = [:adaptive, :accepted_steps_unavailable],
        ),
        (
            name = "MeasuredZero", calls = 210, steps = 0, rhs = "210", accepted = "0",
            tags = [:adaptive],
        ),
        (
            name = "UnavailableRHS", calls = 2007, steps = 167, rhs = "—", accepted = "167",
            tags = [:adaptive, :rhs_calls_unavailable],
        ),
    )
    wps = map(fixtures) do fixture
        stats = isnothing(fixture.calls) ? nothing :
            (nf = fixture.calls, nf2 = 0, naccept = fixture.steps)
        return (
            name = fixture.name, prob, times = [1.0], errors = (final = [0.01],),
            tags = fixture.tags, dts = nothing, N = 1, stats = [stats],
        )
    end
    rows = split(chomp(work_table_markdown(collect(wps), 0.0)), '\n')[3:end]
    @assert length(rows) == length(fixtures)
    for (row, fixture) in zip(rows, fixtures)
        columns = strip.(split(row, '|'; keepempty = false))
        @assert columns[1] == fixture.name
        rhs, accepted = columns[8:9]
        @assert rhs == fixture.rhs "$(fixture.name) RHS calls should be $(fixture.rhs), got $rhs"
        @assert accepted == fixture.accepted "$(fixture.name) accepted steps should be $(fixture.accepted), got $accepted"
    end
    for expected in (
            "| Tsit5 |  | 1/1 | — | — | 0.01 | 1 | 441 | 73 |",
            "| UnavailableRHS | adaptive, rhs_calls_unavailable | 1/1 | — | — | 0.01 | 1 | — | 167 |",
        )
        @assert expected in rows "missing fixture row: $expected"
    end
    lsoda = only(row for row in rows if startswith(row, "| lsoda |"))
    lsoda_columns = strip.(split(lsoda, '|'; keepempty = false))
    @assert lsoda_columns[5] == "—" "lsoda adaptive-step rate should be —, got $(lsoda_columns[5])"

    # Exact zero-error points remain usable and display "0" without breaking rate checks.
    zero_wp = (
        name = "ExactEndpoint", prob, times = [1.0, 2.0],
        errors = (final = [0.01, 0.0],), tags = [:adaptive], dts = nothing, N = 2,
        stats = [(nf = 10, nf2 = 0, naccept = 3), (nf = 23, nf2 = 0, naccept = 5)],
    )
    zero_row = only(split(chomp(work_table_markdown([zero_wp], 1.0e-12)), '\n')[3:end])
    @assert zero_row == "| ExactEndpoint | adaptive | 2/2 | — | — | 0 | 2 | 23 | 5 |" "unexpected zero-error row: $zero_row"

    array_probs = [(tspan = (0.0, 2.0),), (tspan = (0.0, 8.0),)]
    dts = [0.5, 0.25, 0.125]
    errors = [0.08, 0.04, 0.02]
    function fixed_array_wp(name, choice)
        interval = last(array_probs[choice].tspan) - first(array_probs[choice].tspan)
        stats = map(dts) do dt
            return (nf = 1, nf2 = 0, naccept = round(Int, interval / dt), nreject = 0)
        end
        return (
            name, prob = array_probs, times = ones(3), errors = (final = copy(errors),),
            tags = [:fixed_step], dts, N = 3, stats,
        )
    end
    function adaptive_array_wp(name)
        stats = map((20, 40, 80)) do naccept
            return (nf = naccept, nf2 = 0, naccept, nreject = 0)
        end
        return (
            name, prob = array_probs, times = ones(3), errors = (final = copy(errors),),
            tags = [:adaptive], dts = nothing, N = 3, stats,
        )
    end
    array_wps = [
        fixed_array_wp("ArrayFixedDefault", 1), fixed_array_wp("ArrayFixedExplicit", 2),
        adaptive_array_wp("ArrayAdaptiveDefault"), adaptive_array_wp("ArrayAdaptiveExplicit"),
    ]
    array_setups = [Dict{Symbol, Any}(), Dict(:prob_choice => 2), Dict{Symbol, Any}(), Dict(:prob_choice => 2)]
    array_rows = split(
        chomp(work_table_markdown(array_wps, 0.0; setups = array_setups)), '\n'
    )[3:end]
    @assert length(array_rows) == length(array_wps)
    @assert _effective_problem(array_wps[1], array_setups[1]).tspan == (0.0, 2.0)
    @assert _effective_problem(array_wps[2], array_setups[2]).tspan == (0.0, 8.0)
    for (row, order, rate) in zip(array_rows, ("1.00", "1.00", "—", "—"), ("—", "—", "1.00", "1.00"))
        columns = strip.(split(row, '|'; keepempty = false))
        @assert columns[4] == order "array-problem order should be $order, got $(columns[4])"
        @assert columns[5] == rate "array-problem adaptive rate should be $rate, got $(columns[5])"
    end
    return nothing
end
