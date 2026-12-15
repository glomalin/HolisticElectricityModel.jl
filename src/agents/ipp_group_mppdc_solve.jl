# The iteration that solves the IPP capacity expansion MPPDC (algorithm MPPDCMERTransStorage):
# McCormick bounds from the lower-level duals, the duality gap, saving results, and IIS
# reports when a solve fails. The models are built in ipp_group_mppdc_model.jl.
# The loop, solve_agent_problem_ipp_cap, comes first; its helpers follow in the order it calls them.

function solve_agent_problem_ipp_cap(
    ipp::IPPGroup,
    ipp_opts::IPPOptions{MPPDCMERTransStorage},
    p_star,
    model_data::HEMData,
    hem_opts::HEMOptions{WM},
    agent_store::AgentStore,
    w_iter,
    window_length,
    jump_model,
    export_file_path::AbstractString,
)
    regulator = get_agent(Regulator, agent_store)
    customers = get_agent(CustomerGroup, agent_store)
    der_aggregator = get_agent(DERAggregator, agent_store)
    green_developer = get_agent(GreenDeveloper, agent_store)
    settings = ipp_opts.mppdc

    reg_year, reg_year_index = get_reg_year(model_data)
    #### !!!! we also need to do delayed update for customers.total_pv_stor_capacity_my, but need to figure out all the if-else in customer_group !!!! ####
    # as long as the existing capacity for customers.total_pv_stor_capacity_my does not change from year to year for the simulation period this is fine (such as in this case).
    for (z,h) in model_data.index_z_h_map, m in (:BTMStorage, :BTMPV)
        update_total_capacity!(customers.total_der_capacity_my_delay_update, customers.x_DG_new, model_data, reg_year, z, h, m)
    end

    x_R_before = ParamArray(ipp.x_R_my)
    x_C_before = ParamArray(ipp.x_C_my)
    delta_t = model_data.delta_t.value

    iteration_year = model_data.index_y_fix.elements[w_iter]

    max_iter = settings.max_iter
    preferred_duality_gap = settings.preferred_duality_gap
    acceptable_duality_gap = settings.acceptable_duality_gap
    bound_adjust = settings.bound_adjust

    bound_size = settings.initial_bound_size
    lower_level_duality_gap = 1.0
    skip_lower = false
    WMDER_IPP = nothing
    upper_level_ever_solved = false
    lower_level_conflict_reported = false
    bounds_lower = nothing

    # The first lower-level solve uses the previous year's DER capacities; the upper level, and
    # any later lower-level solves, use the current year's.
    # TODO: Only update here on first year? Or find a better place to initialize?
    set_der_capacity_years!(
        ipp, customers, der_aggregator, model_data,
        der_aggregator.previous_year, customers.previous_year,
    )

    for iter in 1:max_iter
        @info "IPP Problem Iteration $(iteration_year) - $(iter)"
        @info "" bound_size lower_level_duality_gap skip_lower

        MPPDCMER_lower = nothing
        lower_years = nothing
        if !skip_lower
            lower_years = lower_level_years(ipp, model_data, window_length, customers, der_aggregator)
            MPPDCMER_lower, lower_solver = solve_lower_level!(
                jump_model, ipp, ipp_opts, model_data, delta_t, lower_years,
                customers, der_aggregator, green_developer,
            )
            log_balance_slack_use(MPPDCMER_lower, model_data, delta_t, "Lower level")
            if termination_status(MPPDCMER_lower) != OPTIMAL
                @warn "Lower-level problem for $(p_star) in $(iteration_year) terminated as " *
                      "$(termination_status(MPPDCMER_lower)) with every solver setting tried " *
                      "(primal status $(primal_status(MPPDCMER_lower)))."
                # The lower level dispatches fixed capacities. It should be feasible with lost load
                # and curtailment allowed (see solve_lower_level!); where they're set to `never`,
                # an IIS here can show a capacity shortfall or surplus. Computing an IIS can be
                # slow, so only the first failure for this IPP and year is reported.
                if !lower_level_conflict_reported &&
                   termination_status(MPPDCMER_lower) in (INFEASIBLE, INFEASIBLE_OR_UNBOUNDED)
                    lower_level_conflict_reported = true
                    report_conflict(
                        MPPDCMER_lower,
                        joinpath(export_file_path, "iis_ipp_lower_$(p_star)_$(iteration_year).txt"),
                        "the lower-level model for IPP $(p_star) in $(iteration_year)",
                    )
                end
            end
            if settings.check_lower_dual
                check_lower_level_dual(
                    MPPDCMER_lower, lower_solver, ipp, ipp_opts, model_data, delta_t, lower_years,
                    MPPDCMER_lower.ext[:balance_slacks], customers, der_aggregator, green_developer,
                )
            end
        end

        set_der_capacity_years!(
            ipp, customers, der_aggregator, model_data,
            der_aggregator.current_year, customers.current_year,
        )

        if !skip_lower && termination_status(MPPDCMER_lower) in (OPTIMAL, LOCALLY_SOLVED)
            # the lower level whose duals set this iteration's McCormick bounds
            bounds_lower = (model = MPPDCMER_lower, years = lower_years)
        end
        mcbnds = get_mccormick_bounds(
            MPPDCMER_lower, lower_years, ipp, p_star, model_data;
            bound_size = bound_size, skip_lower = skip_lower,
        )

        upper_slacks = upper_level_balance_slacks(
            settings, ipp, model_data, customers, der_aggregator, green_developer,
        )
        WMDER_IPP = ipp_cap_upper(
            mcbnds, upper_slacks, ipp, ipp_opts, p_star, model_data, delta_t,
            regulator, customers, der_aggregator, green_developer;
            max_build = settings.max_build,
        )
        optimize_mppdc_model!(WMDER_IPP, "MPPDC upper level", "optimize! MPPDC with transmission and storage")
        push!(jump_model, WMDER_IPP)

        if (termination_status(WMDER_IPP) != OPTIMAL) && (termination_status(WMDER_IPP) != LOCALLY_SOLVED)
            bound_size = min(bound_size * (1.0 + bound_adjust), settings.max_bound_size)
            @info("Upper-level problem terminated as $(termination_status(WMDER_IPP)) " *
                  "(primal status $(primal_status(WMDER_IPP))). Loosening McCormick bounds to $(bound_size).")
            skip_lower = true
            continue
        end
        upper_level_ever_solved = true
        log_balance_slack_use(WMDER_IPP, model_data, delta_t, "Upper level")

        lower_level_duality_gap = ipp_calc_duality_gap(
            WMDER_IPP, ipp, p_star, model_data, delta_t,
            customers, der_aggregator, green_developer
        )

        if lower_level_duality_gap < ipp.lower_level_duality_gap(reg_year_index)
            ipp.lower_level_duality_gap(reg_year_index, :) .= lower_level_duality_gap

            ipp_cap_save_results(
                WMDER_IPP, ipp, p_star, model_data, delta_t,
                customers, der_aggregator, green_developer, regulator, bounds_lower,
            )
        end

        if ipp.lower_level_duality_gap(reg_year_index) > preferred_duality_gap
            # tighten the bound
            bound_size = bound_size * bound_adjust
            @info("Duality gap $(ipp.lower_level_duality_gap(reg_year_index)) is greater than $(preferred_duality_gap). "*
                  "Re-running lower level problem and applying McCormick bounds with $(bound_size)")
            skip_lower = false
        else
            break
        end
    end

    check_mppdc_result(
        WMDER_IPP, ipp.lower_level_duality_gap(reg_year_index), upper_level_ever_solved,
        settings, p_star, iteration_year, export_file_path,
    )

    return compute_difference_percentage_maximum_one_norm([
        (x_R_before, ipp.x_R_my),
        (x_C_before, ipp.x_C_my),
    ])
end

"""
Set the DER aggregator's storage and PV capacity (held by IPP `ipp1`) to their values in
`dera_year`, and customers' BTM storage availability to its value in `cust_year`.
"""
function set_der_capacity_years!(ipp, customers, der_aggregator, model_data, dera_year, cust_year)
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)
    for z in model_data.index_z
        # simply assign DERAggregator to a random ipp (ipp1)
        ipp.x_stor_E_my(:ipp1, z, Symbol("der_aggregator"), :) .= sum(
            der_aggregator.dera_stor_my(dera_year, z, h) for h in z_to_h_dict[z]
        )
        ipp.x_E_my(:ipp1, z, Symbol("dera_pv"), :) .= sum(
            der_aggregator.dera_pv_my(dera_year, z, h) for h in z_to_h_dict[z]
        )
    end

    # TODO: Only update in customers
    for (z,h) in model_data.index_z_h_map, d in model_data.index_d, t in model_data.index_t
        customers.rho_DG(h, :BTMStorage, z, d, t, :) .= customers.rho_DG_my(cust_year, h, :BTMStorage, z, d, t)
    end
    return
end

"""
Build and solve the lower-level problem, first without the `lower_only` balance slacks and, if it's
infeasible, again with them (see `solve_with_fallback`). The model is added to `jump_model`.

Returns the model and the solver settings of its last solve. The model's slacks are in
`model.ext[:balance_slacks]`.
"""
function solve_lower_level!(
    jump_model, ipp, ipp_opts, model_data, delta_t, years,
    customers, der_aggregator, green_developer,
)
    solvers = [
        ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"],
        ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"],
    ]
    slacks, fallback_slacks = (
        lower_level_balance_slacks(
            ipp_opts.mppdc, ipp, model_data, customers, der_aggregator, green_developer, years; with_lower_only,
        ) for with_lower_only in (false, true)
    )
    lower, solver = solve_with_fallback(solvers, slacks, fallback_slacks) do slacks, solver
        model = ipp_cap_lower(
            ipp, ipp_opts, model_data, delta_t, years, slacks,
            customers, der_aggregator, green_developer, solver
        )
        return optimize_mppdc_model!(
            model, "MPPDC lower level primal",
            "optimize! MPPDC McCormic Envelope Relaxation lower level primal",
        )
    end
    push!(jump_model, lower)
    return lower, solver
end

"""
Solve the lower level with `slacks`, and only if it's infeasible solve it with `fallback_slacks`,
which add the `lower_only` ones. A slack the lower level doesn't need can still set its prices,
and through them the McCormick bounds, so the `lower_only` slacks stay out of a feasible model.

`build_and_solve(slacks, solver)` returns a solved model. Each set of slacks is tried with each
of `solvers` (solver settings) until one is optimal. Returns the last model and its solver.
"""
function solve_with_fallback(build_and_solve, solvers, slacks, fallback_slacks)
    function try_solvers(slacks)
        for (i, solver) in enumerate(solvers)
            model = build_and_solve(slacks, solver)
            (termination_status(model) == OPTIMAL || i == length(solvers)) && return model, solver
            @info "Lower-level problem terminated as $(termination_status(model)). " *
                  "Retrying with the next solver settings."
        end
    end

    model, solver = try_solvers(slacks)
    added = setdiff([s.name for s in fallback_slacks], [s.name for s in slacks])
    if termination_status(model) in (INFEASIBLE, INFEASIBLE_OR_UNBOUNDED) && !isempty(added)
        @warn "Lower-level problem is infeasible ($(termination_status(model))). Solving it again " *
              "with the lower_only slacks: $(join(added, ", "))."
        model, solver = try_solvers(fallback_slacks)
    end
    return model, solver
end

"""
Solve `model`, logging `description` and timing the solve as `timer_label` in `HEM_TIMER`.
"""
function optimize_mppdc_model!(model, description, timer_label)
    @info(description)
    TimerOutputs.@timeit HEM_TIMER timer_label begin
        optimize!(model)
    end
    return model
end

"""
Log the lost load and curtailment (MWh, weighted by representative day) in a solved `model`,
for each balance slack used (see `BalanceSlack`).
"""
function log_balance_slack_use(model, model_data, delta_t, description)
    has_values(model) || return
    for s in get(model.ext, :balance_slacks, BalanceSlack[])
        x = model[s.name]
        total = sum(
            model_data.omega(d) * delta_t * value(x[y, z, d, t])
            for y in axes(x)[1], z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        )
        total > 1e-6 && @info "$(description) $(s.name): $(round(total; sigdigits = 4)) MWh"
    end
    return
end

"""
Compute the IIS of `model`, which did not solve, write it to `path` and log a summary (see
[`write_conflict_report`](@ref)). `description` names the model in the log. Errors while
computing the IIS are logged, not thrown. Returns whether the IIS was written.
"""
function report_conflict(model::JuMP.Model, path::AbstractString, description::AbstractString)
    @warn "Computing the IIS of $(description)."
    try
        written, summary = write_conflict_report(model, path)
        @warn "IIS of $(description)$(written ? ", written to $(path)" : ""):\n$(summary)"
        return written
    catch e
        @warn "Could not compute the IIS of $(description)." exception = (e, catch_backtrace())
        return false
    end
end

"""
Compute an irreducible infeasible subsystem (IIS) of `model` and write it to `path`.

Returns `(written, summary)`. If the solver finds a conflict, `written` is `true` and `summary` is
from [`summarize_conflict`](@ref). Otherwise `written` is `false`, no file is written, and
`summary` reports the conflict status.
"""
function write_conflict_report(model::JuMP.Model, path::AbstractString)
    compute_conflict!(model)
    conflict_status = MOI.get(model, MOI.ConflictStatus())
    if conflict_status != MOI.CONFLICT_FOUND
        return false, "No conflict found (conflict status $(conflict_status))."
    end

    iis_model, _ = copy_conflict(model)
    # One constraint per line. print(iis_model) would skip all but 100 constraints of a large IIS.
    open(path, "w") do io
        for c in all_constraints(iis_model; include_variable_in_set_constraints = true)
            println(io, c)
        end
    end
    return true, summarize_conflict(iis_model)
end

"""
Summarize an IIS model (from `copy_conflict`): the number of constraints and variable bounds,
and the count per constraint family (constraint name without its index) or per bounded variable
family, largest first.
"""
function summarize_conflict(iis_model::JuMP.Model)
    family(name) = isempty(name) ? "<unnamed>" : replace(name, r"\[.*$" => "")
    bound_kind(::Type{<:MOI.LessThan}) = "upper bound"
    bound_kind(::Type{<:MOI.GreaterThan}) = "lower bound"
    bound_kind(::Type{<:MOI.EqualTo}) = "fixed value"
    bound_kind(::Type{<:MOI.Interval}) = "interval bound"
    bound_kind(::Type{S}) where {S} = string(nameof(S))

    counts = Dict{String, Int}()
    n_constraints = 0
    n_bounds = 0
    for (F, S) in list_of_constraint_types(iis_model)
        for c in all_constraints(iis_model, F, S)
            if F == VariableRef
                n_bounds += 1
                key = "$(bound_kind(S)) on $(family(JuMP.name(constraint_object(c).func)))"
            else
                n_constraints += 1
                key = family(JuMP.name(c))
            end
            counts[key] = get(counts, key, 0) + 1
        end
    end

    lines = ["IIS has $(n_constraints) constraints and $(n_bounds) variable bounds:"]
    for (key, n) in sort(collect(counts); by = kv -> (-kv[2], kv[1]))
        push!(lines, "  $(n) × $(key)")
    end
    return join(lines, "\n")
end

"Relative difference above which `check_lower_level_dual` warns."
const LOWER_DUAL_CHECK_TOL = 1e-6

"""
Build and solve the hand-written dual of the lower-level problem (`ipp_cap_lower_dual`) and
compare its objective with the solved lower level's. By strong duality they are equal; a
difference means the dual's algebra, which the upper level's dual-feasibility constraints
repeat, doesn't match the lower level. Warns if the relative difference is above
`LOWER_DUAL_CHECK_TOL` or either problem didn't solve.
"""
function check_lower_level_dual(
    lower, solver, ipp, ipp_opts, model_data, delta_t, years, slacks,
    customers, der_aggregator, green_developer,
)
    lower_dual = ipp_cap_lower_dual(
        ipp, ipp_opts, model_data, delta_t, years, slacks,
        customers, der_aggregator, green_developer, solver
    )
    optimize_mppdc_model!(
        lower_dual, "MPPDC lower level dual",
        "optimize! MPPDC McCormic Envelope Relaxation lower level dual problem",
    )
    statuses = termination_status.((lower, lower_dual))
    if !all(==(OPTIMAL), statuses)
        @warn "Lower-level dual check skipped: the lower level terminated as $(statuses[1]) " *
              "and its dual as $(statuses[2])."
        return
    end
    primal_objective = objective_value(lower)
    dual_objective = objective_value(lower_dual)
    difference = abs(primal_objective - dual_objective) / max(abs(primal_objective), 1.0)
    message = "Lower-level dual check: primal objective $(primal_objective), dual objective " *
              "$(dual_objective), relative difference $(difference)."
    if difference > LOWER_DUAL_CHECK_TOL
        @warn message
    else
        @info message
    end
    return
end

"""
McCormick bounds for the upper-level problem, a `DualWindow` per term name in
`MCCORMICK_TERMS`, of size `bound_size` around the lower-level duals.

The duals come from `lower`, built for `lower_years` (see `lower_level_years`), if it solved
(and `skip_lower` is false); they are then kept in `ipp.last_lower_duals`. Otherwise the last
kept duals are used.
"""
function get_mccormick_bounds(lower, lower_years, ipp, p_star, model_data; bound_size, skip_lower = false)
    if !skip_lower && termination_status(lower) in (OPTIMAL, LOCALLY_SOLVED)
        @info("Lower-level problem completed successfully. Calculate and save McCormick bound parameters.")
        duals = Dict(
            term.name => lower_level_duals(lower, term, ipp, p_star, model_data, lower_years.year_shift)
            for term in MCCORMICK_TERMS
        )
        merge!(ipp.last_lower_duals, duals)
    else
        why = skip_lower ? "skipped" : "failed"
        @info("Lower-level problem $(why). Use previous McCormick bound parameters.")
        if isempty(ipp.last_lower_duals)
            error("No lower-level duals to set the McCormick bounds with: the lower-level problem for IPP $(p_star) has not solved yet.")
        end
        duals = Dict(
            term.name => shift_duals_to_current_years(ipp.last_lower_duals[term.name], term, ipp, model_data)
            for term in MCCORMICK_TERMS
        )
    end

    # a bigger bound_size makes the problem easier to solve, but also hurts the duality gap.
    @info("Calcuate McCormick Bounds using bound_size $(bound_size)")
    return Dict(
        term.name => dual_window(duals[term.name], term, ipp, model_data, bound_size)
        for term in MCCORMICK_TERMS
    )
end

"""
The absolute values of `term`'s duals for `p_star` in the solved lower-level model. The lower
level's years are shifted by `year_shift` from the current years.
"""
function lower_level_duals(lower, term::McCormickTerm, ipp, p_star, model_data, year_shift)
    duals = mccormick_param("$(term.name)_param", term, ipp, model_data)
    fill!(duals, NaN)
    first_t = first(model_data.index_t.elements)
    for y in model_data.index_y, s in getfield(ipp, term.index), z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        con = if !isnothing(term.lower_constraint_first_t) && t == first_t
            term.lower_constraint_first_t
        else
            term.lower_constraint
        end
        y_minus = Symbol(model_data.year(y) + year_shift)
        duals(y, s, z, d, t, :) .= abs(dual.(lower[con][y_minus, p_star, s, z, d, t]))
    end
    return duals
end

"An empty parameter for one McCormick term, indexed by (y, tech, z, d, t) for the current years."
function mccormick_param(name, term::McCormickTerm, ipp, model_data)
    return initialize_param(
        name, deepcopy(model_data.index_y), getfield(ipp, term.index),
        model_data.index_z, model_data.index_d, model_data.index_t,
    )
end

"""
`previous`, a set of duals from an earlier lower-level solve, re-indexed to the current years:
the i-th current year takes the values of `previous`'s i-th year.
"""
function shift_duals_to_current_years(previous, term::McCormickTerm, ipp, model_data)
    duals = mccormick_param("$(term.name)_param", term, ipp, model_data)
    for (i, y) in enumerate(model_data.index_y)
        y_before = previous.dims[1][i]
        for s in getfield(ipp, term.index), z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            duals(y, s, z, d, t, :) .= previous(y_before, s, z, d, t)
        end
    end
    return duals
end

"""
The bound on a McCormick term's dual when the dual was exactly 0 in the lower-level solution.
The window is then `[0, MCCORMICK_UPPER_IF_ZERO]` whatever the bound size.
"""
const MCCORMICK_UPPER_IF_ZERO = 100.0

"""
The window `[p(1 - bound_size), p(1 + bound_size)]` around each dual value `p` in `duals`, or
`[0, MCCORMICK_UPPER_IF_ZERO]` where `p` is 0.
"""
function dual_window(duals, term::McCormickTerm, ipp, model_data, bound_size)
    L = mccormick_param("$(term.name)_L", term, ipp, model_data)
    U = mccormick_param("$(term.name)_U", term, ipp, model_data)
    for y in model_data.index_y, s in getfield(ipp, term.index), z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        p = duals(y, s, z, d, t)
        U(y, s, z, d, t, :) .= p == 0.0 ? MCCORMICK_UPPER_IF_ZERO : p * (1.0 + bound_size)
        L(y, s, z, d, t, :) .= p == 0.0 ? 0.0 : p * (1.0 - bound_size)
    end
    return DualWindow(L, U)
end

function ipp_calc_duality_gap(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer
)

    cust_year = customers.current_year
    dera_year = der_aggregator.current_year

    # report lower level duality gap
    lower_level_primal_obj = DataFrame()
    lower_level_dual_obj = DataFrame()
    lower_level_duality_gap = DataFrame()
    for y in model_data.index_y
        lower_level_primal_obj[!, y] = Vector{Float64}(undef, 1)
        lower_level_dual_obj[!, y] = Vector{Float64}(undef, 1)
        lower_level_duality_gap[!, y] = Vector{Float64}(undef, 1)
    end
    (; y_E, y_C) = registered(WMDER_IPP)
    products = exact_products(WMDER_IPP, p_star)
    slacks = WMDER_IPP.ext[:balance_slacks]
    # Only one IPP is supported (#77); see git history for the earlier multi-IPP draft.
    for y in model_data.index_y
        lower_level_primal_obj[1, y] = value(lower_primal_objective(WMDER_IPP, ipp, model_data, delta_t, y_E, y_C, slacks, y))
        lower_level_dual_obj[1, y] = value(
            lower_dual_objective(
                WMDER_IPP, ipp, p_star, model_data, customers, der_aggregator, green_developer,
                cust_year, dera_year, products, slacks, y,
            ),
        )
    end
    lower_level_duality_gap = (lower_level_primal_obj .- lower_level_dual_obj) ./ abs.(lower_level_primal_obj)
    @info "lower level primal obj is $(lower_level_primal_obj)"
    @info "lower level dual obj is $(lower_level_dual_obj)"
    @info "lower level duality gap is $(lower_level_duality_gap)"

    ipp.current_year = first(model_data.index_y)

    return maximum.(vec(Matrix(lower_level_duality_gap)))[1]
end

function ipp_cap_save_results(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer, regulator, bounds_lower,
)
    cust_year = customers.current_year
    dera_year = der_aggregator.current_year
    gd_year = green_developer.current_year

    # Save Results
    for y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z
        ipp.x_R_my(y, p_star, k, z, :) .= value.(WMDER_IPP[:x_R][y, k, z])
    end
    for y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z
        ipp.x_C_my(y, p_star, k, z, :) .= value.(WMDER_IPP[:x_C][y, k, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z
        ipp.x_stor_R_my(y, p_star, s, z, :) .= value.(WMDER_IPP[:x_stor_R][y, s, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z
        ipp.x_stor_C_my(y, p_star, s, z, :) .= value.(WMDER_IPP[:x_stor_C][y, s, z])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        k in ipp.index_k_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.y_E_my(y, p, k, z, d, t, :) .= value.(WMDER_IPP[:y_E][y, p, k, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        k in ipp.index_k_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.y_C_my(y, p, k, z, d, t, :) .= value.(WMDER_IPP[:y_C][y, p, k, z, d, t])
    end
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ipp.miu_my(y, z, d, t, :) .= value.(WMDER_IPP[:miu][y, z, d, t])
    end
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ipp.LMP_my(y, z, d, t, :) .= ipp.miu_my(y, z, d, t) / (model_data.omega(d) * delta_t)
    end
    save_balance_slacks!(ipp.balance_slack_my, WMDER_IPP, model_data, 0)
    # without a lower-level solve in this call (the bounds reused earlier duals), zeros
    save_balance_slacks!(
        ipp.balance_slack_lower_my, isnothing(bounds_lower) ? nothing : bounds_lower.model,
        model_data, isnothing(bounds_lower) ? 0 : bounds_lower.years.year_shift,
    )

    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.charge_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:charge_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.discharge_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:discharge_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.charge_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:charge_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.discharge_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:discharge_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.energy_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:energy_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.energy_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:energy_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        l in ipp.index_l,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.flow_my(y, l, d, t, :) .= value.(WMDER_IPP[:flow][y, l, d, t])
    end
    for y in model_data.index_y
        ipp.total_emissions_my(y, :) .= sum(
            model_data.omega(d) * delta_t * (
                sum(
                    ipp.y_E_my(y, p, k, z, d, t) * ipp.emission_rate_E_my(y, p, z, k) for
                    k in ipp.index_k_existing, p in ipp.index_p
                ) + sum(
                    ipp.y_C_my(y, p, k, z, d, t) * ipp.emission_rate_C_my(y, p, z, k) for
                    k in ipp.index_k_new, p in ipp.index_p
                )
            ) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ) * 0.000453592
    end

    ###### running MILP only ######
    # UCAP_p_star_solution = Dict(y =>
    #     sum(ipp.capacity_credit_E_my(y,k)*(ipp.x_E_my(p_star,k)-sum(ipp.x_R_my(Symbol(y_symbol),p_star,k) for y_symbol = model_data.year(first(model_data.index_y)):model_data.year(y)) - ipp.x_R_cumu[p_star,k]) for k in ipp.index_k_existing) + 
    #     sum(ipp.capacity_credit_C_my(y,k)*(sum(ipp.x_C_my(Symbol(y_symbol),p_star,k) for y_symbol = model_data.year(first(model_data.index_y)):model_data.year(y)) + ipp.x_C_cumu[p_star,k]) for k in ipp.index_k_new)
    #     for y in model_data.index_y
    # )
    # capacity_profit = Dict(y =>
    #     ipp.pvf_onm(y,p_star) * UCAP_p_star_solution(y) * (ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * UCAP_p_star_solution(y))
    #     for y in model_data.index_y
    # )
    # total_profit = Dict(y => capacity_profit(y) + objective_value(WMDER_IPP) for y in model_data.index_y)

    ###### running MIQP ######
    UCAP_p_star = make_keyed_array(model_data.index_y)
    for y in model_data.index_y
        UCAP_p_star(y, :) .= 
            sum(
                ipp.capacity_credit_E_my(y, z, k) * (
                    ipp.x_E_my(p_star, z, k) - sum(
                        ipp.x_R_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_R_cumu(p_star, k, z)
                ) for k in ipp.index_k_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_C_my(y, z, k) * (
                    sum(
                        ipp.x_C_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_C_cumu(p_star, k, z)
                ) for k in ipp.index_k_new, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_E_my(y, z, s) * (
                    ipp.x_stor_E_my(p_star, z, s) - sum(
                        ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_stor_R_cumu(p_star, s, z)
                ) for s in ipp.index_stor_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_C_my(y, z, s) * (
                    sum(
                        ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_stor_C_cumu(p_star, s, z)
                ) for s in ipp.index_stor_new, z in model_data.index_z
            )
    end

    # Calculated prior to WMDER_IPP
    Max_Net_Load_my_dict = ipp.Max_Net_Load_my_dict

    UCAP_total = make_keyed_array(model_data.index_y)
    for y in model_data.index_y
        UCAP_total(y, :) .=
            UCAP_p_star(y) +
            sum(
                ipp.capacity_credit_E_my(y, z, k) * planned_capacity_E(ipp, model_data, y, p, k, z)
                for k in ipp.index_k_existing, p in other_ipps(ipp, p_star), z in model_data.index_z;
                init = 0.0,
            ) +
            sum(
                ipp.capacity_credit_C_my(y, z, k) * planned_capacity_C(ipp, model_data, y, p, k, z)
                for k in ipp.index_k_new, p in other_ipps(ipp, p_star), z in model_data.index_z;
                init = 0.0,
            ) +
            sum(
                ipp.capacity_credit_stor_E_my(y, z, s) * planned_capacity_stor_E(ipp, model_data, y, p, s, z)
                for s in ipp.index_stor_existing, p in other_ipps(ipp, p_star), z in model_data.index_z;
                init = 0.0,
            ) +
            sum(
                ipp.capacity_credit_stor_C_my(y, z, s) * planned_capacity_stor_C(ipp, model_data, y, p, s, z)
                for s in ipp.index_stor_new, p in other_ipps(ipp, p_star), z in model_data.index_z;
                init = 0.0,
            ) +
            # green technology subscription
            sum(
                ipp.capacity_credit_C_my(y, z, j) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
                for j in green_developer.index_j, (z, h) in model_data.index_z_h_map
            ) -
            # put exogenous export on the supply-side
            # don't have endogenous export/import because the capacity market clearing here assumes the entire region
            sum(ipp.eximport_my(y, z, Max_Net_Load_my_dict[y, z][1], Max_Net_Load_my_dict[y, z][2]) for z in model_data.index_z)
    end

    for y in model_data.index_y
        ipp.capacity_price(y, :) .=
            ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * UCAP_total(y)
        ipp.ucap(y, p_star, :) .= UCAP_p_star(y)
        ipp.ucap_total(y, :) .= UCAP_total(y)
    end

    for y in model_data.index_y,
        z in model_data.index_z

        der_aggregator.revenue(y, z, :) .= 
            # energy
            sum(
                model_data.omega(d) * delta_t * ipp.LMP_my(y, z, d, t) * (
                    ipp.y_E_my(y, p, :dera_pv, z, d, t) + 
                    ipp.discharge_E_my(y, p, :der_aggregator, z, d, t) - 
                    ipp.charge_E_my(y, p, :der_aggregator, z, d, t)
                ) for p in ipp.index_p, d in model_data.index_d, t in model_data.index_t
            ) + 
            # capacity
            sum(
                ipp.capacity_price(y) * (
                    ipp.capacity_credit_E_my(y, z, :dera_pv) * ipp.x_E_my(p, z, :dera_pv) + 
                    ipp.capacity_credit_stor_E_my(y, z, :der_aggregator) * ipp.x_stor_E_my(p, z, :der_aggregator)
                ) for p in ipp.index_p
            ) + 
            # RECs
            sum(
                model_data.omega(d) * delta_t * regulator.REC(z, y) * ipp.y_E_my(y, p, :dera_pv, z, d, t)
                for p in ipp.index_p, d in model_data.index_d, t in model_data.index_t
            )
    end
end

"""
Save the lost load and curtailment (MWh) in the solved `model` to `param`, for the window's
years; slacks not in `model` get zero. The model's years are the window's shifted by
`year_shift` (see `lower_level_years`). With `model = nothing`, all zero.
"""
function save_balance_slacks!(param, model, model_data, year_shift)
    in_model = isnothing(model) ? Set{Symbol}() : Set(s.name for s in model.ext[:balance_slacks])
    for y in model_data.index_y, name in BALANCE_SLACK_NAMES, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        model_y = Symbol(Int(model_data.year(y) + year_shift))
        param(y, name, z, d, t, :) .= name in in_model ? value(model[name][model_y, z, d, t]) : 0.0
    end
    return
end

"""
Decide whether the MPPDC iteration for IPP `p_star` in `iteration_year` ended acceptably.

`best_gap` is the smallest lower-level duality gap recorded for this year. Its solution is the one
saved in `ipp`, possibly from an earlier equilibrium iteration. `upper_model` is the last upper-level
model solved, and `upper_level_ever_solved` says whether any upper-level solve in this call succeeded.

- Best gap at or below `settings.preferred_duality_gap`: log at info level.
- Best gap above preferred but at or below `settings.acceptable_duality_gap`: log a warning.
- Otherwise raise an error. If the last upper-level solve was not optimal, first write its IIS to
  `export_file_path` and log a summary of it.
"""
function check_mppdc_result(
    upper_model,
    best_gap,
    upper_level_ever_solved::Bool,
    settings::MPPDCSettings,
    p_star,
    iteration_year,
    export_file_path::AbstractString,
)
    preferred = settings.preferred_duality_gap
    acceptable = settings.acceptable_duality_gap
    label = "MPPDC problem for IPP $(p_star) in $(iteration_year)"
    status = termination_status(upper_model)
    last_solved = status in (OPTIMAL, LOCALLY_SOLVED)

    if best_gap <= acceptable
        if best_gap <= preferred
            @info "$(label) solved with duality gap $(best_gap) ≤ preferred $(preferred)."
        else
            @warn "$(label) accepted with duality gap $(best_gap), above preferred $(preferred) " *
                  "but within acceptable $(acceptable)."
        end
        if !upper_level_ever_solved
            @warn "The upper level of the $(label) did not solve in any of $(settings.max_iter) " *
                  "iterations (last status $(status)). Keeping the results from the earlier " *
                  "equilibrium iteration with duality gap $(best_gap)."
        elseif !last_solved
            @warn "The last upper-level solve of the $(label) terminated as $(status). Results " *
                  "are from the earlier iteration with duality gap $(best_gap)."
        end
        return
    end

    msg = if upper_level_ever_solved
        "$(label) did not reach an acceptable duality gap after $(settings.max_iter) " *
        "iterations: best gap $(best_gap) > acceptable $(acceptable)."
    else
        "$(label): the upper level did not solve in any of $(settings.max_iter) iterations."
    end
    if !last_solved
        msg *= " The last upper-level solve terminated as $(status)."
        iis_path = joinpath(export_file_path, "iis_ipp_$(p_star)_$(iteration_year).txt")
        if report_conflict(upper_model, iis_path, "the last upper-level model of the $(label)")
            msg *= " IIS written to $(iis_path)."
        end
    end
    error(msg)
end
