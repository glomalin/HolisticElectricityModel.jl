# Solving the IPP capacity expansion MPPDC (algorithm MPPDCMERTransStorage): deciding on a plan and
# confirming it, the duality gap, saving results, and IIS reports when a solve fails. The models are
# built in ipp_group_mppdc_model.jl, and the bounds on their duals set in ipp_group_mppdc_bounds.jl.
# solve_agent_problem_ipp_cap comes first; its helpers follow in the order it calls them.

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
    agents = (customers, der_aggregator, green_developer)

    x_R_before = ParamArray(ipp.x_R_my)
    x_C_before = ParamArray(ipp.x_C_my)
    year = model_data.index_y_fix.elements[w_iter]
    problem = (;
        ipp, ipp_opts, p_star, model_data, delta_t = model_data.delta_t.value, regulator, agents,
        jump_model, year, export_file_path,
    )

    tries = decide_plan(problem)
    chosen = confirm_plan(problem, tries)
    log_turnover(problem, ipp_opts.mppdc.turnover_warning)
    @info "The MPPDC of IPP $(p_star) in $(year) uses the plan of try $(chosen.number) of $(length(tries))."

    return compute_difference_percentage_maximum_one_norm([
        (x_R_before, ipp.x_R_my),
        (x_C_before, ipp.x_C_my),
    ])
end

"""
Solve the upper level once for each of `decide_bound_sizes`, each with bounds around the lower level at the
latest plan, and check each plan with the lower level. As long as no plan meets load, an upper level that
doesn't solve is tried again with bounds twice as wide, and the last size is repeated, up to `max_iter`
solves in all.

Returns the tries whose upper level solved (see `check_plan`).
"""
function decide_plan(problem)
    (; ipp, ipp_opts, p_star, model_data, delta_t, year) = problem
    settings = ipp_opts.mppdc
    sizes = copy(settings.decide_bound_sizes)
    tries = []
    lower = solve_lower(problem)
    is_solved(lower) || error(
        "The lower-level problem for IPP $(p_star) in $(year) did not solve at the IPP's current plan " *
        "($(termination_status(lower))), so there are no prices to set the upper level's bounds with.",
    )
    upper = nothing
    for iter in 1:settings.max_iter
        isempty(sizes) && any(t -> t.meets_load, tries) && break
        size = isempty(sizes) ? last(settings.decide_bound_sizes) : popfirst!(sizes)
        @info "IPP Problem Iteration $(year) - $(iter): deciding with $(settings.bound_rule) bounds of size $(size)"
        bounds = mccormick_bounds(lower, ipp, p_star, model_data, delta_t; rule = settings.bound_rule, size)
        upper = solve_upper(problem, bounds)
        if !is_solved(upper)
            @info "Upper-level problem terminated as $(termination_status(upper)) " *
                  "(primal status $(primal_status(upper)))."
            # the bounds may be too tight, but if there's already a plan to use, don't spend more solves on it
            any(t -> t.meets_load, tries) || pushfirst!(sizes, 2 * size)
            continue
        end
        push!(tries, check_plan(problem, upper, length(tries) + 1, size))
        is_solved(last(tries).lower) && (lower = last(tries).lower)
    end
    if isempty(tries)
        fail(problem, upper, "the upper level did not solve in any of $(settings.max_iter) tries")
    end
    return tries
end

"""
Check the plan in the solved `upper` level: make it the IPP's plan in `ipp`, and solve the lower level with it.
Returns a try: its `number`, the `upper` and `lower` models, whether the plan `meets_load` (without the
`lower_only` slacks), and the IPP's `profit` and the lower-level `duals` it's at. The profit is from the energy and
capacity markets, less fixed costs (see `profit_at_lower_level`).

Many prices can be optimal for a plan, such as any price between two units' costs where demand is just met by the
cheaper one. So that plans are compared alike, whichever prices the solver returns, `profit` and `duals` are at
the optimal prices that earn the IPP the least. A plan that doesn't meet load has a profit of `-Inf` and no duals.
"""
function check_plan(problem, upper, number, size)
    (; ipp, p_star, model_data, delta_t, agents) = problem
    log_balance_slack_use(upper, model_data, delta_t, "Upper level")
    gap = ipp_calc_duality_gap(upper, ipp, p_star, model_data, delta_t, agents...)
    save_plan!(ipp, upper, p_star, model_data)
    lower = solve_lower(problem)
    meets_load = is_solved(lower) && !used_fallback_slacks(lower)
    profit_at(duals) = profit_at_lower_level(upper, lower, duals.prices, ipp, p_star, model_data, delta_t, agents[3])
    duals = meets_load ? lowest_profit_duals(problem, lower) : nothing
    profit = meets_load ? profit_at(duals) : -Inf
    description = "Try $(number) (bound size $(size), $(round(solve_time(upper); digits = 1)) s): duality gap " *
                  "$(describe_gap(gap)), $(describe_plan(upper)), "
    if meets_load
        millions(profit) = "$(round(profit / 1e6; sigdigits = 6)) M\$"
        returned = lower_level_duals(lower, ipp, p_star, model_data, delta_t)
        @info description * "profit $(millions(objective_value(upper))) with the upper level's prices, " *
              "$(millions(profit)) with the lower level's optimal prices that earn the least, and " *
              "$(millions(profit_at(returned))) with those its solver returned."
    else
        @info description * "but the lower level can't meet load with it."
    end
    return (; number, upper, lower, meets_load, profit, duals)
end

"""
Solve the upper level with the plan of each of `tries` that meets load held fixed, most profitable first, with
bounds of `confirm_bound_size` around the duals its profit is at, until one solves with an acceptable duality gap.
Saves its results in `ipp` and returns its try.
"""
function confirm_plan(problem, tries)
    (; ipp, ipp_opts, p_star, model_data, delta_t, regulator, agents, year) = problem
    settings = ipp_opts.mppdc
    candidates = sort(filter(t -> t.meets_load, tries); by = t -> -t.profit)
    upper = last(tries).upper
    isempty(candidates) && fail(problem, upper, "no plan meets load, in $(settings.max_iter) tries")
    for try_ in candidates, widen in (1, 2, 4)
        save_plan!(ipp, try_.upper, p_star, model_data)
        size = widen * settings.confirm_bound_size
        bounds = mccormick_bounds(try_.lower, ipp, p_star, model_data, delta_t; rule = "price", size, try_.duals)
        upper = solve_upper(problem, bounds; plan = try_.upper)
        label = "Confirming try $(try_.number)'s plan (bound size $(size), $(round(solve_time(upper); digits = 1)) s)"
        if !is_solved(upper)
            @warn "$(label): the upper level terminated as $(termination_status(upper))."
            continue
        end
        gap = ipp_calc_duality_gap(upper, ipp, p_star, model_data, delta_t, agents...)
        verdict = judge_gap(gap, settings)
        limits = "preferred $(100 * settings.preferred_duality_gap)%, acceptable $(100 * settings.acceptable_duality_gap)%, " *
                 "or $(settings.absolute_duality_gap) \$/MWh"
        if verdict == :too_large
            @warn "$(label): duality gap $(describe_gap(gap)) is too large ($(limits))."
            continue
        end
        ipp_cap_save_results(upper, ipp, p_star, model_data, delta_t, agents..., regulator, try_.lower)
        difference = round(price_difference(upper, try_.duals.prices, model_data, delta_t); sigdigits = 3)
        if verdict == :preferred
            @info "$(label): solved with duality gap $(describe_gap(gap)), within its limits ($(limits)), " *
                  "prices within $(difference) \$/MWh of those the plan was checked at."
        else
            @warn "$(label): accepted with duality gap $(describe_gap(gap)), larger than preferred ($(limits))."
        end
        return try_
    end
    return fail(problem, upper, "none of $(length(candidates)) plans could be confirmed")
end

"""
Stop the run because of `reason`. If `upper`, the last upper-level model, did not solve, first write its IIS to the
output directory and log a summary of it.
"""
function fail(problem, upper, reason)
    (; p_star, year, export_file_path) = problem
    label = "MPPDC problem for IPP $(p_star) in $(year)"
    msg = "$(label): $(reason)."
    if !is_solved(upper)
        msg *= " The last upper-level solve terminated as $(termination_status(upper))."
        path = joinpath(export_file_path, "iis_ipp_$(p_star)_$(year).txt")
        if report_conflict(upper, path, "the last upper-level model of the $(label)")
            msg *= " IIS written to $(path)."
        end
    end
    error(msg)
end

is_solved(model) = termination_status(model) in (OPTIMAL, LOCALLY_SOLVED)

"Build and solve the upper level with `bounds`; with `plan`, an earlier upper level, hold p_star to its plan."
function solve_upper(problem, bounds; plan = nothing)
    (; ipp, ipp_opts, p_star, model_data, delta_t, regulator, agents, jump_model) = problem
    settings = ipp_opts.mppdc
    slacks = balance_slacks(settings, ipp, model_data, agents...; with_lower_only = false)
    upper = ipp_cap_upper(
        bounds, slacks, ipp, ipp_opts, p_star, model_data, delta_t, regulator, agents...;
        max_build = settings.max_build,
    )
    if !isnothing(plan)
        hold_plan!(upper, plan)
        # with the capacity held, its profit is constant; without it, the problem is linear
        @objective(upper, Max, energy_profit(upper, ipp, p_star, model_data, delta_t, agents..., slacks))
    end
    optimize_mppdc_model!(upper, "MPPDC upper level", "optimize! MPPDC with transmission and storage")
    push!(jump_model, upper)
    return upper
end

"The variables of p_star's plan in the upper level: what it retires and builds each year. The other IPPs' plans are fixed inputs."
const PLAN_VARIABLES = (:x_R, :x_C, :x_stor_R, :x_stor_C)

"""
How far (MW) `hold_plan!` lets each retirement and build move. It's a precaution: a plan that only just meets load can
be short by rounding added up over constraints, as the lower level has been (see `lower_retry_feasibility_tol`),
and the upper level has no lost load to cover it. The small test case solves without it.
"""
const HELD_PLAN_TOL = 1e-3

"Hold the plan in `upper` to the one in the solved upper level `plan`."
function hold_plan!(upper, plan)
    for name in PLAN_VARIABLES, i in eachindex(upper[name])
        # already fixed at 0: what p_star can't retire (nuclear, and the DER aggregator's PV and storage)
        is_fixed(upper[name][i]) && continue
        mw = value(plan[name][i])
        set_lower_bound(upper[name][i], max(0.0, mw - HELD_PLAN_TOL))
        set_upper_bound(upper[name][i], max(0.0, mw) + HELD_PLAN_TOL)
    end
    return
end

"p_star's plan in the solved `upper` level, in words."
function describe_plan(upper)
    retired, built, retired_stor, built_stor = (round(sum(value, upper[name]); sigdigits = 4) for name in PLAN_VARIABLES)
    return "builds $(built) MW of generation and $(built_stor) MW of storage, retires $(retired) and $(retired_stor) MW"
end

"The largest difference (\$/MWh) between the prices in the solved `upper` level and `prices`, a `Dict` from `(y, z, d, t)`."
function price_difference(upper, prices, model_data, delta_t)
    return maximum(
        abs(value(upper[:miu][y, z, d, t]) / (model_data.omega(d) * delta_t) - price)
        for ((y, z, d, t), price) in prices
    )
end

"""
How far the lower-level dual's objective may be from optimal in `lowest_profit_duals`, as a fraction. Without some
room, rounding could leave no solution.
"""
const OPTIMAL_DUAL_TOL = 1e-6

"""
Of the optimal duals of the solved `lower` level, those whose prices earn p_star the least, as `LowerLevelDuals`.

This solves the lower level's dual again, with its objective held at the optimum, to minimize p_star's energy revenue.
p_star's dispatch is the one in `lower`: at any optimal prices, every optimal dispatch earns the same profit.
If it doesn't solve, returns the duals the solver returned for `lower`, with a warning.
"""
function lowest_profit_duals(problem, lower)
    (; ipp, ipp_opts, p_star, model_data, delta_t, agents) = problem
    model = ipp_cap_lower_dual(
        ipp, ipp_opts, model_data, delta_t, lower.ext[:balance_slacks], agents...,
        ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"],
    )
    optimum = objective_value(lower)
    @constraint(model, objective_function(model) >= optimum - OPTIMAL_DUAL_TOL * abs(optimum))
    miu = model[:miu_lower]
    @objective(
        model, Min,
        sum(
            ipp.pvf_onm(y, p_star) * net_supply(lower, ipp, p_star, y, z, d, t) * miu[y, z, d, t]
            for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        )
    )
    optimize_mppdc_model!(model, "MPPDC lower level: optimal prices that earn the IPP the least", "optimize! MPPDC lowest-profit prices")
    if !is_solved(model)
        @warn "Could not find the optimal prices that earn IPP $(p_star) the least ($(termination_status(model))), " *
              "so its plan is checked at the prices the lower level's solver returned."
        return lower_level_duals(lower, ipp, p_star, model_data, delta_t)
    end
    prices = Dict(
        (y, z, d, t) => value(miu[y, z, d, t]) / (model_data.omega(d) * delta_t)
        for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
    )
    dual_value(term, y, s, z, d, t) = value(model[Symbol(term.name, "_lower")][y, p_star, s, z, d, t])
    return LowerLevelDuals(prices, dual_value, ipp, model_data)
end

"p_star's generation plus its storage's discharge, less its charge (MW), in the solved `lower` level."
net_supply(lower, ipp, p_star, y, z, d, t) =
    sum(value(lower[:y_E][y, p_star, k, z, d, t]) for k in ipp.index_k_existing) +
    sum(value(lower[:y_C][y, p_star, k, z, d, t]) for k in ipp.index_k_new) +
    sum(value(lower[:discharge_E][y, p_star, s, z, d, t]) - value(lower[:charge_E][y, p_star, s, z, d, t]) for s in ipp.index_stor_existing) +
    sum(value(lower[:discharge_C][y, p_star, s, z, d, t]) - value(lower[:charge_C][y, p_star, s, z, d, t]) for s in ipp.index_stor_new)

"""
p_star's profit from the plan in the solved `upper` level: the upper level's objective, but with the dispatch of
`lower`, the lower level solved with that plan, and energy `prices` that are optimal for it. So the upper level's
bounds don't affect it. The capacity market is the same in both, since the plan alone decides its price (see
`capacity_profit`).
"""
function profit_at_lower_level(upper, lower, prices, ipp, p_star, model_data, delta_t, green_developer)
    profit = value(capacity_profit(upper, ipp, p_star, model_data, green_developer))
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        variable_cost =
            sum(variable_cost_E(ipp, y, p_star, k, z, d, t) * value(lower[:y_E][y, p_star, k, z, d, t]) for k in ipp.index_k_existing) +
            sum(variable_cost_C(ipp, y, p_star, k, z, d, t) * value(lower[:y_C][y, p_star, k, z, d, t]) for k in ipp.index_k_new)
        profit += ipp.pvf_onm(y, p_star) * model_data.omega(d) * delta_t *
                  (prices[y, z, d, t] * net_supply(lower, ipp, p_star, y, z, d, t) - variable_cost)
    end
    return profit
end

"""
Log how much of its capacity p_star retires, builds and replaces each year in its current plan. What it
replaces is the smaller of what it retires and what it builds. Warn if that's more than the fraction
`warn_above` per year since the last model year. Every retirement is the IPP's choice: the model has no
planned or lifetime-based ones to leave out.
"""
function log_turnover(problem, warn_above)
    (; ipp, p_star, model_data) = problem
    z = model_data.index_z
    before =
        sum(ipp.x_E_my(p_star, z, k) - ipp.x_R_cumu(p_star, k, z) for k in ipp.index_k_existing, z in z) +
        sum(ipp.x_C_cumu(p_star, k, z) for k in ipp.index_k_new, z in z) +
        sum(ipp.x_stor_E_my(p_star, z, s) - ipp.x_stor_R_cumu(p_star, s, z) for s in ipp.index_stor_existing, z in z) +
        sum(ipp.x_stor_C_cumu(p_star, s, z) for s in ipp.index_stor_new, z in z)
    for y in model_data.index_y
        retired = sum(ipp.x_R_my(y, p_star, k, z) for k in ipp.index_k_existing, z in z) +
                  sum(ipp.x_stor_R_my(y, p_star, s, z) for s in ipp.index_stor_existing, z in z)
        built = sum(ipp.x_C_my(y, p_star, k, z) for k in ipp.index_k_new, z in z) +
                sum(ipp.x_stor_C_my(y, p_star, s, z) for s in ipp.index_stor_new, z in z)
        replaced = min(retired, built)
        years = years_since_last(model_data, y)
        percent(mw) = round(100 * mw / before; sigdigits = 3)
        message = "IPP $(p_star) in $(y) retires $(percent(retired))% of its capacity and builds " *
                  "$(percent(built))%, so it replaces $(percent(replaced))% in $(years) year(s)."
        if replaced > warn_above * years * before
            @warn message * " That is a lot: check that the plan is reasonable."
        else
            @info message
        end
        before += built - retired
    end
    return
end

"The number of years from the model year before `y` to `y`; 1 for the first year of the run."
function years_since_last(model_data, y)
    earlier = [model_data.year(yy) for yy in model_data.index_y_fix if model_data.year(yy) < model_data.year(y)]
    return isempty(earlier) ? 1 : Int(model_data.year(y) - maximum(earlier))
end

"""
Solve the lower level at the IPP's current plan (see `solve_lower_level!`), and log the slacks it uses. If it's infeasible
whatever the slacks allowed, write its IIS to the output directory.
"""
function solve_lower(problem)
    (; ipp, ipp_opts, p_star, model_data, delta_t, agents, jump_model, year, export_file_path) = problem
    lower, solver = solve_lower_level!(jump_model, ipp, ipp_opts, model_data, delta_t, agents...)
    log_balance_slack_use(lower, model_data, delta_t, "Lower level")
    if termination_status(lower) != OPTIMAL
        @warn "Lower-level problem for $(p_star) in $(year) terminated as $(termination_status(lower)) with every " *
              "solver setting tried (primal status $(primal_status(lower)))."
        # The lower level dispatches fixed capacities. It should be feasible with lost load and
        # curtailment allowed (see solve_lower_level!); where they're set to `never`, an IIS here
        # can show a capacity shortfall or surplus. Computing an IIS can be slow, so only the first
        # one for this IPP and year is written.
        path = joinpath(export_file_path, "iis_ipp_lower_$(p_star)_$(year).txt")
        if termination_status(lower) in (INFEASIBLE, INFEASIBLE_OR_UNBOUNDED) && !isfile(path)
            report_conflict(lower, path, "the lower-level model for IPP $(p_star) in $(year)")
        end
    end
    if ipp_opts.mppdc.check_lower_dual
        check_lower_level_dual(
            lower, solver, ipp, ipp_opts, model_data, delta_t, lower.ext[:balance_slacks], agents...,
        )
    end
    return lower
end

"Whether the lower-level model `lower` needed the `lower_only` slacks, so their costs can set its prices."
used_fallback_slacks(lower) = any(s.mode == "lower_only" for s in lower.ext[:balance_slacks])

"Each zone's price (\$/MWh) in the solved lower level, as a `Dict` from `(y, z, d, t)`."
function lower_level_prices(lower, model_data, delta_t)
    balance = lower[:Eq_primal_feasible_supplydemandbalance_lower]
    return Dict(
        (y, z, d, t) => dual(balance[y, z, d, t]) / (model_data.omega(d) * delta_t)
        for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
    )
end

"""
Build and solve the lower-level problem, first without the `lower_only` balance slacks and, if it's
infeasible, again with them (see `solve_with_fallback`). The model is added to `jump_model`.

Returns the model and the solver settings of its last solve. The model's slacks are in
`model.ext[:balance_slacks]`.
"""
function solve_lower_level!(
    jump_model, ipp, ipp_opts, model_data, delta_t,
    customers, der_aggregator, green_developer,
)
    solvers = [
        ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"],
        ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"],
    ]
    slacks, fallback_slacks = (
        balance_slacks(
            ipp_opts.mppdc, ipp, model_data, customers, der_aggregator, green_developer; with_lower_only,
        ) for with_lower_only in (false, true)
    )
    lower, solver = solve_with_fallback(solvers, slacks, fallback_slacks) do slacks, solver
        model = ipp_cap_lower(
            ipp, ipp_opts, model_data, delta_t, slacks,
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
    lower, solver, ipp, ipp_opts, model_data, delta_t, slacks,
    customers, der_aggregator, green_developer,
)
    lower_dual = ipp_cap_lower_dual(
        ipp, ipp_opts, model_data, delta_t, slacks,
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
The duality gap of the lower level in the solved upper level: its primal objective less its dual objective, with the
exact products of duals and capacity in place of the McCormick variables. No dispatch can cost less than the dual
objective, so the gap is the most that the upper level's dispatch can cost above the least-cost one.

Returns it in three units, each from the window's worst year: `dollars`, `relative` (a fraction of the primal
objective) and `per_mwh` (\$ per MWh of customers' load). The primal objective is net of tax credits, so it can be
near zero, and `relative` is then large whatever the gap. See `judge_gap`.
"""
function ipp_calc_duality_gap(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer
)
    (; y_E, y_C) = registered(WMDER_IPP)
    products = exact_products(WMDER_IPP, p_star)
    slacks = WMDER_IPP.ext[:balance_slacks]
    # Only one IPP is supported (#77); see git history for the earlier multi-IPP draft.
    gaps = map(model_data.index_y.elements) do y
        primal = value(lower_primal_objective(WMDER_IPP, ipp, model_data, delta_t, y_E, y_C, slacks, y))
        dual = value(
            lower_dual_objective(
                WMDER_IPP, ipp, p_star, model_data, customers, der_aggregator, green_developer,
                products, slacks, y,
            ),
        )
        dollars = primal - dual
        gap = (; dollars, relative = dollars / abs(primal), per_mwh = dollars / customer_load(customers, model_data, delta_t, y))
        @info "Lower level in $(y): primal objective $(primal), dual objective $(dual), duality gap $(describe_gap(gap))"
        return gap
    end

    ipp.current_year = first(model_data.index_y)

    return (;
        dollars = maximum(g.dollars for g in gaps),
        relative = maximum(g.relative for g in gaps),
        per_mwh = maximum(g.per_mwh for g in gaps),
    )
end

"Customers' load (MWh) in year `y`, before their DG."
customer_load(customers, model_data, delta_t, y) = sum(
    model_data.omega(d) * delta_t * customers.gamma(z, h) * customers.d_my(y, h, z, d, t)
    for (z, h) in model_data.index_z_h_map, d in model_data.index_d, t in model_data.index_t
)

"A duality gap (see `ipp_calc_duality_gap`) in words."
function describe_gap(gap)
    digits(x) = round(x; sigdigits = 3)
    return "$(digits(100 * gap.relative))% ($(digits(gap.dollars / 1e6)) M\$, $(digits(gap.per_mwh)) \$/MWh of load)"
end

"""
Whether a duality `gap` (see `ipp_calc_duality_gap`) is `:preferred`, `:acceptable` or `:too_large`. One that's small in
\$/MWh of load (`absolute_duality_gap`) is `:preferred`, whatever it is as a fraction.
"""
function judge_gap(gap, settings)
    small = gap.per_mwh <= settings.absolute_duality_gap
    (small || gap.relative <= settings.preferred_duality_gap) && return :preferred
    return gap.relative <= settings.acceptable_duality_gap ? :acceptable : :too_large
end

"Make the plan (retirements and builds) in the solved `upper` level p_star's plan in `ipp`."
function save_plan!(ipp, upper, p_star, model_data)
    for y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z
        ipp.x_R_my(y, p_star, k, z, :) .= value.(upper[:x_R][y, k, z])
    end
    for y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z
        ipp.x_C_my(y, p_star, k, z, :) .= value.(upper[:x_C][y, k, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z
        ipp.x_stor_R_my(y, p_star, s, z, :) .= value.(upper[:x_stor_R][y, s, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z
        ipp.x_stor_C_my(y, p_star, s, z, :) .= value.(upper[:x_stor_C][y, s, z])
    end
    return
end

function ipp_cap_save_results(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer, regulator, bounds_lower,
)
    save_plan!(ipp, WMDER_IPP, p_star, model_data)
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
    save_balance_slacks!(ipp.balance_slack_my, WMDER_IPP, model_data)
    save_balance_slacks!(ipp.balance_slack_lower_my, bounds_lower, model_data)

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
years; slacks not in `model` get zero.
"""
function save_balance_slacks!(param, model, model_data)
    in_model = Set(s.name for s in model.ext[:balance_slacks])
    for y in model_data.index_y, name in BALANCE_SLACK_NAMES, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        param(y, name, z, d, t, :) .= name in in_model ? value(model[name][y, z, d, t]) : 0.0
    end
    return
end
