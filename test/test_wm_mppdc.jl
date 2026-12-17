# Tests of the IPP's MPPDC on the small wholesale market case in small_wm_case.jl: the lower and
# upper level fit together, and a full run solves.

using Logging
using Test
import YAML

include("small_wm_case.jl")

"""
Set `case` up as the IPP sees it when it solves `year`, before the other agents have. In each year
before, the IPP has built and retired capacity, customers have adopted DER, and the DER aggregator
has taken on some of it.
"""
function start_year!(case, year)
    (; ipp, model_data, customers, der_aggregator) = case
    n_past = year - 2021
    for z in model_data.index_z
        for k in (:gas, :upv)
            ipp.x_R_cumu(:ipp1, k, z, :) .= 2.0 * n_past
        end
        for k in ipp.index_k_new
            ipp.x_C_cumu(:ipp1, k, z, :) .= 5.0 * n_past
        end
        ipp.x_stor_R_cumu(:ipp1, :battery, z, :) .= 1.0 * n_past
        ipp.x_stor_C_cumu(:ipp1, :battery, z, :) .= 3.0 * n_past
    end
    for past in 2021:(year - 1), (z, h) in model_data.index_z_h_map
        customers.x_DG_new(h, z, :BTMPV, :) .= 4.0
        customers.x_DG_new(h, z, :BTMStorage, :) .= 2.0
        HEM.record_der_builds!(customers, model_data, past, z, h; pv_stor = true)
        share = 0.1 * (past - 2020)
        der_aggregator.aggregation_level(Symbol(past), z, :) .= share
        ipp.x_E_my(:ipp1, z, :dera_pv, :) .= share * customers.total_pv_stor_capacity_my(Symbol(past), z, h, :BTMPV)
        ipp.x_stor_E_my(:ipp1, z, :der_aggregator, :) .= share * customers.total_pv_stor_capacity_my(Symbol(past), z, h, :BTMStorage)
    end
    if year > 2021
        customers.current_year = der_aggregator.current_year = Symbol(year - 1)
    end
    model_data.index_y.elements = [Symbol(year)]
    return
end

"The other agents the IPP's models read, in the order the model builders take them."
other_agents(case) = (case.customers, case.der_aggregator, case.green_developer)

"The solved lower level, with the `lower_only` slacks if it's infeasible without them."
solve_lower(case) = first(HEM.solve_lower_level!(
    [], case.ipp, case.ipp_opts, case.model_data, SMALL_WM_DELTA_T, other_agents(case)...,
))

"""
Solve the upper level with the IPP held to its current plan (no new builds or retirements) and no
objective, so the result only says whether that plan is feasible.
"""
function solve_upper_at_current_plan(case, bounds)
    (; ipp, ipp_opts, model_data, regulator) = case
    slacks = HEM.balance_slacks(ipp_opts.mppdc, ipp, model_data, other_agents(case)...; with_lower_only = false)
    upper = HEM.ipp_cap_upper(
        bounds, slacks, ipp, ipp_opts, :ipp1, model_data, SMALL_WM_DELTA_T, regulator, other_agents(case)...;
        max_build = ipp_opts.mppdc.max_build,
    )
    for name in (:x_R, :x_C, :x_stor_R, :x_stor_C), x in upper[name]
        fix(x, 0.0; force = true)
    end
    @objective(upper, Min, 0)
    set_optimizer(upper, optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false))
    optimize!(upper)
    return upper
end

"The objective of the hand-written dual of `lower`."
function lower_dual_objective(case, lower)
    solver = case.ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"]
    lower_dual = HEM.ipp_cap_lower_dual(
        case.ipp, case.ipp_opts, case.model_data, SMALL_WM_DELTA_T, lower.ext[:balance_slacks],
        other_agents(case)..., solver,
    )
    optimize!(lower_dual)
    return objective_value(lower_dual)
end

"`MPPDCSettings` with every balance slack in the same mode."
slack_modes(mode) = (;
    lost_load = mode, curtail_exports = mode, curtail_green_tech = mode, curtail_imports = mode, curtail_dg = mode,
)

@testset "the lower level's solution is feasible in the upper level: $year, slacks $mode" for
    year in 2021:2023, mode in ("never", "always")

    case = small_wm_case(; slack_modes(mode)...)
    start_year!(case, year)
    lower = solve_lower(case)
    @test termination_status(lower) == OPTIMAL
    @test lower_dual_objective(case, lower) ≈ objective_value(lower)

    # bounds of 0.01%: little but the lower level's own prices and duals fits
    for rule in HEM.BOUND_RULES
        bounds = HEM.mccormick_bounds(lower, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T; rule, size = 1e-4)
        upper = solve_upper_at_current_plan(case, bounds)
        @test termination_status(upper) == OPTIMAL
        gap = HEM.ipp_calc_duality_gap(upper, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T, other_agents(case)...)
        @test gap.relative ≈ 0 atol = 1e-6
    end
end

@testset "the supply curve keeps existing and new units of the same technology apart" begin
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, 2022)
    lower = solve_lower(case)
    y, z, d, t = Symbol(2022), :z1, :d1, :t24
    curve = HEM.supply_curve(lower, HEM.zone_units(ipp, model_data, y, z), d, t)
    existing, new = value(lower[:y_E][y, :ipp1, :gas, z, d, t]), value(lower[:y_C][y, :ipp1, :gas, z, d, t])
    @test !isapprox(existing, new; atol = 1.0)
    @test existing in [u.used for u in curve]
    @test new in [u.used for u in curve]
end

@testset "the supply curve of one hour, worked out by hand" begin
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, 2021)
    lower = solve_lower(case)
    units(z) = HEM.zone_units(ipp, model_data, Symbol(2021), z)
    in_use(z) = sort([(u.cost, round(u.used; digits = 3), round(u.spare; digits = 3)) for u in HEM.supply_curve(lower, units(z), :d1, :t08) if u.used + u.spare > 1e-3])
    # At t08 there's no sun. z1 needs 80 MW plus 5 of exports, and sends z2 all its line can take, 40 MW.
    # Its nuclear ($10) runs at its full 30 MW, and its gas ($30) makes the other 95 of 150 MW.
    @test in_use(:z1) == [(10.0, 30.0, 0.0), (30.0, 95.0, 55.0)]
    # z2 needs 50 MW less 3 of imports, and its gas ($35) makes the 7 MW that the line can't bring
    @test in_use(:z2) == [(35.0, 7.0, 53.0)]

    # any price is between the costs of PV and z2's gas, unless an `always` slack goes further
    function limits(; settings...)
        with_settings = small_wm_case(; settings...)
        start_year!(with_settings, 2021)
        return HEM.price_limits(solve_lower(with_settings), Dict(z => units(z) for z in model_data.index_z), model_data)
    end
    @test limits(curtail_green_tech = "never") == (0.0, 35.0)
    @test limits() == (-20.0, 35.0)  # curtailing green tech costs $20/MWh
    @test limits(curtail_green_tech = "never", lost_load = "always") == (0.0, 10_000.0)

    # a technology that's all retired can't set a price
    running = count(u -> u.can_run, units(:z2))
    ipp.x_R_cumu(:ipp1, :gas, :z2, :) .= 60.0
    @test count(u -> u.can_run, units(:z2)) == running - 1
end

@testset "storage duals are what storage would earn: $year" for year in 2021:2023
    # The expressions that storage_window's bounds start from, on a solved lower level (see its docstring)
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, year)
    lower = solve_lower(case)
    (; prices, storage) = HEM.lower_level_duals(lower, ipp, :ipp1, model_data, SMALL_WM_DELTA_T)
    y, times = Symbol(year), model_data.index_t.elements
    for (E, rte) in (("E", ipp.rte_stor_E_my), ("C", ipp.rte_stor_C_my)), z in model_data.index_z, d in model_data.index_d
        eff, days = rte(y, :ipp1, z, :battery), model_data.omega(d)
        # the first hour's constraints have their own names
        constraint(name, t) = lower[Symbol("Eq_primal_feasible_", name, "_", E, t == times[1] ? "_0" : "", "_lower")][y, :ipp1, :battery, z, d, t]
        # in $/MWh: limits on stored energy are per MWh, the others per MW
        of_power(name, t) = storage[Symbol(name)](y, :battery, z, d, t) / (days * SMALL_WM_DELTA_T)
        of_energy(name, t) = storage[Symbol(name)](y, :battery, z, d, t) / days
        pi_discharge(t) = dual(constraint("discharge_energy_upper_bound", t)) / days
        V(t) = -dual(constraint("energy", t)) / days

        for (i, t) in enumerate(times)
            P = prices[y, z, d, t]
            discharging = of_power("theta_$(E)_discharge", t) + pi_discharge(t) + of_power("kappa_$E", t) / eff
            charging = of_power("theta_$(E)_charge", t) + of_energy("pi_$(E)_charge", t) + of_power("kappa_$E", t)
            @test discharging >= P - V(t) / eff - 1e-6
            @test charging >= V(t) - P - 1e-6
            # equal where storage runs: then the duals are exactly what it earns
            value(lower[Symbol("discharge_", E)][y, :ipp1, :battery, z, d, t]) > 1e-6 && @test discharging ≈ P - V(t) / eff atol = 1e-6
            value(lower[Symbol("charge_", E)][y, :ipp1, :battery, z, d, t]) > 1e-6 && @test charging ≈ V(t) - P atol = 1e-6
            rise = i == length(times) ? -V(t) : V(times[i + 1]) - V(t) + pi_discharge(times[i + 1]) - of_energy("pi_$(E)_charge", times[i + 1])
            @test of_energy("theta_$(E)_energy", t) >= rise - 1e-6
        end
    end
end

@testset "the bounds hold optimal duals at any prices in their ranges: $rule" for rule in HEM.BOUND_RULES
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, 2022)
    ipp.x_C_cumu(:ipp1, :gas, :z1, :) .= 20.0  # enough capacity for the year
    lower = solve_lower(case)
    bounds = HEM.mccormick_bounds(lower, ipp, :ipp1, model_data, SMALL_WM_DELTA_T; rule, size = 0.3)
    # With its prices fixed, the lower level's dual finds the best other duals at those prices
    lower_dual = HEM.ipp_cap_lower_dual(
        ipp, case.ipp_opts, model_data, SMALL_WM_DELTA_T, lower.ext[:balance_slacks], other_agents(case)...,
        case.ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"],
    )
    "Solve it with every dual in `MCCORMICK_TERMS` between `low` and `high`, functions of its term and index."
    function best_objective(low, high)
        for term in HEM.MCCORMICK_TERMS, i in Iterators.product(
            model_data.index_y, getfield(ipp, term.index), model_data.index_z, model_data.index_d, model_data.index_t,
        )
            x = lower_dual[Symbol(term.name, "_lower")][i[1], :ipp1, i[2:end]...]
            set_lower_bound(x, low(term, i))
            set_upper_bound(x, high(term, i))
        end
        optimize!(lower_dual)
        @test termination_status(lower_dual) == OPTIMAL
        return objective_value(lower_dual)
    end
    # every mix of the highest and lowest prices across the day
    times = model_data.index_t.elements
    for ends in Iterators.product(fill((:L, :U), length(times))...)
        for z in model_data.index_z, d in model_data.index_d, (t, side) in zip(times, ends)
            price = getfield(bounds.price, side)(Symbol(2022), z, d, t)
            fix(lower_dual[:miu_lower][Symbol(2022), z, d, t], price * model_data.omega(d) * SMALL_WM_DELTA_T; force = true)
        end
        unbounded = best_objective((term, i) -> 0.0, (term, i) -> 1e9)
        bounded = best_objective((term, i) -> bounds.windows[term.name].L(i...), (term, i) -> bounds.windows[term.name].U(i...))
        @test bounded ≈ unbounded rtol = 1e-6
    end
end

@testset "a storage dual can be the whole price, not just a difference between prices" begin
    # Storage starts the day with more energy than it can sell, so stored energy is worth 0
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, 2021)
    ipp.stor_duration_existing(:battery, :) .= 40.0  # hours
    for z in model_data.index_z, d in model_data.index_d
        ipp.initial_energy_existing_my(Symbol(2021), :ipp1, :battery, z, d, :) .= 400.0  # MWh
    end
    lower = solve_lower(case)
    bounds = HEM.mccormick_bounds(lower, ipp, :ipp1, model_data, SMALL_WM_DELTA_T; rule = "price", size = 0.02)
    (; prices, storage) = HEM.lower_level_duals(lower, ipp, :ipp1, model_data, SMALL_WM_DELTA_T)
    y, z, d, t = Symbol(2021), :z1, :d1, :t24
    @test prices[y, z, d, t] ≈ 30
    @test minimum(prices[y, z, d, tt] for tt in model_data.index_t) > 1  # so the spread isn't from a price of 0
    per_mwh(name) = storage[name](y, :battery, z, d, t) / (model_data.omega(d) * SMALL_WM_DELTA_T)
    @test per_mwh(:theta_E_discharge) + per_mwh(:kappa_E) / 0.85 ≈ 30
    @test HEM.largest_price_spread(bounds.price, model_data, y, z, d) ≈ 30 * 1.02
end

@testset "the bounds leave room for the prices and duals of a nearby plan: $year" for year in 2021:2023
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, year)
    ipp.x_C_cumu(:ipp1, :gas, :z1, :) .= 20.0  # enough capacity for every year
    bounds(size) = HEM.mccormick_bounds(
        solve_lower(case), ipp, :ipp1, model_data, SMALL_WM_DELTA_T; rule = "supply_curve", size,
    )
    loose, tight = bounds(0.3), bounds(1e-4)
    # enough new PV and storage to change the prices
    for z in model_data.index_z
        ipp.x_C_cumu(:ipp1, :upv, z, :) .+= 10.0
        ipp.x_stor_C_cumu(:ipp1, :battery, z, :) .+= 10.0
    end
    @test termination_status(solve_upper_at_current_plan(case, loose)) == OPTIMAL
    @test termination_status(solve_upper_at_current_plan(case, tight)) == INFEASIBLE
end

@testset "a lower level short of capacity solves with lost load" begin
    case = small_wm_case()
    start_year!(case, 2021)
    case.customers.d_my.values .*= 2
    lower = @test_logs (:warn, r"Solving it again with the lower_only slacks: lost_load") match_mode = :any solve_lower(case)
    @test termination_status(lower) == OPTIMAL
    @test sum(value, lower[:lost_load]) > 0
    @test lower_dual_objective(case, lower) ≈ objective_value(lower)

    # the IPP isn't held to the shortage prices: they can fall to the cost of a running unit
    prices = HEM.lower_level_prices(lower, case.model_data, SMALL_WM_DELTA_T)
    short = argmax(prices)
    @test prices[short...] > 1000
    for rule in HEM.BOUND_RULES
        bounds = HEM.mccormick_bounds(lower, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T; rule, size = 0.1)
        @test bounds.price.L(short...) < bounds.price.U(short...) < 50
    end
end

@testset "each equilibrium iteration saves the IPP's response to the current load (#71)" begin
    case = small_wm_case()
    (; ipp, ipp_opts, model_data, hem_opts, store, customers) = case
    model_data.index_y.elements = [Symbol(2021)]
    load = copy(customers.d_my.values)
    # whatever the gaps, they can't keep falling with each change in load
    for scale in (1.0, 1.1, 0.9)
        customers.d_my.values .= scale .* load
        HEM.solve_agent_problem!(
            ipp, ipp_opts, model_data, hem_opts, store, 1, 1, [], mktempdir(), true, false,
        )
        y = Symbol(2021)
        for d in model_data.index_d, t in model_data.index_t
            supply = sum(
                sum(ipp.y_E_my(y, :ipp1, k, z, d, t) for k in ipp.index_k_existing) +
                sum(ipp.y_C_my(y, :ipp1, k, z, d, t) for k in ipp.index_k_new) +
                sum(
                    ipp.discharge_E_my(y, :ipp1, s, z, d, t) - ipp.charge_E_my(y, :ipp1, s, z, d, t)
                    for s in ipp.index_stor_existing
                ) +
                sum(
                    ipp.discharge_C_my(y, :ipp1, s, z, d, t) - ipp.charge_C_my(y, :ipp1, s, z, d, t)
                    for s in ipp.index_stor_new
                ) for z in model_data.index_z
            )
            demand = sum(HEM.net_demand(ipp, model_data, other_agents(case)..., y, z, d, t) for z in model_data.index_z)
            @test supply ≈ demand atol = 1e-3
        end
    end
end

"The IPP's problem in `year`, as `decide_plan` and `confirm_plan` take it."
mppdc_problem(case, year) = (;
    case.ipp, case.ipp_opts, p_star = :ipp1, case.model_data, delta_t = SMALL_WM_DELTA_T, case.regulator,
    agents = other_agents(case), jump_model = [], year, export_file_path = mktempdir(),
)

@testset "the most profitable plan is kept, at the lower level's prices" begin
    case = small_wm_case()
    (; ipp, model_data) = case
    start_year!(case, 2022)
    problem = mppdc_problem(case, 2022)
    tries = HEM.decide_plan(problem)
    @test length(tries) == 2
    @test !isapprox(tries[1].profit, tries[2].profit; rtol = 1e-3)  # so there is something to choose
    best = argmax(t -> t.profit, tries)
    # the checked profit leaves out what the upper level's bounds let it add to prices
    @test best.profit < objective_value(best.upper)

    @test HEM.confirm_plan(problem, tries) === best
    @test sum(ipp.x_C_my(Symbol(2022), :ipp1, k, z) for k in ipp.index_k_new, z in model_data.index_z) ≈
          sum(value, best.upper[:x_C]) atol = 0.05
    for ((y, z, d, t), price) in best.duals.prices
        @test ipp.LMP_my(y, z, d, t) ≈ price atol = 0.02 * max(abs(price), 10) + 1e-3
    end

    # With the plan held, the envelopes are drawn around it, so the gap is almost 0, even with loose price bounds.
    # Without that, it's about 0.3% with the confirming solve's bounds and 5% with these.
    loose = HEM.mccormick_bounds(best.lower, ipp, :ipp1, model_data, SMALL_WM_DELTA_T; rule = "price", size = 0.3, best.duals)
    for upper in (last(problem.jump_model), HEM.solve_upper(problem, loose; plan = best.upper))
        gap = HEM.ipp_calc_duality_gap(upper, ipp, :ipp1, model_data, SMALL_WM_DELTA_T, other_agents(case)...)
        @test gap.relative ≈ 0 atol = 1e-4
    end

    # a plan that can't meet load isn't a candidate, however profitable
    short = merge(best, (; meets_load = false, profit = Inf))
    @test HEM.confirm_plan(problem, [short, tries...]) === best
    @test_throws r"no plan meets load" HEM.confirm_plan(problem, [short])
end

@testset "a plan's profit is at the optimal prices that earn the IPP the least" begin
    case = small_wm_case()
    start_year!(case, 2022)
    problem = mppdc_problem(case, 2022)
    try_ = first(HEM.decide_plan(problem))
    HEM.save_plan!(case.ipp, try_.upper, :ipp1, case.model_data)
    profit(duals) = HEM.profit_at_lower_level(
        try_.upper, try_.lower, duals.prices, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T, case.green_developer,
    )
    returned = HEM.lower_level_duals(try_.lower, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T)
    @test profit(try_.duals) == try_.profit <= profit(returned) * (1 + 1e-4)

    # both are optimal: the whole problem solves at this plan with tight bounds around either
    for duals in (returned, try_.duals)
        bounds = HEM.mccormick_bounds(
            try_.lower, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T; rule = "price", size = 1e-3, duals,
        )
        @test HEM.is_solved(HEM.solve_upper(problem, bounds; plan = try_.upper))
    end

    # starting from other optimal prices gives the same profit
    cheaper_first = HEM.lowest_profit_duals(problem, solve_lower(case))
    @test profit(cheaper_first) ≈ try_.profit rtol = 1e-4
end

@testset "plans that can't be decided or confirmed stop the run" begin
    # the IPP can't build enough for twice the load, however wide the bounds
    case = small_wm_case(; max_build = 1.0, decide_bound_sizes = [0.3], max_iter = 2)
    start_year!(case, 2021)
    case.customers.d_my.values .*= 2
    @test_logs (:info, r"bounds of size 0.3") (:info, r"bounds of size 0.6") match_mode = :any begin
        @test_throws r"did not solve in any of 2 tries" HEM.decide_plan(mppdc_problem(case, 2021))
    end

    # No plan solves near prices of $10, which don't cover gas's cost. So each plan is tried with wider bounds,
    # and then the next plan is.
    case = small_wm_case()
    start_year!(case, 2022)
    problem = mppdc_problem(case, 2022)
    tries = map(HEM.decide_plan(problem)) do t
        merge(t, (; duals = HEM.LowerLevelDuals(Dict(i => 10.0 for i in keys(t.duals.prices)), t.duals.storage)))
    end
    first_, second = sort(tries; by = t -> -t.profit)
    attempts = [(:warn, Regex("try $(t.number)'s plan \\(bound size $(size),")) for t in (first_, second) for size in (0.02, 0.04, 0.08)]
    @test_logs attempts... match_mode = :any begin
        @test_throws r"none of 2 plans could be confirmed" HEM.confirm_plan(problem, tries)
    end
end

@testset "log_turnover warns about capacity replaced, per year" begin
    case = small_wm_case()
    (; ipp, model_data) = case
    problem = mppdc_problem(case, 2021)
    fleet = sum(ipp.x_E_my(:ipp1, z, k) for k in ipp.index_k_existing, z in model_data.index_z) +
            sum(ipp.x_stor_E_my(:ipp1, z, s) for s in ipp.index_stor_existing, z in model_data.index_z)
    function plan!(year; built, retired)
        model_data.index_y.elements = [year]
        ipp.x_C_my(year, :ipp1, :gas, :z1, :) .= built * fleet
        ipp.x_R_my(year, :ipp1, :gas, :z1, :) .= retired * fleet
    end

    # builds alone, as for load growth, replace nothing
    plan!(Symbol(2021); built = 0.3, retired = 0.0)
    @test_logs (:info, r"builds 30.0%, so it replaces 0.0%") HEM.log_turnover(problem, 0.05)
    plan!(Symbol(2021); built = 0.3, retired = 0.1)
    @test_logs (:warn, r"replaces 10.0% in 1 year\(s\). That is a lot") HEM.log_turnover(problem, 0.06)
    # in a run that skips 2022, 2023 covers two years
    model_data.index_y_fix.elements = [Symbol(2021), Symbol(2023)]
    plan!(Symbol(2023); built = 0.3, retired = 0.1)
    @test_logs (:info, r"replaces 10.0% in 2 year") HEM.log_turnover(problem, 0.06)
end

@testset "a full run solves every year, without shortage prices: $rule" for rule in HEM.BOUND_RULES
    # after 2021's retirements, the first lower levels of 2022 and 2023 are short of capacity
    case = small_wm_case(; bound_rule = rule)
    logger = global_logger()
    output_dir = try
        run_hem(
            case.input_dir, case.hem_opts;
            agent_options = case.agent_options, jump_model = [], delta_t = SMALL_WM_DELTA_T,
        )
    finally
        global_logger(logger)  # run_hem replaces it
    end
    info = YAML.load_file(joinpath(output_dir, "run_info.yaml"))
    @test info["status"] == "complete"
    @test info["last_completed_year"] == 2023
    # the customers and the DER aggregator do something, so the IPP sees their decisions
    saved(file, column) = HEM.CSV.File(joinpath(output_dir, file))[column]
    @test sum(saved("x_DG.csv", :Capacity_MW)) > 0
    @test sum(saved("dera_aggregation_perc.csv", :aggregation_perc)) > 0
    # the costliest generation is $35/MWh; undelivered exports cost $1,000 and lost load $10,000
    @test occursin("Solving it again with the lower_only slacks", read(joinpath(output_dir, "run_hem.log"), String))
    @test maximum(saved("LMP.csv", :MarginalCost)) < 40
end
