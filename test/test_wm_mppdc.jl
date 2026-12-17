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

    # McCormick windows of 1%: little but the lower level's own duals fits
    bounds = HEM.get_mccormick_bounds(lower, case.ipp, :ipp1, case.model_data; bound_size = 0.01)
    upper = solve_upper_at_current_plan(case, bounds)
    @test termination_status(upper) == OPTIMAL
    gap = HEM.ipp_calc_duality_gap(upper, case.ipp, :ipp1, case.model_data, SMALL_WM_DELTA_T, other_agents(case)...)
    @test gap ≈ 0 atol = 1e-6
end

@testset "bounds from the previous year's duals make the upper level infeasible (#62)" begin
    case = small_wm_case()
    bounds(lower; settings...) = HEM.get_mccormick_bounds(lower, case.ipp, :ipp1, case.model_data; settings...)
    # the dual of new PV's output limit, where existing PV sets a price of 0
    new_pv = (Symbol(2023), :upv, :z2, :d1, :t16)
    tax_credit = 15 * 200 * SMALL_WM_DELTA_T

    start_year!(case, 2022)
    bounds(solve_lower(case); bound_size = 0.3)
    start_year!(case, 2023)
    from_2022 = bounds(nothing; bound_size = 0.9, skip_lower = true)
    @test from_2022[:lambda].U(new_pv...) < tax_credit
    @test termination_status(solve_upper_at_current_plan(case, from_2022)) == INFEASIBLE

    from_2023 = bounds(solve_lower(case); bound_size = 0.3)
    @test from_2023[:lambda].L(new_pv...) < tax_credit < from_2023[:lambda].U(new_pv...)
    @test termination_status(solve_upper_at_current_plan(case, from_2023)) == OPTIMAL
end

@testset "a lower level short of capacity solves with lost load" begin
    case = small_wm_case()
    start_year!(case, 2021)
    case.customers.d_my.values .*= 2
    lower = @test_logs (:warn, r"Solving it again with the lower_only slacks: lost_load") match_mode = :any solve_lower(case)
    @test termination_status(lower) == OPTIMAL
    @test sum(value, lower[:lost_load]) > 0
    @test lower_dual_objective(case, lower) ≈ objective_value(lower)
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

@testset "a full run solves every year, without shortage prices" begin
    # After 2021's retirements, the first lower levels of 2022 and 2023 are short of capacity. The
    # gaps that follow are under 10%, so only those bounds make the iteration go on.
    case = small_wm_case(; preferred_duality_gap = 0.1)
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
    @test maximum(saved("LMP.csv", :MarginalCost)) < 100
end
