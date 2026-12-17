# Tests of the MPPDC helpers: the settings checks, the balance slacks (lost load and
# curtailment), the remaining-capacity check, IIS reports, and the end-of-year result check.
# Models are solved with HiGHS, or use MOI's MockOptimizer to set a termination status without
# solving.

using Test
using JuMP
using HiGHS
using HolisticElectricityModel
const HEM = HolisticElectricityModel
const MOI = JuMP.MOI

"A JuMP model whose termination status is `status`, without solving anything."
function model_with_status(status)
    mock = MOI.Utilities.MockOptimizer(MOI.Utilities.Model{Float64}())
    model = direct_model(mock)
    MOI.set(mock, MOI.TerminationStatus(), status)
    return model
end

"""
An infeasible model, solved with HiGHS. Its IIS is `too_big` (x ≥ 2) with the bounds on x;
`unrelated` is not part of it.
"""
function infeasible_model()
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, 0 <= x <= 1)
    @variable(model, y >= 0)
    @constraint(model, too_big, x >= 2)
    @constraint(model, unrelated, y <= 10)
    optimize!(model)
    return model
end

@testset "IPPOptions checks its MPPDC settings" begin
    # the same checks as the IPPGroup.mppdc config section, including those across settings
    ipp_options(; settings...) = IPPOptions(MPPDCMERTransStorage(), Dict(); mppdc = MPPDCSettings(; settings...))
    @test ipp_options(max_build = 1000.0).mppdc.max_build == 1000.0
    @test_throws r"decide_bound_sizes: 0.0 is not > 0" ipp_options(decide_bound_sizes = [0.3, 0.0])
    @test_throws r"decide_bound_sizes: must have at least one entry" ipp_options(decide_bound_sizes = Float64[])
    # sizes this wide are allowed, with a warning
    @test_logs (:warn, r"decide_bound_sizes has sizes above 1.0: 1.5\.") ipp_options(decide_bound_sizes = [1.5, 0.3])
    @test_logs (:warn, r"confirm_bound_size \(0.2\) is above 0.1") ipp_options(confirm_bound_size = 0.2)
    @test_logs ipp_options()  # none with the defaults
    @test_throws r"max_iter \(1\) is less than the number of decide_bound_sizes \(2\)" ipp_options(max_iter = 1)
    @test_throws r"acceptable_duality_gap \(0.2\) is less than preferred_duality_gap \(0.3\)" ipp_options(
        preferred_duality_gap = 0.3,
    )
    @test_throws r"curtail_dg: \"sometimes\" is not one of never, lower_only, always" ipp_options(curtail_dg = "sometimes")
    # lost load has no limit, so it can't be a credit; curtailment, which has one, can
    @test_throws r"value_of_lost_load" ipp_options(value_of_lost_load = -1.0)
    @test ipp_options(dg_curtailment_cost = -1.0).mppdc.dg_curtailment_cost == -1.0
end

"""
One zone and customer group, as the IPP sees them when it solves 2022, before the customers and
the DER aggregator have. Hour t1 exports 5 MW and t2 imports 3 MW. Losses are 10%. Values only
the wrong year would give are different, or NaN.
"""
function one_zone_in_2022()
    year(y) = parse(Int, string(y))
    z_h_map = HEM.DimensionSet{2}(
        "index_z_h_map", "", "", (HEM.Dimension("index_z", [:z1]), HEM.Dimension("index_h", [:h1])), [(:z1, :h1)],
    )
    model_data = (index_y_fix = Symbol.(2020:2022), index_z_h_map = z_h_map, year = year)
    # eximport_my is net export
    ipp = (eximport_my = (y, z, d, t) -> t == :t1 ? 5.0 : -3.0, rho_C_my = (p, j, z, d, t) -> 0.4, loss_dist = 0.1)
    customers = (
        current_year = Symbol(2021),
        index_m = [:BTMPV, :BTMStorage],
        gamma = (z, h) -> 1.0,
        d_my = (y, h, z, d, t) -> year(y) == 2022 ? 100.0 : 90.0,
        rho_DG = (h, m, z, d, t) -> m == :BTMPV ? 0.5 : 0.0,
        # existing PV goes from 20 to 32 MW in 2022; 6 MW were adopted in 2020 and 10 MW in 2021
        x_DG_new_my = (y, h, z, m) -> Dict(2020 => 6.0, 2021 => 10.0, 2022 => 0.0)[year(y)],
        # 2 of 2020's 6 MW and 4 of 2021's 10 MW came with storage
        x_pv_stor_new_my = (y, h, z, m) -> Dict(2020 => 2.0, 2021 => 4.0, 2022 => NaN)[year(y)],
        total_der_capacity_my = (y, z, h, m) -> Dict(2020 => 26.0, 2021 => 36.0, 2022 => 48.0)[year(y)],
        total_pv_stor_capacity_my = (y, z, h, m) -> year(y) == 2021 ? 8.0 : 9.0,
    )
    # dispatches a quarter of the 8 MW of PV that had storage in 2021
    der_aggregator = (current_year = Symbol(2021), aggregation_level = (y, z) -> year(y) == 2021 ? 0.25 : NaN)
    green_developer = (index_j = [:wind], green_tech_buildout_my = (y, j, z, h) -> year(y) == 2022 ? 0.0 : 50.0)
    return (; ipp, model_data, customers, der_aggregator, green_developer)
end

@testset "the lower level's retry tolerance is passed to the solver" begin
    config = HEM.IPPGroupConfig(;
        ipp_algorithm = "MPPDCMERTransStorage",
        mppdc = MPPDCSettings(lower_retry_feasibility_tol = 1e-5),
    )
    for (solver, parameter) in [(:Gurobi, "FeasibilityTol"), (:Xpress, "FEASTOL")]
        retry = IPPOptions(config, solver).solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"]
        @test (MOI.RawOptimizerAttribute(parameter) => 1e-5) in retry.attributes.params
    end
end

@testset "net demand: the solve year's resources and all adoption so far" begin
    (; ipp, model_data, customers, der_aggregator, green_developer) = one_zone_in_2022()
    hour(t) = (Symbol(2022), :z1, :d1, t)

    customer_load = 100 - 0.5 * (48 - 0.25 * 8) * 1.1
    @test HEM.net_customer_load(ipp, model_data, customers, der_aggregator, hour(:t1)...) ≈ customer_load
    # net exports add to it, and the output of 100 MW of green subscriptions meets some of it
    demand(t) = HEM.net_demand(ipp, model_data, customers, der_aggregator, green_developer, hour(t)...)
    @test demand(:t1) ≈ customer_load + 5 - 0.4 * 100
    @test demand(:t2) ≈ customer_load - 3 - 0.4 * 100
end

@testset "balance slacks: limits and modes" begin
    (; ipp, model_data, customers, der_aggregator, green_developer) = one_zone_in_2022()
    slacks(with_lower_only; settings...) = HEM.balance_slacks(
        MPPDCSettings(; settings...), ipp, model_data, customers, der_aggregator, green_developer; with_lower_only,
    )
    names(slacks) = [s.name for s in slacks]
    limits(name; settings...) = [
        only(s for s in slacks(true; settings...) if s.name == name).limit(Symbol(2022), :z1, :d1, t) for t in (:t1, :t2)
    ]

    # curtailment is limited to what net demand takes as injected
    @test limits(:curtail_exports) == [5, 0]
    @test limits(:curtail_imports) == [0, 3]
    @test limits(:curtail_green_tech) ≈ fill(0.4 * 100, 2)
    @test limits(:curtail_dg) ≈ fill(0.5 * (48 - 0.25 * 8) * 1.1, 2)
    # only PV adopted from a given year on, also less what the aggregator dispatches
    @test limits(:curtail_dg; dg_curtailable_from_year = 2021) ≈ fill(0.5 * (10 - 0.25 * 4) * 1.1, 2)
    @test limits(:curtail_dg; dg_curtailable_from_year = 2000) ≈ fill(0.5 * (16 - 0.25 * 6) * 1.1, 2)
    @test limits(:curtail_dg; dg_curtailable_from_year = 2022) == [0, 0]

    # lost load and undelivered exports add supply; curtailment removes it
    @test Dict(s.name => s.sign for s in slacks(true)) == Dict(
        :lost_load => 1, :curtail_exports => 1, :curtail_green_tech => -1, :curtail_imports => -1, :curtail_dg => -1,
    )
    # without the lower_only slacks, only green tech's is left by default
    @test names(slacks(false)) == [:curtail_green_tech]
    @test names(slacks(false; lost_load = "always", curtail_green_tech = "never")) == [:lost_load]
    @test :curtail_green_tech ∉ names(slacks(true; curtail_green_tech = "never"))
end

@testset "balance slacks: solve_with_fallback" begin
    # a generator of at most 6 MW, and lost load if it's in the model's slacks, meet demand
    lost_load = HEM.BalanceSlack(:lost_load, "lower_only", 1.0, 100.0, nothing)
    function solve(demand; solvers = [:default, :presolve], fallback_slacks = [lost_load])
        tried = []
        model, solver = HEM.solve_with_fallback(solvers, HEM.BalanceSlack[], fallback_slacks) do slacks, solver
            push!(tried, (length(slacks), solver))
            model = Model(HiGHS.Optimizer)
            set_silent(model)
            @variable(model, 0 <= g <= 6)
            @variable(model, 0 <= unserved <= (isempty(slacks) ? 0 : Inf))
            @constraint(model, g + unserved == demand)
            optimize!(model)
            return model
        end
        return termination_status(model), solver, tried
    end
    # feasible, even if only just: the slack is never added
    @test solve(6.0) == (MOI.OPTIMAL, :default, [(0, :default)])
    # infeasible with every solver setting: solved with the slack
    @test_logs (:info, r"Retrying") (:warn, r"lower_only slacks: lost_load") begin
        @test solve(10.0) == (MOI.OPTIMAL, :default, [(0, :default), (0, :presolve), (1, :default)])
    end
    # infeasible, with no lower_only slacks to add
    @test solve(10.0; fallback_slacks = HEM.BalanceSlack[]) ==
          (MOI.INFEASIBLE, :presolve, [(0, :default), (0, :presolve)])
end

@testset "balance slacks: primal and dual" begin
    # One zone and hour: a generator (6 MW, $1/MWh), lost load ($100/MWh) and two kinds of
    # curtailment (4 MW at $2/MWh, 8 MW at $3/MWh) meet net demand D. The generator's part of the
    # primal and dual is written here and the slacks' part comes from the helpers.
    years, hour = [:y1], (:y1, :z1, :d1, :t1)
    days, delta_t = 5.0, 2.0
    model_data = (index_z = [:z1], index_d = [:d1], index_t = [:t1], omega = d -> days)
    slacks = [
        HEM.BalanceSlack(:lost_load, "always", 1.0, 100.0, nothing),
        HEM.BalanceSlack(:curtail_imports, "always", -1.0, 2.0, (y, z, d, t) -> 4.0),
        HEM.BalanceSlack(:curtail_dg, "always", -1.0, 3.0, (y, z, d, t) -> 8.0),
    ]
    function solve(D)
        primal = Model(HiGHS.Optimizer)
        set_silent(primal)
        @variable(primal, 0 <= g <= 6)
        supply = HEM.add_balance_slacks!(primal, slacks, years, model_data; name_suffix = "")
        @constraint(primal, g + supply(hour...) == D)
        @expression(primal, slack_cost, HEM.balance_slack_cost(primal, slacks, model_data, delta_t, :y1))
        @objective(primal, Min, days * delta_t * g + slack_cost)
        optimize!(primal)

        dual = Model(HiGHS.Optimizer)
        set_silent(dual)
        @variable(dual, miu[years, [:z1], [:d1], [:t1]])
        @variable(dual, eta >= 0)
        @constraint(dual, days * delta_t - miu[hour...] + eta >= 0)
        HEM.add_balance_slack_duals!(dual, slacks, years, model_data, delta_t, miu; name_suffix = "")
        @expression(dual, slack_limits, HEM.balance_slack_dual_objective(dual, slacks, model_data, :y1))
        @objective(dual, Max, miu[hour...] * D - 6 * eta + slack_limits)
        optimize!(dual)

        # The generator's profit, directly and as upper_objective writes it: the dual objective
        # without the generator's own capacity term, less all operating costs.
        cost = days * delta_t * value(g)
        profit = value(miu[hour...]) * value(g) - cost
        linearized = value(miu[hour...]) * D + value(slack_limits) - cost - value(slack_cost)
        return (; primal = objective_value(primal), dual = objective_value(dual), profit, linearized)
    end
    @testset "$(case)" for (case, D, cost) in [
        ("no slack used", 3.0, 3 * 1),
        ("shortfall: lost load", 10.0, 6 * 1 + 4 * 100),
        ("surplus: the cheaper curtailment at its limit", -5.0, 4 * 2 + 1 * 3),
    ]
        result = solve(D)
        @test result.primal ≈ days * delta_t * cost
        @test result.dual ≈ result.primal
        @test result.linearized ≈ result.profit atol = 1e-6
    end
end

@testset "balance slacks: save_balance_slacks!" begin
    y2021, y2022 = Symbol("2021"), Symbol("2022")
    model_data = (
        index_y = [y2022], index_z = [:z1], index_d = [:d1], index_t = [:t1],
        year = y -> parse(Int, string(y)),
    )
    dim(name, elements) = HEM.Dimension(name, elements)
    param() = HEM.initialize_param(
        "balance_slack_my", dim("index_y", [y2021, y2022]), dim("index_balance_slack", copy(HEM.BALANCE_SLACK_NAMES)),
        dim("index_z", [:z1]), dim("index_d", [:d1]), dim("index_t", [:t1]),
    )
    # a solved model with 3 MWh of lost load
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, 3 <= lost_load[[y2022], [:z1], [:d1], [:t1]] <= 3)
    model.ext[:balance_slacks] = [HEM.BalanceSlack(:lost_load, "lower_only", 1.0, 1.0, nothing)]
    optimize!(model)

    saved = param()
    HEM.save_balance_slacks!(saved, model, model_data)
    @test saved(y2022, :lost_load, :z1, :d1, :t1) == 3.0
    @test saved(y2022, :curtail_dg, :z1, :d1, :t1) == 0.0  # not in the model
    @test saved(y2021, :lost_load, :z1, :d1, :t1) == 0.0   # outside the window: untouched
end

@testset "remaining_existing_capacity" begin
    @test HEM.remaining_existing_capacity(10.0, 4.0, :ipp1, :gas, :z1) == 6.0
    # rounding error is treated as zero
    @test HEM.remaining_existing_capacity(4.0, 4.0 + 1e-9, :ipp1, :gas, :z1) == 0.0
    @test_throws r"IPP ipp1, technology battery_2, zone z1" HEM.remaining_existing_capacity(
        4.0, 5.0, :ipp1, :battery_2, :z1,
    )
end

@testset "summarize_conflict" begin
    model = Model()
    @variable(model, x[1:2] >= 0)
    @variable(model, y <= 5)
    @constraint(model, c[i = 1:2], x[i] >= 1)
    @constraint(model, d, sum(x) <= 1)
    # largest families first, then by name
    @test HEM.summarize_conflict(model) == join([
        "IIS has 3 constraints and 3 variable bounds:",
        "  2 × c",
        "  2 × lower bound on x",
        "  1 × d",
        "  1 × upper bound on y",
    ], "\n")
end

@testset "write_conflict_report" begin
    path = joinpath(mktempdir(), "iis.txt")
    written, summary = HEM.write_conflict_report(infeasible_model(), path)
    @test written
    @test occursin("too_big", read(path, String))
    @test occursin("1 × too_big", summary)
    @test !occursin("unrelated", summary)

    # the whole IIS is written, however large: here 3 constraints and 150 bounds
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[1:150] >= 0)
    @constraint(model, [i = 1:2], x[i] >= 1)
    @constraint(model, sum(x) <= 1)
    optimize!(model)
    written, summary = HEM.write_conflict_report(model, path)
    n = sum(parse(Int, m[1]) for m in eachmatch(r"  (\d+) ×", summary))
    @test countlines(path) == n > 100
end

@testset "starting_price: prices that only a shortage or surplus sets start from a limit" begin
    # units and slacks set prices of -20 to 40; storage losses (rte 0.8) stretch that to -25 to 50
    start(price) = HEM.starting_price(price, -20.0, 40.0, 0.8)
    @test start.([-25.0, -20.0, 0.0, 40.0, 50.0]) == [-25.0, -20.0, 0.0, 40.0, 50.0]
    @test start.([-25.1, 50.1, 10_000.0]) == [-20.0, 40.0, 40.0]
    # above 0, losses lower the price by charging: at 10, a surplus hour can be worth 8
    @test HEM.starting_price.([8.0, 7.9], 10.0, 40.0, 0.8) == [8.0, 10.0]
end

@testset "costliest_used and cheapest_spare" begin
    # cost, used and spare; the last two have no capacity
    curve = [
        (cost = 10.0, used = 50.0, spare = 0.0), (cost = 30.0, used = 10.0, spare = 20.0), (cost = 20.0, used = 40.0, spare = 5.0),
        (cost = 0.0, used = 0.0, spare = 0.0), (cost = 99.0, used = 1e-9, spare = 1e-9),
    ]
    @test HEM.costliest_used(curve, -1.0) == 30.0
    @test HEM.cheapest_spare(curve, -1.0) == 20.0
    @test HEM.costliest_used(curve[4:5], -1.0) == HEM.cheapest_spare(curve[4:5], -1.0) == -1.0
end

@testset "judge_gap: a gap is judged by its fraction, unless it's small in \$/MWh" begin
    settings = MPPDCSettings(preferred_duality_gap = 0.05, acceptable_duality_gap = 0.2, absolute_duality_gap = 0.25)
    judge(relative, per_mwh) = HEM.judge_gap((; relative, per_mwh), settings)
    @test judge.([0.05, 0.2, 0.21], 1.0) == [:preferred, :acceptable, :too_large]
    # when the lower level's cost is near or at zero
    @test judge.([0.21, 15.0, Inf, NaN], 0.25) == fill(:preferred, 4)
    @test judge(15.0, 0.26) == :too_large
end

@testset "supply_curve_range" begin
    # 100 MW in use out of 180; the limits on any price are -5 and 90
    curve = [
        (cost = 10.0, used = 50.0, spare = 0.0),
        (cost = 20.0, used = 40.0, spare = 10.0),
        (cost = 30.0, used = 10.0, spare = 20.0),
        (cost = 60.0, used = 0.0, spare = 50.0),
    ]
    range(change; price = 30.0) = HEM.supply_curve_range(curve, price, change, -5.0, 90.0)
    @test range(5.0) == (30.0, 30.0)
    # building 15 MW displaces the $30 unit and some of the $20 one; retiring it calls on the $30 one
    @test range(15.0) == (20.0, 30.0)
    @test range(40.0) == (20.0, 60.0)
    # more than the units in use or spare: up to the limits
    @test range(90.0) == (10.0, 90.0)
    @test range(101.0) == (-5.0, 90.0)
    # a shortage price can fall, but nothing raises it
    @test range(5.0; price = 10_000.0) == (30.0, 10_000.0)
end

@testset "an upper level that doesn't solve stops the run with an IIS" begin
    out_dir = mktempdir()
    problem = (; p_star = :ipp1, year = Symbol("2025"), export_file_path = out_dir)
    @test_throws r"IPP ipp1 in 2025: no plan meets load\.$" HEM.fail(problem, model_with_status(MOI.OPTIMAL), "no plan meets load")
    @test isempty(readdir(out_dir))

    iis_path = joinpath(out_dir, "iis_ipp_ipp1_2025.txt")
    @test_logs (:warn, r"Computing the IIS") (:warn, r"1 × too_big") match_mode = :any begin
        @test_throws Regex("no plan worked.*IIS written to \\Q$(iis_path)\\E") HEM.fail(problem, infeasible_model(), "no plan worked")
    end
    @test isfile(iis_path)

    # an error while computing the IIS is logged and doesn't replace the MPPDC error
    @test_logs (:warn, r"Could not compute the IIS") match_mode = :any begin
        @test_throws r"no plan worked" HEM.fail(problem, Model(), "no plan worked")
    end
end
