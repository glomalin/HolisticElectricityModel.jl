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
    @test_throws r"bound_adjust: 1.0 is not > 0 and < 1" ipp_options(bound_adjust = 1.0)
    @test_throws r"acceptable_duality_gap \(0.2\) is less than preferred_duality_gap \(0.3\)" ipp_options(
        preferred_duality_gap = 0.3,
    )
    @test_throws r"curtail_dg: \"sometimes\" is not one of never, lower_only, always" ipp_options(curtail_dg = "sometimes")
end

@testset "balance slacks: in_level" begin
    slack(mode) = HEM.BalanceSlack(:lost_load, mode, 1.0, 1.0, nothing)
    @test [HEM.in_level(slack(m), :lower) for m in HEM.BALANCE_SLACK_MODES] == [false, true, true]
    @test [HEM.in_level(slack(m), :upper) for m in HEM.BALANCE_SLACK_MODES] == [false, false, true]
end

@testset "balance slacks: primal and dual objectives agree" begin
    # One zone and hour: generation g (cost 1, at most 6) and the slacks meet net demand D. The
    # dual is written by hand for g and with the slack helpers for the slacks, so equal optimal
    # objectives check the helpers' dual algebra.
    model_data = (index_z = [:z1], index_d = [:d1], index_t = [:t1], omega = d -> 1.0)
    years = [:y1]
    lost_load = HEM.BalanceSlack(:lost_load, "always", 1.0, 100.0, nothing)
    curtail = HEM.BalanceSlack(:curtail_imports, "always", -1.0, 2.0, (y, z, d, t) -> 8.0)
    function objectives(D)
        primal = Model(HiGHS.Optimizer)
        set_silent(primal)
        @variable(primal, g >= 0)
        supply = HEM.add_balance_slacks!(primal, [lost_load, curtail], years, model_data; name_suffix = "")
        @constraint(primal, g + supply(:y1, :z1, :d1, :t1) == D)
        @constraint(primal, 6 - g >= 0)
        @objective(primal, Min, g + HEM.balance_slack_cost(primal, [lost_load, curtail], model_data, 1.0, :y1))
        optimize!(primal)

        dual = Model(HiGHS.Optimizer)
        set_silent(dual)
        @variable(dual, miu[years, model_data.index_z, model_data.index_d, model_data.index_t])
        @variable(dual, eta >= 0)
        @constraint(dual, 1 - miu[:y1, :z1, :d1, :t1] + eta >= 0)
        HEM.add_balance_slack_duals!(dual, [lost_load, curtail], years, model_data, 1.0, miu; name_suffix = "")
        @objective(
            dual, Max,
            miu[:y1, :z1, :d1, :t1] * D - 6 * eta + HEM.balance_slack_dual_objective(dual, [lost_load, curtail], model_data, :y1),
        )
        optimize!(dual)
        return objective_value(primal), objective_value(dual)
    end
    @test all(isapprox.(objectives(10.0), 6 + 4 * 100))  # shortfall: 4 of lost load
    @test all(isapprox.(objectives(-5.0), 5 * 2))        # surplus: 5 of curtailment
    @test all(isapprox.(objectives(3.0), 3))             # neither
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
    # a solved lower level built for the previous year (year_shift = -1), with 3 MWh of lost load
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, 3 <= lost_load[[y2021], [:z1], [:d1], [:t1]] <= 3)
    model.ext[:balance_slacks] = [HEM.BalanceSlack(:lost_load, "lower_only", 1.0, 1.0, nothing)]
    optimize!(model)

    saved = param()
    HEM.save_balance_slacks!(saved, model, model_data, -1)
    @test saved(y2022, :lost_load, :z1, :d1, :t1) == 3.0  # moved to the window's year
    @test saved(y2022, :curtail_dg, :z1, :d1, :t1) == 0.0  # not in the model
    @test saved(y2021, :lost_load, :z1, :d1, :t1) == 0.0   # outside the window: untouched

    HEM.save_balance_slacks!(saved, nothing, model_data, 0)
    @test saved(y2022, :lost_load, :z1, :d1, :t1) == 0.0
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

@testset "check_mppdc_result" begin
    settings = MPPDCSettings()
    out_dir = mktempdir()
    check(model, gap, ever_solved) =
        HEM.check_mppdc_result(model, gap, ever_solved, settings, :ipp1, Symbol("2025"), out_dir)

    optimal = model_with_status(MOI.OPTIMAL)
    infeasible = model_with_status(MOI.INFEASIBLE_OR_UNBOUNDED)

    # accepted: info within the preferred gap, warnings otherwise
    @test_logs (:info, r"solved with duality gap 0.03 ≤ preferred 0.05") check(optimal, 0.03, true)
    @test_logs (:warn, r"accepted with duality gap 0.1, above preferred 0.05") check(optimal, 0.1, true)
    @test_logs (:warn, r"accepted") (:warn, r"Results are from the earlier iteration") check(
        infeasible, 0.1, true,
    )
    @test_logs (:info, r"solved") (:warn, r"Keeping the results from the earlier equilibrium iteration") check(
        infeasible, 0.03, false,
    )

    # gap too large, last solve optimal: error, no IIS
    @test_throws r"best gap 0.5 > acceptable 0.2" check(optimal, 0.5, true)
    @test isempty(readdir(out_dir))

    # gap too large, last solve infeasible: the IIS is written to the output directory and the
    # error says where
    iis_path = joinpath(out_dir, "iis_ipp_ipp1_2025.txt")
    @test_logs (:warn, r"Computing the IIS") (:warn, r"1 × too_big") match_mode = :any begin
        @test_throws Regex("did not solve in any of 10 iterations.*IIS written to \\Q$(iis_path)\\E") check(
            infeasible_model(), 100.0, false,
        )
    end
    @test isfile(iis_path)

    # an error while computing the IIS is logged and doesn't replace the MPPDC error
    @test_logs (:warn, r"Could not compute the IIS") match_mode = :any begin
        @test_throws r"did not solve in any of 10 iterations" check(Model(), 100.0, false)
    end
end
