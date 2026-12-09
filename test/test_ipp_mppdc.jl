# Tests of the MPPDC iteration helpers in src/agents/ipp_group.jl: the settings checks, the
# remaining-capacity check, IIS reports, and the end-of-year result check. IISes are computed
# with HiGHS; other models use MOI's MockOptimizer to set a termination status without solving.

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
