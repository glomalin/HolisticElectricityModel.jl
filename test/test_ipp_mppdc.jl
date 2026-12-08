# Tests of the MPPDC iteration helpers in src/agents/ipp_group.jl: settings validation, the
# remaining-capacity check, IIS summaries, and the end-of-year result check. They use JuMP models
# without a solver or with MOI's MockOptimizer, except the Gurobi IIS test, which is skipped
# where Gurobi is not available.

using Test
using JuMP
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

@testset "MPPDCSettings validation" begin
    @test_throws ArgumentError MPPDCSettings(max_iter = 0)
    @test_throws ArgumentError MPPDCSettings(preferred_duality_gap = 0.3, acceptable_duality_gap = 0.2)
    @test_throws ArgumentError MPPDCSettings(max_bound_size = 1.0)
    @test_throws ArgumentError MPPDCSettings(initial_bound_size = 0.95, max_bound_size = 0.9)
    @test_throws ArgumentError MPPDCSettings(bound_adjust = 1.0)
    @test_throws ArgumentError MPPDCSettings(max_build = 0.0)
    @test MPPDCSettings(max_build = 1000).max_build === 1000.0
end

@testset "remaining_existing_capacity" begin
    @test HEM.remaining_existing_capacity(10.0, 4.0, :ipp1, :gas, :z1) == 6.0
    # rounding error is treated as zero
    @test HEM.remaining_existing_capacity(4.0, 4.0 + 1e-9, :ipp1, :gas, :z1) == 0.0
    err = try
        HEM.remaining_existing_capacity(4.0, 5.0, :ipp1, :battery_2, :z1)
        nothing
    catch e
        e
    end
    @test err isa ErrorException
    @test occursin("IPP ipp1, technology battery_2, zone z1", err.msg)
end

@testset "summarize_conflict" begin
    model = Model()
    @variable(model, x[1:2] >= 0)
    @variable(model, y <= 5)
    @constraint(model, c[i = 1:2], x[i] >= 1)
    @constraint(model, d, sum(x) <= 1)
    summary = HEM.summarize_conflict(model)
    lines = split(summary, "\n")
    @test lines[1] == "IIS has 3 constraints and 3 variable bounds:"
    @test Set(lines[2:end]) == Set([
        "  2 × c",
        "  2 × lower bound on x",
        "  1 × d",
        "  1 × upper bound on y",
    ])
    # largest families first
    @test all(startswith.(lines[2:3], "  2 ×"))
end

@testset "check_mppdc_result" begin
    settings = MPPDCSettings()
    out_dir = mktempdir()
    check(model, gap, ever_solved) =
        HEM.check_mppdc_result(model, gap, ever_solved, settings, :ipp1, Symbol("2025"), out_dir)

    optimal = model_with_status(MOI.OPTIMAL)
    infeasible = model_with_status(MOI.INFEASIBLE_OR_UNBOUNDED)

    @test_logs (:info, r"solved with duality gap 0.03 ≤ preferred 0.05") check(optimal, 0.03, true)
    @test_logs (:warn, r"accepted with duality gap 0.1, above preferred 0.05") check(optimal, 0.1, true)
    # an acceptable result from an earlier iteration is kept when the last solve failed
    @test_logs (:warn, r"accepted") (:warn, r"Results are from the earlier iteration") check(
        infeasible, 0.1, true,
    )
    @test_logs (:info, r"solved") (:warn, r"Keeping the results from the earlier equilibrium iteration") check(
        infeasible, 0.03, false,
    )

    # gap too large, last solve optimal: error without computing an IIS
    @test_throws r"best gap 0.5 > acceptable 0.2" check(optimal, 0.5, true)

    # gap too large, last solve infeasible: the IIS is attempted before the error. The mock
    # optimizer finds no conflict, so no IIS file is written.
    @test_logs (:error, r"Computing its IIS") (:error, r"No conflict found") match_mode = :any begin
        @test_throws r"did not solve in any of 10 iterations.*INFEASIBLE_OR_UNBOUNDED" check(
            infeasible, 100.0, false,
        )
    end
    @test isempty(readdir(out_dir))
end

# Computing an IIS needs a solver that supports it; skip where Gurobi is not available.
gurobi_available_for_iis = try
    get_optimizer_for_solver(:Gurobi)
    true
catch
    false
end

if gurobi_available_for_iis
    @testset "write_conflict_report with Gurobi" begin
        model = Model(() -> get_optimizer_for_solver(:Gurobi))
        set_silent(model)
        @variable(model, 0 <= x <= 1)
        @variable(model, y >= 0)
        @constraint(model, too_big, x >= 2)
        @constraint(model, unrelated, y <= 10)
        optimize!(model)
        path = joinpath(mktempdir(), "iis.txt")
        written, summary = HEM.write_conflict_report(model, path)
        @test written
        @test isfile(path)
        @test occursin("1 × too_big", summary)
        @test occursin("upper bound on x", summary)
        @test !occursin("unrelated", summary)
    end
else
    @info "Gurobi is not available; skipping the write_conflict_report IIS test."
    @test_skip "write_conflict_report with Gurobi"
end
