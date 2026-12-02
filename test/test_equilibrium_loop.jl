# Tests of the year loop in solve_equilibrium_problem! and the end_year helpers in run_hem.jl.
# They use dummy agents and the minimal HEMData fixture in test/data/hem_data_minimal
# (simulation years 2021-2023), so they need no solver and no real input data.

using Test
using Logging
using HolisticElectricityModel
const HEM = HolisticElectricityModel

const MINIMAL_DATA_DIR = joinpath(@__DIR__, "data", "hem_data_minimal")
const LOOP_HEM_OPTS = HEMOptions(VIU(), DERAdoption(), NullUseCase(), NullUseCase())

"""
Dummy agent for exercising the loop. It records the year of every solve_agent_problem! call
and returns `diff` as its convergence value. It throws when solving `fail_year`, and from
save_results if `fail_save`; otherwise save_results writes the solved years to
`<id>_years.txt`.
"""
Base.@kwdef struct DummyAgent <: HEM.AbstractAgent
    id::String = "dummy"
    years::Vector{Int} = Int[]
    diff::Float64 = 0.0
    fail_year::Union{Int, Nothing} = nothing
    fail_save::Bool = false
end

HEM.get_id(agent::DummyAgent) = agent.id

function HEM.solve_agent_problem!(agent::DummyAgent, opts::HEM.AgentOptions, model_data::HEMData,
        hem_opts::HEMOptions, store::HEM.AgentStore, w_iter, window_length, jump_model,
        export_file_path, update_results::Bool, output_intermediate_results::Bool)
    reg_year = Int(first(HEM.get_reg_year(model_data)))
    push!(agent.years, reg_year)
    reg_year == agent.fail_year && error("$(agent.id) failed to solve $(reg_year)")
    return agent.diff
end

function HEM.save_results(agent::DummyAgent, opts::HEM.AgentOptions, hem_opts::HEMOptions,
        export_file_path::AbstractString)
    agent.fail_save && error("$(agent.id) cannot save")
    write(joinpath(export_file_path, "$(agent.id)_years.txt"), join(agent.years, ","))
end

"Dummy agent with no solve_agent_problem! method."
struct AgentWithoutMethod <: HEM.AbstractAgent end
HEM.get_id(::AgentWithoutMethod) = "agent_without_method"

"""
Run the loop over the minimal data (loaded fresh, since the loop mutates `index_y`) with the
given agents, in a temporary output directory. Return the error thrown, or `nothing`. If
`check_output` is given, it is called with the output directory before it is deleted.
"""
function run_loop(agents...; max_iter=1, end_year=nothing, check_output=dir -> nothing)
    model_data = HEMData(MINIMAL_DATA_DIR)
    agents_and_opts = HEM.AgentAndOptions[HEM.AgentAndOptions(a, HEM.NullAgentOptions()) for a in agents]
    mktempdir() do export_dir
        err = try
            solve_equilibrium_problem!(
                LOOP_HEM_OPTS, model_data, agents_and_opts, export_dir, max_iter, 1, [], end_year,
            )
            nothing
        catch e
            e
        end
        check_output(export_dir)
        err
    end
end

@testset "agent method check" begin
    # the well-formed agent comes first, so without an up-front check it would be solved
    # before the run reached the agent without a method
    good = DummyAgent()
    err = run_loop(good, AgentWithoutMethod())
    @test err isa ErrorException
    @test occursin("AgentWithoutMethod", sprint(showerror, err))
    @test isempty(good.years)  # failed before any agent was solved
end

@testset "end_year" begin
    solved_years(end_year) = (agent = DummyAgent(); run_loop(agent; end_year); agent.years)
    # the loop stops after end_year
    @test solved_years(nothing) == [2021, 2022, 2023]
    @test solved_years(2022) == [2021, 2022]

    # end_year at or after the last simulation year is ignored; before the first is an error
    sim_years = [2021, 2022, 2023]
    @test (@test_logs (:info,) HEM.resolve_end_year(2023, sim_years)) === nothing
    @test (@test_logs (:warn,) HEM.resolve_end_year(2030, sim_years)) === nothing
    @test_throws ErrorException HEM.resolve_end_year(2020, sim_years)

    # output dir suffix, without creating a subdirectory from a trailing separator
    @test HEM.end_year_output_dir("Results/", 2022) == "Results_thru2022"
end
