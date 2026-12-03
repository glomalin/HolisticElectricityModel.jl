# Tests of the year loop in solve_equilibrium_problem! and the end_year helpers in run_hem.jl.
# They use dummy agents and the minimal HEMData fixture in test/data/hem_data_minimal
# (simulation years 2021-2023), so they need no solver and no real input data.

using Test
using Logging
using HolisticElectricityModel
import YAML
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
function solve_with_dummies(agents...; max_iter=1, end_year=nothing, check_output=dir -> nothing)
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
    err = solve_with_dummies(good, AgentWithoutMethod())
    @test err isa ErrorException
    @test occursin("AgentWithoutMethod", sprint(showerror, err))
    @test isempty(good.years)  # failed before any agent was solved
end

@testset "end_year" begin
    solved_years(end_year) = (agent = DummyAgent(); solve_with_dummies(agent; end_year); agent.years)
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

@testset "save results on failure" begin
    # the recorder is solved before the failing agent in each year; the failing agent also
    # cannot save, which must not hide the original error
    recorder = DummyAgent(id="recorder")
    failing = DummyAgent(id="failing", fail_year=2022, fail_save=true)
    saved_years = run_info = nothing
    err = @test_logs(
        (:error, r"Run failed while solving the window starting in 2022"),
        (:error, r"Could not save results for .*DummyAgent"),
        match_mode = :any,
        solve_with_dummies(recorder, failing; check_output=dir -> begin
            saved_years = read(joinpath(dir, "recorder_years.txt"), String)
            run_info = HEM.read_run_info(dir)
        end),
    )
    @test err isa ErrorException && err.msg == "failing failed to solve 2022"
    # the recorder's results are saved, including the partial year
    @test saved_years == "2021,2022"
    @test run_info["status"] == "failed"
    @test run_info["failed_year"] == 2022 && run_info["last_completed_year"] == 2021
    @test occursin("failing failed to solve 2022", run_info["error"])
end

@testset "max_iter" begin
    # single pass: convergence is not checked
    @test isnothing(solve_with_dummies(DummyAgent(diff=1.0); max_iter=1))
    # more than one iteration: a year that does not converge fails the run
    err = @test_logs (:error, r"Run failed") match_mode = :any solve_with_dummies(DummyAgent(diff=1.0); max_iter=2)
    @test err isa ErrorException && occursin("Did not converge in 2 iterations", err.msg)
end

# run_hem with dummy agents, via a market structure that only these tests use
struct DummyMarket <: HEM.MarketStructure end
const RUN_HEM_DUMMY_AGENTS = Ref{Vector{DummyAgent}}(DummyAgent[])
HEM.create_agents_and_opts(input_dir::AbstractString, model_data::HEMData,
        agent_options::HEM.AgentOptionsStore, ::HEMOptions{DummyMarket}) =
    HEM.AgentAndOptions[HEM.AgentAndOptions(a, HEM.NullAgentOptions()) for a in RUN_HEM_DUMMY_AGENTS[]]

"""
Run `run_hem` with `agents` on a copy of the minimal data (with a data_config.yaml added) in a
temporary directory, and return `(err, run_info, data_config_sha1, output_dir)` where `err` is
the error thrown or `nothing` and `run_info` is the parsed run_info.yaml (`nothing` if absent).
run_hem replaces the global logger, so it is restored afterwards.
"""
function run_hem_with_dummies(agents...; end_year=nothing, before_solve=dir -> nothing)
    RUN_HEM_DUMMY_AGENTS[] = collect(DummyAgent, agents)
    mktempdir() do dir
        input_dir = joinpath(dir, "inputs")
        cp(MINIMAL_DATA_DIR, input_dir)
        write(joinpath(input_dir, "data_config.yaml"), "dummy: config\n")
        sha = bytes2hex(open(HEM.SHA.sha1, joinpath(input_dir, "data_config.yaml")))
        old_logger = global_logger()
        output_dir = nothing
        err = try
            output_dir = run_hem(input_dir, HEMOptions(DummyMarket(), NullUseCase(), NullUseCase(), NullUseCase());
                agent_options=HEM.AgentOptionsStore(Dict{DataType, HEM.AgentOptions}()),
                jump_model=[], output_dir=joinpath(dir, "Results"), end_year, before_solve)
            nothing
        catch e
            e
        finally
            global_logger(old_logger)
        end
        output_dir = something(output_dir, HEM.end_year_output_dir(joinpath(dir, "Results"), end_year))
        path = joinpath(output_dir, HEM.RUN_INFO_FILENAME)
        info = isfile(path) ? YAML.load_file(path) : nothing
        (err, info, sha, output_dir)
    end
end

const RUN_INFO_KEYS = Set([
    "status", "started_at", "finished_at", "last_completed_year", "failed_year", "error",
    "output_schema_version", "hem_version", "git_commit", "git_dirty", "julia_version",
    "hostname", "slurm_job_id", "input_dir", "data_config_sha1", "delta_t", "year_start",
    "end_year", "output_dir", "file_prefix",
])

@testset "run_info.yaml" begin
    # success: provenance, then status complete
    err, info, sha, output_dir = run_hem_with_dummies(DummyAgent())
    @test isnothing(err)
    @test Set(keys(info)) == RUN_INFO_KEYS
    @test info["status"] == "complete"
    @test info["output_schema_version"] == HEM.OUTPUT_SCHEMA_VERSION
    @test info["hem_version"] == string(pkgversion(HolisticElectricityModel))
    @test info["git_commit"] === nothing || occursin(r"^[0-9a-f]{40}$", info["git_commit"])
    @test info["git_dirty"] isa Union{Bool, Nothing}
    @test info["julia_version"] == string(VERSION)
    @test info["hostname"] == gethostname()
    @test info["slurm_job_id"] == get(ENV, "SLURM_JOB_ID", nothing)
    @test isabspath(info["input_dir"]) && endswith(info["input_dir"], "inputs")
    @test info["data_config_sha1"] == sha
    @test info["delta_t"] == 4 && info["year_start"] == 2020
    @test info["end_year"] === nothing
    @test info["output_dir"] == abspath(output_dir)
    @test info["file_prefix"] == "Results_DummyMarket"
    @test occursin(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$", info["started_at"])
    @test occursin(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$", info["finished_at"])
    @test info["last_completed_year"] == 2023
    @test info["failed_year"] === nothing && info["error"] === nothing

    # end_year truncation: last_completed_year is the start year of the last window solved
    err, info, _, output_dir = run_hem_with_dummies(DummyAgent(); end_year=2022)
    @test isnothing(err)
    @test endswith(output_dir, "Results_thru2022")
    @test info["status"] == "complete"
    @test Set(keys(info)) == RUN_INFO_KEYS
    @test info["end_year"] == 2022
    @test info["last_completed_year"] == 2022

    # failure in the year loop
    err, info, _, _ = run_hem_with_dummies(DummyAgent(fail_year=2022))
    @test err isa ErrorException
    @test Set(keys(info)) == RUN_INFO_KEYS
    @test info["status"] == "failed"
    @test info["failed_year"] == 2022
    @test info["last_completed_year"] == 2021
    @test occursin("dummy failed to solve 2022", info["error"])
    @test haskey(info, "finished_at") && haskey(info, "git_commit")

    # failure outside the year loop (saving results after the last year)
    err, info, _, _ = run_hem_with_dummies(DummyAgent(fail_save=true))
    @test err isa ErrorException
    @test info["status"] == "failed"
    @test occursin("dummy cannot save", info["error"])
    @test Set(keys(info)) == RUN_INFO_KEYS
    @test info["failed_year"] === nothing && info["finished_at"] !== nothing

    # failure in before_solve is recorded too
    err, info, _, _ = run_hem_with_dummies(DummyAgent(); before_solve=dir -> error("before_solve failed"))
    @test err isa ErrorException
    @test Set(keys(info)) == RUN_INFO_KEYS
    @test info["status"] == "failed"
    @test occursin("before_solve failed", info["error"])
    @test info["failed_year"] === nothing && info["last_completed_year"] === nothing

    # a directory that is not a git repository gives no commit, without an error
    @test mktempdir(HEM.git_status) == (nothing, nothing)
end
