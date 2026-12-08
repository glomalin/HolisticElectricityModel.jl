using Test
using YAML
using JuMP
using HolisticElectricityModel


include(joinpath("..", "script", "config.jl"))
include(joinpath("..", "script", "config_data.jl"))
include(joinpath("..", "script", "parse_options.jl"))

TEST_DIR = dirname(@__FILE__)

"Parse `config` the way script/hem.jl does: input path, solver, HEMOptions and agent options."
function options_from_config(config)
    input_dir, = parse(config, "DataSelection", validators, "input_path")
    solver, = parse(config, "SimulationParameters", validators, "solver")
    hem_opts = HEMOptions(parse(config, "HEMOptions", validators)...)
    agent_options = get_agent_options(config, hem_opts, solver)
    return input_dir, solver, hem_opts, agent_options
end

"Saved form of each option set, keyed by section name, for comparing option sets."
function options_as_dicts(hem_opts, agent_options)
    dicts = Dict{String, Any}("HEMOptions" => _get_dict_from_options(hem_opts))
    for (agent_type, opts) in agent_options.data
        dicts[string(agent_type)] = _get_dict_from_options(opts)
    end
    return dicts
end

# The test config's input_path ("test/") is relative to the repository root.
cd(dirname(TEST_DIR)) do

@testset "test_save_config round trip" begin
    config = YAML.load_file(joinpath(TEST_DIR, "data", "test_input_config.yaml"))
    input_dir, solver, hem_opts, agent_options = options_from_config(config)

    output_dir = mktempdir()
    save_config(solver, input_dir, hem_opts, agent_options, output_dir)
    @test isfile(joinpath(output_dir, "config.yaml"))

    # parsing the saved config gives back the same options
    saved = YAML.load_file(joinpath(output_dir, "config.yaml"))
    saved_input_dir, saved_solver, saved_hem_opts, saved_agent_options = options_from_config(saved)
    @test saved_input_dir == input_dir
    @test saved_solver == solver
    @test options_as_dicts(saved_hem_opts, saved_agent_options) ==
          options_as_dicts(hem_opts, agent_options)

    # the effective MPPDC settings are recorded, all of them
    @test Set(keys(saved["IPPGroup"]["mppdc"])) == Set(string.(fieldnames(MPPDCSettings)))
end

@testset "IPPGroup mppdc settings" begin
    config = YAML.load_file(joinpath(TEST_DIR, "data", "test_input_config.yaml"))
    _, _, _, agent_options = options_from_config(config)
    @test agent_options.data[IPPGroup].mppdc == MPPDCSettings()

    # an override changes that setting only
    config["IPPGroup"]["mppdc"] = Dict("max_build" => 1000, "max_iter" => "15")
    _, _, _, agent_options = options_from_config(config)
    mppdc = agent_options.data[IPPGroup].mppdc
    defaults = MPPDCSettings()
    @test mppdc.max_build == 1000.0
    @test mppdc.max_iter == 15
    for field in fieldnames(MPPDCSettings)
        field in (:max_build, :max_iter) && continue
        @test getfield(mppdc, field) == getfield(defaults, field)
    end

    # unknown settings and out-of-range values are rejected
    config["IPPGroup"]["mppdc"] = Dict("max_buld" => 1000)
    @test_throws r"unknown setting max_buld" options_from_config(config)
    config["IPPGroup"]["mppdc"] = Dict("max_bound_size" => 1.5)
    @test_throws ArgumentError options_from_config(config)
end

@testset "test_parse" begin
    
    config = YAML.load_file(joinpath(TEST_DIR, "data", "test_input_config.yaml"))

    # parse only specific fields
    input_dir, year_start, delta_t = parse(config, "DataSelection", validators, "input_path", "year_start", "delta_t")
    @test input_dir == "test/"
    @test year_start == 2020
    @test delta_t == 4

    # parse all fields
    config["DataSelection"]["stage_1_results_path"] = joinpath(TEST_DIR, "data")
    input_dir, year_start, delta_t, stage_1_results_dir = parse(config, "DataSelection", validators)
    @test input_dir == "test/"
    @test year_start == 2020
    @test delta_t == 4
    @test stage_1_results_dir == joinpath(TEST_DIR, "data")

    # throw error if required field missing
    config_invalid = deepcopy(config)
    delete!(config_invalid["DataSelection"], "input_path")
    @test_throws ErrorException parse(config_invalid, "DataSelection", validators)

    # no error if requested field is not missing
    stage_1_results_dir, = parse(config_invalid, "DataSelection", validators, "stage_1_results_path")
    @test stage_1_results_dir == joinpath(TEST_DIR, "data")
end

end # cd
