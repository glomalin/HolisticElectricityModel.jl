using Test
using YAML
using JuMP
using HolisticElectricityModel
const HEM = HolisticElectricityModel
const to_dict = HEM.Configurations.to_dict

TEST_DIR = dirname(@__FILE__)
REPO_DIR = dirname(TEST_DIR)

"The test config as a dictionary, with input_path made absolute so tests don't depend on the working directory."
function test_config_dict()
    dict = YAML.load_file(joinpath(TEST_DIR, "data", "test_input_config.yaml"); dicttype = Dict{String, Any})
    dict["DataSelection"]["input_path"] = joinpath(REPO_DIR, dict["DataSelection"]["input_path"])
    return dict
end

@testset "load_config" begin
    config = load_config(test_config_dict())
    @test config isa HEMConfig
    @test config.HEMOptions.market_structure == "WM"
    @test config.Regulator.rate_design == "TOU"
    @test config.DataSelection.delta_t == HEM.DEFAULT_DELTA_T
    @test config.DERAggregator.frac_viu_cost_savings_as_revenue == 0.1

    # loading from a file gives the same configuration
    path = joinpath(mktempdir(), "config.yaml")
    YAML.write_file(path, test_config_dict())
    @test to_dict(load_config(path)) == to_dict(config)

    # settings left out take their defaults, and optional sections may be left out
    dict = test_config_dict()
    delete!(dict["Regulator"], "planning_reserve_margin")
    delete!(dict, "DERAggregator")
    delete!(dict, "RunOptions")
    config = load_config(dict)
    @test config.Regulator.planning_reserve_margin == 0.129
    @test config.DERAggregator.incentive_curve == 1
    @test isnothing(config.RunOptions.output_dir)
end

@testset "settings not used yet" begin
    # year_start and delta_t are accepted, but HEM uses its defaults (issue #50)
    dict = test_config_dict()
    dict["DataSelection"]["year_start"] = 2025
    @test_logs (:warn, r"DataSelection.year_start is set to 2025, but it is not used yet") load_config(dict)
    @test_logs load_config(test_config_dict())
end

@testset "invalid configs" begin
    # unknown setting
    dict = test_config_dict()
    dict["Regulator"]["planing_reserve_margin"] = 0.1
    @test_throws HEM.Configurations.InvalidKeyError load_config(dict)

    # missing required setting
    dict = test_config_dict()
    delete!(dict["HEMOptions"], "market_structure")
    @test_throws r"market_structure" load_config(dict)

    # every invalid value is reported together
    dict = test_config_dict()
    dict["Regulator"]["planning_reserve_margin"] = 0.9
    dict["HEMOptions"]["market_structure"] = "Wholesale"
    dict["DataSelection"]["input_path"] = joinpath(TEST_DIR, "no_such_dir")
    err = try
        load_config(dict)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("Regulator.planning_reserve_margin: 0.9 is not 0.0 to 0.5", err.msg)
    @test occursin("HEMOptions.market_structure: \"Wholesale\" is not one of", err.msg)
    @test occursin("DataSelection.input_path:", err.msg)

    # sections the market structure needs
    dict = test_config_dict()
    delete!(dict, "IPPGroup")
    @test_throws r"section IPPGroup is required when HEMOptions.market_structure is WM" load_config(dict)
    dict = test_config_dict()
    dict["HEMOptions"]["market_structure"] = "LocalDistributionAndDER"
    @test_throws r"LocalDistributionRateMaker is required.*stage_1_results_path is required"s load_config(dict)
end

@testset "save_config round trip" begin
    config = load_config(test_config_dict())
    output_dir = mktempdir()
    path = save_config(config, output_dir)
    saved = YAML.load_file(path; dicttype = Dict{String, Any})

    # every setting is written, including defaults, and output_dir records where results went
    @test saved["RunOptions"]["output_dir"] == output_dir
    @test saved["DERAggregator"]["incentive_curve"] == 1
    @test Set(keys(saved["Regulator"])) == Set(string.(fieldnames(HEM.RegulatorConfig)))

    # loading the saved file gives back the same configuration, apart from output_dir
    reloaded = to_dict(load_config(saved))
    original = to_dict(config)
    reloaded["RunOptions"]["output_dir"] = original["RunOptions"]["output_dir"]
    @test reloaded == original
end

@testset "model options from config" begin
    config = load_config(test_config_dict())
    hem_opts = HEMOptions(config.HEMOptions)
    @test hem_opts == HEMOptions(WM(), DERAdoption(), NullUseCase(), DERAggregation())

    opts = HEM.agent_options(config, hem_opts).data
    @test Set(keys(opts)) == Set([Regulator, IPPGroup, CustomerGroup, GreenDeveloper, DERAggregator])
    @test opts[Regulator].rate_design isa TOU
    @test opts[Regulator].net_metering_policy isa ExcessMarginalCost
    @test opts[Regulator].tou_suffix == "NE2035"
    @test opts[IPPGroup].ipp_algorithm isa MPPDCMERTransStorage
    @test opts[CustomerGroup].pv_adoption_type isa SolarPlusStorageOnly
    @test opts[DERAggregator].frac_viu_cost_savings_as_revenue == 0.1
end

@testset "options constructors use the config defaults" begin
    regulator = RegulatorOptions(FlatRate(), ExcessRetailRate())
    @test regulator.planning_reserve_margin == HEM.config_default(HEM.RegulatorConfig, :planning_reserve_margin)
    @test regulator.planning_reserve_margin == 0.129
    @test regulator.allowed_return_on_investment == 0.112
    @test regulator.tou_suffix == "NE2025"

    dera = DERAggregatorOptions(JuMP.optimizer_with_attributes(() -> nothing))
    @test dera.incentive_curve == 1
    @test dera.frac_viu_cost_savings_as_revenue == 0.1
    # options built in code meet the same rules as a config file
    @test_throws r"incentive_curve: 6 is not 1 to 5" DERAggregatorOptions(
        JuMP.optimizer_with_attributes(() -> nothing); incentive_curve = 6,
    )
end

@testset "config sections match their options structs" begin
    # Each agent's config section sits next to its options struct, with the same field names,
    # so a setting can't be added to one and forgotten in the other.
    pairs = [
        HEM.HEMOptionsConfig => HEMOptions,
        HEM.RegulatorConfig => RegulatorOptions,
        HEM.RegulatorConfig => HEM.LocalDistributionRateMakerOptions,
        HEM.IPPGroupConfig => IPPOptions,
        HEM.CustomerGroupConfig => HEM.CustomerOptions,
        HEM.DERAggregatorConfig => DERAggregatorOptions,
    ]
    for (section, options) in pairs
        @test issubset(fieldnames(section), fieldnames(options)) ||
              @warn "$(section) has settings that $(options) lacks" setdiff(fieldnames(section), fieldnames(options))
    end
    # every agent section in HEMConfig is covered above
    agent_sections = Set(HEM.section_type(fieldtype(HEMConfig, f)) for f in fieldnames(HEMConfig))
    run_sections = Set([HEM.DataSelectionConfig, HEM.RunOptionsConfig, HEM.SimulationParametersConfig])
    @test setdiff(agent_sections, run_sections) == Set(first.(pairs))
end

@testset "config documentation covers every setting" begin
    reference = HEM.config_reference_markdown()
    template = read(joinpath(REPO_DIR, "script", "configs", "template.yaml"), String)
    for section in fieldnames(HEMConfig)
        T = HEM.section_type(fieldtype(HEMConfig, section))
        @test occursin("## `$(section)`", reference)
        @test occursin(Regex("^#?\\s*$(section):", "m"), template) || @warn "template.yaml lacks section $(section)"
        for field in fieldnames(T)
            @test occursin("| `$(field)` |", reference)
            # the template shows every setting, possibly commented out
            @test occursin(Regex("^\\s*#?\\s*$(field)\\s*:", "m"), template) ||
                  @warn "template.yaml lacks $(section).$(field)"
        end
    end
end
