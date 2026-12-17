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

"Each config section type, keyed by its name, including nested sections like `IPPGroup.mppdc`."
function config_sections(T = HEMConfig, prefix = "")
    sections = Pair{String, Type}[]
    for field in fieldnames(T)
        S = HEM.section_type(fieldtype(T, field))
        HEM.Configurations.is_option(S) || continue
        push!(sections, "$(prefix)$(field)" => S)
        append!(sections, config_sections(S, "$(prefix)$(field)."))
    end
    return sections
end

@testset "load_config" begin
    config = load_config(test_config_dict())
    @test config.HEMOptions.market_structure == "WM"
    @test config.Regulator.rate_design == "TOU"

    # loading from a file gives the same configuration
    path = joinpath(mktempdir(), "config.yaml")
    YAML.write_file(path, test_config_dict())
    @test to_dict(load_config(path)) == to_dict(config)

    # settings left out take their defaults; used sections whose settings all have defaults may
    # be left out
    dict = test_config_dict()
    delete!(dict["Regulator"], "planning_reserve_margin")
    delete!(dict, "DERAggregator")
    delete!(dict, "RunOptions")
    config = load_config(dict)
    @test config.Regulator.planning_reserve_margin == HEM.config_default(HEM.RegulatorConfig, :planning_reserve_margin)
    @test config.DERAggregator == HEM.DERAggregatorConfig()
    @test isnothing(config.RunOptions.output_dir)

    # nested sections work the same way
    dict = test_config_dict()
    dict["IPPGroup"]["mppdc"] = Dict{String, Any}("max_build" => 1000)
    mppdc = load_config(dict).IPPGroup.mppdc
    @test mppdc == MPPDCSettings(max_build = 1000.0)
    @test load_config(test_config_dict()).IPPGroup.mppdc == MPPDCSettings()

    # sections the market structure doesn't use are dropped
    dict = test_config_dict()
    dict["HEMOptions"]["market_structure"] = "VIU"
    config = @test_logs (:info, r"Ignoring config section IPPGroup") load_config(dict)
    @test isnothing(config.IPPGroup)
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
    dict["IPPGroup"]["mppdc"] = Dict{String, Any}("max_iter" => 0, "acceptable_duality_gap" => 0.01)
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
    @test occursin("IPPGroup.mppdc.max_iter: 0 is not ≥ 1", err.msg)
    @test occursin("IPPGroup.mppdc.acceptable_duality_gap (0.01) is less than preferred_duality_gap", err.msg)

    # sections the market structure needs
    dict = test_config_dict()
    delete!(dict, "IPPGroup")
    @test_throws r"section IPPGroup is required when HEMOptions.market_structure is WM" load_config(dict)
    dict = test_config_dict()
    dict["HEMOptions"]["market_structure"] = "LocalDistributionAndDER"
    @test_throws r"LocalDistributionRateMaker is required.*stage_1_results_path is required"s load_config(dict)
end

@testset "save_config round trip" begin
    dict = test_config_dict()
    delete!(dict, "DERAggregator")
    config = load_config(dict)
    output_dir = mktempdir()
    path = save_config(config, output_dir)
    saved = YAML.load_file(path; dicttype = Dict{String, Any})

    # every setting the run used is written, including defaults, and output_dir records where
    # results went; unused sections are not written
    @test saved["RunOptions"]["output_dir"] == output_dir
    @test saved["DERAggregator"] == to_dict(HEM.DERAggregatorConfig(); include_defaults = true)
    @test Set(keys(saved["Regulator"])) == Set(string.(fieldnames(HEM.RegulatorConfig)))
    # (unset optional settings, like dg_curtailable_from_year, are left out)
    @test Set(keys(saved["IPPGroup"]["mppdc"])) ==
          Set(string(f) for f in fieldnames(MPPDCSettings) if !isnothing(getfield(MPPDCSettings(), f)))
    @test !haskey(saved, "LocalDistributionRateMaker")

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
    @test opts[IPPGroup].mppdc == MPPDCSettings()
    @test opts[CustomerGroup].pv_adoption_type isa SolarPlusStorageOnly
    @test opts[DERAggregator].frac_viu_cost_savings_as_revenue == 0.1
end

@testset "options constructors use the config defaults" begin
    regulator = RegulatorOptions(FlatRate(), ExcessRetailRate())
    for field in (:tou_suffix, :planning_reserve_margin, :allowed_return_on_investment)
        @test getfield(regulator, field) == HEM.config_default(HEM.RegulatorConfig, field)
    end

    dera = DERAggregatorOptions(JuMP.optimizer_with_attributes(() -> nothing))
    for field in fieldnames(HEM.DERAggregatorConfig)
        @test getfield(dera, field) == HEM.config_default(HEM.DERAggregatorConfig, field)
    end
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
        @test isempty(setdiff(fieldnames(section), fieldnames(options)))
    end
    # every agent section in HEMConfig is covered above
    agent_sections = Set(HEM.section_type(fieldtype(HEMConfig, f)) for f in fieldnames(HEMConfig))
    run_sections = Set([HEM.DataSelectionConfig, HEM.RunOptionsConfig, HEM.SimulationParametersConfig])
    @test setdiff(agent_sections, run_sections) == Set(first.(pairs))
end

@testset "config documentation covers every setting" begin
    reference = HEM.config_reference_markdown()
    template = read(joinpath(REPO_DIR, "script", "configs", "template.yaml"), String)
    missing_from_reference = String[]
    missing_from_template = String[]  # the template shows every setting, possibly commented out
    for (section, T) in config_sections()
        occursin(Regex("^#+ `$(section)`\$", "m"), reference) || push!(missing_from_reference, section)
        key = last(split(section, "."))
        occursin(Regex("^\\s*#?\\s*$(key):", "m"), template) || push!(missing_from_template, section)
        descriptions = HEM.field_docstrings(T)
        for field in fieldnames(T)
            occursin("| `$(field)` |", reference) || push!(missing_from_reference, "$(section).$(field)")
            # field docstrings need Configurations.jl 0.17.8 or later
            isempty(strip(string(get(descriptions, field, "")))) &&
                push!(missing_from_reference, "description of $(section).$(field)")
            occursin(Regex("^\\s*#?\\s*$(field)\\s*:", "m"), template) ||
                push!(missing_from_template, "$(section).$(field)")
        end
    end
    @test isempty(missing_from_reference)
    @test isempty(missing_from_template)
end
