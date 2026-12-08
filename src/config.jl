# Run configuration: one struct per section of the YAML config file.
#
# Each setting is defined once here: its type, its default (if it has one) and a docstring.
# The allowed values for each section are listed in `config_checks`. From these come:
# - loading and validating a config file (`load_config`),
# - writing the configuration a run used (`save_config`),
# - the "Configuration reference" documentation page (`config_reference_markdown`), and
# - the defaults of the agent options constructors (e.g. `RegulatorOptions`).

################################################################################
# Names accepted in the config file for each choice of model structure or algorithm

const MARKET_STRUCTURE_MAP = Dict(
    "WM" => WM(),
    "VIU" => VIU(),
    "LocalDistributionAndDER" => LocalDistributionAndDER(),
)

const NULL_USE_CASE_NAME = "NullUseCase"

const DER_USE_CASE_MAP = Dict("DERAdoption" => DERAdoption(), NULL_USE_CASE_NAME => NullUseCase())

const SUPPLY_CHOICE_USE_CASE_MAP =
    Dict("SupplyChoice" => SupplyChoice(), NULL_USE_CASE_NAME => NullUseCase())

const DER_AGGREGATION_USE_CASE_MAP =
    Dict("DERAggregation" => DERAggregation(), NULL_USE_CASE_NAME => NullUseCase())

const RATE_DESIGN_MAP = Dict("FlatRate" => FlatRate(), "TOU" => TOU())

const NET_METERING_POLICY_MAP = Dict(
    "ExcessRetailRate" => ExcessRetailRate(),
    "ExcessMarginalCost" => ExcessMarginalCost(),
    "ExcessZero" => ExcessZero(),
)

const IPP_ALGORITHM_MAP = Dict(
    "LagrangeDecomposition" => LagrangeDecomposition(),
    "MPPDCMERTransStorage" => MPPDCMERTransStorage(),
    "MPPDCMER" => MPPDCMER(),
    "MIQP" => MIQP(),
)

const PV_ADOPTION_TYPE_MAP = Dict(
    "StandalonePVOnly" => StandalonePVOnly(),
    "SolarPlusStorageOnly" => SolarPlusStorageOnly(),
    "CompeteDERConfigs" => CompeteDERConfigs(),
)

const SOLVER_NAMES = ["Gurobi", "Xpress"]

const TOU_SUFFIXES = ["NE2025", "NE2035"]

################################################################################
# Checks on setting values. Each check validates a value and describes itself for the docs.

"""
A check on the value of a config setting: [`OneOf`](@ref), [`InRange`](@ref) or [`IsDir`](@ref).
Each check validates a value (`check_value`) and describes itself for the docs (`describe_check`).
"""
abstract type ConfigCheck end

"The value must be one of `values`."
struct OneOf <: ConfigCheck
    values::Vector{String}
end
OneOf(mapping::AbstractDict) = OneOf(sort!(collect(String.(keys(mapping)))))

"The value must be between `min` and `max` (inclusive); `nothing` means no limit."
struct InRange <: ConfigCheck
    min::Union{Real, Nothing}
    max::Union{Real, Nothing}
end

"The value must be an existing directory."
struct IsDir <: ConfigCheck end

"Return `nothing` if `value` passes `check`, or a message saying why not."
function check_value(c::OneOf, value)
    return value in c.values ? nothing : "$(repr(value)) is not one of $(join(c.values, ", "))"
end

function check_value(c::InRange, value)
    if (!isnothing(c.min) && value < c.min) || (!isnothing(c.max) && value > c.max)
        return "$(value) is not $(describe_check(c))"
    end
    return nothing
end

check_value(::IsDir, value) = isdir(value) ? nothing : "$(repr(value)) is not an existing directory"

describe_check(c::OneOf) = join(("`$(v)`" for v in c.values), ", ")
function describe_check(c::InRange)
    isnothing(c.max) && return "≥ $(c.min)"
    isnothing(c.min) && return "≤ $(c.max)"
    return "$(c.min) to $(c.max)"
end
describe_check(::IsDir) = "an existing directory"

"""
Checks on the settings of config section type `T`, as a `NamedTuple` from setting name to
[`ConfigCheck`](@ref). Settings without an entry accept any value of their type.
"""
config_checks(::Type) = (;)

################################################################################
# Config sections

"""
Input data: where it is and how it is laid out.
"""
@option struct DataSelectionConfig
    "Path to the model inputs. With HolisticElectricityModelData.jl, the test case folder under `runs/`."
    input_path::String
    "Base year of the simulation, as set in the input data. Not used yet: HEM assumes the default. This will be read from the input data instead (issue #50)."
    year_start::Int = DEFAULT_YEAR_START
    "Number of hours each representative hour stands for. Not used yet: HEM assumes the default. This will be read from the input data instead (issue #50)."
    delta_t::Int = DEFAULT_DELTA_T
    "Path to the stage 1 results. Required when `HEMOptions.market_structure` is `LocalDistributionAndDER`."
    stage_1_results_path::Maybe{String} = nothing
end

config_checks(::Type{DataSelectionConfig}) =
    (input_path = IsDir(), delta_t = InRange(1, 24), stage_1_results_path = IsDir())

"""
Where results go and which years to solve.
"""
@option struct RunOptionsConfig
    "Directory for the results. If not set, a directory named after the configuration is created under `DataSelection.input_path`."
    output_dir::Maybe{String} = nothing
    "Last simulation year to solve; must be one of the simulation years in the input data. Results for later years are left at their initial values, and the results directory gets a `_thru<end_year>` suffix. If not set, all years are solved."
    end_year::Maybe{Int} = nothing
end

"""
Solver settings.
"""
@option struct SimulationParametersConfig
    "Optimization solver."
    solver::String
    "Number of solver threads (Gurobi only). Set it to the number of CPUs allocated to the job so results do not depend on the node's core count. If not set, the solver's default is used."
    solver_threads::Maybe{Int} = nothing
end

config_checks(::Type{SimulationParametersConfig}) =
    (solver = OneOf(SOLVER_NAMES), solver_threads = InRange(1, nothing))

"""
Model-wide choices: market structure and which use cases are modeled.
"""
@option struct HEMOptionsConfig
    "Market structure: `WM` (wholesale market), `VIU` (vertically integrated utility) or `LocalDistributionAndDER`."
    market_structure::String
    "Whether customers' DER adoption is modeled."
    der_use_case::String
    "Whether customers' supply choice is modeled."
    supply_choice_use_case::String
    "Whether DER aggregators are modeled."
    der_aggregation_use_case::String
end

config_checks(::Type{HEMOptionsConfig}) = (
    market_structure = OneOf(MARKET_STRUCTURE_MAP),
    der_use_case = OneOf(DER_USE_CASE_MAP),
    supply_choice_use_case = OneOf(SUPPLY_CHOICE_USE_CASE_MAP),
    der_aggregation_use_case = OneOf(DER_AGGREGATION_USE_CASE_MAP),
)

"""
Regulator options. The `LocalDistributionRateMaker` section has the same settings.
"""
@option struct RegulatorConfig
    "Retail rate design."
    rate_design::String
    "Compensation for DG exports."
    net_metering_policy::String
    "Which TOU rate data to use, when `rate_design` is `TOU`."
    tou_suffix::String = "NE2025"
    "Planning reserve margin (fraction)."
    planning_reserve_margin::Float64 = 0.129
    "Allowed return on investment (fraction)."
    allowed_return_on_investment::Float64 = 0.112
end

config_checks(::Type{RegulatorConfig}) = (
    rate_design = OneOf(RATE_DESIGN_MAP),
    net_metering_policy = OneOf(NET_METERING_POLICY_MAP),
    tou_suffix = OneOf(TOU_SUFFIXES),
    planning_reserve_margin = InRange(0.0, 0.5),
    allowed_return_on_investment = InRange(0.0, 0.5),
)

"""
Independent power producer (IPP) options.
"""
@option struct IPPGroupConfig
    "Algorithm for the IPPs' capacity expansion problem."
    ipp_algorithm::String
end

config_checks(::Type{IPPGroupConfig}) = (ipp_algorithm = OneOf(IPP_ALGORITHM_MAP),)

"""
Customer options.
"""
@option struct CustomerGroupConfig
    "Which DER configurations customers can adopt."
    pv_adoption_type::String
end

config_checks(::Type{CustomerGroupConfig}) = (pv_adoption_type = OneOf(PV_ADOPTION_TYPE_MAP),)

"""
DER aggregator options.
"""
@option struct DERAggregatorConfig
    "Which storage incentive function (`dera_stor_incentive_function_<n>`) to use."
    incentive_curve::Int = 1
    "Fraction of the VIU's cost savings paid to the aggregator as revenue."
    frac_viu_cost_savings_as_revenue::Float64 = 0.1
end

config_checks(::Type{DERAggregatorConfig}) =
    (incentive_curve = InRange(1, 5), frac_viu_cost_savings_as_revenue = InRange(0.0, 1.0))

"""
A complete run configuration, as read from a YAML config file. Each field is a section of the
file. Load one with [`load_config`](@ref) and run it with [`run_hem(::HEMConfig)`](@ref).

Which agent sections are required depends on `HEMOptions.market_structure`; see
[`required_sections`](@ref HolisticElectricityModel.required_sections).
"""
@option struct HEMConfig
    DataSelection::DataSelectionConfig
    RunOptions::RunOptionsConfig = RunOptionsConfig()
    SimulationParameters::SimulationParametersConfig
    HEMOptions::HEMOptionsConfig
    Regulator::Maybe{RegulatorConfig} = nothing
    IPPGroup::Maybe{IPPGroupConfig} = nothing
    CustomerGroup::Maybe{CustomerGroupConfig} = nothing
    DERAggregator::DERAggregatorConfig = DERAggregatorConfig()
    LocalDistributionRateMaker::Maybe{RegulatorConfig} = nothing
end

"Default value of setting `field` of config section type `T`."
config_default(::Type{T}, field::Symbol) where {T} = Configurations.field_default(T, field)

################################################################################
# Loading, validating and saving

"""
Read the YAML config file at `path` and return the validated [`HEMConfig`](@ref).

Unknown settings, missing required settings, and values outside the allowed values are errors.
All invalid values are reported together.
"""
function load_config(path::AbstractString)
    return load_config(YAML.load_file(path; dicttype = Dict{String, Any}))
end

"""
Build and validate a [`HEMConfig`](@ref) from a dictionary with the layout of a config file.
"""
function load_config(dict::AbstractDict{String})
    config = from_dict(HEMConfig, dict)
    validate_config(config)
    warn_unused_settings(config)
    return config
end

"""
Warn about settings that are accepted but not used yet, when they are set to something other
than the value HEM actually uses.
"""
function warn_unused_settings(config::HEMConfig)
    data = config.DataSelection
    for (field, used) in ((:year_start, DEFAULT_YEAR_START), (:delta_t, DEFAULT_DELTA_T))
        value = getfield(data, field)
        if value != used
            @warn "DataSelection.$(field) is set to $(value), but it is not used yet: HEM " *
                  "uses $(used). It will be read from the input data instead (issue #50)."
        end
    end
    return
end

"""
Check every setting of `config` against [`config_checks`](@ref) and the requirements of its
market structure. Throws an `ArgumentError` listing every problem.
"""
function validate_config(config::HEMConfig)
    problems = String[]
    for section in fieldnames(HEMConfig)
        value = getfield(config, section)
        isnothing(value) && continue
        checks = config_checks(typeof(value))
        for (field, check) in pairs(checks)
            field_value = getfield(value, field)
            isnothing(field_value) && continue
            msg = check_value(check, field_value)
            isnothing(msg) || push!(problems, "$(section).$(field): $(msg)")
        end
    end
    for section in required_sections(config.HEMOptions.market_structure)
        if isnothing(getfield(config, section))
            push!(
                problems,
                "section $(section) is required when HEMOptions.market_structure is " *
                "$(config.HEMOptions.market_structure)",
            )
        end
    end
    if config.HEMOptions.market_structure == "LocalDistributionAndDER" &&
       isnothing(config.DataSelection.stage_1_results_path)
        push!(
            problems,
            "DataSelection.stage_1_results_path is required when HEMOptions.market_structure " *
            "is LocalDistributionAndDER",
        )
    end
    if !isempty(problems)
        throw(ArgumentError("Invalid configuration:\n  " * join(problems, "\n  ")))
    end
    return
end

"Sections of `HEMConfig` that are optional in general but required by the given market structure."
function required_sections(market_structure::AbstractString)
    market_structure == "VIU" && return (:Regulator, :CustomerGroup)
    market_structure == "WM" && return (:Regulator, :IPPGroup, :CustomerGroup)
    market_structure == "LocalDistributionAndDER" && return (:LocalDistributionRateMaker,)
    return ()
end

"""
Write `config` to `config.yaml` in `output_dir`, with every setting including defaults, so the
file records exactly what the run used. `RunOptions.output_dir` is set to `output_dir`.
"""
function save_config(config::HEMConfig, output_dir::AbstractString)
    run_options = RunOptionsConfig(; output_dir = output_dir, end_year = config.RunOptions.end_year)
    sections = Dict{Symbol, Any}(f => getfield(config, f) for f in fieldnames(HEMConfig))
    sections[:RunOptions] = run_options
    config = HEMConfig(; sections...)
    config_file = joinpath(output_dir, "config.yaml")
    YAML.write_file(config_file, to_dict(config; include_defaults = true, exclude_nothing = true))
    @info "Saved configuration to $config_file"
    return config_file
end

################################################################################
# From configuration to model options

"[`HEMOptions`](@ref) for `config`."
function hem_options(config::HEMConfig)
    c = config.HEMOptions
    return HEMOptions(
        MARKET_STRUCTURE_MAP[c.market_structure],
        DER_USE_CASE_MAP[c.der_use_case],
        SUPPLY_CHOICE_USE_CASE_MAP[c.supply_choice_use_case],
        DER_AGGREGATION_USE_CASE_MAP[c.der_aggregation_use_case],
    )
end

"An optimizer for the configured solver, with `attributes`."
solver_attributes(config::HEMConfig, attributes::Pair...) = JuMP.optimizer_with_attributes(
    () -> get_optimizer_for_solver(Symbol(config.SimulationParameters.solver)),
    attributes...,
)

function regulator_options(c::RegulatorConfig)
    return RegulatorOptions(
        RATE_DESIGN_MAP[c.rate_design],
        NET_METERING_POLICY_MAP[c.net_metering_policy];
        tou_suffix = c.tou_suffix,
        planning_reserve_margin = c.planning_reserve_margin,
        allowed_return_on_investment = c.allowed_return_on_investment,
    )
end

function ipp_options(config::HEMConfig)
    ipp_solvers = Dict()
    addsolvers_ipp!(ipp_solvers, :Ipopt)
    addsolvers_ipp!(ipp_solvers, Symbol(config.SimulationParameters.solver))
    return IPPOptions(IPP_ALGORITHM_MAP[config.IPPGroup.ipp_algorithm], ipp_solvers)
end

customer_options(config::HEMConfig) = CustomerOptions(
    PV_ADOPTION_TYPE_MAP[config.CustomerGroup.pv_adoption_type],
    solver_attributes(config),
)

der_aggregator_options(config::HEMConfig) = DERAggregatorOptions(
    solver_attributes(config);
    incentive_curve = config.DERAggregator.incentive_curve,
    frac_viu_cost_savings_as_revenue = config.DERAggregator.frac_viu_cost_savings_as_revenue,
)

"""
The agents and their options for `config`, as an `AgentOptionsStore`. Which agents take part
depends on the market structure in `hem_opts`.
"""
function agent_options(config::HEMConfig, ::HEMOptions{VIU})
    return AgentOptionsStore(
        Dict(
            Regulator => regulator_options(config.Regulator),
            Utility => UtilityOptions(solver_attributes(config)),
            CustomerGroup => customer_options(config),
            GreenDeveloper => GreenDeveloperOptions(solver_attributes(config)),
            DERAggregator => der_aggregator_options(config),
        ),
    )
end

function agent_options(config::HEMConfig, ::HEMOptions{WM})
    return AgentOptionsStore(
        Dict(
            Regulator => regulator_options(config.Regulator),
            IPPGroup => ipp_options(config),
            CustomerGroup => customer_options(config),
            GreenDeveloper => GreenDeveloperOptions(solver_attributes(config)),
            DERAggregator => der_aggregator_options(config),
        ),
    )
end

function agent_options(config::HEMConfig, ::HEMOptions{LocalDistributionAndDER})
    stage_1_results_dir = config.DataSelection.stage_1_results_path
    c = config.LocalDistributionRateMaker
    return AgentOptionsStore(
        Dict(
            LocalDistributionRateMaker => LocalDistributionRateMakerOptions(
                stage_1_results_dir,
                RATE_DESIGN_MAP[c.rate_design],
                NET_METERING_POLICY_MAP[c.net_metering_policy];
                tou_suffix = c.tou_suffix,
                planning_reserve_margin = c.planning_reserve_margin,
                allowed_return_on_investment = c.allowed_return_on_investment,
            ),
            DistributionUtility =>
                DistributionUtilityOptions(solver_attributes(config), stage_1_results_dir),
            LocalDistributionCustomer => LocalDistributionCustomerOptions(
                solver_attributes(config),
                stage_1_results_dir,
                1, # adoption_rate_file_index; not yet configurable
            ),
        ),
    )
end

"""
Run HEM as configured by `config` (see [`load_config`](@ref)). The configuration is saved to
`config.yaml` in the output directory before solving starts, so it is kept even if the run
fails. Other keyword arguments are passed to [`run_hem`](@ref).

Returns the output directory.
"""
function run_hem(config::HEMConfig; jump_model = [], force = true, kwargs...)
    solver = Symbol(config.SimulationParameters.solver)
    set_solver_threads!(config.SimulationParameters.solver_threads)
    @info "Running on environment $(splitpath(Base.active_project())[end-1]) with solver $(solver)"
    import_solver_package(solver)

    hem_opts = hem_options(config)
    return run_hem(
        config.DataSelection.input_path,
        hem_opts;
        agent_options = agent_options(config, hem_opts),
        force = force,
        jump_model = jump_model,
        output_dir = config.RunOptions.output_dir,
        end_year = config.RunOptions.end_year,
        before_solve = dir -> save_config(config, dir),
        kwargs...,
    )
end

################################################################################
# Documentation

"The `DocStr` of type `T`, or `nothing` if it has no docstring."
function type_docstr(::Type{T}) where {T}
    binding = Base.Docs.Binding(parentmodule(T), nameof(T))
    meta = Base.Docs.meta(parentmodule(T))
    haskey(meta, binding) || return nothing
    return first(values(meta[binding].docs))
end

"Docstring text of type `T` (empty if it has none)."
function type_docstring(::Type{T}) where {T}
    doc = type_docstr(T)
    # doc.text also holds the DocStringExtensions templates; keep only the text itself
    return isnothing(doc) ? "" : strip(join(filter(x -> x isa AbstractString, collect(doc.text))))
end

"Docstrings of the fields of type `T`, keyed by field name."
function field_docstrings(::Type{T}) where {T}
    doc = type_docstr(T)
    isnothing(doc) && return Dict{Symbol, Any}()
    return get(doc.data, :fields, Dict{Symbol, Any}())
end

"`T` without `Nothing`: the `X` of an optional field type `Maybe{X}`, or `T` itself."
section_type(T::Type) = T isa Union ? (T.a === Nothing ? T.b : T.a) : T

type_description(T::Type) = _type_description(section_type(T))
_type_description(::Type{String}) = "text"
_type_description(::Type{Int}) = "integer"
_type_description(::Type{Float64}) = "number"
_type_description(T::Type) = string(T)

function default_description(::Type{T}, field::Symbol) where {T}
    default = config_default(T, field)
    default === Configurations.no_default && return "required"
    isnothing(default) && return "not set"
    return "`$(default)`"
end

"""
Markdown for the "Configuration reference" documentation page: each section of the config file
with its settings, their types, defaults, allowed values and descriptions.
"""
function config_reference_markdown()
    io = IOBuffer()
    println(io, "# Configuration reference")
    println(io)
    println(
        io,
        "HEM runs are configured with a YAML file; see `script/configs/template.yaml` for an " *
        "example, and run one with `julia script/hem.jl <config file>`. Each top-level key is a " *
        "section, listed below. Settings with a default may be left out. This page is generated " *
        "from the `HEMConfig` section types in `src/config.jl`.",
    )
    println(io)
    println(io, type_docstring(HEMConfig))
    println(io)
    println(io, "Sections required by each market structure:")
    println(io)
    for market_structure in sort!(collect(keys(MARKET_STRUCTURE_MAP)))
        sections = join(("`$(s)`" for s in required_sections(market_structure)), ", ")
        println(io, "- `$(market_structure)`: $(sections)")
    end
    for section in fieldnames(HEMConfig)
        T = section_type(fieldtype(HEMConfig, section))
        section_default = config_default(HEMConfig, section)
        println(io)
        println(io, "## `", section, "`")
        println(io)
        if section == :LocalDistributionRateMaker
            println(io, "Same settings as `Regulator`.")
            println(io)
        end
        println(io, type_docstring(T))
        println(io)
        if isnothing(section_default)
            println(io, "Required for some market structures (see above).")
            println(io)
        elseif section_default !== Configurations.no_default
            println(io, "This section is optional; every setting has a default.")
            println(io)
        end
        docs = field_docstrings(T)
        checks = config_checks(T)
        println(io, "| Setting | Type | Default | Allowed values | Description |")
        println(io, "|---|---|---|---|---|")
        for field in fieldnames(T)
            allowed = haskey(checks, field) ? describe_check(checks[field]) : ""
            description = replace(strip(string(get(docs, field, ""))), "\n" => " ", "|" => "\\|")
            println(
                io,
                "| `$(field)` | $(type_description(fieldtype(T, field))) | ",
                "$(default_description(T, field)) | $(allowed) | $(description) |",
            )
        end
    end
    return String(take!(io))
end
