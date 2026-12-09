# Run configuration: `HEMConfig` gathers the sections of the YAML config file.
#
# The run-level sections (DataSelection, RunOptions, SimulationParameters) are defined here.
# The other sections are defined next to the options they configure: `HEMOptionsConfig` in
# src/agents/common.jl and each agent's section in its file in src/agents/ (see
# src/config_checks.jl). From the section structs and their `config_checks` come:
# - loading and validating a config file (`load_config`),
# - writing the configuration a run used (`save_config`), and
# - the "Configuration reference" documentation page (`config_reference_markdown`).

################################################################################
# Run-level settings

const SOLVER_NAMES = ["Gurobi", "Xpress"]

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
A complete run configuration, as read from a YAML config file. Each field is a section of the
file. Load one with [`load_config`](@ref) and run it with [`run_hem(::HEMConfig)`](@ref).

Which agent sections are used depends on `HEMOptions.market_structure`; see
[`used_sections`](@ref HolisticElectricityModel.used_sections). [`load_config`](@ref) fills in
used sections that were left out (when every setting has a default) and drops unused ones.
"""
@option struct HEMConfig
    DataSelection::DataSelectionConfig
    RunOptions::RunOptionsConfig = RunOptionsConfig()
    SimulationParameters::SimulationParametersConfig
    HEMOptions::HEMOptionsConfig
    Regulator::Maybe{RegulatorConfig} = nothing
    IPPGroup::Maybe{IPPGroupConfig} = nothing
    CustomerGroup::Maybe{CustomerGroupConfig} = nothing
    DERAggregator::Maybe{DERAggregatorConfig} = nothing
    LocalDistributionRateMaker::Maybe{RegulatorConfig} = nothing
end

################################################################################
# Loading, validating and saving

"""
Read the YAML config file at `path` and return the validated [`HEMConfig`](@ref).

Unknown settings, missing required settings, and values outside the allowed values are errors.
All invalid values are reported together. Agent sections the market structure uses but the file
leaves out get their defaults. Agent sections it doesn't use are dropped, with an `@info` message.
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
    return with_used_sections(config)
end

"Optional (agent) sections of `HEMConfig`."
agent_sections() = filter(f -> config_default(HEMConfig, f) === nothing, fieldnames(HEMConfig))

"Agent sections of `HEMConfig` that the given market structure uses."
function used_sections(market_structure::AbstractString)
    market_structure == "VIU" && return (:Regulator, :CustomerGroup, :DERAggregator)
    market_structure == "WM" && return (:Regulator, :IPPGroup, :CustomerGroup, :DERAggregator)
    market_structure == "LocalDistributionAndDER" && return (:LocalDistributionRateMaker,)
    return ()
end

"Sections the market structure uses that have a setting without a default, so must be given."
function required_sections(market_structure::AbstractString)
    return filter(used_sections(market_structure)) do section
        T = section_type(fieldtype(HEMConfig, section))
        any(f -> config_default(T, f) === Configurations.no_default, fieldnames(T))
    end
end

"`config` with every used agent section present (with defaults if left out) and unused ones removed."
function with_used_sections(config::HEMConfig)
    market_structure = config.HEMOptions.market_structure
    sections = Dict{Symbol, Any}(f => getfield(config, f) for f in fieldnames(HEMConfig))
    for section in agent_sections()
        if section in used_sections(market_structure)
            if isnothing(sections[section])
                sections[section] = section_type(fieldtype(HEMConfig, section))()
            end
        elseif !isnothing(sections[section])
            @info "Ignoring config section $(section): it is not used when " *
                  "HEMOptions.market_structure is $(market_structure)"
            sections[section] = nothing
        end
    end
    return HEMConfig(; sections...)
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
        append!(problems, ("$(section).$(p)" for p in setting_problems(typeof(value), value)))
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

"""
Write `config` to `config.yaml` in `output_dir`, with every setting including defaults, so the
file records exactly what the run used. Sections that are `nothing` (for a config from
[`load_config`](@ref), the agent sections the market structure doesn't use) are left out.
`RunOptions.output_dir` is set to `output_dir`.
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

"The configured solver, e.g. `:Gurobi`."
config_solver(config::HEMConfig) = Symbol(config.SimulationParameters.solver)

"""
The agents and their options for `config`, as an `AgentOptionsStore`. Which agents take part
depends on the market structure in `hem_opts`.
"""
function agent_options(config::HEMConfig, ::HEMOptions{VIU})
    return AgentOptionsStore(
        Dict(
            Regulator => RegulatorOptions(config.Regulator),
            Utility => UtilityOptions(solver_attributes(config_solver(config))),
            CustomerGroup => CustomerOptions(config.CustomerGroup, config_solver(config)),
            GreenDeveloper => GreenDeveloperOptions(solver_attributes(config_solver(config))),
            DERAggregator => DERAggregatorOptions(config.DERAggregator, config_solver(config)),
        ),
    )
end

function agent_options(config::HEMConfig, ::HEMOptions{WM})
    return AgentOptionsStore(
        Dict(
            Regulator => RegulatorOptions(config.Regulator),
            IPPGroup => IPPOptions(config.IPPGroup, config_solver(config)),
            CustomerGroup => CustomerOptions(config.CustomerGroup, config_solver(config)),
            GreenDeveloper => GreenDeveloperOptions(solver_attributes(config_solver(config))),
            DERAggregator => DERAggregatorOptions(config.DERAggregator, config_solver(config)),
        ),
    )
end

function agent_options(config::HEMConfig, ::HEMOptions{LocalDistributionAndDER})
    stage_1_results_dir = config.DataSelection.stage_1_results_path
    solver = config_solver(config)
    return AgentOptionsStore(
        Dict(
            LocalDistributionRateMaker =>
                LocalDistributionRateMakerOptions(config.LocalDistributionRateMaker, stage_1_results_dir),
            DistributionUtility =>
                DistributionUtilityOptions(solver_attributes(solver), stage_1_results_dir),
            LocalDistributionCustomer => LocalDistributionCustomerOptions(
                solver_attributes(solver),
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
    config = with_used_sections(config)  # a no-op for a config from load_config
    solver = config_solver(config)
    set_solver_threads!(config.SimulationParameters.solver_threads)
    @info "Running on environment $(splitpath(Base.active_project())[end-1]) with solver $(solver)"
    import_solver_package(solver)

    # The solver package was loaded inside this call, so its methods are newer than the call
    # and can't be called from it ("method too new to be called from this world context").
    # Run the rest in the latest world, where they can.
    return Base.invokelatest() do
        hem_opts = HEMOptions(config.HEMOptions)
        run_hem(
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
_type_description(T::Type) = Configurations.is_option(T) ? "section" : string(T)

function default_description(::Type{T}, field::Symbol) where {T}
    Configurations.is_option(fieldtype(T, field)) && return "see below"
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
        "from the config section types: the run-level sections in `src/config.jl`, the others next "*
        "to the options they configure in `src/agents/`.",
    )
    println(io)
    println(io, type_docstring(HEMConfig))
    println(io)
    println(io, "Agent sections used by each market structure (optional ones, whose settings all ")
    println(io, "have defaults, in parentheses). Sections a market structure doesn't use are ignored.")
    println(io)
    for market_structure in sort!(collect(keys(MARKET_STRUCTURE_MAP)))
        required = required_sections(market_structure)
        sections = join(
            (s in required ? "`$(s)`" : "(`$(s)`)" for s in used_sections(market_structure)),
            ", ",
        )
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
            println(io, "Used by some market structures (see above).")
            println(io)
        elseif section_default !== Configurations.no_default
            println(io, "This section is optional; every setting has a default.")
            println(io)
        end
        write_settings_table(io, T, string(section))
    end
    return String(take!(io))
end

"""
Write the table of settings of config section type `T` to `io`, then a subsection for each
section nested in it, named `<name>.<field>`.
"""
function write_settings_table(io::IO, ::Type{T}, name::AbstractString) where {T}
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
    for field in fieldnames(T)
        S = fieldtype(T, field)
        Configurations.is_option(S) || continue
        println(io)
        println(io, "### `$(name).$(field)`")
        println(io)
        println(io, type_docstring(S))
        println(io)
        if all(f -> config_default(S, f) !== Configurations.no_default, fieldnames(S))
            println(io, "Optional; every setting has a default.")
            println(io)
        end
        write_settings_table(io, S, "$(name).$(field)")
    end
    return
end
