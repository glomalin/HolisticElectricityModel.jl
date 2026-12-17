# Building blocks for config sections (see src/config.jl).
#
# Each section of the YAML run config is an `@option` struct (Configurations.jl). A section is
# defined next to the code it configures: agent sections sit beside the agent's options struct
# in src/agents/, and run-level sections are in src/config.jl. A section's struct gives each
# setting's type, default and docstring. Its `config_checks` method gives the allowed values.
# The options constructors take their defaults from the section struct, so each default is
# defined once.

"""
A check on the value of a config setting: [`OneOf`](@ref), [`InRange`](@ref), [`EachOf`](@ref) or [`IsDir`](@ref).
Each check validates a value (`check_value`) and describes itself for the docs (`describe_check`).
"""
abstract type ConfigCheck end

"The value must be one of `values`."
struct OneOf <: ConfigCheck
    values::Vector{String}
end
OneOf(mapping::AbstractDict) = OneOf(sort!(collect(String.(keys(mapping)))))

"""
The value must be between `min` and `max`, inclusive unless `open_min` or `open_max` is set;
`nothing` means no limit.
"""
struct InRange <: ConfigCheck
    min::Union{Real, Nothing}
    max::Union{Real, Nothing}
    open_min::Bool
    open_max::Bool
end
InRange(min, max; open_min::Bool = false, open_max::Bool = false) = InRange(min, max, open_min, open_max)

"The value must be a list with at least one entry, each passing `check`."
struct EachOf <: ConfigCheck
    check::ConfigCheck
end

"The value must be an existing directory."
struct IsDir <: ConfigCheck end

"Return `nothing` if `value` passes `check`, or a message saying why not."
function check_value(c::OneOf, value)
    return value in c.values ? nothing : "$(repr(value)) is not one of $(join(c.values, ", "))"
end

function check_value(c::InRange, value)
    below = !isnothing(c.min) && (c.open_min ? value <= c.min : value < c.min)
    above = !isnothing(c.max) && (c.open_max ? value >= c.max : value > c.max)
    if below || above
        return "$(value) is not $(describe_check(c))"
    end
    return nothing
end

function check_value(c::EachOf, values)
    isempty(values) && return "must have at least one entry"
    problems = filter(!isnothing, [check_value(c.check, v) for v in values])
    return isempty(problems) ? nothing : join(problems, ", ")
end

check_value(::IsDir, value) = isdir(value) ? nothing : "$(repr(value)) is not an existing directory"

describe_check(c::OneOf) = join(("`$(v)`" for v in c.values), ", ")
function describe_check(c::InRange)
    if !isnothing(c.min) && !isnothing(c.max) && !c.open_min && !c.open_max
        return "$(c.min) to $(c.max)"
    end
    limits = String[]
    isnothing(c.min) || push!(limits, "$(c.open_min ? ">" : "≥") $(c.min)")
    isnothing(c.max) || push!(limits, "$(c.open_max ? "<" : "≤") $(c.max)")
    return join(limits, " and ")
end
describe_check(c::EachOf) = "a list, each entry $(describe_check(c.check))"
describe_check(::IsDir) = "an existing directory"

"""
Checks on the settings of config section type `T`, as a `NamedTuple` from setting name to
[`ConfigCheck`](@ref). Settings without an entry accept any value of their type.
"""
config_checks(::Type) = (;)

"""
Problems that involve more than one setting of config section type `T` (e.g. one setting must be
at least another), for a section value `values`. Defaults to none.
"""
cross_setting_problems(::Type, values) = String[]

"""
Problems with `values` (any object with fields, or a `NamedTuple`) under the checks of config
section type `T`, as messages starting with the setting name. Fields `values` lacks, and
`nothing` values, are skipped. Sections nested in `values` are checked too, with messages
starting `<section>.<setting>`.
"""
function setting_problems(::Type{T}, values) where {T}
    problems = String[]
    for (field, check) in pairs(config_checks(T))
        hasproperty(values, field) || continue
        value = getproperty(values, field)
        isnothing(value) && continue
        msg = check_value(check, value)
        isnothing(msg) || push!(problems, "$(field): $(msg)")
    end
    values isa T || return problems
    append!(problems, cross_setting_problems(T, values))
    for field in fieldnames(T)
        value = getfield(values, field)
        if Configurations.is_option(typeof(value))
            append!(problems, ("$(field).$(p)" for p in setting_problems(typeof(value), value)))
        end
    end
    return problems
end

"""
Throw an `ArgumentError` if any of `values` fails the checks of config section type `T`. Options
constructors use this so options built in code meet the same rules as a config file.
"""
function check_settings(::Type{T}, values) where {T}
    problems = setting_problems(T, values)
    if !isempty(problems)
        throw(ArgumentError("Invalid $(nameof(T)) settings: " * join(problems, "; ")))
    end
    return
end

"Default value of setting `field` of config section type `T`."
config_default(::Type{T}, field::Symbol) where {T} = Configurations.field_default(T, field)

"An optimizer for `solver` (e.g. `:Gurobi`), with `attributes`."
solver_attributes(solver::Symbol, attributes::Pair...) =
    JuMP.optimizer_with_attributes(() -> get_optimizer_for_solver(solver), attributes...)
