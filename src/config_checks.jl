# Building blocks for config sections (see src/config.jl).
#
# Each section of the YAML run config is an `@option` struct (Configurations.jl). A section is
# defined next to the code it configures: agent sections sit beside the agent's options struct
# in src/agents/, and run-level sections are in src/config.jl. A section's struct gives each
# setting's type, default and docstring. Its `config_checks` method gives the allowed values.
# The options constructors take their defaults from the section struct, so each default is
# defined once.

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

"""
Problems with `values` (any object with fields, or a `NamedTuple`) under the checks of config
section type `T`, as messages starting with the setting name. Fields `values` lacks, and
`nothing` values, are skipped.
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
