
abstract type FieldValidator end

struct FieldValidatorBasic <: FieldValidator
    name::String
    func::Function
end

struct FieldValidatorHasDefault <: FieldValidator
    name::String
    func::Function
    default::Any
end

function validate(section::String, validator::FieldValidator, value::Any)
    ret, msg_or_value = validator.func(value)
    if !ret
        error("Error in $section, $(validator.name): $msg_or_value")
    end
    return msg_or_value
end

function check_chain(value, checks::Vector)
    ret = nothing; msg_or_value=nothing
    for check in checks
        ret, msg_or_value = check(value)
        if !ret
            return ret, msg_or_value
        end
    end
    return ret, msg_or_value
end

function check_in_collection(value, collection)
    if !(value in collection)
        return false, "$value not in $collection"
    end
    return true, value
end

function check_iterable(value, min_length, func)
    if length(value) < min_length
        return false, "only contains $length(value) elements, when at least $min_length are required"
    end
    result = []
    for x in value
        ret, msg_or_value = func(x)
        if !ret
            return ret, msg_or_value
        end
        push!(result, msg_or_value)
    end
    return true, typeof(value)(result)
end

function check_integer(value; min=nothing, max=nothing)
    result = value isa String ? Base.parse(Int, value) : Int(value)

    return _check_bounds(result; min=min, max=max)
end

function check_float(value; min=nothing, max=nothing)
    result = value isa String ? Base.parse(Float64, value) : Float64(value)

    return _check_bounds(result; min=min, max=max)
end

function _check_bounds(result; min=nothing, max=nothing)
    if !isnothing(min) && (result < min)
        return false, "$result < minimum value $min"
    end
    if !isnothing(max) && (result > max)
        return false, "$result > maximum value $max"
    end

    return true, result
end

function check_string(value)
    return true, String(value)
end

function check_symbol(value)
    return true, Symbol(value)
end

function check_bool(value)
    return true, Bool(value)
end

function parse(config::Dict{Any,Any}, section::String, validators::Dict{String,Vector})
    if !(section in keys(config))
        error("Invalid config section: $section.")
    end

    fields::Dict{String,Any} = config[section]
    field_validators = validators[section]
    order = Vector{String}()

    for validator in field_validators
        push!(order, validator.name)
        fields[validator.name] = get(fields, validator.name, nothing)
    end

    return _parse_and_validate_fields(section, fields, field_validators, order)
end

function parse(config::Dict{Any,Any}, section::String, validators::Dict{String,Vector}, options...)
    
    if !(section in keys(config))
        error("Invalid config section: $section.")
    end

    fields = Dict{String,Any}()
    field_validators = validators[section]
    order = Vector{String}()

    if length(options) == 0
        fields = config[section]
    else
        for field in options
            push!(order, field)
            field in keys(config[section]) ? (fields[field] = config[section][field]) : fields[field] = nothing
        end
    end

    return _parse_and_validate_fields(section, fields, field_validators, order)

end

function _parse_and_validate_fields(section::String, fields::Dict{String,Any}, field_validators::Vector{<:FieldValidator}, order::Vector{String})

    result = []
    for field in order
        value = get(fields, field, nothing)
        validator = filter(v -> v.name == field, field_validators)
        if length(validator) == 0
            error("No validator found for field $field in section $section")
        else
            if isnothing(value)
                if validator[1] isa FieldValidatorBasic
                    error("Did not find field $field in $section")
                end
                push!(result, validator[1].default)
            else
                push!(result, validate(section, validator[1], value))
            end
        end
    end
    return result
end

function unpack_config_struct(config, config_field, option_dict)
    # if the config_field isn't supported
    if !(config_field in keys(config))
        error("Invalid config field: $config_field.")
        # elseif the option specified in the yaml for the config_field isn't an acceptable option
    elseif !(config[config_field] in option_dict[config_field])
        error("Invalid option $config[config_field] for config_field $config_field.")
        # all good -- unpack and return
    else
        config[config_field]
    end
end

"""
Validate an `IPPGroup: mppdc:` block: every key must be a field of `MPPDCSettings`, and each
value is converted to that field's type. Returns keyword arguments for `MPPDCSettings`. Range
checks are done by the `MPPDCSettings` constructor.
"""
function check_mppdc_settings(value)
    if !(value isa AbstractDict)
        return false, "expected a mapping of MPPDCSettings fields, got $(value)"
    end
    kwargs = Dict{Symbol, Any}()
    for (key, val) in value
        field = Symbol(key)
        if !(field in fieldnames(MPPDCSettings))
            return false, "unknown setting $(key); valid settings are $(join(fieldnames(MPPDCSettings), ", "))"
        end
        T = fieldtype(MPPDCSettings, field)
        ret, msg_or_value = T <: Integer ? check_integer(val) : check_float(val)
        if !ret
            return false, "$(key): $(msg_or_value)"
        end
        kwargs[field] = msg_or_value
    end
    return true, kwargs
end

function check_and_return_from_map(value::AbstractString, mapping::Dict)
    check_in_collection(value, keys(mapping))
    return true, mapping[value]
end

function check_path(value)
    if !(isdir(value))
        return false, "$(value) not a valid path"
    end
    return true, value
end

function _get_dict_from_options(options::T) where T <: Options
    struct_dict = Dict{String, Any}()
    for field in fieldnames(T)
        if field == :solvers
            continue
        end
        value = getfield(options, field)
        if value isa Options
            struct_dict["$(field)"] = _get_dict_from_options(value)
        elseif value isa Number || value isa AbstractString || value isa Bool
            struct_dict["$(field)"] = value
        else
            struct_dict["$(field)"] = "$(typeof(value))"
        end
    end
    return struct_dict
end

function save_config(
    solver::Symbol,
    input_path::AbstractString,
    options::HEMOptions,
    agent_options::AgentOptionsStore,
    output_dir::AbstractString;
    end_year::Union{Int, Nothing} = nothing,
    solver_threads::Union{Int, Nothing} = nothing,
)
    config_file = joinpath(output_dir, "config.yaml")
    run_config = Dict{Any, Any}()
    run_config["DataSelection"] = Dict("input_path" => input_path)
    run_config["RunOptions"] = Dict{String, Any}("output_dir" => output_dir)
    if !isnothing(end_year)
        run_config["RunOptions"]["end_year"] = end_year
    end
    run_config["SimulationParameters"] = Dict{String, Any}("solver" => "$(solver)")
    if !isnothing(solver_threads)
        run_config["SimulationParameters"]["solver_threads"] = solver_threads
    end
    run_config["$(nameof(typeof(options)))"] = _get_dict_from_options(options)
    for (agent_type, agent_opts) in agent_options.data
        run_config["$(agent_type)"] = _get_dict_from_options(agent_opts)
    end
    # delete empty keys
    run_config = filter(kv -> !isempty(kv[2]), run_config)
    open(config_file, "w") do file
        # write structs as attribute name => value pairs
        YAML.write(file, run_config)
    end
    @info "Saved configuration to $config_file"
end