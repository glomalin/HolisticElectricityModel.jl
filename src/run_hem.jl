function create_agents_and_opts(input_dir::AbstractString, model_data::HEMData, agent_options::AgentOptionsStore, ::HEMOptions{VIU})

    regulator_options = get_agent_option(Regulator, agent_options)
    utility_options = get_agent_option(Utility, agent_options)
    customer_options = get_agent_option(CustomerGroup, agent_options)
    green_developer_options = get_agent_option(GreenDeveloper, agent_options)
    dera_options = get_agent_option(DERAggregator, agent_options)

    regulator = Regulator(input_dir, model_data, regulator_options)
    utility = Utility(input_dir, model_data)
    customers = CustomerGroup(input_dir, model_data)
    green_developer = GreenDeveloper(input_dir, model_data)
    dera = DERAggregator(input_dir, model_data, dera_options)

    # the sequence of simulation matters a lot! (e.g., the year DER aggregation is picked is dependent on this)
    agents_and_opts = [
        AgentAndOptions(utility, utility_options),
        AgentAndOptions(regulator, regulator_options),
        AgentAndOptions(customers, customer_options),
        AgentAndOptions(green_developer, green_developer_options),
        AgentAndOptions(dera, dera_options),
    ]

    return agents_and_opts
end

function create_agents_and_opts(input_dir::AbstractString, model_data::HEMData, agent_options::AgentOptionsStore, ::HEMOptions{WM})

    regulator_options = get_agent_option(Regulator, agent_options)
    ipp_options = get_agent_option(IPPGroup, agent_options)
    customer_options = get_agent_option(CustomerGroup, agent_options)
    green_developer_options = get_agent_option(GreenDeveloper, agent_options)
    dera_options = get_agent_option(DERAggregator, agent_options)

    regulator = Regulator(input_dir, model_data, regulator_options)
    ipp = IPPGroup(input_dir, model_data)
    customers = CustomerGroup(input_dir, model_data)
    green_developer = GreenDeveloper(input_dir, model_data)
    dera = DERAggregator(input_dir, model_data, dera_options)

    # the sequence of simulation matters a lot! (e.g., the year DER aggregation is picked is dependent on this)
    agents_and_opts = [
        AgentAndOptions(ipp, ipp_options),
        AgentAndOptions(regulator, regulator_options),
        AgentAndOptions(customers, customer_options),
        AgentAndOptions(green_developer, green_developer_options),
        AgentAndOptions(dera, dera_options),
    ]

    return agents_and_opts
end

function create_agents_and_opts(input_dir::AbstractString, model_data::HEMData, agent_options::AgentOptionsStore, ::HEMOptions{LocalDistributionAndDER})

    # Need to ensure the order of agents is correct
    rate_maker_options = get_agent_option(LocalDistributionRateMaker, agent_options)
    distribution_utility_options = get_agent_option(DistributionUtility, agent_options)
    customer_options = get_agent_option(LocalDistributionCustomer, agent_options)

    rate_maker = LocalDistributionRateMaker(input_dir, model_data, rate_maker_options)
    distribution_utility = DistributionUtility(input_dir, model_data, distribution_utility_options)
    customers = LocalDistributionCustomer(input_dir, model_data, customer_options)

    agents_and_opts = [
        AgentAndOptions(rate_maker, rate_maker_options),
        AgentAndOptions(customers, customer_options),
        AgentAndOptions(distribution_utility, distribution_utility_options),
    ]
    return agents_and_opts
end

"""
Return the simulation years (as `Int`s) over the full horizon `model_data.index_y_fix`.
"""
get_simulation_years(model_data::HEMData) =
    [Int(model_data.year(y)) for y in model_data.index_y_fix.elements]

"""
Check a requested `end_year` against the simulation years and return the value to use.

- `nothing` -> `nothing` (solve all years)
- `end_year` at or after the last simulation year -> `nothing`, with a log message
  (`@info` if equal, `@warn` if after)
- `end_year` one of the other simulation years -> `end_year`
- otherwise (before the first year, or not a simulation year) -> error
"""
resolve_end_year(end_year::Nothing, sim_years::AbstractVector{<:Integer}) = nothing

function resolve_end_year(end_year::Integer, sim_years::AbstractVector{<:Integer})
    last_year = last(sim_years)
    if end_year == last_year
        @info "end_year = $end_year is the last simulation year; running all years without truncation."
        return nothing
    elseif end_year > last_year
        @warn "end_year = $end_year is after the last simulation year ($last_year); running all years without truncation."
        return nothing
    elseif !(end_year in sim_years)
        error("end_year = $end_year is not one of the simulation years $(sim_years)")
    end
    return Int(end_year)
end

resolve_end_year(end_year, model_data::HEMData) =
    resolve_end_year(end_year, get_simulation_years(model_data))

"""
Return the results directory for a run truncated at `end_year`: `output_dir` with a
`_thru<end_year>` suffix, or `output_dir` unchanged if `end_year` is `nothing`. Trailing
path separators are stripped first, so `"Results/"` becomes `"Results_thru2023"` rather
than a subdirectory.
"""
end_year_output_dir(output_dir::AbstractString, ::Nothing) = output_dir
end_year_output_dir(output_dir::AbstractString, end_year::Integer) =
    rstrip(output_dir, ['/', '\\']) * "_thru$(end_year)"

"""
Base year of the simulation that HEM assumes for the input data. It will come from the input
data itself once the data records it (issue #50).
"""
const DEFAULT_YEAR_START = 2020

"""
Hours per representative hour that HEM assumes for the input data. It will come from the input
data itself once the data records it (issue #50).
"""
const DEFAULT_DELTA_T = 4

"""
Solve the problem with the given inputs.

# Arguments
- `input_dir::AbstractString`: Directory containing input data. Outputs will be recorded in
  a subdirectory.
- `options::HEMOptions`:
- `ipp_options::IPPOptions`: Independent Power Producer options. Defaults to NullAgentOptions.
- `regulator_options::RegulatorOptions`: Regulator options. Defaults to NullAgentOptions.
- `utility_options::RegulatorOptions`: Regulator options. Defaults to NullAgentOptions.
- `max_iterations::Int`: Maximum number of iterations per simulation year. Defaults to 1: each
  year is solved once, without iterating to convergence (single-pass mode; see
  https://github.com/glomalin/HolisticElectricityModel.jl/issues/9). With more than 1, the run
  fails if a year has not converged after that many iterations.
- `window_length::Int`:
- `force::Bool`: If true, overwrite results if a directory already exists.
- `jump_model::Any`: Jump model to use for the simulation.
- `output_dir::Union{<:AbstractString, Nothing}`: Directory to save results. If `nothing`, it will be set to
  `input_dir` with a prefix based on the options and agents.
- `delta_t::Int`: Number of hours per representative hour. Defaults to 4.
- `year_start::Int`: The base year for the simulation. Defaults to 2020.
- `end_year::Union{Int, Nothing}`: Last simulation year to solve. If set, the run stops after
  the window starting in `end_year` (results for later years are initial values only) and
  the output directory name (default or user-specified) gets a `_thru<end_year>` suffix. If
  `end_year` is at or after the last simulation year, it is ignored (with a log message) and all
  years are solved. Otherwise it must be one of the simulation years. Defaults to `nothing`
  (solve all years).
- `before_solve::Function`: Called with the resolved output directory after it is created and
  before solving starts, e.g. to save the run configuration there so it is kept even if the
  run fails. Defaults to doing nothing.

Before calling `before_solve`, writes `run_info.yaml` to the output directory with
`status: running`, the start time and the run's provenance (see `run_provenance`; `end_year`
is recorded as resolved, so `null` if all years are solved). When the run ends, the file is
updated with `status: complete` and `last_completed_year` (the start year of the last window
solved), or `status: failed` and the error (see `save_results_after_failure`); a failure in
`before_solve` or elsewhere outside the year loop leaves `failed_year` null.
"""
function run_hem(
    input_dir::AbstractString,
    options::HEMOptions;
    agent_options::AgentOptionsStore,
    max_iterations=1,
    window_length=1,
    force=false,
    jump_model::Any,
    output_dir::Union{<:AbstractString, Nothing} = nothing,
    delta_t::Int = DEFAULT_DELTA_T,
    year_start::Int = DEFAULT_YEAR_START,
    end_year::Union{Int, Nothing} = nothing,
    before_solve::Function = output_dir -> nothing,
)
    model_data = HEMData(input_dir;
        year_start=year_start,
        delta_t=delta_t,
        )

    end_year = resolve_end_year(end_year, model_data)

    agents_and_opts = create_agents_and_opts(input_dir, model_data, agent_options, options)

    file_prefix = get_file_prefix(options, agents_and_opts)
    if isnothing(output_dir)
        output_dir = joinpath(input_dir, file_prefix)
    end
    output_dir = end_year_output_dir(output_dir, end_year)
    
    if isdir(output_dir)
        if force
            rm(output_dir, recursive=true)
        else
            error("$output_dir already exists. Move the existing directory or set force=true to overwrite.")
        end
    end
    mkdir(output_dir)
    logger = configure_logging(
        console_level=Logging.Info,
        file_level=Logging.Info,
        filename=joinpath(output_dir, "run_hem.log"),
    )

    try
        @info "Output directory: $(output_dir)"
        write_run_info(
            output_dir,
            run_provenance(; input_dir, output_dir, file_prefix, delta_t, year_start, end_year),
        )
        before_solve(output_dir)
        last_completed_year = solve_equilibrium_problem!(
            options,
            model_data,
            agents_and_opts,
            output_dir,
            max_iterations,
            window_length,
            jump_model,
            end_year,
        )
        update_run_info(
            output_dir;
            status = "complete",
            finished_at = utc_timestamp(),
            last_completed_year = last_completed_year,
        )
    catch
        record_run_failure(output_dir, current_exceptions())
        rethrow()
    finally
        close(logger)
    end

    return output_dir
end

"""
Record in `run_info.yaml` that the run in `output_dir` failed: set `status: failed`,
`finished_at` and `error`, keeping the other fields. If the error happened in the year loop,
`save_results_after_failure` has already set `failed_year` and `last_completed_year`; otherwise
(e.g. in `before_solve`, the agent method check, or saving results after the last year) they
stay null. Does nothing if there is no `run_info.yaml`, i.e. writing it is what failed. Errors
while writing are logged and do not replace the original error.
"""
function record_run_failure(output_dir::AbstractString, exceptions)
    try
        isempty(read_run_info(output_dir)) && return
        update_run_info(
            output_dir;
            status = "failed",
            finished_at = utc_timestamp(),
            error = truncated_error_message(exceptions),
        )
    catch
        @error "Could not update $(RUN_INFO_FILENAME)." exception = current_exceptions()
    end
    return
end
