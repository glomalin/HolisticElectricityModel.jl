# Machine-readable run status and provenance, written to run_info.yaml in the output
# directory by run_hem and updated when the run finishes or fails.

"""
Version of the layout of HEM output files (file names, columns, directory layout), recorded
in `run_info.yaml` so that analysis code can tell which layout a results directory
uses. Bump it whenever output file names, columns or layout change.
"""
const OUTPUT_SCHEMA_VERSION = 1

const RUN_INFO_FILENAME = "run_info.yaml"

"Current UTC time in ISO 8601 format, e.g. `2026-12-03T17:04:05Z`."
utc_timestamp() = Dates.format(Dates.now(Dates.UTC), Dates.dateformat"yyyy-mm-ddTHH:MM:SS") * "Z"

"""
Return `(commit, dirty)` for the git checkout at `dir`, or `(nothing, nothing)` if `dir` is
not the root of a git repository (e.g. a package installed with `Pkg.add`) or it cannot be
read.
"""
function git_status(dir::AbstractString)
    try
        repo = LibGit2.GitRepo(dir)
        try
            return string(LibGit2.head_oid(repo)), LibGit2.isdirty(repo)
        finally
            close(repo)
        end
    catch
        return nothing, nothing
    end
end

"SHA-1 (hex) of the file at `path`, or `nothing` if there is no such file."
file_sha1(path::AbstractString) = isfile(path) ? bytes2hex(open(SHA.sha1, path)) : nothing

"""
Truncated error message for the first exception in `exceptions` (from
`current_exceptions()`), for `RUN_FAILED.txt` and `run_info.yaml`.
"""
function truncated_error_message(exceptions; max_length = 2000)
    msg = sprint(showerror, first(exceptions).exception)
    length(msg) > max_length && (msg = first(msg, max_length) * " [...]")
    return msg
end

"""
Provenance and settings of a run, for `run_info.yaml`: code versions, where it ran,
and the inputs and options that determine its results.
"""
function run_provenance(;
    input_dir::AbstractString,
    output_dir::AbstractString,
    file_prefix::AbstractString,
    delta_t,
    year_start,
    end_year,
)
    git_commit, git_dirty = git_status(pkgdir(@__MODULE__))
    return OrderedDict{String, Any}(
        "output_schema_version" => OUTPUT_SCHEMA_VERSION,
        "hem_version" => string(pkgversion(@__MODULE__)),
        "git_commit" => git_commit,
        "git_dirty" => git_dirty,
        "julia_version" => string(VERSION),
        "hostname" => gethostname(),
        "slurm_job_id" => get(ENV, "SLURM_JOB_ID", nothing),
        "input_dir" => abspath(input_dir),
        "data_config_sha1" => file_sha1(joinpath(input_dir, "data_config.yaml")),
        "delta_t" => delta_t,
        "year_start" => year_start,
        "end_year" => end_year,
        "output_dir" => abspath(output_dir),
        "file_prefix" => file_prefix,
    )
end

"""
Write `run_info.yaml` to `output_dir` with `status: running`, the start time and
`provenance` (see `run_provenance`), replacing any existing file. The fields set when the run
ends (`finished_at`, `last_completed_year`, `failed_year`, `error`) are written as null, so
every run_info.yaml has the same keys.
"""
function write_run_info(output_dir::AbstractString, provenance::AbstractDict)
    info = OrderedDict{String, Any}(
        "status" => "running",
        "started_at" => utc_timestamp(),
        "finished_at" => nothing,
        "last_completed_year" => nothing,
        "failed_year" => nothing,
        "error" => nothing,
    )
    merge!(info, provenance)
    YAML.write_file(joinpath(output_dir, RUN_INFO_FILENAME), info)
    return info
end

"""
Read `run_info.yaml` from `output_dir`, or return an empty dict if there is none.
"""
function read_run_info(output_dir::AbstractString)
    path = joinpath(output_dir, RUN_INFO_FILENAME)
    isfile(path) || return OrderedDict{String, Any}()
    return YAML.load_file(path; dicttype = OrderedDict{String, Any})
end

"""
Set `fields` in `run_info.yaml` in `output_dir`, keeping the other fields already
there (the file is created if it does not exist).
"""
function update_run_info(output_dir::AbstractString; fields...)
    info = read_run_info(output_dir)
    for (key, value) in fields
        info[string(key)] = value
    end
    YAML.write_file(joinpath(output_dir, RUN_INFO_FILENAME), info)
    return info
end
