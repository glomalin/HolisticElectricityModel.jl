# Run HEM from a YAML config file:
#
#     julia --project script/hem.jl [config file]
#
# Without an argument, script/configs/hem_config.yaml is used. In the REPL, define
# `config_fp` before including this file. The settings are documented in the
# "Configuration reference" page of the docs and in script/configs/template.yaml.

using Revise
using HolisticElectricityModel

if length(ARGS) > 0 # otherwise, define this variable in the REPL
    config_fp = ARGS[1]
elseif !@isdefined(config_fp)
    config_fp = joinpath(@__DIR__, "configs", "hem_config.yaml")
end

config = load_config(config_fp)
jump_model = []
output_dir = run_hem(config; jump_model = jump_model)
