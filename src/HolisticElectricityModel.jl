isdefined(Base, :__precompile__) && __precompile__()

module HolisticElectricityModel

################################################################################
# Exports

# Meta
export HEMSolver
export import_gurobi
export import_ipopt
export import_xpress
export HEMData
export Options
export HEMOptions
export AbstractAgent
export AbstractCustomerGroup
export AbstractCustomerOptions
export AbstractRegulator
export AbstractRegulatorOptions
export AgentGroup
export Agent
export AgentOptions, NullAgentOptions
export AgentAndOptions
export AgentOrOptions
export configure_logging
export read_dataframe
export AgentStore
export iter_agents_and_options
export get_file_prefix

# Agents
export Regulator
export Utility
export CustomerGroup
export IPPGroup
export GreenDeveloper
export DERAggregator
export LocalDistributionRateMaker
export LocalDistributionCustomer
export DistributionUtility

# Agent Options
export AgentOptionsStore
export RegulatorOptions
export CustomerOptions
export GreenDeveloperOptions
export IPPOptions
export UtilityOptions
export DERAggregatorOptions
export LocalDistributionRateMakerOptions
export LocalDistributionCustomerOptions
export DistributionUtilityOptions

# Policies
export FlatRate, TOU                                    # tariff structures
export ExcessRetailRate, ExcessMarginalCost, ExcessZero # exported DG treatment
export VIU, WM, LocalDistributionAndDER                 # regulatory structures

# Modeling Options
export NullUseCase
export DERAdoption, SupplyChoice                                   # types of customer decisions
export DERAggregation                                              # presence of aggregators
export StandalonePVOnly, SolarPlusStorageOnly, CompeteDERConfigs   # DER types
export MPPDCMERTransStorage # ipp algorithms
export MPPDCSettings                                               # ipp MPPDC iteration settings

# HEM Functions
export run_hem
export HEMConfig, load_config, save_config
export solve_equilibrium_problem!
export solve_agent_problem!
export save_results
export solve_agent_problem_decomposition_by_year
export solve_agent_problem_decomposition_by_year_feasible
export solve_agent_problem_decomposition_by_year_feasible_obj
export solve_agent_problem_decomposition_by_year_master

# Data Structures
export Dimension
export DimensionSet
export ParamScalar
export ParamArray
export initialize_param
export make_keyed_array
export read_set
export read_param
export read_saved_result

# Solvers
export import_solver_package
export get_optimizer_for_solver
export set_solver_threads!
export get_new_jump_model
export addsolvers_ipp!

################################################################################
# Imports

using Logging
using DataFrames
using DataStructures
using Logging
using JuMP
using Configurations
using XLSX
using DelimitedFiles
using Statistics
using Lazy: @forward
using TableTransforms
using DocStringExtensions
import YAML
import Dates
import LibGit2
import SHA
import AxisKeys
import AxisKeys: KeyedArray
import CSV
import Distributions
import InfrastructureSystems
import InfrastructureSystems: @assert_op
import QuadGK
import Tables
import TimerOutputs

const IS = InfrastructureSystems

#################################################################################

using DocStringExtensions

@template (FUNCTIONS, METHODS) = """
                                 $(TYPEDSIGNATURES)
                                 $(DOCSTRING)
                                 """

#################################################################################
# Includes

include("solvers.jl")
include("types.jl")
include("utils.jl")
include("run_info.jl")

include("config_checks.jl")
include("agents/common.jl")
include("agents/regulator.jl")
include("agents/utility.jl")
include("agents/customer_group.jl")
include("agents/customer_group_der_adoption.jl")
include("agents/customer_group_supply_choice.jl")
include("agents/ipp_group.jl")
include("agents/ipp_group_mppdc_model.jl")
include("agents/ipp_group_mppdc_bounds.jl")
include("agents/ipp_group_mppdc_solve.jl")
include("agents/green_developer.jl")
include("agents/der_aggregator.jl")
include("agents/local_distribution_rate_maker.jl")
include("agents/local_distribution_customer.jl")
include("agents/distribution_utility.jl")
include("run_hem.jl")
include("config.jl")

end # module
