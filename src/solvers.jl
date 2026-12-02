abstract type HEMSolver end

function make_jump_model(attributes::MOI.OptimizerWithAttributes)
    model = Model()
    JuMP.set_optimizer(model, attributes)
    return model
end

struct AnySolver <: HEMSolver
    attributes::MOI.OptimizerWithAttributes
end

get_new_jump_model(hem_solver::AnySolver) = make_jump_model(hem_solver.attributes)

function import_ipopt()
    try
        @eval Main begin
            import Ipopt
        end
    catch
        error("The Ipopt optimizer must be installed.")
    end
end

function _initialize_optimizer_ipopt()
    @eval Main begin
        import Ipopt
        return Ipopt.Optimizer()
    end
end

function addsolvers_ipp!(ipp_solvers::Dict,solver_name::Val{:Ipopt})
    ipp_solvers["Lagrange_Sub_Investment_Retirement_Cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "print_level" => 0,
        # "tol" => 1e-6,
        # "max_iter" => 500,
    )
end


function import_xpress()
    try
        @eval Main begin
            import Xpress
        end
    catch
        error("The Xpress optimizer must be installed.")
    end
end

function _initialize_optimizer_xpress()
    @eval Main begin
        import Xpress
        return Xpress.Optimizer()
    end
end

function addsolvers_ipp!(ipp_solvers::Dict,solver_name::Val{:Xpress})
    ipp_solvers["Lagrange_Sub_Dispatch_Cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["Lagrange_Feasible_Cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name)
    )
    ipp_solvers["solve_agent_problem_ipp_cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "Presolve" => 1,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "Aggregate" => 0,
        # "Presolve" => 0,
        # "BarHomogeneous" => 1,
        # "FeasibilityTol" => 1e-3,
        # "Method" => 1
        # "NumericFocus" => 3,
        # "ScaleFlag" => 2,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "Presolve" => 1,
        # "BarHomogeneous" => 1,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "Presolve" => 1,
        # "BarHomogeneous" => 1,
        # "OUTPUTLOG" => 0,
    )
end


function import_gurobi()
    try
        @eval Main begin
            import Gurobi
            return Gurobi.Env()
        end
    catch
        error("The Gurobi optimizer must be installed.")
    end
end

"""
Gurobi parameters applied to every Gurobi optimizer HEM creates. Parameters set explicitly
for a particular model (e.g. via `JuMP.optimizer_with_attributes` in `addsolvers_ipp!`) are
applied afterwards and take precedence.

- `Method = 4` (deterministic concurrent): Gurobi's default for LPs is non-deterministic
  concurrent (`Method = 3`), a race between simplex and barrier whose winner, and hence the
  optimal basis returned for degenerate problems, can change from run to run. That made
  identical HEM runs give different prices and downstream results.
- `Threads`: set with `set_solver_threads!` (e.g. from `SimulationParameters.solver_threads`)
  so runs use the same thread count regardless of how many cores the node has.

See https://docs.gurobi.com/projects/optimizer/en/11.0/features/concurrent.html#determinism
"""
const GUROBI_PARAMS = Dict{String, Any}("Method" => 4)

"""
Fix the number of solver threads for all subsequently created optimizers (currently applied
to Gurobi only). Pass `nothing` to use the solver's default.
"""
function set_solver_threads!(threads::Union{Integer, Nothing})
    if isnothing(threads)
        delete!(GUROBI_PARAMS, "Threads")
    else
        threads >= 1 || error("threads must be >= 1, got $threads")
        GUROBI_PARAMS["Threads"] = Int(threads)
    end
    return
end

function _initialize_optimizer_gurobi()
    optimizer = @eval Main begin
        import Gurobi
        if !(@isdefined GUROBI_ENV)
            const global GUROBI_ENV = Gurobi.Env()
        end
        Gurobi.Optimizer(GUROBI_ENV)
    end
    for (name, value) in GUROBI_PARAMS
        # invokelatest: if the @eval above is what first imported Gurobi, Gurobi's MOI.set
        # methods are newer than this function's world age and a direct call would hit MOI's
        # "not supported" fallback.
        Base.invokelatest(MOI.set, optimizer, MOI.RawOptimizerAttribute(name), value)
    end
    return optimizer
end

function addsolvers_ipp!(ipp_solvers::Dict,solver_name::Val{:Gurobi})
    ipp_solvers["Lagrange_Sub_Dispatch_Cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["Lagrange_Feasible_Cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "Presolve" => 0,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_cap"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "Presolve" => 1,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "Aggregate" => 0,
        # "Presolve" => 0,
        "BarHomogeneous" => 1,
        # "FeasibilityTol" => 1e-3,
        # "Method" => 1
        "NumericFocus" => 3,
        "ScaleFlag" => 2,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "Presolve" => 0,
        "BarHomogeneous" => 1,
        # "OUTPUTLOG" => 0,
    )
    ipp_solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"] = JuMP.optimizer_with_attributes(
        () -> get_optimizer_for_solver(solver_name),
        "Presolve" => 1,
        "BarHomogeneous" => 1,
        # "OUTPUTLOG" => 0,
    )
end


import_solver_package(solver_name::Symbol) = import_solver_package(Val{solver_name}())

import_solver_package(solver_name::Val{:Ipopt}) = import_ipopt()
import_solver_package(solver_name::Val{:Xpress}) = import_xpress()
import_solver_package(solver_name::Val{:Gurobi}) = import_gurobi()

get_optimizer_for_solver(solver_name::Symbol) = get_optimizer_for_solver(Val{solver_name}())

get_optimizer_for_solver(solver_name::Val{:Ipopt}) = _initialize_optimizer_ipopt()
get_optimizer_for_solver(solver_name::Val{:Xpress}) = _initialize_optimizer_xpress()
get_optimizer_for_solver(solver_name::Val{:Gurobi}) = _initialize_optimizer_gurobi()

addsolvers_ipp!(ipp_solvers::Dict, solver_name::Symbol) = addsolvers_ipp!(ipp_solvers, Val{solver_name}())
