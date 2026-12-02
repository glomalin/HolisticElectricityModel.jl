# Model runs get optimizers from get_optimizer_for_solver, wrapped in AnySolver by each agent's
# options. As in script/hem.jl, import the solver package first (import_solver_package).

"Check that an agent-style AnySolver for `solver` builds a JuMP model using that solver."
function test_anysolver_model(solver::Symbol, attributes...)
    attr = JuMP.optimizer_with_attributes(() -> get_optimizer_for_solver(solver), attributes...)
    model = HEM.get_new_jump_model(HEM.AnySolver(attr))
    @test model isa JuMP.Model
    @test JuMP.solver_name(model) == String(solver)
end

@testset "Ipopt model from AnySolver" begin
    import_solver_package(:Ipopt)
    test_anysolver_model(:Ipopt)
    test_anysolver_model(:Ipopt, "tol" => 1e-6, "print_level" => 0)
end

# The Xpress tests need an Xpress installation and license; skip them where either is missing.
xpress_available = try
    import_solver_package(:Xpress)
    get_optimizer_for_solver(:Xpress)
    true
catch
    false
end

if xpress_available
    @testset "Xpress model from AnySolver" begin
        test_anysolver_model(:Xpress)
        test_anysolver_model(:Xpress, "OUTPUTLOG" => 0)
    end
else
    @info "Xpress is not available (not installed or no license); skipping Xpress solver tests."
    @test_skip "Xpress model from AnySolver"
end

# The Gurobi tests need a Gurobi installation and license (on Kestrel, run them inside a SLURM
# job that requests one); skip them where either is missing. They cover the optimizer factory
# that model runs use, get_optimizer_for_solver(:Gurobi).
gurobi_available = try
    get_optimizer_for_solver(:Gurobi)
    true
catch
    false
end

if gurobi_available
    @testset "Gurobi optimizers use deterministic settings" begin
        gurobi_param(optimizer, name) = MOI.get(optimizer, MOI.RawOptimizerAttribute(name))
        try
            set_solver_threads!(nothing)
            @test gurobi_param(get_optimizer_for_solver(:Gurobi), "Method") == 4
            @test gurobi_param(get_optimizer_for_solver(:Gurobi), "Threads") == 0  # Gurobi's automatic default
            set_solver_threads!(2)
            @test gurobi_param(get_optimizer_for_solver(:Gurobi), "Threads") == 2
            # attributes set for a particular model take precedence
            attr = JuMP.optimizer_with_attributes(() -> get_optimizer_for_solver(:Gurobi), "Method" => 1)
            @test JuMP.get_attribute(HEM.make_jump_model(attr), "Method") == 1
            test_anysolver_model(:Gurobi)
        finally
            set_solver_threads!(nothing)
        end
    end
else
    @info "Gurobi is not available (not installed or no license); skipping Gurobi solver tests."
    @test_skip "Gurobi optimizers use deterministic settings"
end

@testset "Make JuMP model" begin
    attr = JuMP.optimizer_with_attributes(Ipopt.Optimizer, "tol" => 1e-6, "print_level" => 0)
    model = HEM.make_jump_model(attr)
    @test model isa JuMP.Model
end
