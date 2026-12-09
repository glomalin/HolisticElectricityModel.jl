# The iteration that solves the IPP capacity expansion MPPDC (algorithm MPPDCMERTransStorage):
# McCormick bounds from the lower-level duals, the duality gap, saving results, and IIS
# reports when a solve fails. The models are built in ipp_group_mppdc_model.jl.

function get_mccormick_bounds(
    MPPDCMER_lower, ipp, p_star, model_data, w_iter; 
    bound_size=0.1, first_update=true, skip_lower=false
)

    if !skip_lower && ((termination_status(MPPDCMER_lower) == OPTIMAL) || (termination_status(MPPDCMER_lower) == LOCALLY_SOLVED))
        @info("Lower-level problem completed successfully. Calculate and save McCormick bound parameters.")

        diff = model_data.year(axes(MPPDCMER_lower[:y_E_bounds])[1][1]) - model_data.year(first(model_data.index_y))

        eta_param = initialize_param("eta_param", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(eta_param, NaN)
        for y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            eta_param(y, k, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_gen_max_E_lower][y_minus, p_star, k, z, d, t]))
        end
        first_update ? push!(ipp.eta_param_vec, eta_param) : ipp.eta_param_vec[end] = eta_param

        lambda_param = initialize_param("lambda_param", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(lambda_param, NaN)
        for y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            lambda_param(y, k, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_gen_max_C_lower][y_minus, p_star, k, z, d, t]))
        end
        first_update ? push!(ipp.lambda_param_vec, lambda_param) : ipp.lambda_param_vec[end] = lambda_param

        theta_E_energy_param = initialize_param("theta_E_energy_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_E_energy_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_E_energy_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_energy_upper_bound_E_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_E_energy_param_vec, theta_E_energy_param) : ipp.theta_E_energy_param_vec[end] = theta_E_energy_param

        theta_E_discharge_param = initialize_param("theta_E_discharge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_E_discharge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_E_discharge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_discharge_upper_bound_E_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_E_discharge_param_vec, theta_E_discharge_param) : ipp.theta_E_discharge_param_vec[end] = theta_E_discharge_param

        theta_E_charge_param = initialize_param("theta_E_charge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_E_charge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_E_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_upper_bound_E_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_E_charge_param_vec, theta_E_charge_param) : ipp.theta_E_charge_param_vec[end] = theta_E_charge_param

        pi_E_charge_param = initialize_param("pi_E_charge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(pi_E_charge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t.elements[2:end]
            y_minus = Symbol(model_data.year(y) + diff)
            pi_E_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_energy_upper_bound_E_lower][y_minus, p_star, s, z, d, t]))
        end
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in [model_data.index_t.elements[1]]
            y_minus = Symbol(model_data.year(y) + diff)
            pi_E_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_energy_upper_bound_E_0_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.pi_E_charge_param_vec, pi_E_charge_param) : ipp.pi_E_charge_param_vec[end] = pi_E_charge_param

        kappa_E_param = initialize_param("kappa_E_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(kappa_E_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            kappa_E_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_discharge_upper_bound_E_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.kappa_E_param_vec, kappa_E_param) : ipp.kappa_E_param_vec[end] = kappa_E_param

        theta_C_energy_param = initialize_param("theta_C_energy_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_C_energy_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_C_energy_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_energy_upper_bound_C_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_C_energy_param_vec, theta_C_energy_param) : ipp.theta_C_energy_param_vec[end] = theta_C_energy_param

        theta_C_discharge_param = initialize_param("theta_C_discharge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_C_discharge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_C_discharge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_discharge_upper_bound_C_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_C_discharge_param_vec, theta_C_discharge_param) : ipp.theta_C_discharge_param_vec[end] = theta_C_discharge_param

        theta_C_charge_param = initialize_param("theta_C_charge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(theta_C_charge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            theta_C_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_upper_bound_C_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.theta_C_charge_param_vec, theta_C_charge_param) : ipp.theta_C_charge_param_vec[end] = theta_C_charge_param

        pi_C_charge_param = initialize_param("pi_C_charge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(pi_C_charge_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t.elements[2:end]
            y_minus = Symbol(model_data.year(y) + diff)
            pi_C_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_energy_upper_bound_C_lower][y_minus, p_star, s, z, d, t]))
        end
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in [model_data.index_t.elements[1]]
            y_minus = Symbol(model_data.year(y) + diff)
            pi_C_charge_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_energy_upper_bound_C_0_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.pi_C_charge_param_vec, pi_C_charge_param) : ipp.pi_C_charge_param_vec[end] = pi_C_charge_param

        kappa_C_param = initialize_param("kappa_C_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        fill!(kappa_C_param, NaN)
        for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            y_minus = Symbol(model_data.year(y) + diff)
            kappa_C_param(y, s, z, d, t, :) .= abs(dual.(MPPDCMER_lower[:Eq_primal_feasible_charge_discharge_upper_bound_C_lower][y_minus, p_star, s, z, d, t]))
        end
        first_update ? push!(ipp.kappa_C_param_vec, kappa_C_param) : ipp.kappa_C_param_vec[end] = kappa_C_param

        first_update = false
    else
        why = skip_lower ? "skipped" : "failed"
        @info("Lower-level problem $(why). Use previous McCormick bound parameters.")

        eta_param = initialize_param(
            "eta_param", deepcopy(model_data.index_y), 
            ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t
        )

        for (i, y) in enumerate(model_data.index_y)
            y_before = ipp.eta_param_vec[end].dims[1][i]

            for k in ipp.index_k_existing
                for z in model_data.index_z
                    for d in model_data.index_d
                        for t in model_data.index_t
                            eta_param(y, k, z, d, t, :) .= ipp.eta_param_vec[end](y_before, k, z, d, t)
                        end
                    end
                end
            end
        end

        lambda_param = initialize_param("lambda_param", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t)

        for (i, y) in enumerate(model_data.index_y)
            y_before = ipp.eta_param_vec[end].dims[1][i]

            for k in ipp.index_k_new
                for z in model_data.index_z
                    for d in model_data.index_d
                        for t in model_data.index_t
                            lambda_param(y, k, z, d, t, :) .= ipp.lambda_param_vec[end](y_before, k, z, d, t)
                        end
                    end
                end
            end
        end

        theta_E_energy_param = initialize_param("theta_E_energy_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        theta_E_discharge_param = initialize_param("theta_E_discharge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        theta_E_charge_param = initialize_param("theta_E_charge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        pi_E_charge_param = initialize_param("pi_E_charge_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        kappa_E_param = initialize_param("kappa_E_param", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
        
        for (i, y) in enumerate(model_data.index_y)
            y_before = ipp.eta_param_vec[end].dims[1][i]

            for k in ipp.index_stor_existing
                for z in model_data.index_z
                    for d in model_data.index_d
                        for t in model_data.index_t
                            theta_E_energy_param(y, k, z, d, t, :) .= ipp.theta_E_energy_param_vec[end](y_before, k, z, d, t)
                            theta_E_discharge_param(y, k, z, d, t, :) .= ipp.theta_E_discharge_param_vec[end](y_before, k, z, d, t)
                            theta_E_charge_param(y, k, z, d, t, :) .= ipp.theta_E_charge_param_vec[end](y_before, k, z, d, t)
                            pi_E_charge_param(y, k, z, d, t, :) .= ipp.pi_E_charge_param_vec[end](y_before, k, z, d, t)
                            kappa_E_param(y, k, z, d, t, :) .= ipp.kappa_E_param_vec[end](y_before, k, z, d, t)
                        end
                    end
                end
            end
        end

        theta_C_energy_param = initialize_param("theta_C_energy_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        theta_C_discharge_param = initialize_param("theta_C_discharge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        theta_C_charge_param = initialize_param("theta_C_charge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        pi_C_charge_param = initialize_param("pi_C_charge_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
        kappa_C_param = initialize_param("kappa_C_param", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)

        for (i, y) in enumerate(model_data.index_y)
            y_before = ipp.eta_param_vec[end].dims[1][i]

            for k in ipp.index_stor_new
                for z in model_data.index_z
                    for d in model_data.index_d
                        for t in model_data.index_t
                            theta_C_energy_param(y, k, z, d, t, :) .= ipp.theta_C_energy_param_vec[end](y_before, k, z, d, t)
                            theta_C_discharge_param(y, k, z, d, t, :) .= ipp.theta_C_discharge_param_vec[end](y_before, k, z, d, t)
                            theta_C_charge_param(y, k, z, d, t, :) .= ipp.theta_C_charge_param_vec[end](y_before, k, z, d, t)
                            pi_C_charge_param(y, k, z, d, t, :) .= ipp.pi_C_charge_param_vec[end](y_before, k, z, d, t)
                            kappa_C_param(y, k, z, d, t, :) .= ipp.kappa_C_param_vec[end](y_before, k, z, d, t)
                        end
                    end
                end
            end
        end
    end

    # a bigger bound_size makes the problem easier to solve, but also hurts the duality gap.
    @info("Calcuate McCormick Bounds using bound_size $(bound_size)")

    U_if_zero = 100.0
    L_if_zero = 0.0

    eta_L = initialize_param("eta_L", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    eta_U = initialize_param("eta_U", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t)

    for y in model_data.index_y
        for k in ipp.index_k_existing
            for z in model_data.index_z
                for d in model_data.index_d
                    for t in model_data.index_t
                        eta_U(y, k, z, d, t, :) .= eta_param(y, k, z, d, t) == 0.0 ? U_if_zero : eta_param(y, k, z, d, t) * (1.0 + bound_size)
                        eta_L(y, k, z, d, t, :) .= eta_param(y, k, z, d, t) == 0.0 ? L_if_zero : eta_param(y, k, z, d, t) * (1.0 - bound_size)
                    end
                end
            end
        end
    end

    lambda_L = initialize_param("lambda_L", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t)
    lambda_U = initialize_param("lambda_U", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t)
    
    for y in model_data.index_y
        for k in ipp.index_k_new
            for z in model_data.index_z
                for d in model_data.index_d
                    for t in model_data.index_t
                        lambda_U(y, k, z, d, t, :) .= lambda_param(y, k, z, d, t) == 0.0 ? U_if_zero : lambda_param(y, k, z, d, t) * (1.0 + bound_size)
                        lambda_L(y, k, z, d, t, :) .= lambda_param(y, k, z, d, t) == 0.0 ? L_if_zero : lambda_param(y, k, z, d, t) * (1.0 - bound_size)
                    end
                end
            end
        end
    end

    theta_E_energy_L = initialize_param("theta_E_energy_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_E_energy_U = initialize_param("theta_E_energy_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_E_discharge_L = initialize_param("theta_E_discharge_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_E_discharge_U = initialize_param("theta_E_discharge_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_E_charge_L = initialize_param("theta_E_charge_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_E_charge_U = initialize_param("theta_E_charge_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    pi_E_charge_L = initialize_param("pi_E_charge_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    pi_E_charge_U = initialize_param("pi_E_charge_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    kappa_E_L = initialize_param("kappa_E_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)
    kappa_E_U = initialize_param("kappa_E_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t)

    for y in model_data.index_y
        for k in ipp.index_stor_existing
            for z in model_data.index_z
                for d in model_data.index_d
                    for t in model_data.index_t
                        theta_E_energy_U(y, k, z, d, t, :) .= theta_E_energy_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_E_energy_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_E_energy_L(y, k, z, d, t, :) .= theta_E_energy_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_E_energy_param(y, k, z, d, t) * (1.0 - bound_size)
                        theta_E_discharge_U(y, k, z, d, t, :) .= theta_E_discharge_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_E_discharge_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_E_discharge_L(y, k, z, d, t, :) .= theta_E_discharge_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_E_discharge_param(y, k, z, d, t) * (1.0 - bound_size)
                        theta_E_charge_U(y, k, z, d, t, :) .= theta_E_charge_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_E_charge_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_E_charge_L(y, k, z, d, t, :) .= theta_E_charge_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_E_charge_param(y, k, z, d, t) * (1.0 - bound_size)
                        pi_E_charge_U(y, k, z, d, t, :) .= pi_E_charge_param(y, k, z, d, t) == 0.0 ? U_if_zero : pi_E_charge_param(y, k, z, d, t) * (1.0 + bound_size)
                        pi_E_charge_L(y, k, z, d, t, :) .= pi_E_charge_param(y, k, z, d, t) == 0.0 ? L_if_zero : pi_E_charge_param(y, k, z, d, t) * (1.0 - bound_size)
                        kappa_E_U(y, k, z, d, t, :) .= kappa_E_param(y, k, z, d, t) == 0.0 ? U_if_zero : kappa_E_param(y, k, z, d, t) * (1.0 + bound_size)
                        kappa_E_L(y, k, z, d, t, :) .= kappa_E_param(y, k, z, d, t) == 0.0 ? L_if_zero : kappa_E_param(y, k, z, d, t) * (1.0 - bound_size)
                    end
                end
            end
        end
    end

    theta_C_energy_L = initialize_param("theta_C_energy_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_C_energy_U = initialize_param("theta_C_energy_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_C_discharge_L = initialize_param("theta_C_discharge_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_C_discharge_U = initialize_param("theta_C_discharge_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_C_charge_L = initialize_param("theta_C_charge_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    theta_C_charge_U = initialize_param("theta_C_charge_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    pi_C_charge_L = initialize_param("pi_C_charge_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    pi_C_charge_U = initialize_param("pi_C_charge_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    kappa_C_L = initialize_param("kappa_C_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)
    kappa_C_U = initialize_param("kappa_C_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t)

    for y in model_data.index_y
        for k in ipp.index_stor_new
            for z in model_data.index_z
                for d in model_data.index_d
                    for t in model_data.index_t
                        theta_C_energy_U(y, k, z, d, t, :) .= theta_C_energy_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_C_energy_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_C_energy_L(y, k, z, d, t, :) .= theta_C_energy_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_C_energy_param(y, k, z, d, t) * (1.0 - bound_size)
                        theta_C_discharge_U(y, k, z, d, t, :) .= theta_C_discharge_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_C_discharge_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_C_discharge_L(y, k, z, d, t, :) .= theta_C_discharge_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_C_discharge_param(y, k, z, d, t) * (1.0 - bound_size)
                        theta_C_charge_U(y, k, z, d, t, :) .= theta_C_charge_param(y, k, z, d, t) == 0.0 ? U_if_zero : theta_C_charge_param(y, k, z, d, t) * (1.0 + bound_size)
                        theta_C_charge_L(y, k, z, d, t, :) .= theta_C_charge_param(y, k, z, d, t) == 0.0 ? L_if_zero : theta_C_charge_param(y, k, z, d, t) * (1.0 - bound_size)
                        pi_C_charge_U(y, k, z, d, t, :) .= pi_C_charge_param(y, k, z, d, t) == 0.0 ? U_if_zero : pi_C_charge_param(y, k, z, d, t) * (1.0 + bound_size)
                        pi_C_charge_L(y, k, z, d, t, :) .= pi_C_charge_param(y, k, z, d, t) == 0.0 ? L_if_zero : pi_C_charge_param(y, k, z, d, t) * (1.0 - bound_size)
                        kappa_C_U(y, k, z, d, t, :) .= kappa_C_param(y, k, z, d, t) == 0.0 ? U_if_zero : kappa_C_param(y, k, z, d, t) * (1.0 + bound_size)
                        kappa_C_L(y, k, z, d, t, :) .= kappa_C_param(y, k, z, d, t) == 0.0 ? L_if_zero : kappa_C_param(y, k, z, d, t) * (1.0 - bound_size)
                    end
                end
            end
        end
    end

    return McCormickBounds(
        eta_L, eta_U,
        lambda_L, lambda_U, 
        theta_E_energy_L, theta_E_energy_U, 
        theta_E_discharge_L, theta_E_discharge_U, 
        theta_E_charge_L, theta_E_charge_U, 
        pi_E_charge_L, pi_E_charge_U, 
        kappa_E_L, kappa_E_U, 
        theta_C_energy_L, theta_C_energy_U, 
        theta_C_discharge_L, theta_C_discharge_U, 
        theta_C_charge_L, theta_C_charge_U, 
        pi_C_charge_L, pi_C_charge_U, 
        kappa_C_L, kappa_C_U
    ), first_update
end
function ipp_calc_duality_gap(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer
)

    cust_year = customers.current_year
    dera_year = der_aggregator.current_year
    gd_year = green_developer.current_year

    # report lower level duality gap
    lower_level_primal_obj = DataFrame()
    lower_level_dual_obj = DataFrame()
    lower_level_duality_gap = DataFrame()
    for y in model_data.index_y
        lower_level_primal_obj[!, y] = Vector{Float64}(undef, 1)
        lower_level_dual_obj[!, y] = Vector{Float64}(undef, 1)
        lower_level_duality_gap[!, y] = Vector{Float64}(undef, 1)
    end
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)
    for y in model_data.index_y
        lower_level_primal_obj[1, y] = 
        sum(
            model_data.omega(d) * delta_t *
            ((ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) * value.(WMDER_IPP[:y_E][y, p, k, z, d, t])) for
            d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_existing, p in ipp.index_p
        ) + 
        sum(
            model_data.omega(d) * delta_t *
            ((ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) * value.(WMDER_IPP[:y_C][y, p, k, z, d, t])) for
            d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_new, p in ipp.index_p
        )

        if length(ipp.index_p) >= 2
            # lower_level_dual_obj[1, y] = 
            # sum(
            #     value.(WMDER_IPP[:miu][y, t]) * (
            #         sum(
            #             customers.gamma(h) * customers.d_my(y, h, t) for
            #             h in model_data.index_h
            #         ) + ipp.eximport_my(y, t) - sum(
            #             customers.rho_DG(h, m, t) * customers.x_DG_E_my(y, h, m) for
            #             h in model_data.index_h, m in customers.index_m
            #         ) - sum(
            #             customers.rho_DG(h, m, t) * sum(
            #                 customers.x_DG_new_my(Symbol(Int(y_symbol)), h, m) for
            #                 y_symbol in
            #                 model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            #             ) for h in model_data.index_h, m in customers.index_m
            #         ) -
            #         # green technology subscription at time t
            #         sum(
            #             utility.rho_C_my(j, t) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, h) for y_symbol in
            #             model_data.year(first(model_data.index_y_fix)):model_data.year(y))
            #             for j in model_data.index_j, h in model_data.index_h
            #         )
            #     ) for t in model_data.index_t
            # ) - 
            # (
            #     sum(
            #         value.(WMDER_IPP[:eta][y, p, k, t]) *
            #         ipp.rho_E_my(p, k, t) *
            #         (
            #             ipp.x_E_my(p, k) - ipp.x_R_cumu(p, k)
            #         ) for t in model_data.index_t, k in ipp.index_k_existing, p in ipp.index_p
            #     ) + sum(
            #         value.(WMDER_IPP[:lambda][y, p, k, t]) *
            #         ipp.rho_C_my(p, k, t) *
            #         ipp.x_C_cumu(p, k) 
            #         for t in model_data.index_t, k in ipp.index_k_new, p in ipp.index_p
            #     )
            # ) + sum(
            #     value.(WMDER_IPP[:eta][y, p, k, t]) *
            #     ipp.rho_E_my(p, k, t) *
            #     sum(
            #         ipp.x_R_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
            #         model_data.year(first(model_data.index_y)):model_data.year(y)
            #     ) for t in model_data.index_t, k in ipp.index_k_existing,
            #     p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
            # ) - sum(
            #     value.(WMDER_IPP[:lambda][y, p, k, t]) *
            #     ipp.rho_C_my(p, k, t) *
            #     sum(
            #         ipp.x_C_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
            #         model_data.year(first(model_data.index_y)):model_data.year(y)
            #     ) for t in model_data.index_t, k in ipp.index_k_new,
            #     p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
            # ) + sum(
            #     ipp.rho_E_my(p_star, k, t) *
            #     value.(WMDER_IPP[:eta][y, p_star, k, t]) *
            #     value.(WMDER_IPP[:x_R_mce][y, k]) for t in model_data.index_t, k in ipp.index_k_existing
            # ) - sum(
            #     ipp.rho_C_my(p_star, k, t) *
            #     value.(WMDER_IPP[:lambda][y, p_star, k, t]) *
            #     value.(WMDER_IPP[:x_C_mce][y, k]) for t in model_data.index_t, k in ipp.index_k_new
            # )
        else
            lower_level_dual_obj[1, y] = 
            sum(
                value.(WMDER_IPP[:miu][y, z, d, t]) * (
                    sum(
                        customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]
                    ) + ipp.eximport_my(y, z, d, t) -
                    # total DG generation at time t
                    sum(
                        customers.rho_DG(h, m, z, d, t) * customers.total_der_capacity_my(cust_year, z, h, m) for
                        h in z_to_h_dict[z], m in customers.index_m
                    ) * (1 + ipp.loss_dist) + 
                    # remove aggregated behind-the-meter pv/storage generation/consumption since they're front-of-the-meter now
                    sum(
                        customers.rho_DG(h, m, z, d, t) * der_aggregator.aggregation_level(dera_year, z) *
                        customers.total_pv_stor_capacity_my(cust_year, z, h, m) for h in z_to_h_dict[z], m in (:BTMStorage, :BTMPV)
                    ) * (1 + ipp.loss_dist) -
                    # green technology subscription at time t
                    sum(
                        ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                        model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                        for j in green_developer.index_j, h in z_to_h_dict[z]
                    )
                ) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:eta][y, p, k, z, d, t]) *
                    ipp.rho_E_my(p, k, z, d, t) * (
                        ipp.x_E_my(p, z, k) - ipp.x_R_cumu(p, k, z)
                    ) for p in ipp.index_p, k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.rho_E_my(p_star, k, z, d, t) * value.(WMDER_IPP[:eta][y, p_star, k, z, d, t]) * value.(WMDER_IPP[:x_R_mce][y, k, z]) 
                    for k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:lambda][y, p, k, z, d, t]) *
                    ipp.rho_C_my(p, k, z, d, t) * ipp.x_C_cumu(p, k, z) 
                    for p in ipp.index_p, k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.rho_C_my(p_star, k, z, d, t) * value.(WMDER_IPP[:lambda][y, p_star, k, z, d, t]) * value.(WMDER_IPP[:x_C_mce][y, k, z]) 
                    for k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            (
                sum(value.(WMDER_IPP[:iota_min][y, l, d, t]) * ipp.trans_capacity(l, :min) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t) - 
                sum(value.(WMDER_IPP[:iota_max][y, l, d, t]) * ipp.trans_capacity(l, :max) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t)
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_E_energy][y, p, s, z, d, t]) *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.stor_duration_existing(s) * value.(WMDER_IPP[:theta_E_energy][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_R_mce][y, s, z]) 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_E_discharge][y, p, s, z, d, t]) *
                    ipp.rte_stor_E_my(y, p, z, s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.rte_stor_E_my(y, p_star, z, s) * value.(WMDER_IPP[:theta_E_discharge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_R_mce][y, s, z]) 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_E_charge][y, p, s, z, d, t]) *
                    (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    value.(WMDER_IPP[:theta_E_charge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_R_mce][y, s, z]) 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:pi_E_charge][y, p, s, z, d, t]) *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.stor_duration_existing(s) * value.(WMDER_IPP[:pi_E_charge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_R_mce][y, s, z]) 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:kappa_E][y, p, s, z, d, t]) *
                    (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    value.(WMDER_IPP[:kappa_E][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_R_mce][y, s, z]) 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_C_energy][y, p, s, z, d, t]) *
                    ipp.stor_duration_new(s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.stor_duration_new(s) * value.(WMDER_IPP[:theta_C_energy][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_C_mce][y, s, z])
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_C_discharge][y, p, s, z, d, t]) *
                    ipp.rte_stor_C_my(y, p, z, s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.rte_stor_C_my(y, p_star, z, s) * value.(WMDER_IPP[:theta_C_discharge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_C_mce][y, s, z])
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:theta_C_charge][y, p, s, z, d, t]) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    value.(WMDER_IPP[:theta_C_charge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_C_mce][y, s, z])
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:pi_C_charge][y, p, s, z, d, t]) *
                    ipp.stor_duration_new(s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.stor_duration_new(s) * value.(WMDER_IPP[:pi_C_charge][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_C_mce][y, s, z])
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    value.(WMDER_IPP[:kappa_C][y, p, s, z, d, t]) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    value.(WMDER_IPP[:kappa_C][y, p_star, s, z, d, t]) * value.(WMDER_IPP[:x_stor_C_mce][y, s, z])
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            sum(value.(WMDER_IPP[:psi_E][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) - 
            sum(value.(WMDER_IPP[:pi_E_discharge][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(value.(WMDER_IPP[:pi_E_charge][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(value.(WMDER_IPP[:psi_C][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) - 
            sum(value.(WMDER_IPP[:pi_C_discharge][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) + 
            sum(value.(WMDER_IPP[:pi_C_charge][y, p, s, z, d, model_data.index_t.elements[1]]) * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d)
        end
    end
    lower_level_duality_gap = (lower_level_primal_obj .- lower_level_dual_obj) ./ abs.(lower_level_primal_obj)
    @info "lower level primal obj is $(lower_level_primal_obj)"
    @info "lower level dual obj is $(lower_level_dual_obj)"
    @info "lower level duality gap is $(lower_level_duality_gap)"

    ipp.current_year = first(model_data.index_y)

    return maximum.(vec(Matrix(lower_level_duality_gap)))[1]
end

function ipp_cap_save_results(
    WMDER_IPP, ipp, p_star, model_data, delta_t,
    customers, der_aggregator, green_developer, regulator
)
    cust_year = customers.current_year
    dera_year = der_aggregator.current_year
    gd_year = green_developer.current_year

    # Save Results
    for y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z
        ipp.x_R_my(y, p_star, k, z, :) .= value.(WMDER_IPP[:x_R][y, k, z])
    end
    for y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z
        ipp.x_C_my(y, p_star, k, z, :) .= value.(WMDER_IPP[:x_C][y, k, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z
        ipp.x_stor_R_my(y, p_star, s, z, :) .= value.(WMDER_IPP[:x_stor_R][y, s, z])
    end
    for y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z
        ipp.x_stor_C_my(y, p_star, s, z, :) .= value.(WMDER_IPP[:x_stor_C][y, s, z])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        k in ipp.index_k_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.y_E_my(y, p, k, z, d, t, :) .= value.(WMDER_IPP[:y_E][y, p, k, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        k in ipp.index_k_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.y_C_my(y, p, k, z, d, t, :) .= value.(WMDER_IPP[:y_C][y, p, k, z, d, t])
    end
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ipp.miu_my(y, z, d, t, :) .= value.(WMDER_IPP[:miu][y, z, d, t])
    end
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ipp.LMP_my(y, z, d, t, :) .= ipp.miu_my(y, z, d, t) / (model_data.omega(d) * delta_t)
    end

    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.charge_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:charge_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.discharge_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:discharge_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.charge_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:charge_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.discharge_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:discharge_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_existing,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.energy_E_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:energy_E][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        p in ipp.index_p,
        s in ipp.index_stor_new,
        z in model_data.index_z,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.energy_C_my(y, p, s, z, d, t, :) .= value.(WMDER_IPP[:energy_C][y, p, s, z, d, t])
    end
    for y in model_data.index_y,
        l in ipp.index_l,
        d in model_data.index_d,
        t in model_data.index_t

        ipp.flow_my(y, l, d, t, :) .= value.(WMDER_IPP[:flow][y, l, d, t])
    end
    for y in model_data.index_y
        ipp.total_emissions_my(y, :) .= sum(
            model_data.omega(d) * delta_t * (
                sum(
                    ipp.y_E_my(y, p, k, z, d, t) * ipp.emission_rate_E_my(y, p, z, k) for
                    k in ipp.index_k_existing, p in ipp.index_p
                ) + sum(
                    ipp.y_C_my(y, p, k, z, d, t) * ipp.emission_rate_C_my(y, p, z, k) for
                    k in ipp.index_k_new, p in ipp.index_p
                )
            ) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ) * 0.000453592
    end

    ###### running MILP only ######
    # UCAP_p_star_solution = Dict(y =>
    #     sum(ipp.capacity_credit_E_my(y,k)*(ipp.x_E_my(p_star,k)-sum(ipp.x_R_my(Symbol(y_symbol),p_star,k) for y_symbol = model_data.year(first(model_data.index_y)):model_data.year(y)) - ipp.x_R_cumu[p_star,k]) for k in ipp.index_k_existing) + 
    #     sum(ipp.capacity_credit_C_my(y,k)*(sum(ipp.x_C_my(Symbol(y_symbol),p_star,k) for y_symbol = model_data.year(first(model_data.index_y)):model_data.year(y)) + ipp.x_C_cumu[p_star,k]) for k in ipp.index_k_new)
    #     for y in model_data.index_y
    # )
    # capacity_profit = Dict(y =>
    #     ipp.pvf_onm(y,p_star) * UCAP_p_star_solution(y) * (ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * UCAP_p_star_solution(y))
    #     for y in model_data.index_y
    # )
    # total_profit = Dict(y => capacity_profit(y) + objective_value(WMDER_IPP) for y in model_data.index_y)

    ###### running MIQP ######
    UCAP_p_star = make_keyed_array(model_data.index_y)
    for y in model_data.index_y
        UCAP_p_star(y, :) .= 
            sum(
                ipp.capacity_credit_E_my(y, z, k) * (
                    ipp.x_E_my(p_star, z, k) - sum(
                        ipp.x_R_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_R_cumu(p_star, k, z)
                ) for k in ipp.index_k_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_C_my(y, z, k) * (
                    sum(
                        ipp.x_C_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_C_cumu(p_star, k, z)
                ) for k in ipp.index_k_new, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_E_my(y, z, s) * (
                    ipp.x_stor_E_my(p_star, z, s) - sum(
                        ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_stor_R_cumu(p_star, s, z)
                ) for s in ipp.index_stor_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_C_my(y, z, s) * (
                    sum(
                        ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_stor_C_cumu(p_star, s, z)
                ) for s in ipp.index_stor_new, z in model_data.index_z
            )
    end

    # Calculated prior to WMDER_IPP
    Max_Net_Load_my_dict = ipp.Max_Net_Load_my_dict

    UCAP_total = make_keyed_array(model_data.index_y)
    if length(ipp.index_p) >= 2
        for y in model_data.index_y
            UCAP_total(y, :) .= 
                UCAP_p_star(y) +
                sum(
                    ipp.capacity_credit_E_my(y, z, k) * (
                        ipp.x_E_my(p, z, k) - sum(
                            ipp.x_R_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                            model_data.year(first(model_data.index_y)):model_data.year(y)
                        ) - ipp.x_R_cumu(p, k, z)
                    ) for k in ipp.index_k_existing,
                    p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p))), 
                    z in model_data.index_z
                ) +
                sum(
                    ipp.capacity_credit_C_my(y, z, k) * (
                        sum(
                            ipp.x_C_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                            model_data.year(first(model_data.index_y)):model_data.year(y)
                        ) + ipp.x_C_cumu(p, k, z)
                    ) for k in ipp.index_k_new,
                    p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p))), 
                    z in model_data.index_z
                ) +
                sum(
                    ipp.capacity_credit_stor_E_my(y, z, s) * (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y)):model_data.year(y)
                        ) - ipp.x_stor_R_cumu(p, s, z)
                    ) for s in ipp.index_stor_existing,
                    p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p))), 
                    z in model_data.index_z
                ) +
                sum(
                    ipp.capacity_credit_stor_C_my(y, z, s) * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y)):model_data.year(y)
                        ) + ipp.x_stor_C_cumu(p, s, z)
                    ) for s in ipp.index_stor_new,
                    p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p))), 
                    z in model_data.index_z
                ) +
                # green technology subscription
                sum(
                    ipp.capacity_credit_C_my(y, z, j) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                    model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                    for j in green_developer.index_j, (z, h) in model_data.index_z_h_map
                ) - 
                # put exogenous export on the supply-side
                # don't have endogenous export/import because the capacity market clearing here assumes the entire region
                sum(ipp.eximport_my(y, z, Max_Net_Load_my_dict[y, z][1], Max_Net_Load_my_dict[y, z][2]) for z in model_data.index_z)
        end
    else
        for y in model_data.index_y
            UCAP_total(y, :) .= 
                UCAP_p_star(y) +
                # green technology subscription
                sum(
                    ipp.capacity_credit_C_my(y, z, j) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                    model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                    for j in green_developer.index_j, (z, h) in model_data.index_z_h_map
                ) - 
                # put exogenous export on the supply-side
                # don't have endogenous export/import because the capacity market clearing here assumes the entire region
                sum(ipp.eximport_my(y, z, Max_Net_Load_my_dict[y, z][1], Max_Net_Load_my_dict[y, z][2]) for z in model_data.index_z)
        end
    end

    for y in model_data.index_y
        ipp.capacity_price(y, :) .=
            ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * UCAP_total(y)
        ipp.ucap(y, p_star, :) .= UCAP_p_star(y)
        ipp.ucap_total(y, :) .= UCAP_total(y)
    end

    for y in model_data.index_y,
        z in model_data.index_z

        der_aggregator.revenue(y, z, :) .= 
            # energy
            sum(
                model_data.omega(d) * delta_t * ipp.LMP_my(y, z, d, t) * (
                    ipp.y_E_my(y, p, :dera_pv, z, d, t) + 
                    ipp.discharge_E_my(y, p, :der_aggregator, z, d, t) - 
                    ipp.charge_E_my(y, p, :der_aggregator, z, d, t)
                ) for p in ipp.index_p, d in model_data.index_d, t in model_data.index_t
            ) + 
            # capacity
            sum(
                ipp.capacity_price(y) * (
                    ipp.capacity_credit_E_my(y, z, :dera_pv) * ipp.x_E_my(p, z, :dera_pv) + 
                    ipp.capacity_credit_stor_E_my(y, z, :der_aggregator) * ipp.x_stor_E_my(p, z, :der_aggregator)
                ) for p in ipp.index_p
            ) + 
            # RECs
            sum(
                model_data.omega(d) * delta_t * regulator.REC(z, y) * ipp.y_E_my(y, p, :dera_pv, z, d, t)
                for p in ipp.index_p, d in model_data.index_d, t in model_data.index_t
            )
    end
end

"""
Summarize an IIS model (from `copy_conflict`): the number of constraints and variable bounds,
and the count per constraint family (constraint name without its index) or per bounded variable
family, largest first.
"""
function summarize_conflict(iis_model::JuMP.Model)
    family(name) = isempty(name) ? "<unnamed>" : replace(name, r"\[.*$" => "")
    bound_kind(::Type{<:MOI.LessThan}) = "upper bound"
    bound_kind(::Type{<:MOI.GreaterThan}) = "lower bound"
    bound_kind(::Type{<:MOI.EqualTo}) = "fixed value"
    bound_kind(::Type{<:MOI.Interval}) = "interval bound"
    bound_kind(::Type{S}) where {S} = string(nameof(S))

    counts = Dict{String, Int}()
    n_constraints = 0
    n_bounds = 0
    for (F, S) in list_of_constraint_types(iis_model)
        for c in all_constraints(iis_model, F, S)
            if F == VariableRef
                n_bounds += 1
                key = "$(bound_kind(S)) on $(family(JuMP.name(constraint_object(c).func)))"
            else
                n_constraints += 1
                key = family(JuMP.name(c))
            end
            counts[key] = get(counts, key, 0) + 1
        end
    end

    lines = ["IIS has $(n_constraints) constraints and $(n_bounds) variable bounds:"]
    for (key, n) in sort(collect(counts); by = kv -> (-kv[2], kv[1]))
        push!(lines, "  $(n) × $(key)")
    end
    return join(lines, "\n")
end

"""
Compute an irreducible infeasible subsystem (IIS) of `model` and write it to `path`.

Returns `(written, summary)`. If the solver finds a conflict, `written` is `true` and `summary` is
from [`summarize_conflict`](@ref). Otherwise `written` is `false`, no file is written, and
`summary` reports the conflict status.
"""
function write_conflict_report(model::JuMP.Model, path::AbstractString)
    compute_conflict!(model)
    conflict_status = MOI.get(model, MOI.ConflictStatus())
    if conflict_status != MOI.CONFLICT_FOUND
        return false, "No conflict found (conflict status $(conflict_status))."
    end

    iis_model, _ = copy_conflict(model)
    # One constraint per line. print(iis_model) would skip all but 100 constraints of a large IIS.
    open(path, "w") do io
        for c in all_constraints(iis_model; include_variable_in_set_constraints = true)
            println(io, c)
        end
    end
    return true, summarize_conflict(iis_model)
end

"""
Decide whether the MPPDC iteration for IPP `p_star` in `iteration_year` ended acceptably.

`best_gap` is the smallest lower-level duality gap recorded for this year. Its solution is the one
saved in `ipp`, possibly from an earlier equilibrium iteration. `upper_model` is the last upper-level
model solved, and `upper_level_ever_solved` says whether any upper-level solve in this call succeeded.

- Best gap at or below `settings.preferred_duality_gap`: log at info level.
- Best gap above preferred but at or below `settings.acceptable_duality_gap`: log a warning.
- Otherwise raise an error. If the last upper-level solve was not optimal, first write its IIS to
  `export_file_path` and log a summary of it.
"""
function check_mppdc_result(
    upper_model,
    best_gap,
    upper_level_ever_solved::Bool,
    settings::MPPDCSettings,
    p_star,
    iteration_year,
    export_file_path::AbstractString,
)
    preferred = settings.preferred_duality_gap
    acceptable = settings.acceptable_duality_gap
    label = "MPPDC problem for IPP $(p_star) in $(iteration_year)"
    status = termination_status(upper_model)
    last_solved = status in (OPTIMAL, LOCALLY_SOLVED)

    if best_gap <= acceptable
        if best_gap <= preferred
            @info "$(label) solved with duality gap $(best_gap) ≤ preferred $(preferred)."
        else
            @warn "$(label) accepted with duality gap $(best_gap), above preferred $(preferred) " *
                  "but within acceptable $(acceptable)."
        end
        if !upper_level_ever_solved
            @warn "The upper level of the $(label) did not solve in any of $(settings.max_iter) " *
                  "iterations (last status $(status)). Keeping the results from the earlier " *
                  "equilibrium iteration with duality gap $(best_gap)."
        elseif !last_solved
            @warn "The last upper-level solve of the $(label) terminated as $(status). Results " *
                  "are from the earlier iteration with duality gap $(best_gap)."
        end
        return
    end

    msg = if upper_level_ever_solved
        "$(label) did not reach an acceptable duality gap after $(settings.max_iter) " *
        "iterations: best gap $(best_gap) > acceptable $(acceptable)."
    else
        "$(label): the upper level did not solve in any of $(settings.max_iter) iterations."
    end
    if !last_solved
        msg *= " The last upper-level solve terminated as $(status)."
        iis_path = joinpath(export_file_path, "iis_ipp_$(p_star)_$(iteration_year).txt")
        if report_conflict(upper_model, iis_path, "the last upper-level model of the $(label)")
            msg *= " IIS written to $(iis_path)."
        end
    end
    error(msg)
end

"""
Compute the IIS of `model`, which did not solve, write it to `path` and log a summary (see
[`write_conflict_report`](@ref)). `description` names the model in the log. Errors while
computing the IIS are logged, not thrown. Returns whether the IIS was written.
"""
function report_conflict(model::JuMP.Model, path::AbstractString, description::AbstractString)
    @warn "Computing the IIS of $(description)."
    try
        written, summary = write_conflict_report(model, path)
        @warn "IIS of $(description)$(written ? ", written to $(path)" : ""):\n$(summary)"
        return written
    catch e
        @warn "Could not compute the IIS of $(description)." exception = (e, catch_backtrace())
        return false
    end
end

"""
Solve `model`, logging `description` and timing the solve as `timer_label` in `HEM_TIMER`.
"""
function optimize_mppdc_model!(model, description, timer_label)
    @info(description)
    TimerOutputs.@timeit HEM_TIMER timer_label begin
        optimize!(model)
    end
    return model
end

function solve_agent_problem_ipp_cap(
    ipp::IPPGroup,
    ipp_opts::IPPOptions{MPPDCMERTransStorage},
    p_star,
    model_data::HEMData,
    hem_opts::HEMOptions{WM},
    agent_store::AgentStore,
    w_iter,
    window_length,
    jump_model,
    export_file_path::AbstractString,
)
    regulator = get_agent(Regulator, agent_store)
    customers = get_agent(CustomerGroup, agent_store)
    der_aggregator = get_agent(DERAggregator, agent_store)
    green_developer = get_agent(GreenDeveloper, agent_store)
    settings = ipp_opts.mppdc

    reg_year, reg_year_index = get_reg_year(model_data)
    #### !!!! we also need to do delayed update for customers.total_pv_stor_capacity_my, but need to figure out all the if-else in customer_group !!!! ####
    # as long as the existing capacity for customers.total_pv_stor_capacity_my does not change from year to year for the simulation period this is fine (such as in this case).
    for (z,h) in model_data.index_z_h_map, m in (:BTMStorage, :BTMPV)
        update_total_capacity!(customers.total_der_capacity_my_delay_update, customers.x_DG_new, model_data, reg_year, z, h, m)
    end

    x_R_before = ParamArray(ipp.x_R_my)
    x_C_before = ParamArray(ipp.x_C_my)
    delta_t = model_data.delta_t.value

    iteration_year = model_data.index_y_fix.elements[w_iter]

    max_iter = settings.max_iter
    preferred_duality_gap = settings.preferred_duality_gap
    acceptable_duality_gap = settings.acceptable_duality_gap
    bound_adjust = settings.bound_adjust

    first_update = true
    bound_size = settings.initial_bound_size
    lower_level_duality_gap = 1.0
    skip_lower = false
    WMDER_IPP = nothing
    upper_level_ever_solved = false
    lower_level_conflict_reported = false

    cust_year = customers.current_year
    dera_year = der_aggregator.current_year

    cust_pre_year = customers.previous_year
    dera_pre_year = der_aggregator.previous_year

    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # TODO: Only update here on first year? Or find a better place to initialize?
    for z in model_data.index_z
        # simply assign DERAggregator to a random ipp (ipp1)
        ipp.x_stor_E_my(:ipp1, z, Symbol("der_aggregator"), :) .= sum(
            der_aggregator.dera_stor_my(dera_pre_year, z, h) for h in z_to_h_dict[z]
        )
        ipp.x_E_my(:ipp1, z, Symbol("dera_pv"), :) .= sum(
            der_aggregator.dera_pv_my(dera_pre_year, z, h) for h in z_to_h_dict[z]
        )
    end

    # TODO: Only update in customers
    for (z,h) in model_data.index_z_h_map, d in model_data.index_d, t in model_data.index_t
        customers.rho_DG(h, :BTMStorage, z, d, t, :) .= customers.rho_DG_my(cust_pre_year, h, :BTMStorage, z, d, t)
    end

    for iter in 1:max_iter
        @info "IPP Problem Iteration $(iteration_year) - $(iter)"
        @info "" eta_param_vec_length=length(ipp.eta_param_vec) first_update bound_size lower_level_duality_gap skip_lower

        MPPDCMER_lower = nothing
        if !skip_lower
            lower_level_solver = []
            push!(lower_level_solver, ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower"])
            solver = lower_level_solver[1]
            MPPDCMER_lower = ipp_cap_lower(
                ipp, ipp_opts, model_data, delta_t, window_length,
                customers, der_aggregator, green_developer, solver
            )
            optimize_mppdc_model!(
                MPPDCMER_lower, "MPPDC lower level primal",
                "optimize! MPPDC McCormic Envelope Relaxation lower level primal",
            )
            push!(jump_model, MPPDCMER_lower)
            if termination_status(MPPDCMER_lower) != OPTIMAL
                @info "Lower-level problem terminated as $(termination_status(MPPDCMER_lower)). " *
                      "Retrying with the presolve solver settings."
                lower_level_solver[1] = ipp_opts.solvers["solve_agent_problem_ipp_mppdc_mccormic_lower_presolve"]
                solver = lower_level_solver[1]
                MPPDCMER_lower = ipp_cap_lower(
                    ipp, ipp_opts, model_data, delta_t, window_length,
                    customers, der_aggregator, green_developer, solver
                )
                optimize_mppdc_model!(
                    MPPDCMER_lower, "MPPDC lower level primal",
                    "optimize! MPPDC McCormic Envelope Relaxation lower level primal",
                )
                jump_model[end] = MPPDCMER_lower
                if termination_status(MPPDCMER_lower) != OPTIMAL
                    @warn "Lower-level problem for $(p_star) in $(iteration_year) terminated as " *
                          "$(termination_status(MPPDCMER_lower)) with both solver settings " *
                          "(primal status $(primal_status(MPPDCMER_lower)))."
                    # The lower level dispatches fixed capacities with no unserved-energy slack,
                    # so an IIS here can show a capacity shortfall. Computing an IIS can be slow,
                    # so only the first failure for this IPP and year is reported.
                    if !lower_level_conflict_reported &&
                       termination_status(MPPDCMER_lower) in (INFEASIBLE, INFEASIBLE_OR_UNBOUNDED)
                        lower_level_conflict_reported = true
                        report_conflict(
                            MPPDCMER_lower,
                            joinpath(export_file_path, "iis_ipp_lower_$(p_star)_$(iteration_year).txt"),
                            "the lower-level model for IPP $(p_star) in $(iteration_year)",
                        )
                    end
                end
            end

            # TEMPORARY CODE FOR TESTING
            # objective_value(MPPDCMER_lower) # calling this errors the program if the optimization failed
            # dual_model = dualize(MPPDCMER_lower; dual_names = DualNames("dual", ""))
            # f = open("lower_level_dual.txt","w"); print(f, dual_model); close(f)

            ############ lower-level dual problem ############
            solver = lower_level_solver[1]
            MPPDCMER_lower_dual = ipp_cap_lower_dual(
                ipp, ipp_opts, model_data, delta_t, window_length,
                customers, der_aggregator, green_developer, solver
            )
            optimize_mppdc_model!(
                MPPDCMER_lower_dual, "MPPDC lower level dual",
                "optimize! MPPDC McCormic Envelope Relaxation lower level dual problem",
            )
            # jump_model[end] = MPPDCMER_lower_dual
        end

        # TEMPORARY CODE FOR TESTING
        # objective_value(MPPDCMER_lower_dual) # calling this errors the program if the optimization failed
        # f = open("lower_level_dual_my_version.txt","w"); print(f, MPPDCMER_lower_dual); close(f)
        # abs.(value.(miu_lower).data) .- abs.(dual.(Eq_primal_feasible_supplydemandbalance_lower).data)

        for z in model_data.index_z
            # simply assign DERAggregator to a random ipp (ipp1)
            ipp.x_stor_E_my(:ipp1, z, Symbol("der_aggregator"), :) .= sum(der_aggregator.dera_stor_my(dera_year, z, h) for h in z_to_h_dict[z])
            ipp.x_E_my(:ipp1, z, Symbol("dera_pv"), :) .= sum(der_aggregator.dera_pv_my(dera_year, z, h) for h in z_to_h_dict[z])
        end
    
        for (z,h) in model_data.index_z_h_map, d in model_data.index_d, t in model_data.index_t
            customers.rho_DG(h, :BTMStorage, z, d, t, :) .= customers.rho_DG_my(cust_year, h, :BTMStorage, z, d, t)
        end

        mcbnds, first_update = get_mccormick_bounds(
            MPPDCMER_lower, ipp, p_star, model_data, w_iter; 
            bound_size=bound_size, first_update=first_update, skip_lower=skip_lower
        )

        WMDER_IPP = ipp_cap_upper(
            mcbnds, ipp, ipp_opts, p_star, model_data, delta_t,
            regulator, customers, der_aggregator, green_developer;
            max_build = settings.max_build,
        )
        optimize_mppdc_model!(WMDER_IPP, "MPPDC upper level", "optimize! MPPDC with transmission and storage")
        push!(jump_model, WMDER_IPP)

        if (termination_status(WMDER_IPP) != OPTIMAL) && (termination_status(WMDER_IPP) != LOCALLY_SOLVED)
            bound_size = min(bound_size * (1.0 + bound_adjust), settings.max_bound_size)
            @info("Upper-level problem terminated as $(termination_status(WMDER_IPP)) " *
                  "(primal status $(primal_status(WMDER_IPP))). Loosening McCormick bounds to $(bound_size).")
            skip_lower = true
            continue
        end
        upper_level_ever_solved = true

        lower_level_duality_gap = ipp_calc_duality_gap(
            WMDER_IPP, ipp, p_star, model_data, delta_t,
            customers, der_aggregator, green_developer
        )

        if lower_level_duality_gap < ipp.lower_level_duality_gap(reg_year_index)
            ipp.lower_level_duality_gap(reg_year_index, :) .= lower_level_duality_gap

            ipp_cap_save_results(
                WMDER_IPP, ipp, p_star, model_data, delta_t,
                customers, der_aggregator, green_developer, regulator
            )
        end

        if ipp.lower_level_duality_gap(reg_year_index) > preferred_duality_gap
            # tighten the bound
            bound_size = bound_size * bound_adjust
            @info("Duality gap $(ipp.lower_level_duality_gap(reg_year_index)) is greater than $(preferred_duality_gap). "*
                  "Re-running lower level problem and applying McCormick bounds with $(bound_size)")
            skip_lower = false
        else
            break
        end
    end

    check_mppdc_result(
        WMDER_IPP, ipp.lower_level_duality_gap(reg_year_index), upper_level_ever_solved,
        settings, p_star, iteration_year, export_file_path,
    )

    return compute_difference_percentage_maximum_one_norm([
        (x_R_before, ipp.x_R_my),
        (x_C_before, ipp.x_C_my),
    ])
end

