# Model builders for the IPP capacity expansion MPPDC (algorithm MPPDCMERTransStorage):
# the lower-level dispatch problem, its dual, and the upper-level problem with McCormick
# envelopes. The iteration that solves them is in ipp_group_mppdc_solve.jl.

mutable struct McCormickBounds
    eta_L::ParamArray
    eta_U::ParamArray
    lambda_L::ParamArray
    lambda_U::ParamArray
    theta_E_energy_L::ParamArray
    theta_E_energy_U::ParamArray
    theta_E_discharge_L::ParamArray
    theta_E_discharge_U::ParamArray
    theta_E_charge_L::ParamArray
    theta_E_charge_U::ParamArray
    pi_E_charge_L::ParamArray
    pi_E_charge_U::ParamArray
    kappa_E_L::ParamArray
    kappa_E_U::ParamArray
    theta_C_energy_L::ParamArray
    theta_C_energy_U::ParamArray
    theta_C_discharge_L::ParamArray
    theta_C_discharge_U::ParamArray
    theta_C_charge_L::ParamArray
    theta_C_charge_U::ParamArray
    pi_C_charge_L::ParamArray
    pi_C_charge_U::ParamArray
    kappa_C_L::ParamArray
    kappa_C_U::ParamArray
end

##################### add transmission and storage #####################

function get_index_y(ipp, model_data, window_length)
    current_year, _ = get_current_year(ipp, model_data)
    return [Symbol(Int(yr)) for yr in current_year:(current_year + window_length - 1)]
end

"""
Lower level optimization results are used to set variable bounds for McCormick-envelope Relaxation
"""
function ipp_cap_lower(
    ipp, ipp_opts, model_data, delta_t, window_length, 
    customers, der_aggregator, green_developer, solver
)
    MPPDCMER_lower = get_new_jump_model(solver)

    index_y = get_index_y(ipp, model_data, window_length)

    if index_y != model_data.index_y.elements
        cust_year = customers.previous_year
        dera_year = der_aggregator.previous_year
        gd_year = green_developer.previous_year
    else
        cust_year = customers.current_year
        dera_year = der_aggregator.current_year
        gd_year = green_developer.current_year
    end

    # Variables
    @variable(
        MPPDCMER_lower,
        y_E_bounds[index_y, ipp.index_p, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        y_C_bounds[index_y, ipp.index_p, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        charge_E_bounds[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        discharge_E_bounds[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        charge_C_bounds[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        discharge_C_bounds[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        energy_E_bounds[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        energy_C_bounds[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        flow_bounds[index_y, ipp.index_l, model_data.index_d, model_data.index_t]
    )

    # Objective Function
    objective_function_lower = begin
        sum(
            sum(
                model_data.omega(d) * delta_t *
                ((ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) * y_E_bounds[y, p, k, z, d, t]) for
                d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_existing, p in ipp.index_p
            ) + 
            sum(
                model_data.omega(d) * delta_t *
                ((ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) * y_C_bounds[y, p, k, z, d, t]) for
                d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_new, p in ipp.index_p
            )
            for y in index_y
        )
    end
    @objective(MPPDCMER_lower, Min, objective_function_lower)

    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # Constraints
    supply_demand_balance_lower =
        (y, z, d, t) -> begin
            # bulk generation at time t
            sum(y_E_bounds[y, p, k, z, d, t] for k in ipp.index_k_existing, p in ipp.index_p) +
            sum(y_C_bounds[y, p, k, z, d, t] for k in ipp.index_k_new, p in ipp.index_p) -
            # flow out of zone z
            sum(ipp.trans_topology(l, z) * flow_bounds[y, l, d, t] for l in ipp.index_l) +
            # battery discharge
            sum(discharge_E_bounds[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) +
            sum(discharge_C_bounds[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # battery charge
            sum(charge_E_bounds[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) -
            sum(charge_C_bounds[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # demand at time t
            sum(customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]) -
            ipp.eximport_my(y, z, d, t) +
            # total DG generation at time t
            sum(
                customers.rho_DG(h, m, z, d, t) * customers.total_der_capacity_my_delay_update(y, z, h, m) for
                h in z_to_h_dict[z], m in customers.index_m
            ) * (1 + ipp.loss_dist) - 
            # remove aggregated behind-the-meter pv/storage generation/consumption since they're front-of-the-meter now
            sum(
                customers.rho_DG(h, m, z, d, t) * der_aggregator.aggregation_level(dera_year, z) *
                customers.total_pv_stor_capacity_my(cust_year, z, h, m) # this actually needs to be a delayed update as well, but all the if-else in customer_group function makes this difficult. However, as long as the initial capacity does not change year over year for the simulation period this is fine (such as in this case).
                for h in z_to_h_dict[z], m in (:BTMStorage, :BTMPV)
            ) * (1 + ipp.loss_dist) +
            # green technology subscription at time t
            sum(
                ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                for j in green_developer.index_j, h in z_to_h_dict[z]
            )
        end

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_supplydemandbalance_lower[y in index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t],
        supply_demand_balance_lower(y, z, d, t) == 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_gen_max_E_lower[
            y in index_y,
            p in ipp.index_p,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        # adding this max to avoid rounding errors
        max(0.0, ipp.rho_E_my(p, k, z, d, t) * (
            ipp.x_E_my(p, z, k) - sum(
                ipp.x_R_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        )) - y_E_bounds[y, p, k, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_gen_max_C_lower[
            y in index_y,
            p in ipp.index_p,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.rho_C_my(p, k, z, d, t) * (
            sum(
                ipp.x_C_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) - y_C_bounds[y, p, k, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_flow_lower_lower[
            y in index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        flow_bounds[y, l, d, t] - ipp.trans_capacity(l, :min) >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_flow_upper_lower[
            y in index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.trans_capacity(l, :max) - flow_bounds[y, l, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_E_bounds[y, p, s, z, d, t] == energy_E_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] - discharge_E_bounds[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t +
            charge_E_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_E_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        energy_E_bounds[y, p, s, z, d, t] == ipp.initial_energy_existing_my(y, p, s, z, d) - discharge_E_bounds[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t +
            charge_E_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p, z, s) - sum(
                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) - energy_E_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.rte_stor_E_my(y, p, z, s) * (
            ipp.x_stor_E_my(p, z, s) - sum(
                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) - discharge_E_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.x_stor_E_my(p, z, s) - sum(
            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
        ) - charge_E_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_energy_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_E_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] >= discharge_E_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_energy_upper_bound_E_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        ipp.initial_energy_existing_my(y, p, s, z, d) >= discharge_E_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_energy_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p, z, s) - sum(
                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) -
        energy_E_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] -
        charge_E_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_energy_upper_bound_E_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p, z, s) - sum(
                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) -
        ipp.initial_energy_existing_my(y, p, s, z, d) - charge_E_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_discharge_upper_bound_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements,
        ],
        ipp.x_stor_E_my(p, z, s) - sum(
                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
        ) - 
        charge_E_bounds[y, p, s, z, d, t] - discharge_E_bounds[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_C_bounds[y, p, s, z, d, t] == energy_C_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] - discharge_C_bounds[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t +
            charge_C_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_C_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        energy_C_bounds[y, p, s, z, d, t] == ipp.initial_energy_new_my(y, p, s, z, d) - discharge_C_bounds[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t +
            charge_C_bounds[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_energy_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.stor_duration_new(s) * (
            sum(
                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) - energy_C_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.rte_stor_C_my(y, p, z, s) * (
            sum(
                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) - discharge_C_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        sum(
            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
        ) - charge_C_bounds[y, p, s, z, d, t] >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_energy_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_C_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] - discharge_C_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_discharge_energy_upper_bound_C_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        ipp.initial_energy_new_my(y, p, s, z, d) - discharge_C_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_energy_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        ipp.stor_duration_new(s) * (
            sum(
                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) -
        energy_C_bounds[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] -
        charge_C_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_energy_upper_bound_C_0_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        ipp.stor_duration_new(s) * (
            sum(
                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y)
            )
        ) -
        ipp.initial_energy_new_my(y, p, s, z, d) - charge_C_bounds[y, p, s, z, d, t] * delta_t >= 0
    )

    @constraint(
        MPPDCMER_lower,
        Eq_primal_feasible_charge_discharge_upper_bound_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements,
        ],
        sum(
            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
        ) - charge_C_bounds[y, p, s, z, d, t] - discharge_C_bounds[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) >= 0
    )

    @info("MPPDC lower level primal")
    TimerOutputs.@timeit HEM_TIMER "optimize! MPPDC McCormic Envelope Relaxation lower level primal" begin
        optimize!(MPPDCMER_lower)
    end

    return MPPDCMER_lower
end

"""
Lower level dual optimization results are used to set variable bounds for McCormick-envelope Relaxation
"""
function ipp_cap_lower_dual(
    ipp, ipp_opts, model_data, delta_t, window_length, 
    customers, der_aggregator, green_developer, solver
)
    MPPDCMER_lower_dual = get_new_jump_model(solver)

    index_y = get_index_y(ipp, model_data, window_length)

    if index_y != model_data.index_y.elements
        cust_year = customers.previous_year
        dera_year = der_aggregator.previous_year
        gd_year = green_developer.previous_year
    else
        cust_year = customers.current_year
        dera_year = der_aggregator.current_year
        gd_year = green_developer.current_year
    end

    # Variables
    @variable(
        MPPDCMER_lower_dual, 
        miu_lower[index_y, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        MPPDCMER_lower_dual,
        eta_lower[index_y, ipp.index_p, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        lambda_lower[index_y, ipp.index_p, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )

    @variable(
        MPPDCMER_lower_dual,
        iota_min_lower[index_y, ipp.index_l, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        iota_max_lower[index_y, ipp.index_l, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        psi_E_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_E_energy_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_E_discharge_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_E_charge_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        pi_E_discharge_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        pi_E_charge_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        kappa_E_lower[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        psi_C_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_C_energy_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_C_discharge_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        theta_C_charge_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        pi_C_discharge_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        pi_C_charge_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower_dual,
        kappa_C_lower[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )

    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # Objective
    objective_function_lower_dual = begin
        sum(
            sum(
                miu_lower[y, z, d, t] * (
                    sum(
                        customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]
                    ) + ipp.eximport_my(y, z, d, t) -
                    # total DG generation at time t
                    sum(
                        customers.rho_DG(h, m, z, d, t) * customers.total_der_capacity_my_delay_update(y, z, h, m) for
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
                    eta_lower[y, p, k, z, d, t] *
                    # adding this max to avoid rounding errors
                    max(0.0, ipp.rho_E_my(p, k, z, d, t) * (
                        ipp.x_E_my(p, z, k) - sum(
                            ipp.x_R_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    )) for p in ipp.index_p, k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    lambda_lower[y, p, k, z, d, t] *
                    ipp.rho_C_my(p, k, z, d, t) * (
                        sum(
                            ipp.x_C_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            (
                sum(iota_min_lower[y, l, d, t] * ipp.trans_capacity(l, :min) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t) - 
                sum(iota_max_lower[y, l, d, t] * ipp.trans_capacity(l, :max) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t)
            ) - 
            (
                sum(
                    theta_E_energy_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_discharge_lower[y, p, s, z, d, t] *
                    ipp.rte_stor_E_my(y, p, z, s) * (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_charge_lower[y, p, s, z, d, t] *
                    (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_E_charge_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_E_lower[y, p, s, z, d, t] *
                    (
                        ipp.x_stor_E_my(p, z, s) - sum(
                            ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_energy_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    )
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_discharge_lower[y, p, s, z, d, t] *
                    ipp.rte_stor_C_my(y, p, z, s) * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_charge_lower[y, p, s, z, d, t] * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_C_charge_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_C_lower[y, p, s, z, d, t] * (
                        sum(
                            ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                            model_data.year(first(model_data.index_y_fix)):model_data.year(y)
                        )
                    ) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            sum(psi_E_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) - 
            sum(pi_E_discharge_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(pi_E_charge_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(psi_C_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) - 
            sum(pi_C_discharge_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) + 
            sum(pi_C_charge_lower[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d)
            for y in index_y
        )
    end
    @objective(MPPDCMER_lower_dual, Max, objective_function_lower_dual)

    # Constraints
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_y_E_lower[
            y in index_y,
            p in ipp.index_p,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        model_data.omega(d) * delta_t * (ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) - miu_lower[y, z, d, t] + eta_lower[y, p, k, z, d, t] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_y_C_lower[
            y in index_y,
            p in ipp.index_p,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        model_data.omega(d) * delta_t * (ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) - miu_lower[y, z, d, t] + lambda_lower[y, p, k, z, d, t] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_flow_lower[
            y in index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        sum(miu_lower[y, z, d, t] * ipp.trans_topology(l, z) for z in model_data.index_z) - iota_min_lower[y, l, d, t] + iota_max_lower[y, l, d, t] == 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_discharge_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        - miu_lower[y, z, d, t] - psi_E_lower[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t + theta_E_discharge_lower[y, p, s, z, d, t] + pi_E_discharge_lower[y, p, s, z, d, t] * delta_t + kappa_E_lower[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_charge_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        miu_lower[y, z, d, t] + psi_E_lower[y, p, s, z, d, t] * delta_t + theta_E_charge_lower[y, p, s, z, d, t] + pi_E_charge_lower[y, p, s, z, d, t] * delta_t + kappa_E_lower[y, p, s, z, d, t] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_energy_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[1:end-1],
        ],
        psi_E_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] - psi_E_lower[y, p, s, z, d, t] + theta_E_energy_lower[y, p, s, z, d, t] 
        - pi_E_discharge_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] 
        + pi_E_charge_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_energy_last_E_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[end]],
        ],
        - psi_E_lower[y, p, s, z, d, t] + theta_E_energy_lower[y, p, s, z, d, t] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_discharge_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        - miu_lower[y, z, d, t] - psi_C_lower[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t + theta_C_discharge_lower[y, p, s, z, d, t] + pi_C_discharge_lower[y, p, s, z, d, t] * delta_t + kappa_C_lower[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_charge_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        miu_lower[y, z, d, t] + psi_C_lower[y, p, s, z, d, t] * delta_t + theta_C_charge_lower[y, p, s, z, d, t] + pi_C_charge_lower[y, p, s, z, d, t] * delta_t + kappa_C_lower[y, p, s, z, d, t] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_energy_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[1:end-1],
        ],
        psi_C_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] - psi_C_lower[y, p, s, z, d, t] + theta_C_energy_lower[y, p, s, z, d, t] 
        - pi_C_discharge_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] 
        + pi_C_charge_lower[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] >= 0
    )
    @constraint(
        MPPDCMER_lower_dual,
        Eq_dual_feasible_energy_last_C_lower[
            y in index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[end]],
        ],
        - psi_C_lower[y, p, s, z, d, t] + theta_C_energy_lower[y, p, s, z, d, t] >= 0
    )

    @info("MPPDC lower level dual")
    TimerOutputs.@timeit HEM_TIMER "optimize! MPPDC McCormic Envelope Relaxation lower level dual problem" begin
        optimize!(MPPDCMER_lower_dual)
    end

    return MPPDCMER_lower_dual
end


"""
Tolerance for [`remaining_existing_capacity`](@ref): a remainder this close to zero is treated as
rounding error and set to zero.
"""
const REMAINING_CAPACITY_TOL = 1e-6

"""
Return existing capacity `existing` minus cumulative retirements `retired_before_window` for IPP
`p`, technology `k` and zone `z`: the capacity that can still be retired in the look-ahead window.

Values in `[-REMAINING_CAPACITY_TOL, 0)` are rounding error and return zero. A more negative value
means more capacity was retired than existed. The upper-level problem is then infeasible
(`Eq_sigma`/`Eq_sigma_stor`), so this raises an error naming the entry.
"""
function remaining_existing_capacity(existing, retired_before_window, p, k, z)
    remaining = existing - retired_before_window
    if remaining < -REMAINING_CAPACITY_TOL
        error(
            "Cumulative retirements exceed existing capacity for IPP $(p), technology $(k), " *
            "zone $(z): existing $(existing), retired before this window $(retired_before_window).",
        )
    end
    return max(remaining, 0.0)
end

function ipp_cap_upper(
    mcbnds, ipp, ipp_opts, p_star, model_data, delta_t,
    regulator, customers, der_aggregator, green_developer; 
    max_build=500.0, constraint_scaling = 1.0
)
    reg_year = regulator.current_year
    cust_year = customers.current_year
    dera_year = der_aggregator.current_year
    gd_year = green_developer.current_year

    WMDER_IPP = get_new_jump_model(ipp_opts.solvers["solve_agent_problem_ipp_mppdc"])

    # Prepare cumulative parameters
    X_R_cumu_L = initialize_param("x_R_L", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z)
    X_R_cumu_U = initialize_param("x_R_U", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z)
    fill!(X_R_cumu_U, NaN)
    X_R_stor_cumu_L = initialize_param("x_R_stor_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z)
    X_R_stor_cumu_U = initialize_param("x_R_stor_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z)
    fill!(X_R_stor_cumu_U, NaN)
    # Existing capacity p_star has left at the start of the window. It bounds cumulative
    # retirements within the window (x_R_mce, x_stor_R_mce); Eq_sigma and Eq_sigma_stor enforce
    # the same limit.
    for y in model_data.index_y
        for k in ipp.index_k_existing
            for z in model_data.index_z
                X_R_cumu_U(y, k, z, :) .= remaining_existing_capacity(
                    ipp.x_E_my(p_star, z, k), ipp.x_R_cumu(p_star, k, z), p_star, k, z,
                )
            end
        end
    end
    for y in model_data.index_y
        for s in ipp.index_stor_existing
            for z in model_data.index_z
                X_R_stor_cumu_U(y, s, z, :) .= remaining_existing_capacity(
                    ipp.x_stor_E_my(p_star, z, s), ipp.x_stor_R_cumu(p_star, s, z), p_star, s, z,
                )
            end
        end
    end

    X_C_cumu_L = initialize_param("x_C_L", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z)
    X_C_cumu_U = initialize_param("x_C_U", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z)
    X_C_stor_cumu_L = initialize_param("x_C_stor_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z)
    X_C_stor_cumu_U = initialize_param("x_C_stor_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z)
    for y in model_data.index_y
        for k in ipp.index_k_new
            for z in model_data.index_z
                # need to have constraints in the optimization as well
                # this hard-coded number needs to change
                X_C_cumu_U(y, k, z, :) .= max_build
            end
        end
    end
    for y in model_data.index_y
        for s in ipp.index_stor_new
            for z in model_data.index_z
                # need to have constraints in the optimization as well
                # this hard-coded number needs to change
                X_C_stor_cumu_U(y, s, z, :) .= max_build
            end
        end
    end

    # Positive Variables
    @variable(WMDER_IPP, x_C[model_data.index_y, ipp.index_k_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_R[model_data.index_y, ipp.index_k_existing, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_C[model_data.index_y, ipp.index_stor_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_R[model_data.index_y, ipp.index_stor_existing, model_data.index_z] >= 0)

    @variable(
        WMDER_IPP,
        y_E[model_data.index_y, ipp.index_p, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        y_C[model_data.index_y, ipp.index_p, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP, 
        miu[model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        WMDER_IPP,
        eta[model_data.index_y, ipp.index_p, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        lambda[model_data.index_y, ipp.index_p, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )

    # Variables that Represent Bilinear Terms
    @variable(
        WMDER_IPP,
        mce_eta_x_R_p_star[model_data.index_y, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_lambda_x_C_p_star[model_data.index_y, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_theta_E_energy_x_stor_R_p_star[model_data.index_y, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_theta_E_discharge_x_stor_R_p_star[model_data.index_y, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_theta_E_charge_x_stor_R_p_star[model_data.index_y, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_pi_E_charge_x_stor_R_p_star[model_data.index_y, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_kappa_E_x_stor_R_p_star[model_data.index_y, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t],
    )

    @variable(
        WMDER_IPP,
        mce_theta_C_energy_x_stor_C_p_star[model_data.index_y, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_theta_C_discharge_x_stor_C_p_star[model_data.index_y, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_theta_C_charge_x_stor_C_p_star[model_data.index_y, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_pi_C_charge_x_stor_C_p_star[model_data.index_y, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )
    @variable(
        WMDER_IPP,
        mce_kappa_C_x_stor_C_p_star[model_data.index_y, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t],
    )

    # Cumulative Retirement of p_star
    @variable(WMDER_IPP, x_R_mce[model_data.index_y, ipp.index_k_existing, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_R_mce[model_data.index_y, ipp.index_stor_existing, model_data.index_z] >= 0)
    # cumulative investment of p_star
    @variable(WMDER_IPP, x_C_mce[model_data.index_y, ipp.index_k_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_C_mce[model_data.index_y, ipp.index_stor_new, model_data.index_z] >= 0)

    # Bounds on Retirements and Builds
    # adjust upper bound of X_C for specific technology
    for y in model_data.index_y, z in model_data.index_z, k in ipp.index_k_existing
        set_upper_bound(x_R_mce[y, k, z], X_R_cumu_U(y, k, z))
    end
    for y in model_data.index_y, z in model_data.index_z, s in ipp.index_stor_existing
        set_upper_bound(x_stor_R_mce[y, s, z], X_R_stor_cumu_U(y, s, z))
    end

    for y in model_data.index_y, z in model_data.index_z, k in ipp.index_k_new
        set_upper_bound(x_C_mce[y, k, z], X_C_cumu_U(y, k, z))
    end
    for y in model_data.index_y, z in model_data.index_z, s in ipp.index_stor_new
        set_upper_bound(x_stor_C_mce[y, s, z], X_C_stor_cumu_U(y, s, z))
    end

    # the constraint that makes multi-year look-ahead hard to solve
    for y in model_data.index_y, z in model_data.index_z
        fix(x_R[y, :nuclear, z], 0.0; force = true)
        fix(x_R[y, :dera_pv, z], 0.0; force = true)
        fix(x_stor_R[y, :der_aggregator, z], 0.0; force = true)
    end

    # More Variables
    @variable(
        WMDER_IPP,
        charge_E[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        discharge_E[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        charge_C[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        discharge_C[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        energy_E[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        energy_C[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        flow[model_data.index_y, ipp.index_l, model_data.index_d, model_data.index_t]
    )

    @variable(
        WMDER_IPP,
        iota_min[model_data.index_y, ipp.index_l, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        iota_max[model_data.index_y, ipp.index_l, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        psi_E[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        WMDER_IPP,
        theta_E_energy[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        theta_E_discharge[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        theta_E_charge[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        pi_E_discharge[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        pi_E_charge[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        kappa_E[model_data.index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        psi_C[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t]
    )
    @variable(
        WMDER_IPP,
        theta_C_energy[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        theta_C_discharge[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        theta_C_charge[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        pi_C_discharge[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        pi_C_charge[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        WMDER_IPP,
        kappa_C[model_data.index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )

    @variable(WMDER_IPP, UCAP_p_star[model_data.index_y])

    @variable(
        WMDER_IPP,
        flow_cap[model_data.index_y, ipp.index_l]
    )

    # Calculate Parameters

    for p in ipp.index_p
        for y in model_data.index_y
            if y == last(model_data.index_y.elements)
                ipp.pvf_onm(y, p, :) .= ipp.pvf_cap(y, p) / ipp.CRF_default(p)
            else
                ipp.pvf_onm(y, p, :) .= ipp.pvf_cap(y, p)
            end
        end
    end

    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # adding capacity market parameters
    fill!(ipp.Net_Load_my, NaN)
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ipp.Net_Load_my(y, z, d, t, :) .=
            sum(customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]) - 
            # total DG generation at time t
            sum(
                customers.rho_DG(h, m, z, d, t) * customers.total_der_capacity_my(cust_year, z, h, m) for
                h in z_to_h_dict[z], m in customers.index_m
            ) * (1 + ipp.loss_dist) +
            # remove aggregated behind-the-meter pv/storage generation/consumption since they're front-of-the-meter now
            sum(
                customers.rho_DG(h, m, z, d, t) * der_aggregator.aggregation_level(dera_year, z) *
                customers.total_pv_stor_capacity_my(cust_year, z, h, m) for h in z_to_h_dict[z], m in (:BTMStorage, :BTMPV)
            ) * (1 + ipp.loss_dist)
    end
    fill!(ipp.Max_Net_Load_my, NaN)
    Max_Net_Load_my_dict = Dict()
    for y in model_data.index_y, z in model_data.index_z
        ipp.Max_Net_Load_my(y, z, :) .=
            findmax(Dict((d, t) => ipp.Net_Load_my(y, z, d, t) for d in model_data.index_d, t in model_data.index_t))[1]
        push!(
            Max_Net_Load_my_dict,
            (y, z) => findmax(Dict((d, t) => ipp.Net_Load_my(y, z, d, t) for d in model_data.index_d, t in model_data.index_t))[2],
        )
    end
    ipp.Max_Net_Load_my_dict = Max_Net_Load_my_dict

    # commented out for now, use default capacity credit
    # Max_Net_Load_my_index = KeyedArray(
    #     [
    #         findmax(Dict(t => ipp.Net_Load_my(y, t) for t in model_data.index_t))[2] for
    #         y in model_data.index_y
    #     ];
    #     [get_pair(model_data.index_y)]...
    # )

    # fill!(ipp.capacity_credit_E_my, NaN)
    # for y in model_data.index_y, k in ipp.index_k_existing
    #     ipp.capacity_credit_E_my(y, k, :) .= ipp.rho_E_my(p_star, k, Max_Net_Load_my_index(y))
    # end
    # fill!(ipp.capacity_credit_C_my, NaN)
    # for y in model_data.index_y, k in ipp.index_k_new
    #     ipp.capacity_credit_C_my(y, k, :) .= ipp.rho_C_my(p_star, k, Max_Net_Load_my_index(y))
    # end
    fill!(ipp.Reserve_req_my, NaN)
    for y in model_data.index_y, z in model_data.index_z
        # Reserve_req_my only includes net load (no green developers' buildouts and exogenous export/import)
        # Green developers' buildouts and exogenous export/import are included on the supply-side of capacity markets
        # Since we model capacity markets as a whole region, no endogenous export/import is considered
        ipp.Reserve_req_my(y, z, :) .= (1.0 + regulator.r(z, y)) * ipp.Max_Net_Load_my(y, z)
    end

    for y in model_data.index_y
        ipp.Capacity_slope_my(y, :) .=
            -ipp.NetCONE(y) / (ipp.DC_length(y) * sum(ipp.Reserve_req_my(y, z) for z in model_data.index_z))
        ipp.Capacity_intercept_my(y, :) .=
            -ipp.Capacity_slope_my(y) * sum(ipp.Reserve_req_my(y, z) for z in model_data.index_z) + ipp.NetCONE(y)
    end

    #####################################################################

    UCAP_p_star =
        y -> begin
            sum(
                ipp.capacity_credit_E_my(y, z, k) * (
                    ipp.x_E_my(p_star, z, k) - sum(
                        x_R[Symbol(Int(y_symbol)), k, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_R_cumu(p_star, k, z)
                ) for k in ipp.index_k_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_C_my(y, z, k) * (
                    sum(
                        x_C[Symbol(Int(y_symbol)), k, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_C_cumu(p_star, k, z)
                ) for k in ipp.index_k_new, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_E_my(y, z, s) * (
                    ipp.x_stor_E_my(p_star, z, s) - sum(
                        x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_stor_R_cumu(p_star, s, z)
                ) for s in ipp.index_stor_existing, z in model_data.index_z
            ) + sum(
                ipp.capacity_credit_stor_C_my(y, z, s) * (
                    sum(
                        x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_stor_C_cumu(p_star, s, z)
                ) for s in ipp.index_stor_new, z in model_data.index_z
            )
        end

    # ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p))) doesn't seem to work, maybe change to filter(x -> x != p_star, ipp.index_p.elements)
    if length(ipp.index_p) >= 2
        UCAP_total =
            y -> begin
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
        UCAP_total = y -> begin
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

    # Objective Function
    objective_function = begin
        sum(
            # capacity revenue
            ipp.pvf_onm(y, p_star) * (
                UCAP_p_star(y) * (
                    ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * UCAP_total(y)
                )
            ) -
            # fixed costs
            #   fom * (cap exist - cap retiring) for gen type
            ipp.pvf_onm(y, p_star) * sum(
                ipp.fom_E_my(y, p_star, z, k) * (
                    - sum(
                        x_R[Symbol(Int(y_symbol)), k, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    )
                ) for k in ipp.index_k_existing, z in model_data.index_z
            ) -
            # fixed costs
            #   fom * cap new for gen type
            sum(
                ipp.fom_C_my(y, p_star, z, k) *
                x_C[y, k, z] *
                sum(
                    ipp.pvf_onm(Symbol(Int(y_symbol)), p_star) for y_symbol in
                    model_data.year(y):model_data.year(last(model_data.index_y.elements))
                ) for k in ipp.index_k_new, z in model_data.index_z
            ) -
            # fixed costs
            #   capex * cap new for gen type
            ipp.pvf_cap(y, p_star) * sum(
                (1.0 - ipp.ITC_new_my(y, k)) * ipp.CapEx_my(y, p_star, z, k) * x_C[y, k, z] 
                for k in ipp.index_k_new, z in model_data.index_z) -
            # fixed costs
            #   fom * (cap exist - cap retiring) for stor type
            ipp.pvf_onm(y, p_star) * sum(
                ipp.fom_stor_E_my(y, p_star, z, s) * (
                    - sum(
                        x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    )
                ) for s in ipp.index_stor_existing, z in model_data.index_z
            ) -
            # fixed costs
            #   fom * cap new for stor type
            sum(
                ipp.fom_stor_C_my(y, p_star, z, s) *
                x_stor_C[y, s, z] *
                sum(
                    ipp.pvf_onm(Symbol(Int(y_symbol)), p_star) for y_symbol in
                    model_data.year(y):model_data.year(last(model_data.index_y.elements))
                ) for s in ipp.index_stor_new, z in model_data.index_z
            ) -
            # fixed costs
            #   capex * cap new for stor type
            ipp.pvf_cap(y, p_star) * sum(
                (1.0 - ipp.ITCStor_new_my(y, s)) * ipp.CapEx_stor_my(y, p_star, z, s) * x_stor_C[y, s, z] 
                for s in ipp.index_stor_new, z in model_data.index_z) +
            # Linearized profit term
            ipp.pvf_onm(y, p_star) * (
                sum(
                    miu[y, z, d, t] * (
                        sum(
                            customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for
                            h in z_to_h_dict[z]
                        ) + 
                        ipp.eximport_my(y, z, d, t) -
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
                ) - ( # the reason I choose to do it this way (remove p_star from all p) is because there may be issue when p_star is the only IPP
                    sum(
                        eta[y, p, k, z, d, t] *
                        ipp.rho_E_my(p, k, z, d, t) * (
                            ipp.x_E_my(p, z, k) - sum(
                                ipp.x_R_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_R_cumu(p, k, z)
                        ) for k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - sum(
                        eta[y, p_star, k, z, d, t] *
                        ipp.rho_E_my(p_star, k, z, d, t) * (
                            ipp.x_E_my(p_star, z, k) - sum(
                                ipp.x_R_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_R_cumu(p_star, k, z)
                        ) for k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - (
                    sum(
                        lambda[y, p, k, z, d, t] *
                        ipp.rho_C_my(p, k, z, d, t) * (
                            sum(
                                ipp.x_C_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_C_cumu(p, k, z)
                        ) for k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - sum(
                        lambda[y, p_star, k, z, d, t] *
                        ipp.rho_C_my(p_star, k, z, d, t) * (
                            sum(
                                ipp.x_C_my(Symbol(Int(y_symbol)), p_star, k, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_C_cumu(p_star, k, z)
                        ) for k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) + 
                sum(
                    iota_min[y, l, d, t] * ipp.trans_capacity(l, :min)
                    for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t
                ) - 
                sum(
                    iota_max[y, l, d, t] * ipp.trans_capacity(l, :max)
                    for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t
                ) - 
                (
                    sum(
                        theta_E_energy[y, p, s, z, d, t] *
                        ipp.stor_duration_existing(s) * (
                            ipp.x_stor_E_my(p, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - sum(
                        theta_E_energy[y, p_star, s, z, d, t] *
                        ipp.stor_duration_existing(s) * (
                            ipp.x_stor_E_my(p_star, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        theta_E_discharge[y, p, s, z, d, t] *
                        ipp.rte_stor_E_my(y, p, z, s) * (
                            ipp.x_stor_E_my(p, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - sum(
                        theta_E_discharge[y, p_star, s, z, d, t] *
                        ipp.rte_stor_E_my(y, p_star, z, s) * (
                            ipp.x_stor_E_my(p_star, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        theta_E_charge[y, p, s, z, d, t] * (
                            ipp.x_stor_E_my(p, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - sum(
                        theta_E_charge[y, p_star, s, z, d, t] * (
                            ipp.x_stor_E_my(p_star, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        pi_E_charge[y, p, s, z, d, t] *
                        ipp.stor_duration_existing(s) * (
                            ipp.x_stor_E_my(p, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        pi_E_charge[y, p_star, s, z, d, t] *
                        ipp.stor_duration_existing(s) * (
                            ipp.x_stor_E_my(p_star, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) -
                (
                    sum(
                        kappa_E[y, p, s, z, d, t] * (
                            ipp.x_stor_E_my(p, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        kappa_E[y, p_star, s, z, d, t] * (
                            ipp.x_stor_E_my(p_star, z, s) - sum(
                                ipp.x_stor_R_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) - ipp.x_stor_R_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        theta_C_energy[y, p, s, z, d, t] *
                        ipp.stor_duration_new(s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        theta_C_energy[y, p_star, s, z, d, t] *
                        ipp.stor_duration_new(s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        theta_C_discharge[y, p, s, z, d, t] *
                        ipp.rte_stor_C_my(y, p, z, s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        theta_C_discharge[y, p_star, s, z, d, t] *
                        ipp.rte_stor_C_my(y, p_star, z, s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t 
                    )
                ) - 
                (
                    sum(
                        theta_C_charge[y, p, s, z, d, t] * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        theta_C_charge[y, p_star, s, z, d, t] * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t 
                    )
                ) - 
                (
                    sum(
                        pi_C_charge[y, p, s, z, d, t] *
                        ipp.stor_duration_new(s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        pi_C_charge[y, p_star, s, z, d, t] *
                        ipp.stor_duration_new(s) * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                    )
                ) - 
                (
                    sum(
                        kappa_C[y, p, s, z, d, t] * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t, 
                        p in ipp.index_p
                    ) - 
                    sum(
                        kappa_C[y, p_star, s, z, d, t] * (
                            sum(
                                ipp.x_stor_C_my(Symbol(Int(y_symbol)), p_star, s, z) for y_symbol in
                                model_data.year(first(model_data.index_y)):model_data.year(y)
                            ) + ipp.x_stor_C_cumu(p_star, s, z)
                        ) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t 
                    )
                ) -
                # part of the item below is from revenue linearization (the part without p_star), part is from cost of p_star
                (
                    sum(
                        model_data.omega(d) * delta_t *
                        ((ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) * y_E[y, p, k, z, d, t]) for
                        d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_existing, p in ipp.index_p
                    ) + 
                    sum(
                        model_data.omega(d) * delta_t *
                        ((ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) * y_C[y, p, k, z, d, t]) for
                        d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_new, p in ipp.index_p
                    )
                )
            )
            for y in model_data.index_y
        )
    end

    @objective(WMDER_IPP, Max, objective_function)

    # Constraints
    # @constraint(
    #     WMDER_IPP,
    #     Eq_fix_retirement_p130[y in model_data.index_y],
    #     x_R[Symbol(y), :nuclear, :p130] <= 10.0
    # )
    # @constraint(
    #     WMDER_IPP,
    #     Eq_fix_retirement_p132[y in model_data.index_y],
    #     x_R[Symbol(y), :nuclear, :p132] <= 10.0
    # )
    
    @constraint(
        WMDER_IPP,
        Eq_sigma[y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z],
        ipp.x_E_my(p_star, z, k) - sum(
            x_R[Symbol(Int(y_symbol)), k, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        ) - ipp.x_R_cumu(p_star, k, z) >= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_sigma_stor[y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z],
        ipp.x_stor_E_my(p_star, z, s) - sum(
            x_stor_R[Symbol(Int(y_symbol)), s, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        ) - ipp.x_stor_R_cumu(p_star, s, z) >= 0
    )

    # dual feasible constraints
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_y_E[
            y in model_data.index_y,
            p in ipp.index_p,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        model_data.omega(d) * delta_t * (ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) - miu[y, z, d, t] + eta[y, p, k, z, d, t] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_y_C[
            y in model_data.index_y,
            p in ipp.index_p,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        model_data.omega(d) * delta_t * (ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) - miu[y, z, d, t] + lambda[y, p, k, z, d, t] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_flow[
            y in model_data.index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        sum(miu[y, z, d, t] * ipp.trans_topology(l, z) for z in model_data.index_z) - iota_min[y, l, d, t] + iota_max[y, l, d, t] == 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_discharge_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        - miu[y, z, d, t] - psi_E[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t + theta_E_discharge[y, p, s, z, d, t] + pi_E_discharge[y, p, s, z, d, t] * delta_t + kappa_E[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_charge_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        miu[y, z, d, t] + psi_E[y, p, s, z, d, t] * delta_t + theta_E_charge[y, p, s, z, d, t] + pi_E_charge[y, p, s, z, d, t] * delta_t + kappa_E[y, p, s, z, d, t] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_energy_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[1:end-1],
        ],
        psi_E[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] - psi_E[y, p, s, z, d, t] + theta_E_energy[y, p, s, z, d, t] 
        - pi_E_discharge[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] 
        + pi_E_charge[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_energy_last_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[end]],
        ],
        - psi_E[y, p, s, z, d, t] + theta_E_energy[y, p, s, z, d, t] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_discharge_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        - miu[y, z, d, t] - psi_C[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t + theta_C_discharge[y, p, s, z, d, t] + pi_C_discharge[y, p, s, z, d, t] * delta_t + kappa_C[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_charge_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        miu[y, z, d, t] + psi_C[y, p, s, z, d, t] * delta_t + theta_C_charge[y, p, s, z, d, t] + pi_C_charge[y, p, s, z, d, t] * delta_t + kappa_C[y, p, s, z, d, t] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_energy_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[1:end-1],
        ],
        psi_C[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] - psi_C[y, p, s, z, d, t] + theta_C_energy[y, p, s, z, d, t] 
        - pi_C_discharge[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] 
        + pi_C_charge[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)+delta_t), model_data.time.values)][1]] >= 0
    )
    @constraint(
        WMDER_IPP,
        Eq_dual_feasible_energy_last_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[end]],
        ],
        - psi_C[y, p, s, z, d, t] + theta_C_energy[y, p, s, z, d, t] >= 0
    )

    # primal feasible constraints
    supply_demand_balance =
        (y, z, d, t) -> begin
            # bulk generation at time t
            sum(y_E[y, p, k, z, d, t] for k in ipp.index_k_existing, p in ipp.index_p) +
            sum(y_C[y, p, k, z, d, t] for k in ipp.index_k_new, p in ipp.index_p) -
            # flow out of zone z
            sum(ipp.trans_topology(l, z) * flow[y, l, d, t] for l in ipp.index_l) +
            # battery discharge
            sum(discharge_E[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) +
            sum(discharge_C[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # battery charge
            sum(charge_E[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) -
            sum(charge_C[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # demand at time t
            sum(customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]) - ipp.eximport_my(y, z, d, t) +
            # total DG generation at time t
            sum(
                customers.rho_DG(h, m, z, d, t) * customers.total_der_capacity_my(cust_year, z, h, m) for
                h in z_to_h_dict[z], m in customers.index_m
            ) * (1 + ipp.loss_dist) -
            # remove aggregated behind-the-meter pv/storage generation/consumption since they're front-of-the-meter now
            sum(
                customers.rho_DG(h, m, z, d, t) * der_aggregator.aggregation_level(dera_year, z) *
                customers.total_pv_stor_capacity_my(cust_year, z, h, m) for h in z_to_h_dict[z], m in (:BTMStorage, :BTMPV)
            ) * (1 + ipp.loss_dist) +
            # green technology subscription at time t
            sum(
                ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                for j in green_developer.index_j, h in z_to_h_dict[z]
            )
        end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_supplydemandbalance[y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t],
        supply_demand_balance(y, z, d, t) == 0
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_gen_max_E[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.rho_E_my(p_star, k, z, d, t) * (
            ipp.x_E_my(p_star, z, k) - sum(
                x_R[Symbol(Int(y_symbol)), k, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_R_cumu(p_star, k, z)
        ) - y_E[y, p_star, k, z, d, t] >= 0
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_other_gen_max_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                k in ipp.index_k_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            ipp.rho_E_my(p, k, z, d, t) * (
                ipp.x_E_my(p, z, k) - sum(
                    ipp.x_R_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_R_cumu(p, k, z)
            ) - y_E[y, p, k, z, d, t] >= 0
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_gen_max_C[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        ipp.rho_C_my(p_star, k, z, d, t) * (
            sum(
                x_C[Symbol(Int(y_symbol)), k, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_C_cumu(p_star, k, z)
        ) - y_C[y, p_star, k, z, d, t] >= 0
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_other_gen_max_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                k in ipp.index_k_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            ipp.rho_C_my(p, k, z, d, t) * (
                sum(
                    ipp.x_C_my(Symbol(Int(y_symbol)), p, k, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_C_cumu(p, k, z)
            ) - y_C[y, p, k, z, d, t] >= 0
        )
    end
    
    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_flow_lower[
            y in model_data.index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        flow[y, l, d, t] - ipp.trans_capacity(l, :min) >= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_flow_upper[
            y in model_data.index_y,
            l in ipp.index_l,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        flow[y, l, d, t] - ipp.trans_capacity(l, :max) <= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_E[y, p, s, z, d, t] == energy_E[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] - discharge_E[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t +
            charge_E[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_E_0[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        energy_E[y, p, s, z, d, t] == ipp.initial_energy_existing_my(y, p, s, z, d) - discharge_E[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) * delta_t +
            charge_E[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_upper_bound_E[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        energy_E[y, p_star, s, z, d, t] <= ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
        )
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_energy_upper_bound_other_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            energy_E[y, p, s, z, d, t] <= ipp.stor_duration_existing(s) * (
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
            )
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_upper_bound_E[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        discharge_E[y, p_star, s, z, d, t] <= ipp.rte_stor_E_my(y, p_star, z, s) * (
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
        )
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_discharge_upper_bound_other_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            discharge_E[y, p, s, z, d, t] <= ipp.rte_stor_E_my(y, p, z, s) * (
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
            )
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_upper_bound_E[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        charge_E[y, p_star, s, z, d, t] <= 
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_upper_bound_other_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            charge_E[y, p, s, z, d, t] <= 
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_energy_upper_bound_E[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        discharge_E[y, p, s, z, d, t] * delta_t <= 
        energy_E[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_energy_upper_bound_E_0[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        discharge_E[y, p, s, z, d, t] * delta_t <= 
        ipp.initial_energy_existing_my(y, p, s, z, d)
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_energy_upper_bound_E[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        charge_E[y, p_star, s, z, d, t] * delta_t <= ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
        ) -
        energy_E[y, p_star, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_energy_upper_bound_other_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t.elements[2:end],
            ],
            charge_E[y, p, s, z, d, t] * delta_t <= ipp.stor_duration_existing(s) * (
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
            ) -
            energy_E[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_energy_upper_bound_E_0[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        charge_E[y, p_star, s, z, d, t] * delta_t <= ipp.stor_duration_existing(s) * (
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
        ) -
        ipp.initial_energy_existing_my(y, p_star, s, z, d)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_energy_upper_bound_other_E_0[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in [model_data.index_t.elements[1]],
            ],
            charge_E[y, p, s, z, d, t] * delta_t <= ipp.stor_duration_existing(s) * (
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
            ) -
            ipp.initial_energy_existing_my(y, p, s, z, d)
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_discharge_upper_bound_E[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements,
        ],
        charge_E[y, p_star, s, z, d, t] + discharge_E[y, p_star, s, z, d, t] / ipp.rte_stor_E_my(y, p_star, z, s) <= 
            ipp.x_stor_E_my(p_star, z, s) - sum(
                x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) - ipp.x_stor_R_cumu(p_star, s, z)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_discharge_upper_bound_other_E[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_existing,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t.elements,
            ],
            charge_E[y, p, s, z, d, t] + discharge_E[y, p, s, z, d, t] / ipp.rte_stor_E_my(y, p, z, s) <= 
                ipp.x_stor_E_my(p, z, s) - sum(
                    ipp.x_stor_R_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) - ipp.x_stor_R_cumu(p, s, z)
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        energy_C[y, p, s, z, d, t] == energy_C[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]] - discharge_C[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t +
            charge_C[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_C_0[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        energy_C[y, p, s, z, d, t] == ipp.initial_energy_new_my(y, p, s, z, d) - discharge_C[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) * delta_t +
            charge_C[y, p, s, z, d, t] * delta_t
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_energy_upper_bound_C[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        energy_C[y, p_star, s, z, d, t] <= ipp.stor_duration_new(s) * (
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
        )
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_energy_upper_bound_other_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            energy_C[y, p, s, z, d, t] <= ipp.stor_duration_new(s) * (
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
            )
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_upper_bound_C[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        discharge_C[y, p_star, s, z, d, t] <= ipp.rte_stor_C_my(y, p_star, z, s) * (
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
        )
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_discharge_upper_bound_other_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            discharge_C[y, p, s, z, d, t] <= ipp.rte_stor_C_my(y, p, z, s) * (
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
            )
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_upper_bound_C[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t,
        ],
        charge_C[y, p_star, s, z, d, t] <= 
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_upper_bound_other_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t,
            ],
            charge_C[y, p, s, z, d, t] <= 
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_energy_upper_bound_C[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        discharge_C[y, p, s, z, d, t] * delta_t <= 
        energy_C[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_discharge_energy_upper_bound_C_0[
            y in model_data.index_y,
            p in ipp.index_p,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        discharge_C[y, p, s, z, d, t] * delta_t <= 
        ipp.initial_energy_new_my(y, p, s, z, d)
    )

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_energy_upper_bound_C[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements[2:end],
        ],
        charge_C[y, p_star, s, z, d, t] * delta_t <= ipp.stor_duration_new(s) * (
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
        ) -
        energy_C[y, p_star, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_energy_upper_bound_other_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t.elements[2:end],
            ],
            charge_C[y, p, s, z, d, t] * delta_t <= ipp.stor_duration_new(s) * (
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
            ) -
            energy_C[y, p, s, z, d, model_data.index_t.elements[findall(x -> x == (model_data.time(t)-delta_t), model_data.time.values)][1]]
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_energy_upper_bound_C_0[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in [model_data.index_t.elements[1]],
        ],
        charge_C[y, p_star, s, z, d, t] * delta_t <= ipp.stor_duration_new(s) * (
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
        ) -
        ipp.initial_energy_new_my(y, p_star, s, z, d)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_energy_upper_bound_other_C_0[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in [model_data.index_t.elements[1]],
            ],
            charge_C[y, p, s, z, d, t] * delta_t <= ipp.stor_duration_new(s) * (
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
            ) -
            ipp.initial_energy_new_my(y, p, s, z, d)
        )
    end

    @constraint(
        WMDER_IPP,
        Eq_primal_feasible_charge_discharge_upper_bound_C[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t.elements,
        ],
        charge_C[y, p_star, s, z, d, t] + discharge_C[y, p_star, s, z, d, t] / ipp.rte_stor_C_my(y, p_star, z, s) <= 
            sum(
                x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                model_data.year(first(model_data.index_y)):model_data.year(y)
            ) + ipp.x_stor_C_cumu(p_star, s, z)
    )
    if length(ipp.index_p) >= 2
        @constraint(
            WMDER_IPP,
            Eq_primal_feasible_charge_discharge_upper_bound_other_C[
                y in model_data.index_y,
                p in filter(x -> x != p_star, ipp.index_p.elements),
                s in ipp.index_stor_new,
                z in model_data.index_z,
                d in model_data.index_d,
                t in model_data.index_t.elements,
            ],
            charge_C[y, p, s, z, d, t] + discharge_C[y, p, s, z, d, t] / ipp.rte_stor_C_my(y, p, z, s) <= 
                sum(
                    ipp.x_stor_C_my(Symbol(Int(y_symbol)), p, s, z) for y_symbol in
                    model_data.year(first(model_data.index_y)):model_data.year(y)
                ) + ipp.x_stor_C_cumu(p, s, z)
        )
    end

    # strong-duality constraints
    if length(ipp.index_p) >= 2
        # @constraint(
        #     WMDER_IPP,
        #     Eq_strong_duality[
        #         y in model_data.index_y
        #     ],
        #     sum(
        #         model_data.omega(t) *
        #         ((ipp.v_E_my(y, p, k, t) - ipp.PTC_existing(k)) * y_E[y, p, k, t]) for
        #         t in model_data.index_t, k in ipp.index_k_existing, p in ipp.index_p
        #     ) + 
        #     sum(
        #         model_data.omega(t) *
        #         ((ipp.v_C_my(y, p, k, t) - ipp.PTC_new_my(y, k)) * y_C[y, p, k, t]) for
        #         t in model_data.index_t, k in ipp.index_k_new, p in ipp.index_p
        #     ) == 
        #     sum(
        #         miu[y, t] * (
        #             sum(
        #                 customers.gamma(h) * customers.d_my(y, h, t) for
        #                 h in model_data.index_h
        #             ) + ipp.eximport_my(y, t) - sum(
        #                 customers.rho_DG(h, m, t) * customers.x_DG_E_my(y, h, m) for
        #                 h in model_data.index_h, m in customers.index_m
        #             ) - sum(
        #                 customers.rho_DG(h, m, t) * sum(
        #                     customers.x_DG_new_my(Symbol(Int(y_symbol)), h, m) for
        #                     y_symbol in
        #                     model_data.year(first(model_data.index_y_fix)):model_data.year[y]
        #                 ) for h in model_data.index_h, m in customers.index_m
        #             ) -
        #             # green technology subscription at time t
        #             sum(
        #                 utility.rho_C_my(j, t) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, h) for y_symbol in
        #                 model_data.year(first(model_data.index_y_fix)):model_data.year(y))
        #                 for j in model_data.index_j, h in model_data.index_h
        #             )
        #         ) for t in model_data.index_t
        #     ) - 
        #     (
        #         sum(
        #             eta[y, p, k, t] *
        #             ipp.rho_E_my(p, k, t) *
        #             (
        #                 ipp.x_E_my(p, k) - ipp.x_R_cumu(p, k)
        #             ) for t in model_data.index_t, k in ipp.index_k_existing, p in ipp.index_p
        #         ) + sum(
        #             lambda[y, p, k, t] *
        #             ipp.rho_C_my(p, k, t) *
        #             ipp.x_C_cumu(p, k) 
        #             for t in model_data.index_t, k in ipp.index_k_new, p in ipp.index_p
        #         )
        #     ) + sum(
        #         eta[y, p, k, t] *
        #         ipp.rho_E_my(p, k, t) *
        #         sum(
        #             ipp.x_R_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
        #             model_data.year(first(model_data.index_y)):model_data.year(y)
        #         ) for t in model_data.index_t, k in ipp.index_k_existing,
        #         p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
        #     ) - sum(
        #         lambda[y, p, k, t] *
        #         ipp.rho_C_my(p, k, t) *
        #         sum(
        #             ipp.x_C_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
        #             model_data.year(first(model_data.index_y)):model_data.year(y)
        #         ) for t in model_data.index_t, k in ipp.index_k_new,
        #         p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
        #     ) + sum(
        #         ipp.rho_E_my(p_star, k, t) *
        #         mce_E_p_star[y, k, t] for t in model_data.index_t, k in ipp.index_k_existing
        #     ) - sum(
        #         ipp.rho_C_my(p_star, k, t) *
        #         mce_C_p_star[y, k, t] for t in model_data.index_t, k in ipp.index_k_new
        #     )
        # )
    else
        @constraint(
            WMDER_IPP,
            Eq_strong_duality[
                y in model_data.index_y
            ],
            sum(
                model_data.omega(d) * delta_t *
                ((ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) * y_E[y, p, k, z, d, t]) for
                d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_existing, p in ipp.index_p
            ) + 
            sum(
                model_data.omega(d) * delta_t *
                ((ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) * y_C[y, p, k, z, d, t]) for
                d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_new, p in ipp.index_p
            ) == 
            sum(
                miu[y, z, d, t] * (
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
                    eta[y, p, k, z, d, t] *
                    ipp.rho_E_my(p, k, z, d, t) * (
                        ipp.x_E_my(p, z, k) - ipp.x_R_cumu(p, k, z)
                    ) for p in ipp.index_p, k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.rho_E_my(p_star, k, z, d, t) * mce_eta_x_R_p_star[y, k, z, d, t] 
                    for k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    lambda[y, p, k, z, d, t] *
                    ipp.rho_C_my(p, k, z, d, t) * ipp.x_C_cumu(p, k, z) 
                    for p in ipp.index_p, k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.rho_C_my(p_star, k, z, d, t) * mce_lambda_x_C_p_star[y, k, z, d, t] 
                    for k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            (
                sum(iota_min[y, l, d, t] * ipp.trans_capacity(l, :min) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t) - 
                sum(iota_max[y, l, d, t] * ipp.trans_capacity(l, :max) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t)
            ) - 
            (
                sum(
                    theta_E_energy[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.stor_duration_existing(s) * mce_theta_E_energy_x_stor_R_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_discharge[y, p, s, z, d, t] *
                    ipp.rte_stor_E_my(y, p, z, s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.rte_stor_E_my(y, p_star, z, s) * mce_theta_E_discharge_x_stor_R_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_charge[y, p, s, z, d, t] *
                    (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    mce_theta_E_charge_x_stor_R_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_E_charge[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    ipp.stor_duration_existing(s) * mce_pi_E_charge_x_stor_R_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_E[y, p, s, z, d, t] *
                    (
                        ipp.x_stor_E_my(p, z, s) - ipp.x_stor_R_cumu(p, s, z)
                    ) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) -
                sum(
                    mce_kappa_E_x_stor_R_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_energy[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.stor_duration_new(s) * mce_theta_C_energy_x_stor_C_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_discharge[y, p, s, z, d, t] *
                    ipp.rte_stor_C_my(y, p, z, s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.rte_stor_C_my(y, p_star, z, s) * mce_theta_C_discharge_x_stor_C_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_charge[y, p, s, z, d, t] * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    mce_theta_C_charge_x_stor_C_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_C_charge[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    ipp.stor_duration_new(s) * mce_pi_C_charge_x_stor_C_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_C[y, p, s, z, d, t] * ipp.x_stor_C_cumu(p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) +
                sum(
                    mce_kappa_C_x_stor_C_p_star[y, s, z, d, t] 
                    for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            sum(psi_E[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) - 
            sum(pi_E_discharge[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(pi_E_charge[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_existing_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d) + 
            sum(psi_C[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) - 
            sum(pi_C_discharge[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) + 
            sum(pi_C_charge[y, p, s, z, d, model_data.index_t.elements[1]] * ipp.initial_energy_new_my(y, p, s, z, d)
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d)    
        )
    end

    # linking constraints on total retirement of p_star at year y
    @constraint(
        WMDER_IPP,
        Eq_cumu_R_mce[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z
        ],
        x_R_mce[y, k, z] == sum(
            x_R[Symbol(Int(y_symbol)), k, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        )
    )
    @constraint(
        WMDER_IPP,
        Eq_stor_cumu_R_mce[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z
        ],
        x_stor_R_mce[y, s, z] == sum(
            x_stor_R[Symbol(Int(y_symbol)), s, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        )
    )

    # linking constraints on total investment of p_star at year y
    @constraint(
        WMDER_IPP,
        Eq_cumu_C_mce[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z
        ],
        x_C_mce[y, k, z] == sum(
            x_C[Symbol(Int(y_symbol)), k, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        )
    )
    @constraint(
        WMDER_IPP,
        Eq_stor_cumu_C_mce[
            y in model_data.index_y,
            k in ipp.index_stor_new,
            z in model_data.index_z
        ],
        x_stor_C_mce[y, k, z] == sum(
            x_stor_C[Symbol(Int(y_symbol)), k, z] for
            y_symbol in model_data.year(first(model_data.index_y)):model_data.year(y)
        )
    )

    # McCormick-envelope relaxation
    # apply constraint_scaling here
    @constraint(
        WMDER_IPP,
        Eq_mce_eta_x_R_p_star_LL[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_eta_x_R_p_star[y, k, z, d, t] / constraint_scaling >= (X_R_cumu_L(y, k, z) * eta[y, p_star, k, z, d, t] + 
        mcbnds.eta_L(y, k, z, d, t) * x_R_mce[y, k, z] - mcbnds.eta_L(y, k, z, d, t) * X_R_cumu_L(y, k, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_eta_x_R_p_star_UU[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_eta_x_R_p_star[y, k, z, d, t] / constraint_scaling >= (- mcbnds.eta_U(y, k, z, d, t) * X_R_cumu_U(y, k, z) +
        mcbnds.eta_U(y, k, z, d, t) * x_R_mce[y, k, z] + eta[y, p_star, k, z, d, t] * X_R_cumu_U(y, k, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_eta_x_R_p_star_LU[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_eta_x_R_p_star[y, k, z, d, t] / constraint_scaling <= (X_R_cumu_U(y, k, z) * eta[y, p_star, k, z, d, t] -
        mcbnds.eta_L(y, k, z, d, t) * X_R_cumu_U(y, k, z) + mcbnds.eta_L(y, k, z, d, t) * x_R_mce[y, k, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_eta_x_R_p_star_UL[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_eta_x_R_p_star[y, k, z, d, t] / constraint_scaling <= (mcbnds.eta_U(y, k, z, d, t) * x_R_mce[y, k, z] -
        mcbnds.eta_U(y, k, z, d, t) * X_R_cumu_L(y, k, z) + X_R_cumu_L(y, k, z) * eta[y, p_star, k, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_lambda_x_C_p_star_LL[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_lambda_x_C_p_star[y, k, z, d, t] / constraint_scaling >= (X_C_cumu_L(y, k, z) * lambda[y, p_star, k, z, d, t] + 
        mcbnds.lambda_L(y, k, z, d, t) * x_C_mce[y, k, z] - mcbnds.lambda_L(y, k, z, d, t) * X_C_cumu_L(y, k, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_lambda_x_C_p_star_UU[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_lambda_x_C_p_star[y, k, z, d, t] / constraint_scaling >= (- mcbnds.lambda_U(y, k, z, d, t) * X_C_cumu_U(y, k, z) +
        mcbnds.lambda_U(y, k, z, d, t) * x_C_mce[y, k, z] + lambda[y, p_star, k, z, d, t] * X_C_cumu_U(y, k, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_lambda_x_C_p_star_LU[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_lambda_x_C_p_star[y, k, z, d, t] / constraint_scaling <= (X_C_cumu_U(y, k, z) * lambda[y, p_star, k, z, d, t] -
        mcbnds.lambda_L(y, k, z, d, t) * X_C_cumu_U(y, k, z) + mcbnds.lambda_L(y, k, z, d, t) * x_C_mce[y, k, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_lambda_x_C_p_star_UL[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_lambda_x_C_p_star[y, k, z, d, t] / constraint_scaling <= (mcbnds.lambda_U(y, k, z, d, t) * x_C_mce[y, k, z] -
        mcbnds.lambda_U(y, k, z, d, t) * X_C_cumu_L(y, k, z) + X_C_cumu_L(y, k, z) * lambda[y, p_star, k, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_energy_x_stor_R_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_energy_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (X_R_stor_cumu_L(y, s, z) * theta_E_energy[y, p_star, s, z, d, t] + 
        mcbnds.theta_E_energy_L(y, s, z, d, t) * x_stor_R_mce[y, s, z] - mcbnds.theta_E_energy_L(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_energy_x_stor_R_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_energy_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_E_energy_U(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) +
        mcbnds.theta_E_energy_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] + theta_E_energy[y, p_star, s, z, d, t] * X_R_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_energy_x_stor_R_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_energy_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (X_R_stor_cumu_U(y, s, z) * theta_E_energy[y, p_star, s, z, d, t] -
        mcbnds.theta_E_energy_L(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) + mcbnds.theta_E_energy_L(y, s, z, d, t) * x_stor_R_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_energy_x_stor_R_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_energy_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_E_energy_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] -
        mcbnds.theta_E_energy_U(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z) + X_R_stor_cumu_L(y, s, z) * theta_E_energy[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_discharge_x_stor_R_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_discharge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (X_R_stor_cumu_L(y, s, z) * theta_E_discharge[y, p_star, s, z, d, t] + 
        mcbnds.theta_E_discharge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z] - mcbnds.theta_E_discharge_L(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_discharge_x_stor_R_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_discharge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_E_discharge_U(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) +
        mcbnds.theta_E_discharge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] + theta_E_discharge[y, p_star, s, z, d, t] * X_R_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_discharge_x_stor_R_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_discharge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (X_R_stor_cumu_U(y, s, z) * theta_E_discharge[y, p_star, s, z, d, t] -
        mcbnds.theta_E_discharge_L(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) + mcbnds.theta_E_discharge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_discharge_x_stor_R_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_discharge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_E_discharge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] -
        mcbnds.theta_E_discharge_U(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z) + X_R_stor_cumu_L(y, s, z) * theta_E_discharge[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_charge_x_stor_R_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (X_R_stor_cumu_L(y, s, z) * theta_E_charge[y, p_star, s, z, d, t] + 
        mcbnds.theta_E_charge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z] - mcbnds.theta_E_charge_L(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_charge_x_stor_R_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_E_charge_U(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) +
        mcbnds.theta_E_charge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] + theta_E_charge[y, p_star, s, z, d, t] * X_R_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_charge_x_stor_R_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (X_R_stor_cumu_U(y, s, z) * theta_E_charge[y, p_star, s, z, d, t] -
        mcbnds.theta_E_charge_L(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) + mcbnds.theta_E_charge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_E_charge_x_stor_R_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_E_charge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] -
        mcbnds.theta_E_charge_U(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z) + X_R_stor_cumu_L(y, s, z) * theta_E_charge[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_pi_E_charge_x_stor_R_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (X_R_stor_cumu_L(y, s, z) * pi_E_charge[y, p_star, s, z, d, t] + 
        mcbnds.pi_E_charge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z] - mcbnds.pi_E_charge_L(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_E_charge_x_stor_R_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.pi_E_charge_U(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) +
        mcbnds.pi_E_charge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] + pi_E_charge[y, p_star, s, z, d, t] * X_R_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_E_charge_x_stor_R_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (X_R_stor_cumu_U(y, s, z) * pi_E_charge[y, p_star, s, z, d, t] -
        mcbnds.pi_E_charge_L(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) + mcbnds.pi_E_charge_L(y, s, z, d, t) * x_stor_R_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_E_charge_x_stor_R_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_E_charge_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.pi_E_charge_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] -
        mcbnds.pi_E_charge_U(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z) + X_R_stor_cumu_L(y, s, z) * pi_E_charge[y, p_star, s, z, d, t]) / constraint_scaling
    )
    
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_E_x_stor_R_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_E_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (X_R_stor_cumu_L(y, s, z) * kappa_E[y, p_star, s, z, d, t] + 
        mcbnds.kappa_E_L(y, s, z, d, t) * x_stor_R_mce[y, s, z] - mcbnds.kappa_E_L(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_E_x_stor_R_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_E_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.kappa_E_U(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) +
        mcbnds.kappa_E_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] + kappa_E[y, p_star, s, z, d, t] * X_R_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_E_x_stor_R_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_E_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (X_R_stor_cumu_U(y, s, z) * kappa_E[y, p_star, s, z, d, t] -
        mcbnds.kappa_E_L(y, s, z, d, t) * X_R_stor_cumu_U(y, s, z) + mcbnds.kappa_E_L(y, s, z, d, t) * x_stor_R_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_E_x_stor_R_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_E_x_stor_R_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.kappa_E_U(y, s, z, d, t) * x_stor_R_mce[y, s, z] -
        mcbnds.kappa_E_U(y, s, z, d, t) * X_R_stor_cumu_L(y, s, z) + X_R_stor_cumu_L(y, s, z) * kappa_E[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_energy_x_stor_C_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_energy_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (X_C_stor_cumu_L(y, s, z) * theta_C_energy[y, p_star, s, z, d, t] + 
        mcbnds.theta_C_energy_L(y, s, z, d, t) * x_stor_C_mce[y, s, z] - mcbnds.theta_C_energy_L(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_energy_x_stor_C_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_energy_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_C_energy_U(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) +
        mcbnds.theta_C_energy_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] + theta_C_energy[y, p_star, s, z, d, t] * X_C_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_energy_x_stor_C_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_energy_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (X_C_stor_cumu_U(y, s, z) * theta_C_energy[y, p_star, s, z, d, t] -
        mcbnds.theta_C_energy_L(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) + mcbnds.theta_C_energy_L(y, s, z, d, t) * x_stor_C_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_energy_x_stor_C_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_energy_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_C_energy_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] -
        mcbnds.theta_C_energy_U(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z) + X_C_stor_cumu_L(y, s, z) * theta_C_energy[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_discharge_x_stor_C_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_discharge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (X_C_stor_cumu_L(y, s, z) * theta_C_discharge[y, p_star, s, z, d, t] + 
        mcbnds.theta_C_discharge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z] - mcbnds.theta_C_discharge_L(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_discharge_x_stor_C_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_discharge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_C_discharge_U(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) +
        mcbnds.theta_C_discharge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] + theta_C_discharge[y, p_star, s, z, d, t] * X_C_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_discharge_x_stor_C_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_discharge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (X_C_stor_cumu_U(y, s, z) * theta_C_discharge[y, p_star, s, z, d, t] -
        mcbnds.theta_C_discharge_L(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) + mcbnds.theta_C_discharge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_discharge_x_stor_C_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_discharge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_C_discharge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] -
        mcbnds.theta_C_discharge_U(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z) + X_C_stor_cumu_L(y, s, z) * theta_C_discharge[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_charge_x_stor_C_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (X_C_stor_cumu_L(y, s, z) * theta_C_charge[y, p_star, s, z, d, t] + 
        mcbnds.theta_C_charge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z] - mcbnds.theta_C_charge_L(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_charge_x_stor_C_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.theta_C_charge_U(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) +
        mcbnds.theta_C_charge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] + theta_C_charge[y, p_star, s, z, d, t] * X_C_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_charge_x_stor_C_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (X_C_stor_cumu_U(y, s, z) * theta_C_charge[y, p_star, s, z, d, t] -
        mcbnds.theta_C_charge_L(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) + mcbnds.theta_C_charge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_theta_C_charge_x_stor_C_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_theta_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.theta_C_charge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] -
        mcbnds.theta_C_charge_U(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z) + X_C_stor_cumu_L(y, s, z) * theta_C_charge[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_pi_C_charge_x_stor_C_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (X_C_stor_cumu_L(y, s, z) * pi_C_charge[y, p_star, s, z, d, t] + 
        mcbnds.pi_C_charge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z] - mcbnds.pi_C_charge_L(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_C_charge_x_stor_C_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.pi_C_charge_U(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) +
        mcbnds.pi_C_charge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] + pi_C_charge[y, p_star, s, z, d, t] * X_C_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_C_charge_x_stor_C_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (X_C_stor_cumu_U(y, s, z) * pi_C_charge[y, p_star, s, z, d, t] -
        mcbnds.pi_C_charge_L(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) + mcbnds.pi_C_charge_L(y, s, z, d, t) * x_stor_C_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_pi_C_charge_x_stor_C_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_pi_C_charge_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.pi_C_charge_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] -
        mcbnds.pi_C_charge_U(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z) + X_C_stor_cumu_L(y, s, z) * pi_C_charge[y, p_star, s, z, d, t]) / constraint_scaling
    )

    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_C_x_stor_C_p_star_LL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_C_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (X_C_stor_cumu_L(y, s, z) * kappa_C[y, p_star, s, z, d, t] + 
        mcbnds.kappa_C_L(y, s, z, d, t) * x_stor_C_mce[y, s, z] - mcbnds.kappa_C_L(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_C_x_stor_C_p_star_UU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_C_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling >= (- mcbnds.kappa_C_U(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) +
        mcbnds.kappa_C_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] + kappa_C[y, p_star, s, z, d, t] * X_C_stor_cumu_U(y, s, z)) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_C_x_stor_C_p_star_LU[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_C_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (X_C_stor_cumu_U(y, s, z) * kappa_C[y, p_star, s, z, d, t] -
        mcbnds.kappa_C_L(y, s, z, d, t) * X_C_stor_cumu_U(y, s, z) + mcbnds.kappa_C_L(y, s, z, d, t) * x_stor_C_mce[y, s, z]) / constraint_scaling
    )
    @constraint(
        WMDER_IPP,
        Eq_mce_kappa_C_x_stor_C_p_star_UL[
            y in model_data.index_y,
            s in ipp.index_stor_new,
            z in model_data.index_z,
            d in model_data.index_d,
            t in model_data.index_t
        ],
        mce_kappa_C_x_stor_C_p_star[y, s, z, d, t] / constraint_scaling <= (mcbnds.kappa_C_U(y, s, z, d, t) * x_stor_C_mce[y, s, z] -
        mcbnds.kappa_C_U(y, s, z, d, t) * X_C_stor_cumu_L(y, s, z) + X_C_stor_cumu_L(y, s, z) * kappa_C[y, p_star, s, z, d, t]) / constraint_scaling
    )

    if length(ipp.index_p) >= 2
        # planning_reserves_cap =
        #     y -> begin
        #         # bulk generation available capacity at time t
        #         sum(
        #             ipp.capacity_credit_E_my(y, k) * (
        #                 ipp.x_E_my(p_star, k) - sum(
        #                     x_R[Symbol(Int(y_symbol)), k] for y_symbol in
        #                     model_data.year(first(model_data.index_y)):model_data.year(y)
        #                 ) - ipp.x_R_cumu(p_star, k)
        #             ) for k in ipp.index_k_existing
        #         ) +
        #         sum(
        #             ipp.capacity_credit_C_my(y, k) * (
        #                 sum(
        #                     x_C[Symbol(Int(y_symbol)), k] for y_symbol in
        #                     model_data.year(first(model_data.index_y)):model_data.year(y)
        #                 ) + ipp.x_C_cumu(p_star, k)
        #             ) for k in ipp.index_k_new
        #         ) +
        #         sum(
        #             ipp.capacity_credit_E_my(y, k) * (
        #                 ipp.x_E_my(p, k) - sum(
        #                     ipp.x_R_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
        #                     model_data.year(first(model_data.index_y)):model_data.year(y)
        #                 ) - ipp.x_R_cumu(p, k)
        #             ) for k in ipp.index_k_existing,
        #             p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
        #         ) +
        #         sum(
        #             ipp.capacity_credit_C_my(y, k) * (
        #                 sum(
        #                     ipp.x_C_my(Symbol(Int(y_symbol)), p, k) for y_symbol in
        #                     model_data.year(first(model_data.index_y)):model_data.year(y)
        #                 ) + ipp.x_C_cumu(p, k)
        #             ) for k in ipp.index_k_new,
        #             p in ipp.index_p(Not(findall(x -> x == p_star, ipp.index_p)))
        #         ) +
        #         # green technology subscription
        #         sum(
        #             ipp.capacity_credit_C_my(y, j) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, h) for y_symbol in
        #             model_data.year(first(model_data.index_y_fix)):model_data.year(y))
        #             for j in model_data.index_j, h in model_data.index_h
        #         ) -
        #         # net_load plus planning reserve
        #         ipp.Reserve_req_my(y)
        #     end
    else
        planning_reserves_cap =
        (y, z) -> begin
            # bulk generation available capacity at time t
            sum(
                ipp.capacity_credit_E_my(y, z, k) * (
                    ipp.x_E_my(p_star, z, k) - sum(
                        x_R[Symbol(Int(y_symbol)), k, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_R_cumu(p_star, k, z)
                ) for k in ipp.index_k_existing
            ) + sum(
                ipp.capacity_credit_C_my(y, z, k) * (
                    sum(
                        x_C[Symbol(Int(y_symbol)), k, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_C_cumu(p_star, k, z)
                ) for k in ipp.index_k_new
            ) +
            sum(
                ipp.capacity_credit_stor_E_my(y, z, s) * (
                    ipp.x_stor_E_my(p_star, z, s) - sum(
                        x_stor_R[Symbol(Int(y_symbol)), s, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) - ipp.x_stor_R_cumu(p_star, s, z)
                ) for s in ipp.index_stor_existing
            ) + sum(
                ipp.capacity_credit_stor_C_my(y, z, s) * (
                    sum(
                        x_stor_C[Symbol(Int(y_symbol)), s, z] for y_symbol in
                        model_data.year(first(model_data.index_y)):model_data.year(y)
                    ) + ipp.x_stor_C_cumu(p_star, s, z)
                ) for s in ipp.index_stor_new
            ) +
            # green technology subscription
            sum(
                ipp.capacity_credit_C_my(y, z, j) * sum(green_developer.green_tech_buildout_my(Symbol(Int(y_symbol)), j, z, h) for y_symbol in
                model_data.year(first(model_data.index_y_fix)):model_data.year(y))
                for j in green_developer.index_j, h in z_to_h_dict[z]
            ) -
            # flow out of zone z
            sum(ipp.trans_topology(l, z) * flow_cap[y, l] for l in ipp.index_l) -
            ipp.eximport_my(y, z, Max_Net_Load_my_dict[y, z][1], Max_Net_Load_my_dict[y, z][2]) - 
            # net_load plus planning reserve
            ipp.Reserve_req_my(y, z)
        end

    end
    @constraint(
        WMDER_IPP,
        Eq_xi_cap[y in model_data.index_y, z in model_data.index_z],
        planning_reserves_cap(y, z) >= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_cap_flow_lower[
            y in model_data.index_y,
            l in ipp.index_l,
        ],
        flow_cap[y, l] - ipp.trans_capacity(l, :min) >= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_cap_flow_upper[
            y in model_data.index_y,
            l in ipp.index_l,
        ],
        flow_cap[y, l] - ipp.trans_capacity(l, :max) <= 0
    )

    # RPS constraint
    index_rps_existing = deepcopy(ipp.index_rps)
    push!(index_rps_existing.elements, Symbol("dera_pv"))

    @constraint(
        WMDER_IPP,
        Eq_rps[y in model_data.index_y],
        (sum(
            model_data.omega(d) * delta_t * y_E[y, p, rps, z, d, t] for
            p in ipp.index_p, rps in index_rps_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ) + 
        sum(
            model_data.omega(d) * delta_t * y_C[y, p, rps, z, d, t] for
            p in ipp.index_p, rps in ipp.index_rps, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ) -
        ipp.RPS(y) *
        sum(model_data.omega(d) * delta_t * ipp.Net_Load_my(y, z, d, t) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t)) / constraint_scaling >=
        0
    )

    @info("MPPDC upper level")
    TimerOutputs.@timeit HEM_TIMER "optimize! MPPDC with transmission and storage" begin
        optimize!(WMDER_IPP)
    end

    return WMDER_IPP
end

