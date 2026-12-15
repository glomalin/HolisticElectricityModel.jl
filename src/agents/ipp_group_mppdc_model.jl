# Model builders for the IPP capacity expansion MPPDC (algorithm MPPDCMERTransStorage):
# the lower-level dispatch problem, its dual, and the upper-level problem with McCormick
# envelopes. The iteration that solves them is in ipp_group_mppdc_solve.jl.
# Each model's builder comes first in its section, followed by its helpers in the order it calls them.

# ---- McCormick terms ----

"""
A bilinear term in the upper-level problem: the product of the dual of a lower-level
constraint and one of `p_star`'s cumulative capacity variables, replaced by a variable and
relaxed with a McCormick envelope. Each term's bounds come from that dual's value in the
lower-level solution (see `get_mccormick_bounds`).

- `name`: the lower-level dual variable as it appears in the upper-level model, and the key of the term's bounds
- `lower_constraint`: the lower-level constraint whose dual it is
- `lower_constraint_first_t`: a separate lower-level constraint for the first time step, or
  `nothing` if `lower_constraint` covers every time step
- `index`: the `IPPGroup` field holding the term's technology set
- `capacity`: the capacity it multiplies: `:x_R` (existing generation, retired), `:x_C` (new
  generation, built), `:x_stor_R` or `:x_stor_C` (the same for storage). The upper-level
  variable is `<capacity>_mce`.
"""
struct McCormickTerm
    name::Symbol
    lower_constraint::Symbol
    lower_constraint_first_t::Union{Symbol, Nothing}
    index::Symbol
    capacity::Symbol
end

"The variable that replaces `term`'s product in the upper-level model."
product_variable_name(term::McCormickTerm) = Symbol("mce_$(term.name)_$(term.capacity)_p_star")

"The name of one of `term`'s four envelope constraints; `corner` is LL, UU, LU or UL."
envelope_constraint_name(term::McCormickTerm, corner) =
    Symbol("Eq_mce_$(term.name)_$(term.capacity)_p_star_$(corner)")

const MCCORMICK_TERMS = (
    McCormickTerm(:eta, :Eq_primal_feasible_gen_max_E_lower, nothing, :index_k_existing, :x_R),
    McCormickTerm(:lambda, :Eq_primal_feasible_gen_max_C_lower, nothing, :index_k_new, :x_C),
    McCormickTerm(:theta_E_energy, :Eq_primal_feasible_energy_upper_bound_E_lower, nothing, :index_stor_existing, :x_stor_R),
    McCormickTerm(:theta_E_discharge, :Eq_primal_feasible_discharge_upper_bound_E_lower, nothing, :index_stor_existing, :x_stor_R),
    McCormickTerm(:theta_E_charge, :Eq_primal_feasible_charge_upper_bound_E_lower, nothing, :index_stor_existing, :x_stor_R),
    McCormickTerm(
        :pi_E_charge, :Eq_primal_feasible_charge_energy_upper_bound_E_lower,
        :Eq_primal_feasible_charge_energy_upper_bound_E_0_lower, :index_stor_existing, :x_stor_R,
    ),
    McCormickTerm(:kappa_E, :Eq_primal_feasible_charge_discharge_upper_bound_E_lower, nothing, :index_stor_existing, :x_stor_R),
    McCormickTerm(:theta_C_energy, :Eq_primal_feasible_energy_upper_bound_C_lower, nothing, :index_stor_new, :x_stor_C),
    McCormickTerm(:theta_C_discharge, :Eq_primal_feasible_discharge_upper_bound_C_lower, nothing, :index_stor_new, :x_stor_C),
    McCormickTerm(:theta_C_charge, :Eq_primal_feasible_charge_upper_bound_C_lower, nothing, :index_stor_new, :x_stor_C),
    McCormickTerm(
        :pi_C_charge, :Eq_primal_feasible_charge_energy_upper_bound_C_lower,
        :Eq_primal_feasible_charge_energy_upper_bound_C_0_lower, :index_stor_new, :x_stor_C,
    ),
    McCormickTerm(:kappa_C, :Eq_primal_feasible_charge_discharge_upper_bound_C_lower, nothing, :index_stor_new, :x_stor_C),
)

"Lower (`L`) and upper (`U`) bounds on a McCormick term's dual, indexed by (y, tech, z, d, t)."
struct DualWindow
    L::ParamArray
    U::ParamArray
end

# ---- Helpers shared by the models ----

"Sum of `param(year, idx...)` over the years of the current window up to and including `y`."
sum_over_window(param, model_data, y, idx...) =
    sum(param(Symbol(Int(yr)), idx...) for yr in model_data.year(first(model_data.index_y)):model_data.year(y))

"Sum of `param(year, idx...)` over the years from the first year of the run up to and including `y`."
sum_since_run_start(param, model_data, y, idx...) =
    sum(param(Symbol(Int(yr)), idx...) for yr in model_data.year(first(model_data.index_y_fix)):model_data.year(y))

"Every IPP but `p_star`, for sums over the other IPPs (pass `init = 0.0`: with one IPP there are none)."
other_ipps(ipp, p_star) = filter(!=(p_star), ipp.index_p.elements)

# IPP p's capacity in year y as the upper level counts it, from the IPP's current plan (x_R_my,
# x_C_my, ...) rather than the upper level's variables: existing capacity less the retirements
# before the window (x_R_cumu) and those planned within it up to y, and new capacity built before
# the window (x_C_cumu) plus that planned within it. p_star's own capacity, as variables, is the
# capacity_E, capacity_C, ... expressions in ipp_cap_upper.
planned_capacity_E(ipp, model_data, y, p, k, z) =
    ipp.x_E_my(p, z, k) - sum_over_window(ipp.x_R_my, model_data, y, p, k, z) - ipp.x_R_cumu(p, k, z)
planned_capacity_C(ipp, model_data, y, p, k, z) =
    sum_over_window(ipp.x_C_my, model_data, y, p, k, z) + ipp.x_C_cumu(p, k, z)
planned_capacity_stor_E(ipp, model_data, y, p, s, z) =
    ipp.x_stor_E_my(p, z, s) - sum_over_window(ipp.x_stor_R_my, model_data, y, p, s, z) - ipp.x_stor_R_cumu(p, s, z)
planned_capacity_stor_C(ipp, model_data, y, p, s, z) =
    sum_over_window(ipp.x_stor_C_my, model_data, y, p, s, z) + ipp.x_stor_C_cumu(p, s, z)

"Green-technology capacity `j` subscribed by customers `h` in zone `z`, built from the run's first year through `y`."
green_subscription_capacity(green_developer, model_data, y, j, z, h) =
    sum_since_run_start(green_developer.green_tech_buildout_my, model_data, y, j, z, h)

# ---- Supply-demand balance slacks ----

"""
A variable that relaxes the supply-demand balance, indexed by (y, z, d, t): lost load or
undelivered exports, which add supply, or the curtailment of an injection the balance otherwise
takes as fixed, which removes it. IPP generation needs none: its dispatch can already go to zero.

- `name`: the variable's name. The dual of its limit is `nu_<name>`.
- `mode`: the models it's in: `"never"`, `"lower_only"` (a lower level that is infeasible
  without it, so there are still duals to set the McCormick bounds; never the upper level, so the
  IPP's decision does without it) or `"always"` (see `MPPDCSettings`).
- `sign`: +1 if it adds supply, -1 if it removes supply.
- `cost`: \$/MWh.
- `limit`: `(y, z, d, t) -> MW` that can be curtailed, or `nothing` for no limit.
"""
struct BalanceSlack
    name::Symbol
    mode::String
    sign::Float64
    cost::Float64
    limit::Union{Nothing, Function}
end

"Whether `slack` is in a model that has the `lower_only` slacks (`with_lower_only`) or doesn't."
in_model(slack::BalanceSlack, with_lower_only::Bool) =
    slack.mode == "always" || (with_lower_only && slack.mode == "lower_only")

"""
A model's balance slacks, from `settings` (`MPPDCSettings`): the `always` ones and, if
`with_lower_only`, the `lower_only` ones. They are built for `years` (as from
`lower_level_years`; only `dera_year` is used here: DG that the DER aggregator dispatches isn't
curtailed). `der_capacity(y, z, h, m)` and
`dg_year(y)` are the level's customer DG capacity, as `add_dispatch_constraints!` takes it,
and the year it's counted in; the two levels count it differently until the Years PR settles
it (see the plan's "Years" note).
"""
function balance_slacks(
    settings, ipp, model_data, customers, der_aggregator, green_developer, years;
    with_lower_only, der_capacity, dg_year,
)
    (; dera_year) = years
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)
    first_year = model_data.year(first(model_data.index_y_fix))
    from_year = settings.dg_curtailable_from_year
    # Customer PV capacity that can be curtailed: all of it, or that adopted from `from_year` on.
    curtailable_pv(y, z, h) =
        isnothing(from_year) || from_year <= first_year ? der_capacity(y, z, h, :BTMPV) :
        sum(
            (customers.x_DG_new_my(Symbol(yr), h, z, :BTMPV) for yr in from_year:model_data.year(dg_year(y)));
            init = 0.0,
        )
    slacks = [
        BalanceSlack(:lost_load, settings.lost_load, 1.0, settings.value_of_lost_load, nothing),
        # eximport_my is net export: exports are its positive part, imports its negative part
        BalanceSlack(
            :curtail_exports, settings.curtail_exports, 1.0, settings.export_curtailment_cost,
            (y, z, d, t) -> max(0.0, ipp.eximport_my(y, z, d, t)),
        ),
        BalanceSlack(
            :curtail_green_tech, settings.curtail_green_tech, -1.0, settings.green_tech_curtailment_cost,
            (y, z, d, t) -> sum(
                ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
                for j in green_developer.index_j, h in z_to_h_dict[z];
                init = 0.0,
            ),
        ),
        BalanceSlack(
            :curtail_imports, settings.curtail_imports, -1.0, settings.import_curtailment_cost,
            (y, z, d, t) -> max(0.0, -ipp.eximport_my(y, z, d, t)),
        ),
        BalanceSlack(
            :curtail_dg, settings.curtail_dg, -1.0, settings.dg_curtailment_cost,
            (y, z, d, t) -> max(
                0.0,
                sum(customers.rho_DG(h, :BTMPV, z, d, t) * curtailable_pv(y, z, h) for h in z_to_h_dict[z]; init = 0.0) *
                (1 - der_aggregator.aggregation_level(dera_year, z)) * (1 + ipp.loss_dist),
            ),
        ),
    ]
    return [s for s in slacks if in_model(s, with_lower_only)]
end

"""
The lower level's balance slacks (see `balance_slacks`), for the lower level and its
hand-written dual, built for `years` (see `lower_level_years`). `with_lower_only` is for a lower
level that is infeasible without the `lower_only` slacks (see `solve_lower_level!`).
"""
lower_level_balance_slacks(
    settings, ipp, model_data, customers, der_aggregator, green_developer, years; with_lower_only,
) =
    balance_slacks(
        settings, ipp, model_data, customers, der_aggregator, green_developer, years;
        with_lower_only, der_capacity = (y, z, h, m) -> customers.total_der_capacity_my_delay_update(y, z, h, m), dg_year = y -> y,
    )

"The upper level's balance slacks (see `balance_slacks`), for the customers' and DER aggregator's current years."
function upper_level_balance_slacks(settings, ipp, model_data, customers, der_aggregator, green_developer)
    cust_year = customers.current_year
    dera_year = der_aggregator.current_year
    return balance_slacks(
        settings, ipp, model_data, customers, der_aggregator, green_developer, (; cust_year, dera_year);
        with_lower_only = false, der_capacity = (y, z, h, m) -> customers.total_der_capacity_my(cust_year, z, h, m), dg_year = y -> cust_year,
    )
end

"""
Add the balance slacks' variables for `years` to `model`, and the limits on curtailment
(`Eq_primal_feasible_<name>_limit<name_suffix>`, `limit - curtailment >= 0`). Returns each
slack's contribution to the supply-demand balance in `(y, z, d, t)`.
"""
function add_balance_slacks!(model, slacks, years, model_data; name_suffix)
    index_z = model_data.index_z
    index_d = model_data.index_d
    index_t = model_data.index_t
    for s in slacks
        model[s.name] = @variable(
            model, [y in years, z in index_z, d in index_d, t in index_t], lower_bound = 0, base_name = string(s.name),
        )
        isnothing(s.limit) && continue
        name = Symbol("Eq_primal_feasible_", s.name, "_limit", name_suffix)
        model[name] = @constraint(
            model,
            [y in years, z in index_z, d in index_d, t in index_t],
            s.limit(y, z, d, t) - model[s.name][y, z, d, t] >= 0,
            base_name = string(name),
        )
    end
    return (y, z, d, t) -> sum(s.sign * model[s.name][y, z, d, t] for s in slacks; init = 0.0)
end

"""
The balance slacks' cost in year `y`, in `model`'s slack variables: the counterpart of the
dispatch cost `omega * delta_t * (v_E - PTC) * y_E` in `lower_primal_objective`.
"""
function balance_slack_cost(model, slacks, model_data, delta_t, y)
    costed = [s for s in slacks if !iszero(s.cost)]
    return @expression(
        model,
        sum(
            model_data.omega(d) * delta_t * s.cost * model[s.name][y, z, d, t]
            for s in costed, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ),
    )
end

"""
Add the duals of the balance slacks' limits (`nu_<name><name_suffix>`) to `model`, and the
slacks' dual-feasibility constraints (`Eq_dual_feasible_<name><name_suffix>`), in the
supply-demand balance's dual `miu`. The upper level (`name_suffix = ""`) and the hand-written
lower-level dual (`"_lower"`) both use this.

Each row is the counterpart of `Eq_dual_feasible_y_E` (`omega * delta_t * (v_E - PTC) - miu +
eta >= 0`): the slack's cost, minus `miu` times its coefficient in the balance (+1 for lost
load, like `y_E`; -1 for curtailment, like the storage charge in `Eq_dual_feasible_charge_E`),
plus its limit's dual.
"""
function add_balance_slack_duals!(model, slacks, years, model_data, delta_t, miu; name_suffix)
    index_z = model_data.index_z
    index_d = model_data.index_d
    index_t = model_data.index_t
    for s in slacks
        nu = nothing
        if !isnothing(s.limit)
            nu_name = Symbol("nu_", s.name, name_suffix)
            nu = model[nu_name] = @variable(
                model, [y in years, z in index_z, d in index_d, t in index_t], lower_bound = 0, base_name = string(nu_name),
            )
        end
        name = Symbol("Eq_dual_feasible_", s.name, name_suffix)
        model[name] = @constraint(
            model,
            [y in years, z in index_z, d in index_d, t in index_t],
            model_data.omega(d) * delta_t * s.cost - s.sign * miu[y, z, d, t] +
            (isnothing(nu) ? 0.0 : nu[y, z, d, t]) >= 0,
            base_name = string(name),
        )
    end
    return
end

"""
The balance slacks' part of the lower level's dual objective in year `y`: minus each limit
times its dual (`nu_<name><name_suffix>`). Each limit `limit - curtailment >= 0` contributes
like the generation limits `available - y_E >= 0`, whose duals `eta` enter the dual
objective as `- eta * available` (see `lower_dual_objective`).
"""
function balance_slack_dual_objective(model, slacks, model_data, y; name_suffix = "")
    limited = [s for s in slacks if !isnothing(s.limit)]
    return @expression(
        model,
        -sum(
            s.limit(y, z, d, t) * model[Symbol("nu_", s.name, name_suffix)][y, z, d, t]
            for s in limited, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        ),
    )
end

# ---- Lower level ----

"""
The years a lower-level model is built for, as a named tuple:

- `index_y`: the `window_length` years starting at `ipp.current_year`. In a window's first
  lower-level solve that is still the previous window's year, so the solve is the previous
  year's problem.
- `cust_year`, `dera_year`: the customers' and DER aggregator's years whose data the model
  uses: their previous years if `index_y` isn't the current window, else their current years.
- `year_shift`: how many years `index_y` is from the current window. The lower level's duals
  are shifted by it to the current years (see `lower_level_duals`).
"""
function lower_level_years(ipp, model_data, window_length, customers, der_aggregator)
    current_year, _ = get_current_year(ipp, model_data)
    index_y = [Symbol(Int(yr)) for yr in current_year:(current_year + window_length - 1)]
    if index_y != model_data.index_y.elements
        cust_year = customers.previous_year
        dera_year = der_aggregator.previous_year
    else
        cust_year = customers.current_year
        dera_year = der_aggregator.current_year
    end
    year_shift = current_year - model_data.year(first(model_data.index_y))
    return (; index_y, cust_year, dera_year, year_shift)
end

"""
The lower level for `years` (see `lower_level_years`), with the balance `slacks` (see
`lower_level_balance_slacks`). Its duals set the bounds of the McCormick-envelope relaxation.
"""
function ipp_cap_lower(
    ipp, ipp_opts, model_data, delta_t, years, slacks,
    customers, der_aggregator, green_developer, solver
)
    MPPDCMER_lower = get_new_jump_model(solver)
    (; index_y, cust_year, dera_year) = years

    # Variables
    @variable(
        MPPDCMER_lower,
        y_E[index_y, ipp.index_p, ipp.index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        y_C[index_y, ipp.index_p, ipp.index_k_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        charge_E[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        discharge_E[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        charge_C[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        discharge_C[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        energy_E[index_y, ipp.index_p, ipp.index_stor_existing, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        energy_C[index_y, ipp.index_p, ipp.index_stor_new, model_data.index_z, model_data.index_d, model_data.index_t] >= 0
    )
    @variable(
        MPPDCMER_lower,
        flow[index_y, ipp.index_l, model_data.index_d, model_data.index_t]
    )

    # Constraints
    vars = (; y_E, y_C, flow, charge_E, discharge_E, energy_E, charge_C, discharge_C, energy_C)
    dispatch_limits = lower_level_dispatch_limits(ipp, model_data)
    MPPDCMER_lower.ext[:balance_slacks] = slacks
    add_dispatch_constraints!(
        MPPDCMER_lower, ipp, model_data, index_y, vars, dispatch_limits,
        (y, z, h, m) -> customers.total_der_capacity_my_delay_update(y, z, h, m), cust_year, dera_year,
        customers, der_aggregator, green_developer, delta_t; name_suffix = "_lower", slacks,
    )

    # Objective Function
    @objective(
        MPPDCMER_lower, Min,
        sum(lower_primal_objective(MPPDCMER_lower, ipp, model_data, delta_t, y_E, y_C, slacks, y) for y in index_y),
    )

    return MPPDCMER_lower
end

"""
The lower level's primal objective in year `y`: the cost of every IPP's dispatch `y_E` and `y_C`,
net of production tax credits, plus the cost of the balance `slacks` (see `BalanceSlack`). The
lower level minimizes it; the upper level's strong-duality constraint and `ipp_calc_duality_gap`
use it with the upper level's copies of `y_E` and `y_C`.
"""
function lower_primal_objective(model, ipp, model_data, delta_t, y_E, y_C, slacks, y)
    return @expression(
        model,
        sum(
            model_data.omega(d) * delta_t *
            ((ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)) * y_E[y, p, k, z, d, t]) for
            d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_existing, p in ipp.index_p
        ) + 
        sum(
            model_data.omega(d) * delta_t *
            ((ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)) * y_C[y, p, k, z, d, t]) for
            d in model_data.index_d, t in model_data.index_t, z in model_data.index_z, k in ipp.index_k_new, p in ipp.index_p
        ) +
        balance_slack_cost(model, slacks, model_data, delta_t, y)
    )
end

# IPP p's capacity in year y as the lower level counts it: existing capacity less every planned
# retirement since the run's first year, and every planned build since then. This differs from
# planned_capacity_* (see the "Years" note in docs/plans/issue-62.md).
lower_capacity_E(ipp, model_data, y, p, k, z) =
    ipp.x_E_my(p, z, k) - sum_since_run_start(ipp.x_R_my, model_data, y, p, k, z)
lower_capacity_C(ipp, model_data, y, p, k, z) = sum_since_run_start(ipp.x_C_my, model_data, y, p, k, z)
lower_capacity_stor_E(ipp, model_data, y, p, s, z) =
    ipp.x_stor_E_my(p, z, s) - sum_since_run_start(ipp.x_stor_R_my, model_data, y, p, s, z)
lower_capacity_stor_C(ipp, model_data, y, p, s, z) = sum_since_run_start(ipp.x_stor_C_my, model_data, y, p, s, z)

"""
The lower level's limits on dispatch, as `add_dispatch_constraints!` takes them: available
generation (capacity times availability, at least 0 to absorb rounding) and storage power
capacity. Also used for the same terms of the hand-written lower-level dual.
"""
lower_level_dispatch_limits(ipp, model_data) = (
    available_gen_E = (y, p, k, z, d, t) -> max(0.0, ipp.rho_E_my(p, k, z, d, t) * (lower_capacity_E(ipp, model_data, y, p, k, z))),
    available_gen_C = (y, p, k, z, d, t) -> ipp.rho_C_my(p, k, z, d, t) * (lower_capacity_C(ipp, model_data, y, p, k, z)),
    stor_capacity_E = (y, p, s, z) -> lower_capacity_stor_E(ipp, model_data, y, p, s, z),
    stor_capacity_C = (y, p, s, z) -> lower_capacity_stor_C(ipp, model_data, y, p, s, z),
)

"""
Add the IPPs' dispatch constraints for `years` to `model`: supply-demand balance, generation and
transmission limits, and storage operation, for every IPP. The lower level (`name_suffix =
"_lower"`) and the upper level's primal feasibility (`name_suffix = ""`) both use this, so the two
copies can't drift apart. They differ only in their inputs:

  - `vars`: the dispatch variables, a NamedTuple with fields `y_E`, `y_C`, `flow`, `charge_E`,
    `discharge_E`, `energy_E`, `charge_C`, `discharge_C`, `energy_C`.
  - `dispatch_limits`: functions giving what limits dispatch. `available_gen_E(y, p, k, z, d, t)`
    and `available_gen_C(y, p, k, z, d, t)` are the most each technology can generate in each
    hour (capacity times availability); `stor_capacity_E(y, p, s, z)` and
    `stor_capacity_C(y, p, s, z)` are the storage power capacities, from which the energy,
    charge and discharge limits follow. In the lower level these are numbers;
    in the upper level they are p_star's capacity expressions and the other IPPs' numbers.
  - `der_capacity(y, z, h, m)`: customers' DG capacity in year `y`.
  - `cust_year`, `dera_year`: the customer and DER aggregator years for the aggregated BTM PV and
    storage.

  - `slacks`: the balance slacks (lost load and curtailment, see `BalanceSlack`) in this model.

Each limit is written `limit - use >= 0`, the sense the McCormick terms' lower-level duals assume.
"""
function add_dispatch_constraints!(
    model, ipp, model_data, years, vars, dispatch_limits, der_capacity, cust_year, dera_year,
    customers, der_aggregator, green_developer, delta_t; name_suffix, slacks = BalanceSlack[],
)
    (; y_E, y_C, flow) = vars
    index_z = model_data.index_z
    index_d = model_data.index_d
    index_t = model_data.index_t
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)
    name(base) = Symbol("Eq_primal_feasible_", base, name_suffix)
    # the time step before t (within a representative day)
    prev_t(t) = index_t.elements[findall(x -> x == (model_data.time(t) - delta_t), model_data.time.values)][1]

    supply_demand_balance =
        (y, z, d, t) -> begin
            # bulk generation at time t
            sum(y_E[y, p, k, z, d, t] for k in ipp.index_k_existing, p in ipp.index_p) +
            sum(y_C[y, p, k, z, d, t] for k in ipp.index_k_new, p in ipp.index_p) -
            # flow out of zone z
            sum(ipp.trans_topology(l, z) * flow[y, l, d, t] for l in ipp.index_l) +
            # battery discharge
            sum(vars.discharge_E[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) +
            sum(vars.discharge_C[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # battery charge
            sum(vars.charge_E[y, p, s, z, d, t] for s in ipp.index_stor_existing, p in ipp.index_p) -
            sum(vars.charge_C[y, p, s, z, d, t] for s in ipp.index_stor_new, p in ipp.index_p) -
            # demand at time t
            sum(customers.gamma(z, h) * customers.d_my(y, h, z, d, t) for h in z_to_h_dict[z]) -
            ipp.eximport_my(y, z, d, t) +
            # total DG generation at time t
            sum(
                customers.rho_DG(h, m, z, d, t) * der_capacity(y, z, h, m) for
                h in z_to_h_dict[z], m in customers.index_m
            ) * (1 + ipp.loss_dist) -
            # remove aggregated behind-the-meter pv/storage generation/consumption since they're
            # front-of-the-meter now. total_pv_stor_capacity_my should also be a delayed update
            # (see der_capacity), but as long as the initial capacity does not change from year to
            # year over the simulation period this is fine.
            sum(
                customers.rho_DG(h, m, z, d, t) * der_aggregator.aggregation_level(dera_year, z) *
                customers.total_pv_stor_capacity_my(cust_year, z, h, m)
                for h in z_to_h_dict[z], m in (:BTMStorage, :BTMPV)
            ) * (1 + ipp.loss_dist) +
            # green technology subscription at time t
            sum(
                ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
                for j in green_developer.index_j, h in z_to_h_dict[z]
            )
        end

    slack_supply = add_balance_slacks!(model, slacks, years, model_data; name_suffix)
    model[name("supplydemandbalance")] = @constraint(
        model,
        [y in years, z in index_z, d in index_d, t in index_t],
        supply_demand_balance(y, z, d, t) + slack_supply(y, z, d, t) == 0,
        base_name = string(name("supplydemandbalance")),
    )
    model[name("gen_max_E")] = @constraint(
        model,
        [y in years, p in ipp.index_p, k in ipp.index_k_existing, z in index_z, d in index_d, t in index_t],
        dispatch_limits.available_gen_E(y, p, k, z, d, t) - y_E[y, p, k, z, d, t] >= 0,
        base_name = string(name("gen_max_E")),
    )
    model[name("gen_max_C")] = @constraint(
        model,
        [y in years, p in ipp.index_p, k in ipp.index_k_new, z in index_z, d in index_d, t in index_t],
        dispatch_limits.available_gen_C(y, p, k, z, d, t) - y_C[y, p, k, z, d, t] >= 0,
        base_name = string(name("gen_max_C")),
    )
    model[name("flow_lower")] = @constraint(
        model,
        [y in years, l in ipp.index_l, d in index_d, t in index_t],
        flow[y, l, d, t] - ipp.trans_capacity(l, :min) >= 0,
        base_name = string(name("flow_lower")),
    )
    model[name("flow_upper")] = @constraint(
        model,
        [y in years, l in ipp.index_l, d in index_d, t in index_t],
        ipp.trans_capacity(l, :max) - flow[y, l, d, t] >= 0,
        base_name = string(name("flow_upper")),
    )

    storage = (
        (
            tag = "E", index_s = ipp.index_stor_existing, duration = ipp.stor_duration_existing,
            rte = ipp.rte_stor_E_my, initial_energy = ipp.initial_energy_existing_my, cap = dispatch_limits.stor_capacity_E,
            charge = vars.charge_E, discharge = vars.discharge_E, energy = vars.energy_E,
        ),
        (
            tag = "C", index_s = ipp.index_stor_new, duration = ipp.stor_duration_new,
            rte = ipp.rte_stor_C_my, initial_energy = ipp.initial_energy_new_my, cap = dispatch_limits.stor_capacity_C,
            charge = vars.charge_C, discharge = vars.discharge_C, energy = vars.energy_C,
        ),
    )
    for st in storage
        (; index_s, duration, rte, initial_energy, cap, charge, discharge, energy) = st
        n(base) = name(replace(base, "#" => st.tag))
        t_after_first = index_t.elements[2:end]
        t_first = [index_t.elements[1]]

        # stored energy balance
        model[n("energy_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_after_first],
            energy[y, p, s, z, d, t] == energy[y, p, s, z, d, prev_t(t)] - discharge[y, p, s, z, d, t] / rte(y, p, z, s) * delta_t +
                charge[y, p, s, z, d, t] * delta_t,
            base_name = string(n("energy_#")),
        )
        model[n("energy_#_0")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_first],
            energy[y, p, s, z, d, t] == initial_energy(y, p, s, z, d) - discharge[y, p, s, z, d, t] / rte(y, p, z, s) * delta_t +
                charge[y, p, s, z, d, t] * delta_t,
            base_name = string(n("energy_#_0")),
        )
        # energy, discharge and charge limits from capacity
        model[n("energy_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in index_t],
            duration(s) * (cap(y, p, s, z)) - energy[y, p, s, z, d, t] >= 0,
            base_name = string(n("energy_upper_bound_#")),
        )
        model[n("discharge_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in index_t],
            rte(y, p, z, s) * (cap(y, p, s, z)) - discharge[y, p, s, z, d, t] >= 0,
            base_name = string(n("discharge_upper_bound_#")),
        )
        model[n("charge_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in index_t],
            cap(y, p, s, z) - charge[y, p, s, z, d, t] >= 0,
            base_name = string(n("charge_upper_bound_#")),
        )
        # discharge limited by the energy stored at the end of the previous time step
        model[n("discharge_energy_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_after_first],
            energy[y, p, s, z, d, prev_t(t)] - discharge[y, p, s, z, d, t] * delta_t >= 0,
            base_name = string(n("discharge_energy_upper_bound_#")),
        )
        model[n("discharge_energy_upper_bound_#_0")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_first],
            initial_energy(y, p, s, z, d) - discharge[y, p, s, z, d, t] * delta_t >= 0,
            base_name = string(n("discharge_energy_upper_bound_#_0")),
        )
        # charge limited by the room left at the end of the previous time step
        model[n("charge_energy_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_after_first],
            duration(s) * (cap(y, p, s, z)) - energy[y, p, s, z, d, prev_t(t)] - charge[y, p, s, z, d, t] * delta_t >= 0,
            base_name = string(n("charge_energy_upper_bound_#")),
        )
        model[n("charge_energy_upper_bound_#_0")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in t_first],
            duration(s) * (cap(y, p, s, z)) - initial_energy(y, p, s, z, d) - charge[y, p, s, z, d, t] * delta_t >= 0,
            base_name = string(n("charge_energy_upper_bound_#_0")),
        )
        # charge and discharge together within power capacity
        model[n("charge_discharge_upper_bound_#")] = @constraint(
            model,
            [y in years, p in ipp.index_p, s in index_s, z in index_z, d in index_d, t in index_t.elements],
            cap(y, p, s, z) - charge[y, p, s, z, d, t] - discharge[y, p, s, z, d, t] / rte(y, p, z, s) >= 0,
            base_name = string(n("charge_discharge_upper_bound_#")),
        )
    end
    return
end

# ---- Lower-level dual ----

"""
The dual of the lower-level problem, written out by hand. It is not part of the MPPDC iteration:
it is solved only with `mppdc.check_lower_dual`, to check that its objective equals the lower
level's (see `check_lower_level_dual`), so it takes the same `years` and `slacks` as that lower
level. That checks the same dual algebra as the upper level's dual-feasibility constraints.
"""
function ipp_cap_lower_dual(
    ipp, ipp_opts, model_data, delta_t, years, slacks,
    customers, der_aggregator, green_developer, solver
)
    MPPDCMER_lower_dual = get_new_jump_model(solver)
    (; index_y, cust_year, dera_year) = years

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

    # the balance slacks' duals and dual-feasibility constraints
    add_balance_slack_duals!(MPPDCMER_lower_dual, slacks, index_y, model_data, delta_t, miu_lower; name_suffix = "_lower")

    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # Objective
    dispatch_limits = lower_level_dispatch_limits(ipp, model_data)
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
                        ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
                        for j in green_developer.index_j, h in z_to_h_dict[z]
                    )
                ) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            ) - 
            (
                sum(
                    eta_lower[y, p, k, z, d, t] *
                    # adding this max to avoid rounding errors
                    dispatch_limits.available_gen_E(y, p, k, z, d, t) for p in ipp.index_p, k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    lambda_lower[y, p, k, z, d, t] *
                    dispatch_limits.available_gen_C(y, p, k, z, d, t) for p in ipp.index_p, k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) + 
            (
                sum(iota_min_lower[y, l, d, t] * ipp.trans_capacity(l, :min) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t) - 
                sum(iota_max_lower[y, l, d, t] * ipp.trans_capacity(l, :max) for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t)
            ) - 
            (
                sum(
                    theta_E_energy_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * dispatch_limits.stor_capacity_E(y, p, s, z) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_discharge_lower[y, p, s, z, d, t] *
                    ipp.rte_stor_E_my(y, p, z, s) * dispatch_limits.stor_capacity_E(y, p, s, z) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_E_charge_lower[y, p, s, z, d, t] *
                    dispatch_limits.stor_capacity_E(y, p, s, z) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_E_charge_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * dispatch_limits.stor_capacity_E(y, p, s, z) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_E_lower[y, p, s, z, d, t] *
                    dispatch_limits.stor_capacity_E(y, p, s, z) for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_energy_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * dispatch_limits.stor_capacity_C(y, p, s, z)
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_discharge_lower[y, p, s, z, d, t] *
                    ipp.rte_stor_C_my(y, p, z, s) * dispatch_limits.stor_capacity_C(y, p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    theta_C_charge_lower[y, p, s, z, d, t] * dispatch_limits.stor_capacity_C(y, p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    pi_C_charge_lower[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * dispatch_limits.stor_capacity_C(y, p, s, z) 
                    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                )
            ) - 
            (
                sum(
                    kappa_C_lower[y, p, s, z, d, t] * dispatch_limits.stor_capacity_C(y, p, s, z) 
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
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) +
            balance_slack_dual_objective(MPPDCMER_lower_dual, slacks, model_data, y; name_suffix = "_lower")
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

    return MPPDCMER_lower_dual
end

# ---- Upper level ----

"""
The upper-level (MPPDC) WMDER_IPP for IPP `p_star`: its capacity decisions, the lower level's primal
and dual constraints with strong duality, McCormick envelopes for the bilinear dual × capacity
terms, and the capacity-market and RPS constraints. `mcbnds` holds the dual windows from the
last lower-level solve, by McCormick term; `slacks` are the balance slacks (see
`upper_level_balance_slacks`).
"""
function ipp_cap_upper(
    mcbnds, slacks, ipp, ipp_opts, p_star, model_data, delta_t,
    regulator, customers, der_aggregator, green_developer;
    max_build=500.0, constraint_scaling = 1.0
)
    cust_year = customers.current_year
    dera_year = der_aggregator.current_year

    WMDER_IPP = get_new_jump_model(ipp_opts.solvers["solve_agent_problem_ipp_mppdc"])

    capacity_bounds = cumulative_capacity_bounds(ipp, p_star, model_data, max_build)
    add_upper_variables!(WMDER_IPP, ipp, p_star, model_data, capacity_bounds)
    set_upper_parameters!(ipp, model_data, regulator, customers, der_aggregator, cust_year, dera_year)
    WMDER_IPP.ext[:balance_slacks] = slacks
    add_retirement_limits!(WMDER_IPP, ipp, model_data)
    add_dual_feasibility!(WMDER_IPP, ipp, model_data, delta_t)
    add_balance_slack_duals!(WMDER_IPP, slacks, model_data.index_y, model_data, delta_t, WMDER_IPP[:miu]; name_suffix = "")
    add_upper_primal_feasibility!(
        WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks,
    )
    add_strong_duality!(WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks)
    add_capacity_linking!(WMDER_IPP, ipp, model_data)
    # McCormick-envelope relaxation
    for term in MCCORMICK_TERMS
        X_L, X_U = capacity_bounds[term.capacity]
        add_mccormick_envelope!(
            WMDER_IPP, term, mcbnds[term.name], X_L, X_U, ipp, p_star, model_data, constraint_scaling,
        )
    end
    add_capacity_market_constraints!(WMDER_IPP, ipp, model_data, green_developer)
    add_rps_constraint!(WMDER_IPP, ipp, model_data, delta_t, constraint_scaling)
    # The objective comes last: it uses the balance slacks and their duals, added above.
    @objective(
        WMDER_IPP, Max,
        upper_objective(WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks),
    )

    return WMDER_IPP
end

"""
Bounds on p_star's cumulative retirements and builds within the window (`x_R_mce`, `x_C_mce`,
`x_stor_R_mce`, `x_stor_C_mce`), as `(lower, upper)` keyed by `McCormickTerm.capacity` (`:x_R`,
`:x_C`, `:x_stor_R`, `:x_stor_C`). They bound those variables and are the capacity corners of the
McCormick envelopes. They are not `ipp.x_*_cumu`, which hold retirements and builds before the window. Lower bounds are 0; retirements are bounded above by
the existing capacity p_star has left at the start of the window, builds by `max_build`.
"""
function cumulative_capacity_bounds(ipp, p_star, model_data, max_build)
    X_R_mce_L = initialize_param("x_R_L", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z)
    X_R_mce_U = initialize_param("x_R_U", deepcopy(model_data.index_y), ipp.index_k_existing, model_data.index_z)
    fill!(X_R_mce_U, NaN)
    X_stor_R_mce_L = initialize_param("x_R_stor_L", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z)
    X_stor_R_mce_U = initialize_param("x_R_stor_U", deepcopy(model_data.index_y), ipp.index_stor_existing, model_data.index_z)
    fill!(X_stor_R_mce_U, NaN)
    # Existing capacity p_star has left at the start of the window. It bounds cumulative
    # retirements within the window (x_R_mce, x_stor_R_mce); Eq_sigma and Eq_sigma_stor enforce
    # the same limit.
    for y in model_data.index_y
        for k in ipp.index_k_existing
            for z in model_data.index_z
                X_R_mce_U(y, k, z, :) .= remaining_existing_capacity(
                    ipp.x_E_my(p_star, z, k), ipp.x_R_cumu(p_star, k, z), p_star, k, z,
                )
            end
        end
    end
    for y in model_data.index_y
        for s in ipp.index_stor_existing
            for z in model_data.index_z
                X_stor_R_mce_U(y, s, z, :) .= remaining_existing_capacity(
                    ipp.x_stor_E_my(p_star, z, s), ipp.x_stor_R_cumu(p_star, s, z), p_star, s, z,
                )
            end
        end
    end

    X_C_mce_L = initialize_param("x_C_L", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z)
    X_C_mce_U = initialize_param("x_C_U", deepcopy(model_data.index_y), ipp.index_k_new, model_data.index_z)
    X_stor_C_mce_L = initialize_param("x_C_stor_L", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z)
    X_stor_C_mce_U = initialize_param("x_C_stor_U", deepcopy(model_data.index_y), ipp.index_stor_new, model_data.index_z)
    for y in model_data.index_y
        for k in ipp.index_k_new
            for z in model_data.index_z
                # need to have constraints in the optimization as well
                # this hard-coded number needs to change
                X_C_mce_U(y, k, z, :) .= max_build
            end
        end
    end
    for y in model_data.index_y
        for s in ipp.index_stor_new
            for z in model_data.index_z
                # need to have constraints in the optimization as well
                # this hard-coded number needs to change
                X_stor_C_mce_U(y, s, z, :) .= max_build
            end
        end
    end

    return Dict(
        :x_R => (X_R_mce_L, X_R_mce_U),
        :x_C => (X_C_mce_L, X_C_mce_U),
        :x_stor_R => (X_stor_R_mce_L, X_stor_R_mce_U),
        :x_stor_C => (X_stor_C_mce_L, X_stor_C_mce_U),
    )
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

"""
The upper level's variables: p_star's retirements and builds (`x_R`, `x_C`, ... and their
cumulative `*_mce` copies), its within-window and capacity expressions, every IPP's dispatch
(`y_E`, `charge_E`, ...), the lower level's duals (`miu`, `eta`, `lambda`, `theta_*`, ...), the
McCormick product variables, and the capacity-market flows.
"""
function add_upper_variables!(WMDER_IPP, ipp, p_star, model_data, capacity_bounds)
    # Positive Variables
    @variable(WMDER_IPP, x_C[model_data.index_y, ipp.index_k_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_R[model_data.index_y, ipp.index_k_existing, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_C[model_data.index_y, ipp.index_stor_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_R[model_data.index_y, ipp.index_stor_existing, model_data.index_z] >= 0)

    # p_star's retirements and builds within the window up to year y. Retirements and builds before
    # the window are the parameters ipp.x_R_cumu, ipp.x_C_cumu, ...
    window_through(y) = model_data.year(first(model_data.index_y)):model_data.year(y)
    @expression(
        WMDER_IPP,
        x_R_in_window[y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z],
        sum(x_R[Symbol(Int(yr)), k, z] for yr in window_through(y))
    )
    @expression(
        WMDER_IPP,
        x_C_in_window[y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z],
        sum(x_C[Symbol(Int(yr)), k, z] for yr in window_through(y))
    )
    @expression(
        WMDER_IPP,
        x_stor_R_in_window[y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z],
        sum(x_stor_R[Symbol(Int(yr)), s, z] for yr in window_through(y))
    )
    @expression(
        WMDER_IPP,
        x_stor_C_in_window[y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z],
        sum(x_stor_C[Symbol(Int(yr)), s, z] for yr in window_through(y))
    )
    # p_star's capacity in year y: existing capacity less retirements before and within the window,
    # and new capacity built before and within the window
    @expression(
        WMDER_IPP,
        capacity_E[y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z],
        ipp.x_E_my(p_star, z, k) - x_R_in_window[y, k, z] - ipp.x_R_cumu(p_star, k, z)
    )
    @expression(
        WMDER_IPP,
        capacity_C[y in model_data.index_y, k in ipp.index_k_new, z in model_data.index_z],
        x_C_in_window[y, k, z] + ipp.x_C_cumu(p_star, k, z)
    )
    @expression(
        WMDER_IPP,
        capacity_stor_E[y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z],
        ipp.x_stor_E_my(p_star, z, s) - x_stor_R_in_window[y, s, z] - ipp.x_stor_R_cumu(p_star, s, z)
    )
    @expression(
        WMDER_IPP,
        capacity_stor_C[y in model_data.index_y, s in ipp.index_stor_new, z in model_data.index_z],
        x_stor_C_in_window[y, s, z] + ipp.x_stor_C_cumu(p_star, s, z)
    )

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
    for term in MCCORMICK_TERMS
        add_mccormick_product_variable!(WMDER_IPP, term, ipp, model_data)
    end

    # Cumulative Retirement of p_star
    @variable(WMDER_IPP, x_R_mce[model_data.index_y, ipp.index_k_existing, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_R_mce[model_data.index_y, ipp.index_stor_existing, model_data.index_z] >= 0)
    # cumulative investment of p_star
    @variable(WMDER_IPP, x_C_mce[model_data.index_y, ipp.index_k_new, model_data.index_z] >= 0)
    @variable(WMDER_IPP, x_stor_C_mce[model_data.index_y, ipp.index_stor_new, model_data.index_z] >= 0)

    # Bounds on p_star's cumulative retirements and builds within the window
    for (cap, index_tech) in (
        (:x_R, ipp.index_k_existing), (:x_stor_R, ipp.index_stor_existing),
        (:x_C, ipp.index_k_new), (:x_stor_C, ipp.index_stor_new),
    )
        x_mce = WMDER_IPP[Symbol(cap, "_mce")]
        L, U = capacity_bounds[cap]
        for y in model_data.index_y, z in model_data.index_z, k in index_tech
            set_lower_bound(x_mce[y, k, z], L(y, k, z))
            set_upper_bound(x_mce[y, k, z], U(y, k, z))
        end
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

    @variable(
        WMDER_IPP,
        flow_cap[model_data.index_y, ipp.index_l]
    )
    return
end

"""
Add the variable that replaces `term`'s product to the upper-level `model`, indexed by
(y, tech, z, d, t).
"""
function add_mccormick_product_variable!(model, term::McCormickTerm, ipp, model_data)
    name = product_variable_name(term)
    model[name] = @variable(
        model,
        [model_data.index_y, getfield(ipp, term.index), model_data.index_z, model_data.index_d, model_data.index_t],
        base_name = string(name),
    )
    return model[name]
end

"""
Set the IPP parameters the upper level reads: present-value factors for O&M (`pvf_onm`), net
load and its peak (`Net_Load_my`, `Max_Net_Load_my`, `Max_Net_Load_my_dict`), the planning
reserve requirement, and the capacity-market demand curve (`Capacity_slope_my`,
`Capacity_intercept_my`).
"""
function set_upper_parameters!(ipp, model_data, regulator, customers, der_aggregator, cust_year, dera_year)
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

    fill!(ipp.Reserve_req_my, NaN)
    for y in model_data.index_y, z in model_data.index_z
        # Reserve_req_my only includes net load (no green developers' buildouts and exogenous export/import)
        # Green developers' buildouts and exogenous export/import are included on the supply-side of capacity markets
        # Since we WMDER_IPP capacity markets as a whole region, no endogenous export/import is considered
        ipp.Reserve_req_my(y, z, :) .= (1.0 + regulator.r(z, y)) * ipp.Max_Net_Load_my(y, z)
    end

    for y in model_data.index_y
        ipp.Capacity_slope_my(y, :) .=
            -ipp.NetCONE(y) / (ipp.DC_length(y) * sum(ipp.Reserve_req_my(y, z) for z in model_data.index_z))
        ipp.Capacity_intercept_my(y, :) .=
            -ipp.Capacity_slope_my(y) * sum(ipp.Reserve_req_my(y, z) for z in model_data.index_z) + ipp.NetCONE(y)
    end

    #####################################################################
    return
end

"""
p_star's objective: capacity-market revenue less fixed costs, plus energy-market profit written
through the lower level's duals (strong duality), over the window's years.
"""
function upper_objective(WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks)
    (;
        y_E, y_C, x_C, x_stor_C, x_R_in_window, x_stor_R_in_window, miu, eta, lambda,
        iota_min, iota_max, theta_E_energy, theta_E_discharge, theta_E_charge, pi_E_charge,
        kappa_E, theta_C_energy, theta_C_discharge, theta_C_charge, pi_C_charge, kappa_C,
    ) = registered(WMDER_IPP)
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    return begin
        sum(
            # capacity revenue
            ipp.pvf_onm(y, p_star) * (
                ucap_p_star(WMDER_IPP, ipp, model_data, y) * (
                    ipp.Capacity_intercept_my(y) + ipp.Capacity_slope_my(y) * ucap_total(WMDER_IPP, ipp, p_star, model_data, green_developer, y)
                )
            ) -
            # fixed costs
            #   fom * (cap exist - cap retiring) for gen type
            ipp.pvf_onm(y, p_star) * sum(
                ipp.fom_E_my(y, p_star, z, k) * (
                    - x_R_in_window[y, k, z]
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
                    - x_stor_R_in_window[y, s, z]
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
            # Linearized profit term. Its dual × capacity sums run over the other IPPs only, with their
            # planned capacities.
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
                        ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
                        for j in green_developer.index_j, h in z_to_h_dict[z]
                    )
                    ) for z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
                ) - sum(
                    eta[y, p, k, z, d, t] *
                    ipp.rho_E_my(p, k, z, d, t) * planned_capacity_E(ipp, model_data, y, p, k, z) for k in ipp.index_k_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - sum(
                    lambda[y, p, k, z, d, t] *
                    ipp.rho_C_my(p, k, z, d, t) * planned_capacity_C(ipp, model_data, y, p, k, z) for k in ipp.index_k_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) + 
                sum(
                    iota_min[y, l, d, t] * ipp.trans_capacity(l, :min)
                    for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t
                ) - 
                sum(
                    iota_max[y, l, d, t] * ipp.trans_capacity(l, :max)
                    for l in ipp.index_l, d in model_data.index_d, t in model_data.index_t
                ) - 
                sum(
                    theta_E_energy[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * planned_capacity_stor_E(ipp, model_data, y, p, s, z) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    theta_E_discharge[y, p, s, z, d, t] *
                    ipp.rte_stor_E_my(y, p, z, s) * planned_capacity_stor_E(ipp, model_data, y, p, s, z) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    theta_E_charge[y, p, s, z, d, t] * planned_capacity_stor_E(ipp, model_data, y, p, s, z) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    pi_E_charge[y, p, s, z, d, t] *
                    ipp.stor_duration_existing(s) * planned_capacity_stor_E(ipp, model_data, y, p, s, z) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) -
                sum(
                    kappa_E[y, p, s, z, d, t] * planned_capacity_stor_E(ipp, model_data, y, p, s, z) for s in ipp.index_stor_existing, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    theta_C_energy[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * planned_capacity_stor_C(ipp, model_data, y, p, s, z) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    theta_C_discharge[y, p, s, z, d, t] *
                    ipp.rte_stor_C_my(y, p, z, s) * planned_capacity_stor_C(ipp, model_data, y, p, s, z) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    theta_C_charge[y, p, s, z, d, t] * planned_capacity_stor_C(ipp, model_data, y, p, s, z) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    pi_C_charge[y, p, s, z, d, t] *
                    ipp.stor_duration_new(s) * planned_capacity_stor_C(ipp, model_data, y, p, s, z) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) - 
                sum(
                    kappa_C[y, p, s, z, d, t] * planned_capacity_stor_C(ipp, model_data, y, p, s, z) for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t,
                    p in other_ipps(ipp, p_star);
                    init = 0.0,
                ) +
                # the balance slacks' limits, like the other IPPs' capacity limits above
                balance_slack_dual_objective(WMDER_IPP, slacks, model_data, y) -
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
                    ) +
                    # the balance slacks' cost, like the dispatch costs above
                    balance_slack_cost(WMDER_IPP, slacks, model_data, delta_t, y)
                )
            )
            for y in model_data.index_y
        )
    end
end

"p_star's unforced capacity (UCAP) in year `y`: its capacities weighted by their capacity credits."
function ucap_p_star(WMDER_IPP, ipp, model_data, y)
    (; capacity_E, capacity_C, capacity_stor_E, capacity_stor_C) = registered(WMDER_IPP)
    return sum(
        ipp.capacity_credit_E_my(y, z, k) * capacity_E[y, k, z] for k in ipp.index_k_existing, z in model_data.index_z
    ) + sum(
        ipp.capacity_credit_C_my(y, z, k) * capacity_C[y, k, z] for k in ipp.index_k_new, z in model_data.index_z
    ) + sum(
        ipp.capacity_credit_stor_E_my(y, z, s) * capacity_stor_E[y, s, z] for s in ipp.index_stor_existing, z in model_data.index_z
    ) + sum(
        ipp.capacity_credit_stor_C_my(y, z, s) * capacity_stor_C[y, s, z] for s in ipp.index_stor_new, z in model_data.index_z
    )
end

"""
Total unforced capacity in year `y` offered to the capacity market: p_star's (`ucap_p_star`),
other IPPs' from their plans, and green-technology subscriptions, less exogenous exports at peak.
"""
function ucap_total(model, ipp, p_star, model_data, green_developer, y)
    return ucap_p_star(model, ipp, model_data, y) +
        sum(
            ipp.capacity_credit_E_my(y, z, k) * planned_capacity_E(ipp, model_data, y, p, k, z)
            for k in ipp.index_k_existing, p in other_ipps(ipp, p_star), z in model_data.index_z;
            init = 0.0,
        ) +
        sum(
            ipp.capacity_credit_C_my(y, z, k) * planned_capacity_C(ipp, model_data, y, p, k, z)
            for k in ipp.index_k_new, p in other_ipps(ipp, p_star), z in model_data.index_z;
            init = 0.0,
        ) +
        sum(
            ipp.capacity_credit_stor_E_my(y, z, s) * planned_capacity_stor_E(ipp, model_data, y, p, s, z)
            for s in ipp.index_stor_existing, p in other_ipps(ipp, p_star), z in model_data.index_z;
            init = 0.0,
        ) +
        sum(
            ipp.capacity_credit_stor_C_my(y, z, s) * planned_capacity_stor_C(ipp, model_data, y, p, s, z)
            for s in ipp.index_stor_new, p in other_ipps(ipp, p_star), z in model_data.index_z;
            init = 0.0,
        ) +
        # green technology subscription
        sum(
            ipp.capacity_credit_C_my(y, z, j) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
            for j in green_developer.index_j, (z, h) in model_data.index_z_h_map
        ) -
        # put exogenous export on the supply-side
        # don't have endogenous export/import because the capacity market clearing here assumes the entire region
        sum(ipp.eximport_my(y, z, ipp.Max_Net_Load_my_dict[y, z][1], ipp.Max_Net_Load_my_dict[y, z][2]) for z in model_data.index_z)
end

"p_star can't retire more existing capacity than it has (`Eq_sigma`, `Eq_sigma_stor`)."
function add_retirement_limits!(WMDER_IPP, ipp, model_data)
    (; capacity_E, capacity_stor_E) = registered(WMDER_IPP)
    @constraint(
        WMDER_IPP,
        Eq_sigma[y in model_data.index_y, k in ipp.index_k_existing, z in model_data.index_z],
        capacity_E[y, k, z] >= 0
    )

    @constraint(
        WMDER_IPP,
        Eq_sigma_stor[y in model_data.index_y, s in ipp.index_stor_existing, z in model_data.index_z],
        capacity_stor_E[y, s, z] >= 0
    )
    return
end

"The lower level's dual-feasibility constraints, in the lower-level duals (`miu`, `eta`, `lambda`, ...)."
function add_dual_feasibility!(WMDER_IPP, ipp, model_data, delta_t)
    (;
        miu, eta, lambda, iota_min, iota_max, psi_E, theta_E_energy, theta_E_discharge,
        theta_E_charge, pi_E_discharge, pi_E_charge, kappa_E, psi_C, theta_C_energy,
        theta_C_discharge, theta_C_charge, pi_C_discharge, pi_C_charge, kappa_C,
    ) = registered(WMDER_IPP)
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
    return
end

"""
The lower level's primal constraints (`add_dispatch_constraints!`), with p_star's capacities as its
capacity expressions and other IPPs' from their plans.
"""
function add_upper_primal_feasibility!(
    WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks,
)
    (;
        y_E, y_C, flow, charge_E, discharge_E, energy_E, charge_C, discharge_C, energy_C,
        capacity_E, capacity_C, capacity_stor_E, capacity_stor_C,
    ) = registered(WMDER_IPP)
    vars = (; y_E, y_C, flow, charge_E, discharge_E, energy_E, charge_C, discharge_C, energy_C)
    dispatch_limits = (
        available_gen_E = (y, p, k, z, d, t) -> ipp.rho_E_my(p, k, z, d, t) *
            (p == p_star ? capacity_E[y, k, z] : planned_capacity_E(ipp, model_data, y, p, k, z)),
        available_gen_C = (y, p, k, z, d, t) -> ipp.rho_C_my(p, k, z, d, t) *
            (p == p_star ? capacity_C[y, k, z] : planned_capacity_C(ipp, model_data, y, p, k, z)),
        stor_capacity_E = (y, p, s, z) ->
            p == p_star ? capacity_stor_E[y, s, z] : planned_capacity_stor_E(ipp, model_data, y, p, s, z),
        stor_capacity_C = (y, p, s, z) ->
            p == p_star ? capacity_stor_C[y, s, z] : planned_capacity_stor_C(ipp, model_data, y, p, s, z),
    )
    add_dispatch_constraints!(
        WMDER_IPP, ipp, model_data, model_data.index_y, vars, dispatch_limits,
        (y, z, h, m) -> customers.total_der_capacity_my(cust_year, z, h, m), cust_year, dera_year,
        customers, der_aggregator, green_developer, delta_t; name_suffix = "", slacks,
    )
    return
end

"""
Strong duality: the lower level's primal objective equals its dual objective, with the bilinear
dual × p_star capacity terms replaced by the McCormick product variables (`mce_*`).
"""
function add_strong_duality!(
    WMDER_IPP, ipp, p_star, model_data, delta_t, customers, der_aggregator, green_developer, cust_year, dera_year, slacks,
)
    (; y_E, y_C) = registered(WMDER_IPP)
    products = relaxed_products(WMDER_IPP)
    # Only one IPP is supported (#77); see git history for the earlier multi-IPP draft.
    @constraint(
        WMDER_IPP,
        Eq_strong_duality[y in model_data.index_y],
        lower_primal_objective(WMDER_IPP, ipp, model_data, delta_t, y_E, y_C, slacks, y) ==
        lower_dual_objective(
            WMDER_IPP, ipp, p_star, model_data, customers, der_aggregator, green_developer,
            cust_year, dera_year, products, slacks, y,
        )
    )
    return
end

"""
The lower level's dual objective in year `y`, as the upper level writes it: in `model`'s dual
variables (`miu`, `eta`, ...), with every IPP's capacity from its plan except `p_star`'s, whose
capacity terms are `p_star_product(term_name, y, tech, z, d, t)`, the product of the term's dual
and p_star's capacity variable, plus the balance `slacks`' part (`balance_slack_dual_objective`). The
strong-duality constraint passes `relaxed_products` (the McCormick variables);
`ipp_calc_duality_gap` passes `exact_products`.
"""
function lower_dual_objective(
    model, ipp, p_star, model_data, customers, der_aggregator, green_developer, cust_year, dera_year,
    p_star_product, slacks, y,
)
    (;
        miu, eta, lambda, iota_min, iota_max, psi_E, theta_E_energy, theta_E_discharge,
        theta_E_charge, pi_E_discharge, pi_E_charge, kappa_E, psi_C, theta_C_energy,
        theta_C_discharge, theta_C_charge, pi_C_discharge, pi_C_charge, kappa_C,
    ) = registered(model)
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)
    return @expression(
        model,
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
                    ipp.rho_C_my(Symbol("ipp1"), j, z, d, t) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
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
                ipp.rho_E_my(p_star, k, z, d, t) * p_star_product(:eta, y, k, z, d, t) 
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
                ipp.rho_C_my(p_star, k, z, d, t) * p_star_product(:lambda, y, k, z, d, t) 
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
                ipp.stor_duration_existing(s) * p_star_product(:theta_E_energy, y, s, z, d, t) 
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
                ipp.rte_stor_E_my(y, p_star, z, s) * p_star_product(:theta_E_discharge, y, s, z, d, t) 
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
                p_star_product(:theta_E_charge, y, s, z, d, t) 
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
                ipp.stor_duration_existing(s) * p_star_product(:pi_E_charge, y, s, z, d, t) 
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
                p_star_product(:kappa_E, y, s, z, d, t) 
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
                ipp.stor_duration_new(s) * p_star_product(:theta_C_energy, y, s, z, d, t) 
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
                ipp.rte_stor_C_my(y, p_star, z, s) * p_star_product(:theta_C_discharge, y, s, z, d, t) 
                for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            )
        ) - 
        (
            sum(
                theta_C_charge[y, p, s, z, d, t] * ipp.x_stor_C_cumu(p, s, z) 
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            ) +
            sum(
                p_star_product(:theta_C_charge, y, s, z, d, t) 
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
                ipp.stor_duration_new(s) * p_star_product(:pi_C_charge, y, s, z, d, t) 
                for s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            )
        ) - 
        (
            sum(
                kappa_C[y, p, s, z, d, t] * ipp.x_stor_C_cumu(p, s, z) 
                for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
            ) +
            sum(
                p_star_product(:kappa_C, y, s, z, d, t) 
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
            for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z, d in model_data.index_d) +
        balance_slack_dual_objective(model, slacks, model_data, y)
    )
end

"Products of a McCormick term's dual and p_star's capacity, as the variables that relax them."
function relaxed_products(model)
    products = Dict(term.name => model[product_variable_name(term)] for term in MCCORMICK_TERMS)
    return (name, y, i, z, d, t) -> products[name][y, i, z, d, t]
end

"Products of a McCormick term's dual and p_star's capacity, as the products themselves."
function exact_products(model, p_star)
    duals = Dict(term.name => model[term.name] for term in MCCORMICK_TERMS)
    capacities = Dict(term.name => model[Symbol(term.capacity, "_mce")] for term in MCCORMICK_TERMS)
    return (name, y, i, z, d, t) -> duals[name][y, p_star, i, z, d, t] * capacities[name][y, i, z]
end

"Link the cumulative `*_mce` variables to p_star's retirements and builds within the window."
function add_capacity_linking!(WMDER_IPP, ipp, model_data)
    (;
        x_R_mce, x_C_mce, x_stor_R_mce, x_stor_C_mce, x_R_in_window, x_C_in_window,
        x_stor_R_in_window, x_stor_C_in_window,
    ) = registered(WMDER_IPP)
    # linking constraints on total retirement of p_star at year y
    @constraint(
        WMDER_IPP,
        Eq_cumu_R_mce[
            y in model_data.index_y,
            k in ipp.index_k_existing,
            z in model_data.index_z
        ],
        x_R_mce[y, k, z] == x_R_in_window[y, k, z]
    )
    @constraint(
        WMDER_IPP,
        Eq_stor_cumu_R_mce[
            y in model_data.index_y,
            s in ipp.index_stor_existing,
            z in model_data.index_z
        ],
        x_stor_R_mce[y, s, z] == x_stor_R_in_window[y, s, z]
    )

    # linking constraints on total investment of p_star at year y
    @constraint(
        WMDER_IPP,
        Eq_cumu_C_mce[
            y in model_data.index_y,
            k in ipp.index_k_new,
            z in model_data.index_z
        ],
        x_C_mce[y, k, z] == x_C_in_window[y, k, z]
    )
    @constraint(
        WMDER_IPP,
        Eq_stor_cumu_C_mce[
            y in model_data.index_y,
            k in ipp.index_stor_new,
            z in model_data.index_z
        ],
        x_stor_C_mce[y, k, z] == x_stor_C_in_window[y, k, z]
    )
    return
end

"""
Add the McCormick envelope of `term` to the upper-level `model`: four constraints that bound
the product variable using the dual's `window` and the capacity's bounds `X_L` and `X_U`.
"""
function add_mccormick_envelope!(
    model, term::McCormickTerm, window::DualWindow, X_L, X_U,
    ipp, p_star, model_data, constraint_scaling,
)
    mce = model[product_variable_name(term)]
    dual_var = model[term.name]
    x = model[Symbol(term.capacity, "_mce")]
    L = window.L
    U = window.U
    index_y = model_data.index_y
    index_s = getfield(ipp, term.index)
    index_z = model_data.index_z
    index_d = model_data.index_d
    index_t = model_data.index_t

    name = envelope_constraint_name(term, "LL")
    model[name] = @constraint(
        model,
        [y in index_y, s in index_s, z in index_z, d in index_d, t in index_t],
        mce[y, s, z, d, t] / constraint_scaling >= (X_L(y, s, z) * dual_var[y, p_star, s, z, d, t] +
        L(y, s, z, d, t) * x[y, s, z] - L(y, s, z, d, t) * X_L(y, s, z)) / constraint_scaling,
        base_name = string(name),
    )
    name = envelope_constraint_name(term, "UU")
    model[name] = @constraint(
        model,
        [y in index_y, s in index_s, z in index_z, d in index_d, t in index_t],
        mce[y, s, z, d, t] / constraint_scaling >= (- U(y, s, z, d, t) * X_U(y, s, z) +
        U(y, s, z, d, t) * x[y, s, z] + dual_var[y, p_star, s, z, d, t] * X_U(y, s, z)) / constraint_scaling,
        base_name = string(name),
    )
    name = envelope_constraint_name(term, "LU")
    model[name] = @constraint(
        model,
        [y in index_y, s in index_s, z in index_z, d in index_d, t in index_t],
        mce[y, s, z, d, t] / constraint_scaling <= (X_U(y, s, z) * dual_var[y, p_star, s, z, d, t] -
        L(y, s, z, d, t) * X_U(y, s, z) + L(y, s, z, d, t) * x[y, s, z]) / constraint_scaling,
        base_name = string(name),
    )
    name = envelope_constraint_name(term, "UL")
    model[name] = @constraint(
        model,
        [y in index_y, s in index_s, z in index_z, d in index_d, t in index_t],
        mce[y, s, z, d, t] / constraint_scaling <= (U(y, s, z, d, t) * x[y, s, z] -
        U(y, s, z, d, t) * X_L(y, s, z) + X_L(y, s, z) * dual_var[y, p_star, s, z, d, t]) / constraint_scaling,
        base_name = string(name),
    )
    return
end

"""
The capacity market: in each zone, unforced capacity plus net capacity imports (`flow_cap`)
covers net load plus the planning reserve (`Eq_xi_cap`), within transmission limits.
"""
function add_capacity_market_constraints!(WMDER_IPP, ipp, model_data, green_developer)
    (; capacity_E, capacity_C, capacity_stor_E, capacity_stor_C, flow_cap) = registered(WMDER_IPP)
    z_to_h_dict = get_one_to_many_dict(model_data.index_z_h_map, :index_z)

    # Only one IPP is supported (#77); see git history for the earlier multi-IPP draft.
    planning_reserves_cap =
    (y, z) -> begin
        # bulk generation available capacity at time t
        sum(
            ipp.capacity_credit_E_my(y, z, k) * capacity_E[y, k, z] for k in ipp.index_k_existing
        ) + sum(
            ipp.capacity_credit_C_my(y, z, k) * capacity_C[y, k, z] for k in ipp.index_k_new
        ) +
        sum(
            ipp.capacity_credit_stor_E_my(y, z, s) * capacity_stor_E[y, s, z] for s in ipp.index_stor_existing
        ) + sum(
            ipp.capacity_credit_stor_C_my(y, z, s) * capacity_stor_C[y, s, z] for s in ipp.index_stor_new
        ) +
        # green technology subscription
        sum(
            ipp.capacity_credit_C_my(y, z, j) * green_subscription_capacity(green_developer, model_data, y, j, z, h)
            for j in green_developer.index_j, h in z_to_h_dict[z]
        ) -
        # flow out of zone z
        sum(ipp.trans_topology(l, z) * flow_cap[y, l] for l in ipp.index_l) -
        ipp.eximport_my(y, z, ipp.Max_Net_Load_my_dict[y, z][1], ipp.Max_Net_Load_my_dict[y, z][2]) - 
        # net_load plus planning reserve
        ipp.Reserve_req_my(y, z)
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
    return
end

"The renewable portfolio standard: RPS generation covers the required share of net load."
function add_rps_constraint!(WMDER_IPP, ipp, model_data, delta_t, constraint_scaling)
    (; y_E, y_C) = registered(WMDER_IPP)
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
    return
end
