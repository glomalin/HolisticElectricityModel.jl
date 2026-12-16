# Bounds on the upper level's prices and duals (algorithm MPPDCMERTransStorage), from a solved
# lower level. Each hour's price gets its own range; the bounds on the other duals follow from it.
# mccormick_bounds comes first; its helpers follow in the order it calls them.

"Prices nearer zero than this (\$/MWh) get the same margin as this price, so the margin isn't near zero too."
const PRICE_MARGIN_FLOOR = 10.0

"The `supply_curve` rule's margin around the costs at the ends of its range, or the bound size if that's smaller."
const SUPPLY_CURVE_MARGIN = 0.1

"""
The bounds on the upper level's duals for `p_star`, around the solved lower level `lower`. `size` is how
wide they are, as a fraction:

- `rule = "price"`: each hour's price can change by `size` times itself.
- `rule = "supply_curve"`: each hour's price can go as far as the supply curve allows if supply
  changes by `size` times its output (see `supply_curve_range`), plus a margin of at most
  `SUPPLY_CURVE_MARGIN`. This covers the price's jump to the next unit's cost.

With either rule, prices stay between the lowest and highest that units' costs and the `always` balance
slacks can set (see `price_limits`), plus the margin. A price outside them came from a `lower_only` slack:
a shortage price can fall to the cost of the costliest unit running, and a surplus price can rise to the
cost of the cheapest unit with spare output.

A generator's dual is its margin, the price less its variable cost, or 0 if that's negative: its bounds
are the margins at the ends of the price range. The storage duals are sums and differences of the
day's prices, so they can change by as much as those.
"""
function mccormick_bounds(lower, ipp, p_star, model_data, delta_t; rule, size)
    index_y, index_z, index_d, index_t = model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t
    prices = lower_level_prices(lower, model_data, delta_t)
    ranges = price_ranges(lower, prices, ipp, model_data; rule, size)
    used_fallback = used_fallback_slacks(lower)

    windows = Dict{Symbol, DualWindow}()
    for term in MCCORMICK_TERMS
        duals = lower_level_duals(lower, term, ipp, p_star, model_data)
        L = mccormick_param("$(term.name)_L", term, ipp, model_data)
        U = mccormick_param("$(term.name)_U", term, ipp, model_data)
        for y in index_y, z in index_z, d in index_d
            hours = model_data.omega(d) * delta_t
            if term.name in (:eta, :lambda)
                cost = term.name == :eta ? variable_cost_E : variable_cost_C
                for k in getfield(ipp, term.index), t in index_t
                    c = cost(ipp, y, p_star, k, z, d, t)
                    L(y, k, z, d, t, :) .= max(0.0, ranges.L(y, z, d, t) - c) * hours
                    U(y, k, z, d, t, :) .= max(0.0, ranges.U(y, z, d, t) - c) * hours
                end
                continue
            end
            # the duals of limits on stored energy are per MWh, the others per MW
            scale = is_energy_dual(term) ? model_data.omega(d) : hours
            change = scale * maximum(
                let p = clamp(prices[y, z, d, t], ranges.L(y, z, d, t), ranges.U(y, z, d, t))
                    max(ranges.U(y, z, d, t) - p, p - ranges.L(y, z, d, t))
                end for t in index_t
            )
            spread = scale * (
                maximum(ranges.U(y, z, d, t) for t in index_t) -
                min(0.0, minimum(ranges.L(y, z, d, t) for t in index_t))
            )
            for s in getfield(ipp, term.index), t in index_t
                dual_value = duals(y, s, z, d, t)
                # duals that come from shortage prices say nothing about the dual without the shortage
                low = used_fallback ? 0.0 : max(0.0, dual_value - change)
                L(y, s, z, d, t, :) .= low
                # each dual is paid for by the day's price spread, after losses
                U(y, s, z, d, t, :) .= max(low, min(dual_value + 2 * change, 1.2 * spread))
            end
        end
        windows[term.name] = DualWindow(L, U)
    end
    return DualBounds(windows, ranges)
end

is_energy_dual(term::McCormickTerm) = term.name in (:theta_E_energy, :theta_C_energy, :pi_E_charge, :pi_C_charge)

"Variable cost (\$/MWh) of existing generation, less its production tax credit."
variable_cost_E(ipp, y, p, k, z, d, t) = ipp.v_E_my(y, p, k, z, d, t) - ipp.PTC_existing(k)
"Variable cost (\$/MWh) of new generation, less its production tax credit."
variable_cost_C(ipp, y, p, k, z, d, t) = ipp.v_C_my(y, p, k, z, d, t) - ipp.PTC_new_my(y, k)

"Each zone's price (\$/MWh) in the solved lower level, by (y, z, d, t)."
function lower_level_prices(lower, model_data, delta_t)
    balance = lower[:Eq_primal_feasible_supplydemandbalance_lower]
    return Dict(
        (y, z, d, t) => dual(balance[y, z, d, t]) / (model_data.omega(d) * delta_t)
        for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
    )
end

"The absolute values of `term`'s duals for `p_star` in the solved lower-level model."
function lower_level_duals(lower, term::McCormickTerm, ipp, p_star, model_data)
    duals = mccormick_param("$(term.name)_param", term, ipp, model_data)
    fill!(duals, NaN)
    first_t = first(model_data.index_t.elements)
    for y in model_data.index_y, s in getfield(ipp, term.index), z in model_data.index_z, d in model_data.index_d, t in model_data.index_t
        con = if !isnothing(term.lower_constraint_first_t) && t == first_t
            term.lower_constraint_first_t
        else
            term.lower_constraint
        end
        duals(y, s, z, d, t, :) .= abs(dual.(lower[con][y, p_star, s, z, d, t]))
    end
    return duals
end

"An empty parameter for one McCormick term, indexed by (y, tech, z, d, t) for the current years."
function mccormick_param(name, term::McCormickTerm, ipp, model_data)
    return initialize_param(
        name, deepcopy(model_data.index_y), getfield(ipp, term.index),
        model_data.index_z, model_data.index_d, model_data.index_t,
    )
end

"""
The price range of each zone and hour, as a `DualWindow` in \$/MWh, with `rule` and `size` as in
`mccormick_bounds`. Zones with the same price share a supply curve, since their units compete.
"""
function price_ranges(lower, prices, ipp, model_data; rule, size)
    empty_range(name) = initialize_param(
        name, deepcopy(model_data.index_y), model_data.index_z, model_data.index_d, model_data.index_t,
    )
    L, U = empty_range("price_L"), empty_range("price_U")
    margin = rule == "price" ? size : min(size, SUPPLY_CURVE_MARGIN)
    widen(price) = margin * max(abs(price), PRICE_MARGIN_FLOOR)
    for y in model_data.index_y
        units = Dict(z => zone_units(ipp, model_data, y, z) for z in model_data.index_z)
        floor, cap = price_limits(lower, units, model_data)
        # storage can set a price above the cost of what charged it, by its losses
        shortage_price = cap / lowest_round_trip_efficiency(ipp, y, model_data)
        for d in model_data.index_d
            output = Dict(
                (u.p, u.k, z, t) => value(lower[u.output][y, u.p, u.k, z, d, t])
                for z in model_data.index_z for u in units[z] for t in model_data.index_t
            )
            mean_output(z) =
                sum(output[u.p, u.k, z, t] for u in units[z], t in model_data.index_t) / length(model_data.index_t)
            for t in model_data.index_t, z in model_data.index_z
                price = prices[y, z, d, t]
                area = [zz for zz in model_data.index_z if abs(prices[y, zz, d, t] - price) < 1e-4]
                curve = [
                    let used = output[u.p, u.k, zz, t]
                        (cost = u.cost(d, t), used = used, spare = u.available(d, t) - used)
                    end for zz in area for u in units[zz]
                ]
                low, high = if rule == "price"
                    price > shortage_price ? (costliest_used(curve, cap), cap) :
                    price < floor ? (floor, cheapest_spare(curve, floor)) : (price, price)
                else
                    # in an hour with little output, change supply by a share of the day's mean
                    change = size * max(sum(u.used for u in curve), sum(mean_output, area))
                    supply_curve_range(curve, price, change, floor, cap)
                end
                # the limits don't cut off a price that storage sets
                high = min(high, price > shortage_price ? cap : max(price, cap))
                low = min(max(low, floor), high)
                L(y, z, d, t, :) .= low - widen(low)
                U(y, z, d, t, :) .= high + widen(high)
            end
        end
    end
    return DualWindow(L, U)
end

"""
Every IPP's generating units in zone `z` and year `y`: their `cost` (\$/MWh) and the output `available`
(MW) in hour (`d`, `t`) with the IPPs' current plans, the lower-level variable with their `output`, and
whether they `can_run` this year (the existing ones may all have been retired).
"""
function zone_units(ipp, model_data, y, z)
    existing = [
        let capacity = planned_capacity_E(ipp, model_data, y, p, k, z)
            (;
                p, k, z, output = :y_E, can_run = ipp.x_E_my(p, z, k) - ipp.x_R_cumu(p, k, z) > REMAINING_CAPACITY_TOL,
                cost = (d, t) -> variable_cost_E(ipp, y, p, k, z, d, t),
                available = (d, t) -> ipp.rho_E_my(p, k, z, d, t) * capacity,
            )
        end for p in ipp.index_p for k in ipp.index_k_existing
    ]
    new = [
        let capacity = planned_capacity_C(ipp, model_data, y, p, k, z)
            (;
                p, k, z, output = :y_C, can_run = true,
                cost = (d, t) -> variable_cost_C(ipp, y, p, k, z, d, t),
                available = (d, t) -> ipp.rho_C_my(p, k, z, d, t) * capacity,
            )
        end for p in ipp.index_p for k in ipp.index_k_new
    ]
    return vcat(existing, new)
end

"""
The lowest and highest prices (\$/MWh) that the `units` (by zone) and the `always` balance slacks can set:
the lowest and highest variable cost, less than which a curtailment slack can set a price, and more than
which lost load or undelivered exports can.
"""
function price_limits(lower, units, model_data)
    costs = [
        u.cost(d, t) for us in values(units) for u in us if u.can_run
        for d in model_data.index_d for t in model_data.index_t
    ]
    # a slack that adds supply sets a price of its cost, and one that removes it, of minus its cost
    slack_prices = [s.sign * s.cost for s in lower.ext[:balance_slacks] if s.mode == "always"]
    return extrema(vcat(costs, slack_prices))
end

"The lowest round-trip efficiency of any storage in year `y` (1 if there is none)."
function lowest_round_trip_efficiency(ipp, y, model_data)
    return minimum(
        Iterators.flatten((
            (ipp.rte_stor_E_my(y, p, z, s) for p in ipp.index_p, z in model_data.index_z, s in ipp.index_stor_existing),
            (ipp.rte_stor_C_my(y, p, z, s) for p in ipp.index_p, z in model_data.index_z, s in ipp.index_stor_new),
        ));
        init = 1.0,
    )
end

"Output or spare capacity below this (MW) is rounding error."
const UNIT_OUTPUT_TOL = 1e-6

"The cost of the costliest unit running in `curve`, or `if_none`."
function costliest_used(curve, if_none)
    costs = [u.cost for u in curve if u.used > UNIT_OUTPUT_TOL]
    return isempty(costs) ? if_none : maximum(costs)
end

"The cost of the cheapest unit in `curve` that could run more, or `if_none`."
function cheapest_spare(curve, if_none)
    costs = [u.cost for u in curve if u.spare > UNIT_OUTPUT_TOL]
    return isempty(costs) ? if_none : minimum(costs)
end

"""
How far `price` can move if supply changes by `change` MW, as `(low, high)`. `curve` has each unit's `cost`,
output in use (`used`) and `spare` output.

- Retiring `change` MW calls on the cheapest spare units: the price can rise to the cost of the last one
  needed, or to `cap` if they run out.
- Building `change` MW that runs first displaces the costliest units in use: the price can fall to the cost of the
  last one displaced, or to `floor` if they run out.
"""
function supply_curve_range(curve, price, change, floor, cap)
    high = price
    left = change
    for u in sort(curve; by = u -> u.cost)
        u.spare > UNIT_OUTPUT_TOL || continue
        high = max(high, u.cost)
        left -= u.spare
        left <= 0 && break
    end
    left > 0 && (high = max(high, cap))
    low = price
    left = change
    for u in sort(curve; by = u -> -u.cost)
        u.used > UNIT_OUTPUT_TOL || continue
        low = min(low, u.cost)
        left -= u.used
        left <= 0 && break
    end
    left > 0 && (low = min(low, floor))
    return low, high
end
