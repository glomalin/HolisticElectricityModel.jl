# Bounds for the upper level's McCormick envelopes (algorithm MPPDCMERTransStorage): on the prices and
# the other lower-level duals, and on p_star's capacity. The envelopes are built in ipp_group_mppdc_model.jl.
#
# mccormick_bounds sets the bounds on the duals, from a solved lower level:
# 1. Take each hour's price, and the storage duals, from the lower level (lower_level_duals), or from another
#    optimal solution of its dual (lowest_profit_duals, in ipp_group_mppdc_solve.jl).
# 2. Set how far each price can move, as a range (price_ranges).
# 3. From those ranges, set the bounds on the duals of the limits on generation (generator_window) and
#    storage (storage_window).
#
# cumulative_capacity_bounds sets the bounds on capacity, and hold_capacity_bounds! narrows them to one plan.
# In each section, the main function comes first and its helpers follow in the order it calls them.

# ---- Bounds on the duals ----

"""
Bounds on the upper level's prices and duals for `p_star`, as a [`DualBounds`](@ref), around the solved
lower level `lower`. Its duals aren't always unique: `duals` are the ones to center the bounds on, by default
those its solver returned. `size` is a fraction that sets how wide they are. What it's a fraction of depends
on `rule`:

- `"price"`: the price. Each hour's price can move by `size` times itself.
- `"supply_curve"`: the supply. Each hour's price can move as far as it would if `size` times the hour's
  output were retired or built.

See `price_ranges` for the details of both, and for prices set by lost load or curtailment.
"""
function mccormick_bounds(
    lower, ipp, p_star, model_data, delta_t;
    rule, size, duals = lower_level_duals(lower, ipp, p_star, model_data, delta_t),
)
    ranges = price_ranges(lower, duals.prices, ipp, model_data; rule, size)
    windows = Dict(
        term.name => if is_storage_dual(term)
            storage_window(term, lower, duals, ranges, ipp, model_data, delta_t)
        else
            generator_window(term, ranges, ipp, p_star, model_data, delta_t)
        end for term in MCCORMICK_TERMS
    )
    return DualBounds(windows, ranges)
end

"Prices nearer zero than this (\$/MWh) get the same margin as this price, so the margin isn't near zero too."
const PRICE_MARGIN_FLOOR = 10.0

"The `supply_curve` rule's margin around the costs at the ends of its range, or the bound size if that's smaller."
const SUPPLY_CURVE_MARGIN = 0.1

"Zones whose prices differ by less than this (\$/MWh) have the same price."
const SAME_PRICE_TOL = 1e-4

"""
The range each zone's price can move in, in each hour, as a `DualWindow` in \$/MWh indexed by (y, z, d, t).

`rule` and `size` set how far the price can move:
- `"price"`: by `size` times itself.
- `"supply_curve"`: as far as the supply curve takes it if supply changes by `size` times the hour's output
  (see `supply_curve_range`), plus a margin of `size` or `SUPPLY_CURVE_MARGIN`, whichever is smaller.
  This covers the price's jump to the next unit's cost.

A range always includes the hour's price, except when that price comes from a shortage or surplus: one that no
unit, storage or `always` balance slack can set (see `starting_price`). Only a `lower_only` slack sets such a price,
or capacity that only just meets load, where any higher price is also optimal. The upper level doesn't have the
`lower_only` slacks, so it has to be able to leave that price behind. With either rule, its range starts from the
nearest price that can be set instead:
- a shortage price can fall as far as the cost of the costliest unit running, or further by the `supply_curve` rule;
- a surplus price can rise as far as the cost of the cheapest unit with spare output, or further by that rule.

They are told by the price, not by which hours use a slack, because storage and transmission carry a shortage
price to hours and zones that use none.
"""
function price_ranges(lower, prices, ipp, model_data; rule, size)
    empty_range(name) = initialize_param(
        name, deepcopy(model_data.index_y), model_data.index_z, model_data.index_d, model_data.index_t,
    )
    L, U = empty_range("price_L"), empty_range("price_U")
    # For the "price" rule, the margin is the whole range; for "supply_curve", it's added to the range from the curve.
    margin = rule == "price" ? size : min(size, SUPPLY_CURVE_MARGIN)
    widen(price) = margin * max(abs(price), PRICE_MARGIN_FLOOR)
    for y in model_data.index_y
        units = Dict(z => zone_units(ipp, model_data, y, z) for z in model_data.index_z)
        floor, cap = price_limits(lower, units, model_data)
        rte = lowest_round_trip_efficiency(ipp, y, model_data)
        for d in model_data.index_d
            curves = Dict(
                (z, t) => supply_curve(lower, units[z], d, t) for z in model_data.index_z, t in model_data.index_t
            )
            hourly_output(zones, t) = sum(u.used for z in zones for u in curves[z, t])
            for t in model_data.index_t, z in model_data.index_z
                price = prices[y, z, d, t]
                # Zones with the same price act as one market, so their units share a supply curve.
                market = [zz for zz in model_data.index_z if abs(prices[y, zz, d, t] - price) < SAME_PRICE_TOL]
                curve = reduce(vcat, curves[zz, t] for zz in market)
                start = starting_price(price, floor, cap, rte)

                low, high = if rule == "supply_curve"
                    # in an hour with little output, change supply by a share of the day's mean
                    mean_output = sum(hourly_output(market, tt) for tt in model_data.index_t) / length(model_data.index_t)
                    change = size * max(hourly_output(market, t), mean_output)
                    supply_curve_range(curve, start, change, floor, cap)
                elseif start != price # a shortage or surplus price: from its limit to what a unit can set
                    min(start, costliest_used(curve, start)), max(start, cheapest_spare(curve, start))
                else
                    price, price # the margin below is the whole range
                end
                # these can be negative: floor is, with production tax credits or a cost of curtailment
                L(y, z, d, t, :) .= low - widen(low)
                U(y, z, d, t, :) .= high + widen(high)
            end
        end
    end
    return DualWindow(L, U)
end

"""
Every IPP's generating units in zone `z` and year `y`, with the IPPs' current plans. Returns a vector with a
named tuple for each unit:

- `output`: a function of `(lower, d, t)`, its output (MW) in the solved lower level
- `can_run`: whether it has any capacity this year (existing units may all have been retired)
- `cost`: a function of `(d, t)`, its variable cost (\$/MWh)
- `available`: a function of `(d, t)`, the most it can generate (MW)
"""
function zone_units(ipp, model_data, y, z)
    existing = [
        let capacity = planned_capacity_E(ipp, model_data, y, p, k, z)
            (;
                output = (lower, d, t) -> value(lower[:y_E][y, p, k, z, d, t]),
                can_run = ipp.x_E_my(p, z, k) - ipp.x_R_cumu(p, k, z) > REMAINING_CAPACITY_TOL,
                cost = (d, t) -> variable_cost_E(ipp, y, p, k, z, d, t),
                available = (d, t) -> ipp.rho_E_my(p, k, z, d, t) * capacity,
            )
        end for p in ipp.index_p for k in ipp.index_k_existing
    ]
    new = [
        let capacity = planned_capacity_C(ipp, model_data, y, p, k, z)
            (;
                output = (lower, d, t) -> value(lower[:y_C][y, p, k, z, d, t]),
                can_run = true,
                cost = (d, t) -> variable_cost_C(ipp, y, p, k, z, d, t),
                available = (d, t) -> ipp.rho_C_my(p, k, z, d, t) * capacity,
            )
        end for p in ipp.index_p for k in ipp.index_k_new
    ]
    return vcat(existing, new)
end

"""
The supply curve of `units` (see `zone_units`) in hour `(d, t)` of the solved `lower` level: a vector, in no
particular order, with each unit's `cost` (\$/MWh), output in use (`used`, MW) and `spare` output (MW).
"""
function supply_curve(lower, units, d, t)
    return map(units) do u
        used = u.output(lower, d, t)
        (cost = u.cost(d, t), used = used, spare = u.available(d, t) - used)
    end
end

"""
The lowest and highest prices (\$/MWh) that the `units` (a `Dict` by zone) and the `always` balance slacks
can set, as `(floor, cap)`. These are the lowest and highest variable costs of the units, unless a slack
goes further: curtailment can set a lower price, and lost load or undelivered exports a higher one.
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

"""
The price (\$/MWh) an hour's range starts from: its `price`, or if that comes from a shortage or surplus, the
nearest of the limits `floor` and `cap` (see `price_limits`).

Storage can set prices a little outside the limits. With round-trip efficiency `rte`, energy it charges at one price
is worth `1 / rte` times that when it discharges. So if the price in one of the two hours is at a limit, the price in
the other can be `rte` or `1 / rte` times it. (For a negative `floor`, it's `1 / rte` that gives the lower price.)
"""
function starting_price(price, floor, cap, rte)
    price < min(floor * rte, floor / rte) - SAME_PRICE_TOL && return floor
    price > max(cap * rte, cap / rte) + SAME_PRICE_TOL && return cap
    return price
end

"The lowest round-trip efficiency, as a fraction, of any storage in year `y` (1 if there is none)."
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

"The cost (\$/MWh) of the costliest unit running in `curve`, or `if_none`."
function costliest_used(curve, if_none)
    costs = [u.cost for u in curve if u.used > UNIT_OUTPUT_TOL]
    return isempty(costs) ? if_none : maximum(costs)
end

"The cost (\$/MWh) of the cheapest unit in `curve` that could run more, or `if_none`."
function cheapest_spare(curve, if_none)
    costs = [u.cost for u in curve if u.spare > UNIT_OUTPUT_TOL]
    return isempty(costs) ? if_none : minimum(costs)
end

"""
How far `price` can move along `curve` (see `supply_curve`) if supply changes by `change` MW, as `(low, high)`
in \$/MWh.

- `high`: retiring `change` MW calls on the cheapest spare units. The price can rise to the cost of the last one
  needed, or to `cap` if they run out.
- `low`: building `change` MW that runs first displaces the costliest units in use. The price can fall to the
  cost of the last one displaced, or to `floor` if they run out.
"""
function supply_curve_range(curve, price, change, floor, cap)
    # retire: use up spare output, cheapest first
    high = price
    left = change
    for u in sort(curve; by = u -> u.cost)
        u.spare > UNIT_OUTPUT_TOL || continue
        high = max(high, u.cost)
        left -= u.spare
        left <= 0 && break
    end
    left > 0 && (high = max(high, cap))

    # build: displace output in use, costliest first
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

"""
Bounds on the dual of a limit on generation (`eta` or `lambda`), as a `DualWindow`. The dual is what one
more MW would earn: the price less the unit's variable cost, or 0 if it costs more than the price. So its
bounds are that margin at the two ends of the price range.
"""
function generator_window(term, ranges, ipp, p_star, model_data, delta_t)
    L = mccormick_param("$(term.name)_L", term, ipp, model_data)
    U = mccormick_param("$(term.name)_U", term, ipp, model_data)
    variable_cost = term.name == :eta ? variable_cost_E : variable_cost_C
    for y in model_data.index_y, k in getfield(ipp, term.index), z in model_data.index_z,
        d in model_data.index_d, t in model_data.index_t

        hours = model_data.omega(d) * delta_t
        cost = variable_cost(ipp, y, p_star, k, z, d, t)
        L(y, k, z, d, t, :) .= max(0.0, ranges.L(y, z, d, t) - cost) * hours
        U(y, k, z, d, t, :) .= max(0.0, ranges.U(y, z, d, t) - cost) * hours
    end
    return DualWindow(L, U)
end

"""
Bounds on the dual of a limit on storage, as a `DualWindow`, set around its value in `duals`.

What the duals are. `P` is the price in an hour, `V` the value of a stored MWh then (minus the dual `psi` of the
stored-energy balance), and `rte` the round-trip efficiency. In \$/MWh, the lower level's dual-feasibility
constraints are:
- `Eq_dual_feasible_discharge`: the duals of the limits on discharge (`theta_discharge`, `pi_discharge`,
  `kappa / rte`) add up to at least `P - V / rte`: the price, less the value of the energy it takes out.
- `Eq_dual_feasible_charge`: those on charge (`theta_charge`, `pi_charge`, `kappa`) add up to at least `V - P`:
  the value of the energy it stores, less the price paid.
- `Eq_dual_feasible_energy`: `theta_energy`, for the limit on stored energy, is at least the rise in `V` from this
  hour to the next, plus the next hour's `pi_discharge` and less its `pi_charge`.

So each dual is what one more MW (or MWh) of room would earn, and 0 where that's a loss.

From there to the bounds. `V` is itself set by one of the day's prices: what the energy cost to store, or what it
will earn (`rte * P`).
- If each price moves by at most `change`, so does `V`. Then `V - P` moves by at most `2 * change`, and `P - V / rte`
  by at most `(1 + 1 / rte) * change`. The second is larger, so it's used for every term.
- `V` is also 0 where storing one more MWh earns nothing. So `V` is between the lowest price, or 0 if that's lower,
  and the highest. No dual is more than that spread, divided by `rte` because `V` can be negative when prices are.

A new plan can also change how storage runs, and so which price sets `V`. The first bound doesn't cover that.
The tests check the expressions, and that the bounds hold an optimal set of duals at random prices in the ranges.
"""
function storage_window(term, lower, duals, ranges, ipp, model_data, delta_t)
    L = mccormick_param("$(term.name)_L", term, ipp, model_data)
    U = mccormick_param("$(term.name)_U", term, ipp, model_data)
    # duals that come from shortage prices say nothing about the dual without the shortage
    ignore_duals = used_fallback_slacks(lower)
    for y in model_data.index_y, z in model_data.index_z, d in model_data.index_d
        rte = lowest_round_trip_efficiency(ipp, y, model_data)
        # from $/MWh to the dual's units: limits on stored energy are per MWh, the others per MW
        scale = model_data.omega(d) * (is_energy_dual(term) ? 1 : delta_t)
        # the factor for discharge, which is larger than the one for charge (see above)
        change = scale * (1 + 1 / rte) * largest_price_change(duals.prices, ranges, model_data, y, z, d)
        most = scale * largest_price_spread(ranges, model_data, y, z, d) / rte
        for s in getfield(ipp, term.index), t in model_data.index_t
            dual_value = duals.storage[term.name](y, s, z, d, t)
            low = ignore_duals ? 0.0 : max(0.0, dual_value - change)
            L(y, s, z, d, t, :) .= low
            U(y, s, z, d, t, :) .= max(low, min(dual_value + change, most))
        end
    end
    return DualWindow(L, U)
end

"The furthest (\$/MWh) that any of day `d`'s prices in zone `z` can move within its range."
function largest_price_change(prices, ranges, model_data, y, z, d)
    return maximum(model_data.index_t) do t
        low, high = ranges.L(y, z, d, t), ranges.U(y, z, d, t)
        # a shortage or surplus price can be outside its range; measure from the nearest end
        price = clamp(prices[y, z, d, t], low, high)
        max(high - price, price - low)
    end
end

"""
The largest difference (\$/MWh) the ranges allow between day `d`'s prices in zone `z`, or between a price and 0.

A dual can be a price less the value of stored energy, and that value can be 0 however high the day's prices are: for
energy that storage starts the day with and can't all sell, or for storage with no capacity. So 0 counts as one of
the prices. If every price is \$30 to \$40, the spread is \$40, not \$10.
"""
function largest_price_spread(ranges, model_data, y, z, d)
    highest = maximum(ranges.U(y, z, d, t) for t in model_data.index_t)
    lowest = minimum(ranges.L(y, z, d, t) for t in model_data.index_t)
    return highest - min(0.0, lowest)
end

"""
An optimal solution of the lower level's dual: `prices` (\$/MWh), a `Dict` from `(y, z, d, t)`, and p_star's
`storage` duals, a parameter indexed by (y, tech, z, d, t) for each storage term in `MCCORMICK_TERMS`.
"""
struct LowerLevelDuals
    prices::Dict
    storage::Dict{Symbol, ParamArray}
end

"`LowerLevelDuals` from a function that gives the dual of `term` at `(y, s, z, d, t)`."
function LowerLevelDuals(prices, dual_value::Function, ipp, model_data)
    storage = Dict{Symbol, ParamArray}()
    for term in filter(is_storage_dual, MCCORMICK_TERMS)
        param = mccormick_param("$(term.name)_param", term, ipp, model_data)
        for y in model_data.index_y, s in getfield(ipp, term.index), z in model_data.index_z,
            d in model_data.index_d, t in model_data.index_t

            # at least 0, but for rounding
            param(y, s, z, d, t, :) .= abs(dual_value(term, y, s, z, d, t))
        end
        storage[term.name] = param
    end
    return LowerLevelDuals(prices, storage)
end

"The duals the solver returned for the solved lower level, as `LowerLevelDuals`."
function lower_level_duals(lower, ipp, p_star, model_data, delta_t)
    first_t = first(model_data.index_t.elements)
    function dual_value(term, y, s, z, d, t)
        use_first = !isnothing(term.lower_constraint_first_t) && t == first_t
        constraint = use_first ? term.lower_constraint_first_t : term.lower_constraint
        return dual(lower[constraint][y, p_star, s, z, d, t])
    end
    return LowerLevelDuals(lower_level_prices(lower, model_data, delta_t), dual_value, ipp, model_data)
end

"An empty parameter for one McCormick term, indexed by (y, tech, z, d, t) for the current years."
function mccormick_param(name, term::McCormickTerm, ipp, model_data)
    return initialize_param(
        name, deepcopy(model_data.index_y), getfield(ipp, term.index),
        model_data.index_z, model_data.index_d, model_data.index_t,
    )
end

# ---- Bounds on capacity ----

"""
Bounds on p_star's cumulative retirements and builds within the window (`x_R_mce`, `x_C_mce`,
`x_stor_R_mce`, `x_stor_C_mce`), as `(lower, upper)` keyed by `McCormickTerm.capacity` (`:x_R`,
`:x_C`, `:x_stor_R`, `:x_stor_C`). They bound those variables and are the capacity corners of the
McCormick envelopes. Lower bounds are 0. Retirements are bounded above by the existing capacity
p_star has left at the start of the window, and builds by `max_build`.

They are not `ipp.x_*_cumu`, which hold retirements and builds before the window.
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
                X_C_mce_U(y, k, z, :) .= max_build
            end
        end
    end
    for y in model_data.index_y
        for s in ipp.index_stor_new
            for z in model_data.index_z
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
How far (MW) each retirement and build can be from a plan that's held. It's a precaution: a plan that only just meets
load can be short by rounding added up over constraints, as the lower level has been (see
`lower_retry_feasibility_tol`), and the upper level has no lost load to cover it. The small test case solves without it.
"""
const HELD_PLAN_TOL = 1e-3

"The range (MW) a retirement or build of `mw` can move in when its plan is held."
held_range(mw) = (max(0.0, mw - HELD_PLAN_TOL), max(0.0, mw) + HELD_PLAN_TOL)

"""
Narrow `capacity_bounds` (see `cumulative_capacity_bounds`) to the plan in the solved upper level `plan`, give or
take `HELD_PLAN_TOL`.

A McCormick envelope is exact when one of its two factors is fixed, and its error grows with the ranges of both. So
with these bounds the products of duals and capacity are almost exact, however wide the bounds on the duals are.
"""
function hold_capacity_bounds!(capacity_bounds, plan, model_data)
    for (name, (L, U)) in capacity_bounds
        mw = plan[name]
        for y in model_data.index_y, k in axes(mw, 2), z in axes(mw, 3)
            so_far = [held_range(value(mw[yy, k, z])) for yy in model_data.index_y if model_data.year(yy) <= model_data.year(y)]
            high = min(U(y, k, z), sum(last, so_far))
            U(y, k, z, :) .= high
            L(y, k, z, :) .= min(high, sum(first, so_far))
        end
    end
    return capacity_bounds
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
