# This module defines the data and functions associated with the Independent Power Producer

# declare customer decision
abstract type IPPAlgorithm end
struct MPPDCMERTransStorage <: IPPAlgorithm end

abstract type AbstractIPPOptions <: AgentOptions end

# Config section for IPPOptions, and the names accepted for each algorithm

const IPP_ALGORITHM_MAP = Dict(
    "MPPDCMERTransStorage" => MPPDCMERTransStorage(),
)

"The solves a lost-load or curtailment setting of `MPPDCSettings` can allow it in (see `BalanceSlack`)."
const BALANCE_SLACK_MODES = ["never", "lower_only", "always"]

"The ways to set each hour's price range (see `price_ranges`)."
const BOUND_RULES = ["supply_curve", "price"]

"The balance slacks (see `BalanceSlack`): lost load, undelivered exports, and the curtailment of each fixed injection."
const BALANCE_SLACK_NAMES = [:lost_load, :curtail_exports, :curtail_green_tech, :curtail_imports, :curtail_dg]

"""
Settings for the MPPDC McCormick-envelope iteration used with `IPPOptions{MPPDCMERTransStorage}`.
This struct is both the `IPPGroup.mppdc` config section and the settings the model uses.

Each simulation year has two steps:

1. Decide. The upper level picks the IPP's plan (its builds and retirements), with prices free to move
   within loose bounds around the lower level's, so the IPP can foresee some of its effect on them. It is
   solved once per entry of `decide_bound_sizes`. The lower level then gives the center of the next bounds,
   and each plan's profit. Where many prices are optimal, that's the profit at those that earn the least.
2. Confirm. The upper level is solved with the most profitable plan held fixed and tight bounds, of
   `confirm_bound_size`. This shows that the whole problem solves at that plan, and gives the results.
   The plan is fixed because it's the one the lower level has checked: within tight bounds the IPP
   doesn't see its effect on prices, so if it could adjust the plan, the result could earn less.
"""
@option struct MPPDCSettings <: Options
    "How the upper level's price bounds are set from the lower level's prices. `supply_curve`: as far as the price can move along the supply curve if a fraction of supply (the bound size) is retired or built. `price`: the price plus or minus a fraction of itself (the bound size)."
    bound_rule::String = "supply_curve"
    "Bound sizes of the upper-level solves that decide the plan, in order, as fractions. Each costs an upper-level solve."
    decide_bound_sizes::Vector{Float64} = [0.3, 0.08]
    "Bound size of the upper-level solve that confirms the plan, as a fraction. If it doesn't solve, it's tried at 2 and 4 times this size."
    confirm_bound_size::Float64 = 0.02
    "Most upper-level solves to decide a plan. Beyond one per entry of `decide_bound_sizes`, and only while no plan meets load, they repeat a solve that failed with bounds twice as wide, or repeat the last size."
    max_iter::Int = 6
    "The duality gap of the confirmed plan, as a fraction of the lower level's cost, above which the year's result gets a warning."
    preferred_duality_gap::Float64 = 0.05
    "The duality gap, as a fraction of the lower level's cost, above which a plan isn't confirmed. If no plan is, the run stops with an error. Must be at least `preferred_duality_gap`."
    acceptable_duality_gap::Float64 = 0.2
    "The duality gap (\$ per MWh of customers' load) that's small enough to confirm a plan, whatever it is as a fraction. The lower level's cost is net of tax credits, so it can be near zero, and then even a tiny gap is a large fraction of it. With 0, only the fractions count."
    absolute_duality_gap::Float64 = 0.25
    "Warn if the IPP replaces more than this fraction of its capacity per year. What it replaces is the smaller of what it retires and what it builds, so building for load growth doesn't count. If the run skips years, the fraction is multiplied by the years since the last one. It's only a warning: it doesn't limit the plan."
    turnover_warning::Float64 = 0.1
    "Upper bound (MW) on the cumulative new capacity, per technology and zone, that the IPP being optimized can build over the look-ahead window. It only affects the solves that decide the plan."
    max_build::Float64 = 500.0
    "Also solve the hand-written dual of each lower-level problem and warn if its objective differs from the lower level's. A check of the dual algebra that the upper level's dual-feasibility constraints repeat; it costs a second lower-level solve."
    check_lower_dual::Bool = false
    "Feasibility tolerance (about MW) of the lower level's second solve, tried when the first isn't optimal. The default is looser than the solvers' usual 1e-6, so a lower level isn't infeasible because its capacity, from an upper-level solution, is short of demand by rounding added up over constraints."
    lower_retry_feasibility_tol::Float64 = 1e-4
    "When lost load (unserved demand) is allowed: `never`; `lower_only`, only in a lower-level solve (which sets the McCormick bounds) that is infeasible without it, and never in the upper level, so the IPP's decision serves all load; or `always`."
    lost_load::String = "lower_only"
    "Value of lost load (\$/MWh): the cost of each MWh of lost load. At least 0: lost load has no limit, so a negative value would make the lower level unbounded."
    value_of_lost_load::Float64 = 10000.0
    "When fixed exports (the positive part of net exports) can go undelivered: `never`, `lower_only` or `always` (see `lost_load`)."
    curtail_exports::String = "lower_only"
    "Cost (\$/MWh) of each MWh of exports not delivered: below `value_of_lost_load`, so exports go before native load, and above generators' variable costs, so they aren't dropped to save fuel. May be negative, as a credit."
    export_curtailment_cost::Float64 = 1000.0
    "When green-technology subscription output can be curtailed: `never`, `lower_only` or `always` (see `lost_load`)."
    curtail_green_tech::String = "always"
    "Cost (\$/MWh) of curtailing green-technology subscription output. The default is above the production tax credits (up to about \$16/MWh), so IPP generation backs down first; at 0 it ties with generation whose variable cost is 0, such as nuclear. May be negative, as a credit for curtailing."
    green_tech_curtailment_cost::Float64 = 20.0
    "When fixed imports (the negative part of net exports) can be curtailed: `never`, `lower_only` or `always` (see `lost_load`)."
    curtail_imports::String = "lower_only"
    "Cost (\$/MWh) of curtailing imports. The default is above the production tax credits (up to about \$16/MWh), so imports aren't curtailed to make room for generation that earns them. May be negative, as a credit for curtailing."
    import_curtailment_cost::Float64 = 20.0
    "When customer PV can be curtailed: `never`, `lower_only` or `always` (see `lost_load`). PV that the DER aggregator dispatches is not included."
    curtail_dg::String = "lower_only"
    "Cost (\$/MWh) of curtailing customer PV. The default is a typical retail price: what its owners lose on output they would have used. May be negative, as a credit for curtailing."
    dg_curtailment_cost::Float64 = 150.0
    "If set, only customer PV adopted in this year or later can be curtailed (as under a policy requiring new systems to be curtailable). That is PV adopted in the run: the input data's existing PV isn't included, whatever the year. If not set, all customer PV can be curtailed."
    dg_curtailable_from_year::Maybe{Int} = nothing
end

config_checks(::Type{MPPDCSettings}) = (
    bound_rule = OneOf(BOUND_RULES),
    decide_bound_sizes = EachOf(InRange(0, nothing; open_min = true)),
    confirm_bound_size = InRange(0, nothing; open_min = true),
    max_iter = InRange(1, nothing),
    preferred_duality_gap = InRange(0, nothing; open_min = true),
    acceptable_duality_gap = InRange(0, nothing; open_min = true),
    absolute_duality_gap = InRange(0, nothing),
    turnover_warning = InRange(0, nothing; open_min = true),
    max_build = InRange(0, nothing; open_min = true),
    lower_retry_feasibility_tol = InRange(1e-9, 1e-2), # the range Gurobi accepts
    lost_load = OneOf(BALANCE_SLACK_MODES),
    # lost load has no limit, so a negative cost would make the lower level unbounded; the
    # curtailment costs may be negative (a credit for curtailing), since each has a limit
    value_of_lost_load = InRange(0, nothing),
    curtail_exports = OneOf(BALANCE_SLACK_MODES),
    curtail_green_tech = OneOf(BALANCE_SLACK_MODES),
    curtail_imports = OneOf(BALANCE_SLACK_MODES),
    curtail_dg = OneOf(BALANCE_SLACK_MODES),
)

function cross_setting_problems(::Type{MPPDCSettings}, s)
    problems = String[]
    s.acceptable_duality_gap >= s.preferred_duality_gap || push!(
        problems,
        "acceptable_duality_gap ($(s.acceptable_duality_gap)) is less than " *
        "preferred_duality_gap ($(s.preferred_duality_gap))",
    )
    s.max_iter >= length(s.decide_bound_sizes) || push!(
        problems,
        "max_iter ($(s.max_iter)) is less than the number of decide_bound_sizes ($(length(s.decide_bound_sizes)))",
    )
    return problems
end

"Bound sizes above these are allowed, but too wide for their step: `MPPDCSettings` that use them get a warning."
const WIDE_DECIDE_BOUND_SIZE = 1.0
const WIDE_CONFIRM_BOUND_SIZE = 0.1

"Warn about bound sizes in `s` that are valid but unusually wide."
function warn_wide_bounds(s::MPPDCSettings)
    wide = filter(>(WIDE_DECIDE_BOUND_SIZE), s.decide_bound_sizes)
    isempty(wide) || @warn "decide_bound_sizes has sizes above $(WIDE_DECIDE_BOUND_SIZE): $(join(wide, ", ")). " *
          "Sizes are fractions, so prices may be almost unbounded."
    s.confirm_bound_size > WIDE_CONFIRM_BOUND_SIZE && @warn "confirm_bound_size ($(s.confirm_bound_size)) is above " *
          "$(WIDE_CONFIRM_BOUND_SIZE). Sizes are fractions, and the confirming solve needs tight bounds for accurate prices."
    return
end

"""
Independent power producer (IPP) options.
"""
@option struct IPPGroupConfig
    "Algorithm for the IPPs' capacity expansion problem."
    ipp_algorithm::String
    "Settings for the MPPDC iteration (`ipp_algorithm: MPPDCMERTransStorage`)."
    mppdc::MPPDCSettings = MPPDCSettings()
end

config_checks(::Type{IPPGroupConfig}) = (ipp_algorithm = OneOf(IPP_ALGORITHM_MAP),)

struct IPPOptions{T <: IPPAlgorithm} <: AbstractIPPOptions
    ipp_algorithm::T
    solvers::Dict{String, <:HEMSolver}
    mppdc::MPPDCSettings
end

"""
Construct IPPOptions with solvers defined as MOI.OptimizerWithAttributes instances or
HEMSolver instances. `mppdc` holds the MPPDC iteration settings (see [`MPPDCSettings`](@ref)).

`MPPDCMERTransStorage` needs the keys `solve_agent_problem_ipp_mppdc` (upper level),
`solve_agent_problem_ipp_mppdc_mccormic_lower` and
`solve_agent_problem_ipp_mppdc_mccormic_lower_presolve` (lower level, and its retry).

# Examples
```julia
julia> ipp_opts = IPPOptions(
    MPPDCMERTransStorage(),
    Dict(
        "solve_agent_problem_ipp_mppdc" => JuMP.optimizer_with_attributes(Gurobi.Optimizer),
        "solve_agent_problem_ipp_mppdc_mccormic_lower" => JuMP.optimizer_with_attributes(Gurobi.Optimizer),
        "solve_agent_problem_ipp_mppdc_mccormic_lower_presolve" => JuMP.optimizer_with_attributes(Gurobi.Optimizer),
    ),
)
```
"""
function IPPOptions(
    algorithm::IPPAlgorithm,
    solvers::Dict;
    mppdc::MPPDCSettings = MPPDCSettings(),
)
    check_settings(MPPDCSettings, mppdc)
    warn_wide_bounds(mppdc)
    hem_solvers = Dict{String, HEMSolver}()
    for (key, val) in solvers
        if val isa MOI.OptimizerWithAttributes
            hem_solvers[key] = AnySolver(val)
        else
            hem_solvers[key] = val
        end
    end

    return IPPOptions(algorithm, hem_solvers, mppdc)
end

"`IPPOptions` for the `IPPGroup` section of a run config, using `solver` (e.g. `:Gurobi`)."
function IPPOptions(c::IPPGroupConfig, solver::Symbol)
    ipp_solvers = Dict()
    addsolvers_ipp!(ipp_solvers, solver, c.mppdc)
    return IPPOptions(IPP_ALGORITHM_MAP[c.ipp_algorithm], ipp_solvers; mppdc = c.mppdc)
end

abstract type AbstractIPPGroup <: AgentGroup end

mutable struct IPPGroup <: AbstractIPPGroup
    id::String
    "First year of the window this IPP last finished an upper-level solve for (set in `ipp_calc_duality_gap`; the run's first year until then)."
    current_year::Symbol

    # Sets
    index_k_existing::Dimension # existing bulk generation technologies
    index_k_new::Dimension # potential bulk generation technologies
    index_stor_existing::Dimension # existing bulk storage technologies
    index_stor_new::Dimension # potential bulk storage technologies
    index_p::Dimension # individual independent power producers
    index_rps::Dimension # RPS-qualified technologies
    index_l::Dimension # transmission lines

    # Parameters
    "existing capacity (MW)"
    x_E::ParamArray
    "variable cost of existing capacity (\$/MWh)"
    v_E::ParamArray
    "variable cost of new capacity (\$/MWh)"
    v_C::ParamArray
    "Big M Parameter"
    BIGM::ParamScalar{<:Integer}

    # Primal Variables
    y_E::ParamArray
    y_C::ParamArray
    x_R::ParamArray
    x_C::ParamArray
    miu::ParamArray

    # Parameters (multi-year)
    x_E_my::ParamArray # existing capacity (MW)
    x_stor_E_my::ParamArray # existing storage capacity (MW)
    fom_E_my::ParamArray # fixed O&M of existing capacity ($/MW-yr)
    fom_C_my::ParamArray # fixed O&M of new capacity ($/MW-yr)
    fom_stor_E_my::ParamArray # fixed O&M of existing storage capacity ($/MW-yr)
    fom_stor_C_my::ParamArray # fixed O&M of new storage capacity ($/MW-yr)
    CapEx_my::ParamArray # capital expense of new capacity ($/MW)
    CapEx_stor_my::ParamArray # capital expense of new storage capacity ($/MW)
    ITC_new_my::ParamArray # ITC of new capacity (%)
    ITCStor_new_my::ParamArray # ITC of new capacity (%)    
    rte_stor_E_my::ParamArray # round trip efficiency of existing storage ($/MW)
    rte_stor_C_my::ParamArray # round trip efficiency of new storage ($/MW)
    v_E_my::ParamArray # variable cost of existing capacity ($/MWh)
    v_C_my::ParamArray # variable cost of new capacity ($/MWh)
    PTC_existing::ParamArray # PTC of existing capacity ($/MWh)
    PTC_new_my::ParamArray # PTC of new capacity ($/MWh)
    rho_E_my::ParamArray # availability of existing capacity (fraction)
    rho_C_my::ParamArray # availability of new capacity (fraction)
    eximport_my::ParamArray # net export (MWh)
    pvf_cap::ParamArray # present value factor of capital expenses
    pvf_onm::ParamArray # present value factor of o&m expenses
    CRF_default::ParamArray
    Tax::ParamArray
    DebtRatio::ParamArray
    COD::ParamArray
    COE::ParamArray
    initial_energy_existing_my::ParamArray
    initial_energy_new_my::ParamArray
    stor_duration_existing::ParamArray
    stor_duration_new::ParamArray
    trans_topology::ParamArray
    trans_capacity::ParamArray

    # Primal Variables (multi-year)
    y_E_my::ParamArray
    y_C_my::ParamArray
    x_R_my::ParamArray
    x_C_my::ParamArray
    x_stor_R_my::ParamArray
    x_stor_C_my::ParamArray
    # Dual Variables (multi-year)
    miu_my::ParamArray
    LMP_my::ParamArray
    "Lost load and curtailment (MWh) by balance slack (see `BalanceSlack`), in the saved upper-level solution; zero for slacks not in the upper level"
    balance_slack_my::ParamArray
    "The same in the lower-level solve whose duals set the saved solution's McCormick bounds, moved to the window's years"
    balance_slack_lower_my::ParamArray
    "Existing generation capacity each IPP retired before the current window (capped at its existing capacity); `update_cumulative!` adds the first year of each finished window"
    x_R_cumu::ParamArray
    "New generation capacity each IPP built before the current window; `update_cumulative!` adds the first year of each finished window"
    x_C_cumu::ParamArray
    "As `x_R_cumu`, for existing storage"
    x_stor_R_cumu::ParamArray
    "As `x_C_cumu`, for new storage"
    x_stor_C_cumu::ParamArray

    # Lagrange multiplier
    # value of objective function
    obj_st1::ParamScalar
    obj_st2::ParamScalar
    obj_lower_bound::ParamScalar
    obj_upper_bound::ParamScalar
    obj_feasible::ParamScalar

    #temporary save_results

    # capacity market parameters
    NetCONE::ParamArray
    DC_length::ParamArray
    capacity_credit_E_my::ParamArray # capacity credit of existing resources
    capacity_credit_C_my::ParamArray # capacity credit of new resources
    capacity_credit_stor_E_my::ParamArray # capacity credit of existing resources
    capacity_credit_stor_C_my::ParamArray # capacity credit of new resources
    capacity_price::ParamArray # $/MW-yr

    Net_Load_my::ParamArray
    Max_Net_Load_my::ParamArray
    Reserve_req_my::ParamArray
    Capacity_slope_my::ParamArray
    Capacity_intercept_my::ParamArray
    ucap::ParamArray
    ucap_total::ParamArray

    # RPS
    RPS::ParamArray

    # distribution loss
    loss_dist::ParamScalar

    # emission rate
    emission_rate_E_my::ParamArray
    emission_rate_C_my::ParamArray

    # storage and transmission related dispatch
    charge_E_my::ParamArray
    discharge_E_my::ParamArray
    charge_C_my::ParamArray
    discharge_C_my::ParamArray
    energy_E_my::ParamArray
    energy_C_my::ParamArray
    flow_my::ParamArray

    # total emissions
    total_emissions_my::ParamArray

    Max_Net_Load_my_dict::Dict
end


function IPPGroup(input_dir::String, model_data::HEMData, id = DEFAULT_ID)
    index_k_existing = read_set(input_dir, "index_k_existing", "index_k_existing")
    index_k_new = read_set(input_dir, "index_k_new", "index_k_new")
    index_stor_existing = read_set(input_dir, "index_stor_existing", "index_stor_existing")
    index_stor_new = read_set(input_dir, "index_stor_new", "index_stor_new")
    index_p = read_set(input_dir, "index_p", "index_p")
    index_rps = read_set(input_dir, "index_rps", "index_rps")
    index_l = read_set(input_dir, "index_l", "index_l")

    min_max = Dimension(
        "min_max",
        Symbol.(["min", "max"]),
        prose_name = "min_max",
        description = "minimum and maximum capacity of transmission lines",
    )
    index_balance_slack = Dimension(
        "index_balance_slack",
        copy(BALANCE_SLACK_NAMES),
        prose_name = "balance slack",
        description = "lost load and the curtailment of each fixed injection in the supply-demand balance",
    )

    debt_ratio = read_param("DebtRatio", input_dir, "DebtRatio", index_p)
    cost_of_debt = read_param("COD", input_dir, "COD", index_p)
    cost_of_equity = read_param("COE", input_dir, "COE", index_p)
    tax_rate = read_param("Tax", input_dir, "Tax", index_p)
    atwacc = Dict(
        p =>
            debt_ratio(p) * cost_of_debt(p) * (1 - tax_rate(p)) +
            (1 - debt_ratio(p)) * cost_of_equity(p) for p in index_p
    )
    CRF_default = KeyedArray(
        [atwacc[p] * (1 + atwacc[p])^20 / ((1 + atwacc[p])^20 - 1) for p in index_p];
        [get_pair(index_p)]...
    )
    pvf_cap = make_keyed_array(model_data.index_y, index_p)
    for y in model_data.index_y, p in index_p
        pvf_cap(y, p, :) .= 1 / (1 + atwacc[p])^(model_data.year(y) - model_data.year_start)
    end
    pvf_onm = make_keyed_array(model_data.index_y, index_p)
    for y in model_data.index_y, p in index_p
        pvf_onm(y, p, :) .= 1 / (1 + atwacc[p])^(model_data.year(y) - model_data.year_start)
    end

    NetCONE = read_param("NetCONE", input_dir, "NetCONE", model_data.index_y)     # $/MW-yr
    DC_length = read_param("DC_length", input_dir, "DC_length", model_data.index_y)

    return IPPGroup(
        id,
        first(model_data.index_y),
        index_k_existing,
        index_k_new,
        index_stor_existing,
        index_stor_new,
        index_p,
        index_rps,
        index_l,
        read_param(
            "x_E",
            input_dir,
            "ExistingCapacityIPP",
            index_k_existing,
            [index_p, model_data.index_z],
        ),
        read_param(
            "v_E",
            input_dir,
            "VariableCostOldIPP",
            model_data.index_t,
            [index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "v_C",
            input_dir,
            "VariableCostNewIPP",
            model_data.index_t,
            [index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        ParamScalar("BIGM", 1000000),
        initialize_param("y_E", index_p, index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("y_C", index_p, index_k_new, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("x_R", index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C", index_p, index_k_new, model_data.index_z),
        initialize_param("miu", model_data.index_z, model_data.index_d, model_data.index_t),
        read_param(
            "x_E_my",
            input_dir,
            "ExistingCapacityIPP",
            index_k_existing,
            [index_p, model_data.index_z],
        ),
        read_param(
            "x_stor_E_my",
            input_dir,
            "ExistingStorCapacityIPP",
            index_stor_existing,
            [index_p, model_data.index_z],
        ),
        read_param(
            "fom_E_my",
            input_dir,
            "FixedCostOldIPPmy",
            index_k_existing,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "fom_C_my",
            input_dir,
            "FOMNewIPPmy",
            index_k_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "fom_stor_E_my",
            input_dir,
            "FixedCostStorOldIPPmy",
            index_stor_existing,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "fom_stor_C_my",
            input_dir,
            "StorFOMNewIPPmy",
            index_stor_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "CapEx_my",
            input_dir,
            "CapExNewIPPmy",
            index_k_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "CapEx_stor_my",
            input_dir,
            "StorCapExNewIPPmy",
            index_stor_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "ITC_new_my",
            input_dir,
            "ITCNewmy",
            index_k_new,
            [model_data.index_y],
        ),
        read_param(
            "ITCStor_new_my",
            input_dir,
            "ITCStorNewmy",
            index_stor_new,
            [model_data.index_y],
        ),
        read_param(
            "rte_stor_E_my",
            input_dir,
            "StorRTEOldIPPmy",
            index_stor_existing,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "rte_stor_C_my",
            input_dir,
            "StorRTENewIPPmy",
            index_stor_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "v_E_my",
            input_dir,
            "VariableCostOldIPPmy",
            model_data.index_t,
            [model_data.index_y, index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "v_C_my",
            input_dir,
            "VariableCostNewIPPmy",
            model_data.index_t,
            [model_data.index_y, index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        read_param("PTC_existing_my", input_dir, "PTCOld", index_k_existing),
        read_param(
            "PTC_new_my",
            input_dir,
            "PTCNewmy",
            index_k_new,
            [model_data.index_y],
        ),
        read_param(
            "rho_E_my",
            input_dir,
            "AvailabilityOldIPP",
            model_data.index_t,
            [index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "rho_C_my",
            input_dir,
            "AvailabilityNewIPP",
            model_data.index_t,
            [index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "eximport_my",
            input_dir,
            "Exportmy",
            model_data.index_t,
            [model_data.index_y, model_data.index_z, model_data.index_d],
        ),
        ParamArray(
            "pvf_cap",
            Tuple(push!(copy([model_data.index_y]), index_p)),
            pvf_cap,
        ),
        ParamArray(
            "pvf_onm",
            Tuple(push!(copy([model_data.index_y]), index_p)),
            pvf_onm,
        ),
        ParamArray("CRF_default", (index_p,), CRF_default),
        tax_rate,
        debt_ratio,
        cost_of_debt,
        cost_of_equity,
        read_param(
            "initial_energy_existing_my",
            input_dir,
            "ExistingStorInitialEnergyIPP",
            model_data.index_d,
            [model_data.index_y, index_p, index_stor_existing, model_data.index_z],
        ),
        read_param(
            "initial_energy_new_my",
            input_dir,
            "NewStorInitialEnergyIPP",
            model_data.index_d,
            [model_data.index_y, index_p, index_stor_new, model_data.index_z],
        ),
        read_param(
            "stor_duration_existing",
            input_dir,
            "ExistingStorDuration",
            index_stor_existing,
        ),
        read_param(
            "stor_duration_new",
            input_dir,
            "NewStorDuration",
            index_stor_new,
        ),
        read_param(
            "trans_topology",
            input_dir,
            "TransmissionTopology",
            model_data.index_z,
            [index_l],
        ),
        read_param(
            "trans_capacity",
            input_dir,
            "TransmissionCapacity",
            min_max,
            [index_l],
        ),
        initialize_param(
            "y_E_my",
            model_data.index_y,
            index_p,
            index_k_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "y_C_my",
            model_data.index_y,
            index_p,
            index_k_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param("x_R_my", model_data.index_y, index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C_my", model_data.index_y, index_p, index_k_new, model_data.index_z),
        initialize_param("x_stor_R_my", model_data.index_y, index_p, index_stor_existing, model_data.index_z),
        initialize_param("x_stor_C_my", model_data.index_y, index_p, index_stor_new, model_data.index_z),
        initialize_param("miu_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("LMP_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("balance_slack_my", model_data.index_y, index_balance_slack, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("balance_slack_lower_my", model_data.index_y, index_balance_slack, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("x_R_cumu", index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C_cumu", index_p, index_k_new, model_data.index_z),
        initialize_param("x_stor_R_cumu", index_p, index_stor_existing, model_data.index_z),
        initialize_param("x_stor_C_cumu", index_p, index_stor_new, model_data.index_z),
        ParamScalar("obj_st1", 1.0),
        ParamScalar("obj_st2", 1.0),
        ParamScalar("obj_lower_bound", -Inf),
        ParamScalar("obj_upper_bound", Inf),
        ParamScalar("obj_feasible", -Inf),
        NetCONE,
        DC_length,
        read_param(
            "capacity_credit_E_my",
            input_dir,
            "CapacityCredit_old",
            index_k_existing,
            [model_data.index_y, model_data.index_z],
        ),
        read_param(
            "capacity_credit_C_my",
            input_dir,
            "CapacityCredit_new",
            index_k_new,
            [model_data.index_y, model_data.index_z],
        ),
        read_param(
            "capacity_credit_stor_E_my",
            input_dir,
            "CapacityCreditStor_old",
            index_stor_existing,
            [model_data.index_y, model_data.index_z],
        ),
        read_param(
            "capacity_credit_stor_C_my",
            input_dir,
            "CapacityCreditStor_new",
            index_stor_new,
            [model_data.index_y, model_data.index_z],
        ),
        initialize_param("capacity_price", model_data.index_y),
        initialize_param("Net_Load_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("Max_Net_Load_my", model_data.index_y, model_data.index_z),
        initialize_param("Reserve_req_my", model_data.index_y, model_data.index_z),
        initialize_param("Capacity_slope_my", model_data.index_y),
        initialize_param("Capacity_intercept_my", model_data.index_y),
        initialize_param("ucap", model_data.index_y, index_p),
        initialize_param("ucap_total", model_data.index_y),
        read_param("RPS", input_dir, "RPS", model_data.index_y),
        ParamScalar("loss_dist", 0.053, description = "distribution system loss factor"),
        read_param(
            "emission_rate_E_my",
            input_dir,
            "EmissionRateOldIPPmy",
            index_k_existing,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        read_param(
            "emission_rate_C_my",
            input_dir,
            "EmissionRateNewIPPmy",
            index_k_new,
            [model_data.index_y, index_p, model_data.index_z],
        ),
        initialize_param(
            "charge_E_my",
            model_data.index_y,
            index_p,
            index_stor_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "discharge_E_my",
            model_data.index_y,
            index_p,
            index_stor_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "charge_C_my",
            model_data.index_y,
            index_p,
            index_stor_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "discharge_C_my",
            model_data.index_y,
            index_p,
            index_stor_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "energy_E_my",
            model_data.index_y,
            index_p,
            index_stor_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "energy_C_my",
            model_data.index_y,
            index_p,
            index_stor_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "flow_my",
            model_data.index_y,
            index_l,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "total_emissions_my",
            model_data.index_y
        ),
        Dict(),
    )
end

get_id(x::IPPGroup) = x.id

function solve_agent_problem!(
    ipps::IPPGroup,
    ipp_opts::IPPOptions,
    model_data::HEMData,
    hem_opts::HEMOptions{VIU},
    agent_store::AgentStore,
    w_iter,
    window_length,
    jump_model,
    export_file_path,
    update_results::Bool,
    output_intermediate_results::Bool
)
    return 0.0
end


function solve_agent_problem!(
    ipp::IPPGroup,
    ipp_opts::IPPOptions,
    model_data::HEMData,
    hem_opts::HEMOptions{WM},
    agent_store::AgentStore,
    w_iter,
    window_length,
    jump_model,
    export_file_path,
    update_results::Bool,
    output_intermediate_results::Bool
)
    if length(ipp.index_p) > 1
        # The upper level's strong-duality and planning-reserve constraints for two or more IPPs
        # are commented out, so it would solve a looser problem and report it as an equilibrium.
        error("The MPPDC IPP model supports only one IPP, but the data has $(length(ipp.index_p)) " *
              "($(join(ipp.index_p, ", "))). See issue #77.")
    end

    diff = 0.0

    for p in ipp.index_p
        TimerOutputs.@timeit HEM_TIMER "solve_agent_problem_ipp_cap" begin
            diff += solve_agent_problem_ipp_cap(
                ipp,
                ipp_opts,
                p,
                model_data,
                hem_opts,
                agent_store,
                w_iter,
                window_length,
                jump_model,
                export_file_path,
            )
        end
    end

    # report change in key variables from previous iteration to this one
    return diff
end

function save_results(
    ipps::IPPGroup,
    ipp_opts::AgentOptions,
    hem_opts::HEMOptions{WM},
    export_file_path::AbstractString,
)
    # Primal Variables
    save_param(
        ipps.y_E_my.values,
        [:Year, :IPP, :GenTech, :Zone, :Day, :Time],
        :Generation_MWh,
        joinpath(export_file_path, "y_E.csv"),
    )
    save_param(
        ipps.y_C_my.values,
        [:Year, :IPP, :GenTech, :Zone, :Day, :Time],
        :Generation_MWh,
        joinpath(export_file_path, "y_C.csv"),
    )
    save_param(
        ipps.x_R_my.values,
        [:Year, :IPP, :GenTech, :Zone],
        :Capacity_MW,
        joinpath(export_file_path, "x_R.csv"),
    )
    save_param(
        ipps.x_C_my.values,
        [:Year, :IPP, :GenTech, :Zone],
        :Capacity_MW,
        joinpath(export_file_path, "x_C.csv"),
    )
    save_param(
        ipps.x_stor_R_my.values,
        [:Year, :IPP, :StorTech, :Zone],
        :Capacity_MW,
        joinpath(export_file_path, "x_stor_R.csv"),
    )
    save_param(
        ipps.x_stor_C_my.values,
        [:Year, :IPP, :StorTech, :Zone],
        :Capacity_MW,
        joinpath(export_file_path, "x_stor_C.csv"),
    )
    save_param(
        ipps.LMP_my.values,
        [:Year, :Zone, :Day, :Time],
        :MarginalCost,
        joinpath(export_file_path, "LMP.csv"),
    )
    save_param(
        ipps.balance_slack_my.values,
        [:Year, :Slack, :Zone, :Day, :Time],
        :Energy_MWh,
        joinpath(export_file_path, "lost_load_curtailment.csv"),
    )
    save_param(
        ipps.balance_slack_lower_my.values,
        [:Year, :Slack, :Zone, :Day, :Time],
        :Energy_MWh,
        joinpath(export_file_path, "lost_load_curtailment_lower.csv"),
    )
    save_param(
        ipps.charge_E_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Charge_MWh,
        joinpath(export_file_path, "charge_E.csv"),
    )
    save_param(
        ipps.discharge_E_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Discharge_MWh,
        joinpath(export_file_path, "discharge_E.csv"),
    )
    save_param(
        ipps.charge_C_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Charge_MWh,
        joinpath(export_file_path, "charge_C.csv"),
    )
    save_param(
        ipps.discharge_C_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Discharge_MWh,
        joinpath(export_file_path, "discharge_C.csv"),
    )
    save_param(
        ipps.energy_E_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Energy_MWh,
        joinpath(export_file_path, "energy_E.csv"),
    )
    save_param(
        ipps.energy_C_my.values,
        [:Year, :IPP, :StorTech, :Zone, :Day, :Time],
        :Energy_MWh,
        joinpath(export_file_path, "energy_C.csv"),
    )
    save_param(
        ipps.flow_my.values,
        [:Year, :Line, :Day, :Time],
        :Flow_MWh,
        joinpath(export_file_path, "flow.csv"),
    )
    save_param(
        ipps.total_emissions_my.values,
        [:Year],
        :MetricTon_CO2, # TODO: Check units
        joinpath(export_file_path, "total_emissions_my.csv"),
    )
end

"""
Update IPPGroup cumulative parameters
"""
function update_cumulative!(model_data::HEMData, ipp::IPPGroup)
    for p in ipp.index_p, k in ipp.index_k_existing, z in model_data.index_z
        ipp.x_R_cumu(p, k, z, :) .= min(ipp.x_R_cumu(p, k, z) + ipp.x_R_my(first(model_data.index_y), p, k, z), ipp.x_E_my(p, z, k))
    end

    for p in ipp.index_p, k in ipp.index_k_new, z in model_data.index_z
        ipp.x_C_cumu(p, k, z, :) .= ipp.x_C_cumu(p, k, z) + ipp.x_C_my(first(model_data.index_y), p, k, z)
    end

    for p in ipp.index_p, s in ipp.index_stor_existing, z in model_data.index_z
        ipp.x_stor_R_cumu(p, s, z, :) .= min(ipp.x_stor_R_cumu(p, s, z) + ipp.x_stor_R_my(first(model_data.index_y), p, s, z), ipp.x_stor_E_my(p, z, s))
    end

    for p in ipp.index_p, s in ipp.index_stor_new, z in model_data.index_z
        ipp.x_stor_C_cumu(p, s, z, :) .= ipp.x_stor_C_cumu(p, s, z) + ipp.x_stor_C_my(first(model_data.index_y), p, s, z)
    end
end
