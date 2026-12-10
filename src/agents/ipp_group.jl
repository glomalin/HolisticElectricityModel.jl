# This module defines the data and functions associated with the Independent Power Producer

# declare customer decision
abstract type IPPAlgorithm end
struct MPPDCMERTransStorage <: IPPAlgorithm end

abstract type AbstractIPPOptions <: AgentOptions end

# Config section for IPPOptions, and the names accepted for each algorithm

const IPP_ALGORITHM_MAP = Dict(
    "MPPDCMERTransStorage" => MPPDCMERTransStorage(),
)

"""
Settings for the MPPDC McCormick-envelope iteration used with `IPPOptions{MPPDCMERTransStorage}`.
This struct is both the `IPPGroup.mppdc` config section and the settings the model uses.

Each simulation year, the lower and upper levels are solved up to `max_iter` times. The McCormick
bounds on each dual variable are the lower-level dual value times `1 ± bound_size`. `bound_size`
starts at `initial_bound_size`. It is multiplied by `bound_adjust` (tightened) when the duality gap is
above `preferred_duality_gap`, and multiplied by `1 + bound_adjust` (loosened, up to
`max_bound_size`) when the upper level fails to solve.
"""
@option struct MPPDCSettings <: Options
    "Maximum number of lower- and upper-level solves per IPP per year."
    max_iter::Int = 10
    "The iteration stops once the duality gap is at or below this."
    preferred_duality_gap::Float64 = 0.05
    "The year's result is accepted if the best duality gap is at or below this, with a warning if the gap is above `preferred_duality_gap`; otherwise the run stops with an error. Must be at least `preferred_duality_gap`."
    acceptable_duality_gap::Float64 = 0.2
    "Starting relative half-width of the McCormick bounds on each dual variable. At most `max_bound_size`. Values of 1 or more put the lower bounds at or below zero."
    initial_bound_size::Float64 = 0.3
    "Factor by which the bound size is tightened (×`bound_adjust`) or loosened (×`1 + bound_adjust`). Below 1, so that tightening tightens."
    bound_adjust::Float64 = 0.5
    "Largest relative half-width the McCormick bounds are loosened to."
    max_bound_size::Float64 = 0.9
    "Upper bound (MW) on the cumulative new capacity, per technology and zone, that the IPP being optimized can build over the look-ahead window."
    max_build::Float64 = 500.0
    "Also solve the hand-written dual of each lower-level problem and warn if its objective differs from the lower level's. A check of the dual algebra that the upper level's dual-feasibility constraints repeat; it costs a second lower-level solve."
    check_lower_dual::Bool = false
end

config_checks(::Type{MPPDCSettings}) = (
    max_iter = InRange(1, nothing),
    preferred_duality_gap = InRange(0, nothing; open_min = true),
    acceptable_duality_gap = InRange(0, nothing; open_min = true),
    initial_bound_size = InRange(0, nothing; open_min = true),
    bound_adjust = InRange(0, 1; open_min = true, open_max = true),
    max_bound_size = InRange(0, nothing; open_min = true),
    max_build = InRange(0, nothing; open_min = true),
)

function cross_setting_problems(::Type{MPPDCSettings}, s)
    problems = String[]
    s.acceptable_duality_gap >= s.preferred_duality_gap || push!(
        problems,
        "acceptable_duality_gap ($(s.acceptable_duality_gap)) is less than " *
        "preferred_duality_gap ($(s.preferred_duality_gap))",
    )
    s.initial_bound_size <= s.max_bound_size || push!(
        problems,
        "initial_bound_size ($(s.initial_bound_size)) is more than " *
        "max_bound_size ($(s.max_bound_size))",
    )
    return problems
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
    addsolvers_ipp!(ipp_solvers, solver)
    return IPPOptions(IPP_ALGORITHM_MAP[c.ipp_algorithm], ipp_solvers; mppdc = c.mppdc)
end

abstract type AbstractIPPGroup <: AgentGroup end

mutable struct IPPGroup <: AbstractIPPGroup
    id::String
    "First year of the window this IPP last finished an upper-level solve for (set in `ipp_calc_duality_gap`; the run's first year until then). Other agents read the IPP's results for this year. In a new window's first lower-level solve it is still the previous window's year, so that solve is built for the previous year (see `get_index_y`)."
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
    "fixed cost of existing capacity (\$/MW-yr)"
    f_E::ParamArray
    "fixed cost of new capacity (\$/MW-yr)"
    f_C::ParamArray
    "variable cost of existing capacity (\$/MWh)"
    v_E::ParamArray
    "variable cost of new capacity (\$/MWh)"
    v_C::ParamArray
    "availability of existing capacity (fraction)"
    rho_E::ParamArray
    "availability of new capacity (fraction)"
    rho_C::ParamArray
    eximport::ParamArray # net export (MWh)
    Peak_eximport::ParamScalar
    "Big M Parameter"
    BIGM::ParamScalar{<:Integer}
    zeta::ParamScalar # offer price factor cap

    # Primal Variables
    y_E::ParamArray
    y_C::ParamArray
    x_R::ParamArray
    x_C::ParamArray
    miu::ParamArray
    o_E::ParamArray # offer price of existing capacity ($/MWh)
    o_C::ParamArray # offer price of new capacity ($/MWh)
    LMP::ParamArray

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
    o_E_my::ParamArray # offer price of existing capacity ($/MWh)
    o_C_my::ParamArray # offer price of new capacity ($/MWh)
    # Dual Variables (multi-year)
    miu_my::ParamArray
    LMP_my::ParamArray
    eta_my::ParamArray
    lambda_my::ParamArray
    u_y_E_my::ParamArray
    u_y_C_my::ParamArray
    u_miu_my::ParamArray
    u_eta_my::ParamArray
    u_lambda_my::ParamArray
    x_R_cumu::ParamArray
    x_C_cumu::ParamArray
    x_stor_R_cumu::ParamArray
    x_stor_C_cumu::ParamArray

    # Lagrange multiplier
    L_R::ParamArray
    L_C::ParamArray
    x_R_my_st1::ParamArray
    x_C_my_st1::ParamArray
    x_R_my_st2::ParamArray
    x_C_my_st2::ParamArray
    # value of objective function
    obj_st1::ParamScalar
    obj_st2::ParamScalar
    obj_lower_bound::ParamScalar
    obj_upper_bound::ParamScalar
    obj_feasible::ParamScalar

    #temporary save_results
    y_E_my_temp::ParamArray
    y_C_my_temp::ParamArray
    x_R_my_temp::ParamArray
    x_C_my_temp::ParamArray
    miu_my_temp::ParamArray
    LMP_my_temp::ParamArray

    # capacity market parameters
    NetCONE::ParamArray
    DC_length::ParamArray
    capacity_credit_E_my::ParamArray # capacity credit of existing resources
    capacity_credit_C_my::ParamArray # capacity credit of new resources
    capacity_credit_stor_E_my::ParamArray # capacity credit of existing resources
    capacity_credit_stor_C_my::ParamArray # capacity credit of new resources
    capacity_price::ParamArray # $/MW-yr
    capacity_price_my_temp::ParamArray

    Net_Load_my::ParamArray
    Max_Net_Load_my::ParamArray
    Reserve_req_my::ParamArray
    Capacity_slope_my::ParamArray
    Capacity_intercept_my::ParamArray
    ucap_temp::ParamArray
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

    "The lower-level duals of the last successful lower-level solve, by McCormick term name (see `MCCORMICK_TERMS`). They are nonnegative, since every term's lower-level constraint is `≥` in a minimization; `lower_level_duals` takes absolute values, which only flips the sign of solver noise."
    last_lower_duals::Dict{Symbol, ParamArray}

    # duality gap
    lower_level_duality_gap::ParamArray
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

    FOMNew = read_param("FOM_new", input_dir, "FOMNewIPP", index_k_new, [index_p, model_data.index_z])
    CapExNew =
        read_param("CapEx_new", input_dir, "CapExNewIPP", index_k_new, [index_p, model_data.index_z])
    LifetimeNew =
        read_param("Lifetime_new", input_dir, "LifetimeNewIPP", index_k_new, [index_p])
    LifetimeStorNew =
        read_param("LifetimeStor_new", input_dir, "LifetimeStorNewIPP", index_stor_new, [index_p])
    debt_ratio = read_param("DebtRatio", input_dir, "DebtRatio", index_p)
    cost_of_debt = read_param("COD", input_dir, "COD", index_p)
    cost_of_equity = read_param("COE", input_dir, "COE", index_p)
    tax_rate = read_param("Tax", input_dir, "Tax", index_p)
    atwacc = Dict(
        p =>
            debt_ratio(p) * cost_of_debt(p) * (1 - tax_rate(p)) +
            (1 - debt_ratio(p)) * cost_of_equity(p) for p in index_p
    )
    CRF = Dict(
        (p, k) =>
            atwacc[p] * (1 + atwacc[p])^LifetimeNew(p, k) /
            ((1 + atwacc[p])^LifetimeNew(p, k) - 1) for p in index_p, k in index_k_new
    )
    # TODO: Remove if not being used. Also strange that this is combining FOM and CapEx
    FixedCostNew = make_keyed_array(index_p, model_data.index_z, index_k_new)
    for p in index_p, z in model_data.index_z, k in index_k_new
        FixedCostNew(p, z, k, :) .= FOMNew(p, z, k) + CapExNew(p, z, k) * CRF[p, k]
    end

    eximport = read_param("eximport", input_dir, "Export", model_data.index_t, [model_data.index_z, model_data.index_d])
    peak_eximport =
        ParamScalar("Peak_eximport", findmax(eximport)[1], description = "peak export")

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
        read_param("f_E", input_dir, "FixedCostOldIPP", index_k_existing, [index_p, model_data.index_z]),
        ParamArray("f_C", Tuple(push!(copy([index_p, model_data.index_z]), index_k_new)), FixedCostNew),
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
        read_param(
            "rho_E",
            input_dir,
            "AvailabilityOldIPP",
            model_data.index_t,
            [index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "rho_C",
            input_dir,
            "AvailabilityNewIPP",
            model_data.index_t,
            [index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        eximport,
        peak_eximport,
        ParamScalar("BIGM", 1000000),
        ParamScalar("zeta", 3.0),
        initialize_param("y_E", index_p, index_k_existing, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("y_C", index_p, index_k_new, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("x_R", index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C", index_p, index_k_new, model_data.index_z),
        initialize_param("miu", model_data.index_z, model_data.index_d, model_data.index_t),
        read_param(
            "o_E",
            input_dir,
            "VariableCostOldIPP",
            model_data.index_t,
            [index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "o_C",
            input_dir,
            "VariableCostNewIPP",
            model_data.index_t,
            [index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        initialize_param("LMP", model_data.index_z, model_data.index_d, model_data.index_t),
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
        read_param(
            "o_E_my",
            input_dir,
            "VariableCostOldIPPmy",
            model_data.index_t,
            [model_data.index_y, index_p, index_k_existing, model_data.index_z, model_data.index_d],
        ),
        read_param(
            "o_C_my",
            input_dir,
            "VariableCostNewIPPmy",
            model_data.index_t,
            [model_data.index_y, index_p, index_k_new, model_data.index_z, model_data.index_d],
        ),
        initialize_param("miu_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("LMP_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param(
            "eta_my",
            model_data.index_y,
            index_p,
            index_k_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "lambda_my",
            model_data.index_y,
            index_p,
            index_k_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "u_y_E_my",
            model_data.index_y,
            index_p,
            index_k_existing,
            model_data.index_t,
        ),
        initialize_param(
            "u_y_C_my",
            model_data.index_y,
            index_p,
            index_k_new,
            model_data.index_t,
        ),
        initialize_param("u_miu_my", model_data.index_y, model_data.index_t),
        initialize_param(
            "u_eta_my",
            model_data.index_y,
            index_p,
            index_k_existing,
            model_data.index_t,
        ),
        initialize_param(
            "u_lambda_my",
            model_data.index_y,
            index_p,
            index_k_new,
            model_data.index_t,
        ),
        initialize_param("x_R_cumu", index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C_cumu", index_p, index_k_new, model_data.index_z),
        initialize_param("x_stor_R_cumu", index_p, index_stor_existing, model_data.index_z),
        initialize_param("x_stor_C_cumu", index_p, index_stor_new, model_data.index_z),
        initialize_param("L_R", model_data.index_y, index_k_existing, value = 0.0),
        initialize_param("L_C", model_data.index_y, index_k_new, value = 0.0),
        initialize_param("x_R_my_st1", model_data.index_y, index_k_existing),
        initialize_param("x_C_my_st1", model_data.index_y, index_k_new),
        initialize_param("x_R_my_st2", model_data.index_y, index_k_existing),
        initialize_param("x_C_my_st2", model_data.index_y, index_k_new),
        ParamScalar("obj_st1", 1.0),
        ParamScalar("obj_st2", 1.0),
        ParamScalar("obj_lower_bound", -Inf),
        ParamScalar("obj_upper_bound", Inf),
        ParamScalar("obj_feasible", -Inf),
        initialize_param(
            "y_E_my_temp",
            model_data.index_y,
            index_p,
            index_k_existing,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param(
            "y_C_my_temp",
            model_data.index_y,
            index_p,
            index_k_new,
            model_data.index_z,
            model_data.index_d,
            model_data.index_t,
        ),
        initialize_param("x_R_my_temp", model_data.index_y, index_p, index_k_existing, model_data.index_z),
        initialize_param("x_C_my_temp", model_data.index_y, index_p, index_k_new, model_data.index_z),
        initialize_param("miu_my_temp", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("LMP_my_temp", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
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
        initialize_param("capacity_price_my_temp", model_data.index_y),
        initialize_param("Net_Load_my", model_data.index_y, model_data.index_z, model_data.index_d, model_data.index_t),
        initialize_param("Max_Net_Load_my", model_data.index_y, model_data.index_z),
        initialize_param("Reserve_req_my", model_data.index_y, model_data.index_z),
        initialize_param("Capacity_slope_my", model_data.index_y),
        initialize_param("Capacity_intercept_my", model_data.index_y),
        initialize_param("ucap_temp", model_data.index_y, index_p),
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
        Dict{Symbol, ParamArray}(),
        initialize_param("lower_level_duality_gap", model_data.index_y, value = 100.0),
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
