# This module defines the data and functions associated with the Independent Power Producer

# declare customer decision
abstract type IPPAlgorithm end
struct LagrangeDecomposition <: IPPAlgorithm end
struct MIQP <: IPPAlgorithm end
struct MPPDCMER <: IPPAlgorithm end
struct MPPDCMERTransStorage <: IPPAlgorithm end

abstract type AbstractIPPOptions <: AgentOptions end

# Config section for IPPOptions, and the names accepted for each algorithm

const IPP_ALGORITHM_MAP = Dict(
    "LagrangeDecomposition" => LagrangeDecomposition(),
    "MPPDCMERTransStorage" => MPPDCMERTransStorage(),
    "MPPDCMER" => MPPDCMER(),
    "MIQP" => MIQP(),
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

Review the functions that call `get_new_jump_model` for Dict key requirements.

# Examples
```julia
julia> ipp_opts = IPPOptions(
    LagrangeDecomposition(),
    Dict(
        "Lagrange_Sub_Investment_Retirement_Cap" => JuMP.optimizer_with_attributes(
            Ipopt.Optimizer,
            "print_level" => 0,
        ),
        "Lagrange_Sub_Dispatch_Cap" => JuMP.optimizer_with_attributes(
            Xpress.Optimizer,
        ),
        "Lagrange_Feasible_Cap" => JuMP.optimizer_with_attributes(
            Xpress.Optimizer,
        )
    )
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
    addsolvers_ipp!(ipp_solvers, :Ipopt)
    addsolvers_ipp!(ipp_solvers, solver)
    return IPPOptions(IPP_ALGORITHM_MAP[c.ipp_algorithm], ipp_solvers; mppdc = c.mppdc)
end

abstract type AbstractIPPGroup <: AgentGroup end

mutable struct IPPGroup <: AbstractIPPGroup
    id::String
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

    # McCormic bounds data
    eta_param_vec::Vector{}
    lambda_param_vec::Vector{}
    theta_E_energy_param_vec::Vector{}
    theta_E_discharge_param_vec::Vector{}
    theta_E_charge_param_vec::Vector{}
    pi_E_charge_param_vec::Vector{}
    kappa_E_param_vec::Vector{}
    theta_C_energy_param_vec::Vector{}
    theta_C_discharge_param_vec::Vector{}
    theta_C_charge_param_vec::Vector{}
    pi_C_charge_param_vec::Vector{}
    kappa_C_param_vec::Vector{}

    # duality gap
    lower_level_duality_gap::ParamArray
end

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
        [], [], [], [], [], [], [], [], [], [], [], [], 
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
