# A small made-up wholesale market (WM) case: the input files, and the agents set up on them.
# Include this file from tests that need a WM run or its MPPDC models.

using Clarabel
using HiGHS
using JuMP
using HolisticElectricityModel
const HEM = HolisticElectricityModel

"Hours per time step in the small WM case."
const SMALL_WM_DELTA_T = 8

"""
    write_small_wm_case(dir)

Write the input files of a small WM case to `dir`: 2021-2023, two zones joined by a 40 MW line, one
customer group, and two representative days of three 8-hour steps (t08, t16 is sunny, t24 is the peak).

The numbers are made up, and set up what went wrong in #62:
- z2's existing PV is more than z2 and the line can take at t16, so its price is 0 there;
- new PV earns a production tax credit in 2023 but not before, so its dual at t16 goes from 0 in
  2022 to the credit in 2023;
- customers' existing PV triples in 2022, so data from the wrong year gives another net demand.
"""
function write_small_wm_case(dir)
    years, days, hours, zones = 2021:2023, [:d1, :d2], [:t08, :t16, :t24], [:z1, :z2]
    groups, der, ipps, lines = [:Residential], [:BTMPV, :BTMStorage], [:ipp1], [:line]
    # The model needs some names: dera_pv and der_aggregator, which hold what the DER aggregator takes
    # on, and nuclear, which the IPP can't retire.
    old, new, stor_old, stor_new = [:gas, :nuclear, :upv, :dera_pv], [:gas, :upv], [:battery, :der_aggregator], [:battery]

    # index files are a header only
    write_index(name, elements) = write(joinpath(dir, "$name.csv"), join(elements, ","), "\n")
    # The last of `dims` goes across the columns. `value` is a number, or a function of the indices.
    function write_table(name, value, dims...)
        f = value isa Number ? (_...) -> value : value
        open(joinpath(dir, "$name.csv"), "w") do io
            println(io, join([["dim$i" for i in 1:(length(dims) - 1)]; collect(last(dims))], ","))
            for row in Iterators.product(reverse(dims[1:(end - 1)])...)
                index = reverse(row)
                println(io, join([index...; [f(index..., c) for c in last(dims)]], ","))
            end
        end
    end
    is_pv(k) = k in (:upv, :dera_pv, :BTMPV)
    sun(d, t) = t == :t16 ? (d == :d1 ? 0.8 : 0.5) : 0.0

    for (name, elements) in (
        "index_y" => years, "index_d" => days, "index_t" => hours, "index_z" => zones, "index_l" => lines,
        "index_h" => groups, "index_sector" => groups, "index_m" => der, "index_p" => ipps,
        "index_k_existing" => old, "index_k_new" => new, "index_rps" => [:upv], "index_j" => [:upv],
        "index_stor_existing" => stor_old, "index_stor_new" => stor_new, "index_rate_tou" => [:Peak, :OffPeak],
    )
        write_index(name, elements)
    end
    write(joinpath(dir, "index_h_sector_mapping.csv"), "index_h,index_sector\nResidential,Residential\n")
    write(joinpath(dir, "index_z_h_mapping.csv"), "index_z,index_h\nz1,Residential\nz2,Residential\n")
    write_table("Year", identity, years)
    write_table("Time", t -> parse(Int, string(t)[2:end]), hours)
    write_table("Omega", d -> d == :d1 ? 200 : 165, days)

    # Demand: 1000 customers in each zone
    load = Dict((:z1, :t08) => 80, (:z1, :t16) => 100, (:z1, :t24) => 120, (:z2, :t08) => 50, (:z2, :t16) => 60, (:z2, :t24) => 70)
    write_table("Gamma", 1000, zones, groups)
    write_table("Demand", (h, z, d, t) -> load[z, t] / 1000, groups, zones, days, hours)
    write_table("Demandmy", (y, h, z, d, t) -> load[z, t] / 1000 * (1 + 0.02 * (y - 2021)), years, groups, zones, days, hours)
    # net exports: z1 exports and z2 imports
    write_table("Exportmy", (y, z, d, t) -> z == :z1 ? 5 : -3, years, zones, days, hours)

    # Existing and new generation
    existing = Dict((:z1, :gas) => 150, (:z1, :nuclear) => 30, (:z1, :upv) => 30, (:z2, :gas) => 60, (:z2, :upv) => 150)
    write_table("ExistingCapacityIPP", (p, z, k) -> get(existing, (z, k), 0), ipps, zones, old)
    write_table("FixedCostOldIPPmy", (y, p, z, k) -> k == :dera_pv ? 0 : 15_000, years, ipps, zones, old)
    write_table("CapExNewIPPmy", (y, p, z, k) -> k == :gas ? 800_000 : 700_000, years, ipps, zones, new)
    write_table("FOMNewIPPmy", 15_000, years, ipps, zones, new)
    for (age, techs) in ("Old" => old, "New" => new)
        fuel(z, k) = is_pv(k) ? 0 : k == :nuclear ? 10 : z == :z1 ? 30 : 35
        write_table("VariableCost$(age)IPP", (p, k, z, d, t) -> fuel(z, k), ipps, techs, zones, days, hours)
        write_table("VariableCost$(age)IPPmy", (y, p, k, z, d, t) -> fuel(z, k), years, ipps, techs, zones, days, hours)
        write_table("Availability$(age)IPP", (p, k, z, d, t) -> is_pv(k) ? sun(d, t) : 1, ipps, techs, zones, days, hours)
        write_table("EmissionRate$(age)IPPmy", (y, p, z, k) -> k == :gas ? 900 : 0, years, ipps, zones, techs)
        write_table("CapacityCredit_$(lowercase(age))", (y, z, k) -> is_pv(k) ? 0.2 : 1, years, zones, techs)
    end
    write_table("PTCOld", 0, old)
    write_table("PTCNewmy", (y, k) -> k == :upv && y == 2023 ? 15 : 0, years, new)
    write_table("ITCNewmy", 0, years, new)

    # Existing and new storage
    write_table("ExistingStorCapacityIPP", (p, z, s) -> s == :battery ? 10 : 0, ipps, zones, stor_old)
    write_table("FixedCostStorOldIPPmy", (y, p, z, s) -> s == :battery ? 15_000 : 0, years, ipps, zones, stor_old)
    write_table("StorCapExNewIPPmy", 900_000, years, ipps, zones, stor_new)
    write_table("StorFOMNewIPPmy", 20_000, years, ipps, zones, stor_new)
    write_table("ITCStorNewmy", 0, years, stor_new)
    for (age, prefix, techs) in (("Old", "Existing", stor_old), ("New", "New", stor_new))
        write_table("StorRTE$(age)IPPmy", 0.85, years, ipps, zones, techs)
        write_table("$(prefix)StorDuration", 4, techs)
        write_table("$(prefix)StorInitialEnergyIPP", 0, years, ipps, techs, zones, days)
        write_table("CapacityCreditStor_$(lowercase(age))", 0.7, years, zones, techs)
    end

    # Transmission
    write_table("TransmissionTopology", (l, z) -> z == :z1 ? 1 : -1, lines, zones)
    write_table("TransmissionCapacity", (l, bound) -> bound == :min ? -40 : 40, lines, [:min, :max])

    # IPP finance, capacity market and RPS
    for (name, value) in ("DebtRatio" => 0.6, "COD" => 0.06, "COE" => 0.11, "Tax" => 0.26)
        write_table(name, value, ipps)
    end
    write_table("NetCONE", 42_000, years)
    write_table("DC_length", 0.18, years)
    write_table("RPS", 0.2, years)

    # Customers' DER: capacity (MW) and costs
    write_table("ExistingDERmy", (y, h, z, m) -> m == :BTMPV ? (y == 2021 ? 10 : 30) : 2, years, groups, zones, der)
    write_table("ExistingDER", (h, z, m) -> m == :BTMPV ? 10 : 2, groups, zones, der)
    write_table("AvailabilityDER", (h, m, z, d, t) -> is_pv(m) ? sun(d, t) : 0, groups, der, zones, days, hours)
    write_table("DER_ITCNew", 0, der)
    write_table("DER_ITCNewmy", 0, years, der)
    for (name, pv, storage) in (("CapExDER", 400_000, 300_000), ("FOMDER", 5_000, 5_000), ("OptimalDER", 0.05, 0.02))
        write_table(name, (z, h, m) -> is_pv(m) ? pv : storage, zones, groups, der)
        write_table("$(name)my", (y, z, h, m) -> is_pv(m) ? pv : storage, years, zones, groups, der)
    end
    write_table("Bass_P", 0.001, zones, groups, der)
    write_table("Bass_Q", 0.4, zones, groups, der)
    for (name, value) in (
        "CustomerCOD" => 0.05, "CustomerCOE" => 0.1, "CustomerDebtRatio" => 0.5, "CustomerTax" => 0.25,
        "duration_dist_stor" => 2, "rte_dist_stor" => 0.8,
    )
        write_table(name, value, zones, groups)
    end
    write_table("initial_energy_dist_stor", 0, zones, groups, days)
    write_table("RetailCompetition", 0.25, years)
    write_table("WTP", 0.7, years)
    write(
        joinpath(dir, "dera_stor_incentive_function_1.csv"),
        "incentive,participation\n0.0,0.0\n100000.0,0.2\n200000.0,0.4\n",
    )

    # Regulator: yearly costs other than energy and capacity, and time-of-use periods
    for name in ("distribution_cost", "administration_cost", "transmission_cost", "interconnection_cost", "system_cost")
        write_table(name, 1e6, zones, years)
    end
    open(joinpath(dir, "tou_rate_structure_small.csv"), "w") do io
        println(io, "index_d,index_t,index_rate_tou")
        for d in days, t in hours
            println(io, "$d,$t,$(t == :t24 ? "Peak" : "OffPeak")")
        end
    end
    return dir
end

"""
    small_wm_case(; mppdc...)

The small WM case (`write_small_wm_case`), set up but not solved: `input_dir`, `model_data`, the
options, and the agents (also as the `store` that `solve_agent_problem!` takes). `mppdc` are `MPPDCSettings`.
"""
function small_wm_case(; mppdc...)
    mppdc_settings = MPPDCSettings(; mppdc...)
    input_dir = write_small_wm_case(mktempdir())
    highs = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
    highs_retry = optimizer_with_attributes(
        HiGHS.Optimizer,
        "output_flag" => false,
        "primal_feasibility_tolerance" => mppdc_settings.lower_retry_feasibility_tol,
    )
    # For the upper level, whose capacity-market revenue is quadratic. HiGHS doesn't finish on it, and Ipopt
    # doesn't always converge.
    clarabel = optimizer_with_attributes(
        Clarabel.Optimizer,
        "verbose" => false,
        # at the default 1e-8, it calls some tightly bounded upper levels infeasible that HiGHS solves
        "tol_infeas_abs" => 1e-12,
        "tol_infeas_rel" => 1e-12,
        # at the default 1e-8, it stops just short of optimal on a few
        "tol_feas" => 1e-7,
        "tol_gap_abs" => 1e-7,
        "tol_gap_rel" => 1e-7,
    )
    hem_opts = HEMOptions(WM(), DERAdoption(), NullUseCase(), DERAggregation())
    ipp_opts = IPPOptions(
        MPPDCMERTransStorage(),
        Dict(
            "solve_agent_problem_ipp_mppdc" => clarabel,
            "solve_agent_problem_ipp_mppdc_mccormic_lower" => highs,
            "solve_agent_problem_ipp_mppdc_mccormic_lower_presolve" => highs_retry,
        );
        mppdc = mppdc_settings,
    )
    agent_options = HEM.AgentOptionsStore(
        Dict(
            HEM.Regulator => HEM.RegulatorOptions(HEM.TOU(), HEM.ExcessMarginalCost(); tou_suffix = "small"),
            HEM.IPPGroup => ipp_opts,
            HEM.CustomerGroup => HEM.CustomerOptions(HEM.CompeteDERConfigs(), highs),
            HEM.GreenDeveloper => HEM.GreenDeveloperOptions(highs),
            HEM.DERAggregator => HEM.DERAggregatorOptions(highs),
        ),
    )
    model_data = HEM.HEMData(input_dir; delta_t = SMALL_WM_DELTA_T)
    store = HEM.AgentStore(HEM.create_agents_and_opts(input_dir, model_data, agent_options, hem_opts))
    agent(T) = HEM.get_agent(T, store)
    return (;
        input_dir, model_data, hem_opts, ipp_opts, agent_options, store,
        ipp = agent(HEM.IPPGroup), regulator = agent(HEM.Regulator), customers = agent(HEM.CustomerGroup),
        der_aggregator = agent(HEM.DERAggregator), green_developer = agent(HEM.GreenDeveloper),
    )
end
