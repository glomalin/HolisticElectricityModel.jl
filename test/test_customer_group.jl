# Tests of the customer group's bookkeeping of new DER.

using Test
using HolisticElectricityModel
const HEM = HolisticElectricityModel

@testset "record_der_builds! counts a year's builds once" begin
    y2021, y2022 = Symbol("2021"), Symbol("2022")
    index_y, index_z, index_h = HEM.Dimension("index_y", [y2021, y2022]), HEM.Dimension("index_z", [:z1]), HEM.Dimension("index_h", [:h1])
    index_m = HEM.Dimension("index_m", [:BTMPV, :BTMStorage])
    total(name, value) = HEM.initialize_param(name, index_y, index_z, index_h, index_m; value)
    builds(name) = HEM.initialize_param(name, index_y, index_h, index_z, index_m)
    customers = (
        index_m = index_m,
        x_DG_new = HEM.initialize_param("x_DG_new", index_h, index_z, index_m),
        x_DG_new_my = builds("x_DG_new_my"), x_pv_stor_new_my = builds("x_pv_stor_new_my"),
        # 100 MW of PV existed before the run, 40 of it with storage
        total_der_capacity_my = total("total_der_capacity_my", 100.0),
        total_pv_only_capacity_my = total("total_pv_only_capacity_my", 60.0),
        total_pv_stor_capacity_my = total("total_pv_stor_capacity_my", 40.0),
    )
    model_data = (index_y_fix = [y2021, y2022], year = y -> parse(Int, string(y)))
    function build!(year, pv, storage; pv_stor)
        customers.x_DG_new(:h1, :z1, :BTMPV, :) .= pv
        customers.x_DG_new(:h1, :z1, :BTMStorage, :) .= storage
        HEM.record_der_builds!(customers, model_data, year, :z1, :h1; pv_stor)
    end
    # PV in total, standalone and with storage
    pv(y) = [getfield(customers, t)(y, :z1, :h1, :BTMPV) for t in
        (:total_der_capacity_my, :total_pv_only_capacity_my, :total_pv_stor_capacity_my)]

    # each equilibrium iteration replaces the last one's builds, also if the configuration changes
    build!(2021, 10.0, 5.0; pv_stor = true)
    @test pv(y2021) == pv(y2022) == [110, 60, 50]
    build!(2021, 8.0, 4.0; pv_stor = true)
    @test pv(y2021) == pv(y2022) == [108, 60, 48]
    build!(2021, 7.0, 0.0; pv_stor = false)
    @test pv(y2021) == pv(y2022) == [107, 67, 40]
    @test customers.total_der_capacity_my(y2021, :z1, :h1, :BTMStorage) == 100

    # the next year's builds add to them, from that year on
    build!(2022, 3.0, 1.0; pv_stor = true)
    @test pv(y2021) == [107, 67, 40]
    @test pv(y2022) == [110, 67, 43]
    @test customers.x_DG_new_my(y2021, :h1, :z1, :BTMPV) == 7
end
