# Tests of the customer group's record of new DER.

using Test
using HolisticElectricityModel
const HEM = HolisticElectricityModel

@testset "record_der_builds! counts each year's builds once" begin
    index_y = HEM.Dimension("index_y", Symbol.(2021:2022))
    index_z = HEM.Dimension("index_z", [:z1])
    index_h = HEM.Dimension("index_h", [:h1])
    index_m = HEM.Dimension("index_m", [:BTMPV, :BTMStorage])
    builds(name) = HEM.initialize_param(name, index_y, index_h, index_z, index_m)
    total(name, existing) = HEM.initialize_param(name, index_y, index_z, index_h, index_m; value = existing)
    customers = (
        index_m = index_m,
        x_DG_new = HEM.initialize_param("x_DG_new", index_h, index_z, index_m),
        x_DG_new_my = builds("x_DG_new_my"),
        x_pv_stor_new_my = builds("x_pv_stor_new_my"),
        total_der_capacity_my = total("total_der_capacity_my", 100.0),
        total_pv_only_capacity_my = total("total_pv_only_capacity_my", 60.0),
        total_pv_stor_capacity_my = total("total_pv_stor_capacity_my", 40.0),
    )
    model_data = (index_y_fix = index_y, year = y -> parse(Int, string(y)))

    function build!(year; pv, storage, pv_stor)
        customers.x_DG_new(:h1, :z1, :BTMPV, :) .= pv
        customers.x_DG_new(:h1, :z1, :BTMStorage, :) .= storage
        HEM.record_der_builds!(customers, model_data, year, :z1, :h1; pv_stor)
    end
    capacity(total, year, m) = total(Symbol(year), :z1, :h1, m)
    # cumulative PV: all of it, standalone, and with storage
    pv(year) = [
        capacity(customers.total_der_capacity_my, year, :BTMPV),
        capacity(customers.total_pv_only_capacity_my, year, :BTMPV),
        capacity(customers.total_pv_stor_capacity_my, year, :BTMPV),
    ]
    storage(year) = capacity(customers.total_der_capacity_my, year, :BTMStorage)

    build!(2021; pv = 10, storage = 5, pv_stor = true)
    @test pv(2021) == pv(2022) == [110, 60, 50]
    @test storage(2021) == storage(2022) == 105

    # a later equilibrium iteration replaces those builds, here with standalone PV
    build!(2021; pv = 7, storage = 0, pv_stor = false)
    @test pv(2021) == pv(2022) == [107, 67, 40]
    @test storage(2021) == storage(2022) == 100

    # the next year's builds add to them, from that year on
    build!(2022; pv = 3, storage = 1, pv_stor = true)
    @test pv(2021) == [107, 67, 40]
    @test pv(2022) == [110, 67, 43]
end
