# Plan: issue #62, WM MPPDC infeasibility

Status as of 2026-12-16. Work goes through the integration branch `eh/issue-62-develop`: each step is its own PR into it, and one final PR from it into `main` closes #62.

## The problem

In WM runs (`IPPOptions{MPPDCMERTransStorage}`), the MPPDC upper level in `solve_agent_problem_ipp_cap` (`src/agents/ipp_group.jl`) can end `INFEASIBLE_OR_UNBOUNDED` in every iteration of a year. Before #68, the run then crashed in the IIS-reporting code, and the IIS went to the current working directory. Known failing cases on the MARKET-2.5 data (`20261203-county_ba_6_base_2020_future_16_ipps_1`, one IPP):

- scenario-1 (`ExcessRetailRate`, `NullUseCase` supply choice): fails in 2028;
- scenario-3 (the same with `SupplyChoice`): fails in 2027.

## Steps

| Step | PR | Status |
|---|---|---|
| Run configuration defined once in `src`, with Configurations.jl | #69 | merged; integration test passed |
| 1. Fix the failure path, add diagnostics and MPPDC settings | #68 | merged |
| Flush each log message, so `run_hem.log` keeps up with the run | #74 | merged |
| 2. Behavior-preserving refactor of `ipp_group.jl` | 2a: #75, 2b: #78, 2c: #79 | 2a merged (integration check identical, job 20294776); 2b merged (integration check: same path, slightly different solutions, accepted; job 20298253); 2c merged (integration check identical, job 20358803) |
| Lost load and curtailment in the dispatch both levels share | #80, merged | before the Years PR; changes results, so its own PR (step 3, item 2, moved earlier; see "Lost load and curtailment" below) |
| Build both levels from the same years and data | #81, merged | changes results from the second year on, as expected (integration runs: jobs 20379839, 20379840; see "Years" below) |
| Small WM test case | #82, merged | `test/small_wm_case.jl`: made-up inputs, solved with open-source solvers in the test suite. Tests that the lower level's solution is feasible in the upper level, and does a full run |
| Best duality gap shared across IPPs and equilibrium iterations (#71) | #84, merged | changes results only with `max_iterations > 1` (see "Repeated equilibrium iterations" below); integration check identical, job 20397302 |
| 3a. Decide the IPP's plan with loose bounds, confirm it with tight ones | #85, in review | changes WM results (see "Deciding and confirming the plan" below) |
| 3b. Robustness: what is left of the failing years | not started | after 3a's runs through 2030 (step 3 below) |
| 3c. An adaptive bound on new capacity instead of `max_build` | not started | after 3a's net billing runs; changes WM results (see "`max_build`" below) |
| Capacity the model builds can never be retired | #70 | issue; formulation change, outside #62 |
| Storage as a subset of one technology set, instead of separate variables | #76 | issue; after #62. 2b's shared dispatch builder takes existing and new storage as two entries of one storage loop, a step towards it |
| MPPDC with two or more IPPs: the upper level's strong-duality and reserve constraints are commented out | #77 | issue; 2b adds an error for 2+ IPPs until it's fixed |

### Step 1 (#68): failure path, diagnostics, settings

- A clean `error` when the best gap is above the acceptable gap, instead of the crash.
- IISes go to the run's output directory: `iis_ipp_<ipp>_<year>.txt` for the upper level and `iis_ipp_lower_<ipp>_<year>.txt` for the lower level. A summary by constraint family is logged.
- Log messages say whether a gap was within the preferred or only the acceptable gap, and log solver statuses.
- `MPPDCSettings` (the `IPPGroup.mppdc` config section): `max_iter`, the preferred and acceptable gaps, the McCormick bound size settings, and `max_build`. The defaults are the previous hard-coded values.
- An error, instead of silently clamping, when cumulative retirements exceed existing capacity.

### Step 2: behavior-preserving refactor of `ipp_group.jl`

`ipp_group.jl` is about 5,800 lines, and `ipp_cap_upper` alone is about 2,700. The goal is code that is easier to read and diagnose, with no change in results.

- **Regression baseline.** No unit or driver test covers WM/MPPDC; the driver test covers VIU only. HEMIntegratedTesting.jl's `model_config_wm_complex.yaml` on the BA-level data (6 BAs, 2021–2023, one IPP) runs WM with `MPPDCMERTransStorage` in about an hour, and on 2026-12-09 it gave identical results on two branches with the same model. Each check compares `eh/issue-62-develop` with a commit on the refactor branch, given by its SHA so the base run is reused. Also compare the per-iteration duality gaps in `run_hem.log`, which the CSV comparison doesn't cover.
- **Faster check, after each commit.** Build the first year's models (lower level, then the upper level twice: once with new duals and once reusing them) on the same BA-level data with HiGHS, write them in LP format and compare them byte for byte with the base's. It takes about 3 minutes and needs no Gurobi license. Every 2a commit gave identical files.
- **2a (done):**
  - Split into three files: the agent and its options (`ipp_group.jl`), the model builders (`ipp_group_mppdc_model.jl`) and the iteration loop with its diagnostics (`ipp_group_mppdc_solve.jl`). The builders no longer solve; the loop does.
  - One table, `MCCORMICK_TERMS`, of the 12 dual-capacity products drives dual extraction, bound windows, product variables and the 48 envelope constraints, which were written out per term.
  - The loop is shorter: the lower-level solve with its retry, and the DER capacity updates, are functions. A struct for the iteration state didn't earn its keep once the loop was short, so the state stays in local variables.
  - The hand-written lower-level dual was solved every iteration and never used. It now runs only with the new setting `mppdc.check_lower_dual`, which compares its objective with the lower level's. On the BA-level case they agree exactly, which supports the upper level's dual-feasibility constraints, the same algebra.
  - Removed the algorithms whose solve methods were deleted (`LagrangeDecomposition`, `MIQP`, `MPPDCMER`), and the solver keys only they used.
- **2b:**
  - Remove `IPPGroup` fields nothing reads (Lagrange multipliers, `*_temp` results, `u_*` duals).
  - Raise an error for `MPPDCMERTransStorage` with two or more IPPs (#77). Not behavior-preserving for such runs, but their results aren't valid today.
  - Named `@expression`s for cumulative capacity, instead of the same sum written out about 90 times.
  - One builder for the dispatch constraints the lower and upper levels share (`add_dispatch_constraints!`), in the lower level's form (`limit - use >= 0`, every row indexed over `p`), with capacities passed in as functions. The lower model's LP file is byte-identical; the upper's rows are the same after normalizing sense and names (`env/compare_lp.py` in the LP check), but its p_star rows now carry a `p` index and the `*_other_*` names are gone (#78 decision).
  - Split `ipp_cap_upper` into named parts.
  - From review: `lower_capacity_*` and `planned_capacity_*` name each level's capacity count, `green_subscription_capacity` the green-tech term, and `other_ipps` the sums over other IPPs; the lower level's variables lost their `_bounds` suffix; the unused `UCAP_p_star` variable is gone.
  - Integration check (job 20298253): VIU identical. WM takes the same path (same solves, bound loosening and acceptance each year) but Gurobi lands on slightly different solutions of the rewritten upper level: capacity within 0.026 MW, equilibrium values within 0.006%, dispatch redistributed among equivalent options, payments and allocations within 0.8%. Accepted.
- **2c:**
  - The loop chooses the lower level's years with `lower_level_years` (replacing `get_index_y`) and passes them to `ipp_cap_lower`, `ipp_cap_lower_dual` and `get_mccormick_bounds`. The builders no longer choose between `current_year` and `previous_year` themselves, and the year shift is stated rather than read off `y_E`'s axes. No change in which years are used (see "Years").
  - `lower_primal_objective` and `lower_dual_objective` in the model file, used by the lower level's objective, the strong-duality constraint and `ipp_calc_duality_gap`, which wrote them out separately. p_star's dual × capacity terms are the McCormick variables in the constraint (`relaxed_products`) and the products themselves in the gap (`exact_products`). The upper-level and lower-dual LP files are byte-identical and the logged gaps unchanged; the lower level's objective has the same terms in a different order.
  - Each file ordered top-down: the solve file starts with `solve_agent_problem_ipp_cap`, then its helpers in call order; the model file goes McCormick terms, shared helpers, lower level, lower dual, upper level, each builder followed by its helpers in call order.

### Years

Decided 2026-12-15, in its own PR stacked on #80. The rule: **both levels use the solve year's data** (load, existing generation, storage and DG, costs and tax credits) **plus all adoption and builds known so far.** The IPP solves first each year, so in the first equilibrium iteration that is customers' adoption and the DER aggregator's and green developer's decisions through the previous year.

Because the upper level repeats the lower level's primal and dual constraints, the lower level's solution, with the IPP's current plan, then satisfies the upper level's dispatch, dual-feasibility, strong-duality and McCormick constraints, whatever the window size. The capacity-market and RPS constraints, or `lower_only` slacks the lower level needed, can still get in the way.

Before this PR:
- A window's first lower-level solve was the previous year's problem, and its duals were shifted onto the current years. Scenario-3's 2027 lower-level IIS is in fact a 2026 problem. This dates from 54a63ea ("resolve lower level infeasibility"); the fallback slacks now cover that case.
- The upper level took all customer DG from the previous year, including existing DG. In the BA-level data existing PV goes from 5,332 MW in 2021 to 7,567 MW in 2022, so the 2022 upper level, and its capacity-market net load, missed about 2,235 MW. Later lower-level solves in the same window did include it.

**A short case of #62.** The BA-level WM case with every slack `always` (job 20374749) fails in 2023: the upper level is infeasible in all 10 iterations, with the same 13-constraint IIS as the `max_build = 5000` runs below. The bounds came from the 2022 lower level. New PV earns no tax credit in 2022 and \$15.66/MWh in 2023, so in one night hour (weight 52) its 2023 dual must be at least 814 more than the price dual. Its 2022 dual was 0, which makes the window `[0, 100]` whatever the bound size, and retries reused the same duals. A 2023 lower level's duals already reflect the credit. Rebuilding that 2023 problem from the run's saved 2021-2022 results with this PR's code gives that dual the window [752, 1396] instead, and the upper level is feasible with no new builds or retirements, at a duality gap of zero to rounding.

What changes:
- The lower level is always built for the current window. `lower_level_years` and the year shift are gone.
- `net_customer_load` and `net_demand` replace five copies of the DG and green-subscription terms, so the levels can't differ in them.
- DG that the DER aggregator dispatches is taken out of customers' DG using the aggregator's last solved year for both the share and the storage it's a share of, to match the capacity it gave the IPP.
- `set_der_capacity_years!` is gone: with one year in use, it only rewrote values the customers and the aggregator had already set. So are the delayed copies of DG capacity (`total_*_delay_update`).
- Both levels count capacity with `planned_capacity_*`. The lower level's own sums differed only in not capping past retirements at existing capacity.
- `record_der_builds!` counts a year's DG adoption once. Before, each equilibrium iteration added it again to the cumulative totals, which affected VIU and WM, but only with `max_iterations > 1`.

**Bounds from a lower level short of capacity.** With the years aligned, a year's first lower level has that year's load and the fleet left by the IPP's earlier retirements, so it can be short and need the `lower_only` slacks. Their costs then set its prices, and the McCormick bounds keep the upper level's prices near them although it has no shortage. In the integration run of 040f8a4 (job 20377782), undelivered exports in two 2022 time slots gave LMPs of up to \$1,282 and about \$144 million of extra revenue. So:
- the iteration doesn't stop on a result with such bounds, whatever its gap; it solves the lower level again with the IPP's new plan, which has enough capacity;
- a result without such bounds, if its gap is acceptable, replaces one with them, even if its gap is larger;
- the lower level's retry solve has a feasibility tolerance of 1e-4 (`mppdc.lower_retry_feasibility_tol`), since the new plan can be short by rounding (about 2e-6 MW in the small WM test case), which would bring the slacks back.

Integration runs of b2fa95f, which has these rules:
- **BA-level WM and VIU (job 20379839), against d3f7f1e.** VIU is identical. WM's gaps are 1.74%, 3.06% and 2.27% (before: 1.74%, 3.63%, 2.29%). The first lower level of 2022 and of 2023 needs the slacks, the second doesn't. The highest 2022 LMP is \$135, in one step where a \$117/MWh unit has to run. The revenue requirement changes by -1.8% in 2022 and +1.5% in 2023.
- **WM with supply choice (job 20379840), against a9d3de5.** Same pattern: gaps of 1.74%, 3.47% and 2.29% (before: 1.74%, 3.62%, 2.06%), and a revenue requirement change of -1.0% and +0.3%.

### Repeated equilibrium iterations

#71: the best duality gap was stored in `IPPGroup` by year and never reset, so a later equilibrium iteration's result was saved only if its gap beat every earlier one's. Now each call of `solve_agent_problem_ipp_cap` (one IPP, one equilibrium iteration) keeps its own best result. If a call gets no acceptable result, that's an error, also in later equilibrium iterations; keeping the earlier plan would look like convergence. Single-pass runs (`max_iterations = 1`, the default) don't change.

In the small WM case with `max_iterations = 8`, the old code "converges" in 3 iterations in every year, but the IPP never changes its first plan. With the fix, the run stops with an error in 2021's fourth iteration. So repeated iterations don't work yet, for two reasons the bug hid:
- **The convergence measure.** It is the largest relative change in any build or retirement, so a build that goes from solver noise (about 1e-7 MW) to a real value counts as a change of 1e9. `compute_difference_percentage_maximum_one_norm` needs an absolute tolerance in MW.
- **Plans just short of the new load.** The IPP keeps just enough capacity for the load it saw. Here the load then rises a little, the next lower level needs the `lower_only` slacks (10 MWh of lost load), and the upper level is infeasible with those duals in all 10 tries, which reuse them. Step 3, items 1 and 3, address this.

### Lost load and curtailment

Decided in the #79 review (2026-12-14): its own PR, stacked on 2c, before the Years PR. The supply-demand balance gets slack variables, each indexed by (y, z, d, t). IPP generation needs none, because its dispatch can already go to zero.
- **Lost load** adds supply, at `value_of_lost_load` (default \$10,000/MWh).
- **Undelivered exports** add supply too, up to the positive part of `eximport_my`, at `export_curtailment_cost` (default \$1,000/MWh): below VOLL, so exports go before native load, and above generators' variable costs, so they aren't dropped to save fuel. There's no export price in the data, so the default is a convention.
- **Curtailment** removes supply, each source at its own cost and up to what that source injects:
  - green-tech subscription output (default \$20/MWh, above the production tax credits, so IPP generation backs down first);
  - imports, the negative part of `eximport_my` (default \$20/MWh, above the production tax credits);
  - customer PV, less the share the DER aggregator dispatches (default \$150/MWh, a typical retail price). With `dg_curtailable_from_year` set, only PV adopted in the run from that year on counts (not the input data's existing PV), as under a policy requiring new systems to be curtailable; the aggregator's share of that PV is taken out too.

Each slack has a mode in `MPPDCSettings`:
- `never`;
- `lower_only`: only in a lower level that is infeasible without it (and its hand-written dual), so there are still duals to set the McCormick bounds. Never in the upper level, so the IPP's decision does without it;
- `always`.

Defaults: green-tech curtailment `always`; lost load, undelivered exports, and import and DG curtailment `lower_only`. The model is coarse, so the final solve should serve all load.

`lower_only` slacks were first in every lower-level solve. The integration run of da0819d (job 20372781) showed that they change prices, and so the McCormick bounds, even where the lower level is feasible without them:
- DG curtailment at \$0 was used wherever the price would be negative, displacing IPP output that earns a production tax credit. Hence also the new cost defaults.
- In the 2023 peak hour capacity exactly met load, so the price wasn't unique, and a rounding-size amount of undelivered exports set it at \$1,000. The upper level's LMP was \$1,142, against \$108 in the base.

So the lower level is now solved without them first, and with them only if it's infeasible (`solve_with_fallback`).

Integration runs of d3f7f1e, which has that fallback, against ee7f324. Green-tech curtailment still cost \$0:
- **BA-level WM and VIU (job 20374689).** VIU is identical. WM's LMPs match, builds differ by at most 0.025 MW, and no slack is used.
- **WM with supply choice (job 20374692).** Same number of iterations and nearly the same gaps; 2023 revenue requirement -0.04%. Green-tech curtailment was 277 GWh in 2023 (about 6% of subscriptions), and nuclear output rose by almost as much. Both cost \$0, so the split was arbitrary. Hence the \$20/MWh default.
- **Supply choice with every slack `always` (job 20374749).** Against the default modes, the 2023 revenue requirement is 20% higher and new builds are 2,939 MW instead of 846 MW. The IPP retires about 1,330 MW of gas-cc in p131 over 2022-2023, and undelivered exports then set LMPs of about \$1,071 in four 2023 time slots. That supports `lower_only` for exports. Why it also builds more wind and PV isn't explained; the gaps are larger too (up to 4.9%).

Neither default-settings run needed the fallback, so only the LP checks below have exercised it.

The slacks are a table (`BalanceSlack`), like the McCormick terms. In the upper level they add:
- the lower level's primal rows (in the shared dispatch builder);
- dual-feasibility rows (`cost − sign·miu + nu ≥ 0`);
- the dual objective's `− nu·limit` terms, in strong duality and the gap;
- the same terms, plus the slack costs, in the upper objective's linearized profit term.

The limits are data, so there are no new McCormick terms. Each solve logs the lost load and curtailment it uses. They are written out, by slack, zone and hour:
- `lost_load_curtailment.csv`, from the saved upper-level solution;
- `lost_load_curtailment_lower.csv`, from the lower-level solve whose duals set that solution's McCormick bounds, moved to the window's years. For `lower_only` slacks this is the only record, since the upper level has none, and it is zero unless that lower level needed them.

Later, to consider:
- **Green-tech curtailment cost.** For now it's a flat setting (default \$20/MWh). The green-developer PPA price (`ppa_my`) doesn't fit: it levelizes sunk CapEx and FOM over subscribed MWh, is indexed by year and customer type rather than technology, and is set only for each year's new vintage. A consistent alternative is what the model already implies for the same technologies when the IPP owns them: curtailing gives up `PTC_new − v_C` per MWh (about the PTC for wind; possibly negative for biopower, which saves fuel). That needs green curtailment per technology, `(y, j, z, d, t)`, and perhaps a floor at 0 (#80 discussion).
- **DG curtailment cost from retail prices.** What an owner loses is the retail price on output they would have used, and the excess-generation rate on the rest. The previous year's retail price could replace the flat default. Not the excess rate alone: under `ExcessMarginalCost` it is the LMP, lowest (even negative) just when there's a surplus, and under `ExcessZero` it is 0. The first year has no previous price, only the regulator's \$10/MWh placeholder, which is below the production tax credits: raise it or make it configurable. Do this with the curtailment changes to the other agents (below), after the Years PR settles which year is the previous one (#80 discussion).
- **Curtailment in the other agents.** The regulator's rates and DG compensation, customers' DER adoption and supply choice, and the green developer's PPA price all assume DG and green-tech output is fully delivered. Curtailment in the saved (upper-level) solution should feed back to them: less PV output for bills and adoption, less green output for subscriptions. With the defaults only green-tech curtailment can be in that solution (DG curtailment is `lower_only`); `lost_load_curtailment.csv` shows whether it is. It's a separate follow-up after the Years PR, not part of it: the Years PR is about what the IPP reads, while this is what other agents read from it, with its own design questions (who bears curtailment, whether it's compensated).

DER aggregator PV and other IPP generation need no slack: their dispatch can go to zero, so their curtailment is available capacity times availability less `y_E`/`y_C`.

Checks:
- with every mode `never`, the LP files are byte-identical to 2c's;
- with the defaults and with `always`, the hand-written lower dual's objective matches the lower level's (`check_lower_dual`), also where demand is scaled to 2 or 0 to make the lower level infeasible without the `lower_only` slacks;
- unit tests cover the slacks' limits, signs and modes, a one-hour primal and dual with shortfall, surplus and neither, and when the `lower_only` slacks are added;
- two integration runs: the BA-level WM and VIU cases, and the WM case with supply choice, since without it there's no green-tech output to curtail.

**Order after step 2.** #71 and step 3 change results, so they come after the refactor, and one baseline serves it and #71. They are also simpler on the new structure: #71 is a change in one place in the now-short loop; the new bound windows (step 3, items 1 and 3) go in the single table-driven dual-window code from 2a; and curtailment (item 2) goes in the dispatch builder 2b shares between the levels.

### Deciding and confirming the plan

The bounds on the upper level's duals did two jobs that pull apart. Loose bounds let the IPP foresee its effect on prices, which a profit-maximizing investor should. Tight bounds make the McCormick relaxation, and so the prices, accurate, but leave the IPP a price taker. So each year now has two steps:

1. **Decide.** Solve the upper level once per entry of `decide_bound_sizes` (default 0.3, 0.08). After each, the lower level gives the plan's least-cost prices and the IPP's profit at them. Keep the most profitable plan that meets load.
2. **Confirm.** Hold that plan and solve the upper level once with 2% bounds (`confirm_bound_size`). It shows the whole problem solves at that plan, and gives the year's results. With capacity held, the objective is linear, and the envelopes are drawn around the plan instead of from 0 to `max_build`, so they're almost exact.

**The bounds.** They used to be a percentage of each dual separately, and `[0, 100]` in \$/MW totals where a dual was 0. Now each hour has a price range, the price itself is bounded, and a generator's dual is bounded by its margin (price less cost) at the ends of the range. Prices can fall out of shortage but not go above what the costliest unit's cost allows. Two rules set the range (`bound_rule`):

- `supply_curve` (default, until the rules are compared under net billing): how far the price moves along the supply curve if a fraction of supply is retired or built, so it covers the jump to the next unit's cost.
- `price`: a percentage of the price.

**Why these defaults.** On the small case extended to 2021–2026, with load growing 2% or 8% of 2021's load a year, compared with the best plan a local search found (which may not be the best there is):

| Deciding solves | Profit, worst year | 2021 | 2022–2026 |
|---|---|---|---|
| 2% only (price taker) | 73% | 73% | 92–99% |
| `price`, 0.3 then 0.08 | 82% | 82% | 92–99% |
| `supply_curve`, 0.3 | 89% | 97% | 89–99% |
| `supply_curve`, 0.3 then 0.08 | 97.5% | 98% | 98–99% |
| `supply_curve`, 0.6 then 0.15 | 92% | 96% | 92–99% |

These are from a prototype; more deciding solves didn't help. The bounds in the code differ from it in details (hours with little output, prices storage sets).

**Why the plan is fixed when it's confirmed.** It's the plan the lower level has checked, and with capacity fixed the confirming solve is linear. Letting the plan adjust within tight bounds can still improve it, by dropping capacity that is retired and replaced in the same year. A deciding solve with tight bounds does that too, and its plan is compared with the others: try `decide_bound_sizes` of 0.3 then 0.02.

**A plan's profit isn't a single number** (found in #85's review). The IPP's plans often sit at a step in the supply curve, where any price between two units' costs is optimal. The lower level returns one of them, so the checked profit that ranks the plans depends on the solver. On the six-year case, in \$M, with prices up to \$45/MWh (the costliest unit costs \$35):

| Second deciding solve | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|---|
| 0.08: lowest to highest profit | 249–305 | 156–218 | 168–218 | 163–210 | 157–202 | 153–195 |
| 0.02: lowest to highest profit | 189–310 | 160–222 | 161–220 | 165–212 | 160–205 | 155–197 |

The same 2023 plan was scored at \$161M in one run and \$171M in another. Compared at the same end of the range, 0.02 is better in 2022 and 2024–2026. In 2021 and 2023 it is better at the highest prices and worse at the lowest.

So a plan's profit is now taken at the optimal prices that earn the IPP the least, and the confirming solve is centered on those prices. That takes one more LP per plan, about the size of the lower level.

> **Revisit: which optimal prices should count?** Decided for now on 2026-12-16 (#85), to be thought about again once the BA runs are in.
>
> - *Lowest profit (now).* Repeatable, and cautious: the IPP doesn't count on prices that favor it. But reported prices are then at the low end too, which lowers the IPP's revenue and may affect retail rates and other agents.
> - *Highest profit.* Closer to the upper level, which picks the best prices its bounds allow. But where capacity only just meets load, nothing but a price cap limits it, so plans would be ranked partly by that cap.
> - *The middle of the range,* or a rule from how real markets set prices at such steps.
>
> Not settled by this: the deciding solves still center their bounds on the prices the solver returned, so the plans themselves can still depend on the solver. To judge how much it matters, each try logs its profit at the lowest-profit prices and at the returned ones. On the small case it changed the plan chosen in 2022, with load growth of 2% and of 8%.

The comparison under "Why these defaults" has the same weakness.

**What to check at the BA level**, in the retail scenario through 2030: that every year solves, the profit each try promises against what it earns at least-cost prices, and run time (an upper-level solve takes 10–20 minutes). Also compare the plans with VIU's. Profit-seeking should change them, but they should be reasonable; a warning marks a year that replaces more than `turnover_warning` (10%) of the IPP's capacity, where what's replaced is the smaller of what's retired and built. In comparing, note that:

- VIU also turns over a third of the fleet in 2021 (10.2 GW built, 10.7 GW retired), as the model adjusts from the input fleet.
- WM's `max_build` of 500 MW per technology and zone binds, and VIU has no such limit. In the 349f957 WM run, onshore wind builds exactly 500 MW in all six zones in 2021.

**First BA runs** (828745f, retail credit for excess PV, through 2030; details on #85). With `price` bounds, every year solved. The two `supply_curve` runs stopped in 2025 because no plan could be confirmed, though the gaps were only \$6–11M.

- *Why.* The gap was judged only as a fraction of the lower level's cost, which is net of tax credits. That cost falls from about \$1.7B in 2021 to near zero in 2025, and is negative after that.
- *Fix.* A gap of at most `absolute_duality_gap` (\$0.25 per MWh of customers' load, about 1% of 2025's average price) is now accepted, whatever it is as a fraction. The rejected 2025 plans were at \$0.02–0.11/MWh, and the failures with the old bounds that weren't from this, at \$0.8–0.9/MWh. The fractions (5% and 20%) stay.
- *The gap itself.* Most of it came from the confirming solve's envelopes, which still spanned 0 to `max_build` though the plan was fixed. Drawn around the plan, they take the small case's gap from 0.2–0.5% to almost 0. So the gap is now mostly a check on the numerics, and `absolute_duality_gap` a safety net.
- *Which rule.* Both stay for now. `price` did better here, but that's one case, with full retail credit. Compare them under net billing (`ExcessMarginalCost`), where customers adopt about 40% as much PV over 2021–2025. Net billing is also part of the test scenarios from here on.

**`max_build`: to be replaced by a bound that adapts, in its own PR (3c).** It now only affects the deciding solves, where it does two jobs:

- *A bound the McCormick envelopes need.* Each envelope spans p_star's capacity from 0 to its upper bound, and the wider it is, the looser the relaxation. This one shouldn't limit the plan.
- *A limit on how fast the IPP can build.* 500 MW is 57% of the smallest zone's 2021 peak load and 6% of the largest's. In the `price` run above, 37% of new generation and 30% of new storage is in technology-zones at the limit. VIU has none, and builds up to 3,000 MW of one technology in one zone in a year.

The proposal, for the first job:

1. Start wide: a share of the *region's* peak load. A share of the zone's would still limit plans; VIU builds wind equal to twice p133's peak in 2021.
2. Before the next deciding solve, set each technology and zone's bound from the latest plan: a multiple of what it built, with a minimum. About half of them build nothing, so their envelopes get much tighter.
3. If a plan reaches a bound, widen that bound and solve again.

It comes after the net billing runs, because it changes the plans that are decided, which would confuse the comparison of the two rules. Those runs will also show how often `max_build` still binds. To settle then: the shares and multiples, whether retirements need the same, and whether the first, wide solve works at the BA level (on the small case, 5,000 MW made four of the six second deciding solves fail).

A real limit on how fast the IPP can build (the second job) is a separate choice. It should come from data and apply to VIU too.

### Step 3: robustness

Step 1 is what made this diagnosis possible. Results from the four runs on #68's branch, finished 2026-12-09:

**Raising `max_build` from 500 to 5000 made both scenarios fail earlier, in 2023.** The upper-level IIS is the same for both: 13 constraints.
- Six pairs of McCormick envelope constraints. In each pair, the capacity bound cancels and leaves "dual ≤ its upper McCormick bound". So `max_build` itself isn't the cause; raising it changed the earlier years' solutions, and so the 2023 state.
- The upper bounds are 100 for `lambda`, `theta_C_charge` and `pi_C_charge`. 100 is the hard-coded `U_if_zero` in `get_mccormick_bounds`: the window used when the lower-level dual was exactly 0.
- The dual-feasibility constraints for new `upv` and `battery_2` at `p131` need `lambda ≥ ~815`.

Duals of new-build technologies with no capacity in the lower level are often degenerate, and then come out as 0. The fixed `[0, 100]` window is too tight for this data.

**With `max_build = 500`, both scenarios fail on oversupply, not shortfall.** Scenario-1 fails in 2028 and scenario-3 in 2027. All three IISes cover the same hours: day 108, hours 12 and 16. These are the upper levels of both scenarios and scenario-3's lower level, which is also infeasible.
- The supply-demand balance's right-hand side there is strongly negative in p131 and p134, about −1.8 to −2.6 GW. It is demand plus exports, minus DG output and green-tech subscriptions, so DG output exceeds demand.
- Nothing can curtail it. The remaining paths are not enough:
  - generation is already at zero (its lower bounds are in the IIS);
  - storage is full (energy upper bounds);
  - exports hit their line limits (flow bounds);
  - new storage is capped by `max_build`, so `x_stor_C_mce ≤ 500` is in the upper-level IISes.
- The surplus grows each year (p134: −2.32 GW in 2026, −2.48 in 2027, −2.55 in 2028), consistent with DG adoption.
- In scenario-1 the lower level, built on the year before, still solves; in scenario-3 it doesn't. In both, the upper level fails in every iteration whatever the McCormick bounds.

These runs used #68's branch before the IIS files were written one constraint per line, so the files cut off after 100 constraints. The logged family summaries are complete.

Changes to consider, in order:

1. **Replace `U_if_zero = 100`** with a bound based on the data. Done in 3a, through the price ranges. The candidates had been: the largest value of the same term's duals over all indices, times `1 + bound_size` (perhaps per representative day, since day weights scale the duals); the largest cost coefficient in the dual-feasibility constraints; a value of lost load. Also give the relative windows `[p(1−b), p(1+b)]` an absolute floor, so a small nonzero dual doesn't get a near-zero window. The terms' lower-level constraints are all `≥` in a minimization, so the duals are nonnegative, and `abs` only turns tiny negative solver noise into tiny positive values with near-zero windows; treat values below a tolerance as 0.
2. **Give the surplus somewhere to go**, the cause of the `max_build = 500` failures.
   - Utility-scale resources should be curtailable; customer PV should not be, at least by default. But in the failing hours the IPPs' generation is already at zero, so curtailing it alone doesn't help: the surplus is DG, fixed imports (`eximport_my`) and, in scenario-3, green-tech subscriptions. First, measure how much of the surplus each makes up. Decided: green-tech subscription output is utility-scale, so it is curtailable.
   - More storage: possible once item 1 fixes the `max_build = 5000` failure.
   - Transmission expansion: a big change, outside #62; to outline in an issue.
   - Retiring model-built capacity: #70.
   - Curtailment goes in the dispatch builder 2b shares between the levels, with its dual in the upper level's dual-feasibility constraints.
   - Also allow unserved load at a configurable value of lost load, even though no IIS so far shows a shortfall.
   - Curtailment and lost load are done first, in their own PR before the Years PR.
   The windows also set prices, so wider isn't free. When every unit is at full output, any price at or above the costliest unit's cost fits the dispatch, and the IPP picks the highest its windows allow. A unit's margin can be at most `1 + bound_size` times its lower-level margin, so the unit with the smallest positive margin sets the limit. In the b2fa95f WM run (20:00 on d232, 2022), least-cost dispatch gives \$117.40/MWh. A p131 gas-ct that costs \$61.18 then allows at most 61.18 + 1.3 × (117.40 − 61.18) = \$134.27, which is the LMP. Check prices against least-cost dispatch when changing the windows.
3. When the upper level stays infeasible, reset to wide bounds instead of reusing stale ones. Done in 3a: earlier years' duals are never reused, and while no plan meets load, a failed solve is tried again with bounds twice as wide. Repeated equilibrium iterations need this too (see "Repeated equilibrium iterations").
4. Gurobi `NumericFocus` and scaling settings for the MPPDC solves; coefficients reached about 1e15 in #62.
5. Only if needed: bound the duals using the lower-level dual problem, e.g. an interior (barrier) solution, or optimization-based bound tightening.

Then rerun the failing scenarios with `max_build` both at 500 and raised, since items 1 and 2 address different failures.

Also seen in these runs: in many years the duality gap stays the same for several iterations while the bounds keep narrowing, so those iterations are wasted. Stop, or widen instead, when the gap doesn't change.

## Archive

Branch `ng/mppdc` (an early single-zone MPPDC) was archived as the tag `archive/ng-mppdc` and deleted. Its only unique content is commented-out MIQP complementarity variants (Big-M and SOS1). They could serve as an exact cross-check of the McCormick relaxation on a small case.
