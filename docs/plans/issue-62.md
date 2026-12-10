# Plan: issue #62, WM MPPDC infeasibility

Status as of 2026-12-09 (evening). Work goes through the integration branch `eh/issue-62-develop`: each step is its own PR into it, and one final PR from it into `main` closes #62.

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
| 2. Behavior-preserving refactor of `ipp_group.jl` | 2a: `eh/62-refactor-a` | 2a done, integration check pending; 2b next |
| Best duality gap shared across IPPs and equilibrium iterations | #71 | after step 2; changes results, so its own PR |
| 3. Robustness: make the failing years solve | not started | after #71; diagnosed (below) |
| Capacity the model builds can never be retired | #70 | issue; formulation change, outside #62 |
| Storage as a subset of one technology set, instead of separate variables | #76 | issue; after #62. 2b's shared dispatch builder works over a technology set to prepare for it |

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
  - Named `@expression`s for cumulative capacity, instead of the same sum written out about 90 times.
  - One builder for the dispatch constraints the lower and upper levels share.
  - Split `ipp_cap_upper` into named parts.

**Order after step 2.** #71 and step 3 change results, so they come after the refactor, and one baseline serves it and #71. They are also simpler on the new structure: #71 is a change in one place in the now-short loop; the new bound windows (step 3, items 1 and 3) go in the single table-driven dual-window code from 2a; and curtailment (item 2) goes in the dispatch builder 2b shares between the levels.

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

**Found in 2a, to check:** only the first lower-level solve of a year uses the previous year's DER aggregator capacities and BTM storage availability. The upper level, and any later lower-level solve in the same year, use the current year's, so the lower level's inputs change between its first and second solve. The refactor keeps this and documents it, but it may be unintended.

Changes to consider, in order:

1. **Replace `U_if_zero = 100`** with a bound based on the data, e.g. on the largest cost coefficient in the dual-feasibility constraints, or on a value of lost load. Also give the relative windows `[p(1−b), p(1+b)]` an absolute floor, so a small nonzero dual doesn't get a near-zero window.
2. **Let both levels curtail surplus**, the cause of the `max_build = 500` failures: a curtailment variable in the supply-demand balance, at zero or a small cost. It goes in the dispatch builder 2b shares between the levels, with its dual in the upper level's dual-feasibility constraints. Whether to also add unserved energy at a value of lost load is a separate question; no IIS so far has shown a shortfall.
3. When the upper level stays infeasible, reset to wide bounds instead of reusing stale ones.
4. Gurobi `NumericFocus` and scaling settings for the MPPDC solves; coefficients reached about 1e15 in #62.
5. Only if needed: bound the duals using the lower-level dual problem, e.g. an interior (barrier) solution, or optimization-based bound tightening.

Then rerun the failing scenarios with `max_build` both at 500 and raised, since items 1 and 2 address different failures.

## Archive

Branch `ng/mppdc` (an early single-zone MPPDC) was archived as the tag `archive/ng-mppdc` and deleted. Its only unique content is commented-out MIQP complementarity variants (Big-M and SOS1). They could serve as an exact cross-check of the McCormick relaxation on a small case.
