# HolisticElectricityModel.jl
[![Documentation](https://img.shields.io/badge/docs-ready-blue.svg)](https://glomalin.github.io/HolisticElectricityModel.jl/)

The Holistic Electricity Model (HEM) is a computational framework for analyzing electricity systems in their entirety, from the points of view of all key stakeholders.

## Start-Up Instructions

- Clone this repository
- Prepare the model input data by cloning the [HolisticElectricityModelData.jl repository](https://https://github.com/glomalin/HolisticElectricityModelData.jl) and following the instructions. (Users can also generate their own input data as long as it is in a compatible format.)

### Installation

#### NREL HPC Instructions
(* Skip this step if Julia is already installed in the HPC *)
- Go to https://julialang.org/downloads and copy the link to the latest supported Julia Linux image (currently Julia 1.10.0).
- ssh to NREL HPC (currently Kestrel) and download the image.
    ```bash
    $ ssh kestrel.hpc.nrel.gov
    $ wget https://julialang-s3.julialang.org/bin/linux/x64/1.8/julia-1.10.0-linux-x86_64.tar.gz
    $ tar -xzf julia-1.10.0-linux-x86_64.tar.gz
    ```
- Add lines analogous to these to your ~/.bashrc file on the HPC:
    ```
    # User specific aliases and functions
    alias julia="/home/<user_name>/julia-1.10.0/bin/julia"
    ```
- Reload the file so that you can run `julia`.
    ```bash
    $ source ~/.bashrc
    ```
- Once on a login node, make it so the required packages will load. Also, load the latest suported Gurobi solver (currently 11.0.0):
    ```bash
    > module load gurobi/11.0.2
    > julia --project=runner/Gurobi
    ```

    ```julia
    julia> ]
    pkg> dev .
    pkg> instantiate
    pkg> build Gurobi
    ```

#### NREL Laptop Instructions

- Go to https://julialang.org/downloads/ and install Julia based on the OS.
- [Install the Xpress solver](https://github.nrel.gov/MSOC/fico-xpress)
- Update the .bashrc file similar to the HPC (depending on the OS).
- Load julia and set up the packages.
    ```bash
    > julia --project=runner/Xpress
    ```

    ```julia
    julia> ]
    pkg> dev .
    pkg> instantiate
    pkg> build Xpress
    ```

### Performing a Model Run

Running HEM requires access to LP and MIP solvers. Because different choices can 
be made in this regard, we recommend setting up your computational environment 
based on one of the environments under [runner](https://github.com/nrel-hem/HolisticElectricityModel.jl/tree/main/runner). Currently, it is recommended to use Gurobi for HPC and Xpress for local runs.

#### Running on NREL HPC

- Set up the model configurations using the hem_config.yaml file in HolisticElectricityModel.jl/script/configs/. Make sure that the solver is 'Gurobi'.

- Load the Gurobi module

    ```
    module load gurobi/11.0.2
    ```
    and then use the `hem.jl` script for your model runs.
  
    For example, to run in interactive mode on a debug node:
    ```bash
    > salloc -N 1 -t 60 --account=hem --partition=debug
    # ... Wait for a compute node
    > cd HolisticElectricityModel.jl
    > module load gurobi/11.0.2
    > julia --project=runner/Gurobi script/hem.jl
    ```

#### Running on NREL Laptop

- Ensure that Xpress is installed and activated.

- Set up the model configurations using the hem_config.yaml file in HolisticElectricityModel.jl/script/configs/. Make sure that the solver is 'Xpress'.

- Activate the runner/Xpress environment and run the hem.jl script.

    ```bash
    > cd HolisticElectricityModel.jl
    > julia --project=runner/Xpress script/hem.jl
    ```

#### Other Environments

The key consideration for running in non-NREL computational environments is which
solver will be used for linear programs (LPs) and mixed integer programs (MIPs). 
The HEM team recommends using a commercial solver; for example, we use either 
Xpress or Gurobi. If you would prefer to use a different solver, please let us 
know and/or try implementing on your own. The key steps to supporting another 
solver are:

- Add a new environment specification under [runner](https://github.com/nrel-hem/HolisticElectricityModel.jl/tree/main/runner) 
  following the Gurobi and Xpress examples.
- Create a new `HEMSolver` in [src/solvers.jl](https://github.com/nrel-hem/HolisticElectricityModel.jl/blob/main/src/solvers.jl)
- Add entries for `import_solver_package`, `get_optimizer_for_solver`, and `addsolvers_ipp!` in 
  [src/solvers.jl](https://github.com/nrel-hem/HolisticElectricityModel.jl/blob/main/src/solvers.jl)
- Edit [script/config_data.jl](https://github.com/nrel-hem/HolisticElectricityModel.jl/blob/main/script/config_data.jl) 
  (and [script/hem.jl](https://github.com/nrel-hem/HolisticElectricityModel.jl/blob/main/script/hem.jl)) as needed

A nonlinear programming solver is also required, but we've generally found the 
open source solver Ipopt to be sufficient for our purposes. Thus, Ipopt is 
installed by default in our runner projects. That said, if you'd like to try 
other options, feel free to explore and please do reach out if you learn anything 
interesting or would like to make a contribution.


### Running Tests

The tests use their own environment in `test/`. Set it up once from the repository root:

```bash
> julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
```

If Xpress is not installed, this prints `Error building Xpress: Unable to locate Xpress installation`. You can ignore that error: the Xpress solver tests are skipped when Xpress or its license is unavailable.

Then, from the repository root, run all enabled tests:

```bash
> julia --project=test test/runtests.jl
```

or only some test files, named without the `.jl` extension:

```bash
> julia --project=test test/runtests.jl test_equilibrium_loop test_solvers
```

`runtests.jl` runs the Aqua package checks and then every `test/test_*.jl` file except those listed in `DISABLED_TEST_FILES`. Test files are organized by area (e.g. `test_equilibrium_loop.jl` for the simulation loop in `solve_equilibrium_problem!`, `test_solvers.jl` for `src/solvers.jl`); add new tests to the matching file rather than creating a new one. The enabled tests use only the small inputs in `test/data/`; `test_equilibrium_loop.jl` uses the fixture in `test/data/hem_data_minimal/`. The Gurobi and Xpress tests in `test_solvers.jl` run only where that solver and a license are available (on Kestrel, run the tests inside a SLURM job that requests a Gurobi license to include the Gurobi tests). Elsewhere they are skipped, which Julia's test summary reports as "Broken".

#### Disabled: `test_hem.jl`

`test_hem.jl` compares model runs against expected outputs that are not in this repository. To use `test_hem.jl`, generate the expected outputs in `test/driver_outputs/ba_1_base_2018_future_2_ipps_1` by running the create_run_inputs.jl script in HolisticElectricityModelData.jl, with its output_path set to that location and these input parameters:

```
ba = ["p13"]
ba_len = length(ba)
base_year = 2018
future_years = [2019, 2020]
future_years_len = length(future_years)
ipp_number = 1
```

The option names in the `Results_...` directory names under that folder show which sets of HEMOptions and RegulatoryOptions can be tested against. Then remove `test_hem.jl` from `DISABLED_TEST_FILES` in `test/runtests.jl`, or run it directly:

```bash
> julia --project=test
julia> include("test/test_hem.jl")
```

## Acknowledgements

NREL Software Record SWR-21-62 "HEM (HolisticElectricityModel.jl)"
