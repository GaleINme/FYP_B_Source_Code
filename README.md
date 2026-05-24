# Pure Breakage SPOT Final

Clean final FYP MATLAB package for identifying pure-breakage population balance equation
(PBE) kernels from fixed-pivot simulation data using sparse regression.

The project is a narrowed and cleaned version of the broader PBE-SPOT idea. The full
PBE-SPOT framework can search across growth, breakage, aggregation, and combined
mechanisms. This package assumes the governing mechanism is already known to be
pure breakage, then focuses on identifying the breakage-rate kernel, validating it by
re-simulation, and post-processing the sparse result into a compact interpretable model.

## What This Code Does

The workflow is:

1. Generate synthetic pure-breakage PBE data using the fixed pivot technique.
2. Construct a candidate library of pure-breakage operators.
3. Estimate the sparse breakage-rate kernel using sequential threshold least squares
   (STLS) through `utils/sparsifyDynamics2015.m`.
4. Re-simulate the fixed-pivot PBE with the identified STLS kernel.
5. Compare the identified kernel, trajectories, and mass conservation against the
   known synthetic truth.
6. Fit a simpler post-processed kernel model to the STLS kernel.
7. Re-simulate the PBE using the post-processed kernel.
8. Export diagnostic figures and summary metrics.

The main identified object is the breakage rate:

```matlab
Gamma(x)
```

The code represents the STLS kernel as a sparse non-integer power expansion:

```matlab
Gamma(x) = sum_k Xi_k * (x / xmax)^p_k
```

where the candidate powers `p_k` are controlled in `setting.m`.

## Repository Structure

```text
Pure_Breakage_SPOT_Final/
  README.md
  setting.m
  main.m
  run_generate_data.m
  run_lib.m
  run_SELECT_PURE_BREAKAGE.m
  run_plot_results.m
  run_all_cases.m
  run_extrapolate_postprocess_kernel.m

  utils/
    build_pure_breakage_system.m
    detect_identification_domain.m
    ensure_pure_breakage_data.m
    evaluate_postprocessed_kernel.m
    generate_pure_breakage_data.m
    plot_pure_breakage_results.m
    print_identified_kernel.m
    SELECT_PURE_BREAKAGE.m
    simplify_identified_kernel.m
    sparsifyDynamics2015.m
    validate_postprocessed_kernel.m
    validate_pure_breakage_solution.m

  data files/
    pure_breakage_data.mat
    pure_breakage_library.mat

  results/
    stls_pbe_breakage_results.mat
    kernel_postprocess_results.mat

  figures/
    exported PNG diagnostics

  Cases/
    powerlaw/
    powerlaw2/
    lit1/
    siva2022/
    all_case_summary.mat
    all_case_summary.csv
```

The `data files/`, `results/`, `figures/`, and case-specific folders are generated or
updated by the scripts.

## Requirements

- MATLAB.
- Standard MATLAB ODE and plotting functionality.
- `fminsearch`, `ode15s`, `exportgraphics`, `smoothdata`, and basic matrix operations.
- No external toolbox-specific API is intentionally required by the core workflow.

Run all scripts from the repository root:

```matlab
cd 'Pure_Breakage_SPOT_Final'
```

The scripts also call `cd(cfg.rootDir)` from `setting.m`, so they are designed to recover
the correct project root when launched from the folder.

## Quick Start

For the default single-case workflow:

```matlab
edit setting.m
main
```

For the four-case FYP comparison workflow:

```matlab
run_all_cases
```

To regenerate only the figures after a result file already exists:

```matlab
run_plot_results
```

To check extrapolation of the post-processed kernel:

```matlab
run_extrapolate_postprocess_kernel
```

## Main Configuration File

All central settings live in:

```matlab
setting.m
```

Important settings:

```matlab
cfg.data.forceRegenerate = true;
cfg.data.kernelMode = 'siva2022';
cfg.data.gridMode = 'uniform';
cfg.data.daughterMode = 'uniform';
```

Available kernel modes currently implemented:

```matlab
'powerlaw'   % fractional power-law kernel
'powerlaw2'  % quadratic power-law kernel
'lit1'       % Martinez-Bazan style turbulent breakage kernel
'siva2022'   % Siva et al. / CNC-style droplet breakage kernel
```

Grid modes:

```matlab
'uniform'
'geometric'
```

Daughter distribution modes:

```matlab
'uniform'
'equalbinary'
```

Default data settings in the current `setting.m`:

```matlab
cfg.data.opts.N = 2000;
cfg.data.opts.Nt = 101;
cfg.data.opts.tEnd = 5;
cfg.data.opts.xmax = 2500e-6;
cfg.data.opts.initialPosition = 0.75 * cfg.data.opts.xmax;
cfg.data.opts.initialWidth = 0.08 * cfg.data.opts.xmax;
cfg.data.opts.initialNumberDensity = 16000;
```

Default library and STLS settings:

```matlab
cfg.library.pows = (-10:0.1:10).';
cfg.library.utMode = 'exact';
cfg.library.snapshotStride = 1;
cfg.library.operatorMode = 'analytic';
cfg.stls.lambda = 0.5;
```

Post-processing and plotting:

```matlab
cfg.plot.enabled = true;
cfg.plot.export = true;

cfg.postprocess.enabled = true;
cfg.postprocess.resimulatePBE = true;
cfg.postprocess.nFit = 3000;
cfg.postprocess.export = true;
```

## Main Scripts

### `main.m`

Runs the complete default workflow:

1. Loads settings from `setting.m`.
2. Creates output folders if needed.
3. Generates or reloads the pure-breakage data.
4. Builds the candidate library.
5. Saves the library to `data files/pure_breakage_library.mat`.
6. Runs STLS identification.
7. Saves the result to `results/stls_pbe_breakage_results.mat`.
8. Prints the identified sparse kernel.
9. Fits and saves the post-processed kernel.
10. Re-simulates the PBE with the post-processed kernel.
11. Exports diagnostic plots.

This is the recommended script when you want one full run using the settings in
`setting.m`.

### `run_generate_data.m`

Only generates the fixed-pivot synthetic data and saves it to:

```text
data files/pure_breakage_data.mat
```

It calls:

```matlab
generate_pure_breakage_data(cfg.data.kernelMode, ...
                            cfg.data.gridMode, ...
                            cfg.data.daughterMode, ...
                            cfg.data.opts)
```

The saved data includes:

- pivot grid `x`
- cell boundaries `xh`
- cell widths `Delta`
- time grid `tspan`
- initial condition `N0`
- fixed-pivot daughter redistribution matrix `B`
- true breakage kernel `Gamma_true`
- simulated population counts `N_num`
- exact derivative `N_dot`
- number density `nbar_num`
- mass history `mass_true`
- kernel metadata and physical parameters

### `run_lib.m`

Runs the same main identification path as `main.m`, starting from data generation/loading
and continuing through library construction, STLS, post-processing, validation, and
plotting.

This script mirrors the older `run_lib` style from the supervisor code, but restricted to
pure breakage.

### `run_SELECT_PURE_BREAKAGE.m`

Quick rerun script for STLS using an already saved library:

```text
data files/pure_breakage_library.mat
```

Use this when the library has already been built and you want to rerun sparse selection,
post-processing, validation, and plots without rebuilding the library.

### `run_plot_results.m`

Regenerates post-processing validation and final plots from the saved result file.

It requires:

```text
results/stls_pbe_breakage_results.mat
```

If post-processed PBE validation is enabled, it also requires:

```text
data files/pure_breakage_library.mat
```

### `run_all_cases.m`

Runs all four FYP cases in sequence, each in its own folder under `Cases/`.

The cases are:

| Case | Folder | Kernel mode | Description |
|---:|---|---|---|
| 1 | `Cases/powerlaw/` | `powerlaw` | fractional power-law kernel |
| 2 | `Cases/powerlaw2/` | `powerlaw2` | quadratic power-law kernel |
| 3 | `Cases/lit1/` | `lit1` | Martinez-Bazan turbulent breakage kernel |
| 4 | `Cases/siva2022/` | `siva2022` | Siva et al. droplet breakage kernel |

For each case, the script creates:

```text
Cases/<mode>/data/
Cases/<mode>/results/
Cases/<mode>/figures/
```

It also writes:

```text
Cases/all_case_summary.mat
Cases/all_case_summary.csv
```

The CSV summary contains metrics such as:

- active STLS terms
- regression residual
- STLS kernel error
- STLS trajectory error
- selected post-processed model
- post-process fit error
- post-processed kernel error
- post-processed trajectory error
- mass drift
- valid identification domain

### `run_extrapolate_postprocess_kernel.m`

Loads the saved result and post-processed kernel, then compares the compact model against
the true kernel beyond the original pivot grid.

This is mainly useful for checking whether the post-processed expression behaves
reasonably outside the fitted domain, especially for the `siva2022` / CNC-style kernel.

The script exports:

```text
figures/09_postprocess_extrapolation.png
```

## Mathematical Model

The forward fixed-pivot pure-breakage model is:

```matlab
dN/dt = B * diag(Gamma) * N - diag(Gamma) * N
```

where:

- `N` is the vector of particle counts in fixed-pivot cells.
- `B` is the fixed-pivot birth redistribution matrix.
- `Gamma(x)` is the breakage-rate kernel.
- `B * diag(Gamma) * N` is the birth contribution from larger particles breaking.
- `diag(Gamma) * N` is the death contribution from particles breaking out of their own size class.

The fixed-pivot generator uses:

```matlab
A_true = B * diag(Gamma_true) - diag(Gamma_true)
dN/dt = A_true * N
```

and integrates with:

```matlab
ode15s
```

## Regression Library

The kernel is approximated by:

```matlab
Gamma(x) = sum_k Xi_k * phi_k(x)
phi_k(x) = (x / xmax)^p_k
```

For a fixed-pivot PBE-to-PBE operator, each candidate column corresponds to:

```matlab
(B - I) * diag(N) * phi_k(x)
```

so the regression is:

```matlab
dN/dt = sum_k Xi_k * ((B - I) * diag(N) * phi_k(x))
```

The library builder is:

```matlab
utils/build_pure_breakage_system.m
```

It supports several operator modes:

```matlab
'pbe'
'fixedpivot'
'analytic'
```

The current default in `setting.m` is:

```matlab
cfg.library.operatorMode = 'analytic';
```

In analytic mode, for a uniform daughter distribution, the continuous-density birth term is:

```matlab
n_t(x,t) = integral_x^xmax (2/y) Gamma(y)n(y,t) dy - Gamma(x)n(x,t)
```

For fixed-pivot-count consistency, use:

```matlab
cfg.library.operatorMode = 'pbe';
```

## STLS Identification

Sparse identification is handled by:

```matlab
utils/SELECT_PURE_BREAKAGE.m
```

The actual thresholded least-squares solver is:

```matlab
utils/sparsifyDynamics2015.m
```

The selection script:

1. Removes invalid or near-zero library columns.
2. Normalizes candidate columns.
3. Runs STLS.
4. Unscales the coefficients.
5. Constructs `Gamma_stls`.
6. Clips nonphysical negative kernel values to zero.
7. Re-simulates the PBE using the identified kernel.
8. Saves validation fields to the result file.

Important saved outputs:

```matlab
Xi
Gamma_stls
N_stls
A_stls
relResid_stls
relErr_gamma_stls
relErr_traj_stls
mass_stls
nActive
validRows
```

## Identification Domain

The function:

```matlab
utils/detect_identification_domain.m
```

selects the pivot rows used for identification.

The valid domain matters because some kernels are physically zero, nearly zero, or
numerically inactive over part of the grid. Fitting those rows can make the regression
ill-conditioned or force STLS to explain regions where the data contain no useful signal.

Domain behavior by mode:

- `powerlaw` and `powerlaw2`: use the full finite positive-size pivot domain.
- `lit1`: starts after the physical cutoff implied by the Martinez-Bazan style expression.
- `siva2022`: uses finite dynamically active rows where the CNC/Siva rate is non-negligible.

The selected domain is saved as:

```matlab
validRows
```

and plotted as vertical markers in the kernel comparison figure.

## Post-Processing

The STLS kernel can be accurate but difficult to interpret because it is a sparse sum of
many non-integer powers. The helper:

```matlab
utils/simplify_identified_kernel.m
```

fits compact candidate models to `Gamma_stls` and chooses the simplest acceptable one.

Candidate post-processed model families include:

- constant
- power law
- thresholded power rise
- thresholded rise-decay
- lognormal peak
- exponential decay

The selected model is saved to:

```text
results/kernel_postprocess_results.mat
```

and appended to:

```text
results/stls_pbe_breakage_results.mat
```

as:

```matlab
postKernel
postValidation
Gamma_post
N_post
relErr_gamma_post
relErr_traj_post
mass_post
```

The evaluation helper is:

```matlab
utils/evaluate_postprocessed_kernel.m
```

The PBE re-simulation helper is:

```matlab
utils/validate_postprocessed_kernel.m
```

## Output Figures

The main plotting function is:

```matlab
utils/plot_pure_breakage_results.m
```

It exports up to nine PNG files:

```text
01_kernel_comparison.png
02_number_density_distribution.png
03_number_density_distribution_subplots.png
04_mass_conservation.png
05_trajectory_error.png
06_stls_power_coefficients.png
07_kernel_postprocess.png
08_number_density_distribution_post.png
09_number_density_distribution_subplots_post.png
```

`run_extrapolate_postprocess_kernel.m` can additionally export:

```text
09_postprocess_extrapolation.png
```

The figures compare:

- true kernel vs STLS kernel
- true kernel vs post-processed kernel
- fixed-pivot data vs STLS re-simulation
- fixed-pivot data vs post-processed re-simulation
- mass conservation
- trajectory error
- active STLS coefficients

## Generated MAT Files

### Data File

```text
data files/pure_breakage_data.mat
```

Typical fields:

```matlab
x
xh
Delta
tspan
tEnd
t_num
N0
B
A_true
Gamma_true
N_num
N_dot
nbar_num
mass_true
kernelMode
gridMode
daughterMode
initialMode
initialNumberDensity
initialPosition
initialWidth
kernelParams
```

### Library File

```text
data files/pure_breakage_library.mat
```

Typical fields:

```matlab
Ut
R_bkg
rhs_des_bkg
identity_bkg
lib
pows
lambda_STLS
utMode
snapshotStride
operatorMode
```

### Result File

```text
results/stls_pbe_breakage_results.mat
```

Typical fields:

```matlab
x
tspan
N0
B
N_num
u
ut
Gamma_true
Delta
pows
Phi
lambda
utMode
snapshotStride
daughterMode
operatorMode
Xi
Gamma_stls
A_stls
N_stls
mass_true
mass_stls
relErr_gamma_stls
relErr_traj_stls
relResid_stls
nActive
validRows
kernelMode
kernelParams
Gamma_post
N_post
mass_post
relErr_gamma_post
relErr_traj_post
postKernel
postValidation
```

## Four-Case Summary

The current `Cases/all_case_summary.csv` records the following completed case results:

| Case | Mode | Active terms | STLS kernel error | STLS max trajectory error | Post model | Post kernel error | Post max trajectory error |
|---:|---|---:|---:|---:|---|---:|---:|
| 1 | `powerlaw` | 26 | 7.091e-04 | 7.185e-04 | power law | 4.356e-05 | 2.149e-05 |
| 2 | `powerlaw2` | 26 | 2.983e-05 | 6.269e-08 | power law | 1.234e-05 | 4.315e-05 |
| 3 | `lit1` | 91 | 1.711e-02 | 1.139e-02 | thresholded rise-decay | 2.944e-02 | 1.090e-02 |
| 4 | `siva2022` | 26 | 5.791e-04 | 3.555e-05 | thresholded rise-decay | 5.045e-02 | 6.621e-02 |

These values are useful as a sanity check after rerunning `run_all_cases`.

## Recommended Workflows

### Full Default Run

```matlab
main
```

Use this when you want one clean run using the settings in `setting.m`.

### Data Only

```matlab
run_generate_data
```

Use this to inspect the fixed-pivot forward simulation before identification.

### Build Library and Identify

```matlab
run_lib
```

Use this when changing data settings, powers, operator mode, or lambda.

### Fast STLS Rerun

```matlab
run_SELECT_PURE_BREAKAGE
```

Use this after the library exists and you only want to rerun sparse selection and
validation.

### Replot Existing Results

```matlab
run_plot_results
```

Use this after changing figure export settings or post-processing options.

### Run All FYP Cases

```matlab
run_all_cases
```

Use this to regenerate the complete `Cases/` folder and summary table.

## Tuning Notes

### STLS Threshold

The sparsity level is controlled by:

```matlab
cfg.stls.lambda
```

Higher values usually produce fewer active terms but can underfit the kernel. Lower values
usually produce more active terms and can overfit numerical details.

### Candidate Powers

The default broad library is:

```matlab
cfg.library.pows = (-10:0.1:10).';
```

This is expressive but can be highly correlated. For simple sanity checks, a smaller
library can be easier to interpret. For example:

```matlab
cfg.library.pows = (0:0.5:4).';
```

or for a known quadratic test:

```matlab
cfg.library.pows = 2;
```

### Time Derivative Mode

Use exact derivatives from the data generator:

```matlab
cfg.library.utMode = 'exact';
```

Use finite differences from trajectory snapshots:

```matlab
cfg.library.utMode = 'fd';
```

The exact mode is cleaner for synthetic generated data. Finite difference mode is closer
to a practical data-only identification setting.

### Operator Mode

For direct fixed-pivot count matching:

```matlab
cfg.library.operatorMode = 'pbe';
```

For continuous-density analytic comparison:

```matlab
cfg.library.operatorMode = 'analytic';
```

The current default uses `analytic`, but the data generator itself is fixed-pivot.

## Difference From Full PBE-SPOT

This package:

- assumes the mechanism is pure breakage;
- does not search growth, aggregation, or combined models;
- uses fixed-pivot generated data;
- identifies only the breakage-rate kernel `Gamma(x)`;
- uses a non-integer power library;
- validates by re-simulating the pure-breakage fixed-pivot PBE;
- adds compact post-processing models for easier interpretation.

The supervisor reference framework:

- searches multiple PBE mechanism types;
- uses broader candidate systems;
- includes growth and aggregation structures;
- uses a different breakage library design.

## Troubleshooting

### Missing Library File

If `run_SELECT_PURE_BREAKAGE.m` reports that the library is missing, run:

```matlab
run_lib
```

or:

```matlab
main
```

### Missing Result File

If plotting reports that the result file is missing, run:

```matlab
main
```

### Data Keeps Regenerating

Check:

```matlab
cfg.data.forceRegenerate
```

If it is `true`, data are regenerated every run. Set it to `false` if you want to reuse a
compatible saved data file.

The helper `ensure_pure_breakage_data.m` also regenerates data automatically when it
detects stale settings, including changes to kernel mode, grid mode, daughter mode,
initial condition, `N`, `Nt`, `tEnd`, or `xmax`.

### Too Many Active Terms

Try increasing:

```matlab
cfg.stls.lambda
```

or narrowing:

```matlab
cfg.library.pows
```

### Poor Post-Processed Fit

The post-processing step fits a compact model to the STLS curve. If the STLS kernel is
oscillatory or uses many correlated powers, the compact model may not match perfectly.
Check:

```matlab
figures/06_stls_power_coefficients.png
figures/07_kernel_postprocess.png
```

and compare:

```matlab
relErr_gamma_stls
relErr_gamma_post
relErr_traj_stls
relErr_traj_post
```

### Figure Export Problems

The plotting functions use `exportgraphics` and fall back to `saveas` where possible.
If MATLAB batch mode or graphics drivers cause export issues, run plotting from the MATLAB
Desktop.

## Suggested FYP Run Order

For a final reproducible run:

```matlab
clear; clc; close all
run_all_cases
```

Then inspect:

```text
Cases/all_case_summary.csv
Cases/<mode>/figures/
```

For a single detailed case:

```matlab
edit setting.m
main
```

Then inspect:

```text
results/stls_pbe_breakage_results.mat
results/kernel_postprocess_results.mat
figures/
```

