# Pure Breakage SPOT Final

MATLAB workflow for identifying pure-breakage population balance equation (PBE)
breakage-rate kernels from fixed-pivot simulation data using sparse regression.

This repository is a focused version of the broader PBE-SPOT idea. Instead of
searching across growth, aggregation, breakage, and mixed mechanisms, this code assumes
the mechanism is pure breakage and identifies only the breakage-rate kernel
`Gamma(x)`.

## What The Workflow Does

The full workflow is:

1. Generate synthetic pure-breakage fixed-pivot PBE data.
2. Build a candidate library of pure-breakage operators.
3. Identify a sparse kernel using sequential threshold least squares (STLS).
4. Re-simulate the PBE using the identified STLS kernel.
5. Fit a simpler post-processed kernel to the STLS result.
6. Re-simulate the PBE using the post-processed kernel.
7. Export IEEE-style paper figures and summary metrics.

The STLS kernel is represented as a sparse non-integer power expansion:

```matlab
Gamma(x) = sum_k Xi_k * (x / xmax)^p_k
```

The powers `p_k` are configured in `setting.m`.

## Repository Layout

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
    plot_pure_breakage_results_paper.m
    print_identified_kernel.m
    SELECT_PURE_BREAKAGE.m
    simplify_identified_kernel.m
    sparsifyDynamics2015.m
    validate_postprocessed_kernel.m
    validate_pure_breakage_solution.m

  data files/              default single-case data and library
  results/                 default single-case STLS and postprocess results
  figures/                 legacy/default helper figures
  plot fig/                editable paper figures, grouped by case
  plot png/                600 dpi paper PNG figures, grouped by case
  Cases/                   four-case FYP runs and summary table
```

Generated folders are created automatically by the scripts.

## Requirements

- MATLAB.
- Standard MATLAB ODE, optimization, and plotting functionality.
- The workflow uses functions such as `ode15s`, `fminsearch`, `smoothdata`,
  `savefig`, and `print`.

No external MATLAB toolbox API is intentionally required by the core workflow.

Run scripts from the repository root, or let the scripts reset to the root through
`setting.m`:

```matlab
cd 'Pure_Breakage_SPOT_Final'
```

## Quick Start

Run the complete default single-case workflow:

```matlab
main
```

Run all four FYP cases:

```matlab
run_all_cases
```

Regenerate post-processing and paper figures from existing default results:

```matlab
run_plot_results
```

## Main Settings

All central settings are in:

```matlab
setting.m
```

Current default data settings:

```matlab
cfg.data.forceRegenerate = true;
cfg.data.kernelMode = 'siva2022';
cfg.data.gridMode = 'uniform';
cfg.data.daughterMode = 'uniform';

cfg.data.opts.N = 2000;
cfg.data.opts.Nt = 100;
cfg.data.opts.tEnd = 5;
cfg.data.opts.xmax = 2500e-6;
cfg.data.opts.initialPosition = 0.75 * cfg.data.opts.xmax;
cfg.data.opts.initialWidth = 0.08 * cfg.data.opts.xmax;
cfg.data.opts.initialNumberDensity = 16000;
```

Current library and STLS settings:

```matlab
cfg.library.pows = (-10:0.1:10).';
cfg.library.utMode = 'exact';
cfg.library.snapshotStride = 1;
cfg.library.operatorMode = 'analytic';
cfg.stls.lambda = 0.5;
```

Current post-processing and plotting settings:

```matlab
cfg.postprocess.enabled = true;
cfg.postprocess.resimulatePBE = true;
cfg.postprocess.nFit = 10000;

cfg.plot.enabled = true;
cfg.plot.export = true;
```

Available kernel modes:

| Mode | Description |
|---|---|
| `powerlaw` | Fractional power-law kernel |
| `powerlaw2` | Quadratic power-law kernel |
| `lit1` | Martinez-Bazan-style turbulent breakage kernel |
| `siva2022` | Siva et al. droplet breakage kernel |

## Main Scripts

### `main.m`

Runs one full workflow using `setting.m`:

1. Generate or load data.
2. Build the library.
3. Run STLS identification.
4. Print the sparse kernel.
5. Fit the post-processed kernel.
6. Validate the post-processed kernel by PBE re-simulation.
7. Export paper figures to `plot fig/` and `plot png/`.

Default outputs:

```text
data files/pure_breakage_data.mat
data files/pure_breakage_library.mat
results/stls_pbe_breakage_results.mat
results/kernel_postprocess_results.mat
plot fig/<case>/
plot png/<case>/
```

### `run_generate_data.m`

Generates only the fixed-pivot data file:

```text
data files/pure_breakage_data.mat
```

Use this to inspect the forward simulation before identification.

### `run_lib.m`

Runs data generation/loading, library construction, STLS identification,
post-processing, validation, and plotting. This mirrors an older `run_lib` style but is
restricted to pure breakage.

### `run_SELECT_PURE_BREAKAGE.m`

Runs STLS using an existing library:

```text
data files/pure_breakage_library.mat
```

Use this after the library has already been built and you only want to rerun sparse
selection, validation, post-processing, and plotting.

### `run_plot_results.m`

Regenerates post-processing validation and paper figures from the saved default result
file:

```text
results/stls_pbe_breakage_results.mat
```

If post-processed validation is enabled, this script also needs:

```text
data files/pure_breakage_library.mat
```

### `run_all_cases.m`

Runs all four FYP cases and writes per-case data, library, results, and paper figures.

| Case | Folder | Mode | `xmax` | `tEnd` |
|---:|---|---|---:|---:|
| 1 | `Cases/powerlaw/` | `powerlaw` | `1` | `0.1` |
| 2 | `Cases/powerlaw2/` | `powerlaw2` | `1` | `10` |
| 3 | `Cases/lit1/` | `lit1` | `2500e-6` | automatic |
| 4 | `Cases/siva2022/` | `siva2022` | `2500e-6` | `5` |

The script writes:

```text
Cases/<mode>/data/
Cases/<mode>/results/
Cases/<mode>/figures/
plot fig/<mode>/
plot png/<mode>/
Cases/all_case_summary.mat
Cases/all_case_summary.csv
```

### `run_extrapolate_postprocess_kernel.m`

Compares the post-processed compact kernel against the true kernel beyond the original
grid. This is mainly for checking extrapolation behavior of the simplified expression.

## Mathematical Model

The fixed-pivot pure-breakage model is:

```matlab
dN/dt = B * diag(Gamma) * N - diag(Gamma) * N
```

where:

- `N` is the vector of particle counts.
- `B` is the fixed-pivot daughter redistribution matrix.
- `Gamma(x)` is the breakage-rate kernel.
- `B * diag(Gamma) * N` is the birth term.
- `diag(Gamma) * N` is the death term.

The data generator forms:

```matlab
A_true = B * diag(Gamma_true) - diag(Gamma_true)
dN/dt = A_true * N
```

and integrates the trajectory with `ode15s`.

## Regression Library

The candidate kernel basis is:

```matlab
phi_k(x) = (x / xmax)^p_k
Gamma(x) = sum_k Xi_k * phi_k(x)
```

The library is built by:

```matlab
utils/build_pure_breakage_system.m
```

The default operator mode is:

```matlab
cfg.library.operatorMode = 'analytic';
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

The thresholded least-squares routine is:

```matlab
utils/sparsifyDynamics2015.m
```

Important saved result fields include:

```matlab
Xi
Gamma_stls
N_stls
mass_stls
relResid_stls
relErr_gamma_stls
relErr_traj_stls
nActive
validRows
```

The printed sparse expression is generated by:

```matlab
utils/print_identified_kernel.m
```

## Identification Domain

The valid identification rows are selected by:

```matlab
utils/detect_identification_domain.m
```

The domain avoids rows where the kernel or trajectory information is inactive,
near-zero, or numerically unreliable. The selected rows are saved as:

```matlab
validRows
```

## Post-Processing

The sparse STLS kernel can be accurate but hard to interpret because it may contain many
non-integer powers. The post-processing step fits compact candidate models to the STLS
curve:

```matlab
utils/simplify_identified_kernel.m
```

Candidate model families include:

- constant
- power law
- thresholded power rise
- thresholded rise-decay
- lognormal peak
- exponential decay

The selected compact model is saved to:

```text
results/kernel_postprocess_results.mat
```

and appended to the STLS result file as fields such as:

```matlab
Gamma_post
N_post
mass_post
relErr_gamma_post
relErr_traj_post
postKernel
postValidation
```

## Paper Figures

The main figure exporter is:

```matlab
utils/plot_pure_breakage_results_paper.m
```

The compatibility wrapper:

```matlab
utils/plot_pure_breakage_results.m
```

also redirects to the paper plotter.

Paper figures are exported to:

```text
plot fig/<case>/
plot png/<case>/
```

Each case has six figures:

| File | Content | Size |
|---|---|---|
| `01_kernel_comparison` | Fixed-pivot kernel, STLS kernel, post-processed kernel | IEEE single column |
| `02_number_density_distribution` | Six time snapshots of the distribution | IEEE page wide |
| `03_number_density_distribution_subplots` | Six snapshot subplots with Data, STLS, and Post | IEEE page wide |
| `04_normalized_first_moment_error` | Normalized first moment error | IEEE single column |
| `05_trajectory_error` | Relative trajectory error | IEEE single column |
| `06_stls_power_coefficients` | Active STLS power coefficients | IEEE single column |

PNG export settings:

```text
Single-column figures: 3.5 in wide, 600 dpi
Page-wide figures:    7.16 in wide, 600 dpi
```

Current visual conventions:

- Data / fixed-pivot result: solid black line where compared directly.
- STLS result: dotted blue line.
- Post-processed result: dashed orange line.
- Ticks point inward.
- Minor ticks are enabled between major ticks.
- Gridlines are off.
- Legends have no border.
- `powerlaw` uses `Particle size, x (mm)` on distribution figures.
- Micrometre-scale cases use `Particle size, x (\mum)`.

## Generated MAT Files

### Data file

```text
data files/pure_breakage_data.mat
Cases/<mode>/data/pure_breakage_data_<mode>.mat
```

Typical fields:

```matlab
x
xh
Delta
tspan
N0
B
A_true
Gamma_true
N_num
N_dot
mass_true
kernelMode
kernelParams
```

### Library file

```text
data files/pure_breakage_library.mat
Cases/<mode>/data/pure_breakage_library_<mode>.mat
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

### Result file

```text
results/stls_pbe_breakage_results.mat
Cases/<mode>/results/stls_pbe_breakage_results_<mode>.mat
```

Typical fields:

```matlab
x
tspan
N_num
Gamma_true
Gamma_stls
Gamma_post
N_stls
N_post
mass_true
mass_stls
mass_post
Xi
pows
relErr_gamma_stls
relErr_gamma_post
relErr_traj_stls
relErr_traj_post
validRows
postKernel
postValidation
```

## Current Four-Case Summary

The current `Cases/all_case_summary.csv` reports:

| Case | Mode | Active terms | STLS kernel error | STLS max traj. error | Post model | Post kernel error | Post max traj. error |
|---:|---|---:|---:|---:|---|---:|---:|
| 1 | `powerlaw` | 26 | 7.091e-04 | 7.185e-04 | power law | 3.996e-05 | 5.776e-05 |
| 2 | `powerlaw2` | 26 | 2.983e-05 | 6.269e-08 | power law | 1.455e-05 | 4.774e-05 |
| 3 | `lit1` | 91 | 1.711e-02 | 1.139e-02 | thresholded rise-decay | 2.944e-02 | 1.090e-02 |
| 4 | `siva2022` | 26 | 5.791e-04 | 3.555e-05 | thresholded rise-decay | 5.049e-02 | 6.524e-02 |

Use these values as a sanity check after rerunning `run_all_cases`.

## Recommended Run Order

For the final reproducible four-case run:

```matlab
clear; clc; close all
run_all_cases
```

Then inspect:

```text
Cases/all_case_summary.csv
plot png/<mode>/
plot fig/<mode>/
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
plot png/<case>/
plot fig/<case>/
```

## Troubleshooting

### Missing library file

If `run_SELECT_PURE_BREAKAGE.m` reports a missing library, run:

```matlab
run_lib
```

or:

```matlab
main
```

### Missing result file

If plotting reports a missing result file, run:

```matlab
main
```

### Data keeps regenerating

Check:

```matlab
cfg.data.forceRegenerate
```

If it is `true`, data are regenerated on each run. Set it to `false` to reuse a
compatible saved data file.

### Too many active STLS terms

Increase:

```matlab
cfg.stls.lambda
```

or narrow the candidate power library:

```matlab
cfg.library.pows = (0:0.5:4).';
```

### Poor post-processed fit

Compare the STLS and post-processed metrics:

```matlab
relErr_gamma_stls
relErr_gamma_post
relErr_traj_stls
relErr_traj_post
```

Also inspect:

```text
plot png/<case>/01_kernel_comparison.png
plot png/<case>/06_stls_power_coefficients.png
```

### Figure export issues

Paper PNG figures are exported using MATLAB `print -dpng -r600`. If export behaves
differently in batch mode, rerun `run_plot_results` from MATLAB Desktop.

