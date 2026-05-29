# Pure Breakage SPOT

MATLAB workflow for identifying pure-breakage population balance equation
(PBE) breakage-rate kernels from fixed-pivot simulation data using sparse
regression.

The code focuses on the pure-breakage case. It generates synthetic PBE data,
builds a breakage-operator candidate library, identifies a sparse STLS kernel,
re-simulates the PBE with the identified kernel, and optionally fits a compact
post-processed kernel.

## Method Summary

The fixed-pivot pure-breakage model is

```matlab
dN/dt = B * diag(Gamma) * N - diag(Gamma) * N
```

where `N` is the particle-count vector, `B` is the daughter redistribution
matrix, and `Gamma(x)` is the breakage-rate kernel.

The STLS kernel is represented as a sparse power expansion:

```matlab
Gamma(x) = sum_k Xi_k * (x / xmax)^p_k
```

The candidate powers `p_k` are configured in `setting.m`.

## Requirements

- MATLAB
- Standard MATLAB numerical and plotting functions such as `ode15s`,
  `fminsearch`, `smoothdata`, `savefig`, and `print`

No external MATLAB package is intentionally required by the core workflow.

## Quick Start

From MATLAB, open the repository root and run:

```matlab
main
```

Run every built-in case:

```matlab
run_all_cases
```

Regenerate post-processing and plots from an existing result file:

```matlab
run_plot_results
```

## Main Workflow

`main.m` runs the default single-case workflow:

1. Validate `setting.m` and report all configuration problems found.
2. Generate or load fixed-pivot PBE data.
3. Build the pure-breakage candidate library.
4. Identify sparse STLS breakage-rate kernels for each configured
   normalization mode.
5. Print the active candidate functions and physical STLS coefficients.
6. Fit compact post-processed kernels.
7. Re-simulate the PBE using post-processed kernels.
8. Optionally export diagnostic figures and a normalization comparison file.

## Configuration

All central settings are in `setting.m`.

Common settings:

```matlab
cfg.data.kernelMode = 'siva2022';
cfg.data.opts.N = 2000;
cfg.data.opts.Nt = 100;
cfg.data.opts.tEnd = 5;
cfg.data.opts.xmax = 2500e-6;
cfg.data.opts.initialNumberDensity = 16000;

cfg.library.pows = (-10:0.1:10).';
cfg.library.operatorMode = 'analytic';
cfg.stls.lambda = 0.5;
cfg.stls.normalizationModes = {'normalized', 'none'};

cfg.validation.maxStlsKernelRelError = Inf;
cfg.postprocess.enabled = true;
cfg.postprocess.resimulatePBE = true;
cfg.plot.enabled = true;
```

`cfg.stls.normalizationModes` controls which STLS variants run:

```matlab
cfg.stls.normalizationModes = {'normalized'};       % Column-normalized STLS only
cfg.stls.normalizationModes = {'none'};             % Non-normalized STLS only
cfg.stls.normalizationModes = {'normalized','none'};% Run both and compare
```

Set validation thresholds to finite values when you want the workflow to fail
on poor results. For example, `cfg.validation.maxStlsTrajectoryRelError = 0.05`
stops the workflow when the maximum trajectory error is above 5%.

Available kernel modes:

| Mode | Description |
|---|---|
| `powerlaw` | Fractional power-law kernel |
| `powerlaw2` | Quadratic power-law kernel |
| `lit1` | Martinez-Bazan-style turbulent breakage kernel |
| `siva2022` | Droplet breakage kernel based on the Siva/Ho form |

## Repository Layout

```text
repo-root/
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
    COMPARE_PURE_BREAKAGE_NORM.m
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
```

Generated output folders are created by the scripts and are ignored by git:

```text
data files/
results/
figures/
plot fig/
plot png/
Cases/
```

## Main Scripts

| Script | Purpose |
|---|---|
| `main.m` | Full default workflow from data generation to validation and plots |
| `run_generate_data.m` | Generate only the default fixed-pivot data file |
| `run_lib.m` | Full workflow using the older library-build script style |
| `run_SELECT_PURE_BREAKAGE.m` | Re-run STLS using an existing library file |
| `run_plot_results.m` | Re-run post-processing, validation, and plots from saved results |
| `run_all_cases.m` | Run all built-in benchmark cases and write a summary table |
| `run_extrapolate_postprocess_kernel.m` | Optional diagnostic for post-processed kernel extrapolation |

All scripts read user-editable values from `setting.m`. The scripts themselves
are intentionally thin wrappers around `utils/run_pure_breakage_workflow.m`.

## Important Outputs

Default single-case outputs:

```text
data files/pure_breakage_data.mat
data files/pure_breakage_library.mat
results/stls_pbe_breakage_results.mat
results/stls_pbe_breakage_results_no_normalization.mat
results/stls_norm_comparison.mat
results/kernel_postprocess_results.mat
results/kernel_postprocess_results_no_normalization.mat
figures/<normalization_mode>/
plot fig/<case>_<normalization_mode>/
plot png/<case>_<normalization_mode>/
```

All-case outputs:

```text
Cases/<mode>/data/
Cases/<mode>/results/
Cases/<mode>/figures/
Cases/all_case_summary.mat
Cases/all_case_summary.csv
```

Important result fields include:

```matlab
Xi
pows
Gamma_true
Gamma_stls
Gamma_post
N_num
N_stls
N_post
relErr_gamma_stls
relErr_gamma_post
relErr_traj_stls
relErr_traj_post
postKernel
postValidation
validRows
```

## STLS Coefficients

`SELECT_PURE_BREAKAGE.m` normalizes candidate-library columns before running
STLS, then converts the selected coefficients back to the physical, non-scaled
`Xi` values saved in the result file when `normalizationMode='normalized'`.
When `normalizationMode='none'`, STLS runs directly on the unscaled library and
saves a separate result file.

`print_identified_kernel.m` prints the active candidate powers and their
non-scaled `Xi` coefficients. The print threshold is controlled by:

```matlab
cfg.output.kernelPrintThreshold
```

For debugging the effect of column normalization, run:

```matlab
COMPARE_PURE_BREAKAGE_NORM
```

The main workflow now also saves `results/stls_norm_comparison.mat` whenever
both normalized and non-normalized modes are configured.

## Post-Processing

The STLS expansion can contain many non-integer powers, so the post-processing
step fits a compact model to the identified STLS kernel.

Candidate compact models include:

- constant
- power law
- thresholded power rise
- thresholded rise-decay
- lognormal peak
- exponential decay

The selected compact model is saved in `results/kernel_postprocess_results.mat`
and appended to the main result file as `postKernel`, `Gamma_post`, `N_post`,
and validation metrics.

## Plotting

Plotting is optional and controlled by:

```matlab
cfg.plot.enabled
cfg.plot.export
```

The current plotter exports diagnostic `.fig` and `.png` files to `plot fig/`
and `plot png/`. These files are intentionally ignored by git because they can
be regenerated from the saved scripts and `.mat` results.

The function name `plot_pure_breakage_results_paper.m` is kept for compatibility
with older scripts, but it can be used simply as the diagnostic plot exporter.

## Troubleshooting

If a script reports a missing library file, run:

```matlab
main
```

If settings validation fails, MATLAB prints every detected problem under
`Configuration errors`. Fix those entries in `setting.m` and run again.

If data keep regenerating on every run, change:

```matlab
cfg.data.forceRegenerate = false;
```

If too many STLS terms are selected, increase `cfg.stls.lambda` or use a
coarser candidate power grid in `cfg.library.pows`.

If the post-processed kernel is poor, compare the saved STLS and post-processed
metrics:

```matlab
relErr_gamma_stls
relErr_gamma_post
relErr_traj_stls
relErr_traj_post
```
