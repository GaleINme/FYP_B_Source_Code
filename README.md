# Pure Breakage SPOT Final

This folder contains the cleaned final FYP code package for pure-breakage population balance equation identification.

The workflow follows the same broad idea as PBE-SPOT:

1. Generate or load fixed-pivot population balance data.
2. Construct a candidate library for the right-hand side.
3. Use Brunton sequential threshold least squares, `sparsifyDynamics2015.m`, to obtain a sparse model.
4. Re-simulate the fixed-pivot PBE with the identified breakage kernel.
5. Compare the identified kernel and trajectories against the known synthetic truth.

Unlike the full PBE-SPOT framework, this package assumes the mechanism is pure breakage. It does not search over growth, aggregation, or combined PBE mechanisms.

## Folder Structure

```text
Pure_Breakage_SPOT_Final/
  main.m
  setting.m
  run_generate_data.m
  run_lib.m
  run_SELECT_PURE_BREAKAGE.m
  run_plot_results.m
  data files/
    pure_breakage_data.mat
  results/
    stls_pbe_breakage_results.mat
    kernel_postprocess_results.mat
  utils/
    build_pure_breakage_system.m
    SELECT_PURE_BREAKAGE.m
    simplify_identified_kernel.m
    validate_pure_breakage_solution.m
    generate_pure_breakage_data.m
    detect_identification_domain.m
    print_identified_kernel.m
    plot_pure_breakage_results.m
    sparsifyDynamics2015.m
```

## Main Scripts

`setting.m`

Central settings file for the final workflow. Edit this file to adjust data generation, kernel mode, grid mode, daughter mode, library powers, STLS lambda, plotting/export options, and post-processing options.

`main.m`

Runs the full final workflow in one pass: generate/load data, build the library, identify the sparse STLS breakage rate kernel, post-process the kernel into a compact interpretable model, and export plots. If the saved data file does not match `setting.m`, it is regenerated automatically.

`run_generate_data.m`

Generates fixed-pivot pure-breakage data and saves it to `data files/pure_breakage_data.mat`.
The clean package uses `N = 2000` pivots, `Nt = 100` time snapshots, a monodisperse initial condition, a power-law breakage kernel, and a uniform daughter distribution by default. The uniform daughter distribution matches the continuous integral recovery library.
In fixed pivot, monodisperse means all particles are concentrated at one pivot, so the initial condition is spike-like. For a bell-shaped initial condition, set `opts.initialMode = 'normal'` or `opts.initialMode = 'smooth'` in `run_generate_data.m`.

`run_lib.m`

Builds a fixed-pivot PBE-to-PBE pure-breakage library from `pure_breakage_data.mat`, runs STLS, validates the identified kernel, saves the result file, prints the final kernel expression, and runs the post-processing fit.

`run_SELECT_PURE_BREAKAGE.m`

Runs STLS again using the pre-constructed library saved by `run_lib.m`. This is the quick rerun script, similar in spirit to the supervisor code's `run_SELECT_PBE.m`.

`run_plot_results.m`

Regenerates the final diagnostic plots and post-processed kernel plot from the saved result file. The figures are exported to the `figures` folder.
For PNG export, run this from the MATLAB Desktop. In command-line batch mode, the script still checks the plotting code but skips export to avoid graphics-driver crashes.
The plotting script includes both number density snapshots and normalized number fraction snapshots.

`utils/simplify_identified_kernel.m`

Post-processes the identified non-integer STLS kernel into a smaller interpretable rate-kernel model. It saves `results/kernel_postprocess_results.mat` and exports `figures/08_kernel_postprocess.png`.

`utils/validate_postprocessed_kernel.m`

Re-simulates the fixed-pivot PBE using the post-processed rate kernel. It appends `Gamma_post`, `N_post`, `relErr_gamma_post`, and `relErr_traj_post` to `results/stls_pbe_breakage_results.mat`, then prints the post-processed PBE trajectory error.

## Method Summary

The fixed-pivot forward model is:

```matlab
dN/dt = B * diag(Gamma) * N - diag(Gamma) * N
```

For identification, the default library now uses the same fixed-pivot PBE form as the data generator:

```matlab
dN/dt = B * diag(Gamma) * N - diag(Gamma) * N
```

With a kernel expansion this becomes the regression:

```matlab
dN/dt = sum_k Xi_k * ((B - I) * diag(N) * phi_k(x))
```

where:

```matlab
phi_k(x) = (x / xmax)^p_k
```

This is the PBE-to-PBE setting: the observed fixed-pivot PBE derivative `dN/dt` is fitted by fixed-pivot PBE candidate operators. The code can still run a continuous-density comparison by setting `operatorMode = 'analytic'` in `run_lib.m`:

```matlab
n_t(x,t) = integral_x^xmax (2/y) Gamma(y)n(y,t) dy - Gamma(x)n(x,t)
```

The breakage kernel is represented as a sparse non-integer power expansion:

```matlab
Gamma(x) = sum_k Xi_k * (x / xmax)^p_k
```

where the default library uses:

```matlab
pows = 2;
```

This default is the identifiable monodisperse power-law sanity check. A broad non-integer library such as `(-10:0.5:10).'` can be used with richer/smoother data, but with a single monodisperse spike many different kernels can reproduce nearly the same trajectory.

## Difference From Full PBE-SPOT

Both this work and the supervisor reference code use fixed-pivot-generated PBE data and Brunton STLS. The key differences are:

- The supervisor PBE-SPOT code searches growth, breakage, aggregation, and combined systems.
- This package assumes pure breakage only.
- The supervisor breakage library uses integer and reciprocal integer powers.
- This package uses a non-integer power library to identify `Gamma(x)`.
- This package validates the identified kernel by re-simulating the fixed-pivot pure-breakage model.

## Recommended Run Order

Run from inside `Pure_Breakage_SPOT_Final`:

```matlab
edit setting.m
main
```

To run the workflow in smaller steps:

```matlab
run_generate_data
run_lib
```

After `run_lib` has saved `data files/pure_breakage_library.mat`, the quick rerun is:

```matlab
run_SELECT_PURE_BREAKAGE
```

To regenerate only the figures:

```matlab
run_plot_results
```
