% RUN_PLOT_RESULTS Rebuild post-processing, validation, and figures.
%
% The result files and normalization modes come from setting.m.

clear; clc
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);

try
    opts = struct('name', 'run_plot_results workflow', ...
        'generateData', false, ...
        'buildLibrary', false, ...
        'loadLibrary', cfg.postprocess.enabled && cfg.postprocess.resimulatePBE, ...
        'runIdentification', false, ...
        'runPostprocess', true, ...
        'runPlots', true);

    run_pure_breakage_workflow(cfg, opts);
    fprintf('[Timing] Total run_plot_results workflow: %.2f s\n', toc(totalTimer));
catch ME
    rethrow(ME);
end
