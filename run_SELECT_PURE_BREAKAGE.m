% RUN_SELECT_PURE_BREAKAGE Re-run STLS using an existing library file.
%
% Use this after main.m or run_lib.m has built cfg.files.library. The STLS
% lambda and normalization modes come from setting.m.

clear; clc
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);

try
    opts = struct('name', 'run_SELECT_PURE_BREAKAGE workflow', ...
        'generateData', false, ...
        'buildLibrary', false, ...
        'loadLibrary', true, ...
        'runIdentification', true, ...
        'runPostprocess', true, ...
        'runPlots', true);

    run_pure_breakage_workflow(cfg, opts);
    fprintf('[Timing] Total run_SELECT_PURE_BREAKAGE workflow: %.2f s\n', toc(totalTimer));
catch ME
    rethrow(ME);
end
