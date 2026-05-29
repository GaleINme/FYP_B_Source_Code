% RUN_LIB Full library construction and STLS identification workflow.
%
% Kept for compatibility with older PBE-SPOT usage. Change settings in
% setting.m instead of editing this script.

clear; clc
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);

try
    opts = struct('name', 'run_lib workflow', ...
        'generateData', true, ...
        'buildLibrary', true, ...
        'runIdentification', true, ...
        'runPostprocess', true, ...
        'runPlots', true);

    run_pure_breakage_workflow(cfg, opts);
    fprintf('[Timing] Total run_lib workflow: %.2f s\n', toc(totalTimer));
catch ME
    rethrow(ME);
end
