% MAIN Run the full pure-breakage SPOT workflow.
%
% Change run settings in setting.m. This script intentionally stays small
% so the workflow does not drift across multiple entry points.

clear; clc
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);

try
    opts = struct('name', 'main workflow', ...
        'generateData', true, ...
        'buildLibrary', true, ...
        'runIdentification', true, ...
        'runPostprocess', true, ...
        'runPlots', true);

    workflow = run_pure_breakage_workflow(cfg, opts);
    fprintf('[Timing] Total workflow: %.2f s\n', toc(totalTimer));

    if workflow.success
        fprintf('\nPure-breakage identification complete.\n');
        for i = 1:numel(workflow.results)
            fprintf('Result (%s): %s\n', workflow.results(i).mode, workflow.results(i).resultFile);
        end
    end
catch ME
    rethrow(ME);
end
