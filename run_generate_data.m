% RUN_GENERATE_DATA Generate fixed-pivot pure-breakage data only.
%
% Change data settings in setting.m.

clear; clc
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);

try
    cfg = setup_pure_breakage_workflow(cfg, true);
    if cfg.workflow.validateConfig
        validate_pure_breakage_config(cfg, true);
    end

    stageTimer = tic;
    generate_pure_breakage_data( ...
        cfg.data.kernelMode, cfg.data.gridMode, cfg.data.daughterMode, cfg.data.opts);
    fprintf('[Timing] Generate data: %.2f s\n', toc(stageTimer));
    fprintf('[Timing] Total run_generate_data workflow: %.2f s\n', toc(totalTimer));
catch ME
    if exist('report_pure_breakage_error', 'file')
        report_pure_breakage_error(ME, 'run_generate_data workflow');
    end
    rethrow(ME);
end
