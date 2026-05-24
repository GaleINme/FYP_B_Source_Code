% Generate fixed-pivot pure-breakage data for the final FYP workflow.

clear; clc; close all
totalTimer = tic;
cfg = setting();
cd(cfg.rootDir);

addpath(cfg.dirs.utils);
if ~isfolder(cfg.dirs.data), mkdir(cfg.dirs.data); end

stageTimer = tic;
generate_pure_breakage_data( ...
    cfg.data.kernelMode, cfg.data.gridMode, cfg.data.daughterMode, cfg.data.opts);
fprintf('[Timing] Generate data: %.2f s\n', toc(stageTimer));
fprintf('[Timing] Total run_generate_data workflow: %.2f s\n', toc(totalTimer));
