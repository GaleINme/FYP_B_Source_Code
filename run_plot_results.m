% Plot and export the final pure-breakage identification results.

clear; clc; close all
totalTimer = tic;
cfg = setting();
cd(cfg.rootDir);

addpath(cfg.dirs.utils);
addpath(cfg.dirs.results);
if ~isfolder(cfg.dirs.figures), mkdir(cfg.dirs.figures); end
if ~isfolder(cfg.dirs.plotFig), mkdir(cfg.dirs.plotFig); end
if ~isfolder(cfg.dirs.plotPng), mkdir(cfg.dirs.plotPng); end

if cfg.postprocess.enabled
    stageTimer = tic;
    post = simplify_identified_kernel( ...
        cfg.files.result, cfg.dirs.figures, false, cfg.postprocess.nFit);
    fprintf('[Timing] Post-process kernel: %.2f s\n\n', toc(stageTimer));
    if cfg.postprocess.resimulatePBE
        if ~isfile(cfg.files.library)
            error('"%s" not found. Run run_lib.m first to build the pure-breakage library.', cfg.files.library);
        end
        stageTimer = tic;
        load(cfg.files.library, 'lib');
        fprintf('[Timing] Load library: %.2f s\n\n', toc(stageTimer));
        stageTimer = tic;
        validate_postprocessed_kernel(lib, post, cfg.files.result);
        fprintf('[Timing] Post-processed PBE validation: %.2f s\n\n', toc(stageTimer));
    end
end
if cfg.plot.enabled
    stageTimer = tic;
    plot_pure_breakage_results_paper(cfg.files.result, cfg.dirs.plotFig, cfg.dirs.plotPng, [], cfg.plot.export);
    fprintf('[Timing] Plot results: %.2f s\n\n', toc(stageTimer));
end
fprintf('[Timing] Total run_plot_results workflow: %.2f s\n', toc(totalTimer));
