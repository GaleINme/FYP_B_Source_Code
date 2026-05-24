% MAIN Run the full pure-breakage SPOT workflow in one pass.

clear; clc; close all
totalTimer = tic;

cfg = setting();
cd(cfg.rootDir);

addpath(cfg.dirs.utils);
addpath(cfg.dirs.data);
addpath(cfg.dirs.results);

if ~isfolder(cfg.dirs.data), mkdir(cfg.dirs.data); end
if ~isfolder(cfg.dirs.results), mkdir(cfg.dirs.results); end
if ~isfolder(cfg.dirs.figures), mkdir(cfg.dirs.figures); end
if ~isfolder(cfg.dirs.plotFig), mkdir(cfg.dirs.plotFig); end
if ~isfolder(cfg.dirs.plotPng), mkdir(cfg.dirs.plotPng); end

%% 1) Generate fixed-pivot pure-breakage data
stageTimer = tic;
ensure_pure_breakage_data(cfg);
fprintf('[Timing] Generate/load data: %.2f s\n\n', toc(stageTimer));

%% 2) Build the pure-breakage library
stageTimer = tic;
[Ut, R_bkg, rhs_des_bkg, identity_bkg, lib] = build_pure_breakage_system( ...
    cfg.files.data, cfg.library.pows, cfg.library.utMode, ...
    cfg.library.snapshotStride, cfg.library.operatorMode);
fprintf('[Timing] Build library: %.2f s\n\n', toc(stageTimer));

stageTimer = tic;
lambda_STLS = cfg.stls.lambda;
pows = cfg.library.pows;
utMode = cfg.library.utMode;
snapshotStride = lib.snapshotStride;
operatorMode = cfg.library.operatorMode;
save(cfg.files.library, ...
    'Ut', 'R_bkg', 'rhs_des_bkg', 'identity_bkg', 'lib', ...
    'pows', 'lambda_STLS', 'utMode', 'snapshotStride', 'operatorMode', '-v7.3');
fprintf('[Timing] Save library: %.2f s\n\n', toc(stageTimer));

%% 3) Identify the sparse breakage-rate kernel
stageTimer = tic;
[result, sol, rhs_des_sol] = SELECT_PURE_BREAKAGE( ...
    Ut, R_bkg, rhs_des_bkg, identity_bkg, lib, lambda_STLS, cfg.files.result);
fprintf('[Timing] STLS identification and validation: %.2f s\n\n', toc(stageTimer));

fprintf('\nPure-breakage identification complete.\n');
fprintf('Library file: %s\n', cfg.files.library);
fprintf('Result file : %s\n', cfg.files.result);

%% 4) Print, post-process, and plot final results
stageTimer = tic;
print_identified_kernel(cfg.files.result, cfg.output.kernelPrintThreshold, 'x');
fprintf('[Timing] Print identified kernel: %.2f s\n\n', toc(stageTimer));
if cfg.postprocess.enabled
    stageTimer = tic;
    post = simplify_identified_kernel( ...
        cfg.files.result, cfg.dirs.figures, false, cfg.postprocess.nFit);
    fprintf('[Timing] Post-process kernel: %.2f s\n\n', toc(stageTimer));
    if cfg.postprocess.resimulatePBE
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

fprintf('[Timing] Total workflow: %.2f s\n', toc(totalTimer));
    
