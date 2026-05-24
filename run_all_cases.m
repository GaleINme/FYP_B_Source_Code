%RUN_ALL_CASES Generate data, results, and figures for all four FYP cases.

clear; clc; close all

cfg0 = setting();
cd(cfg0.rootDir);
addpath(cfg0.dirs.utils);
addpath(cfg0.dirs.data);
addpath(cfg0.dirs.results);

casesRoot = fullfile(cfg0.rootDir, 'Cases');
if ~isfolder(casesRoot), mkdir(casesRoot); end

caseCfg = struct([]);

caseCfg(1).mode = 'powerlaw';
caseCfg(1).label = 'Case 1: fractional power-law kernel';
caseCfg(1).tEnd = 0.1;
caseCfg(1).xmax = 1;
caseCfg(1).initialPositionFactor = 0.5;
caseCfg(1).initialWidthFactor = 0.04;
caseCfg(1).initialNumberDensity = 16000;

caseCfg(2).mode = 'powerlaw2';
caseCfg(2).label = 'Case 2: quadratic power-law kernel';
caseCfg(2).tEnd = 10;
caseCfg(2).xmax = 1;
caseCfg(2).initialPositionFactor = 0.5;
caseCfg(2).initialWidthFactor = 0.04;
caseCfg(2).initialNumberDensity = 16000;

caseCfg(3).mode = 'lit1';
caseCfg(3).label = 'Case 3: Martinez-Bazan turbulent breakage kernel';
caseCfg(3).tEnd = [];
caseCfg(3).xmax = 2500e-6;
caseCfg(3).initialPositionFactor = 0.75;
caseCfg(3).initialWidthFactor = 0.08;
caseCfg(3).initialNumberDensity = 16000;

caseCfg(4).mode = 'siva2022';
caseCfg(4).label = 'Case 4: Siva et al. droplet breakage kernel';
caseCfg(4).tEnd = 5;
caseCfg(4).xmax = 2500e-6;
caseCfg(4).initialPositionFactor = 0.75;
caseCfg(4).initialWidthFactor = 0.08;
caseCfg(4).initialNumberDensity = 16000;

summary = struct([]);

for c = 1:numel(caseCfg)
    thisCase = caseCfg(c);
    fprintf('\n\n==================== %s ====================\n', thisCase.label);

    cfg = setting();
    caseDir = fullfile(casesRoot, thisCase.mode);
    dataDir = fullfile(caseDir, 'data');
    resultsDir = fullfile(caseDir, 'results');
    figuresDir = fullfile(caseDir, 'figures');
    if ~isfolder(dataDir), mkdir(dataDir); end
    if ~isfolder(resultsDir), mkdir(resultsDir); end
    if ~isfolder(figuresDir), mkdir(figuresDir); end

    cfg.dirs.data = dataDir;
    cfg.dirs.results = resultsDir;
    cfg.dirs.figures = figuresDir;
    cfg.dirs.plotFig = fullfile(cfg0.dirs.plotFig, thisCase.mode);
    cfg.dirs.plotPng = fullfile(cfg0.dirs.plotPng, thisCase.mode);
    cfg.files.data = fullfile(dataDir, sprintf('pure_breakage_data_%s.mat', thisCase.mode));
    cfg.files.library = fullfile(dataDir, sprintf('pure_breakage_library_%s.mat', thisCase.mode));
    cfg.files.result = fullfile(resultsDir, sprintf('stls_pbe_breakage_results_%s.mat', thisCase.mode));

    cfg.data.forceRegenerate = true;
    cfg.data.kernelMode = thisCase.mode;
    cfg.data.opts.tEnd = thisCase.tEnd;
    cfg.data.opts.xmax = thisCase.xmax;
    cfg.data.opts.initialPosition = thisCase.initialPositionFactor * cfg.data.opts.xmax;
    cfg.data.opts.initialWidth = thisCase.initialWidthFactor * cfg.data.opts.xmax;
    cfg.data.opts.initialNumberDensity = thisCase.initialNumberDensity;
    cfg.data.opts.makePlots = false;
    cfg.data.opts.saveFileName = cfg.files.data;

    ensure_pure_breakage_data(cfg);
    [Ut, R_bkg, rhs_des_bkg, identity_bkg, lib] = build_pure_breakage_system( ...
        cfg.files.data, cfg.library.pows, cfg.library.utMode, ...
        cfg.library.snapshotStride, cfg.library.operatorMode);

    lambda_STLS = cfg.stls.lambda;
    pows = cfg.library.pows;
    utMode = cfg.library.utMode;
    snapshotStride = lib.snapshotStride;
    operatorMode = cfg.library.operatorMode;
    save(cfg.files.library, ...
        'Ut', 'R_bkg', 'rhs_des_bkg', 'identity_bkg', 'lib', ...
        'pows', 'lambda_STLS', 'utMode', 'snapshotStride', 'operatorMode', '-v7.3');

    SELECT_PURE_BREAKAGE( ...
        Ut, R_bkg, rhs_des_bkg, identity_bkg, lib, lambda_STLS, cfg.files.result);

    post = simplify_identified_kernel( ...
        cfg.files.result, cfg.dirs.figures, false, cfg.postprocess.nFit);
    postValidation = validate_postprocessed_kernel(lib, post, cfg.files.result);
    plot_pure_breakage_results_paper( ...
        cfg.files.result, cfg0.dirs.plotFig, cfg0.dirs.plotPng, thisCase.mode, cfg.plot.export);

    S = load(cfg.files.result, 'relErr_gamma_stls', 'relErr_traj_stls', ...
        'relErr_gamma_post', 'relErr_traj_post', 'nActive', 'relResid_stls', ...
        'validRows', 'x', 'kernelMode', 'kernelParams', 'mass_true', 'mass_stls', ...
        'mass_post', 'Xi', 'pows', 'tspan');

    active = abs(S.Xi(:)) > cfg.output.kernelPrintThreshold;

    summary(c).caseNumber = c;
    summary(c).caseLabel = thisCase.label;
    summary(c).kernelMode = thisCase.mode;
    summary(c).caseDir = caseDir;
    summary(c).dataFile = cfg.files.data;
    summary(c).libraryFile = cfg.files.library;
    summary(c).resultFile = cfg.files.result;
    summary(c).figureDir = cfg.dirs.figures;
    summary(c).plotFigDir = cfg.dirs.plotFig;
    summary(c).plotPngDir = cfg.dirs.plotPng;
    summary(c).xmax = thisCase.xmax;
    summary(c).tEndRequested = thisCase.tEnd;
    summary(c).tEndActual = S.tspan(end);
    summary(c).initialPosition = cfg.data.opts.initialPosition;
    summary(c).initialWidth = cfg.data.opts.initialWidth;
    summary(c).initialNumberDensity = cfg.data.opts.initialNumberDensity;
    summary(c).nActive = S.nActive;
    summary(c).regressionResidual = S.relResid_stls;
    summary(c).stlsKernelError = S.relErr_gamma_stls;
    summary(c).stlsMaxTrajectoryError = max(S.relErr_traj_stls);
    summary(c).stlsFinalTrajectoryError = S.relErr_traj_stls(end);
    summary(c).postModel = post.name;
    summary(c).postExpression = post.expression;
    summary(c).postFitErrorToStls = post.relerr;
    summary(c).postKernelError = S.relErr_gamma_post;
    summary(c).postMaxTrajectoryError = max(S.relErr_traj_post);
    summary(c).postFinalTrajectoryError = S.relErr_traj_post(end);
    summary(c).validXMin = S.x(S.validRows(1));
    summary(c).validXMax = S.x(S.validRows(end));
    summary(c).validXMin_um = 1e6 * summary(c).validXMin;
    summary(c).validXMax_um = 1e6 * summary(c).validXMax;
    summary(c).trueMaxMassDrift = max(abs(S.mass_true - S.mass_true(1)));
    summary(c).stlsMaxMassDrift = max(abs(S.mass_stls - S.mass_stls(1)));
    summary(c).postMaxMassDrift = postValidation.maxMassDrift_post;
    summary(c).activePowers = S.pows(active);
    summary(c).activeCoefficients = S.Xi(active);
end

summaryFile = fullfile(casesRoot, 'all_case_summary.mat');
save(summaryFile, 'summary', '-v7.3');

csvFile = fullfile(casesRoot, 'all_case_summary.csv');
write_summary_csv(summary, csvFile);

fprintf('\n\nSummary table\n');
fprintf('%-10s %-4s %-10s %-10s %-10s %-10s %-22s\n', ...
    'Mode', 'Act', 'EgamSTLS', 'EtrajSTLS', 'EgamPost', 'EtrajPost', 'Post model');
for c = 1:numel(summary)
    fprintf('%-10s %-4d %-10.3e %-10.3e %-10.3e %-10.3e %-22s\n', ...
        summary(c).kernelMode, summary(c).nActive, summary(c).stlsKernelError, ...
        summary(c).stlsMaxTrajectoryError, summary(c).postKernelError, ...
        summary(c).postMaxTrajectoryError, summary(c).postModel);
end
fprintf('\nSaved %s\n', summaryFile);
fprintf('Saved %s\n', csvFile);

function write_summary_csv(summary, csvFile)
fid = fopen(csvFile, 'w');
if fid < 0
    error('Could not open "%s" for writing.', csvFile);
end
cleanupObj = onCleanup(@() fclose(fid));

fprintf(fid, ['case_number,kernel_mode,xmax,t_end,initial_position,initial_width,' ...
    'active_terms,regression_residual,stls_kernel_error,stls_max_trajectory_error,' ...
    'post_model,post_fit_error_to_stls,post_kernel_error,post_max_trajectory_error,' ...
    'true_max_mass_drift,stls_max_mass_drift,post_max_mass_drift,valid_x_min,valid_x_max\n']);

for i = 1:numel(summary)
    s = summary(i);
    fprintf(fid, '%d,%s,%.16g,%.16g,%.16g,%.16g,%d,%.16g,%.16g,%.16g,%s,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g\n', ...
        s.caseNumber, s.kernelMode, s.xmax, s.tEndActual, s.initialPosition, ...
        s.initialWidth, s.nActive, s.regressionResidual, s.stlsKernelError, ...
        s.stlsMaxTrajectoryError, quote_csv(s.postModel), s.postFitErrorToStls, ...
        s.postKernelError, s.postMaxTrajectoryError, s.trueMaxMassDrift, ...
        s.stlsMaxMassDrift, s.postMaxMassDrift, s.validXMin, s.validXMax);
end
end

function out = quote_csv(str)
str = char(str);
str = strrep(str, '"', '""');
out = ['"', str, '"'];
end
