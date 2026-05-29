% RUN_ALL_CASES Run all built-in pure-breakage benchmark cases.
%
% Case definitions, normalization modes, and validation thresholds are in
% setting.m under cfg.allCases, cfg.stls, and cfg.validation.

clear; clc
totalTimer = tic;

cfg0 = setting();
cd(cfg0.rootDir);
addpath(cfg0.dirs.utils);
cfg0 = setup_pure_breakage_workflow(cfg0, true);

caseCfg = cfg0.allCases.items;
casesRoot = cfg0.dirs.cases;
if ~isfolder(casesRoot)
    mkdir(casesRoot);
end

summary = struct([]);
summaryRow = 0;

for c = 1:numel(caseCfg)
    thisCase = caseCfg(c);
    fprintf('\n\n==================== %s ====================\n', thisCase.label);

    cfg = configure_case(cfg0, thisCase, casesRoot);

    try
        opts = struct('name', ['run_all_cases ', thisCase.mode], ...
            'generateData', true, ...
            'buildLibrary', true, ...
            'runIdentification', true, ...
            'runPostprocess', true, ...
            'runPlots', true);

        workflow = run_pure_breakage_workflow(cfg, opts);

        for r = 1:numel(workflow.results)
            summaryRow = summaryRow + 1;
            summary(summaryRow) = make_summary_row(c, thisCase, cfg, ...
                workflow.results(r).mode, workflow.results(r).resultFile, '');
        end
    catch ME
        report_pure_breakage_error(ME, ['case ', thisCase.mode]);
        summaryRow = summaryRow + 1;
        summary(summaryRow) = make_failed_summary_row(c, thisCase, cfg, ME);

        if ~cfg0.workflow.continueOnCaseError
            rethrow(ME);
        end
    end
end

summaryFile = fullfile(casesRoot, 'all_case_summary.mat');
save(summaryFile, 'summary', '-v7.3');

csvFile = fullfile(casesRoot, 'all_case_summary.csv');
write_summary_csv(summary, csvFile);

print_summary_table(summary);
fprintf('\nSaved %s\n', summaryFile);
fprintf('Saved %s\n', csvFile);
fprintf('[Timing] Total run_all_cases workflow: %.2f s\n', toc(totalTimer));

function cfg = configure_case(cfg0, thisCase, casesRoot)
cfg = cfg0;
caseDir = fullfile(casesRoot, thisCase.mode);
dataDir = fullfile(caseDir, 'data');
resultsDir = fullfile(caseDir, 'results');
figuresDir = fullfile(caseDir, 'figures');

cfg.dirs.data = dataDir;
cfg.dirs.results = resultsDir;
cfg.dirs.figures = figuresDir;
cfg.dirs.plotFig = cfg0.dirs.plotFig;
cfg.dirs.plotPng = cfg0.dirs.plotPng;

cfg.files.data = fullfile(dataDir, sprintf('pure_breakage_data_%s.mat', thisCase.mode));
cfg.files.library = fullfile(dataDir, sprintf('pure_breakage_library_%s.mat', thisCase.mode));
cfg.files.resultNormalized = fullfile(resultsDir, ...
    sprintf('stls_pbe_breakage_results_%s.mat', thisCase.mode));
cfg.files.resultNoNorm = fullfile(resultsDir, ...
    sprintf('stls_pbe_breakage_results_%s_no_normalization.mat', thisCase.mode));
cfg.files.result = cfg.files.resultNormalized;
cfg.files.normComparison = fullfile(resultsDir, sprintf('stls_norm_comparison_%s.mat', thisCase.mode));

cfg.data.forceRegenerate = cfg0.allCases.forceRegenerate;
cfg.data.kernelMode = thisCase.mode;
cfg.data.opts.tEnd = thisCase.tEnd;
cfg.data.opts.xmax = thisCase.xmax;
cfg.data.opts.initialPosition = thisCase.initialPositionFactor * cfg.data.opts.xmax;
cfg.data.opts.initialWidth = thisCase.initialWidthFactor * cfg.data.opts.xmax;
cfg.data.opts.initialNumberDensity = thisCase.initialNumberDensity;
cfg.data.opts.makePlots = false;
cfg.data.opts.saveFileName = cfg.files.data;
end

function row = make_summary_row(caseNumber, thisCase, cfg, normalizationMode, resultFile, errorMessage)
row = empty_summary_row();
row.caseNumber = caseNumber;
row.caseLabel = thisCase.label;
row.kernelMode = thisCase.mode;
row.normalizationMode = normalizationMode;
row.status = 'ok';
row.errorMessage = errorMessage;
row.caseDir = fullfile(cfg.dirs.cases, thisCase.mode);
row.dataFile = cfg.files.data;
row.libraryFile = cfg.files.library;
row.resultFile = resultFile;
row.figureDir = fullfile(cfg.dirs.figures, stls_mode_suffix(normalizationMode));
row.plotFigDir = fullfile(cfg.dirs.plotFig, stls_case_name(cfg, normalizationMode));
row.plotPngDir = fullfile(cfg.dirs.plotPng, stls_case_name(cfg, normalizationMode));
row.xmax = thisCase.xmax;
row.tEndRequested = numeric_or_nan(thisCase.tEnd);
row.initialPosition = cfg.data.opts.initialPosition;
row.initialWidth = cfg.data.opts.initialWidth;
row.initialNumberDensity = cfg.data.opts.initialNumberDensity;

if ~isfile(resultFile)
    row.status = 'missing_result';
    row.errorMessage = sprintf('Result file was not created: %s', resultFile);
    return;
end

S = load(resultFile);
row.tEndActual = get_t_end(S);
row.nActive = get_field(S, 'nActive', NaN);
row.regressionResidual = get_field(S, 'relResid_stls', NaN);
row.stlsKernelError = get_field(S, 'relErr_gamma_stls', NaN);
row.stlsMaxTrajectoryError = max_or_nan(get_field(S, 'relErr_traj_stls', []));
row.stlsFinalTrajectoryError = last_or_nan(get_field(S, 'relErr_traj_stls', []));
row.postKernelError = get_field(S, 'relErr_gamma_post', NaN);
row.postMaxTrajectoryError = max_or_nan(get_field(S, 'relErr_traj_post', []));
row.postFinalTrajectoryError = last_or_nan(get_field(S, 'relErr_traj_post', []));
row.trueMaxMassDrift = mass_drift(get_field(S, 'mass_true', []));
row.stlsMaxMassDrift = mass_drift(get_field(S, 'mass_stls', []));
row.postMaxMassDrift = mass_drift(get_field(S, 'mass_post', []));

if isfield(S, 'postKernel')
    row.postModel = S.postKernel.name;
    row.postExpression = S.postKernel.expression;
    row.postFitErrorToStls = S.postKernel.relerr;
end

if isfield(S, 'validRows') && isfield(S, 'x') && ~isempty(S.validRows)
    row.validXMin = S.x(S.validRows(1));
    row.validXMax = S.x(S.validRows(end));
    row.validXMin_um = 1e6 * row.validXMin;
    row.validXMax_um = 1e6 * row.validXMax;
end

if isfield(S, 'Xi') && isfield(S, 'pows')
    active = abs(S.Xi(:)) > cfg.output.kernelPrintThreshold;
    row.activePowers = S.pows(active);
    row.activeCoefficients = S.Xi(active);
end
end

function row = make_failed_summary_row(caseNumber, thisCase, cfg, ME)
row = empty_summary_row();
row.caseNumber = caseNumber;
row.caseLabel = thisCase.label;
row.kernelMode = thisCase.mode;
row.normalizationMode = 'not_completed';
row.status = 'failed';
row.errorMessage = ME.message;
row.caseDir = fullfile(cfg.dirs.cases, thisCase.mode);
row.dataFile = cfg.files.data;
row.libraryFile = cfg.files.library;
row.resultFile = '';
row.figureDir = cfg.dirs.figures;
row.plotFigDir = cfg.dirs.plotFig;
row.plotPngDir = cfg.dirs.plotPng;
row.xmax = thisCase.xmax;
row.tEndRequested = numeric_or_nan(thisCase.tEnd);
row.initialPosition = cfg.data.opts.initialPosition;
row.initialWidth = cfg.data.opts.initialWidth;
row.initialNumberDensity = cfg.data.opts.initialNumberDensity;
end

function row = empty_summary_row()
row = struct();
row.caseNumber = NaN;
row.caseLabel = '';
row.kernelMode = '';
row.normalizationMode = '';
row.status = '';
row.errorMessage = '';
row.caseDir = '';
row.dataFile = '';
row.libraryFile = '';
row.resultFile = '';
row.figureDir = '';
row.plotFigDir = '';
row.plotPngDir = '';
row.xmax = NaN;
row.tEndRequested = NaN;
row.tEndActual = NaN;
row.initialPosition = NaN;
row.initialWidth = NaN;
row.initialNumberDensity = NaN;
row.nActive = NaN;
row.regressionResidual = NaN;
row.stlsKernelError = NaN;
row.stlsMaxTrajectoryError = NaN;
row.stlsFinalTrajectoryError = NaN;
row.postModel = '';
row.postExpression = '';
row.postFitErrorToStls = NaN;
row.postKernelError = NaN;
row.postMaxTrajectoryError = NaN;
row.postFinalTrajectoryError = NaN;
row.validXMin = NaN;
row.validXMax = NaN;
row.validXMin_um = NaN;
row.validXMax_um = NaN;
row.trueMaxMassDrift = NaN;
row.stlsMaxMassDrift = NaN;
row.postMaxMassDrift = NaN;
row.activePowers = [];
row.activeCoefficients = [];
end

function write_summary_csv(summary, csvFile)
fid = fopen(csvFile, 'w');
if fid < 0
    error('Could not open "%s" for writing.', csvFile);
end
cleanupObj = onCleanup(@() fclose(fid));

fprintf(fid, ['case_number,kernel_mode,normalization_mode,status,xmax,t_end_requested,' ...
    't_end_actual,initial_position,initial_width,active_terms,regression_residual,' ...
    'stls_kernel_error,stls_max_trajectory_error,post_model,post_fit_error_to_stls,' ...
    'post_kernel_error,post_max_trajectory_error,true_max_mass_drift,' ...
    'stls_max_mass_drift,post_max_mass_drift,valid_x_min,valid_x_max,error_message,result_file\n']);

for i = 1:numel(summary)
    s = summary(i);
    fprintf(fid, '%d,%s,%s,%s,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%s,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%s,%s\n', ...
        s.caseNumber, quote_csv(s.kernelMode), quote_csv(s.normalizationMode), ...
        quote_csv(s.status), s.xmax, s.tEndRequested, s.tEndActual, ...
        s.initialPosition, s.initialWidth, s.nActive, s.regressionResidual, ...
        s.stlsKernelError, s.stlsMaxTrajectoryError, quote_csv(s.postModel), ...
        s.postFitErrorToStls, s.postKernelError, s.postMaxTrajectoryError, ...
        s.trueMaxMassDrift, s.stlsMaxMassDrift, s.postMaxMassDrift, ...
        s.validXMin, s.validXMax, quote_csv(s.errorMessage), quote_csv(s.resultFile));
end
end

function print_summary_table(summary)
fprintf('\n\nSummary table\n');
fprintf('%-10s %-17s %-8s %-4s %-10s %-10s %-10s %-10s %-22s\n', ...
    'Mode', 'Norm', 'Status', 'Act', 'EgamSTLS', 'EtrajSTLS', 'EgamPost', 'EtrajPost', 'Post model');
for c = 1:numel(summary)
    s = summary(c);
    fprintf('%-10s %-17s %-8s %-4g %-10.3e %-10.3e %-10.3e %-10.3e %-22s\n', ...
        s.kernelMode, s.normalizationMode, s.status, s.nActive, ...
        s.stlsKernelError, s.stlsMaxTrajectoryError, s.postKernelError, ...
        s.postMaxTrajectoryError, s.postModel);
end
end

function value = get_field(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end

function value = get_t_end(S)
if isfield(S, 'tspan') && ~isempty(S.tspan)
    value = S.tspan(end);
elseif isfield(S, 'tEnd')
    value = S.tEnd;
else
    value = NaN;
end
end

function value = numeric_or_nan(value)
if isempty(value)
    value = NaN;
end
end

function value = max_or_nan(value)
if isempty(value)
    value = NaN;
else
    value = max(value);
end
end

function value = last_or_nan(value)
if isempty(value)
    value = NaN;
else
    value = value(end);
end
end

function value = mass_drift(mass)
if isempty(mass)
    value = NaN;
else
    value = max(abs(mass - mass(1)));
end
end

function out = quote_csv(str)
str = char(string(str));
str = strrep(str, '"', '""');
out = ['"', str, '"'];
end
