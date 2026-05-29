function report = validate_pure_breakage_config(cfg, throwOnError)
%VALIDATE_PURE_BREAKAGE_CONFIG Validate settings before running workflows.
%
% The report lists all settings problems found in one pass so a bad run
% prints what is wrong instead of failing later with a harder-to-read error.

if nargin < 2 || isempty(throwOnError)
    throwOnError = false;
end

report = struct();
report.errors = {};
report.warnings = {};
report.isValid = false;

if nargin < 1 || isempty(cfg) || ~isstruct(cfg)
    report.errors{end+1} = 'cfg must be a settings struct returned by setting().';
    report.isValid = false;
    finish_report(report, throwOnError);
    return;
end

report = require_field(report, cfg, 'rootDir');
report = require_field(report, cfg, 'dirs');
report = require_field(report, cfg, 'files');
report = require_field(report, cfg, 'data');
report = require_field(report, cfg, 'library');
report = require_field(report, cfg, 'stls');
report = require_field(report, cfg, 'plot');
report = require_field(report, cfg, 'postprocess');
report = require_field(report, cfg, 'validation');

if isfield(cfg, 'rootDir') && ~isempty(cfg.rootDir) && ~isfolder(cfg.rootDir)
    report.errors{end+1} = sprintf('cfg.rootDir does not exist: %s', cfg.rootDir);
end

if isfield(cfg, 'dirs')
    requiredDirs = {'data', 'results', 'figures', 'plotFig', 'plotPng', 'utils'};
    for i = 1:numel(requiredDirs)
        report = require_nested_field(report, cfg.dirs, ['dirs.', requiredDirs{i}], requiredDirs{i});
    end
    if isfield(cfg.dirs, 'utils') && ~isempty(cfg.dirs.utils) && ~isfolder(cfg.dirs.utils)
        report.errors{end+1} = sprintf('cfg.dirs.utils does not exist: %s', cfg.dirs.utils);
    end
end

if isfield(cfg, 'files')
    requiredFiles = {'data', 'library', 'result', 'resultNormalized', 'resultNoNorm'};
    for i = 1:numel(requiredFiles)
        report = require_nested_field(report, cfg.files, ['files.', requiredFiles{i}], requiredFiles{i});
    end
end

if isfield(cfg, 'data')
    report = check_choice(report, cfg.data, 'data.kernelMode', 'kernelMode', ...
        {'powerlaw', 'powerlaw2', 'lit1', 'siva2022', 'cnc2022', 'paper', 'lit2'});
    report = check_choice(report, cfg.data, 'data.gridMode', 'gridMode', {'uniform', 'geometric'});
    report = check_choice(report, cfg.data, 'data.daughterMode', 'daughterMode', {'uniform', 'equalbinary'});

    if isfield(cfg.data, 'opts')
        opts = cfg.data.opts;
        report = check_positive_integer(report, opts, 'data.opts.N', 'N', 3);
        report = check_positive_integer(report, opts, 'data.opts.Nt', 'Nt', 2);
        report = check_positive_scalar(report, opts, 'data.opts.xmax', 'xmax');
        report = check_nonnegative_scalar(report, opts, 'data.opts.initialNumberDensity', 'initialNumberDensity');
        report = check_positive_scalar(report, opts, 'data.opts.initialWidth', 'initialWidth');
        report = check_nonnegative_scalar(report, opts, 'data.opts.initialPosition', 'initialPosition');
        report = check_positive_scalar(report, opts, 'data.opts.RelTol', 'RelTol');
        report = check_positive_scalar(report, opts, 'data.opts.AbsTol', 'AbsTol');

        if isfield(opts, 'tEnd') && ~isempty(opts.tEnd)
            report = check_positive_scalar(report, opts, 'data.opts.tEnd', 'tEnd');
        end
        if isfield(opts, 's') && ~isempty(opts.s) && opts.s <= 1
            report.errors{end+1} = 'cfg.data.opts.s must be larger than 1 for geometric grids.';
        end
        if isfield(opts, 'xmax') && isfield(opts, 'initialPosition') ...
                && opts.initialPosition > opts.xmax
            report.warnings{end+1} = 'cfg.data.opts.initialPosition is larger than xmax.';
        end
        if isfield(opts, 'saveFileName') && isfield(cfg, 'files') ...
                && isfield(cfg.files, 'data') && ~strcmp(char(opts.saveFileName), char(cfg.files.data))
            report.warnings{end+1} = 'cfg.data.opts.saveFileName differs from cfg.files.data.';
        end
    else
        report.errors{end+1} = 'cfg.data.opts is missing.';
    end
end

if isfield(cfg, 'library')
    if ~isfield(cfg.library, 'pows') || isempty(cfg.library.pows) ...
            || ~isnumeric(cfg.library.pows) || any(~isfinite(cfg.library.pows(:)))
        report.errors{end+1} = 'cfg.library.pows must be a non-empty finite numeric vector.';
    end
    report = check_choice(report, cfg.library, 'library.utMode', 'utMode', {'exact', 'fd'});
    report = check_choice(report, cfg.library, 'library.operatorMode', 'operatorMode', ...
        {'analytic', 'pbe', 'fixedpivot', 'fixedpivot_counts'});
    report = check_positive_integer(report, cfg.library, 'library.snapshotStride', 'snapshotStride', 1);
end

if isfield(cfg, 'stls')
    report = check_nonnegative_scalar(report, cfg.stls, 'stls.lambda', 'lambda');
    try
        modes = get_stls_normalization_modes(cfg);
        if isempty(modes)
            report.errors{end+1} = 'cfg.stls.normalizationModes must contain at least one mode.';
        end
    catch ME
        report.errors{end+1} = ME.message;
    end
end

if isfield(cfg, 'plot')
    report = check_logical_scalar(report, cfg.plot, 'plot.enabled', 'enabled');
    report = check_logical_scalar(report, cfg.plot, 'plot.export', 'export');
end

if isfield(cfg, 'postprocess')
    report = check_logical_scalar(report, cfg.postprocess, 'postprocess.enabled', 'enabled');
    report = check_logical_scalar(report, cfg.postprocess, 'postprocess.resimulatePBE', 'resimulatePBE');
    report = check_positive_integer(report, cfg.postprocess, 'postprocess.nFit', 'nFit', 4);
end

if isfield(cfg, 'validation')
    thresholdFields = {'maxStlsKernelRelError', 'maxStlsTrajectoryRelError', ...
        'maxPostKernelRelError', 'maxPostTrajectoryRelError'};
    for i = 1:numel(thresholdFields)
        report = check_nonnegative_scalar_or_inf(report, cfg.validation, ...
            ['validation.', thresholdFields{i}], thresholdFields{i});
    end
    report = check_positive_scalar(report, cfg.validation, 'validation.odeRelTol', 'odeRelTol');
    report = check_positive_scalar(report, cfg.validation, 'validation.odeAbsTol', 'odeAbsTol');
end

report.isValid = isempty(report.errors);
finish_report(report, throwOnError);
end

function report = require_field(report, s, fieldName)
if ~isfield(s, fieldName)
    report.errors{end+1} = sprintf('Missing cfg.%s.', fieldName);
end
end

function report = require_nested_field(report, s, label, fieldName)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
end
end

function report = check_choice(report, s, label, fieldName, allowed)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

actual = lower(char(string(s.(fieldName))));
if ~any(strcmp(actual, allowed))
    report.errors{end+1} = sprintf('cfg.%s must be one of: %s. Current value: "%s".', ...
        label, strjoin(allowed, ', '), actual);
end
end

function report = check_positive_integer(report, s, label, fieldName, minValue)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

value = s.(fieldName);
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) ...
        || value < minValue || abs(value - round(value)) > 0
    report.errors{end+1} = sprintf('cfg.%s must be an integer >= %d.', label, minValue);
end
end

function report = check_positive_scalar(report, s, label, fieldName)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

value = s.(fieldName);
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) || value <= 0
    report.errors{end+1} = sprintf('cfg.%s must be a positive finite scalar.', label);
end
end

function report = check_nonnegative_scalar(report, s, label, fieldName)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

value = s.(fieldName);
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) || value < 0
    report.errors{end+1} = sprintf('cfg.%s must be a nonnegative finite scalar.', label);
end
end

function report = check_nonnegative_scalar_or_inf(report, s, label, fieldName)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

value = s.(fieldName);
if ~isnumeric(value) || ~isscalar(value) || isnan(value) || value < 0
    report.errors{end+1} = sprintf('cfg.%s must be a nonnegative scalar or Inf.', label);
end
end

function report = check_logical_scalar(report, s, label, fieldName)
if ~isfield(s, fieldName) || isempty(s.(fieldName))
    report.errors{end+1} = sprintf('Missing cfg.%s.', label);
    return;
end

value = s.(fieldName);
isValidLogical = islogical(value) && isscalar(value);
isValidNumeric = isnumeric(value) && isscalar(value) && (value == 0 || value == 1);
if ~isValidLogical && ~isValidNumeric
    report.errors{end+1} = sprintf('cfg.%s must be true or false.', label);
end
end

function finish_report(report, throwOnError)
if ~isempty(report.warnings)
    fprintf('\nConfiguration warnings\n');
    for i = 1:numel(report.warnings)
        fprintf('  - %s\n', report.warnings{i});
    end
end

if isempty(report.errors)
    return;
end

fprintf(2, '\nConfiguration errors\n');
for i = 1:numel(report.errors)
    fprintf(2, '  - %s\n', report.errors{i});
end

if throwOnError
    error('PureBreakage:InvalidConfig', ...
        'Invalid pure-breakage settings. Fix setting.m entries listed above.');
end
end
