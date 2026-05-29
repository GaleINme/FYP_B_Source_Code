function workflow = run_pure_breakage_workflow(cfg, opts)
%RUN_PURE_BREAKAGE_WORKFLOW Shared workflow used by the run_*.m scripts.

if nargin < 1 || isempty(cfg)
    cfg = setting();
end
if nargin < 2 || isempty(opts)
    opts = struct();
end

opts = fill_workflow_options(opts);
workflow = struct();
workflow.success = false;
workflow.results = struct('mode', {}, 'resultFile', {}, 'result', {}, ...
    'post', {}, 'postValidation', {});
workflow.error = '';

try
    cfg = setup_pure_breakage_workflow(cfg, true);

    if isfield(cfg, 'workflow') && isfield(cfg.workflow, 'closeFiguresAtStart') ...
            && cfg.workflow.closeFiguresAtStart
        close all;
    end

    if isfield(cfg, 'workflow') && isfield(cfg.workflow, 'validateConfig') ...
            && cfg.workflow.validateConfig
        run_stage('Validate settings', @() validate_pure_breakage_config(cfg, true));
    end

    if opts.generateData
        run_stage('Generate or load data', @() ensure_pure_breakage_data(cfg));
    end

    libraryLoaded = false;
    if opts.buildLibrary
        [Ut, R_bkg, rhs_des_bkg, identity_bkg, lib] = run_stage( ...
            'Build pure-breakage library', ...
            @() build_pure_breakage_system(cfg.files.data, cfg.library.pows, ...
                cfg.library.utMode, cfg.library.snapshotStride, cfg.library.operatorMode));
        run_stage('Save library', @() save_library_file(cfg, Ut, R_bkg, rhs_des_bkg, identity_bkg, lib));
        libraryLoaded = true;
    elseif opts.loadLibrary || opts.runIdentification ...
            || (opts.runPostprocess && cfg.postprocess.enabled && cfg.postprocess.resimulatePBE)
        [Ut, R_bkg, rhs_des_bkg, identity_bkg, lib] = run_stage( ...
            'Load library', @() load_library_file(cfg));
        libraryLoaded = true;
    end

    modes = get_stls_normalization_modes(cfg);

    if opts.runIdentification
        if ~libraryLoaded
            error('PureBreakage:MissingLibrary', ...
                'Identification needs a loaded library. Enable buildLibrary or loadLibrary.');
        end

        for i = 1:numel(modes)
            mode = modes{i};
            resultFile = stls_result_file(cfg, mode);
            selectOpts = struct('normalizationMode', mode);
            selectOpts.validation = cfg.validation;

            [result, ~, ~] = run_stage( ...
                ['STLS identification (', stls_mode_suffix(mode), ')'], ...
                @() SELECT_PURE_BREAKAGE(Ut, R_bkg, rhs_des_bkg, identity_bkg, ...
                    lib, cfg.stls.lambda, resultFile, selectOpts));

            check_stls_metrics(result, cfg, mode);
            run_stage(['Print identified kernel (', stls_mode_suffix(mode), ')'], ...
                @() print_identified_kernel(resultFile, cfg.output.kernelPrintThreshold, 'x'));

            workflow.results(i).mode = mode;
            workflow.results(i).resultFile = resultFile;
            workflow.results(i).result = result;

            [post, postValidation] = run_optional_outputs(cfg, opts, lib, resultFile, mode);
            workflow.results(i).post = post;
            workflow.results(i).postValidation = postValidation;
        end
    else
        for i = 1:numel(modes)
            mode = modes{i};
            resultFile = stls_result_file(cfg, mode);
            if opts.runPostprocess || opts.runPlots
                require_file(resultFile, ...
                    sprintf('Result file missing for %s mode. Run main.m or run_SELECT_PURE_BREAKAGE.m first.', mode));
            end

            workflow.results(i).mode = mode;
            workflow.results(i).resultFile = resultFile;

            if opts.runPostprocess && cfg.postprocess.enabled && cfg.postprocess.resimulatePBE && ~libraryLoaded
                [~, ~, ~, ~, lib] = run_stage('Load library', @() load_library_file(cfg));
                libraryLoaded = true;
            end

            if libraryLoaded
                [post, postValidation] = run_optional_outputs(cfg, opts, lib, resultFile, mode);
            else
                [post, postValidation] = run_optional_outputs(cfg, opts, [], resultFile, mode);
            end
            workflow.results(i).post = post;
            workflow.results(i).postValidation = postValidation;
        end
    end

    if isfield(cfg.output, 'saveNormalizationComparison') && cfg.output.saveNormalizationComparison
        run_stage('Save normalization comparison', @() save_normalization_comparison(cfg, modes));
    end

    workflow.success = true;
catch ME
    workflow.error = ME.message;
    report_pure_breakage_error(ME, opts.name);
    if ~isfield(cfg, 'workflow') || ~isfield(cfg.workflow, 'stopOnError') || cfg.workflow.stopOnError
        rethrow(ME);
    end
end
end

function opts = fill_workflow_options(opts)
defaults = struct();
defaults.name = 'workflow';
defaults.generateData = true;
defaults.buildLibrary = true;
defaults.loadLibrary = false;
defaults.runIdentification = true;
defaults.runPostprocess = true;
defaults.runPlots = true;

fields = fieldnames(defaults);
for i = 1:numel(fields)
    fieldName = fields{i};
    if ~isfield(opts, fieldName) || isempty(opts.(fieldName))
        opts.(fieldName) = defaults.(fieldName);
    end
end
end

function varargout = run_stage(stageName, task)
fprintf('\n[%s]\n', stageName);
stageTimer = tic;
try
    if nargout == 0
        task();
    else
        [varargout{1:nargout}] = task();
    end
    fprintf('[Timing] %s: %.2f s\n\n', stageName, toc(stageTimer));
catch ME
    fprintf(2, '\nStage failed: %s\n', stageName);
    fprintf(2, 'Reason: %s\n', ME.message);
    rethrow(ME);
end
end

function save_library_file(cfg, Ut, R_bkg, rhs_des_bkg, identity_bkg, lib)
[libraryDir, ~, ~] = fileparts(cfg.files.library);
if ~isempty(libraryDir) && ~isfolder(libraryDir)
    mkdir(libraryDir);
end

lambda_STLS = cfg.stls.lambda;
pows = cfg.library.pows;
utMode = cfg.library.utMode;
snapshotStride = lib.snapshotStride;
operatorMode = cfg.library.operatorMode;

save(cfg.files.library, ...
    'Ut', 'R_bkg', 'rhs_des_bkg', 'identity_bkg', 'lib', ...
    'pows', 'lambda_STLS', 'utMode', 'snapshotStride', 'operatorMode', '-v7.3');
end

function [Ut, R_bkg, rhs_des_bkg, identity_bkg, lib] = load_library_file(cfg)
require_file(cfg.files.library, ...
    sprintf('Library file "%s" not found. Run main.m or run_lib.m first.', cfg.files.library));

S = load(cfg.files.library, 'Ut', 'R_bkg', 'rhs_des_bkg', 'identity_bkg', 'lib');
required = {'Ut', 'R_bkg', 'rhs_des_bkg', 'identity_bkg', 'lib'};
for i = 1:numel(required)
    if ~isfield(S, required{i})
        error('Library file "%s" is missing "%s". Rebuild it with main.m.', ...
            cfg.files.library, required{i});
    end
end

Ut = S.Ut;
R_bkg = S.R_bkg;
rhs_des_bkg = S.rhs_des_bkg;
identity_bkg = S.identity_bkg;
lib = S.lib;
end

function [post, postValidation] = run_optional_outputs(cfg, opts, lib, resultFile, mode)
post = [];
postValidation = [];

if opts.runPostprocess && cfg.postprocess.enabled
    postFigureDir = fullfile(cfg.dirs.figures, stls_mode_suffix(mode));
    post = run_stage(['Post-process kernel (', stls_mode_suffix(mode), ')'], ...
        @() simplify_identified_kernel(resultFile, postFigureDir, ...
            cfg.postprocess.export, cfg.postprocess.nFit));

    if cfg.postprocess.resimulatePBE
        if isempty(lib)
            error('Post-processed PBE validation needs the saved library.');
        end
        postValidation = run_stage(['Validate post-processed kernel (', stls_mode_suffix(mode), ')'], ...
            @() validate_postprocessed_kernel(lib, post, resultFile, cfg.validation));
        check_post_metrics(postValidation, cfg, mode);
    end
end

if opts.runPlots && cfg.plot.enabled
    run_stage(['Plot results (', stls_mode_suffix(mode), ')'], ...
        @() plot_pure_breakage_results_paper(resultFile, cfg.dirs.plotFig, ...
            cfg.dirs.plotPng, stls_case_name(cfg, mode), cfg.plot.export));
end
end

function check_stls_metrics(result, cfg, mode)
if ~isfield(cfg, 'validation') || isempty(cfg.validation)
    return;
end

if isfield(result, 'validation') && isfield(result.validation, 'relErr_gamma_stls')
    check_threshold(result.validation.relErr_gamma_stls, ...
        cfg.validation.maxStlsKernelRelError, ...
        sprintf('STLS kernel relative error for %s mode', mode));
end

if isfield(result, 'validation') && isfield(result.validation, 'relErr_traj_stls')
    check_threshold(max(result.validation.relErr_traj_stls), ...
        cfg.validation.maxStlsTrajectoryRelError, ...
        sprintf('STLS trajectory relative error for %s mode', mode));
end
end

function check_post_metrics(postValidation, cfg, mode)
if isempty(postValidation) || ~isfield(cfg, 'validation') || isempty(cfg.validation)
    return;
end

if isfield(postValidation, 'relErr_gamma_post')
    check_threshold(postValidation.relErr_gamma_post, ...
        cfg.validation.maxPostKernelRelError, ...
        sprintf('Post kernel relative error for %s mode', mode));
end

if isfield(postValidation, 'maxRelErr_traj_post')
    check_threshold(postValidation.maxRelErr_traj_post, ...
        cfg.validation.maxPostTrajectoryRelError, ...
        sprintf('Post trajectory relative error for %s mode', mode));
end
end

function check_threshold(value, threshold, label)
if isempty(threshold) || ~isfinite(threshold)
    return;
end

if value > threshold
    error('PureBreakage:ValidationFailed', ...
        '%s %.3e exceeds configured limit %.3e.', label, value, threshold);
end
end

function save_normalization_comparison(cfg, modes)
hasNormalized = any(strcmp(modes, 'normalized'));
hasNoNorm = any(strcmp(modes, 'none'));
if ~(hasNormalized && hasNoNorm)
    return;
end

normalizedFile = stls_result_file(cfg, 'normalized');
noNormFile = stls_result_file(cfg, 'none');
if ~isfile(normalizedFile) || ~isfile(noNormFile)
    return;
end

withNorm = load_result_summary(normalizedFile);
noNorm = load_result_summary(noNormFile);

comparison = struct();
comparison.normalizedResultFile = normalizedFile;
comparison.noNormalizationResultFile = noNormFile;
comparison.lambda = withNorm.lambda;
comparison.withNorm = withNorm;
comparison.noNorm = noNorm;
comparison.activeCommon = withNorm.activeMask & noNorm.activeMask;
comparison.activeOnlyWithNorm = withNorm.activeMask & ~noNorm.activeMask;
comparison.activeOnlyNoNorm = noNorm.activeMask & ~withNorm.activeMask;

[outDir, ~, ~] = fileparts(cfg.files.normComparison);
if ~isempty(outDir) && ~isfolder(outDir)
    mkdir(outDir);
end

save(cfg.files.normComparison, 'comparison', '-v7.3');
fprintf('Saved normalization comparison: %s\n', cfg.files.normComparison);
fprintf('Common active terms       : %d\n', nnz(comparison.activeCommon));
fprintf('Only with normalization   : %d\n', nnz(comparison.activeOnlyWithNorm));
fprintf('Only without normalization: %d\n', nnz(comparison.activeOnlyNoNorm));
end

function summary = load_result_summary(resultFile)
S = load(resultFile);
required = {'Xi', 'pows', 'lambda', 'relResid_stls', 'nActive'};
for i = 1:numel(required)
    if ~isfield(S, required{i})
        error('Result file "%s" is missing "%s".', resultFile, required{i});
    end
end

summary = struct();
summary.resultFile = resultFile;
summary.mode = '';
if isfield(S, 'normalizationMode')
    summary.mode = S.normalizationMode;
end
summary.lambda = S.lambda;
summary.pows = S.pows;
summary.Xi = S.Xi;
summary.activeMask = abs(S.Xi(:)) > 0;
summary.nActive = S.nActive;
summary.relResid_stls = S.relResid_stls;

if isfield(S, 'relErr_gamma_stls')
    summary.relErr_gamma_stls = S.relErr_gamma_stls;
end
if isfield(S, 'relErr_traj_stls')
    summary.maxRelErr_traj_stls = max(S.relErr_traj_stls);
    summary.finalRelErr_traj_stls = S.relErr_traj_stls(end);
end
end

function require_file(fileName, messageText)
if ~isfile(fileName)
    error('%s', messageText);
end
end
