function comparison = COMPARE_PURE_BREAKAGE_NORM(Ut, R_bkg, rhs_des_bkg, lib, lambda_STLS, resultFile, doValidation)
%COMPARE_PURE_BREAKAGE_NORM Compare STLS with and without column normalization.
%
% Usage:
%   comparison = COMPARE_PURE_BREAKAGE_NORM()
%   comparison = COMPARE_PURE_BREAKAGE_NORM(Ut, R_bkg, rhs_des_bkg, lib, lambda_STLS)
%
% The normalized case matches SELECT_PURE_BREAKAGE:
%   R_scaled = R_keep ./ colNorm
%   Xi_scaled = sparsifyDynamics2015(R_scaled, Ut, lambda, 1)
%   Xi = Xi_scaled ./ colNorm
%
% The no-normalization case runs STLS directly on R_keep:
%   Xi = sparsifyDynamics2015(R_keep, Ut, lambda, 1)

if nargin < 1 || isempty(Ut)
    cfg = setting();
    cfg = setup_pure_breakage_workflow(cfg, true);
    libraryFile = cfg.files.library;
    if ~isfile(libraryFile)
        error('Library file "%s" not found. Run main.m through the library-build step first.', libraryFile);
    end

    S = load(libraryFile);
    Ut = S.Ut;
    R_bkg = S.R_bkg;
    rhs_des_bkg = S.rhs_des_bkg;
    lib = S.lib;

    if nargin < 5 || isempty(lambda_STLS)
        if isfield(cfg, 'stls') && isfield(cfg.stls, 'lambda')
            lambda_STLS = cfg.stls.lambda;
        elseif isfield(S, 'lambda_STLS')
            lambda_STLS = S.lambda_STLS;
        else
            lambda_STLS = 0;
        end
    end
end

if ~exist('lambda_STLS', 'var') || isempty(lambda_STLS)
    lambda_STLS = 1e-6;
end
if nargin < 6 || isempty(resultFile)
    if exist('cfg', 'var') && isfield(cfg, 'files') && isfield(cfg.files, 'normComparison')
        resultFile = cfg.files.normComparison;
    else
        resultFile = fullfile('results', 'stls_norm_comparison.mat');
    end
end
if nargin < 7 || isempty(doValidation)
    doValidation = true;
end

if ~exist('sparsifyDynamics2015', 'file')
    error('sparsifyDynamics2015.m not found in the MATLAB path.');
end

fprintf('Comparing pure-breakage STLS normalization effect\n');
fprintf('STLS lambda     : %.3e\n', lambda_STLS);

colNormAll = sqrt(sum(R_bkg.^2, 1));
keepCols = isfinite(colNormAll) & (colNormAll > 1e-12);

R_keep = R_bkg(:, keepCols);
rhs_keep = rhs_des_bkg(keepCols);
colNorm = colNormAll(keepCols).';

fprintf('Kept columns    : %d / %d\n\n', nnz(keepCols), numel(keepCols));

withNorm = run_stls_case(true, R_keep, Ut, lib, keepCols, colNorm, lambda_STLS, doValidation);
noNorm = run_stls_case(false, R_keep, Ut, lib, keepCols, colNorm, lambda_STLS, doValidation);

activeWithNorm = abs(withNorm.Xi) > 0;
activeNoNorm = abs(noNorm.Xi) > 0;

comparison = struct();
comparison.lambda = lambda_STLS;
comparison.keepCols = keepCols;
comparison.colNorm = colNorm;
comparison.rhs_des_sol = rhs_keep;
comparison.withNorm = withNorm;
comparison.noNorm = noNorm;
comparison.activeCommon = activeWithNorm & activeNoNorm;
comparison.activeOnlyWithNorm = activeWithNorm & ~activeNoNorm;
comparison.activeOnlyNoNorm = activeNoNorm & ~activeWithNorm;

print_case_summary('WITH column normalization', withNorm, lambda_STLS, doValidation);
print_case_summary('WITHOUT column normalization', noNorm, lambda_STLS, doValidation);
print_difference_summary(comparison, lib.pows);

[resultDir, ~, ~] = fileparts(resultFile);
if ~isempty(resultDir) && ~isfolder(resultDir)
    mkdir(resultDir);
end

lambda = lambda_STLS;
pows = lib.pows;
save(resultFile, 'comparison', 'lambda', 'pows', 'keepCols', 'colNorm', '-v7.3');
fprintf('\nSaved comparison file: %s\n\n', resultFile);
end

function result = run_stls_case(useNorm, R_keep, Ut, lib, keepCols, colNorm, lambda_STLS, doValidation)
if useNorm
    R_scaled = bsxfun(@rdivide, R_keep, colNorm.');
    Xi_threshold_keep = sparsifyDynamics2015(R_scaled, Ut, lambda_STLS, 1);
    Xi_keep = Xi_threshold_keep ./ colNorm;
    method = 'with column normalization';
else
    Xi_keep = sparsifyDynamics2015(R_keep, Ut, lambda_STLS, 1);
    Xi_threshold_keep = Xi_keep;
    method = 'without column normalization';
end

Xi = zeros(numel(lib.pows), 1);
Xi(keepCols) = Xi_keep;

Xi_threshold_space = zeros(numel(lib.pows), 1);
Xi_threshold_space(keepCols) = Xi_threshold_keep;

Gamma_stls = make_gamma(lib, Xi);
y_pred = R_keep * Xi_keep;
relResid_stls = norm(y_pred - Ut, 2) / max(norm(Ut, 2), 1e-14);

result = struct();
result.method = method;
result.Xi = Xi;
result.Xi_threshold_space = Xi_threshold_space;
result.Gamma_stls = Gamma_stls;
result.relResid_stls = relResid_stls;
result.nActive = nnz(abs(Xi) > 0);
result.nActiveFinalBelowLambda = nnz((abs(Xi) > 0) & (abs(Xi) < lambda_STLS));
result.nActiveThresholdBelowLambda = nnz((abs(Xi_threshold_space) > 0) & (abs(Xi_threshold_space) < lambda_STLS));

if doValidation
    result.validation = validate_pure_breakage_solution(lib, Gamma_stls);
end
end

function Gamma_stls = make_gamma(lib, Xi)
Gamma_stls = lib.Phi * Xi;
Gamma_stls = max(Gamma_stls, 0);
Gamma_stls(1) = 0;

firstValid = lib.validRows(1);
if firstValid > 2
    Gamma_stls(2:firstValid-1) = 0;
end
end

function print_case_summary(titleText, result, lambda_STLS, doValidation)
fprintf('--- %s ---\n', titleText);
fprintf('Active terms                         : %d\n', result.nActive);
fprintf('Regression rel. residual             : %.3e\n', result.relResid_stls);
fprintf('Final active Xi below lambda          : %d\n', result.nActiveFinalBelowLambda);
fprintf('Threshold-space active Xi below lambda: %d\n', result.nActiveThresholdBelowLambda);

if doValidation && isfield(result, 'validation')
    fprintf('Kernel rel. L2 error                  : %.3e\n', result.validation.relErr_gamma_stls);
    fprintf('Max traj. rel. error                  : %.3e\n', max(result.validation.relErr_traj_stls));
    fprintf('Max mass drift                        : %.3e\n', ...
        max(abs(result.validation.mass_stls - result.validation.mass_stls(1))));
end

fprintf('lambda                                : %.3e\n\n', lambda_STLS);
end

function print_difference_summary(comparison, pows)
fprintf('--- Active-term difference ---\n');
fprintf('Common active terms       : %d\n', nnz(comparison.activeCommon));
fprintf('Only with normalization   : %d\n', nnz(comparison.activeOnlyWithNorm));
fprintf('Only without normalization: %d\n\n', nnz(comparison.activeOnlyNoNorm));

print_terms('Only with normalization', comparison.activeOnlyWithNorm, ...
    pows, comparison.withNorm.Xi, comparison.withNorm.Xi_threshold_space);
print_terms('Only without normalization', comparison.activeOnlyNoNorm, ...
    pows, comparison.noNorm.Xi, comparison.noNorm.Xi_threshold_space);
end

function print_terms(labelText, activeMask, pows, Xi, Xi_threshold_space)
idx = find(activeMask);
fprintf('%s:\n', labelText);

if isempty(idx)
    fprintf('  none\n\n');
    return;
end

maxPrint = 40;
for k = 1:min(numel(idx), maxPrint)
    i = idx(k);
    fprintf('  p=% .12g  Xi=% .12e  threshold-space Xi=% .12e\n', ...
        pows(i), Xi(i), Xi_threshold_space(i));
end

if numel(idx) > maxPrint
    fprintf('  ... %d more terms not printed\n', numel(idx) - maxPrint);
end
fprintf('\n');
end
