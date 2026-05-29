function [result, sol, rhs_des_sol] = SELECT_PURE_BREAKAGE(Ut, R_bkg, rhs_des_bkg, ~, lib, lambda_STLS, resultFile, opts)
%SELECT_PURE_BREAKAGE Identify a pure-breakage STLS kernel.
%
% Optional opts.normalizationMode controls how STLS thresholds columns:
%   'normalized' normalizes candidate-library columns before STLS, then
%                converts coefficients back to physical units.
%   'none'       runs STLS directly on the unscaled library. This is useful
%                for checking the non-normalized behaviour dynamically.

if nargin < 6 || isempty(lambda_STLS)
    lambda_STLS = 1e-6;
end
if nargin < 7 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 8 || isempty(opts)
    opts = struct();
end

if isfield(opts, 'normalizationMode')
    normalizationMode = normalize_stls_mode(opts.normalizationMode);
else
    normalizationMode = 'normalized';
end
useColumnNormalization = strcmp(normalizationMode, 'normalized');

if ~exist('sparsifyDynamics2015', 'file')
    error('sparsifyDynamics2015.m not found in the MATLAB path.');
end

fprintf('Running SELECT-PURE-BREAKAGE\n');
fprintf('Candidate system: pure breakage only\n');
fprintf('STLS lambda     : %.3e\n', lambda_STLS);
fprintf('Normalization   : %s\n', normalizationMode);

colNorm = sqrt(sum(R_bkg.^2, 1));
keepCols = isfinite(colNorm) & (colNorm > 1e-12);

R_keep = R_bkg(:, keepCols);
rhs_keep = rhs_des_bkg(keepCols);
colNorm = colNorm(keepCols).';

fprintf('Kept columns    : %d / %d\n', nnz(keepCols), numel(keepCols));

if useColumnNormalization
    R_scaled = bsxfun(@rdivide, R_keep, colNorm.');
    Xi_threshold_keep = sparsifyDynamics2015(R_scaled, Ut, lambda_STLS, 1);
    Xi_keep = Xi_threshold_keep ./ colNorm;
else
    Xi_keep = sparsifyDynamics2015(R_keep, Ut, lambda_STLS, 1);
    Xi_threshold_keep = Xi_keep;
end

Xi = zeros(numel(lib.pows), 1);
Xi(keepCols) = Xi_keep;
sol = Xi;
rhs_des_sol = rhs_keep;

Xi_threshold_space = zeros(numel(lib.pows), 1);
Xi_threshold_space(keepCols) = Xi_threshold_keep;

Gamma_stls = lib.Phi * Xi;
Gamma_stls = max(Gamma_stls, 0);
Gamma_stls(1) = 0;

firstValid = lib.validRows(1);
if firstValid > 2
    Gamma_stls(2:firstValid-1) = 0;
end

y_pred = R_keep * Xi_keep;
relResid_stls = norm(y_pred - Ut, 2) / max(norm(Ut, 2), 1e-14);
nActive = nnz(abs(Xi) > 0);

if isfield(opts, 'validation')
    validationOpts = opts.validation;
else
    validationOpts = opts;
end
validation = validate_pure_breakage_solution(lib, Gamma_stls, validationOpts);

result = struct();
result.system = 'Pure Breakage';
result.lambda = lambda_STLS;
result.normalizationMode = normalizationMode;
result.useColumnNormalization = useColumnNormalization;
result.Xi = Xi;
result.Xi_threshold_space = Xi_threshold_space;
result.Gamma_stls = Gamma_stls;
result.relResid_stls = relResid_stls;
result.nActive = nActive;
result.validation = validation;
result.keepCols = keepCols;
result.colNorm = colNorm;
result.rhs_des_sol = rhs_des_sol;

fprintf('Active terms              = %d / %d\n', nActive, numel(lib.pows));
fprintf('Regression rel. residual  = %.3e\n', relResid_stls);
fprintf('Kernel rel. L2 error      = %.3e\n', validation.relErr_gamma_stls);
fprintf('Max traj. rel. error      = %.3e\n', max(validation.relErr_traj_stls));
fprintf('Max mass drift (STLS)     = %.3e\n\n', max(abs(validation.mass_stls - validation.mass_stls(1))));

[resultDir, ~, ~] = fileparts(resultFile);
if ~isempty(resultDir) && ~isfolder(resultDir)
    mkdir(resultDir);
end

x = lib.x;
tspan = lib.tspan;
N0 = lib.N0;
B = lib.B;
Delta = lib.Delta;
N_num = lib.N_num;
u = lib.u;
ut = lib.ut;
Gamma_true = lib.Gamma_true;
pows = lib.pows;
Phi = lib.Phi;
lambda = lambda_STLS;
normalizationMode = result.normalizationMode;
useColumnNormalization = result.useColumnNormalization;
Xi_threshold_space = result.Xi_threshold_space;
colNorm = result.colNorm;
utMode = lib.utMode;
snapshotStride = lib.snapshotStride;
daughterMode = lib.daughterMode;
operatorMode = lib.operatorMode;
validRows = lib.validRows;
kernelMode = lib.kernelMode;
kernelParams = lib.kernelParams;
N_stls = validation.N_stls;
A_stls = validation.A_stls;
mass_true = validation.mass_true;
mass_stls = validation.mass_stls;
relErr_gamma_stls = validation.relErr_gamma_stls;
relErr_traj_stls = validation.relErr_traj_stls;

save(resultFile, ...
    'x', 'tspan', 'N0', 'B', 'N_num', 'u', 'ut', 'Gamma_true', ...
    'Delta', 'pows', 'Phi', 'lambda', 'utMode', 'snapshotStride', ...
    'daughterMode', 'operatorMode', 'normalizationMode', ...
    'useColumnNormalization', 'Xi', 'Xi_threshold_space', 'colNorm', ...
    'Gamma_stls', ...
    'A_stls', 'N_stls', 'mass_true', 'mass_stls', ...
    'relErr_gamma_stls', 'relErr_traj_stls', 'relResid_stls', ...
    'nActive', 'validRows', 'kernelMode', 'kernelParams', '-v7.3');
end
