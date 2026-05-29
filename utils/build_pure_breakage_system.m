function [Ut, Theta, rhs_des, identity, lib] = build_pure_breakage_system(dataFile, pows, utMode, snapshotStride, operatorMode)
% Build the pure-breakage regression library.
%
% Optional continuous-density form for uniform daughters:
%   u_t = integral_x^xmax (2/y) Gamma(y)u(y,t)dy - Gamma(x)u(x,t)
%
% Optional fixed-pivot-consistent density form:
%   u_t = diag(1/Delta) * B * diag(Delta * u) * Gamma - diag(u) * Gamma
%
% The breakage kernel is represented with a non-integer power library:
%   Gamma(x) ~= sum_k Xi_k * (x/xmax)^p_k

if nargin < 1 || isempty(dataFile)
    dataFile = fullfile('data files', 'pure_breakage_data.mat');
end
if nargin < 2 || isempty(pows)
    pows = (-10:0.5:10).';
end
if nargin < 3 || isempty(utMode)
    utMode = 'exact';
end
if nargin < 4 || isempty(snapshotStride)
    snapshotStride = 1;
end
if nargin < 5 || isempty(operatorMode)
    operatorMode = 'pbe';
end

pows = pows(:);
if isempty(pows) || any(~isfinite(pows))
    error('pows must be a non-empty finite numeric vector.');
end
if snapshotStride < 1 || abs(snapshotStride - round(snapshotStride)) > 0
    error('snapshotStride must be a positive integer.');
end

operatorMode = lower(char(operatorMode));
if strcmp(operatorMode, 'fixedpivot_counts')
    operatorMode = 'pbe';
end

if ~isfile(dataFile)
    error('Data file "%s" not found. Run run_generate_data.m first.', dataFile);
end

S = load(dataFile);
requiredFields = {'x','tspan','N0','B','N_num','N_dot','Gamma_true','daughterMode'};
for i = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{i})
        error('Missing "%s" in "%s".', requiredFields{i}, dataFile);
    end
end

x = S.x(:);
tspan = S.tspan(:).';
N0 = S.N0(:);
B = sparse(S.B);
N_num = S.N_num;
N_dot = S.N_dot;
Gamma_true = S.Gamma_true(:);
daughterMode = lower(char(S.daughterMode));

if isfield(S, 'Delta')
    Delta = S.Delta(:);
elseif isfield(S, 'xh')
    Delta = diff(S.xh(:));
else
    error('Need Delta or xh in "%s".', dataFile);
end

if isfield(S, 'nbar_num')
    u = S.nbar_num;
else
    u = N_num ./ Delta;
end

if isfield(S, 'kernelMode')
    kernelMode = S.kernelMode;
else
    kernelMode = 'generic';
end

if isfield(S, 'kernelParams')
    kernelParams = S.kernelParams;
else
    kernelParams = struct();
end

validRows = detect_identification_domain(x, N_num, N_dot, kernelMode, kernelParams);

switch operatorMode
    case 'pbe'
        switch lower(char(utMode))
            case 'exact'
                ut = N_dot;
            case 'fd'
                ut = finite_diff_time(N_num, tspan);
            otherwise
                error('Unknown utMode. Use "exact" or "fd".');
        end

    otherwise
        switch lower(char(utMode))
            case 'exact'
                ut = N_dot ./ Delta;
            case 'fd'
                ut = finite_diff_time(u, tspan);
            otherwise
                error('Unknown utMode. Use "exact" or "fd".');
        end
end

N = numel(x);
Nt = numel(tspan);
K = numel(pows);
eqRows = validRows(:).';
useIdx = 2:snapshotStride:Nt;
if isempty(useIdx)
    error('snapshotStride=%d leaves no usable snapshots for Nt=%d.', snapshotStride, Nt);
end

fprintf('Constructing pure-breakage library\n');
fprintf('Data file      : %s\n', dataFile);
fprintf('ut mode        : %s\n', utMode);
fprintf('operator mode  : %s\n', operatorMode);
if strcmp(operatorMode, 'pbe')
    fprintf('regression lhs : dN/dt fixed-pivot PBE counts\n');
else
    fprintf('regression lhs : dn/dt continuous density\n');
end
fprintf('daughter mode  : %s\n', daughterMode);
fprintf('N pivots       : %d\n', N);
fprintf('Nt snapshots   : %d\n', Nt);
fprintf('Used snapshots : %d\n', numel(useIdx));
fprintf('Library terms  : %d\n', K);
fprintf('Domain rows    : %d to %d\n\n', validRows(1), validRows(end));

xmax = max(x);
z = x / xmax;
if N >= 2
    z(1) = max(z(2)/2, 1e-12);
else
    z(1) = 1e-12;
end

Phi = z .^ (pows(:).');

xSafe = x;
if N >= 2
    xSafe(1) = max(x(2)/2, 1e-12);
else
    xSafe(1) = 1e-12;
end

nEq = numel(eqRows);
nUse = numel(useIdx);
Theta = zeros(nEq * nUse, K);
Ut = zeros(nEq * nUse, 1);

rowStart = 1;
for kk = 1:nUse
    k = useIdx(kk);
    u_k = u(:, k);
    Dall = bsxfun(@times, u_k, Phi);

    switch operatorMode
        case 'pbe'
            % PBE-to-PBE library in the same count variables used by the FPT generator.
            N_k = N_num(:, k);
            Dall = bsxfun(@times, N_k, Phi);
            Ball = B(eqRows, :) * Dall;

        case 'fixedpivot'
            % Birth part from the same fixed-pivot redistribution matrix used in data generation.
            BallAll = bsxfun(@rdivide, B * bsxfun(@times, Delta, Dall), Delta);
            Ball = BallAll(eqRows, :);

        case 'analytic'
            switch daughterMode
                case 'uniform'
                    Fall = bsxfun(@times, 2 ./ xSafe, Dall);
                    Fall(1, :) = 0;
                    Call = cumtrapz(x, Fall, 1);
                    Ball = Call(end, :) - Call(eqRows, :);

                case 'equalbinary'
                    Ball = 4 * interp1(x, Dall, 2*x(eqRows), 'linear', 0);

                otherwise
                    error('Unsupported daughter mode "%s".', daughterMode);
            end

        otherwise
            error('Unknown operatorMode "%s".', operatorMode);
    end

    Theta_k = Ball - Dall(eqRows, :);
    rows = rowStart:(rowStart + nEq - 1);
    Theta(rows, :) = Theta_k;
    Ut(rows) = ut(eqRows, k);
    rowStart = rowStart + nEq;
end

rhs_des = strings(K, 1);
for k = 1:K
    rhs_des(k) = sprintf('fixed-pivot breakage operator with Gamma basis (x/xmax)^%g', pows(k));
end

identity = repmat("Bkg", K, 1);

lib = struct();
lib.dataFile = dataFile;
lib.x = x;
lib.tspan = tspan;
lib.N0 = N0;
lib.B = B;
lib.Delta = Delta;
lib.N_num = N_num;
lib.N_dot = N_dot;
lib.u = u;
lib.ut = ut;
lib.Gamma_true = Gamma_true;
lib.pows = pows(:);
lib.Phi = Phi;
lib.validRows = validRows;
lib.kernelMode = kernelMode;
lib.kernelParams = kernelParams;
lib.daughterMode = daughterMode;
lib.utMode = utMode;
lib.snapshotStride = snapshotStride;
lib.operatorMode = operatorMode;
lib.useIdx = useIdx;
end

function ut = finite_diff_time(U, t)
% First derivative along the time dimension for nonuniform time grids.

[n, m] = size(U);
if m < 2
    error('Need at least two time points.');
end

ut = zeros(n, m);
ut(:,1) = (U(:,2) - U(:,1)) / (t(2) - t(1));
ut(:,m) = (U(:,m) - U(:,m-1)) / (t(m) - t(m-1));

for k = 2:m-1
    h1 = t(k) - t(k-1);
    h2 = t(k+1) - t(k);

    a = -h2 / (h1 * (h1 + h2));
    b = (h2 - h1) / (h1 * h2);
    c = h1 / (h2 * (h1 + h2));

    ut(:,k) = a * U(:,k-1) + b * U(:,k) + c * U(:,k+1);
end
end
