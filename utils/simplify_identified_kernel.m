function post = simplify_identified_kernel(resultFile, figureDir, doExport, nFit)
%SIMPLIFY_IDENTIFIED_KERNEL Fit compact post-processed models to Gamma(x).
%
% The STLS result is a sparse non-integer power expansion. This helper
% keeps that identified curve, then fits a smaller set of interpretable
% candidate rate-kernel shapes and selects the simplest candidate with a
% low relative error.

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(figureDir)
    figureDir = 'figures';
end
if nargin < 3 || isempty(doExport)
    doExport = true;
end
if nargin < 4 || isempty(nFit)
    nFit = 3000;
end

if ~isfile(resultFile)
    error('Result file "%s" not found.', resultFile);
end

S = load(resultFile);
requiredFields = {'x','pows','Xi'};
for k = 1:numel(requiredFields)
    if ~isfield(S, requiredFields{k})
        error('Missing "%s" in "%s".', requiredFields{k}, resultFile);
    end
end

x = S.x(:);
pows = S.pows(:);
Xi = S.Xi(:);
xmax = max(x);

if isfield(S, 'Gamma_stls')
    gamma = S.Gamma_stls(:);
elseif isfield(S, 'Phi')
    gamma = S.Phi * Xi;
else
    z = x ./ xmax;
    z(z <= 0) = min(z(z > 0)) / 2;
    gamma = z .^ (pows.') * Xi;
end

gamma = max(real(gamma), 0);
gamma(~isfinite(gamma)) = 0;
if ~isempty(gamma)
    gamma(1) = 0;
end

fitRows = isfinite(x) & isfinite(gamma);
if isfield(S, 'validRows') && ~isempty(S.validRows)
    validRows = S.validRows(:);
    validRows = validRows(validRows >= 1 & validRows <= numel(x));
    if ~isempty(validRows)
        fitRows(:) = false;
        fitRows(validRows(1):validRows(end)) = true;
    end
end

xData = x(fitRows);
yData = gamma(fitRows);
if numel(xData) < 4 || max(yData) <= 0
    error('Not enough positive identified-kernel data to post-process.');
end

xfit = linspace(min(xData), max(xData), nFit).';
yfit = interp1(xData, yData, xfit, 'pchip');
yfit = max(yfit, 0);

info = classify_behaviour(xfit, yfit);

candidates = {};
candidates{end+1} = fit_constant(xfit, yfit);
candidates{end+1} = fit_powerlaw(xfit, yfit);

if info.hasThreshold || info.isMonotoneIncreasing
    candidates{end+1} = fit_threshold_rise(xfit, yfit, info);
end

if info.isSinglePeak
    candidates{end+1} = fit_rise_decay_peak(xfit, yfit, info);
    candidates{end+1} = fit_lognormal_peak(xfit, yfit, info);
end

if info.isMonotoneDecreasing
    candidates{end+1} = fit_exp_decay(xfit, yfit, info);
end

post = choose_best_candidate(candidates);
post.sourceResultFile = resultFile;
post.xfit = xfit;
post.gammaTarget = yfit;
post.behaviour = info;
post.candidates = candidates;
post.expression = kernel_expression(post);

fprintf('\n============================================================\n');
fprintf('Post-processed breakage rate kernel\n');
fprintf('============================================================\n');
fprintf('Best model       : %s\n', post.name);
fprintf('Relative L2 error: %.3e\n', post.relerr);
fprintf('Parameters       : %d\n', post.nparam);
fprintf('Expression       : %s\n', post.expression);
fprintf('============================================================\n\n');

[resultDir, ~, ~] = fileparts(resultFile);
if isempty(resultDir)
    resultDir = pwd;
end
postFile = fullfile(resultDir, postprocess_file_name(S));
save(postFile, 'post', '-v7.3');

if doExport && ~isfolder(figureDir)
    mkdir(figureDir);
end

fig = figure('Name', 'Post-processed breakage rate kernel');
plot(1e6 * xfit, yfit, 'g-', 'LineWidth', 1.8); hold on;
plot(1e6 * xfit, post.yhat, 'b--', 'LineWidth', 2.0);
if isfield(S, 'Gamma_true')
    gammaTrue = interp1(x, S.Gamma_true(:), xfit, 'pchip');
    plot(1e6 * xfit, gammaTrue, 'r:', 'LineWidth', 1.8);
    legend('Identified STLS kernel', post.name, 'True kernel', 'Location', 'best');
else
    legend('Identified STLS kernel', post.name, 'Location', 'best');
end
grid on;
xlabel('Particle size, x (um)');
ylabel('Breakage rate, Gamma(x)');
title('Post-processed breakage rate kernel');
try
    ax = gca;
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
catch
end

if doExport
    outFile = fullfile(figureDir, '06_kernel_postprocess.png');
    try
        exportgraphics(fig, outFile, 'Resolution', 300);
    catch
        saveas(fig, outFile);
    end
end
end

function fileName = postprocess_file_name(S)
fileName = 'kernel_postprocess_results.mat';
if isfield(S, 'normalizationMode') && ~isempty(S.normalizationMode)
    mode = normalize_stls_mode(S.normalizationMode);
    if strcmp(mode, 'none')
        fileName = 'kernel_postprocess_results_no_normalization.mat';
    end
end
end

function info = classify_behaviour(x, y)
y = max(y(:), 0);
win = min(21, numel(y));
if mod(win, 2) == 0
    win = win - 1;
end
if win >= 5
    ys = smoothdata(y, 'sgolay', win);
else
    ys = y;
end

[ypeak, ipk] = max(ys);
dy = gradient(ys, x(:));
tol = 0.02 * max(max(abs(dy)), eps);

info.isMonotoneIncreasing = all(dy >= -tol);
info.isMonotoneDecreasing = all(dy <= tol);

ith = find(ys >= 0.02 * max(ypeak, eps), 1, 'first');
if isempty(ith)
    ith = 1;
end
info.xStart = x(ith);
info.hasThreshold = max(ys(1:ith)) < 0.05 * max(ypeak, eps);

s = sign(dy);
s(s == 0) = 1;
peaks = sum((s(1:end-1) > 0) & (s(2:end) < 0));
info.isSinglePeak = peaks == 1;
info.xPeak = x(ipk);
info.yPeak = ypeak;
end

function best = choose_best_candidate(candidates)
ok = ~cellfun(@isempty, candidates);
candidates = candidates(ok);
if isempty(candidates)
    error('No post-processing candidate models were generated.');
end

errs = cellfun(@(c) c.relerr, candidates);
acceptable = find(errs < 0.05);
if isempty(acceptable)
    [~, idx] = min(errs);
    best = candidates{idx};
    return;
end

sub = candidates(acceptable);
npar = cellfun(@(c) c.nparam, sub);
err2 = cellfun(@(c) c.relerr, sub);
score = npar + 10 * err2;
[~, idx] = min(score);
best = sub{idx};
end

function out = fit_constant(~, y)
C = mean(y);
yhat = C * ones(size(y));
out = make_output('constant', struct('C', C), yhat, y, 1);
end

function out = fit_powerlaw(x, y)
xref = max(x);
z = max(x ./ xref, eps);
pos = y > 0;
if nnz(pos) >= 2
    coeff = polyfit(log(z(pos)), log(y(pos)), 1);
    p0 = coeff(1);
    A0 = exp(coeff(2));
else
    p0 = 1;
    A0 = max(y);
end

lb = [0, -20];
ub = [10 * max(y), 20];
p = fit_bounded(@model, [A0, p0], lb, ub, x, y);
yhat = model(p, x);
params = struct('A', p(1), 'p', p(2), 'xref', xref);
out = make_output('power law', params, yhat, y, 2);

    function yy = model(pp, xx)
        yy = pp(1) .* max(xx ./ xref, eps) .^ pp(2);
    end
end

function out = fit_threshold_rise(x, y, info)
xmin = min(x);
xmax = max(x);
span = max(xmax - xmin, eps);
p0 = [info.xStart, max(y), 1, min(y)];
lb = [xmin, 0, 0.05, 0];
ub = [xmax - 1e-6 * span, 10 * max(y), 10, max(y)];
p = fit_bounded(@model, p0, lb, ub, x, y);
yhat = model(p, x);
params = struct('xs', p(1), 'A', p(2), 'p', p(3), 'C', p(4));
out = make_output('thresholded power rise', params, yhat, y, 4);

    function yy = model(pp, xx)
        denom = max(xmax - pp(1), eps);
        zz = max((xx - pp(1)) ./ denom, 0);
        yy = pp(4) + pp(2) .* zz .^ pp(3);
    end
end

function out = fit_rise_decay_peak(x, y, info)
xmin = min(x);
xmax = max(x);
span = max(xmax - xmin, eps);
C0 = median(y(end - max(5, round(0.1 * numel(y))) + 1:end));
A0 = max(info.yPeak - C0, 1e-8);
tr0 = max((info.xPeak - info.xStart) / 3, span / 100);
td0 = max((xmax - info.xPeak) / 3, span / 100);
p0 = [info.xStart, tr0, td0, C0, A0];
lb = [xmin, span / 1e6, span / 1e6, 0, 0];
ub = [info.xPeak, 10 * span, 10 * span, 10 * max(y), 10 * max(y)];
p = fit_bounded(@model, p0, lb, ub, x, y);
yhat = model(p, x);
params = struct('xs', p(1), 'tau_r', p(2), 'tau_d', p(3), 'C', p(4), 'A', p(5));
out = make_output('thresholded rise-decay', params, yhat, y, 5);

    function yy = model(pp, xx)
        yy = zeros(size(xx));
        m = xx >= pp(1);
        zz = xx(m) - pp(1);
        yy(m) = (1 - exp(-zz ./ pp(2))) .* (pp(4) + pp(5) .* exp(-zz ./ pp(3)));
    end
end

function out = fit_lognormal_peak(x, y, info)
xpos = max(x, min(x(x > 0)));
mu0 = log(max(info.xPeak, min(xpos)));
sigma0 = 0.5;
C0 = min(y);
A0 = max(y) - C0;
p0 = [A0, mu0, sigma0, C0];
lb = [0, log(min(xpos)), 0.02, 0];
ub = [10 * max(y), log(max(xpos)), 5, max(y)];
p = fit_bounded(@model, p0, lb, ub, x, y);
yhat = model(p, x);
params = struct('A', p(1), 'x0', exp(p(2)), 'sigma', p(3), 'C', p(4));
out = make_output('lognormal peak', params, yhat, y, 4);

    function yy = model(pp, xx)
        xx = max(xx, min(xpos));
        yy = pp(4) + pp(1) .* exp(-0.5 .* ((log(xx) - pp(2)) ./ pp(3)) .^ 2);
    end
end

function out = fit_exp_decay(x, y, info)
xmin = min(x);
xmax = max(x);
span = max(xmax - xmin, eps);
C0 = median(y(end - max(5, round(0.1 * numel(y))) + 1:end));
A0 = max(y(1) - C0, 1e-8);
p0 = [xmin, A0, span / 3, C0];
lb = [xmin, 0, span / 1e6, 0];
ub = [info.xPeak, 10 * max(y), 10 * span, 10 * max(y)];
p = fit_bounded(@model, p0, lb, ub, x, y);
yhat = model(p, x);
params = struct('xs', p(1), 'A', p(2), 'tau', p(3), 'C', p(4));
out = make_output('exponential decay', params, yhat, y, 4);

    function yy = model(pp, xx)
        zz = max(xx - pp(1), 0);
        yy = pp(4) + pp(2) .* exp(-zz ./ pp(3));
    end
end

function p = fit_bounded(model, p0, lb, ub, x, y)
lb = lb(:).';
ub = ub(:).';
badBounds = ub <= lb;
if any(badBounds)
    ub(badBounds) = lb(badBounds) + max(abs(lb(badBounds)), 1) * 100 * eps;
end
p0 = min(max(p0(:).', lb), ub);
u0 = to_unbounded(p0, lb, ub);
opts = optimset('Display', 'off', 'MaxIter', 3000, 'MaxFunEvals', 12000);
obj = @(u) objective(from_unbounded(u, lb, ub), model, x, y);
u = fminsearch(obj, u0, opts);
p = from_unbounded(u, lb, ub);
end

function val = objective(p, model, x, y)
yhat = model(p, x);
bad = ~isfinite(yhat);
yhat(bad) = 0;
r = yhat(:) - y(:);
val = sum(r .^ 2) / max(sum(y(:) .^ 2), eps);
end

function u = to_unbounded(p, lb, ub)
range = ub - lb;
q = (p - lb) ./ range;
q = min(max(q, 1e-8), 1 - 1e-8);
u = log(q ./ (1 - q));
end

function p = from_unbounded(u, lb, ub)
s = 1 ./ (1 + exp(-u));
p = lb + (ub - lb) .* s;
end

function out = make_output(name, params, yhat, y, nparam)
yhat = max(real(yhat(:)), 0);
out = struct();
out.name = name;
out.params = params;
out.yhat = yhat;
out.relerr = norm(yhat - y(:), 2) / max(norm(y(:), 2), 1e-14);
out.nparam = nparam;
end

function expr = kernel_expression(post)
p = post.params;
switch post.name
    case 'constant'
        expr = sprintf('Gamma(x) = %.6g', p.C);
    case 'power law'
        expr = sprintf('Gamma(x) = %.6g * (x / %.6g)^{%.6g}', p.A, p.xref, p.p);
    case 'thresholded power rise'
        expr = sprintf('Gamma(x) = %.6g + %.6g * max((x - %.6g) / (xmax - %.6g), 0)^{%.6g}', ...
            p.C, p.A, p.xs, p.xs, p.p);
    case 'thresholded rise-decay'
        expr = sprintf('Gamma(x) = H(x - %.6g) * (1 - exp(-(x - %.6g) / %.6g)) * (%.6g + %.6g * exp(-(x - %.6g) / %.6g))', ...
            p.xs, p.xs, p.tau_r, p.C, p.A, p.xs, p.tau_d);
    case 'lognormal peak'
        expr = sprintf('Gamma(x) = %.6g + %.6g * exp(-0.5 * (log(x / %.6g) / %.6g)^2)', ...
            p.C, p.A, p.x0, p.sigma);
    case 'exponential decay'
        expr = sprintf('Gamma(x) = %.6g + %.6g * exp(-max(x - %.6g, 0) / %.6g)', ...
            p.C, p.A, p.xs, p.tau);
    otherwise
        expr = sprintf('Gamma(x) model: %s', post.name);
end
end
