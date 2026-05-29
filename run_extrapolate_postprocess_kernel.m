% Extrapolate the post-processed rate kernel and compare with the true kernel.
%
% Edit cfg.extrapolate in setting.m to choose the result file and
% extrapolation extent. For the CNC/Siva-Ho 2022 kernel, the true kernel is evaluated from
% the saved kernel parameters, so the comparison can extend beyond the
% original pivot grid.

clear; clc; close all

cfg = setting();
cd(cfg.rootDir);
addpath(cfg.dirs.utils);
cfg = setup_pure_breakage_workflow(cfg, true);
if cfg.workflow.validateConfig
    validate_pure_breakage_config(cfg, true);
end

resultFile = stls_result_file(cfg, cfg.extrapolate.resultMode);
extrapolateFactor = cfg.extrapolate.extrapolateFactor;
extrapolateToX = cfg.extrapolate.extrapolateToX;
nPlot = cfg.extrapolate.nPlot;
plotScale = cfg.extrapolate.plotScale;
doExport = cfg.extrapolate.export;
outFile = cfg.extrapolate.outputFile;

%% Load result and post-processed model
if ~isfile(resultFile)
    error('Result file "%s" not found. Run the identification workflow first.', resultFile);
end

S = load(resultFile);
if ~isfield(S, 'x')
    error('Missing "x" in "%s".', resultFile);
end

post = load_post_kernel(S, resultFile);

xOriginal = S.x(:);
xOriginal = xOriginal(isfinite(xOriginal) & xOriginal >= 0);
xMin = min(xOriginal);
xMaxOriginal = max(xOriginal);

if isempty(extrapolateToX)
    xMaxPlot = extrapolateFactor * xMaxOriginal;
else
    xMaxPlot = extrapolateToX;
end
if xMaxPlot <= xMaxOriginal
    error('Extrapolation maximum must be larger than the original max x = %.6e.', xMaxOriginal);
end

xPlot = linspace(xMin, xMaxPlot, nPlot).';
if numel(xOriginal) >= 2 && xPlot(1) == 0
    xPlot(1) = 0;
end

GammaPost = evaluate_post_kernel_fixed_domain(post, xPlot);
GammaTrue = evaluate_true_kernel_from_result(S, xPlot);

origMask = xPlot <= xMaxOriginal;
extraMask = xPlot > xMaxOriginal;

errOriginal = kernel_error(GammaPost(origMask), GammaTrue(origMask));
errExtra = kernel_error(GammaPost(extraMask), GammaTrue(extraMask));
errAll = kernel_error(GammaPost, GammaTrue);

fprintf('\n============================================================\n');
fprintf('Post-process kernel extrapolation check\n');
fprintf('============================================================\n');
fprintf('Result file             : %s\n', resultFile);
fprintf('Post model              : %s\n', post.name);
if isfield(post, 'expression')
    fprintf('Post expression         : %s\n', post.expression);
end
fprintf('Original x max          : %.6e m (%.3f um)\n', xMaxOriginal, 1e6*xMaxOriginal);
fprintf('Extrapolated x max      : %.6e m (%.3f um)\n', xMaxPlot, 1e6*xMaxPlot);
fprintf('Extrapolation factor    : %.3g\n\n', xMaxPlot / xMaxOriginal);
print_error('Original domain', errOriginal);
print_error('Extrapolated domain', errExtra);
print_error('Full plotted domain', errAll);
fprintf('============================================================\n\n');

%% Plot
if doExport && ~isfolder(cfg.dirs.figures)
    mkdir(cfg.dirs.figures);
end

fig = figure('Name', '09 Postprocess Extrapolation');
plot(1e6*xPlot, GammaTrue, 'r-', 'LineWidth', 2.0); hold on;
plot(1e6*xPlot, GammaPost, 'b--', 'LineWidth', 2.0);
xline(1e6*xMaxOriginal, ':', 'LineWidth', 1.4);
grid on;
xlabel('Particle size, x (um)');
ylabel('Breakage rate, Gamma(x)');
title('Post-processed Kernel Extrapolation');
legend('True kernel', 'Post-processed kernel', 'Original max x', 'Location', 'best');
set(gca, 'YScale', plotScale);

try
    ax = gca;
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
catch
end

if doExport
    try
        exportgraphics(fig, outFile, 'Resolution', 300);
    catch
        saveas(fig, outFile);
    end
    fprintf('Saved extrapolation plot to "%s".\n', outFile);
end

function post = load_post_kernel(S, resultFile)
if isfield(S, 'postKernel')
    post = S.postKernel;
    return;
end

[resultDir, ~, ~] = fileparts(resultFile);
postFiles = {'kernel_postprocess_results.mat'};
if isfield(S, 'normalizationMode') && strcmp(normalize_stls_mode(S.normalizationMode), 'none')
    postFiles = {'kernel_postprocess_results_no_normalization.mat', ...
        'kernel_postprocess_results.mat'};
end

for i = 1:numel(postFiles)
    postFile = fullfile(resultDir, postFiles{i});
    if isfile(postFile)
        P = load(postFile, 'post');
        if isfield(P, 'post')
            post = P.post;
            return;
        end
    end
end

error('No post-processed kernel found. Run simplify_identified_kernel or run_plot_results first.');
end

function Gamma = evaluate_post_kernel_fixed_domain(post, x)
% Keep the original fitting xmax fixed during extrapolation. The shared
% helper uses max(x), which would change the thresholded-power model when
% the plotting range is extended.
x = x(:);
p = post.params;

switch post.name
    case 'constant'
        Gamma = p.C * ones(size(x));

    case 'power law'
        Gamma = p.A .* max(x ./ p.xref, eps) .^ p.p;

    case 'thresholded power rise'
        if isfield(post, 'xfit') && ~isempty(post.xfit)
            fitXmax = max(post.xfit(:));
        else
            fitXmax = max(x);
        end
        denom = max(fitXmax - p.xs, eps);
        z = max((x - p.xs) ./ denom, 0);
        Gamma = p.C + p.A .* z .^ p.p;

    case 'thresholded rise-decay'
        Gamma = zeros(size(x));
        m = x >= p.xs;
        z = x(m) - p.xs;
        Gamma(m) = (1 - exp(-z ./ p.tau_r)) .* ...
            (p.C + p.A .* exp(-z ./ p.tau_d));

    case 'lognormal peak'
        xPositive = x(x > 0);
        if isempty(xPositive)
            xeff = eps * ones(size(x));
        else
            xeff = max(x, min(xPositive));
        end
        Gamma = p.C + p.A .* exp(-0.5 .* (log(xeff ./ p.x0) ./ p.sigma) .^ 2);

    case 'exponential decay'
        z = max(x - p.xs, 0);
        Gamma = p.C + p.A .* exp(-z ./ p.tau);

    otherwise
        error('Unknown post-processed kernel model "%s".', post.name);
end

Gamma = max(real(Gamma), 0);
Gamma(~isfinite(Gamma)) = 0;
if ~isempty(Gamma)
    Gamma(1) = 0;
end
end

function Gamma = evaluate_true_kernel_from_result(S, x)
x = x(:);
mode = 'generic';
if isfield(S, 'kernelMode')
    mode = lower(char(S.kernelMode));
end

if isfield(S, 'kernelParams')
    params = S.kernelParams;
else
    params = struct();
end

switch mode
    case 'powerlaw'
        xref = get_field(params, 'xref', max(S.x(:)));
        Gamma = 12 .* sqrt(max(x ./ xref, 0));
        Gamma(x <= 0) = 0;

    case 'powerlaw2'
        xref = get_field(params, 'xref', max(S.x(:)));
        Gamma = max(x ./ xref, 0) .^ 2;
        Gamma(x <= 0) = 0;

    case 'lit1'
        params.epsi = get_field(params, 'epsi', 2000);
        params.rho = get_field(params, 'rho', 997);
        params.delta_P = get_field(params, 'delta_P', 1150);
        xeff = max(x, 1e-12);
        ST_bubble = (params.delta_P / 6) .* xeff;
        inside = 8.2 .* (params.epsi .* xeff).^(2/3) ...
            - 12 .* ST_bubble ./ (xeff .* params.rho);
        inside = max(inside, 0);
        Gamma = 0.25 .* sqrt(inside) ./ xeff;
        Gamma(x <= 0) = 0;

    case {'cnc2022', 'siva2022', 'paper', 'lit2'}
        Gamma = evaluate_cnc2022_true_kernel(x, params);

    otherwise
        if isfield(S, 'Gamma_true')
            Gamma = interp1(S.x(:), S.Gamma_true(:), x, 'pchip', 'extrap');
            Gamma = max(Gamma, 0);
        else
            error('Cannot extrapolate true kernel for unknown kernelMode "%s".', mode);
        end
end

Gamma = max(real(Gamma(:)), 0);
Gamma(~isfinite(Gamma)) = 0;
if ~isempty(Gamma)
    Gamma(1) = 0;
end
end

function Gamma = evaluate_cnc2022_true_kernel(x, params)
required = {'K1', 'K2', 'K3', 'K4', 'epsi', 'rho_d', 'mu_d', 'mu_c', 'gamma'};
for i = 1:numel(required)
    if ~isfield(params, required{i})
        error('Missing CNC true-kernel parameter "%s".', required{i});
    end
end

lambda = get_field(params, 'lambda', params.mu_d / params.mu_c);
rateCoordinate = get_field(params, 'rateCoordinate', 'volume_from_diameter');

switch lower(char(rateCoordinate))
    case 'volume_from_diameter'
        v = (pi / 6) .* max(x, 0).^3;
    case 'direct'
        v = max(x, 0);
    otherwise
        error('Unknown cnc2022 rateCoordinate "%s".', rateCoordinate);
end

vEff = max(v, realmin);
epsi = params.epsi;

hInertial = params.K1 .* vEff.^(-2/9) .* epsi.^(1/3) .* ...
    exp(-(params.K2 .* params.gamma) ./ ...
    (params.rho_d .* vEff.^(5/9) .* epsi.^(2/3)));

hViscous = params.K3 .* sqrt(2/pi) .* sqrt((epsi .* params.rho_d) ./ params.mu_d) .* ...
    exp(-(params.K4 .* params.gamma.^2 .* lambda) ./ ...
    (vEff.^(2/3) .* epsi .* params.mu_c .* params.rho_d));

Gamma = hInertial + hViscous;
Gamma(x <= 0) = 0;
end

function err = kernel_error(model, truth)
model = model(:);
truth = truth(:);
mask = isfinite(model) & isfinite(truth);
model = model(mask);
truth = truth(mask);
if isempty(model)
    err.relL2 = NaN;
    err.maxAbs = NaN;
    err.maxRelPoint = NaN;
    return;
end

err.relL2 = norm(model - truth, 2) / max(norm(truth, 2), 1e-14);
err.maxAbs = max(abs(model - truth));
err.maxRelPoint = max(abs(model - truth) ./ max(abs(truth), 1e-14));
end

function print_error(label, err)
fprintf('%s\n', label);
fprintf('  Relative L2 error     : %.3e\n', err.relL2);
fprintf('  Max absolute error    : %.3e\n', err.maxAbs);
fprintf('  Max pointwise rel err : %.3e\n\n', err.maxRelPoint);
end

function value = get_field(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
