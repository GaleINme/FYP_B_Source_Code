function generate_pure_breakage_data(kernelMode, gridMode, daughterMode, opts)
% Generate synthetic pure-breakage PBE data using the fixed pivot technique.
%
% Inputs:
%   kernelMode   : 'powerlaw', 'lit1', or 'cnc2022'
%   gridMode     : 'uniform' or 'geometric'
%   daughterMode : 'equalbinary' or 'uniform'
%   opts         : optional struct with N, Nt, tEnd, xmax, s,
%                  initialNumberDensity, initialPosition, initialWidth,
%                  saveFileName, makePlots, RelTol, AbsTol

if nargin < 1 || isempty(kernelMode)
    kernelMode = 'lit1';
end
if nargin < 2 || isempty(gridMode)
    gridMode = 'uniform';
end
if nargin < 3 || isempty(daughterMode)
    daughterMode = 'uniform';
end
if nargin < 4 || isempty(opts)
    opts = struct();
end

N = get_option(opts, 'N', 5000);
Nt = get_option(opts, 'Nt', 100);
xmax = get_option(opts, 'xmax', 2500e-6);
s = get_option(opts, 's', 1.05);
saveFileName = get_option(opts, 'saveFileName', fullfile('data files', 'pure_breakage_data.mat'));
makePlots = get_option(opts, 'makePlots', true);
initialMode = 'smooth';
initialPosition = get_option(opts, 'initialPosition', 0.75 * xmax);
initialWidth = get_option(opts, 'initialWidth', 0.08 * xmax);
initialNumberDensity = get_option(opts, 'initialNumberDensity', 1 / (sqrt(2*pi) * initialWidth));

RelTol = get_option(opts, 'RelTol', 1e-10);
AbsTol = get_option(opts, 'AbsTol', 1e-12);

if N < 3 || abs(N - round(N)) > 0
    error('N must be an integer of at least 3.');
end
if Nt < 2 || abs(Nt - round(Nt)) > 0
    error('Nt must be an integer of at least 2.');
end
if xmax <= 0
    error('xmax must be positive.');
end
if s <= 1
    error('s must be larger than 1.');
end
if RelTol <= 0 || AbsTol <= 0
    error('RelTol and AbsTol must be positive.');
end

switch lower(char(gridMode))
    case 'uniform'
        [x, xh] = make_uniform_pivots(xmax, N);
    case 'geometric'
        [x, xh] = make_geometric_pivots_with_zero(xmax, s, N);
    otherwise
        error('Unknown gridMode. Use "uniform" or "geometric".');
end

Delta = diff(xh);

N0 = make_initial_population(x, Delta, opts);

[Gamma_true, kernelParams] = make_true_kernel(x, kernelMode, opts);
gammaMax = max(Gamma_true);
if gammaMax <= 0
    error('Gamma_true is zero everywhere.');
end

autoTEnd = min(0.02, 2 / gammaMax);
tEnd = get_option(opts, 'tEnd', autoTEnd);
if tEnd <= 0
    error('tEnd must be positive.');
end
tspan = linspace(0, tEnd, Nt);

fprintf('Fixed-pivot pure-breakage data generation\n');
fprintf('Kernel mode   : %s\n', kernelMode);
fprintf('Grid mode     : %s\n', gridMode);
fprintf('Daughter mode : %s\n', daughterMode);
fprintf('Initial mode  : %s\n', initialMode);
fprintf('N pivots      : %d\n', N);
fprintf('Nt snapshots  : %d\n', Nt);
fprintf('x(end)        : %.6e\n', x(end));
fprintf('Gamma max     : %.6e\n', gammaMax);
fprintf('tEnd          : %.6e\n\n', tEnd);

B = build_fp_birth_matrix_hat(x, daughterMode);

parentMask = x > 0;
daughterNumber = sum(B(:, parentMask), 1);
daughterMass = x.' * B(:, parentMask);
parentSizes = x(parentMask).';

fprintf('Daughter redistribution checks\n');
fprintf('Max daughter-number error = %.3e\n', max(abs(daughterNumber - 2)));
fprintf('Max daughter-mass error   = %.3e\n\n', max(abs(daughterMass - parentSizes)));

A_true = B * diag(Gamma_true) - diag(Gamma_true);
odeOpts = odeset('RelTol', RelTol, 'AbsTol', AbsTol, 'NonNegative', 1:N);

[t_num, N_num] = ode15s(@(~, Nstate) A_true * Nstate, tspan, N0, odeOpts);
t_num = t_num.';
N_num = N_num.';

N_dot = A_true * N_num;
mass_true = x.' * N_num;
nbar_num = N_num ./ Delta;

fprintf('Forward simulation checks\n');
fprintf('Minimum N_i           = %.3e\n', min(N_num(:)));
fprintf('Max mass drift (true) = %.3e\n\n', max(abs(mass_true - mass_true(1))));

[saveDir, ~, ~] = fileparts(saveFileName);
if ~isempty(saveDir) && ~isfolder(saveDir)
    mkdir(saveDir);
end

save(saveFileName, ...
    'x', 'xh', 'Delta', 'tspan', 'tEnd', 't_num', 'N0', ...
    'B', 'A_true', 'Gamma_true', 'N_num', 'N_dot', ...
    'nbar_num', 'mass_true', 'kernelMode', 'gridMode', ...
    'daughterMode', 'initialMode', 'initialNumberDensity', ...
    'initialPosition', 'initialWidth', 's', 'RelTol', 'AbsTol', ...
    'kernelParams', '-v7.3');

fprintf('Saved data to "%s"\n', saveFileName);

if makePlots
    plot_generation_diagnostics(x, tspan, N_num, Gamma_true, mass_true, kernelMode, gridMode, daughterMode);
end
end

function value = get_option(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end

function N0 = make_initial_population(x, Delta, opts)
x0 = get_option(opts, 'initialPosition', 0.75 * max(x));
width = get_option(opts, 'initialWidth', 0.08 * max(x));
density = get_option(opts, 'initialNumberDensity', 1 / (sqrt(2*pi) * width));

if width <= 0
    error('initialWidth must be positive.');
end
if density < 0
    error('initialNumberDensity must be nonnegative.');
end

n0 = density .* exp(-0.5 * ((x - x0) ./ width).^2);
n0(x <= 0) = 0;
N0 = n0(:) .* Delta(:);
end

function [x, xh] = make_uniform_pivots(xmax, N)
x = linspace(0, xmax, N).';

xh = zeros(N+1, 1);
xh(1) = 0;
for i = 2:N
    xh(i) = 0.5 * (x(i-1) + x(i));
end
xh(N+1) = x(N) + 0.5 * (x(N) - x(N-1));
end

function [x, xh] = make_geometric_pivots_with_zero(xmax, s, N)
if N < 3
    error('N must be at least 3.');
end
if s <= 1
    error('s must be larger than 1.');
end

x = zeros(N, 1);
exponents = (N-2):-1:0;
x(2:end) = xmax ./ (s .^ exponents).';

xh = zeros(N+1, 1);
xh(1) = 0;
for i = 2:N
    xh(i) = 0.5 * (x(i-1) + x(i));
end
xh(N+1) = x(N) + 0.5 * (x(N) - x(N-1));
end

function [Gamma, params] = make_true_kernel(x, kernelMode, opts)
if nargin < 3 || isempty(opts)
    opts = struct();
end

switch lower(char(kernelMode))
    case 'powerlaw'
        params = struct();
        params.xref = max(x(end), 1e-12);
        Gamma = 12 * sqrt(x./params.xref);
        Gamma(1) = 0;

    case 'powerlaw2'
        params = struct();
        params.xref = max(x(end), 1e-12);
        Gamma = (x./params.xref).^2;
        Gamma(1) = 0;

    case 'lit1'
        params = struct();
        params.epsi = 2000;
        params.rho = 997;
        params.delta_P = 1150;

        xeff = max(x, 1e-12);
        ST_bubble = (params.delta_P / 6) .* xeff;
        inside = 8.2 .* (params.epsi .* xeff).^(2/3) ...
            - 12 .* ST_bubble ./ (xeff .* params.rho);
        inside = max(inside, 0);

        Gamma = 0.25 .* sqrt(inside) ./ xeff;
        Gamma(1) = 0;

    case 'siva2022'
        [Gamma, params] = make_cnc2022_kernel(x, opts);

    otherwise
        error('Unknown kernelMode. Use "powerlaw", "powerlaw2", "lit1", or "siva2022".');
end

Gamma = Gamma(:);
end

function [Gamma, params] = make_cnc2022_kernel(x, opts)
params = default_cnc2022_params(get_option(opts, 'paperCase', 'ol10'));
if isfield(opts, 'kernelParams') && ~isempty(opts.kernelParams)
    override = opts.kernelParams;
    fields = fieldnames(override);
    for i = 1:numel(fields)
        params.(fields{i}) = override.(fields{i});
    end
end

params.lambda = params.mu_d / params.mu_c;

switch lower(char(get_option(params, 'rateCoordinate', 'volume_from_diameter')))
    case 'volume_from_diameter'
        v = (pi / 6) .* max(x, 0).^3;
    case 'direct'
        v = max(x, 0);
    otherwise
        error('Unknown cnc2022 rateCoordinate. Use "volume_from_diameter" or "direct".');
end

vEff = max(v, realmin);
epsi = params.epsi;

hInertial = params.K1 .* vEff.^(-2/9) .* epsi.^(1/3) .* ...
    exp(-(params.K2 .* params.gamma) ./ ...
    (params.rho_d .* vEff.^(5/9) .* epsi.^(2/3)));

hViscous = params.K3 .* sqrt(2/pi) .* sqrt((epsi .* params.rho_d) ./ params.mu_d) .* ...
    exp(-(params.K4 .* params.gamma.^2 .* params.lambda) ./ ...
    (vEff.^(2/3) .* epsi .* params.mu_c .* params.rho_d));

Gamma = hInertial + hViscous;
Gamma(~isfinite(Gamma)) = 0;
Gamma(x <= 0) = 0;
end

function params = default_cnc2022_params(paperCase)
params = struct();

switch lower(char(paperCase))
    case {'ol1', 'ol_el_2', 'cnc_rich'}
        params.K1 = 1.8578e-6;
        params.K2 = 4.6501e-4;
        params.K3 = 1.5966e-4;
        params.K4 = 3.2356e-7;

    case {'ol5', 'ol_el_10'}
        params.K1 = 2.5293e-6;
        params.K2 = 1.7450e-3;
        params.K3 = 1.9124e-4;
        params.K4 = 1.5454e-6;

    case {'ol10', 'ol_el_20'}
        params.K1 = 5.3125e-5;
        params.K2 = 9.9974e-2;
        params.K3 = 1.6125e-5;
        params.K4 = 1.4272e-7;

    case {'ol15', 'ol_el_30', 'cnc_poor'}
        params.K1 = 1.9565e-4;
        params.K2 = 1.6214e-1;
        params.K3 = 1.7896e-5;
        params.K4 = 1.3693e-7;

    otherwise
        error('Unknown paperCase "%s". Use ol1, ol5, ol10, or ol15.', paperCase);
end

params.paperCase = char(paperCase);
params.epsi = 2000;             % turbulent energy dissipation rate, m^2/s^3
params.rho_d = 891.0;           % dispersed phase density, kg/m^3
params.mu_d = 0.0692;           % dispersed phase viscosity, Pa.s
params.mu_c = 0.00093;          % continuous phase viscosity, Pa.s
params.gamma = 39.9e-3;         % interfacial tension, N/m
params.rateCoordinate = 'volume_from_diameter';
end

function B = build_fp_birth_matrix_hat(x, daughterMode)
% B(i,j) = integral b(v|x_j) * w_i(v) dv.

N = numel(x);
B = zeros(N, N);

for j = 1:N
    xj = x(j);
    if xj <= 0
        continue;
    end

    switch lower(char(daughterMode))
        case 'uniform'
            betaConst = 2 / xj;
            for i = 1:N
                B(i,j) = betaConst * integrate_hat_exact(i, x, xj);
            end

        case 'equalbinary'
            mu = 0.5 * xj;
            for i = 1:N
                B(i,j) = 2 * hat_value(i, x, mu);
            end

        otherwise
            error('Unknown daughterMode. Use "equalbinary" or "uniform".');
    end
end
end

function val = integrate_hat_exact(i, x, xj)
N = numel(x);
val = 0;

if i == 1
    xL = x(1);
    xR = x(2);
    a = max(0, xL);
    b = min(xR, xj);
    if b > a
        val = ((xR - a)^2 - (xR - b)^2) / (2 * (xR - xL));
    end
elseif i == N
    xL = x(N-1);
    xC = x(N);
    a = max(0, xL);
    b = min(xC, xj);
    if b > a
        val = ((b - xL)^2 - (a - xL)^2) / (2 * (xC - xL));
    end
else
    xL = x(i-1);
    xC = x(i);
    xR = x(i+1);

    a = max(0, xL);
    b = min(xC, xj);
    if b > a
        val = val + ((b - xL)^2 - (a - xL)^2) / (2 * (xC - xL));
    end

    a = max(0, xC);
    b = min(xR, xj);
    if b > a
        val = val + ((xR - a)^2 - (xR - b)^2) / (2 * (xR - xC));
    end
end
end

function w = hat_value(i, x, v)
N = numel(x);
w = 0;

if v < x(1) || v > x(end)
    return;
end

if i == 1
    xL = x(1);
    xR = x(2);
    if v >= xL && v <= xR
        w = (xR - v) / (xR - xL);
    end
elseif i == N
    xL = x(N-1);
    xC = x(N);
    if v >= xL && v <= xC
        w = (v - xL) / (xC - xL);
    end
else
    xL = x(i-1);
    xC = x(i);
    xR = x(i+1);
    if v >= xL && v <= xC
        w = (v - xL) / (xC - xL);
    elseif v >= xC && v <= xR
        w = (xR - v) / (xR - xC);
    end
end

if abs(w) < 1e-14
    w = 0;
end
end

function plot_generation_diagnostics(x, tspan, N_num, Gamma_true, mass_true, kernelMode, gridMode, daughterMode)
snapIdx = unique([1, round(numel(tspan)/4), round(numel(tspan)/2), round(3*numel(tspan)/4), numel(tspan)]);
x_um = 1e6 * x;

figure('Name', 'True breakage kernel');
plot(x_um, Gamma_true, 'r-', 'LineWidth', 1.8);
grid on;
xlabel('Particle size, x (um)');
ylabel('Gamma(x)');
title(sprintf('True breakage kernel (%s)', kernelMode));

figure('Name', 'Distribution curves');
hold on;
for p = 1:numel(snapIdx)
    k = snapIdx(p);
    Nk = N_num(:, k);
    Nk = Nk / max(sum(Nk), eps);
    semilogy(x_um, Nk, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('t = %.3e', tspan(k)));
end
grid on;
xlabel('Particle size, x (um)');
ylabel('Normalized number fraction');
title(sprintf('PSD evolution | grid=%s | daughter=%s', gridMode, daughterMode));
legend('Location', 'best');
xlim([max(x_um(2), eps), x_um(end)]);

figure('Name', 'Mass conservation');
plot(tspan, mass_true, 'r-', 'LineWidth', 1.8);
grid on;
xlabel('Time, t');
ylabel('sum x_i N_i');
title('Mass conservation check');
end
