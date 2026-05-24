function [validRows, info] = detect_identification_domain(x, N_num, N_dot, mode, params)
% Return pivot rows that are reliable for breakage-kernel identification.

if nargin < 4 || isempty(mode)
    mode = 'lit1';
end
if nargin < 5 || isempty(params)
    params = struct();
end

x = x(:);
N = numel(x);

maskFinite = all(isfinite(N_num), 2) & all(isfinite(N_dot), 2);
maskFinite(1) = false;

ampN  = movmedian(max(abs(N_num), [], 2), 7);
ampDt = movmedian(max(abs(N_dot), [], 2), 7);

relN  = ampN  / max(max(ampN),  1e-30);
relDt = ampDt / max(max(ampDt), 1e-30);
maskSoft = (relN > 1e-12) | (relDt > 1e-12);

switch lower(char(mode))
    case 'lit1'
        if ~isfield(params, 'epsi') || ~isfield(params, 'rho') || ~isfield(params, 'delta_P')
            error('Missing lit1 parameters: epsi, rho, delta_P');
        end

        xMinPhys = ((2 * params.delta_P) / (8.2 * params.rho))^(3/2) / params.epsi;
        iPhys = find(x >= xMinPhys, 1, 'first');

        if isempty(iPhys)
            error('No rows satisfy the physical cutoff.');
        end

        idx = find(maskFinite & maskSoft & ((1:N)' >= iPhys), 1, 'first') - 1;
        if isempty(idx)
            idx = iPhys;
        end

        validRows = (idx:N).';
        info.xMinPhys = xMinPhys;
        info.iPhys = iPhys;
        info.iStart = idx;

    case {'cnc2022', 'siva2022', 'paper', 'lit2'}
        Gamma = evaluate_cnc2022_rate_kernel(x, params);
        gammaMax = max(Gamma(isfinite(Gamma)));
        if isempty(gammaMax) || gammaMax <= 0
            error('No positive finite CNC/PDF rate-kernel values found.');
        end

        rateTol = get_param(params, 'domainRateTol', 1e-10);
        maskRate = isfinite(Gamma) & (Gamma > rateTol * gammaMax);
        candidate = find(maskFinite & maskSoft & maskRate);

        if isempty(candidate)
            candidate = find(maskFinite & maskRate);
        end
        if isempty(candidate)
            error('No rows satisfy the CNC/PDF rate-kernel identification domain.');
        end

        iStart = max(2, candidate(1) - 1);
        iEnd = candidate(end);
        validRows = (iStart:iEnd).';

        info.iStart = iStart;
        info.iEnd = iEnd;
        info.gammaMax = gammaMax;
        info.rateTol = rateTol;
        info.activeRateRows = nnz(maskRate);
        info.note = 'CNC/PDF mode uses finite, dynamically active rows where h(v) is non-negligible.';

    case {'powerlaw', 'powerlaw2'}
        validRows = find(maskFinite);
        if isempty(validRows)
            error('No finite positive-size rows found for "%s" identification.', mode);
        end

        info.iStart = validRows(1);
        info.iEnd = validRows(end);
        info.note = sprintf('%s mode uses the full finite positive-size pivot domain.', mode);

    otherwise
        error('Unknown kernel mode "%s".', mode);
end
end

function Gamma = evaluate_cnc2022_rate_kernel(x, params)
required = {'K1', 'K2', 'K3', 'K4', 'epsi', 'rho_d', 'mu_d', 'mu_c', 'gamma'};
for i = 1:numel(required)
    if ~isfield(params, required{i})
        error('Missing CNC/PDF rate-kernel parameter "%s".', required{i});
    end
end

lambda = get_param(params, 'lambda', params.mu_d / params.mu_c);
rateCoordinate = get_param(params, 'rateCoordinate', 'volume_from_diameter');

switch lower(char(rateCoordinate))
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
    exp(-(params.K4 .* params.gamma.^2 .* lambda) ./ ...
    (vEff.^(2/3) .* epsi .* params.mu_c .* params.rho_d));

Gamma = hInertial + hViscous;
Gamma(~isfinite(Gamma)) = 0;
Gamma(x <= 0) = 0;
end

function value = get_param(params, name, defaultValue)
if isfield(params, name) && ~isempty(params.(name))
    value = params.(name);
else
    value = defaultValue;
end
end
