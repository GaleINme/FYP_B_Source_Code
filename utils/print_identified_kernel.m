function print_identified_kernel(resultFile, thr, varname)
% Print the identified sparse power-law breakage kernel.

if nargin < 1 || isempty(resultFile)
    resultFile = fullfile('results', 'stls_pbe_breakage_results.mat');
end
if nargin < 2 || isempty(thr)
    thr = 1e-50;
end
if nargin < 3 || isempty(varname)
    varname = 'x';
end

if ~isfile(resultFile)
    error('Result file "%s" not found.', resultFile);
end

S = load(resultFile);
if ~isfield(S, 'Xi') || ~isfield(S, 'pows')
    error('Result file does not contain Xi and pows.');
end

Xi = S.Xi(:);
pows = S.pows(:);
x = S.x(:);
xmax = max(x);

keep = abs(Xi) > thr;
nPrint = nnz(keep);

fprintf('\n============================================================\n');
fprintf('Identified pure-breakage kernel from: %s\n', resultFile);
fprintf('============================================================\n');
fprintf('Print threshold = %.3e\n', thr);

if isfield(S, 'lambda')
    fprintf('STLS lambda    = %.3e\n', S.lambda);
end
if isfield(S, 'normalizationMode')
    fprintf('STLS normalization = %s\n', S.normalizationMode);
end
if isfield(S, 'nActive')
    fprintf('STLS active terms      = %d\n', S.nActive);
else
    fprintf('STLS active terms      = %d\n', nnz(abs(Xi) > 0));
end
fprintf('Printed terms          = %d\n', nPrint);
if isfield(S, 'relErr_gamma_stls')
    fprintf('Kernel rel. L2 error = %.3e\n', S.relErr_gamma_stls);
end

if ~any(keep)
    fprintf('\nNo printed terms above threshold.\n');
    fprintf('============================================================\n\n');
    return;
end

Xi_active = Xi(keep);
pows_active = pows(keep);
[pows_active, idxSort] = sort(pows_active, 'descend');
Xi_active = Xi_active(idxSort);

fprintf('\nNormalized form:\n');
fprintf('  Gamma(%s) = sum c_k * (%s / %.12g)^(p_k)\n', varname, varname, xmax);

fprintf('\nExpanded normalized expression:\n');
print_power_series(Xi_active, pows_active, varname, xmax, true);

fprintf('\nEquivalent expression directly in %s:\n', varname);
print_power_series(Xi_active, pows_active, varname, xmax, false);

fprintf('============================================================\n\n');
end

function print_power_series(c, pows, varname, xmax, useNormalized)
for k = 1:numel(c)
    ck = c(k);
    pk = pows(k);

    if useNormalized
        coeffOut = ck;
        baseStr = sprintf('(%s / %.12g)', varname, xmax);
    else
        coeffOut = ck / (xmax^pk);
        baseStr = varname;
    end

    if abs(pk) < 1e-14
        termStr = '1';
    elseif abs(pk - 1) < 1e-14
        termStr = baseStr;
    elseif abs(pk - round(pk)) < 1e-14
        termStr = sprintf('%s^(%d)', baseStr, round(pk));
    else
        termStr = sprintf('%s^(%.12g)', baseStr, pk);
    end

    if k == 1
        if strcmp(termStr, '1')
            fprintf('  %.12e\n', coeffOut);
        else
            fprintf('  %.12e * %s\n', coeffOut, termStr);
        end
    else
        if strcmp(termStr, '1')
            fprintf('  %+.12e\n', coeffOut);
        else
            fprintf('  %+.12e * %s\n', coeffOut, termStr);
        end
    end
end
end
