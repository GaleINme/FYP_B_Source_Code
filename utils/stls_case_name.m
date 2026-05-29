function caseName = stls_case_name(cfg, normalizationMode)
%STLS_CASE_NAME Build a plot-folder name from kernel and STLS mode.

if isfield(cfg, 'data') && isfield(cfg.data, 'kernelMode') && ~isempty(cfg.data.kernelMode)
    baseName = char(string(cfg.data.kernelMode));
else
    baseName = 'case';
end

caseName = [baseName, '_', stls_mode_suffix(normalizationMode)];
end
