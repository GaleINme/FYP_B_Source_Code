function modes = get_stls_normalization_modes(cfg)
%GET_STLS_NORMALIZATION_MODES Return validated STLS normalization modes.

if nargin < 1 || isempty(cfg) || ~isfield(cfg, 'stls') ...
        || ~isfield(cfg.stls, 'normalizationModes') ...
        || isempty(cfg.stls.normalizationModes)
    rawModes = {'normalized'};
else
    rawModes = cfg.stls.normalizationModes;
end

if ischar(rawModes) || isstring(rawModes) || islogical(rawModes)
    rawModes = {rawModes};
end

modes = cell(1, numel(rawModes));
for i = 1:numel(rawModes)
    modes{i} = normalize_stls_mode(rawModes{i});
end

% Keep user order but remove duplicates.
[~, ia] = unique(modes, 'stable');
modes = modes(sort(ia));
end
