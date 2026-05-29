function mode = normalize_stls_mode(mode)
%NORMALIZE_STLS_MODE Convert user STLS normalization aliases to one token.

if nargin < 1 || isempty(mode)
    mode = 'normalized';
end

if iscell(mode)
    if isempty(mode)
        mode = 'normalized';
    else
        mode = mode{1};
    end
end

if islogical(mode)
    if mode
        mode = 'normalized';
    else
        mode = 'none';
    end
    return;
end

modeText = lower(strtrim(char(string(mode))));
modeText = regexprep(modeText, '[\s\-]+', '_');

switch modeText
    case {'normalized', 'normalised', 'column', 'column_normalized', ...
            'column_normalised', 'with_norm', 'with_normalization', ...
            'with_normalisation', 'on', 'true', 'yes'}
        mode = 'normalized';

    case {'none', 'no_norm', 'without_norm', 'without_normalization', ...
            'without_normalisation', 'no_normalization', 'no_normalisation', ...
            'non_normalized', 'non_normalised', 'unnormalized', ...
            'unnormalised', 'off', 'false', 'no'}
        mode = 'none';

    otherwise
        error('Unknown STLS normalization mode "%s". Use "normalized" or "none".', modeText);
end
end
