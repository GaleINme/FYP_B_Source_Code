function ensure_pure_breakage_data(cfg)
%ENSURE_PURE_BREAKAGE_DATA Generate data when saved data is missing/stale.

reasons = {};

if cfg.data.forceRegenerate
    reasons{end+1} = 'forceRegenerate is true';
end

if ~isfile(cfg.files.data)
    reasons{end+1} = 'data file is missing';
else
    S = load(cfg.files.data, 'kernelMode', 'gridMode', 'daughterMode', ...
        'initialMode', 'initialNumberDensity', 'initialPosition', ...
        'initialWidth', 'x', 'tspan', 'tEnd');

    reasons = compare_string_setting(reasons, S, 'kernelMode', cfg.data.kernelMode);
    reasons = compare_string_setting(reasons, S, 'gridMode', cfg.data.gridMode);
    reasons = compare_string_setting(reasons, S, 'daughterMode', cfg.data.daughterMode);
    reasons = compare_string_setting(reasons, S, 'initialMode', 'smooth');
    reasons = compare_numeric_setting(reasons, S, 'initialNumberDensity', cfg.data.opts.initialNumberDensity);
    reasons = compare_numeric_setting(reasons, S, 'initialPosition', cfg.data.opts.initialPosition);
    reasons = compare_numeric_setting(reasons, S, 'initialWidth', cfg.data.opts.initialWidth);

    if isfield(S, 'x') && numel(S.x) ~= cfg.data.opts.N
        reasons{end+1} = sprintf('N changed from %d to %d', numel(S.x), cfg.data.opts.N);
    end
    if isfield(S, 'tspan') && numel(S.tspan) ~= cfg.data.opts.Nt
        reasons{end+1} = sprintf('Nt changed from %d to %d', numel(S.tspan), cfg.data.opts.Nt);
    end
    expectedTEnd = get_expected_t_end(S, cfg);
    if ~isempty(expectedTEnd)
        if isfield(S, 'tEnd')
            actualTEnd = S.tEnd;
        elseif isfield(S, 'tspan') && ~isempty(S.tspan)
            actualTEnd = S.tspan(end);
        else
            actualTEnd = NaN;
        end
        if abs(actualTEnd - expectedTEnd) > 1e-12
            reasons{end+1} = sprintf('tEnd changed from %.12g to %.12g', actualTEnd, expectedTEnd);
        end
    end
    if isfield(S, 'x') && abs(max(S.x(:)) - cfg.data.opts.xmax) > 1e-12
        reasons{end+1} = sprintf('xmax changed from %.12g to %.12g', ...
            max(S.x(:)), cfg.data.opts.xmax);
    end
end

if isempty(reasons)
    fprintf('Using existing data file: %s\n', cfg.files.data);
    return;
end

fprintf('Regenerating data file: %s\n', cfg.files.data);
for k = 1:numel(reasons)
    fprintf('  - %s\n', reasons{k});
end

generate_pure_breakage_data( ...
    cfg.data.kernelMode, cfg.data.gridMode, cfg.data.daughterMode, cfg.data.opts);
end

function reasons = compare_string_setting(reasons, S, fieldName, expected)
if ~isfield(S, fieldName)
    reasons{end+1} = sprintf('saved data is missing %s', fieldName);
    return;
end

actual = char(S.(fieldName));
if ~strcmpi(actual, expected)
    reasons{end+1} = sprintf('%s changed from "%s" to "%s"', ...
        fieldName, actual, expected);
end
end

function reasons = compare_numeric_setting(reasons, S, fieldName, expected)
if ~isfield(S, fieldName)
    reasons{end+1} = sprintf('saved data is missing %s', fieldName);
    return;
end

actual = S.(fieldName);
if ~isequaln(size(actual), size(expected)) || any(abs(actual(:) - expected(:)) > 1e-12)
    reasons{end+1} = sprintf('%s changed from %.12g to %.12g', ...
        fieldName, actual, expected);
end
end

function expectedTEnd = get_expected_t_end(S, cfg)
if isfield(cfg.data.opts, 'tEnd') && ~isempty(cfg.data.opts.tEnd)
    expectedTEnd = cfg.data.opts.tEnd;
elseif isfield(S, 'tEnd')
    expectedTEnd = S.tEnd;
elseif isfield(S, 'tspan') && ~isempty(S.tspan)
    expectedTEnd = S.tspan(end);
else
    expectedTEnd = [];
end
end
