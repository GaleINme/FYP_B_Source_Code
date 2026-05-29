function resultFile = stls_result_file(cfg, normalizationMode)
%STLS_RESULT_FILE Resolve the result file for an STLS normalization mode.

mode = normalize_stls_mode(normalizationMode);

switch mode
    case 'normalized'
        if isfield(cfg.files, 'resultNormalized') && ~isempty(cfg.files.resultNormalized)
            resultFile = cfg.files.resultNormalized;
        else
            resultFile = cfg.files.result;
        end

    case 'none'
        if isfield(cfg.files, 'resultNoNorm') && ~isempty(cfg.files.resultNoNorm)
            resultFile = cfg.files.resultNoNorm;
        else
            [resultDir, stem, ext] = fileparts(cfg.files.result);
            if isempty(ext)
                ext = '.mat';
            end
            resultFile = fullfile(resultDir, [stem, '_no_normalization', ext]);
        end
end
end
