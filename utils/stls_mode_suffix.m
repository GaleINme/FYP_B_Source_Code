function suffix = stls_mode_suffix(normalizationMode)
%STLS_MODE_SUFFIX Folder/file-safe text for an STLS normalization mode.

switch normalize_stls_mode(normalizationMode)
    case 'normalized'
        suffix = 'normalized';
    case 'none'
        suffix = 'no_normalization';
end
end
